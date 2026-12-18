"""Structure-only VESTA project import and XCrySDen structure/grid import."""
import math
from pathlib import Path
import re
import struct

import gemmi
import numpy as np

from chemview_i18n import Message
from chemview_crystal import cell_parameters, contacts
from chemview_materials import file_kind, frame, number, valid_cell, vector


EXTENSIONS = (".vesta", ".vst", ".xsf", ".axsf")
GRID_EXTENSIONS = (".grd", ".pgrid", ".ggrid")


def species(token, to_z):
    # VESTA can store an oxidation state after the chemical symbol.
    token = re.sub(r"(?:\d*[+-]|[+-]\d+)$", "", token)
    z = to_z(token)
    if not 1 <= z <= 118:
        raise ValueError(Message("元素无法识别：%s", "Unrecognized element: %s") % token)
    return z


def cell_from_parameters(params):
    if (len(params) != 6 or not all(math.isfinite(x) for x in params)
            or min(params[:3]) <= 0 or any(not 0 < a < 180 for a in params[3:])):
        raise ValueError(Message("晶胞参数缺失或无效。", "Missing or invalid cell parameters."))
    return valid_cell(np.array(gemmi.UnitCell(*params).orth.mat.tolist()).T)


def section(lines, tag):
    for i, line in enumerate(lines):
        if line.split()[0] == tag:
            return i + 1
    return None


def value(lines, tag):
    i = section(lines, tag)
    return lines[i] if i is not None and i < len(lines) else ""


def symmetry(lines, cell, group_id, symbol):
    i = section(lines, "SYMOP")
    rotations, translations = [], []
    if i is not None:
        for line in lines[i:]:
            fields = line.split()
            if len(fields) < 12:
                raise ValueError("Incomplete VESTA SYMOP section")
            shift = vector(fields)
            rotation = np.array(list(map(int, fields[3:12]))).reshape(3, 3)
            if not rotation.any():
                break
            if (len(rotations) >= 768 or np.max(np.abs(rotation)) > 6
                    or not np.isclose(abs(np.linalg.det(rotation)), 1)):
                raise ValueError("Invalid VESTA symmetry operation")
            rotations.append(rotation)
            translations.append(shift)
        else:
            raise ValueError("Missing VESTA SYMOP terminator")
    if group_id > 1 and not rotations:
        group = gemmi.find_spacegroup_by_name(symbol)
        if not group or group.number != group_id:
            raise ValueError(Message("工程缺少明确的空间群设置或对称操作。",
                                     "Missing space-group setting or symmetry operations."))
        for op in group.operations():
            rotations.append(np.asarray(op.rot, float) / op.DEN)
            translations.append(np.asarray(op.tran, float) / op.DEN)
    if not rotations:
        return np.eye(3)[None], np.zeros((1, 3))
    matrices = np.asarray(rotations, float)
    metric = cell @ cell.T
    if not np.allclose(matrices.transpose(0, 2, 1) @ metric @ matrices, metric, rtol=1e-4, atol=1e-5):
        raise ValueError(Message("VESTA 对称操作与晶胞不符。", "The symmetry operators disagree with the cell."))
    if group_id > 1:
        group = gemmi.find_spacegroup_by_name(symbol)
        if group and (group.number != group_id or len(matrices) < len(group.operations())):
            raise ValueError(Message("空间群与对称操作数不符。", "Incomplete or inconsistent symmetry data."))
    return matrices, np.asarray(translations)


def expanded_sites(lines, cell, group_id, symbol, records):
    rotations, shifts = symmetry(lines, cell, group_id, symbol)
    if len(records) * len(shifts) > 500000:
        raise ValueError("Too many symmetry equivalents")
    sites, indices = [], []
    for index, (z, xyz, occ) in enumerate(records):
        images = (rotations @ xyz + shifts) % 1.
        # Collapse duplicates at special positions only for this source site.
        # Distinct sites may be coincident in a disordered or mixed-occupancy model.
        key = np.rint(images * 1e5).astype(np.int64) % 100000
        unique = sorted(np.unique(key, axis=0, return_index=True)[1])
        for i in unique:
            point = images[i]
            point[np.abs(point - 1.) < 1e-9] = 0.
            sites.append([z, *point.tolist(), occ])
            indices.append(index)
        if len(sites) > 50000:
            raise ValueError(Message("等价位点超过 50000 个。", "More than 50,000 equivalent sites."))
    return sites, indices


def site_styles(lines, to_z):
    colors, rules = {}, []
    start = section(lines, "SITET")
    if start:
        for line in lines[start:]:
            row = line.split()
            if len(row) < 6 or not row[0].isdecimal() or row[0] == "0":
                break
            if all(x.isdecimal() and int(x) <= 255 for x in row[3:6]):
                colors[row[1]] = "#" + "".join(f"{int(x):02x}" for x in row[3:6])
    start = section(lines, "SBOND")
    if start:
        for line in lines[start:]:
            row = line.split()
            if len(row) < 5 or not row[0].isdecimal() or row[0] == "0":
                break
            pair = [0 if s.upper() == "XX" else to_z(s) or -1 for s in row[1:3]]
            low, high = map(number, row[3:5])
            if min(pair) < 0 or max(pair) > 118 or not 0 <= low < high <= 100 or len(rules) >= 64:
                # Site-specific rules need a different matcher. Use geometric contacts instead.
                return colors, []
            rules.append((*pair, low, high))
    return colors, rules


def vesta_frame(lines, serial, to_z, bonds):
    start = section(lines, "STRUC")
    records, labels = [], []
    for line in lines[start:]:
        fields = line.split()
        if len(fields) == 4:
            continue  # Coordinate uncertainties and displacement data.
        if fields[0] == "0":
            break
        if len(fields) < 7 or int(fields[0]) <= 0:
            raise ValueError("Invalid VESTA STRUC row")
        occ = number(fields[3])
        if not 0 <= occ <= 1:
            raise ValueError(Message("位点占有率超出范围。", "Invalid site occupancy."))
        records.append((species(fields[1], to_z), vector(fields[4:]), occ))
        labels.append(fields[2])
    else:
        raise ValueError("Incomplete VESTA STRUC section")
    if not records:
        raise ValueError(Message("VESTA 工程中没有原子坐标。", "No VESTA atom sites."))
    label = value(lines, "TITLE") or f"Phase {serial}"
    group = value(lines, "GROUP").split(maxsplit=2)
    group_id = int(group[0]) if group else -1
    symbol = group[2] if len(group) == 3 else ""
    if "MOLECULE" in lines or group_id == 0:
        result = frame([r[0] for r in records], [r[1] for r in records], label=label)
        indices = range(len(records))
    else:
        cell = cell_from_parameters([number(x) for x in value(lines, "CELLP").split()[:6]])
        sites, indices = expanded_sites(lines, cell, group_id, symbol, records)
        result = frame([s[0] for s in sites], [s[1:4] for s in sites], cell,
                       fractional=True, label=label)
        result.update(space_group=symbol, crystal_sites=sites)
        boundaries = value(lines, "BOUND").split()
        if len(boundaries) == 6:
            limits = np.asarray(list(map(number, boundaries))).reshape(3, 2)
            if all(-1 <= lo <= 0 and 1 <= hi <= 2 for lo, hi in limits):
                result["crystal_bounds"] = limits.tolist()
    colors, rules = site_styles(lines, to_z)
    if all(label in colors for label in labels):
        result["atom_colors"] = [colors[labels[i]] for i in indices]
    if rules:
        result["contact_rules"] = rules
    result["bonds"] = []
    if len(result["atoms"]) <= 3000:
        if "cell" in result or rules:
            points = np.asarray(result["atoms"])
            result["bonds"] = contacts(points[:, 1:], points[:, 0].astype(int), rules)
            result["bond_orders"] = []
        else:
            result["bonds"] = bonds(result["atoms"])
    return result


def referenced_structure(lines, name, parse):
    """Read a local companion only. Never interpret a project as a command or fetch a URL."""
    start = section(lines, "IMPORT_STRUCTURE")
    if not start:
        raise ValueError(Message("未找到 VESTA 工程中的原子坐标（STRUC）。",
                                 "No VESTA atom coordinates (STRUC) found."))
    parent = Path(name).resolve().parent
    missing = ""
    for line in lines[start:start + 3]:
        candidate = line.strip().strip('"').strip("'")
        if not candidate or re.match(r"^[\s0-9.+-]+$", candidate):
            continue
        if candidate.startswith(("./", ".\\")):
            candidate = candidate[2:]
        path = Path(candidate)
        missing = path.name
        if path.name != candidate or ":" in candidate:
            break
        if (path.suffix.lower() not in (".cif", ".xyz", ".xsf", ".axsf", ".mol", ".sdf", ".mol2")
                and not file_kind(path)):
            break
        source = (parent / path).resolve()
        if source.parent != parent or not source.is_file():
            break
        data = parse(source.read_text(encoding="utf-8-sig", errors="replace"), str(source))
        data.update(name=name, type="VESTA · " + data["type"],
                    parse_note=Message("已读取工程同目录的结构文件 %s。", "Read companion structure %s.") % candidate)
        return data
    raise ValueError(Message("工程只引用了结构文件 %s。请将原结构与工程放在同一目录或直接打开原结构。",
                             "The project links to %s. Place the structure beside it or open the source directly.")
                     % (missing or "IMPORT_STRUCTURE"))


def read_vesta(text, name, to_z, bonds, parse):
    lines = [s.strip() for s in text.lstrip("\ufeff").splitlines() if s.strip() and not s.lstrip().startswith("#")]
    if not section(lines, "STRUC"):
        return referenced_structure(lines, name, parse)
    if (section(lines, "IMPORT_STRUCTURE") and lines.count("STRUC") == 1
            and value(lines, "STRUC").split()[:1] in ([], ["0"])):
        return referenced_structure(lines, name, parse)
    starts = [i for i, line in enumerate(lines) if line.split()[0] == "PHASE"]
    if not starts:
        starts = [i for i, line in enumerate(lines) if line in ("CRYSTAL", "MOLECULE")]
    starts = starts or [0]
    frames = []
    for i, begin in enumerate(starts):
        block = lines[begin:starts[i + 1] if i + 1 < len(starts) else len(lines)]
        if section(block, "STRUC"):
            frames.append(vesta_frame(block, i + 1, to_z, bonds))
        elif section(block, "IMPORT_STRUCTURE"):
            frames.extend(referenced_structure(block, name, parse)["frames"])
    if not frames or len(frames) < sum(s == "STRUC" for s in lines):
        raise ValueError("Incomplete VESTA phase records")
    note = Message("已在 ChemView 中读取结构。外部密度、纹理与视角设置未导入。",
                   "Loaded the structure in ChemView. External density, textures and camera settings are not imported.")
    return dict(name=name, type="VESTA", frames=frames, defaultFrame=0, charge=None, mult=None, parse_note=note)


def volumetric_data(name, field, atoms, shape, origin, steps, arrays):
    data = np.stack(arrays) if len(arrays) > 1 else arrays[0][None]
    maximum = float(np.max(np.abs(data[0].ravel()[::max(1, data[0].size // 100000)])))
    return dict(name=Path(name).name, comment=field, shape=shape, origin=np.asarray(origin), steps=steps,
                atoms=atoms, data=data, field=field, unit="raw", dataset_ids=None,
                initial_level=max(1.e-8, .1 * maximum))


def read_volume(path, current):
    """Load scalar grid-only files against a matching cell, preserving its actual orientation."""
    if not current or not current.get("cell"):
        raise ValueError(Message("该文件只有网格数据。请先打开对应的晶体结构，再叠加网格。",
                                 "Grid-only file. Open its crystal structure first, then load the grid."))
    source = Path(path)
    kind = source.suffix[1:].upper()
    if kind == "GRD":
        with source.open("rb") as file:
            file.readline(4096)
            parameters = tuple(number(x.decode("ascii")) for x in file.readline(4096).split())
            shape = tuple(map(int, file.readline(4096).split()))
            if len(shape) != 3 or min(shape) < 2 or math.prod(shape) > 128000000:
                raise ValueError("Invalid GRD dimensions")
            values = np.fromfile(file, dtype=np.float32, sep=" ", count=math.prod(shape) + 1)
            if values.size != math.prod(shape):
                raise ValueError("Incomplete or inconsistent GRD data")
            # GSAS text grid has the third subscript changing fastest.
            array = np.ascontiguousarray(values.reshape(shape).transpose(2, 1, 0))
    else:
        header = struct.Struct("<4i80s8i6f")
        with source.open("rb") as file:
            raw = file.read(header.size)
            if len(raw) != header.size:
                raise ValueError("Incomplete VESTA grid header")
            fields = header.unpack(raw)
            periodic, packed, channels, ndim = fields[5:9]
            shape, parameters = fields[9:12], fields[13:]
            if (fields[0] != 3 or periodic != int(kind == "PGRID") or packed != 0
                    or channels != 1 or ndim != 3):
                raise ValueError(Message("仅支持 VESTA 3 的未压缩单通道三维网格。",
                                         "Only uncompressed VESTA 3 single-channel 3D grids are supported."))
            if min(shape) < 2 or math.prod(shape) > 128000000 or source.stat().st_size != header.size + math.prod(shape)*4:
                raise ValueError("Invalid or truncated VESTA grid")
            array = np.fromfile(file, dtype="<f4", count=math.prod(shape)).reshape(*reversed(shape))
    if not np.isfinite(array).all():
        raise ValueError("Invalid grid values")
    cell = valid_cell(current["cell"])
    if len(parameters) != 6 or not np.allclose(parameters, cell_parameters(cell), rtol=1e-5, atol=.0001):
        raise ValueError(Message("网格与当前结构的晶胞参数不匹配，未叠加。",
                                 "The grid and structure have different cell parameters. No overlay applied."))
    divisions = np.asarray(shape) - int(kind == "GGRID")
    return volumetric_data(path, kind, current["atoms"], shape, np.zeros(3),
                           cell / divisions[:, None], [array])


def xsf_grid(text, name, atoms):
    sections = re.compile(r"^[ \t]*BEGIN_DATAGRID_3D[^\n]*\n(.*?)^[ \t]*END_DATAGRID_3D", re.M | re.S | re.I)
    arrays = []
    for entry in sections.finditer(text):
        rows = entry[1].strip().split("\n", 5)
        shape = tuple(map(int, rows[0].split()))
        if len(shape) != 3 or min(shape) < 2 or math.prod(shape) * (len(arrays) + 1) > 128000000:
            raise ValueError("Invalid or oversized XSF grid")
        origin = np.array(vector(rows[1].split()))
        spans = valid_cell([vector(row.split()) for row in rows[2:5]])
        steps = spans / (np.asarray(shape)[:, None] - 1)
        if arrays and (shape != first_shape or not np.allclose(origin, first_origin)
                       or not np.allclose(steps, first_steps)):
            raise ValueError("Different XSF grids cannot share a dataset")
        first_shape, first_origin, first_steps = shape, origin, steps
        values = np.fromstring(rows[5].replace("D", "E").replace("d", "e"), sep=" ", dtype=np.float32)
        if values.size != math.prod(shape) or not np.isfinite(values).all():
            raise ValueError("Incomplete XSF grid")
        arrays.append(values.reshape(*reversed(shape)))
    if not arrays:
        raise ValueError("No complete XSF DATAGRID_3D section")
    return volumetric_data(name, "XSF", atoms, shape, origin, steps, arrays)


def read_xsf(text, name, to_z, bonds):
    grid = re.search(r"^[ \t]*BEGIN_(?:BLOCK_)?DATAGRID_3D", text, re.M | re.I)
    header = text[:grid.start()] if grid else text
    lines = [(no, s.strip()) for no, s in enumerate(header.splitlines(), 1)
             if s.strip() and not s.lstrip().startswith("#")]
    frames, cells = [], {}
    expected = None
    dimension = "MOLECULE"
    i = 0
    has_primitive = any(line.upper().startswith("PRIMCOORD") for _, line in lines)
    while i < len(lines):
        no, line = lines[i]
        i += 1
        fields = line.split()
        key = fields[0].upper()
        if key == "ANIMSTEPS":
            expected = int(fields[1])
            continue
        if key in ("CRYSTAL", "MOLECULE", "POLYMER", "SLAB"):
            dimension = key
            continue
        if key in ("PRIMVEC", "CONVVEC"):
            cells[key, fields[1] if len(fields) > 1 else ""] = valid_cell(
                [vector(s.split()) for _, s in lines[i:i+3]])
            i += 3
            continue
        if key not in ("PRIMCOORD", "CONVCOORD", "ATOMS"):
            continue
        cell, count = None, None
        if key != "ATOMS":
            info = lines[i][1].split()
            i += 1
            count = int(info[0])
            if count <= 0 or count > len(lines) - i or (len(info) > 1 and info[1] != "1"):
                raise ValueError("Invalid XSF coordinate header")
            if key == "CONVCOORD" and has_primitive:
                i += count
                continue
            vectors = key[:4] + "VEC"
            step = fields[1] if len(fields) > 1 else ""
            cell = cells.get((vectors, step), cells.get((vectors, "")))
            if cell is None:
                raise ValueError("Missing XSF lattice vectors")
        zs, coords = [], []
        while i < len(lines) and (count is None or len(zs) < count):
            row = lines[i][1].split()
            if count is None and (len(row) < 4 or len(row[0]) > 3):
                break
            zs.append(species(row[0], to_z))
            coords.append(vector(row[1:]))
            i += 1
        item = frame(zs, coords, cell, line=no, label=f"Step {len(frames)+1}")
        item["bonds"] = bonds(item["atoms"]) if len(zs) <= 3000 else []
        if dimension in ("SLAB", "POLYMER"):
            item["crystal_error"] = Message("低维周期结构只显示原坐标，不作三维扩胞。",
                                            "Lower-dimensional data are shown without 3D periodic expansion.")
        frames.append(item)
    if not frames or expected is not None and expected != len(frames):
        raise ValueError(Message("XSF 没有坐标或轨迹步数与文件头不符。",
                                 "No XSF coordinates, or the trajectory length disagrees with its header."))
    result = dict(name=name, type="AXSF" if expected else "XSF", frames=frames, defaultFrame=0,
                  charge=None, mult=None)
    if grid and len(frames) == 1:
        result["cube"] = xsf_grid(text, name, frames[0]["atoms"])
    return result


def read(text, name, to_z, bonds, parse):
    try:
        if Path(name).suffix.lower() in (".vesta", ".vst"):
            return read_vesta(text, name, to_z, bonds, parse)
        return read_xsf(text, name, to_z, bonds)
    except (IndexError, KeyError, OverflowError, RuntimeError) as exc:
        raise ValueError(Message("晶体文件格式错误或记录不完整。", "Invalid or incomplete crystal file.")) from exc
