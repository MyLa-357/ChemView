"""Read atom coordinates and unit cells from VASP and Materials Studio files."""

from collections import Counter
from io import StringIO
from pathlib import Path
import re
from xml.etree import ElementTree as ET

import numpy as np

from chemview_i18n import Message


EXTENSIONS = (".vasp", ".poscar", ".contcar", ".xdatcar", ".outcar", ".xsd", ".xtd", ".car", ".arc")
VASP_NAMES = r"(poscar|contcar|xdatcar|outcar)(?:[._-].*)?"
GRID_NAMES = ("chgcar", "chg", "elfcar", "locpot", "parchg", "aeccar0", "aeccar1", "aeccar2")
HARTREE_TO_EV = 27.211386245
TRAJECTORY_STEP = re.compile(r"\s*(Direct|Cartesian)\s+configuration\s*=\s*(\d+)", re.I)


def file_kind(name):
    path = Path(name)
    lower = path.name.lower()
    if lower in GRID_NAMES or (lower.endswith(".vasp") and path.stem.lower() in GRID_NAMES):
        return path.stem.lower()
    match = re.fullmatch(VASP_NAMES, lower)
    if match:
        return match[1]
    suffix = path.suffix.lower()
    if lower.startswith("vasprun") and suffix == ".xml":
        return "vasprun"
    if suffix in EXTENSIONS:
        return "poscar" if suffix == ".vasp" else suffix[1:]
    return None


def number(token):
    value = float(token.replace("D", "E").replace("d", "e"))
    if not np.isfinite(value):
        raise ValueError("non-finite coordinate or energy")
    return value


def vector(tokens):
    if len(tokens) < 3:
        raise ValueError("incomplete vector")
    return [number(token) for token in tokens[:3]]


def csv_vector(value):
    return vector(value.replace(",", " ").split())


def valid_cell(vectors):
    cell = np.asarray(vectors, dtype=float)
    if cell.shape != (3, 3) or not np.isfinite(cell).all() or abs(np.linalg.det(cell)) < 1e-12:
        raise ValueError(Message("晶胞向量缺失或体积为零。", "Cell vectors are incomplete or the cell has zero volume."))
    return cell


def species_numbers(symbols, to_z):
    numbers = [to_z(token.split("_", 1)[0]) for token in symbols]
    if not numbers or any(not 1 <= z <= 118 for z in numbers):
        raise ValueError(Message("找不到有效的元素名称。", "Valid element names could not be identified."))
    return numbers


def frame(numbers, positions, cell=None, *, fractional=False, line=None, label=None, energy=None, bonds=None):
    if len(numbers) != len(positions) or not numbers:
        raise ValueError(Message("原子数与坐标条目数不符。", "Atom and coordinate counts do not match."))
    if fractional:
        positions = np.asarray(positions) @ cell
    result = {"atoms": [[z, *map(float, xyz)] for z, xyz in zip(numbers, positions)],
              "energy": None if energy is None else energy / HARTREE_TO_EV, "line": line}
    if cell is not None:
        result["cell"] = cell.tolist()
    if label is not None:
        result["label"] = label
    if bonds is not None:
        result["bonds"] = bonds
    return result


def vasp4_species(path, comment, count, to_z):
    potcar = path.with_name("POTCAR")
    if potcar.is_file():
        with potcar.open(encoding="utf-8", errors="replace") as source:
            names = [match[1] for line in source if (match := re.search(r"VRHFIN\s*=\s*([A-Z][a-z]?)\s*:", line))]
        if len(names) == count:
            return species_numbers(names, to_z)
    names = comment.split()
    if len(names) == count and all(re.fullmatch(r"[A-Z][a-z]?", name) and to_z(name) for name in names):
        return species_numbers(names, to_z)
    raise ValueError(Message("旧版 POSCAR 未写明元素。请补充元素行或提供同目录的 POTCAR。",
                             "This legacy POSCAR omits element names. Add a species line or the matching POTCAR."))


def vasp_header(lines, start, path, to_z):
    factors = [number(token) for token in lines[start + 1].split()]
    cell = valid_cell([vector(line.split()) for line in lines[start + 2:start + 5]])
    if len(factors) == 1 and factors[0] < 0:
        factors = [(-factors[0] / abs(np.linalg.det(cell))) ** (1 / 3)]
    if len(factors) not in (1, 3) or min(factors) <= 0:
        raise ValueError(Message("VASP 缩放因子无效。", "Invalid VASP scaling factor."))
    cell = valid_cell(cell * factors)
    offset = start + 5
    tokens = lines[offset].split("!", 1)[0].split()
    old_format = all(token.isdecimal() for token in tokens)
    if not old_format:
        names = species_numbers(tokens, to_z)
        offset += 1
    counts = list(map(int, lines[offset].split("!", 1)[0].split()))
    if not counts or min(counts) < 0 or not sum(counts):
        raise ValueError("invalid ion counts")
    if old_format:
        names = vasp4_species(path, lines[start], len(counts), to_z)
    if len(counts) != len(names):
        raise ValueError("species and ion counts do not match")
    if sum(counts) > len(lines) - offset:
        raise ValueError("coordinate block is incomplete")
    numbers = [z for z, count in zip(names, counts) for _ in range(count)]
    offset += 1
    if lines[offset].lstrip().lower().startswith("s"):
        offset += 1
    return numbers, cell, factors, offset


def read_vasp_positions(text, path, to_z, trajectory):
    lines = text.lstrip("\ufeff").splitlines()
    numbers, cell, factors, index = vasp_header(lines, 0, path, to_z)
    frames = []
    while index < len(lines):
        mode = lines[index].strip().lower()
        if not mode:
            index += 1
            continue
        step = TRAJECTORY_STEP.fullmatch(mode)
        if trajectory and step is None:
            numbers, cell, factors, index = vasp_header(lines, index, path, to_z)
            step = TRAJECTORY_STEP.fullmatch(lines[index].strip())
            if step is None:
                raise ValueError("missing XDATCAR configuration marker")
            mode = step[1].lower()
        if not mode.startswith(("d", "c", "k")):
            raise ValueError("missing Direct or Cartesian coordinate mode")
        offset = index + len(numbers) + 1
        if trajectory and offset > len(lines) and frames:
            return frames, Message("文件末尾的不完整帧未载入。", "An incomplete trailing frame was skipped.")
        coordinates = [vector(line.split()) for line in lines[index + 1:offset]]
        fractional = mode.startswith("d")
        if not fractional:
            coordinates = np.asarray(coordinates) * factors
        frames.append(frame(numbers, coordinates, cell, fractional=fractional, line=index + 2,
                            label=Message("构型 %s", "Configuration %s") % step[2] if step else None))
        if not trajectory:
            break
        index = offset
    return frames, None


def xml_document(text):
    root = ET.fromstring(text)
    for element in root.iter():
        element.tag = element.tag.rsplit("}", 1)[-1]
    return root


def read_xsd(text, to_z):
    root = xml_document(text)
    system = root.find(".//SymmetrySystem")
    cell = None
    note = None
    if system is not None:
        group = system.find(".//SpaceGroup")
        if group is None:
            raise ValueError("missing Materials Studio SpaceGroup")
        cell = valid_cell([csv_vector(group.get(key, "")) for key in ("AVector", "BVector", "CVector")])
        groups = system.findall(".//IdentityMapping") or [system]
        it_number = group.get("ITNumber", "")
        operators = group.get("Operators", "").replace(",", " ").split()
        if it_number not in ("", "1") or len(operators) > 12 or group.get("LongName", "P 1").replace(" ", "").upper() != "P1":
            note = Message("此 XSD 显示文件中明确保存的原子，未展开空间群等价位置。",
                           "This XSD shows the atoms explicitly stored in the file. Space-group equivalents are not expanded.")
    else:
        groups = [root]
    elements = [atom for group in groups for atom in group.iter("Atom3d")
                if atom.get("XYZ") is not None or atom.get("CartesianXYZ") is not None]
    numbers = species_numbers([atom.get("Components", "") for atom in elements], to_z)
    xyz = []
    for atom in elements:
        if atom.get("CartesianXYZ") is not None:
            xyz.append(csv_vector(atom.get("CartesianXYZ")))
        else:
            position = csv_vector(atom.get("XYZ"))
            xyz.append(position @ cell if cell is not None else position)
    indices = {atom.get("ID"): index for index, atom in enumerate(elements) if atom.get("ID")}
    bonds = set()
    for group in groups:
        for bond in group.iter("Bond"):
            ends = bond.get("Connects", "").split(",")
            if len(ends) == 2 and all(end.strip() in indices for end in ends):
                i, j = sorted(indices[end.strip()] for end in ends)
                if i != j:
                    bonds.add((i, j))
    result = frame(numbers, xyz, cell, bonds=sorted(bonds) or None)
    if note and cell is not None:
        result["crystal_error"] = note
    return [result], note


def cell_from_angles(tokens):
    a, b, c, alpha, beta, gamma = map(number, tokens[:6])
    if min(a, b, c) <= 0 or any(not 0 < angle < 180 for angle in (alpha, beta, gamma)):
        raise ValueError("invalid BIOSYM cell lengths or angles")
    cos_a, cos_b, cos_g = np.cos(np.deg2rad([alpha, beta, gamma]))
    sin_g = np.sin(np.deg2rad(gamma))
    c_y = c * (cos_a - cos_b * cos_g) / sin_g
    c_z = np.sqrt(max(0, c**2 - (c * cos_b)**2 - c_y**2))
    return valid_cell([[a, 0, 0], [b * cos_g, b * sin_g, 0], [c * cos_b, c_y, c_z]])


def is_biosym(text):
    return text[:512].lstrip("\ufeff \r\n").upper().startswith("!BIOSYM ARCHIVE")


def read_biosym(text, to_z):
    if not is_biosym(text):
        raise ValueError("missing BIOSYM archive header")
    frames = []
    codes, xyz, cell = [], [], None
    periodic = False
    start = None
    end_count = 0
    for line, raw in enumerate(text.splitlines(), 1):
        stripped = raw.strip()
        upper = stripped.upper()
        if upper in ("PBC=ON", "PBC=OFF"):
            periodic = upper.endswith("ON")
        elif upper.startswith("PBC "):
            cell = cell_from_angles(stripped.split()[1:])
        elif upper == "END":
            end_count += 1
            if end_count == 2 and codes:
                if periodic and cell is None:
                    raise ValueError("missing periodic BIOSYM cell")
                frames.append(frame(codes, xyz, cell if periodic else None, line=start))
                codes, xyz, cell, start = [], [], None, None
        else:
            tokens = stripped.split()
            if len(tokens) >= 8 and not stripped.startswith("!"):
                try:
                    location = vector(tokens[1:4])
                except ValueError:
                    if codes:
                        raise
                    continue  # Free-form title before the atom records.
                codes.extend(species_numbers([tokens[7]], to_z))
                xyz.append(location)
                start = line if start is None else start
                end_count = 0
    note = Message("文件末尾的不完整帧未载入。", "An incomplete trailing frame was skipped.") if codes else None
    return frames, note


def xml_positions(node, numbers, energy=None):
    if node is None:
        return None
    basis = node.findall("./crystal/varray[@name='basis']/v")
    positions = node.findall("./varray[@name='positions']/v")
    if len(basis) != 3 or not positions:
        return None
    cell = valid_cell([vector((v.text or "").split()) for v in basis])
    return frame(numbers, [vector((v.text or "").split()) for v in positions], cell,
                 fractional=True, energy=energy)


def read_vasprun(text, to_z):
    frames, initial, final, numbers, note = [], None, None, [], None
    depth = 0
    try:
        for event, node in ET.iterparse(StringIO(text), events=("start", "end")):
            if event == "start":
                if depth == 0:
                    if node.tag != "modeling":
                        raise ValueError("missing VASP modeling root")
                    root = node
                depth += 1
                continue
            depth -= 1
            if depth != 1:
                continue
            if node.tag == "atominfo":
                rows = node.findall("./array[@name='atoms']/set/rc")
                numbers = species_numbers([(row.findtext("c") or "").strip() for row in rows], to_z)
            elif node.tag == "structure" and numbers:
                if node.get("name") == "initialpos":
                    initial = xml_positions(node, numbers)
                elif node.get("name") == "finalpos":
                    final = xml_positions(node, numbers)
            elif node.tag == "calculation" and numbers:
                energy_text = node.findtext("./energy/i[@name='e_fr_energy']")
                energy = number(energy_text.strip()) if energy_text and "*" not in energy_text else None
                current = xml_positions(node.find("structure"), numbers, energy)
                if current is not None:
                    frames.append(current)
            root.remove(node)
    except ET.ParseError:
        if not frames and initial is None:
            raise
        note = Message("vasprun.xml 未写完，仅载入已完整写出的结构。",
                       "vasprun.xml is incomplete. Only fully written structures were loaded.")
    return frames or ([initial or final] if initial or final else []), note


def read_outcar(text, to_z):
    lines = text.splitlines()
    counts = re.search(r"ions per type\s*=\s*((?:[0-9]+[ \t]*)+)", text)
    if counts is None:
        raise ValueError("missing ions per type")
    counts = list(map(int, counts[1].split()))
    names = re.findall(r"VRHFIN\s*=\s*([A-Z][a-z]?)\s*:", text)
    if len(names) < len(counts):
        names = re.findall(r"TITEL\s*=\s*\S+\s+([A-Z][a-z]?(?:_\w+)?)\b", text)
    if len(names) < len(counts):
        names = re.findall(r"^\s*POTCAR:\s*\S+\s+([A-Z][a-z]?(?:_\w+)?)\b", text, re.MULTILINE)
    if len(names) < len(counts) or sum(counts) > len(lines):
        raise ValueError("missing OUTCAR species or coordinates")
    numbers = [z for z, count in zip(species_numbers(names[:len(counts)], to_z), counts)
               for _ in range(count)]
    frames, cell, current, energy_header, note = [], None, None, False, None
    for i, line in enumerate(lines):
        if "direct lattice vectors" in line.lower() and i + 3 < len(lines):
            cell = valid_cell([vector(row.split()) for row in lines[i + 1:i + 4]])
        elif re.match(r"\s*POSITION\s+TOTAL-FORCE", line):
            energy_header = False
            rows = lines[i + 2:i + 2 + len(numbers)]
            if len(rows) != len(numbers) or any(len(row.split()) < 6 for row in rows):
                current = None
                note = Message("文件末尾的不完整帧未载入。", "An incomplete trailing frame was skipped.")
                continue
            current = frame(numbers, [vector(row.split()) for row in rows], cell, line=i + 3)
            frames.append(current)
        elif current and "FREE ENERGIE OF THE ION-ELECTRON SYSTEM" in line:
            energy_header = True
        elif energy_header and (match := re.search(r"free\s+energy\s+TOTEN\s*=\s*(\S+)", line)):
            if "*" not in match[1]:
                current["energy"] = number(match[1]) / HARTREE_TO_EV
                current["scfLine"] = i + 1
            energy_header = False
    return frames, note


def read_grid(text, name, kind, to_z):
    """Keep VASP values as printed. X runs fastest, matching the viewer's [z,y,x] grids."""
    lines = iter(re.finditer(r"[^\n]+\n|\n", text))
    try:
        header = [next(lines)[0].strip() for _ in range(7)]
        count_row = 5 if header[5].split()[0].isdecimal() else 6
        n = sum(map(int, header[count_row].split("!", 1)[0].split()))
        if not 0 < n <= 1000000:
            raise ValueError("Invalid VASP ion count")
        if count_row == 6:
            header.append(next(lines)[0].strip())
        if header[-1].lower().startswith("s"):
            header.append(next(lines)[0].strip())
        for _ in range(n):
            atom_line = next(lines)
            header.append(atom_line[0].strip())
    except (IndexError, StopIteration) as exc:
        raise ValueError("Incomplete VASP structure header") from exc
    start = atom_line.end()
    frames, _ = read_vasp_positions("\n".join(header), Path(name), to_z, False)
    frame = frames[0]
    dims = re.compile(r"^[ \t]*(\d+)[ \t]+(\d+)[ \t]+(\d+)[ \t]*\r?$", re.M)
    first = dims.search(text, start)
    if not first or text[start:first.start()].strip():
        raise ValueError("Missing VASP FFT grid dimensions")
    shape = tuple(map(int, first.groups()))
    size = shape[0] * shape[1] * shape[2]
    if min(shape) < 2 or size > min(len(text), 128000000):
        raise ValueError(Message("网格无效或超过 1.28 亿个采样点。", "Invalid grid or more than 128 million voxels."))
    blocks = []
    matches = [m for m in dims.finditer(text, start) if tuple(map(int, m.groups())) == shape]
    if not 1 <= len(matches) <= 4:
        raise ValueError("Unexpected number of VASP grids")
    for i, entry in enumerate(matches):
        end = matches[i+1].start() if i + 1 < len(matches) else len(text)
        stop = text.find("augmentation", entry.end(), end)
        raw = text[entry.end():stop if stop >= 0 else end]
        values = np.fromstring(raw.replace("D", "E").replace("d", "e"), dtype=np.float32, sep=" ")
        if values.size != size or not np.isfinite(values).all():
            raise ValueError(Message("VASP 网格不完整或包含无效数值。", "Incomplete or invalid VASP grid."))
        blocks.append(values.reshape(*reversed(shape)))
    data = np.stack(blocks) if len(blocks) > 1 else blocks[0][None]
    field = kind.upper()
    # No density normalization is assumed for native or derived grids.
    unit = "eV" if kind == "locpot" else "ELF" if kind == "elfcar" else "raw"
    maximum = float(np.max(np.abs(data[0].ravel()[::max(1, size // 100000)])))
    level = max(1.e-8, maximum * (.5 if unit == "ELF" else .1))
    frame.update(label=field, bonds=[])
    grid = dict(name=Path(name).name, comment=field, shape=shape, origin=np.zeros(3),
                steps=np.asarray(frame["cell"]) / np.asarray(shape)[:, None], atoms=frame["atoms"],
                data=data, field="vasp", unit=unit, dataset_ids=None, initial_level=level)
    return dict(name=name, type="VASP " + field, cube=grid, frames=frames, defaultFrame=0,
                charge=None, mult=None, parse_note=Message(
                    "网格按文件顺序读入，保留原值，不推断自旋通道。",
                    "Grids use file order and original values. Spin channels are not inferred."))


def read_materials(text, name, kind, to_z, to_symbol, molecular_bonds):
    path = Path(name)
    if kind in GRID_NAMES:
        return read_grid(text, name, kind, to_z)
    if kind in ("poscar", "contcar", "xdatcar"):
        frames, note = read_vasp_positions(text, path, to_z, kind == "xdatcar")
    elif kind == "outcar":
        frames, note = read_outcar(text, to_z)
    elif kind == "vasprun":
        frames, note = read_vasprun(text, to_z)
    elif kind in ("car", "arc"):
        frames, note = read_biosym(text, to_z)
    elif kind == "xtd" and (archive := path.with_suffix(".arc")).is_file():
        frames, note = read_biosym(archive.read_text(encoding="utf-8-sig", errors="replace"), to_z)
        for item in frames:
            item["line"] = None  # Coordinates are in the companion file, not the XTD text.
    else:
        frames, note = read_xsd(text, to_z)
        if kind == "xtd":
            note = Message("未找到同名 ARC，只显示 XTD 中保存的结构。%s",
                           "No matching ARC was found. Only the structure stored in the XTD is displayed. %s") % (note or "")
    if not frames:
        raise ValueError(Message("文件未包含完整的结构坐标。", "The file contains no complete structures."))
    for index, item in enumerate(frames, 1):
        item.setdefault("label", f"Step {index}")
        if "bonds" not in item:
            if "cell" in item:
                # Use geometry only and avoid a quadratic scan on every step of a long trajectory.
                item["bonds"] = []
                item["bond_orders"] = []
                if len(item["atoms"]) ** 2 * len(frames) <= 4000000:
                    from chemview_crystal import contacts
                    points = np.asarray(item["atoms"])
                    item["bonds"] = contacts(points[:, 1:], points[:, 0].astype(int))
            else:
                item["bonds"] = molecular_bonds(item["atoms"])
    counts = Counter(item[0] for item in frames[-1]["atoms"])
    formula = " ".join(f"{to_symbol[z]}{count}" for z, count in counts.items())
    vasp = kind in ("poscar", "contcar", "xdatcar", "outcar", "vasprun")
    return {"name": name, "type": f"VASP {kind.upper()}" if vasp else f"Materials Studio {kind.upper()}",
            "frames": frames, "defaultFrame": len(frames) - 1, "stoich": formula, "method": "",
            "charge": None, "mult": None, "parse_note": note,
            "energy_kind": "VASP free energy (TOTEN)" if kind in ("outcar", "vasprun") else ""}

