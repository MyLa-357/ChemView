"""Periodic geometry for the crystal viewer. Cells are row vectors in angstroms."""
from itertools import combinations, product
import math
import numpy as np
import gemmi

from chemview_i18n import Message
from chemview_materials import valid_cell


def cell_parameters(cell):
    rows = valid_cell(cell)
    lengths = np.linalg.norm(rows, axis=1)
    axes = rows / lengths[:, None]
    angles = [math.degrees(math.acos(np.clip(axes[i] @ axes[j], -1., 1.)))
              for i, j in ((1, 2), (0, 2), (0, 1))]
    return (*lengths, *angles)


def read_cif(text, name, make_bonds):
    """Leave input sites in source order. Expand symmetry only for Crystal Studio."""
    try:
        blocks = gemmi.cif.read_string(text.lstrip("\ufeff"))
        frames = []
        for block in blocks:
            cartesian = not block.find_values("_atom_site_fract_x")
            if cartesian and (not block.find_values("_atom_site_Cartn_x") or not block.find_value("_cell_length_a")):
                continue
            parameters = []
            for key in ("_cell_length_a", "_cell_length_b", "_cell_length_c",
                        "_cell_angle_alpha", "_cell_angle_beta", "_cell_angle_gamma"):
                value = gemmi.cif.as_number(block.find_value(key) or "?")
                if not math.isfinite(value) or value <= 0 or ("angle" in key and value >= 180):
                    raise ValueError(Message("CIF 晶胞参数缺失或无效。", "Missing or invalid CIF cell parameters."))
                parameters.append(value)
            if cartesian:
                # A custom coordinate transformation must not be replaced with a conventional one.
                if any(block.find_values("_atom_sites_" + key) for key in
                       ("Cartn_tran_matrix_11", "Cartn_tran_vector_1", "fract_tran_matrix_11", "fract_tran_vector_1")):
                    continue
                columns = [block.find_loop("_atom_site_Cartn_" + axis) for axis in "xyz"]
                if not all(columns) or len(set(map(len, columns))) != 1:
                    raise ValueError(Message("CIF 直角坐标不完整。", "Incomplete Cartesian CIF coordinates."))
                coords = np.array([[gemmi.cif.as_number(v) for v in col] for col in columns]).T
                basis = valid_cell(np.asarray(gemmi.UnitCell(*parameters).orth.mat.tolist()).T)
                fractional = coords @ np.linalg.inv(basis)
                tags = ["_atom_site_fract_" + axis for axis in "xyz"]
                columns[0].get_loop().add_columns(tags, "?")
                for tag, values in zip(tags, fractional.T):
                    column = block.find_values(tag)
                    for i, v in enumerate(values):
                        column[i] = f"{v:.17g}"
            structure = gemmi.make_small_structure_from_block(block)
            cell = valid_cell(np.asarray(structure.cell.orth.mat.tolist()).T)
            n = len(structure.sites)
            if not n or n != len(block.find_values("_atom_site_fract_x")):
                raise ValueError(Message("CIF 原子位点不完整。", "Incomplete CIF atom sites."))
            for axis in "xyz":
                column = block.find_values("_atom_site_fract_" + axis)
                if len(column) != n or not all(math.isfinite(gemmi.cif.as_number(x)) for x in column):
                    raise ValueError(Message("CIF 中有缺失坐标。", "Some CIF coordinates are missing."))
            atoms = []
            for site in structure.sites:
                z = site.element.atomic_number
                if not z or not np.isfinite(site.fract.tolist()).all():
                    raise ValueError(Message("无法识别 CIF 位点 %s。", "Unrecognized CIF site %s.") % site.label)
                atoms.append([z, *(site.fract.tolist() @ cell).tolist()])
            group = structure.spacegroup
            reason = ""
            if (not group and (structure.spacegroup_hm or structure.spacegroup_hall or
                               structure.spacegroup_number or structure.symops)) or structure.check_spacegroup():
                reason = Message("无法确认 CIF 对称操作，请核对原文件的空间群。",
                                 "Ambiguous CIF symmetry. Check the original space group.")
            elif group and not structure.cell.is_compatible_with_spacegroup(group):
                reason = Message("晶胞与空间群不兼容。", "The space group is incompatible with the cell.")
            elif n * (len(structure.cell.images) + 1) > 50000:
                reason = Message("展开后的等价位点超过 50000 个。", "More than 50,000 equivalent sites.")
            frame = dict(label=Message("%s · 不对称单元", "%s · Asymmetric unit") % block.name,
                         energy=None, line=None, atoms=atoms, bonds=make_bonds(atoms) if n <= 5000 else [],
                         cell=cell.tolist(), space_group=group.xhm() if group else "",
                         crystal_error=reason)
            if not reason:
                sites = structure.get_all_unit_cell_sites()
                frame["crystal_sites"] = [[s.element.atomic_number, *s.fract.tolist(), s.occ] for s in sites]
                frame["occupancies"] = [s.occ for s in structure.sites]
                if (any(not math.isfinite(s.occ) or not 0 <= s.occ <= 1 for s in sites)
                        or any(not math.isfinite(gemmi.cif.as_number(val))
                               for val in block.find_values("_atom_site_occupancy"))):
                    frame["crystal_error"] = Message("请先核对 CIF 占有率。", "Check the CIF occupancies first.")
                else:
                    scene = vesta_scene(cell, frame["crystal_sites"])
                    if scene is not None:
                        frame.update(label=Message("%s · 晶胞", "%s · Unit cell") % block.name,
                                     atoms=scene["atoms"], bonds=scene["bonds"], vesta_scene=True)
            frames.append(frame)
        if frames:
            first = frames[0]
            note = first["crystal_error"] or (Message(
                "已按对称性展开晶胞，含界面原子与近邻连线；「晶体工作台」可扩胞、显示晶面与配位多面体。",
                "Cell expanded by symmetry, with boundary atoms and contacts; Crystal Studio adds supercells, planes and polyhedra.")
                if first.get("vesta_scene") else Message(
                "工作台保留原始位点。点击「晶体工作台」按对称性展开。",
                "Source sites retained. Open Crystal Studio to view symmetry equivalents."))
            return dict(name=name, type="CIF", frames=frames, defaultFrame=0, charge=None, mult=None,
                        parse_note=note)
    except RuntimeError as exc:
        raise ValueError(str(exc)) from exc
    return None  # Cartesian CIF uses the molecular reader.


def unit_sites(frame):
    if frame.get("crystal_error"):
        raise ValueError(frame["crystal_error"])
    cell = valid_cell(frame["cell"])
    if "crystal_sites" in frame:
        sites = np.asarray(frame["crystal_sites"], dtype=float)
    else:
        source = np.asarray(frame["atoms"], dtype=float)
        sites = np.column_stack((source[:, 0], source[:, 1:4] @ np.linalg.inv(cell),
                                 np.ones(len(source))))
    if (not np.isfinite(sites).all() or (sites[:, 0] < 1).any() or (sites[:, 0] > 118).any()
            or (sites[:, 4] < 0).any() or (sites[:, 4] > 1).any()):
        raise ValueError(Message("晶胞位点或占有率无效。", "Invalid atomic sites or occupancies."))
    sites[:, 1:4] %= 1.
    sites[:, 1:4][sites[:, 1:4] > 1 - 1e-10] = 0.
    return sites


def repeat_sites(sites, repeats, boundary=False):
    count = math.prod(repeats) * len(sites)
    if count > 6000:
        raise ValueError(Message("预览最多 6000 个位点，请减小扩胞倍数。",
                                 "Preview limited to 6,000 sites. Reduce the repetitions."))
    shifts = list(product(*(range(int(n)) for n in repeats)))
    result = np.tile(sites, (len(shifts), 1))
    result[:, 1:4] += np.repeat(shifts, len(sites), axis=0)
    if boundary:
        for i, n in enumerate(repeats, 1):
            low, high = (0., 1.) if boundary is True else boundary[i-1]
            left = result[result[:, i] - n >= low - 1.e-9].copy()
            right = result[result[:, i] <= high - 1 + 1.e-9].copy()
            left[:, i] -= n
            right[:, i] += n
            if len(result) + len(left) + len(right) > 7000:
                raise ValueError(Message("边界位点过多，请减小扩胞倍数。", "Too many boundary sites. Reduce repeats."))
            result = np.vstack((result, left, right))
    result[:, 1:4] /= repeats
    return result


def contacts(xyz, zs, rules=(), skip_metal_pairs=False):
    """Draw geometric contacts. A zero element in a VESTA pair rule means XX (any)."""
    edges = []
    radii = np.array([gemmi.Element(int(z)).covalent_r for z in zs])
    metals = np.array([gemmi.Element(int(z)).is_metal for z in zs]) if skip_metal_pairs and not rules else None
    for start in range(0, len(xyz), 64):
        sl = slice(start, start + 64)
        d2 = sum((xyz[sl, i, None] - xyz[None, :, i]) ** 2 for i in range(3))
        if rules:
            near = np.zeros_like(d2, dtype=bool)
            for first, second, low, high in rules:
                x, y = (zs == first) | (first == 0), (zs == second) | (second == 0)
                mask = (x[sl, None] & y[None, :]) | (y[sl, None] & x[None, :])
                near |= mask & (d2 > 1.e-10) & (d2 >= low*low) & (d2 <= high*high)
        else:
            near = (d2 > .16) & (d2 < (1.18 * (radii[sl, None] + radii[None, :])) ** 2)
            if metals is not None:
                near &= ~(metals[sl, None] & metals[None, :])
        a, b = np.nonzero(near)
        edges.extend((int(i + start), int(j)) for i, j in zip(a, b) if i + start < j)
        if len(edges) > 35000:
            raise ValueError(Message("连接过多，请关闭近邻连线。", "Too many contacts. Disable contact lines."))
    return edges


def scene_frame(cell, sites, repeats, boundary, bonds, colors=None, rules=(), skip_metal_pairs=False):
    points = repeat_sites(np.column_stack((sites, np.arange(len(sites)))), repeats, boundary)
    matrix = np.asarray(repeats)[:, None] * cell
    xyz = points[:, 1:4] @ matrix
    zs = points[:, 0].astype(int)
    edges = contacts(xyz, zs, rules, skip_metal_pairs) if bonds else []
    result = dict(cell=matrix.tolist(), atoms=[[int(z), *r] for z, r in zip(zs, xyz.tolist())],
                  label=" × ".join(map(str, repeats)), bonds=edges, bond_orders=[], energy=None)
    if colors and len(colors) == len(sites):
        result["atom_colors"] = [colors[int(i)] for i in points[:, -1]]
    return result


def vesta_scene(cell, crystal_sites):
    """Default view like VESTA: one cell with boundary atoms and contact sticks.

    Fall back to a bond-less scene, then to None (caller keeps source sites),
    so oversized cells never block opening the file.
    """
    sites = np.asarray(crystal_sites, dtype=float)
    sites[:, 1:4] %= 1.
    sites[:, 1:4][sites[:, 1:4] > 1 - 1e-10] = 0.
    for bonds in (True, False):
        try:
            return scene_frame(cell, sites, (1, 1, 1), True, bonds, skip_metal_pairs=True)
        except ValueError:
            continue
    return None


def plane_section(cell, repeats, hkl, offset=0.):
    """Section normal uses the reciprocal basis. Offset measured in interplanar spacings."""
    hkl = np.asarray(hkl, float)
    if not np.any(hkl):
        raise ValueError(Message("晶面指数不能全为零。", "Miller indices cannot all be zero."))
    g = np.linalg.solve(cell, hkl)
    d = 1. / np.linalg.norm(g)
    corners = np.array(list(product((0, 1), repeat=3))) * repeats
    values = (corners - np.asarray(repeats) / 2) @ hkl - offset
    vertices = []
    for i in range(8):
        for bit in (1, 2, 4):
            if i & bit:
                continue
            j = i | bit
            if abs(values[i] - values[j]) < 1e-12:
                continue
            t = values[i] / (values[i] - values[j])
            if 0 <= t <= 1:
                point = (corners[i] + t * (corners[j] - corners[i])) @ cell
                if all(np.linalg.norm(point - q) > 1e-8 for q in vertices):
                    vertices.append(point)
    if len(vertices) < 3:
        raise ValueError(Message("晶面未穿过当前范围，请减小偏移。", "Plane outside the view. Reduce the offset."))
    return ordered_face(np.asarray(vertices), g * d), d, g * d


def ordered_face(vertices, normal):
    relative = vertices - vertices.mean(axis=0)
    x = relative[0] / np.linalg.norm(relative[0])
    y = np.cross(normal, x)
    return vertices[np.argsort(np.arctan2(relative @ y, relative @ x))]


def hull_faces(points):
    """Supporting planes of a small coordination shell, merging coplanar vertices."""
    if len(points) < 4 or np.linalg.matrix_rank(points[1:] - points[0], tol=1e-6) < 3:
        return []
    faces = {}
    for a, b, c in combinations(points, 3):
        normal = np.cross(b - a, c - a)
        length = np.linalg.norm(normal)
        if length < 1e-8:
            continue
        normal /= length
        heights = (points - a) @ normal
        if heights.min() < -1e-6 and heights.max() > 1e-6:
            continue
        ids = tuple(np.flatnonzero(np.abs(heights) <= 1e-6))
        if ids not in faces:
            faces[ids] = ordered_face(points[list(ids)], normal)
    return list(faces.values())


def coordination(cell, sites, repeats, center, ligand, cutoff):
    """Search translated images in reciprocal-axis bounds, including non-orthogonal cells."""
    centers = sites[sites[:, 0] == center, 1:4]
    others = sites[sites[:, 0] == ligand, 1:4]
    bounds = np.ceil(cutoff * np.linalg.norm(np.linalg.inv(cell), axis=0)).astype(int)
    if math.prod(2 * int(n) + 1 for n in bounds) * len(others) * len(centers) > 4000000:
        raise ValueError(Message("邻域过大，请缩小截断距离。", "Large neighbor search. Reduce the cutoff."))
    shifts = np.array(list(product(*(range(-n, n + 1) for n in bounds))))
    images = (others[:, None, :] + shifts).reshape(-1, 3)
    translations = np.array(list(product(*(range(n) for n in repeats)))) @ cell
    faces, numbers = [], []
    for point in centers:
        delta = (images - point) @ cell
        dist = np.linalg.norm(delta, axis=1)
        neighbors = delta[(dist <= cutoff + 1.e-8) & (dist > 1.e-6)]
        numbers.append(len(neighbors))
        if len(neighbors) > 16:
            raise ValueError(Message("单中心超过 16 个近邻，请缩短距离。", "More than 16 neighbors. Reduce the cutoff."))
        shell = hull_faces(neighbors)
        if len(faces) + len(shell) * len(translations) > 8000:
            raise ValueError(Message("多面体过多，请减小扩胞倍数。", "Too many faces. Reduce repeats."))
        faces.extend(face + shift + point @ cell for shift in translations for face in shell)
    return faces, sorted(set(numbers))


def cif_text(cell, sites, repeats=(1, 1, 1)):
    """Portable P1 snapshot, with no duplicate boundary atoms."""
    values = cell_parameters(np.array(repeats)[:, None] * cell)
    lines = ["data_ChemView", "_space_group_name_H-M_alt 'P 1'", "_space_group_IT_number 1"]
    for key, value in zip(("length_a", "length_b", "length_c", "angle_alpha", "angle_beta", "angle_gamma"), values):
        lines.append(f"_cell_{key} {value:.16g}")
    lines.extend(["loop_", "_atom_site_label", "_atom_site_type_symbol", "_atom_site_fract_x",
                  "_atom_site_fract_y", "_atom_site_fract_z", "_atom_site_occupancy"])
    for i, (z, *coords) in enumerate(repeat_sites(sites, repeats), 1):
        symbol = gemmi.Element(int(z)).name
        lines.append(f"{symbol}{i} {symbol} " + " ".join(f"{x:.16g}" for x in coords))
    return "\n".join(lines) + "\n"


def powder(cell, sites, wavelength, low, high):
    """Kinematic X-ray stick pattern. Count the full reciprocal sphere, with LP correction."""
    if not (0 < low < high < 180 and wavelength > 0):
        raise ValueError(Message("请检查波长与衍射角范围。", "Check the wavelength and angle range."))
    unit = gemmi.UnitCell(*cell_parameters(cell))
    dmin, dmax = (wavelength / (2 * math.sin(math.radians(a / 2))) for a in (high, low))
    bound = math.prod(2 * n + 1 for n in unit.get_hkl_limits(dmin))
    if bound > 1500000 or bound * len(sites) > 100000000:
        raise ValueError(Message("反射数过多，请减小 2θ 上限。", "Too many reflections. Reduce maximum 2θ."))
    model = gemmi.SmallStructure()
    model.cell = unit
    for z, x, y, zc, occ in sites:
        atom = gemmi.SmallStructure.Site()
        atom.element = gemmi.Element(int(z))
        if atom.element.it92 is None:
            raise ValueError(Message("缺少 %s 的散射因子。", "Missing scattering factors for %s.") % atom.element.name)
        atom.fract = gemmi.Fractional(x, y, zc)
        atom.occ = occ
        model.add_site(atom)
    calc = gemmi.StructureFactorCalculatorX(unit)
    hkls = gemmi.make_miller_array(unit, gemmi.SpaceGroup(1), dmin, dmax, unique=False)
    merged = {}
    for hkl, d in zip(hkls.tolist(), unit.calculate_d_array(hkls)):
        theta = math.asin(wavelength / (2 * d))
        position = math.degrees(2 * theta)
        lp = (1 + math.cos(2 * theta) ** 2) / (math.sin(theta) ** 2 * math.cos(theta))
        intensity = abs(calc.calculate_sf_from_small_structure(model, hkl)) ** 2 * lp
        key = round(position, 6)
        row = merged.setdefault(key, [position, d, 0., tuple(hkl)])
        row[2] += intensity
        row[3] = max(row[3], tuple(hkl))
    maximum = max((row[2] for row in merged.values()), default=0.)
    if not maximum:
        return []
    return [(x, d, 100. * intensity / maximum, indices)
            for x, d, intensity, indices in sorted(merged.values()) if intensity >= maximum * 1.e-5]
