#!/usr/bin/env python3
"""Small structure readers for SDF, Tripos MOL2 and CIF.

These readers intentionally depend only on the Python standard library.  They
extract connectivity and coordinates for ChemView's molecular viewport; they
do not attempt to replace a chemistry toolkit for property prediction.
"""

from __future__ import annotations

import math
import os
import re
import shlex

from chemview_bonds import SOLID_DASH
from chemview_i18n import Message

EXTENSIONS = (".pdb", ".mol", ".sdf", ".mol2", ".cif")
KINDS = {".pdb": "PDB", ".mol": "MOL", ".sdf": "SDF", ".mol2": "MOL2", ".cif": "CIF"}


def file_kind(name):
    return KINDS.get(os.path.splitext(str(name))[1].lower())


def _error(kind, detail):
    return ValueError(Message("无法读取 %s 结构：%s", "Could not read the %s structure: %s")
                      % (kind, detail))


def _number(value):
    """Parse a CIF number with an optional standard uncertainty, e.g. 1.234(5)."""
    text = re.sub(r"\([^)]*\)", "", str(value).strip())
    try:
        return float(text)
    except ValueError as exc:
        raise ValueError(Message("无效的数值 %s", "Invalid number %s") % value) from exc


def _element(symbol, z_from_symbol):
    text = re.sub(r"[^A-Za-z]", "", str(symbol))
    if not text:
        return 0
    # Labels such as C1, Fe2, OW are common in CIF files.
    match = re.match(r"[A-Z][a-z]?", text)
    if not match:
        text = text[:1].upper() + text[1:].lower()
        return z_from_symbol(text)
    return z_from_symbol(match.group(0))


def _frame(atoms, bonds, label, line=1, make_bonds=None):
    atoms = [[int(z), float(x), float(y), float(zz)] for z, x, y, zz in atoms]
    frame = {
        "label": label,
        "energy": None,
        "scfLine": None,
        "line": line,
        "atoms": atoms,
    }
    if bonds is None:
        frame["bonds"] = make_bonds(atoms)
    else:
        pairs = {(min(a, b), max(a, b)): order for a, b, order in bonds if 0 <= a < len(atoms)
                 and 0 <= b < len(atoms) and a != b}
        frame["bonds"] = [list(pair) for pair in pairs]
        frame["bond_orders"] = [[a, b, order] for (a, b), order in pairs.items() if order != 1]
    return frame


def _result(name, kind, frames):
    return {
        "name": name,
        "type": kind,
        "frames": frames,
        "defaultFrame": 0,
        "charge": None,
        "mult": None,
    }


# ---------------------------------------------------------------------------
# MOL / SDF
# ---------------------------------------------------------------------------

def _mol_v2000(lines, z_from_symbol, make_bonds, label=None, offset=0):
    if len(lines) < 4:
        raise ValueError(Message("MOL 文件缺少原子计数行", "The MOL file has no counts line"))
    counts = lines[3]
    try:
        n_atoms = int(counts[0:3])
        n_bonds = int(counts[3:6])
    except ValueError as exc:
        raise ValueError(Message("MOL 计数行格式错误", "Invalid MOL counts line")) from exc
    if n_atoms <= 0 or len(lines) < 4 + n_atoms + n_bonds:
        raise ValueError(Message("MOL 原子块不完整", "Incomplete MOL atom block"))
    atoms = []
    for line in lines[4:4 + n_atoms]:
        try:
            x, y, z = float(line[0:10]), float(line[10:20]), float(line[20:30])
        except ValueError as exc:
            raise ValueError(Message("MOL 坐标格式错误", "Invalid MOL coordinates")) from exc
        symbol = line[31:34].strip() or line[30:34].strip()
        atoms.append([_element(symbol, z_from_symbol), x, y, z])
    bonds = []
    for line in lines[4 + n_atoms:4 + n_atoms + n_bonds]:
        try:
            a, b = int(line[0:3]) - 1, int(line[3:6]) - 1
        except ValueError as exc:
            raise ValueError(Message("MOL 键连接表格式错误", "Invalid MOL bond block")) from exc
        if 0 <= a < n_atoms and 0 <= b < n_atoms:
            order = {"2": 2, "3": 3, "4": SOLID_DASH}.get(line[6:9].strip(), 1)
            bonds.append((a, b, order))
    return _frame(atoms, bonds, label or Message("MOL 结构", "MOL structure"), offset + 1, make_bonds)


def _mol_v3000(lines, z_from_symbol, make_bonds, label=None, offset=0):
    atoms, bonds, atom_ids = [], [], {}
    in_atoms = in_bonds = False
    for line in lines:
        text = line.strip()
        if "BEGIN ATOM" in text:
            in_atoms, in_bonds = True, False
        elif "END ATOM" in text:
            in_atoms = False
        elif "BEGIN BOND" in text:
            in_atoms, in_bonds = False, True
        elif "END BOND" in text:
            in_bonds = False
        elif in_atoms and "V30" in text:
            parts = text.split()[2:]
            if len(parts) >= 5:
                try:
                    atom = [_element(parts[1], z_from_symbol), float(parts[2]), float(parts[3]), float(parts[4])]
                    atom_ids[int(parts[0])] = len(atoms)
                    atoms.append(atom)
                except ValueError:
                    continue
        elif in_bonds and "V30" in text:
            parts = text.split()[2:]
            if len(parts) >= 4:
                try:
                    a, b = atom_ids[int(parts[2])], atom_ids[int(parts[3])]
                except (ValueError, KeyError):
                    continue
                order = {"2": 2, "3": 3, "4": SOLID_DASH}.get(parts[1], 1)
                bonds.append((a, b, order))
    if not atoms:
        raise ValueError(Message("MOL V3000 原子块为空", "Empty MOL V3000 atom block"))
    return _frame(atoms, bonds, label or Message("MOL 结构", "MOL structure"), offset + 1, make_bonds)


def read_mol(text, name, z_from_symbol, make_bonds, *, sdf=False):
    kind = "SDF" if sdf else "MOL"
    records = []
    current = []
    for line in text.splitlines():
        if line.strip() == "$$$$":
            records.append(current)
            current = []
        else:
            current.append(line)
    if current and any(part.strip() for part in current):
        records.append(current)
    if not records:
        records = [text.splitlines()]
    frames = []
    for index, record in enumerate(records):
        while record and not record[0].strip():
            record = record[1:]
        if not record:
            continue
        label = record[0].strip() or (Message("SDF 记录 %d", "SDF record %d") % (index + 1))
        if len(record) > 3 and "V3000" in record[3]:
            frame = _mol_v3000(record, z_from_symbol, make_bonds, label, index)
        else:
            frame = _mol_v2000(record, z_from_symbol, make_bonds, label, index)
        frames.append(frame)
    if not frames:
        raise _error(kind, Message("没有可读取的记录", "No readable record"))
    return _result(name, kind, frames)


# ---------------------------------------------------------------------------
# Tripos MOL2
# ---------------------------------------------------------------------------

def read_mol2(text, name, z_from_symbol, make_bonds):
    lines = text.splitlines()
    atoms, bonds, atom_ids = [], None, {}
    section = None
    for line in lines:
        stripped = line.strip()
        if stripped.startswith("@<TRIPOS>"):
            section = stripped[9:].upper()
            if section == "BOND" and bonds is None:
                bonds = []
            continue
        if not stripped or stripped.startswith("#"):
            continue
        if section == "ATOM":
            parts = stripped.split()
            if len(parts) < 5:
                continue
            try:
                atom = [_element(parts[5] if len(parts) > 5 else parts[1], z_from_symbol),
                        float(parts[2]), float(parts[3]), float(parts[4])]
                atom_ids[int(parts[0])] = len(atoms)
                atoms.append(atom)
            except ValueError:
                continue
        elif section == "BOND":
            parts = stripped.split()
            if len(parts) >= 3:
                try:
                    a, b = atom_ids[int(parts[1])], atom_ids[int(parts[2])]
                except (ValueError, KeyError):
                    continue
                kind = parts[3].lower() if len(parts) > 3 else "1"
                if kind != "nc":
                    bonds.append((a, b, {"2": 2, "3": 3, "ar": SOLID_DASH}.get(kind, 1)))
    if not atoms:
        raise _error("MOL2", Message("没有找到 @<TRIPOS>ATOM 记录", "No @<TRIPOS>ATOM records"))
    frame = _frame(atoms, bonds, Message("MOL2 结构", "MOL2 structure"), 1, make_bonds)
    return _result(name, "MOL2", [frame])


# ---------------------------------------------------------------------------
# Crystallographic Information File
# ---------------------------------------------------------------------------

def _cif_tags(text):
    tags = {}
    for match in re.finditer(r"^\s*(_\S+)\s+(.+?)\s*$", text, re.MULTILINE):
        tags.setdefault(match.group(1).lower(), match.group(2).strip())
    return tags


def _cell_matrix(tags):
    try:
        a = _number(tags["_cell_length_a"])
        b = _number(tags["_cell_length_b"])
        c = _number(tags["_cell_length_c"])
        alpha = math.radians(_number(tags["_cell_angle_alpha"]))
        beta = math.radians(_number(tags["_cell_angle_beta"]))
        gamma = math.radians(_number(tags["_cell_angle_gamma"]))
    except KeyError:
        return None
    ca, cb, cg = math.cos(alpha), math.cos(beta), math.cos(gamma)
    sg = math.sin(gamma)
    if abs(sg) < 1e-8:
        return None
    volume = a * b * c * math.sqrt(max(0.0, 1 - ca * ca - cb * cb - cg * cg + 2 * ca * cb * cg))
    return (
        (a, 0.0, 0.0),
        (b * cg, b * sg, 0.0),
        (c * cb, c * (ca - cb * cg) / sg, volume / (a * b * sg)),
    )


def read_cif(text, name, z_from_symbol, make_bonds):
    tags = _cif_tags(text)
    lines = text.splitlines()
    rows, headers = [], []
    index = 0
    while index < len(lines):
        line = lines[index]
        if not line.strip().lower().startswith("loop_"):
            index += 1
            continue
        headers = []
        index += 1
        while index < len(lines) and lines[index].strip().startswith("_"):
            headers.append(lines[index].strip().split()[0].lower())
            index += 1
        if not any(h.startswith("_atom_site_") for h in headers):
            continue
        while index < len(lines):
            raw = lines[index]
            stripped = raw.strip()
            if not stripped or stripped.startswith(("loop_", "data_", "_")) or stripped.startswith(";"):
                break
            try:
                parts = shlex.split(raw, comments=True)
            except ValueError:
                parts = stripped.split()
            if len(parts) == len(headers):
                rows.append(parts)
            index += 1
    if not rows:
        raise _error("CIF", Message("没有找到 _atom_site 数据", "No _atom_site data found"))

    def column(*names):
        for name_ in names:
            if name_ in headers:
                return headers.index(name_)
        return None

    cx = column("_atom_site_cartn_x", "_atom_site_fract_x")
    cy = column("_atom_site_cartn_y", "_atom_site_fract_y")
    cz = column("_atom_site_cartn_z", "_atom_site_fract_z")
    if cx is None or cy is None or cz is None:
        raise _error("CIF", Message("缺少原子坐标列", "Missing atom coordinate columns"))
    fractional = headers[cx].endswith("fract_x")
    cell = _cell_matrix(tags) if fractional else None
    if fractional and cell is None:
        raise _error("CIF", Message("分数坐标需要晶胞参数", "Fractional coordinates require cell parameters"))
    symbol_col = column("_atom_site_type_symbol", "_atom_site_label", "_atom_site_atom_name")
    atoms = []
    for row in rows:
        try:
            x, y, z = _number(row[cx]), _number(row[cy]), _number(row[cz])
        except ValueError:
            continue
        if fractional:
            cart = tuple(x * cell[k][0] + y * cell[k][1] + z * cell[k][2] for k in range(3))
        else:
            cart = (x, y, z)
        symbol = row[symbol_col] if symbol_col is not None else ""
        atoms.append([_element(symbol, z_from_symbol), *cart])
    if not atoms:
        raise _error("CIF", Message("没有可读取的原子", "No readable atoms"))
    frame = _frame(atoms, None, Message("CIF 结构（不对称单元）", "CIF structure (asymmetric unit)"),
                   1, make_bonds)
    return _result(name, "CIF", [frame])


# ---------------------------------------------------------------------------
# SMILES
# ---------------------------------------------------------------------------

_SMILES_ATOMS = {"B", "C", "N", "O", "P", "S", "F", "Cl", "Br", "I"}
_AROMATIC = {"b", "c", "n", "o", "p", "s"}
_BOND_TARGET = {"-": 1.48, "=": 1.33, "#": 1.20, ":": 1.40, "/": 1.48, "\\": 1.48}


def _smiles_tokens(text):
    tokens = []
    i = 0
    while i < len(text):
        ch = text[i]
        if ch.isspace():
            i += 1
        elif ch in "-=#:/\\()":
            tokens.append(ch)
            i += 1
        elif ch == "[":
            end = text.find("]", i + 1)
            if end < 0:
                raise ValueError(Message("SMILES 括号未闭合", "Unclosed SMILES bracket"))
            tokens.append(text[i:end + 1])
            i = end + 1
        elif ch == "%":
            if i + 2 >= len(text) or not text[i + 1:i + 3].isdigit():
                raise ValueError(Message("SMILES 环编号格式错误", "Invalid SMILES ring number"))
            tokens.append(text[i:i + 3])
            i += 3
        elif ch.isdigit():
            tokens.append(ch)
            i += 1
        elif text[i:i + 2] in ("Cl", "Br"):
            tokens.append(text[i:i + 2])
            i += 2
        elif ch in _AROMATIC or ch in _SMILES_ATOMS:
            tokens.append(ch)
            i += 1
        else:
            raise ValueError(Message("不支持的 SMILES 字符 %s", "Unsupported SMILES character %s") % ch)
    return tokens


def _bracket_symbol(token, z_from_symbol):
    body = token[1:-1]
    match = re.search(r"[A-Z][a-z]?", body)
    if not match:
        match = re.search(r"[a-z]", body)
    return _element(match.group(0) if match else "C", z_from_symbol)


def smiles_graph(smiles, z_from_symbol):
    """Read explicit atoms and connectivity without computing a 2D layout."""
    tokens = _smiles_tokens(smiles)
    atoms, bonds, rings, branches = [], [], {}, []
    current = None
    pending_bond = None
    for token in tokens:
        if token == "(":
            branches.append((current, pending_bond))
            continue
        if token == ")":
            if not branches:
                raise ValueError(Message("SMILES 括号不匹配", "Unmatched SMILES branch"))
            current, pending_bond = branches.pop()
            continue
        if token in _BOND_TARGET:
            pending_bond = token
            continue
        if token.startswith("%") or token.isdigit():
            ring = token[1:] if token.startswith("%") else token
            if current is None:
                raise ValueError(Message("SMILES 环编号位置错误", "Misplaced SMILES ring number"))
            if ring in rings:
                other, order = rings.pop(ring)
                bonds.append([other, current, order or pending_bond or "-"])
            else:
                rings[ring] = (current, pending_bond)
            pending_bond = None
            continue
        if token.startswith("["):
            symbol = _bracket_symbol(token, z_from_symbol)
        elif token in _AROMATIC:
            symbol = _element(token.upper(), z_from_symbol)
        else:
            symbol = _element(token, z_from_symbol)
        if not symbol:
            raise ValueError(Message("无法识别的 SMILES 原子 %s", "Unrecognized SMILES atom %s") % token)
        idx = len(atoms)
        atoms.append(symbol)
        if current is not None:
            bonds.append([current, idx, pending_bond or "-"])
        current = idx
        pending_bond = None
    if rings:
        raise ValueError(Message("SMILES 环编号未闭合", "Unclosed SMILES ring"))
    if branches:
        raise ValueError(Message("SMILES 括号不匹配", "Unmatched SMILES branch"))
    if not atoms:
        raise ValueError(Message("SMILES 中没有原子", "No atoms in SMILES"))
    return atoms, bonds


def parse_smiles(smiles, z_from_symbol, make_bonds, label=None):
    """Parse a SMILES string, including ring-closure digits."""
    atoms, bonds = smiles_graph(smiles, z_from_symbol)
    coords = _smiles_layout(atoms, bonds)
    orders = {"=": 2, "#": 3, ":": SOLID_DASH}
    return _frame(coords, [(a, b, orders.get(order, 1)) for a, b, order in bonds],
                  label or Message("SMILES 结构（二维布局）", "SMILES structure (2D layout)"),
                  1, make_bonds)


def _smiles_layout(atoms, bonds, make_bonds=None):
    """A deterministic, dependency-free 2D layout with light bond relaxation."""
    n = len(atoms)
    if n == 1:
        return [[atoms[0], 0.0, 0.0, 0.0]]
    neighbours = [[] for _ in range(n)]
    for a, b, order in bonds:
        if 0 <= a < n and 0 <= b < n:
            neighbours[a].append(b)
            neighbours[b].append(a)
    position = [[0.0, 0.0] for _ in range(n)]
    visited = [False] * n
    queue = [0]
    visited[0] = True
    while queue:
        node = queue.pop(0)
        children = [j for j in neighbours[node] if not visited[j]]
        count = len(children)
        for k, child in enumerate(children):
            visited[child] = True
            position[child][0] = position[node][0] + 1.42
            position[child][1] = position[node][1] + (k - (count - 1) / 2.0) * 1.35
            queue.append(child)
    for k in range(n):
        if not visited[k]:  # disconnected fragment
            position[k] = [1.42 * (k % 3), 1.6 * (k // 3)]
    for _ in range(160):
        for a, b, order in bonds:
            if not (0 <= a < n and 0 <= b < n):
                continue
            dx = position[b][0] - position[a][0]
            dy = position[b][1] - position[a][1]
            dist = math.hypot(dx, dy)
            if dist < 1e-6:
                dx, dy, dist = 1.0, 0.0, 1.0
            target = _BOND_TARGET.get(order, 1.48)
            shift = 0.45 * (dist - target) / dist
            position[a][0] += dx * shift
            position[a][1] += dy * shift
            position[b][0] -= dx * shift
            position[b][1] -= dy * shift
        if n <= 120:
            for i in range(n):
                for j in range(i + 2, n):
                    if j in neighbours[i]:
                        continue
                    dx = position[j][0] - position[i][0]
                    dy = position[j][1] - position[i][1]
                    dist = math.hypot(dx, dy)
                    if 1e-6 < dist < 2.1:
                        push = 0.06 * (2.1 - dist) / dist
                        position[i][0] -= dx * push
                        position[i][1] -= dy * push
                        position[j][0] += dx * push
                        position[j][1] += dy * push
    cx = sum(p[0] for p in position) / n
    cy = sum(p[1] for p in position) / n
    return [[atoms[i], position[i][0] - cx, position[i][1] - cy, 0.0]
            for i in range(n)]


def read_smi(text, name, z_from_symbol, make_bonds):
    frames = []
    for line in text.splitlines():
        stripped = line.strip()
        if not stripped or stripped.startswith("#") or stripped.startswith("//"):
            continue
        parts = re.split(r"[\s,;\t]+", stripped, maxsplit=1)
        smiles = parts[0]
        label = parts[1].strip() if len(parts) > 1 else None
        try:
            frame = parse_smiles(smiles, z_from_symbol, make_bonds, label)
        except ValueError as exc:
            raise _error("SMILES", Message("第 %d 行：%s", "Line %d: %s")
                         % (len(frames) + 1, exc)) from exc
        frame["line"] = len(frames) + 1
        frames.append(frame)
    if not frames:
        raise _error("SMILES", Message("没有可读取的 SMILES", "No readable SMILES"))
    return _result(name, "SMILES", frames)


def read_molecule(text, name, z_from_symbol, Z_SYMBOL, make_bonds):
    kind = file_kind(name)
    if not kind:
        raise _error("结构", "Unsupported extension")
    if kind == "PDB":
        import gemmi
        try:
            structure=gemmi.read_pdb_string(text)
        except RuntimeError as e:
            raise _error(kind,str(e)) from e
        frames=[]
        for step,model in enumerate(structure):
            atoms=[];ids={}
            for chain in model:
                for residue in chain:
                    alt={}
                    for atom in residue:
                        if atom.altloc not in ("","\0"," "):
                            if atom.name in alt:
                                if atom.occ>alt[atom.name].occ:
                                    alt[atom.name]=atom
                                continue
                            alt[atom.name]=atom
                        else:
                            alt[("serial",atom.serial,len(alt))]=atom
                    for atom in alt.values():
                        if not atom.element.atomic_number:
                            raise _error(kind,"Unknown element "+atom.name)
                        ids[atom.serial]=len(atoms)
                        atoms.append([atom.element.atomic_number,*atom.pos.tolist()])
            if atoms:
                frame=_frame(atoms,None,"Model "+str(step+1),make_bonds=make_bonds)
                inferred=set(map(tuple,frame["bonds"]))
                for i,neighbors in structure.conect_map.items():
                    for j in neighbors:
                        if i in ids and j in ids and i!=j:
                            inferred.add(tuple(sorted((ids[i],ids[j]))))
                frame["bonds"]=[list(pair) for pair in sorted(inferred)]
                frames.append(frame)
        if not frames:raise _error(kind,"No atoms")
        return _result(name,kind,frames)
    if kind == "MOL":
        return read_mol(text, name, z_from_symbol, make_bonds)
    if kind == "SDF":
        return read_mol(text, name, z_from_symbol, make_bonds, sdf=True)
    if kind == "MOL2":
        return read_mol2(text, name, z_from_symbol, make_bonds)
    if kind == "CIF":
        return read_cif(text, name, z_from_symbol, make_bonds)
    return read_smi(text, name, z_from_symbol, make_bonds)
