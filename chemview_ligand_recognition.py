"""Recognise ligand fragments in the molecular viewport.

The viewport only knows atoms and bonds.  This module turns that graph into
ligand-sized pieces, then names them against the bundled ligand catalogues:

* ``chemview_ligands.sqlite3``          - 2,086 Sc N/O/P/S screening ligands
* ``rare_earth/.../稀土配体库.sqlite``  - 81,996 rare-earth ligands, many with
                                         a Chinese common name and a graph string

A coordination bond is not a covalent bond in these files, so cutting every
bond that touches a metal atom separates ligands from the metal centre(s)
without needing any chemistry toolkit.  Matching is deliberately tiered:
an exact heavy-atom topology match is trustworthy, a formula match is only a
candidate, and an unknown fragment still gets a formula and atom indices.
"""

from __future__ import annotations

import re
import sqlite3
from collections import Counter, defaultdict
from dataclasses import dataclass, field
from pathlib import Path

SYMBOLS = (
    "H", "He", "Li", "Be", "B", "C", "N", "O", "F", "Ne", "Na", "Mg", "Al", "Si",
    "P", "S", "Cl", "Ar", "K", "Ca", "Sc", "Ti", "V", "Cr", "Mn", "Fe", "Co", "Ni",
    "Cu", "Zn", "Ga", "Ge", "As", "Se", "Br", "Kr", "Rb", "Sr", "Y", "Zr", "Nb", "Mo",
    "Tc", "Ru", "Rh", "Pd", "Ag", "Cd", "In", "Sn", "Sb", "Te", "I", "Xe", "Cs", "Ba",
    "La", "Ce", "Pr", "Nd", "Pm", "Sm", "Eu", "Gd", "Tb", "Dy", "Ho", "Er", "Tm", "Yb",
    "Lu", "Hf", "Ta", "W", "Re", "Os", "Ir", "Pt", "Au", "Hg", "Tl", "Pb", "Bi", "Po",
    "At", "Rn", "Fr", "Ra", "Ac", "Th", "Pa", "U", "Np", "Pu",
)
Z_SYMBOL = {i + 1: symbol for i, symbol in enumerate(SYMBOLS)}

# Typical coordination centres: alkali / alkaline earth, d block and f block.
# Main-group post-transition metals are excluded on purpose: they are usually
# part of a ligand (Sn, Pb, Bi, ...) rather than the centre being decorated.
METAL_Z = frozenset(
    [3, 4, 11, 12, 19, 20, 37, 38, 55, 56, 87, 88]
    + list(range(21, 31)) + list(range(39, 49)) + list(range(57, 72))
    + list(range(72, 81)) + list(range(89, 104)) + list(range(104, 113))
)

BUILTIN_LIBRARY = "chemview_ligands.sqlite3"
RARE_LIBRARY = Path("rare_earth") / "稀土配体库_v5" / "稀土配体库.sqlite"

CONFIDENCE_TOPOLOGY = "topology"
CONFIDENCE_FORMULA = "formula"
CONFIDENCE_NONE = "unknown"

_GRAPH_NODE = re.compile(r"\[([A-Z][a-z]?)(H\d*)\]|\[([A-Z][a-z]?)\]")


@dataclass
class LigandHit:
    indices: tuple[int, ...]
    heavy_indices: tuple[int, ...]
    formula: str
    donors: tuple[int, ...] = ()
    name: str = ""
    detail: str = ""
    source: str = ""
    confidence: str = CONFIDENCE_NONE
    metals: tuple[int, ...] = ()
    fingerprint: tuple = ()
    candidates: list = field(default_factory=list)

    @property
    def label(self):
        return self.name or self.formula


@dataclass(frozen=True)
class _Entry:
    formula: str
    name: str
    detail: str
    source: str
    graph: str = ""
    heavy_atoms: int = 0
    has_alias: bool = False


def formula_of(atomic_numbers):
    counts = Counter(Z_SYMBOL.get(int(z), "X") for z in atomic_numbers)
    if "C" in counts:
        order = [e for e in ("C", "H") if e in counts] + sorted(
            e for e in counts if e not in ("C", "H"))
    else:
        order = sorted(counts)
    return "".join(e + (str(counts[e]) if counts[e] > 1 else "") for e in order)


def _graph_fingerprint(labels, edges):
    """Rotation-independent description of a heavy-atom graph."""
    degree = Counter()
    for a, b in edges:
        degree[a] += 1
        degree[b] += 1
    nodes = tuple(sorted((labels[i], degree[i]) for i in range(len(labels))))
    pairs = tuple(sorted(tuple(sorted((labels[a], labels[b]))) for a, b in edges))
    rings = len(edges) - len(labels) + 1  # each component here is connected
    return nodes, pairs, rings


def fragment_fingerprint(atoms, indices, bonds):
    """Fingerprint a fragment using the same labels as the catalogue graphs."""
    members = set(indices)
    heavy = [i for i in indices if atoms[i][0] != 1]
    position = {i: k for k, i in enumerate(heavy)}
    labels = []
    for i in heavy:
        hydrogens = sum(1 for j in _neighbours(bonds, i)
                        if j in members and atoms[j][0] == 1)
        labels.append((Z_SYMBOL.get(atoms[i][0], "X"), hydrogens))
    edges = [(position[i], position[j]) for i, j, *_ in bonds
             if i in position and j in position]
    return _graph_fingerprint(labels, edges)


def _neighbours(bonds, index):
    for i, j, *_ in bonds:
        if i == index:
            yield j
        elif j == index:
            yield i


def _parse_graph(text):
    """Parse '[CH3][N]([CH3])[C]1[CH][CH][N][CH][CH]1' into labels and edges."""
    if not text:
        return ()
    labels, edges = [], []
    stack, rings, current = [], {}, None
    pos = 0
    while pos < len(text):
        char = text[pos]
        if char == "(":
            stack.append(current)
        elif char == ")":
            if stack:
                current = stack.pop()
        elif char.isdigit():
            if char in rings:
                edges.append((rings.pop(char), current))
            else:
                rings[char] = current
        elif char == "[":
            match = _GRAPH_NODE.match(text, pos)
            if not match:
                return ()
            element = match.group(1) or match.group(3)
            hydrogens = match.group(2)
            count = int(hydrogens[1:]) if hydrogens and len(hydrogens) > 1 else (
                1 if hydrogens else 0)
            index = len(labels)
            labels.append((element, count))
            if current is not None:
                edges.append((current, index))
            current = index
            pos = match.end()
            continue
        pos += 1
    if not labels:
        return ()
    return _graph_fingerprint(labels, edges)


def split_fragments(atoms, bonds):
    """Cut metal bonds and return (fragment indices, donors, metals).

    Hydrogen-only fragments are discarded: an implicit/explicit hydride or a
    stray H left over from an incomplete bond table is not a ligand one can
    usefully outline or name in the viewport.  Hydrogens attached to a heavy
    atom still belong to that atom's fragment and take part in the fingerprint.
    """
    n = len(atoms)
    metals = {i for i in range(n) if atoms[i][0] in METAL_Z}
    adj = defaultdict(set)
    coordination = defaultdict(set)
    for i, j, *_ in bonds:
        if not (0 <= i < n and 0 <= j < n) or i == j:
            continue
        if i in metals or j in metals:
            if i in metals and j not in metals:
                coordination[j].add(i)
            elif j in metals and i not in metals:
                coordination[i].add(j)
        else:
            adj[i].add(j)
            adj[j].add(i)
    seen, fragments = set(), []
    for start in range(n):
        if start in metals or start in seen:
            continue
        group, queue = [], [start]
        seen.add(start)
        while queue:
            i = queue.pop()
            group.append(i)
            for j in adj[i]:
                if j not in seen:
                    seen.add(j)
                    queue.append(j)
        group.sort()
        if not any(atoms[i][0] != 1 for i in group):
            continue
        donors = tuple(sorted(i for i in group if coordination[i]))
        attached = tuple(sorted({m for i in donors for m in coordination[i]}))
        fragments.append((group, donors, attached))
    return fragments, tuple(sorted(metals))


def _library_paths(base=None):
    base = Path(base) if base else Path(__file__).parent
    return [(base / BUILTIN_LIBRARY, "内置配体库"), (base / RARE_LIBRARY, "稀土配体库")]


_CACHE = {}


def load_library(base=None):
    """Lazily build a formula -> entries index for both bundled catalogues."""
    key = str(base) if base else "default"
    if key in _CACHE:
        return _CACHE[key]
    index = defaultdict(list)
    for path, source in _library_paths(base):
        if not path.exists():
            continue
        try:
            conn = sqlite3.connect(f"file:{path}?mode=ro", uri=True)
            conn.row_factory = sqlite3.Row
            if source == "内置配体库":
                rows = conn.execute(
                    "SELECT id, formula, smiles, donor, heavy_atoms FROM ligands").fetchall()
                for row in rows:
                    if not row["formula"]:
                        continue
                    detail = row["smiles"] or ""
                    if row["donor"]:
                        detail = f"{row['donor']} 供体 · {detail}"
                    index[row["formula"]].append(_Entry(
                        row["formula"], "", detail.strip(" ·"), source,
                        heavy_atoms=row["heavy_atoms"] or 0))
            else:
                rows = conn.execute(
                    "SELECT id, formula, alias, smiles, graph, heavy_atoms "
                    "FROM ligands").fetchall()
                for row in rows:
                    if not row["formula"]:
                        continue
                    index[row["formula"]].append(_Entry(
                        row["formula"], row["alias"] or "", row["smiles"] or row["id"],
                        source, graph=row["graph"] or "",
                        heavy_atoms=row["heavy_atoms"] or 0,
                        has_alias=bool(row["alias"])))
            conn.close()
        except (sqlite3.Error, OSError):
            continue
    _CACHE[key] = dict(index)
    return _CACHE[key]


def _best_match(entries, fingerprint, formula):
    """Return (name, detail, source, confidence, candidates) for one fragment."""
    if not entries:
        return "", "", "", CONFIDENCE_NONE, []
    exact = []
    for entry in entries:
        if entry.graph and _parse_graph(entry.graph) == fingerprint:
            exact.append(entry)
    if exact:
        named = next((e for e in exact if e.has_alias), exact[0])
        others = [e for e in exact if e is not named]
        return (named.name or named.detail.split(" · ")[0],
                named.detail, named.source, CONFIDENCE_TOPOLOGY,
                [e.name or e.detail for e in others][:4])
    named = next((e for e in entries if e.has_alias), None)
    if named:
        return named.name, named.detail, named.source, CONFIDENCE_FORMULA, []
    first = entries[0]
    return first.detail.split(" · ")[0], first.detail, first.source, CONFIDENCE_FORMULA, []


def recognize(atoms, bonds, *, base=None, personal_path=None):
    """Return ligand hits for the current frame.

    ``atoms`` is a sequence of ``(z, x, y, z)`` rows; ``bonds`` may be
    ``(i, j)`` or ``(i, j, order)`` triples.
    """
    if not atoms:
        return []
    fragments, metals = split_fragments(atoms, bonds)
    library = load_library(base)
    hits = []
    for group, donors, attached in fragments:
        heavy = tuple(i for i in group if atoms[i][0] != 1)
        if not heavy:
            continue
        formula = formula_of(atoms[i][0] for i in group)
        fingerprint = fragment_fingerprint(atoms, group, bonds)
        name, detail, source, confidence, others = _best_match(
            library.get(formula, []), fingerprint, formula)
        if personal_path is not None:
            from chemview_personal import matches
            found = matches(personal_path,fingerprint)
            if found:
                others = [r[0] for r in found[1:]] + ([name] if name else []) + others
                name, source = found[0][0], found[0][1].removeprefix("user:")
                detail = f"{name} · {source}"
                confidence = CONFIDENCE_TOPOLOGY
                others = [x for x in dict.fromkeys(others) if x!=name][:4]
        hits.append(LigandHit(
            indices=tuple(group), heavy_indices=heavy, formula=formula,
            donors=donors, name=name, detail=detail, source=source,
            confidence=confidence, metals=attached, fingerprint=fingerprint,
            candidates=others))
    hits.sort(key=lambda h: (-len(h.heavy_indices), h.indices))
    return hits


def hit_summary(hits):
    named = sum(1 for h in hits if h.confidence != CONFIDENCE_NONE)
    return named, len(hits)
