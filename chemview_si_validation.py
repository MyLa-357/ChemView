"""Pure validation and canonical coordinate conversion for SI records."""

from collections import Counter
import math
import re


BOHR_TO_ANGSTROM = 0.529177210903
Z = {sym: i + 1 for i, sym in enumerate(
    "H He Li Be B C N O F Ne Na Mg Al Si P S Cl Ar K Ca Sc Ti V Cr Mn Fe Co Ni "
    "Cu Zn Ga Ge As Se Br Kr Rb Sr Y Zr Nb Mo Tc Ru Rh Pd Ag Cd In Sn Sb Te I Xe "
    "Cs Ba La Ce Pr Nd Pm Sm Eu Gd Tb Dy Ho Er Tm Yb Lu Hf Ta W Re Os Ir Pt Au Hg "
    "Tl Pb Bi Po At Rn Fr Ra Ac Th Pa U Np Pu Am Cm Bk Cf Es Fm Md No Lr Rf Db Sg "
    "Bh Hs Mt Ds Rg Cn Nh Fl Mc Lv Ts Og".split()
)}


COORD_NUMBER = r"[+\-−]?(?:\d+(?:\.\d*)?|\.\d+)(?:[EeDd][+\-−]?\d+)?"
SOURCE_ATOM = re.compile(
    rf"(?<![\w.])([A-Z][a-z]?)(?:\d+)?[ \t]+({COORD_NUMBER})[ \t]+({COORD_NUMBER})[ \t]+({COORD_NUMBER})(?![\w.])"
)


def atom_number(value):
    if isinstance(value, bool):
        raise ValueError("boolean coordinate")
    return float(str(value).replace("−", "-").replace("D", "E").replace("d", "e"))


def formula_from_atoms(atoms):
    return dict(Counter(atom["element"] for atom in atoms))


def parse_formula(formula):
    if not isinstance(formula, str) or not formula.strip():
        return None
    text = re.sub(r"\s+", "", formula).translate(str.maketrans("₀₁₂₃₄₅₆₇₈₉", "0123456789"))
    parts = re.findall(r"([A-Z][a-z]?)(\d*)", text)
    if not parts or "".join(symbol + count for symbol, count in parts) != text:
        return None
    counts = Counter()
    for symbol, count in parts:
        if symbol not in Z or count == "0":
            return None
        counts[symbol] += int(count or 1)
    return dict(counts)


def coordinate_unit(value):
    key = str(value or "").strip().lower().replace("Å", "å")
    if key in ("å", "angstrom", "angstroms", "ångström", "ångströms"):
        return "Angstrom"
    if key in ("bohr", "a.u.", "au", "atomic unit", "atomic units", "a0", "a₀"):
        return "Bohr"
    return None


def normalize_atoms(comp):
    coord = comp.get("coordinates")
    if not isinstance(coord, dict) or not isinstance(coord.get("atoms"), list):
        return [], ["Missing or invalid coordinates."]
    rows = coord["atoms"]
    unit = coordinate_unit(coord.get("unit"))
    scale = BOHR_TO_ANGSTROM if unit == "Bohr" else 1
    issues = [] if unit else ["Missing or unknown coordinate unit. Review Å versus bohr."]
    atoms = []
    if not rows:
        issues.append("No atomic coordinates.")
    for idx, row in enumerate(rows, 1):
        if not isinstance(row, dict):
            issues.append(f"Atom {idx}: invalid atom record.")
            continue
        sym = str(row.get("element") or "").strip().capitalize()
        if sym not in Z:
            issues.append(f"Atom {idx}: invalid element {row.get('element')!r}.")
            continue
        try:
            xyz = [atom_number(row.get(axis)) * scale for axis in "xyz"]
        except (ValueError, TypeError, OverflowError):
            issues.append(f"Atom {idx}: missing or nonnumeric coordinate.")
            continue
        if not all(math.isfinite(v) for v in xyz):
            issues.append(f"Atom {idx}: coordinate contains NaN/Inf.")
            continue
        atoms.append({"element": sym, "xyz": xyz})
    return atoms, issues


def validate(comp):
    """Return issues only. Atom normalization never edits the original record."""
    if not isinstance(comp, dict):
        return ["The model supplied a non-object structure record."]
    atoms, issues = normalize_atoms(comp)
    if len(atoms) >= 2:
        distance, first, last = min((math.dist(a["xyz"], b["xyz"]), i+1, j+1)
                                    for i, a in enumerate(atoms) for j, b in enumerate(atoms)
                                    if i < j)
        if distance < 0.5:
            issues.append(f"Atoms {first} and {last} are {distance:.3f} Å apart (< 0.5 Å).")
    counts = formula_from_atoms(atoms)
    claimed = parse_formula(comp.get("formula"))
    if comp.get("formula") and claimed is None:
        issues.append("The reported molecular formula could not be parsed.")
    elif claimed is not None and claimed != counts:
        issues.append(f"Formula mismatch: source {comp['formula']}; atomic coordinates {counts}.")
    charge, mult = comp.get("charge"), comp.get("multiplicity")
    if type(charge) is not int:
        issues.append("Charge must be supplied as an integer.")
    if type(mult) is not int or mult < 1:
        issues.append("Multiplicity must be supplied as a positive integer.")
    if atoms and type(charge) is int and type(mult) is int and mult >= 1:
        nuclear = sum(Z[a["element"]] for a in atoms)
        electrons = nuclear - charge
        remainder = electrons - (mult - 1)
        if remainder < 0 or remainder % 2:
            issues.append(f"Electron count inconsistent: ΣZ={nuclear}, charge={charge}, multiplicity={mult}, electrons={electrons}.")
    smi = comp.get("smiles")
    if smi:
        if not isinstance(smi, str):
            issues.append("SMILES must be a string.")
        else:
            try:
                from rdkit import Chem
            except ImportError:
                pass
            else:
                mol = Chem.MolFromSmiles(smi)
                if mol is None:
                    issues.append("SMILES could not be parsed by RDKit.")
                else:
                    smi_counts = Counter(atom.GetSymbol() for atom in Chem.AddHs(mol).GetAtoms())
                    if counts != smi_counts:
                        issues.append("SMILES composition does not match the coordinate table.")
                    if type(charge) is int and charge != Chem.GetFormalCharge(mol):
                        issues.append("SMILES formal charge does not match the reported charge.")
    return issues


def source_issues(comp, pages):
    """Check page provenance and coordinate tuples, including repeated tuples."""
    if not isinstance(comp, dict):
        return []
    source = comp.get("source_page")
    listed = comp.get("source_pages")
    selected = [source] if listed is None else listed
    if (type(source) is not int or not isinstance(selected, list) or not selected
            or any(type(number) is not int or number not in pages for number in selected)
            or source not in selected):
        return ["The reported PDF coordinate pages do not match the selected PDF pages."]
    from_pdf = Counter((symbol, *(atom_number(x) for x in xyz))
                       for number in set(selected) for symbol, *xyz in SOURCE_ATOM.findall(pages[number]))
    coord = comp.get("coordinates")
    atoms = coord.get("atoms") if isinstance(coord, dict) else None
    if not isinstance(atoms, list):
        return []
    claimed = Counter()
    for row in atoms:
        try:
            symbol = str(row["element"]).strip().capitalize()
            xyz = tuple(atom_number(row[axis]) for axis in "xyz")
        except (TypeError, KeyError, ValueError, OverflowError):
            continue
        if all(map(math.isfinite, xyz)):
            claimed[(symbol, *xyz)] += 1
    missing = sum((claimed - from_pdf).values())
    return [f"{missing} extracted coordinate rows could not be matched on the reported PDF pages."] if missing else []
