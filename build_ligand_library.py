"""Build the bundled ligand catalog offline from the original screening files.

Run with an RDKit-enabled Python. ChemView reads the result with stdlib SQLite.
"""

import argparse
from collections import Counter
from contextlib import closing
import csv
import hashlib
import html
import itertools
import math
from pathlib import Path
import re
import sqlite3
from tempfile import TemporaryDirectory
import zlib

from rdkit import Chem, rdBase
from rdkit.Chem import rdMolDescriptors


# Pyykkö radii for single, double and triple bonds, in Å.
# DOI: 10.1002/chem.200800987, 10.1002/chem.200901472, 10.1002/chem.200401299.
RADII = {
    "H": (.32, None, None), "C": (.75, .67, .60), "N": (.71, .60, .54),
    "O": (.63, .57, .53), "F": (.64, .59, .53), "Si": (1.16, 1.07, 1.02),
    "P": (1.11, 1.02, .94), "S": (1.03, .94, .95), "Cl": (.99, .95, .93),
    "Br": (1.14, 1.09, 1.10), "I": (1.33, 1.29, 1.25),
}
BOND_TOLERANCE = .18
AROMATIC_TOLERANCE = .10
CONTACT_RATIO = .95
CARD = re.compile(
    r'<article data-element="([NOPS])">.*?<h3>(ScNOPS_\d+)</h3>'
    r'.*?Sc–donor ([\d.]+) Å.*?<code>([^<]+)</code>.*?</article>', re.S,
)
SCHEMA = """
PRAGMA user_version = 2;
CREATE TABLE provenance (key TEXT PRIMARY KEY, value TEXT NOT NULL);
CREATE TABLE ligands (
    id TEXT PRIMARY KEY, donor TEXT NOT NULL, donor_index INTEGER NOT NULL,
    formula TEXT NOT NULL, smiles TEXT NOT NULL, charge INTEGER NOT NULL,
    atom_count INTEGER NOT NULL, heavy_atoms INTEGER NOT NULL,
    molecular_weight REAL NOT NULL, rotatable_bonds INTEGER NOT NULL,
    sc_distance REAL NOT NULL,
    issue_count INTEGER NOT NULL, mol_block BLOB NOT NULL
);
CREATE TABLE bond_checks (
    ligand_id TEXT NOT NULL REFERENCES ligands (id),
    atom_a INTEGER NOT NULL, atom_b INTEGER NOT NULL,
    element_a TEXT NOT NULL, element_b TEXT NOT NULL, bond_type TEXT NOT NULL,
    distance REAL NOT NULL, lower REAL, upper REAL, finding TEXT NOT NULL,
    PRIMARY KEY (ligand_id, atom_a, atom_b)
) WITHOUT ROWID;
"""


def read_catalog(page, table):
    source = page.read_text(encoding="utf-8-sig")
    cards = CARD.findall(source)
    if len(cards) != source.count('<article ') or not cards:
        raise ValueError("Could not identify every ligand card in accepted.html.")
    with table.open(encoding="utf-8-sig", newline="") as stream:
        rows = list(csv.DictReader(stream))
    by_id = {row['ligand_id']: row for row in rows}
    if len(by_id) != len(rows) or len(cards) != len(by_id) or {card[1] for card in cards} != by_id.keys():
        raise ValueError("The webpage and unique CSV have different ligand IDs.")
    for donor, ligand_id, sc_distance, smiles in cards:
        row = by_id[ligand_id]
        if (donor != row['donor_element'] or html.unescape(smiles) != row['smiles']
                or float(sc_distance) != float(row['Sc_donor_A'])):
            raise ValueError(f"The webpage and CSV disagree on {ligand_id}.")
    return by_id


def read_mol_blocks(path):
    for record in path.read_text(encoding="utf-8-sig").split("$$$$"):
        record = record.lstrip("\n")
        if not record.strip():
            continue
        block, separator, _ = record.partition("\nM  END\n")
        if not separator:
            raise ValueError(f"No MOL block terminator in {record.splitlines()[0]}.")
        yield block.splitlines()[0], block + separator


def verify_graph(mol, row):
    if mol is None or not mol.GetConformer().Is3D():
        raise ValueError("Invalid 3D SDF structure.")
    donor = mol.GetAtomWithIdx(int(row['donor_index']))
    if donor.GetSymbol() != row['donor_element']:
        raise ValueError("Donor atom does not match the CSV.")
    if rdMolDescriptors.CalcMolFormula(mol) != row['formula'] or Chem.GetFormalCharge(mol) != int(row['net_charge']):
        raise ValueError("Formula or charge does not match the CSV.")
    if mol.GetNumHeavyAtoms() != int(row['heavy_atoms']):
        raise ValueError("Heavy atom count does not match the CSV.")
    reference = Chem.MolFromSmiles(row['smiles'])
    heavy = Chem.RemoveHs(mol)
    if (reference is None or Chem.MolToSmiles(heavy, isomericSmiles=False)
            != Chem.MolToSmiles(reference, isomericSmiles=False)
            or not heavy.HasSubstructMatch(reference, useChirality=True)):
        raise ValueError("SDF graph or specified stereochemistry does not match SMILES.")


def verify_sc_distance(path, elements, positions, row):
    lines = path.read_text(encoding="utf-8").splitlines()
    atoms = [line.split() for line in lines[2:] if line.strip()]
    if len(atoms) != int(lines[0]) or lines[1].split()[0] != row['ligand_id']:
        raise ValueError("The linked complex XYZ has an incorrect ID or atom count.")
    sc, = (tuple(map(float, atom[1:4])) for atom in atoms if atom[0] == "Sc")
    ligand = atoms[-len(elements):]
    if [atom[0] for atom in ligand] != elements:
        raise ValueError("The linked complex XYZ has different ligand atom ordering.")
    xyz = [tuple(map(float, atom[1:4])) for atom in ligand]
    if any(not math.isclose(value, reference, rel_tol=0, abs_tol=.000051)
           for first, second in zip(xyz, positions) for value, reference in zip(first, second)):
        raise ValueError("Ligand coordinates differ between the SDF and the linked complex XYZ.")
    distance = math.dist(sc, xyz[int(row['donor_index'])])
    if not math.isclose(distance, float(row['Sc_donor_A']), rel_tol=0, abs_tol=.000051):
        raise ValueError("The Sc–donor distance differs from the reported distance.")
    return distance


def distance_check(mol, elements, a, b, length):
    left, right = RADII[elements[a]], RADII[elements[b]]
    single = left[0] + right[0]
    bond = mol.GetBondBetweenAtoms(a, b)
    if bond is None:
        minimum = CONTACT_RATIO * single
        return ("contact", minimum, None, "close_contact") if length < minimum else None
    order = bond.GetBondTypeAsDouble()
    if order == 1.5:
        label = "aromatic"
        double = left[1] + right[1]
        lower, upper = min(double, single) - AROMATIC_TOLERANCE, max(double, single) + AROMATIC_TOLERANCE
    else:
        label = {1: "single", 2: "double", 3: "triple"}[order]
        reference = left[int(order) - 1] + right[int(order) - 1]
        lower, upper = reference - BOND_TOLERANCE, reference + BOND_TOLERANCE
    finding = "short" if length < lower else "long" if length > upper else "ok"
    return label, lower, upper, finding


def audit(mol, row, complexes):
    verify_graph(mol, row)
    ligand_id = row['ligand_id']
    elements = [atom.GetSymbol() for atom in mol.GetAtoms()]
    positions = mol.GetConformer().GetPositions().tolist()
    if not all(math.isfinite(value) for position in positions for value in position):
        raise ValueError("Nonfinite ligand coordinates.")
    sc_distance = verify_sc_distance(complexes / f"{ligand_id}.xyz", elements, positions, row)
    checks = []
    for a, b in itertools.combinations(range(len(elements)), 2):
        length = math.dist(positions[a], positions[b])
        result = distance_check(mol, elements, a, b, length)
        if result:
            bond_type, lower, upper, finding = result
            checks.append((ligand_id, a + 1, b + 1, elements[a], elements[b], bond_type,
                           length, lower, upper, finding))
    return sc_distance, checks


def build(source, output, issues_csv):
    page, table, sdf = (source / name for name in ("accepted.html", "accepted_unique.csv", "accepted_ligands_3d.sdf"))
    catalog = read_catalog(page, table)
    counts = Counter()
    seen = set()
    issues = []
    extras = 0
    with TemporaryDirectory(dir=output.parent) as scratch:
        staged = Path(scratch) / output.name
        with closing(sqlite3.connect(staged)) as db, db:
            db.execute("PRAGMA foreign_keys = ON")
            db.executescript(SCHEMA)
            db.executemany("INSERT INTO provenance VALUES (?, ?)", [
                *((path.name + ":sha256", hashlib.sha256(path.read_bytes()).hexdigest())
                  for path in (page, table, sdf)),
                ("rdkit", rdBase.rdkitVersion), ("units", "Å"),
                ("references", "10.1002/chem.200800987; 10.1002/chem.200901472; 10.1002/chem.200401299"),
                ("length_rules", f"Single/double/triple: radius sum ± {BOND_TOLERANCE} Å. Aromatic: between single/double sums ± {AROMATIC_TOLERANCE} Å. Nonbonded short contact: < {CONTACT_RATIO} × single sum."),
                ("coordination_source", "accepted.html links to 05_complexes/{ligand_id}.xyz; SDF ligand coordinates are identical at source precision."),
            ])
            for ligand_id, mol_block in read_mol_blocks(sdf):
                if ligand_id in seen:
                    raise ValueError(f"Duplicate SDF ID {ligand_id}.")
                seen.add(ligand_id)
                if ligand_id not in catalog:
                    extras += 1
                    continue
                row = catalog[ligand_id]
                mol = Chem.MolFromMolBlock(mol_block, removeHs=False)
                try:
                    sc_distance, checks = audit(mol, row, source / "05_complexes")
                except (ValueError, TypeError, KeyError, RuntimeError) as exc:
                    raise ValueError(f"{ligand_id}: {exc}") from exc
                flagged = [check for check in checks if check[-1] != "ok"]
                counts.update(check[5] for check in checks)
                counts["ligands"] += 1
                counts["flagged_ligands"] += bool(flagged)
                issues.extend(flagged)
                db.execute("INSERT INTO ligands VALUES (?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?)", (
                    ligand_id, row['donor_element'], int(row['donor_index']) + 1, row['formula'], row['smiles'],
                    int(row['net_charge']), mol.GetNumAtoms(), int(row['heavy_atoms']), float(row['molecular_weight']),
                    int(row['rotatable_bonds']), sc_distance, len(flagged), zlib.compress(mol_block.encode()),
                ))
                db.executemany("INSERT INTO bond_checks VALUES (?, ?, ?, ?, ?, ?, ?, ?, ?, ?)", checks)
            if catalog.keys() - seen:
                raise ValueError(f"Missing SDF records: {sorted(catalog.keys() - seen)}")
            if db.execute("PRAGMA integrity_check").fetchone()[0] != "ok" or db.execute("PRAGMA foreign_key_check").fetchone():
                raise ValueError("SQLite integrity check failed.")
        staged.replace(output)
    if issues_csv:
        with issues_csv.open("w", encoding="utf-8-sig", newline="") as stream:
            writer = csv.writer(stream)
            writer.writerow(("ligand_id", "atom_a", "atom_b", "element_a", "element_b", "bond_type",
                             "distance_A", "lower_A", "upper_A", "finding"))
            for *pair, distance, lower, upper, finding in issues:
                writer.writerow((*pair, f"{distance:.6f}", f"{lower:.3f}",
                                 f"{upper:.3f}" if upper is not None else "", finding))
    print(dict(counts), "flagged_pairs", len(issues), "SDF_only", extras)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("source", type=Path, help="Directory containing accepted.html and its companion files")
    parser.add_argument("output", type=Path, help="Output SQLite catalog")
    parser.add_argument("--issues-csv", type=Path, help="Write the flagged atom pairs to CSV")
    args = parser.parse_args()
    build(args.source, args.output, args.issues_csv)
