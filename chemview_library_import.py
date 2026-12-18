"""Store user-selected structural data in the personal ChemView catalog."""

from collections import Counter
from contextlib import closing
from hashlib import sha256
import math
from pathlib import Path, PurePosixPath
import re
import sqlite3
from zipfile import BadZipFile, ZipFile
import zlib

from chemview_i18n import Message
from chemview_molecules import _cif_tags
from chemview_si_validation import Z


STRUCTURE_SUFFIXES = (".cif", ".mol2", ".mol", ".sdf", ".xyz", ".gjf")
SCHEMA = """
CREATE TABLE IF NOT EXISTS structures (
    id INTEGER PRIMARY KEY,
    source TEXT NOT NULL, name TEXT NOT NULL, filename TEXT NOT NULL, reference TEXT NOT NULL,
    formula TEXT NOT NULL, smiles TEXT NOT NULL, declared_formula INTEGER NOT NULL,
    molecular_weight REAL, charge INTEGER, atom_count INTEGER NOT NULL, heavy_atoms INTEGER NOT NULL,
    digest TEXT NOT NULL, origin TEXT NOT NULL, text BLOB NOT NULL,
    UNIQUE (source, digest)
);
"""
SYMBOL = {number: symbol for symbol, number in Z.items()}


def read_personal(path, query, params=()):
    if path is None or not path.is_file():
        return []
    uri = path.as_uri()
    try:
        with closing(sqlite3.connect(uri + "?mode=ro", uri=True)) as db:
            db.row_factory = sqlite3.Row
            return db.execute(query, params).fetchall()
    except sqlite3.OperationalError as error:
        if error.sqlite_errorcode not in (sqlite3.SQLITE_READONLY_ROLLBACK, sqlite3.SQLITE_READONLY_RECOVERY):
            raise
    # Reading an interrupted catalog requires that SQLite first recover its journal.
    with closing(sqlite3.connect(uri + "?mode=rw", uri=True)) as db:
        db.row_factory = sqlite3.Row
        db.execute("PRAGMA query_only = ON")
        return db.execute(query, params).fetchall()


def decode_structure(raw):
    encoding = "utf-16" if raw.startswith((b"\xff\xfe", b"\xfe\xff")) else "utf-8-sig"
    return raw.decode(encoding, errors="replace")


def source_files(path):
    if path.suffix.lower() != ".zip":
        if path.suffix.lower() not in STRUCTURE_SUFFIXES:
            raise ValueError(Message("不支持的结构文件格式。", "Unsupported structure file format."))
        yield path.name, str(path), decode_structure(path.read_bytes())
        return
    with ZipFile(path) as files:
        members = [member for member in files.infolist() if not member.is_dir()
                   and PurePosixPath(member.filename).suffix.lower() in STRUCTURE_SUFFIXES]
        if not members:
            raise ValueError(Message("压缩包中没有可导入的结构。", "ZIP contains no supported structure files."))
        for member in members:
            yield PurePosixPath(member.filename).name, f"{path}!/{member.filename}", decode_structure(files.read(member))


def cif_records(text):
    starts = []
    in_text_field = False
    offset = 0
    for line in text.splitlines(keepends=True):
        if line.startswith(";"):
            in_text_field = not in_text_field
        if not in_text_field:
            match = re.match(r"\s*data_(\S+)", line, re.I)
            if match:
                starts.append((offset, match[1]))
        offset += len(line)
    if len(starts) <= 1:
        return [(starts[0][1] if starts else "", text)]
    ends = [start for start, _ in starts[1:]] + [len(text)]
    return [(name, text[start:end]) for (start, name), end in zip(starts, ends)]


def records(filename, text):
    suffix = Path(filename).suffix.lower()
    if suffix == ".cif":
        return cif_records(text)
    if suffix == ".sdf":
        blocks = [block.lstrip("\r\n") for block in re.split(r"(?m)^\$\$\$\$[ \t]*\r?$", text) if block.strip()]
        return [(block.splitlines()[0].strip(), block.rstrip() + "\n$$$$\n") for block in blocks]
    if suffix == ".mol2":
        starts = list(re.finditer(r"(?mi)^@<TRIPOS>MOLECULE[ \t]*\r?\n", text))
        if len(starts) > 1:
            ends = [block.start() for block in starts[1:]] + [len(text)]
            return [(text[start.end():end].splitlines()[0].strip(), text[start.start():end])
                    for start, end in zip(starts, ends) if text[start.end():end].strip()]
    return [("", text)]


def prepare_record(filename, text, parse_structure):
    data = parse_structure(text, filename)
    frames = data.get("frames") or []
    atoms = frames[data.get("defaultFrame", 0)]["atoms"] if frames else []
    if not atoms or any(number not in SYMBOL or not all(map(math.isfinite, xyz)) for number, *xyz in atoms):
        raise ValueError(Message("没有可用的元素及有限坐标。", "No structure with recognized elements and finite coordinates."))
    counts = Counter(SYMBOL[atom[0]] for atom in atoms)
    order = sorted(counts, key=lambda symbol: (({"C": 0, "H": 1}.get(symbol, 2) if "C" in counts else 0), symbol))
    composition = "".join(symbol + (str(counts[symbol]) if counts[symbol] > 1 else "") for symbol in order)
    tags = _cif_tags(text) if Path(filename).suffix.lower() == ".cif" else {}

    def tag(key):
        value = tags.get(key, "").strip().strip("\"'")
        return "" if value in {".", "?"} else value

    formula = tag("_chemical_formula_sum")
    mass = re.fullmatch(r"(\d+(?:\.\d+)?)(?:\(\d+\))?", tag("_chemical_formula_weight"))
    reference = " · ".join(dict.fromkeys(value for value in (
        tag("_database_code_depnum_ccdc_archive"), tag("_database_code_csd"), tag("_journal_paper_doi")
    ) if value))
    return (reference, formula or composition, tag("_chemical_smiles"), bool(formula),
            float(mass[1]) if mass else None, data.get("charge"), len(atoms), len(atoms) - counts.get("H", 0))


def import_structures(path, paths, source, parse_structure):
    path.parent.mkdir(parents=True, exist_ok=True)
    imported, duplicates, errors = [], 0, []
    with closing(sqlite3.connect(path)) as db, db:
        db.executescript(SCHEMA)
        for filename in paths:
            try:
                for name, origin, text in source_files(Path(filename)):
                    for label, block in records(name, text):
                        data = block.encode("utf-8")
                        digest = sha256(data.replace(b"\r\n", b"\n")).hexdigest()
                        if db.execute("SELECT 1 FROM structures WHERE source = ? AND digest = ?", (source, digest)).fetchone():
                            duplicates += 1
                            continue
                        try:
                            metadata = prepare_record(name, block, parse_structure)
                        except (ValueError, IndexError, OverflowError) as exc:
                            errors.append((label or name, exc))
                            continue
                        row = db.execute("""
                            INSERT INTO structures (source, name, filename, reference, formula, smiles,
                                                    declared_formula, molecular_weight, charge, atom_count, heavy_atoms,
                                                    digest, origin, text)
                            VALUES (?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?)
                        """, (source, label or Path(name).stem, name, *metadata, digest, origin, zlib.compress(data)))
                        imported.append(row.lastrowid)
            except (OSError, BadZipFile, RuntimeError, ValueError) as exc:
                errors.append((Path(filename).name, exc))
    return imported, duplicates, errors
