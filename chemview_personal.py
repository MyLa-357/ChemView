"""Named local collections shared by the catalog, recognition and ligand exchange."""
import csv
from contextlib import closing
from dataclasses import dataclass, field
from hashlib import sha256
from io import StringIO
import json
from pathlib import Path, PurePosixPath
import re
import sqlite3
from zipfile import BadZipFile
from http.client import HTTPException
import zlib

from chemview_library_import import SCHEMA, prepare_record, records, read_personal
from chemview_library_sources import check, documents, DATABASES, LIMIT
from chemview_tasks import tr


def collections(path):
    return [r[0] for r in read_personal(path,
            "SELECT DISTINCT source FROM structures WHERE source LIKE 'user:%' ORDER BY source COLLATE NOCASE")]


def read_entry(text, name, parser):
    if Path(name).suffix.lower() in (".smi", ".smiles"):
        import chemview_app as cv
        from chemview_molecules import read_smi
        if len(text) > 4096:
            raise ValueError("SMILES exceeds 4096 characters")
        data = read_smi(text, name, cv.z_from_symbol, cv.make_bonds)
        data["sketch"] = True
        return data
    data = parser(text, name)
    if Path(name).suffix.lower() in (".sdf", ".mol") and re.search(r"2D(?:\s|$)", text.splitlines()[1],re.I):
        data["sketch"] = True
    return data


def xyz(text, label):
    lines = text.strip().splitlines()
    if not lines:
        raise ValueError("Empty XYZ")
    if not lines[0].strip().isdigit():
        lines = [str(len(lines)), str(label), *lines]
    return "\n".join(lines)+"\n"


def split_records(name, text):
    """Yield label, parser filename and unmodified structure block."""
    path = PurePosixPath(name)
    ext = path.suffix.lower()
    if ext == ".xyz":
        lines = text.splitlines(keepends=True)
        i = n = 0
        while i < len(lines):
            if not lines[i].strip():
                i += 1
                continue
            count = int(lines[i].strip())
            end = i+count+2
            if count <= 0 or end > len(lines):
                raise ValueError("Incomplete XYZ at line %d" % (i+1))
            n += 1
            label = path.stem if n==1 else f"{path.stem} · {n}"
            yield label, path.name, "".join(lines[i:end])
            i = end
        return
    if ext in (".smiles", ".smi", ".txt"):
        for i, line in enumerate(StringIO(text), 1):
            if not line.strip() or line.lstrip().startswith(("#","//")):
                continue
            fields = line.strip().split(maxsplit=1)
            if fields[0].casefold() in ("smiles", "canonical_smiles"):
                continue
            label = fields[1] if len(fields)>1 else f"{path.stem} · {i}"
            yield label, path.with_suffix(".smi").name, line.strip()+"\n"
        return
    if ext in (".csv", ".tsv"):
        rows = csv.DictReader(StringIO(text, newline=""),delimiter="\t" if ext==".tsv" else ",")
        columns = {f.strip().casefold().replace(" ","_"):f for f in rows.fieldnames or ()}
        def col(*keys):
            return next((columns[k] for k in keys if k in columns), None)
        title = col("name","ligand_name","ligand_id","id","title","名称","配体编号","配体名称")
        coords = col("xyz","xyz_block","coordinates","坐标")
        smiles = col("smiles","canonical_smiles","isomeric_smiles","ligand_smiles","smi")
        if not (coords or smiles):
            raise ValueError(tr("表头缺少 XYZ 或 SMILES 列。","Missing XYZ or SMILES column."))
        for i,row in enumerate(rows,2):
            label = (row.get(title) or "").strip() or f"{path.stem} · {i}"
            raw = (row.get(coords) or "").strip()
            if raw:
                yield label, f"{path.stem}-{i}.xyz", xyz(raw.replace("\\n","\n"),label)
            else:
                yield label, f"{path.stem}-{i}.smi", (row.get(smiles) or "").strip()+"\n"
        return
    if ext == ".sdf":
        for block in re.split(r"(?m)^\$\$\$\$[ \t]*(?:\r?\n|$)",text):
            if block.strip():
                yield block.splitlines()[0].strip() or path.stem, path.name, block.rstrip()+"\n$$$$\n"
        return
    for label, block in records(path.name,text):
        yield label or path.stem, path.with_suffix(".gjf").name if ext==".com" else path.name, block


def unpack(blob):
    decoder = zlib.decompressobj()
    raw = decoder.decompress(blob, LIMIT)
    if not decoder.eof:
        raise ValueError("Invalid or oversized structure block")
    return raw.decode("utf-8")


def database_records(item, stop):
    """Only known, local SQLite layouts. Read rows as data, never replay database SQL."""
    uri = Path(item.location).as_uri()+"?mode=ro&immutable=1"
    with closing(sqlite3.connect(uri, uri=True)) as src:
        src.execute("PRAGMA trusted_schema=OFF")
        src.execute("PRAGMA query_only=ON")
        src.setlimit(sqlite3.SQLITE_LIMIT_LENGTH, LIMIT)
        tables = {r[0] for r in src.execute("SELECT name FROM sqlite_master WHERE type='table' AND sql LIKE 'CREATE TABLE%'")}
        if "structures" in tables:
            for label,name,blob in src.execute("SELECT name,filename,text FROM structures"):
                check(stop)
                yield label, PurePosixPath(name).name, unpack(blob)
        elif "records" in tables:
            for ident,ref,block in src.execute("SELECT ligand_id,source_id,xyz FROM records WHERE length(trim(xyz))>0"):
                check(stop)
                yield str(ident), f"{ref}.xyz", xyz(block,ident)
        elif "ligands" in tables:
            for ident,blob in src.execute("SELECT id,mol_block FROM ligands"):
                check(stop)
                yield str(ident), f"{ident}.mol", unpack(blob)
        else:
            raise ValueError(tr("不支持此 SQLite 表结构。","Unsupported SQLite schema."))


def fingerprint(frame):
    import chemview_ligand_recognition as lr
    atoms, bonds = frame["atoms"], frame.get("bonds",())
    if frame.get("cell") or len(atoms)>1000:
        return None
    fragments, metals = lr.split_fragments(atoms, bonds)
    if metals or len(fragments)!=1 or len(fragments[0][0])!=len(atoms):
        return None
    key = lr.fragment_fingerprint(atoms,range(len(atoms)),bonds)
    return sha256(json.dumps(key).encode()).hexdigest()


def matches(path, key):
    if not path or not path.is_file():
        return []
    try:
        code = sha256(json.dumps(key).encode()).hexdigest()
        return read_personal(path, """SELECT s.name, s.source FROM personal_graphs g
               JOIN structures s ON g.structure_id=s.id WHERE g.fingerprint=? ORDER BY s.id LIMIT 5""",(code,))
    except (OSError,sqlite3.Error):
        return []  # Catalogues from earlier versions have no graph index.


@dataclass
class Report:
    imported: int = 0
    duplicates: int = 0
    failed: int = 0
    encoded: int = 0
    first: tuple = ()
    errors: list = field(default_factory=list)

    def error(self, name, exc):
        self.failed += 1
        if len(self.errors)<10:
            self.errors.append(f"{name} · {str(exc)[:200]}")


def store(db, result, source, label, name, block, origin, parser):
    from chemview_library_sources import FORMATS
    if Path(name).suffix.lower() not in FORMATS:
        raise ValueError("Unsupported structure format")
    raw = block.encode("utf-8")
    digest = sha256(raw.replace(b"\r\n", b"\n")).hexdigest()
    existing = db.execute("SELECT id FROM structures WHERE source=? AND digest=?",(source,digest)).fetchone()
    if existing:
        result.duplicates += 1
        result.first = result.first or (source,existing[0])
        return
    token = block.split(maxsplit=1)[0] if name.lower().endswith((".smi",".smiles")) and block.strip() else ""
    if re.search(r"<-|->",token) or ("[Li" in token and name.lower().startswith("uncond_")):
        # Encoded coordination sites (e.g. tmcinvdes) are not atoms of a verified free ligand.
        if (len(token)>4096 or not re.fullmatch(r"[A-Za-z0-9#@%/:.,=+*\\()<>\[\]\-]+",token)
                or not re.search(r"\[[A-Z][a-z]?",token)):
            raise ValueError("Unsupported coordination encoding")
        meta = ("SMILES","—",token,False,None,None,0,0)
        key = None
        result.encoded += 1
    elif token:
        # Defer layout until a row is selected, even for very large SMILES collections.
        from chemview_app import z_from_symbol
        from chemview_molecules import smiles_graph
        from chemview_ligand_recognition import formula_of
        if len(block)>4096:
            raise ValueError("SMILES exceeds 4096 characters")
        atoms, _ = smiles_graph(token,z_from_symbol)
        meta = ("",formula_of(atoms),token,False,None,None,len(atoms),len(atoms)-atoms.count(1))
        key = None
    else:
        data = read_entry(block,name,parser)
        meta = list(prepare_record(name,block,lambda *_:data))
        frame = data["frames"][data.get("defaultFrame",0)]
        if name.lower().endswith(".xyz") and len(frame["atoms"])!=int(block.splitlines()[0]):
            raise ValueError("XYZ atom count mismatch")
        key = None if data.get("sketch") else fingerprint(frame)
    entry = db.execute("""INSERT INTO structures (source,name,filename,reference,formula,smiles,
             declared_formula,molecular_weight,charge,atom_count,heavy_atoms,digest,origin,text)
             VALUES (?,?,?,?,?,?,?,?,?,?,?,?,?,?)""",
             (source,label,name,*meta,digest,origin,zlib.compress(raw)))
    if key:
        db.execute("INSERT INTO personal_graphs VALUES (?,?)",(entry.lastrowid,key))
    result.first = result.first or (source, entry.lastrowid)
    result.imported += 1


def import_library(path, items, source, parser, split=False, stop=None, progress=None):
    result = Report()
    path.parent.mkdir(parents=True, exist_ok=True)
    with closing(sqlite3.connect(path)) as db, db:
        db.executescript(SCHEMA+"""
            CREATE TABLE IF NOT EXISTS personal_graphs(structure_id INTEGER PRIMARY KEY, fingerprint TEXT);
            CREATE INDEX IF NOT EXISTS idx_personal_graph ON personal_graphs(fingerprint);
        """)
        db.execute("BEGIN")
        for index,item in enumerate(items):
            check(stop)
            if progress is not None:
                progress[0] = index
            try:
                if item.suffix in DATABASES:
                    if item.online or Path(item.location).resolve()==path.resolve():
                        raise ValueError("Unsupported database source")
                    streams = [(item.name,item.location,database_records(item,stop))]
                else:
                    streams = ((name,origin,split_records(name,txt)) for name,origin,txt in documents(item,stop))
                for name,origin,blocks in streams:
                    group = item.folder or (PurePosixPath(item.name).stem if item.suffix in DATABASES+(".zip",) else "")
                    dest = source+" / "+group if split and group else source
                    try:
                        count = 0
                        for label,filename,block in blocks:
                            check(stop)
                            count += 1
                            try:
                                store(db,result,dest,label,filename,block,origin,parser)
                            except (ValueError,TypeError,IndexError,OverflowError,KeyError,ArithmeticError,RuntimeError) as exc:
                                result.error(f"{name} · {label}",exc)
                            if progress is not None:
                                progress[1] = result.imported+result.duplicates+result.failed
                        if not count:
                            raise ValueError(tr("未找到结构。","No structure."))
                    except (ValueError, csv.Error, zlib.error, IndexError, TypeError) as exc:
                        result.error(name,exc)
            except InterruptedError:
                raise
            except (OSError,ValueError,RuntimeError,sqlite3.Error,BadZipFile,HTTPException,zlib.error) as exc:
                if isinstance(exc,sqlite3.Error) and item.suffix not in DATABASES:
                    raise
                result.error(item.name,exc)
        check(stop)
    return result
