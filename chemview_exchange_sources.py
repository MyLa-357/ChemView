"""Read-only, paginated ligand sources for the replacement dialog."""
from dataclasses import dataclass
from contextlib import closing
from pathlib import Path
import json
import sqlite3
import urllib.parse
import urllib.request
import zlib

import chemview_app as cv
import chemview_ligand_recognition as lr
from chemview_exchange import validate_ligand
from chemview_ligands import TMQMG_LIBRARY_FILE, personal_library_path
from chemview_tasks import tr
from chemview_personal import collections, read_entry

ROOT = Path(__file__).resolve().parent
TEMPLATE_DIR = (ROOT.parent if ROOT.name == '_internal' else ROOT)/'model'/'templates'/'xyz'
PAGE = 60


@dataclass
class Ligand:
    label: str
    atoms: list
    bonds: list
    modes: tuple = ()
    charge: object = None
    note: str = ""

    @property
    def formula(self):
        return lr.formula_of(a[0] for a in self.atoms)


def databases():
    paths = {'rare': ROOT/lr.RARE_LIBRARY, 'screen': ROOT/lr.BUILTIN_LIBRARY}
    try:
        local = personal_library_path()
        paths.update(tmqmg=local.with_name(TMQMG_LIBRARY_FILE), personal=local)
        paths.update({key:local for key in collections(local)})
    except (OSError,sqlite3.Error):
        pass
    return {k:v for k,v in paths.items() if v.is_file()}


def connect(path):
    db = sqlite3.connect(path.resolve().as_uri()+'?mode=ro',uri=True)
    db.row_factory = sqlite3.Row
    return db


def page(path, kind, term, offset):
    if kind == 'rare':
        sql = """SELECT id,coalesce(nullif(alias,''),id),formula,modes,
                      id||' '||coalesce(alias,'')||' '||coalesce(smiles,'') FROM ligands WHERE has_xyz=1"""
        columns = ('id','alias','formula','smiles')
    elif kind == 'screen':
        sql = "SELECT id,id,formula,donor,smiles FROM ligands WHERE 1"
        columns = ('id','formula','smiles')
    else:
        sql = """SELECT id,name,formula,'',filename FROM structures WHERE atom_count>0
                 AND lower(filename) NOT LIKE '%.smi' AND lower(filename) NOT LIKE '%.smiles'"""
        columns = ('name','filename','formula','smiles')
    params = []
    if kind.startswith("user:"):
        sql += " AND source=?"
        params.append(kind)
    if term:
        sql += " AND ("+" OR ".join("instr("+c+",?)>0" if c=='smiles' else
                                     "instr(lower("+c+"),lower(?))>0" for c in columns)+")"
        params.extend([term]*len(columns))
    with closing(connect(path)) as db:
        return [tuple(row) for row in db.execute(sql+" ORDER BY rowid LIMIT ? OFFSET ?", (*params,PAGE+1,offset))]


def from_frame(label, frame, charge=None, modes=(), indices=None, bonds=None):
    if frame.get('cell'):
        raise ValueError(tr("请先截取独立分子，周期晶胞不适用。","Extract a molecule before using a periodic cell."))
    atoms = frame['atoms']
    if bonds is None:
        orders = {(i,j):order for i,j,order in frame.get('bond_orders',())}
        if 'bond_orders' not in frame:
            orders = cv.infer_bond_orders(atoms,frame.get('bonds',()))
        bonds = [(i,j,orders.get((i,j),1)) for i,j in frame.get('bonds',())]
    if indices is not None:
        by = {old:i for i,old in enumerate(indices)}
        atoms = [atoms[i] for i in indices]
        bonds = [(by[i],by[j],*order) for i,j,*order in bonds if i in by and j in by]
    return Ligand(label, [list(a) for a in atoms], list(bonds), tuple(modes), charge)


def coordinates(text, label):
    lines = text.strip().splitlines()
    if not lines:
        raise ValueError(tr("请粘贴坐标。","Paste coordinates first."))
    if lines[0].strip().isdigit():
        n = int(lines[0])
        if len(lines) != n+2 or 'lattice=' in lines[1].lower():
            raise ValueError(tr("请提供单个完整 XYZ 分子，含原子数与注释行。","Provide one complete molecular XYZ with count and comment."))
        lines = lines[2:]
    if not lines or any(len(line.split())!=4 for line in lines):
        raise ValueError(tr("每行应为元素和三个坐标（Å）。","Expected element and three coordinates (Å) per line."))
    s = f"{len(lines)}\nLigand\n"+"\n".join(lines)
    data = cv.parse_xyz(s,'ligand.xyz')
    if not data['frames'] or len(data['frames'][0]['atoms'])!=len(lines):
        raise ValueError(tr("存在无法解析的原子或坐标。","An atom or coordinate could not be read."))
    return from_frame(label,data['frames'][0])


def load(path, kind, identifier, nsites):
    with closing(connect(path)) as db:
        if kind == 'rare':
            rows = db.execute("""SELECT source,source_id,charge,modes_json,donor_indices_json,xyz,flags
               FROM records WHERE ligand_id=? AND length(trim(xyz))>0
               ORDER BY quality DESC, is_haptic ASC, rownum""", (identifier,))
            fallback = None
            for row in rows:
                try:
                    item = coordinates(row['xyz'],f"{identifier} · {row['source']} · {row['source_id']}")
                    validate_ligand(item.atoms,item.bonds)
                    item.charge = row['charge']
                    item.note = row['flags'] or ''
                    modes = []
                    # Some sources number heavy atoms separately or use another atom order.
                    # Never infer an index offset from a single coincident element.
                    if row['source'] != 'BOS-Lig':
                        for indices, symbols in zip(json.loads(row['donor_indices_json'] or '[]'),
                                                    json.loads(row['modes_json'] or '[]')):
                            if (indices and all(isinstance(i,int) and 0<=i<len(item.atoms) for i in indices)
                                    and [cv.Z_SYMBOL[item.atoms[i][0]] for i in indices]==symbols):
                                modes.append(tuple(indices))
                    item.modes = tuple(modes)
                    if any(len(mode)==nsites for mode in modes):
                        return item
                    if fallback is None:
                        fallback = item
                except (ValueError,KeyError,TypeError,IndexError):
                    continue
            if fallback:
                return fallback
            raise ValueError(tr("未找到完整的单片段三维记录。","No complete single-fragment 3D record."))
        if kind == 'screen':
            row = db.execute("SELECT * FROM ligands WHERE id=?",(identifier,)).fetchone()
            text = zlib.decompress(row['mol_block']).decode()
            frame = cv.parse_content(text,'screen.mol')['frames'][0]
            i = int(row['donor_index'])-1
            modes = ((i,),) if 0<=i<len(frame['atoms']) and cv.Z_SYMBOL[frame['atoms'][i][0]]==row['donor'] else ()
            item = from_frame(identifier,frame,row['charge'],modes)
            if row['issue_count']:
                item.note = tr("库中有待复核的键长","Flagged bond lengths")
            return item
        row = db.execute("SELECT * FROM structures WHERE id=?",(identifier,)).fetchone()
        data = read_entry(zlib.decompress(row['text']).decode(),row['filename'],cv.parse_content)
        if data.get('sketch') or data['type']=='SMILES':
            raise ValueError(tr("此条目只有二维结构，请提供三维坐标。","2D entry. Provide a 3D structure."))
        return from_frame(row['name'],data['frames'][data.get('defaultFrame',0)],row['charge'])


def fragments(label, frame, charge=None, bonds=None):
    if bonds is None:
        bonds = from_frame(label,frame).bonds
    groups, metals = lr.split_fragments(frame['atoms'],bonds)
    result = []
    for group, donors, _ in groups:
        anchor = tuple(group.index(i) for i in donors if frame['atoms'][i][0]!=1)
        full = not metals and len(group)==len(frame['atoms'])
        name = label if full else f"{label} · #{group[0]+1}"
        result.append(from_frame(name,frame,charge if full else None,
                                 (anchor,) if anchor else (),group,bonds))
    return result


def from_file(path):
    path = Path(path)
    raw = path.read_bytes()
    text = raw.decode('utf-16' if raw.startswith((b'\xff\xfe',b'\xfe\xff')) else 'utf-8-sig',errors='replace')
    if path.suffix.lower() in ('.mol','.sdf') and any(
            any('2D' in line for line in block.splitlines()[1:3]) for block in text.split('$$$$')):
        raise ValueError(tr("文件标明为二维坐标，请使用三维文件。","This file declares 2D coordinates. Supply a 3D file."))
    if path.suffix.lower()=='.xyz':
        # The general log reader can recover partial frames. Assembly requires complete molecules.
        lines=text.splitlines()
        i=0
        while i<len(lines):
            if not lines[i].strip():
                i+=1
                continue
            if not lines[i].strip().isdigit():
                raise ValueError(tr("XYZ 原子数或行数不正确。","Incorrect XYZ atom count or line count."))
            end=i+2+int(lines[i])
            coordinates('\n'.join(lines[i:end]),path.name)
            i=end
    data = cv.parse_content(text,path.with_suffix('.gjf').name if path.suffix.lower()=='.com' else path.name)
    if data.get('type')=='SMILES' or not data.get('frames'):
        raise ValueError(tr("没有三维结构。","No 3D structure."))
    result = []
    indices = range(len(data['frames'])) if path.suffix.lower() in ('.sdf','.xyz','.mol2') else [data.get('defaultFrame',0)]
    for i in indices:
        label = path.name+(f" · Step {i+1}" if len(data['frames'])>1 else '')
        result.extend(fragments(label,data['frames'][i],data.get('charge')))
    return result


def templates():
    folder = TEMPLATE_DIR
    names = {'HOH':'Water','IMD':'Imidazole','DMS':'DMSO','EOH':'Ethanol',
             'GOL':'Glycerol','URE':'Urea','IPA':'Isopropanol','ACT':'Acetate'}
    items = []
    for path in sorted(folder.glob('*.xyz'),key=lambda p:p.stem!='HOH'):
        try:
            entry = coordinates(path.read_text(encoding='utf-8-sig'),names.get(path.stem,path.stem))
            items.append(entry)
        except (ValueError,OSError):
            continue
    return items


def pubchem(kind, term):
    if kind not in ('name','smiles','cid','inchi','inchikey') or not term or (kind=='cid' and not term.isdigit()):
        raise ValueError(tr("请核对查询类型和内容。","Check the query type and value."))
    if kind in ('smiles','inchi'):
        suffix = kind+'/SDF?'+urllib.parse.urlencode({'record_type':'3d',kind:term})
    else:
        suffix = kind+'/'+urllib.parse.quote(term,safe='')+'/SDF?record_type=3d'
    req = urllib.request.Request("https://pubchem.ncbi.nlm.nih.gov/rest/pug/compound/"+suffix,
                                 headers={'User-Agent':'ChemView/2.0 (ligand search)'})
    try:
        with urllib.request.urlopen(req,timeout=12) as response:
            data = response.read(4_000_001)
    except OSError as exc:
        raise ValueError(tr("PubChem 查询失败或没有三维构象。","PubChem lookup failed or no 3D conformer exists.")+f" {exc}") from exc
    if len(data)>4_000_000:
        raise ValueError(tr("结果过大，请使用 CID。","Too many results. Use CID."))
    result = []
    for block in data.decode('utf-8').split('$$$$'):
        block = block.strip()
        lines = block.splitlines()
        if len(lines)>3 and '3D' in lines[1] and lines[0].isdigit():
            frame = cv.parse_content(block,'compound.mol')['frames'][0]
            result.append(from_frame('PubChem CID '+lines[0],frame))
    if not result:
        raise ValueError(tr("没有可用的三维构象。","No 3D conformer available."))
    return result
