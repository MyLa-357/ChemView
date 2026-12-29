"""Data integrity helpers. No Qt, no engine calls."""
import math
import re
from dataclasses import dataclass
from itertools import product
import numpy as np

_NUM = r"[-+]?(?:\d+(?:\.\d*)?|\.\d+)(?:[DdEe][-+]?\d+)?"
def number(x):
    return float(x.replace("D","E").replace("d","e"))

_END = re.compile(r"^\s*(Normal termination of Gaussian|Error termination|ORCA TERMINATED NORMALLY|.*?ORCA finished by error termination)", re.I|re.M)
_START = re.compile(r"^[ \t]*(?:Entering Gaussian System|Entering Link 1\s*=|Link1:\s*Proceeding to internal job step|--Link1--|\*\s*O\s+R\s+C\s+A\s*\*|JOB NUMBER\s+\d+)", re.I|re.M)

def last_segment(text):
    start = 0
    for m in _START.finditer(text):
        start = m.start()
    endings = list(_END.finditer(text, start))
    # Some concatenated logs omit Link1 banners between two job endings.
    if len(endings) > 1 and "Gaussian" in endings[-2][1]:
        start = text.find("\n", endings[-2].end()) + 1
        endings = endings[-1:]
    if endings and re.search(r"(?im)^[ \t]*(?:#\S*\s|SCF Done:|Standard orientation:|FINAL SINGLE POINT ENERGY|CARTESIAN COORDINATES \(ANGSTROEM\))",text[endings[-1].end():]):
        start = endings[-1].end()
        endings = []
    flag = None
    if endings:
        flag = 'error' not in endings[-1][1].lower()
    return start, flag


FREQUENCY_LINE = re.compile(r"^[ \t]*Frequencies[ \t]*--[ \t]+([^\r\n]+)", re.M)
_VIB_EVENTS = re.compile(
    _START.pattern + r"|^[ \t]*(?:(?P<exit>Normal termination of Gaussian|Error termination)[^\n]*"
    r"|(?P<header>Harmonic frequencies\b)|(?P<mode>Frequencies[ \t]*--[ \t]+(?=[+\-.\d])))",
    re.M | re.I)


@dataclass(frozen=True)
class FrequencyBlock:
    """Character offsets in the original log, plus the first 1-based mode line."""
    job_start: int
    start: int
    end: int
    line: int
    normal: bool


def gaussian_frequency_block(text):
    """Prefer the last normally terminated mode table, never pool Link1 jobs.

    An unfinished table is available for inspection only when no completed
    one exists. Low frequencies --- are diagnostics, not normal modes.
    """
    if "Frequencies" not in text:
        return None
    job_start, first = 0, None
    completed = partial = None
    for event in _VIB_EVENTS.finditer(text):
        if event["mode"]:
            if first is None:
                first = event.start()
            continue
        if event["header"]:
            first = None
            continue
        if first is not None:
            if event["exit"] and event["exit"].lower().startswith("normal"):
                completed = (job_start, first, event.start())
            else:
                partial = (job_start, first, event.start())
        first = None
        job_start = event.end() if event["exit"] else event.start()
    if first is not None:
        partial = (job_start, first, len(text))
    selected = completed or partial
    if selected:
        return FrequencyBlock(*selected, 1 + text.count("\n", 0, selected[1]), bool(completed))
    return None


def _geometry_signature(job):
    """Require identical printed coordinates, atom order and spin for batch reuse."""
    spin = re.search(r"(?im)^[ \t]*Charge\s*=\s*(-?\d+)\s+Multiplicity\s*=\s*(\d+)", job)
    headers = list(re.finditer(r"(?im)^[ \t]*(?:Input|Standard) orientation:", job))
    if not spin or not headers:
        return None
    rows = []
    for index, line in enumerate(job[headers[-1].end():].splitlines()):
        if not rows and index > 8:
            return None
        fields = line.split()
        if len(fields) == 6 and fields[0].isdigit() and fields[1].lstrip("-").isdigit():
            try:
                rows.append((int(fields[0]), int(fields[1]), *map(number, fields[3:])))
            except ValueError:
                return None
        elif rows:
            if line.strip().startswith("-----"):
                return spin.groups(), rows
            break
    return None


def job_meta(record, text):
    # Energies, thermochemistry and exit state always belong to the final job.
    from chemview_research import _THERMO_LABELS, _SCF_RE, _CHARGE_RE
    pos, record.converged = last_segment(text)
    block = text[pos:]
    record.segment_line = 1+text.count('\n',0,pos)
    record.charge = record.mult = record.temperature = record.pressure = None
    record.error_line = None
    record.energy_line = None
    record.optimized = None
    record.gap = record.homo = record.lumo = None
    orca = 'FINAL SINGLE POINT ENERGY' in block or 'ORCA' in block[:4000] or 'O   R   C   A' in block
    record.kind = 'ORCA' if orca else 'Gaussian' if 'Gaussian' in text[:30000] or 'SCF Done:' in text else 'unknown'
    regex = re.compile(r"FINAL SINGLE POINT ENERGY\s+("+_NUM+")") if orca else _SCF_RE
    for m in regex.finditer(block):
        record.energy = number(m[1])
        endpos = m.start()
    if record.energy is not None:
        record.energy_line = record.segment_line+block.count('\n',0,endpos)
    for m in re.finditer(r"(?im)^.*(?:error termination|SCF NOT CONVERGED|convergence failure|optimization stopped|did not converge|aborting the run).*$",block):
        if not record.error or 'termination' in record.error.lower():
            record.error = m[0].strip()[:180]
            record.error_line = record.segment_line+block.count('\n',0,m.start())
    for m in re.finditer(r"Optimization completed|THE OPTIMIZATION HAS CONVERGED|Optimization stopped|Optimization did not converge|maximum number of optimization cycles|The optimization did not converge",block,re.I):
        record.optimized = bool(re.search("completed|has converged",m[0],re.I))
    for cm in _CHARGE_RE.finditer(block):
        record.charge,record.mult = int(cm[1]),int(cm[2])
    for m in re.finditer(r"(?im)^\s*Temperature\s+([\d.]+)\s+Kelvin\.\s+Pressure\s+([\d.]+)",block):
        record.temperature,record.pressure = float(m[1]),float(m[2])
    for key, needle in _THERMO_LABELS:
        for m in re.finditer(re.escape(needle)+r"\s*("+_NUM+")",block):
            record.thermo[key] = number(m[1])
    for m in re.finditer(r"(?m)^[ \t]*#[^\n]+",block):
        tail=block[m.end():].splitlines()[1:12]
        route=[m[0].strip()]
        for ln in tail:
            if not ln.strip() or re.match(r"^\s*-{4}",ln) or not ln.startswith(" "):
                break
            route.append(ln.strip())
        record.method=' '.join(route)
        break
    if orca:
        for k,pat in [('charge','Total Charge'),('mult','Multiplicity')]:
            for m in re.finditer(r"(?im)^\s*"+pat+r"[^\n]*?\s+(-?\d+)\s*$",block):
                setattr(record,k,int(m[1]))
        for m in re.finditer(r"(?m)^\s*(?:\|\s*\d+>\s*)?!(.*)",block):
            record.method=m[1].strip()
        for k,pat in [('G_thermal','Final Gibbs free energy'),('H_thermal','Total Enthalpy'),('ZPE','Zero point energy')]:
            for m in re.finditer(pat+r"[ .:]+("+_NUM+r")\s+Eh",block,re.I):
                record.thermo[k]=number(m[1])
        part=block.rsplit("VIBRATIONAL FREQUENCIES",1)[-1].split("NORMAL MODES",1)[0]
        record.freqs=[number(m[1]) for m in re.finditer(r"(?m)^\s*\d+:\s*("+_NUM+r")\s*cm",part)]
        if "ORBITAL ENERGIES" in block:
            orbit=block.rsplit("ORBITAL ENERGIES",1)[1].split("MULLIKEN",1)[0]
            occupied=[]; virtual=[]
            for m in re.finditer(r"(?m)^[ \t]*\d+\s+([\d.]+)\s+("+_NUM+r")\s+("+_NUM+r")[ \t]*$",orbit):
                (occupied if float(m[1])>0 else virtual).append(number(m[3]))
            if occupied and virtual:
                record.homo,record.lumo=max(occupied),min(virtual)
    else:
        source = gaussian_frequency_block(text)
        if source and source.start < pos:
            # A separate property step may use exactly the Freq geometry.
            # Do not attribute old modes to a failed restart or a new structure.
            original = _geometry_signature(text[source.job_start:source.start])
            if (not source.normal or not record.converged or record.error or record.optimized is False
                    or not original or original != _geometry_signature(block)
                    or FREQUENCY_LINE.search(block) or record.thermo):
                source = None
        if source:
            record.freq_line = source.line
            for m in FREQUENCY_LINE.finditer(text, source.start, source.end):
                record.freqs.extend(number(x) for x in m[1].split() if re.fullmatch(_NUM,x))
        ev=block.rsplit("Population analysis using",1)[-1].rsplit("SCF Done:",1)[-1]
        occ=[]; virt=[]
        for m in re.finditer(r"(?m)^\s*(?:Alpha|Beta)\s+(occ|virt)\. eigenvalues --(.+)",ev):
            (occ if m[1]=='occ' else virt).extend(number(x)*27.211386245988 for x in re.findall(_NUM,m[2]))
        if occ and virt:
            record.homo,record.lumo=max(occ),min(virt)
    if record.homo is not None:
        record.gap=record.lumo-record.homo
    counts=re.findall(r"\bNAtoms=\s*(\d+)",block)
    record.atom_count=int(counts[-1]) if counts else None
    temps=re.findall(r"Rotational temperatures?\s+\(Kelvin\)\s*([^\n]*)",block,re.I)
    values=temps[-1].split() if temps else []
    record.rot_dof={1:2,3:3}.get(len(values)) if values and all(re.fullmatch(_NUM,v) for v in values) else None
    record.imag=[v for v in record.freqs if v<0]
    if record.optimized is None and re.search(r"(?i)\bopt(?:ts)?\b",record.method):
        record.optimized = False
    record.usable=record.converged is True and record.optimized is not False and not record.error
    return record

def spatial_bonds(atoms, radii):
    """Same distance convention as the dense renderer, linear memory."""
    coords=np.asarray([a[1:4] for a in atoms],float)
    r=np.array([radii.get(a[0],.9) for a in atoms])
    boxes=np.floor(coords/(2.44*max(r))).astype(int).tolist()
    dirs=list(product((-1,0,1),repeat=3))
    result=[]; bins={}
    for i,(x,y,z) in enumerate(boxes):
        if atoms[i][0]<=0:
            continue
        neighbors=[]
        for dx,dy,dz in dirs:
            neighbors.extend(bins.get((x+dx,y+dy,z+dz),()))
        if neighbors:
            j=np.array(neighbors)
            diff=coords[j]-coords[i]
            dist=np.einsum('ij,ij->i',diff,diff)
            result.extend([k,i] for k in j[(dist>.4**2)&(dist<(1.22*(r[j]+r[i]))**2)].tolist())
        bins.setdefault((x,y,z),[]).append(i)
    return sorted(result)

def entropy_shift(freqs,temperature,cutoff,R):
    """Grimme entropy interpolation only, fixed average moment 1e-44 kg m²."""
    v=np.asarray(freqs,dtype=float)
    if not np.isfinite(v).all() or not (0<temperature<math.inf and 0<cutoff<math.inf):
        raise ValueError("Invalid temperature, frequency or threshold")
    nu=v[v>1e-8]
    h=6.62607015e-34
    k=1.380649e-23
    freq=nu*29979245800.
    x=h*freq/(k*temperature)
    denom=-np.expm1(-x)
    sho=x*np.exp(-x)/denom-np.log(denom)
    inertia=h/(8*math.pi**2*freq)
    eff=inertia/(1+inertia/1e-44)
    srot=.5+.5*np.log(8*math.pi**3*eff*k*temperature/h**2)
    return float(-temperature*R*np.sum((srot-sho)/(1+(nu/cutoff)**4)))


def rrho_at(record,T):
    """Propagate source H and S at constant pressure, fixed electronic state.
    Uses differences in harmonic U_vib and S_vib. Zero point cancels.
    Only apply to Gaussian thermochemistry with sufficient metadata.
    """
    from chemview_research import R_HARTREE as R
    t0=record.temperature
    h0=record.thermo.get('H_thermal')
    g0=record.g_thermal
    dof=getattr(record,'rot_dof',None)
    if not record.usable or not t0 or t0<=0 or not (0<T<math.inf) or h0 is None or g0 is None:
        return None
    if T==t0:return h0,g0
    if dof not in (2,3) or not record.freqs or not record.pressure:return None
    n=getattr(record,'atom_count',None)
    if not n or len(record.freqs)!=3*n-3-dof or any(x==0 for x in record.freqs):return None
    theta=np.array([nu for nu in record.freqs if nu>0])*1.4387768775039338
    def vib(t):
        x=theta/t
        den=-np.expm1(-x)
        a=x*np.exp(-x)/den
        return R*t*a.sum(),R*(a-np.log(den)).sum()
    u0,s0=vib(t0)
    u,s=vib(T)
    cp=R*(2.5+dof/2)
    h=h0+cp*(T-t0)+u-u0
    entropy=(h0-g0)/t0+cp*math.log(T/t0)+s-s0
    return float(h),float(h-T*entropy)
