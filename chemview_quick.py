"""ChemView analysis jobs. Run the batch in a separate embedded Python process."""
import csv
import hashlib
import html
import json
import math
import os
from pathlib import Path
import re
import shutil
import subprocess
import sys
import tempfile
import time
import traceback
from urllib.parse import quote

if __name__ == "__main__":
    sys.path.insert(0, str(Path(__file__).resolve().parent))

import numpy as np
from chemview_audit import gaussian_frequency_block, last_segment
from chemview_i18n import Message, display, error_text, in_english
import chemview_extras as ce
from chemview_orbitals import wavefunction_orbitals
from chemview_multiwfn import multiwfn_environment
from chemview_results import fchk_records
import chemview_figures as fg

EV = ce.ENERGY_FACTORS["eV"]
KCAL = ce.ENERGY_FACTORS["kcal/mol"]
NUM = ce.NUM
TASKS = {
    "reorg": ("重组能", "Reorganization energy"),
    "uv": ("UV-Vis 光谱", "UV-Vis spectrum"),
    "esp": ("静电势定量", "ESP statistics"),
    "sites": ("反应位点预测", "Reactive sites"),
    "ir": ("IR / Raman 光谱", "IR / Raman spectra"),
    "plane": ("分子平面性", "Molecular planarity"),
    "mo": ("轨道图与能级", "Orbitals and levels"),
    "map": ("静电势着色图", "ESP surface"),
}


def tr(zh, en):
    return display(Message(zh, en))


def require(condition, zh, en):
    if not condition:
        raise ValueError(tr(zh, en))


def write_table(path, headers, rows):
    def cell(v):
        if isinstance(v, (float, np.floating)):
            if not math.isfinite(float(v)):
                raise ValueError("Non-finite value")
            return f"{v:.12g}"
        if isinstance(v, str) and v.lstrip().startswith(("=", "+", "-", "@")):
            return "'" + v
        return v
    with path.open("w", encoding="utf-8-sig", newline="") as file:
        out = csv.writer(file)
        out.writerow(headers)
        out.writerows([cell(x) for x in row] for row in rows)


def read_text(path):
    return path.read_text(encoding="utf-8-sig", errors="replace")


def normal_log(path):
    text = read_text(path)
    endings = list(re.finditer(r"^\s*(Normal termination of Gaussian|Error termination)", text, re.M | re.I))
    require(endings and endings[-1][1].lower().startswith("normal") and
            not re.search(r'Entering Gaussian System|SCF Done:|Entering Link 1\s+=', text[endings[-1].end():]),
            "末段未找到 Gaussian 正常结束标记。请检查原始输出。", "The final Gaussian job has no normal termination.")
    jobs = re.split(r"(?im)^\s*(?:Entering Gaussian System|--Link1--|Link1:\s+Proceeding to internal job step number).*$", text)
    jobs = [block for block in jobs if re.search(r'(?i)SCF Done:|Excited State\s+\d+:|Frequencies\s+--', block)]
    require(jobs, "没有可识别的 Gaussian 结果。", "No Gaussian results found.")
    result = jobs[-1]
    require(not re.search(r"(?i)Convergence failure|Convergence criterion not met|Error termination", result),
            "检测到收敛失败或异常终止。", "Convergence failure or abnormal termination detected.")
    return result


def frequency_log(path):
    text = read_text(path)
    require(last_segment(text)[1] is True, "请检查末段是否正常结束。", "Check final job termination.")
    source = gaussian_frequency_block(text)
    require(source and source.normal, "未找到正常结束的频率任务。", "No normally terminated frequency job found.")
    require(not re.search(r"(?i)Convergence failure|Convergence criterion not met", text[source.job_start:source.end]),
            "频率任务存在收敛问题。", "Convergence failure in the frequency job.")
    return text[source.start:source.end], source.line


def coords(atoms):
    x = np.asarray([a[1:4] for a in atoms], dtype=float)
    require(len(x) and np.isfinite(x).all(), "无有效坐标。", "No valid Cartesian coordinates.")
    return x


def geometry_match(a, b, tol=.002):
    if not a or [r[0] for r in a] != [r[0] for r in b]:
        return False
    x, y = coords(a), coords(b)
    x, y = x-x.mean(axis=0), y-y.mean(axis=0)
    u, _, vt = np.linalg.svd(x.T @ y)
    if np.linalg.det(u @ vt) < 0:
        u[:, -1] *= -1
    return float(np.linalg.norm(x @ u @ vt - y, axis=1).max()) <= tol


def four_point(records):
    # A@A, B@A, B@B, A@B. Keep electronic energies at full printed precision.
    require(len(records) == 4, "四点法需要四组能量。", "Four energy records are required.")
    aa, ba, bb, ab = records
    for key in ("q", "mult", "method", "basis"):
        require(all(r.get(key) is not None for r in records) and aa[key] == ab[key] and ba[key] == bb[key],
                "同一电子态的参数不匹配或缺失，检查 " + key, "Missing or inconsistent parameters for the same state: "+key)
    require(abs(aa["q"]-bb["q"]) == 1 and aa['basis'] == bb['basis'] and
            re.sub('^(RO|U|R)', '', aa['method']) == re.sub('^(RO|U|R)', '', bb['method']),
            "需要相差一个电子且方法和基组一致的两个电荷态。", "Use matching theory and basis for two adjacent charge states.")
    require(geometry_match(aa["atoms"], ba["atoms"]) and geometry_match(bb["atoms"], ab["atoms"]) and
            [a[0] for a in aa["atoms"]] == [a[0] for a in bb["atoms"]],
            "原子排列或同一构型的坐标不匹配（容差 0.002 Å）。", "Mismatched atom order or fixed geometry (tolerance 0.002 Å).")
    la, lb = (ab["E"]-aa["E"])*EV, (ba["E"]-bb["E"])*EV
    require(math.isfinite(la+lb) and min(la,lb) >= -1e-5,
            "分量为负，请检查四个文件顺序、几何优化和电子态。", "Negative component. Check file order, optimizations and states.")
    return la, lb, la+lb


def energy_record(path):
    import chemview_app as cv
    if path.suffix.lower() in (".fch", ".fchk"):
        text = read_text(path)
        data = cv.parse_fchk(text, path.name)
        rec = fchk_records(text, ["SCF Energy"])
        require("SCF Energy" in rec, "检查点缺少 SCF Energy。", "Missing SCF Energy in checkpoint.")
        e = rec["SCF Energy"][0]
        fields = text.splitlines()[1].split()
        method, basis = (fields[1], fields[2]) if len(fields) >= 3 else (None, None)
    else:
        text = normal_log(path)
        scf = list(re.finditer(r"SCF Done:\s+E\(([^)]+)\)\s*=\s*("+NUM+r")",text))
        require(scf, "无 SCF 能量。", "Missing SCF energy.")
        last = scf[-1]
        data = cv.parse_gaussian(text[:last.end()], path.name)
        e, method = ce.to_float(last[2]), last[1]
        bases = re.findall(r"Standard basis:\s*([^\r\n]+)",text[:last.start()])
        basis = bases[-1].strip() if bases else None
    require(data["frames"] and method and basis and math.isfinite(e), "缺少结构或方法、基组不明确。", "Missing geometry, method or basis.")
    return dict(q=data.get("charge"), mult=data.get("mult"), method=method.upper(), basis=basis.upper(),
                E=e, atoms=data["frames"][-1]["atoms"])


def molecular_plane(atoms, selection):
    if selection == "heavy":
        use = [i for i,a in enumerate(atoms) if a[0] > 1]
    elif selection == "all":
        use = list(range(len(atoms)))
    else:
        use = []
        for token in re.split(r"[,，\s]+", selection.strip()):
            m = re.fullmatch(r"(\d+)(?:-(\d+))?", token)
            if not m or not (1 <= int(m[1]) <= int(m[2] or m[1]) <= len(atoms)):
                raise ValueError(tr("原子范围无效，请用 1-6,9 格式。", "Invalid atom range. Use 1-6,9."))
            use.extend(range(int(m[1])-1,int(m[2] or m[1])))
        use = list(dict.fromkeys(use))
    require(len(use) >= 3, "需至少 3 个原子。", "At least 3 atoms are needed.")
    xyz = coords(atoms)[use]
    center = xyz.mean(axis=0)
    _, s, vt = np.linalg.svd(xyz-center, full_matrices=False)
    require(s[1] > 1e-8, "共线原子无法确定唯一平面。", "Collinear atoms have no unique plane.")
    normal = vt[-1]
    if normal[np.argmax(abs(normal))] < 0:
        normal = -normal
    d = (xyz-center) @ normal
    return use, center, normal, d


def broaden(x, peaks, width):
    y = np.zeros_like(x, dtype=float)
    for pos, strength in peaks:
        y += strength * np.exp(-4 * math.log(2) * ((x-pos)/width)**2)
    return y


def modes(text):
    text = re.split(r"(?im)^\s*Harmonic frequencies\s+\(cm", text)[-1]
    blocks = re.split(r"(?m)^\s*Frequencies\s+--\s+", text)[1:]
    rows = []
    for block in blocks:
        lines = block.splitlines()
        freq = list(map(ce.to_float, lines[0].split()))
        def values(key):
            match = re.search(r"(?m)^\s*"+key+r"\s+--\s*([^\r\n]+)", "\n".join(lines[1:12]))
            if not match:
                return [None]*len(freq)
            vals = [ce.to_float(v) for v in match[1].split()]
            require(len(vals) == len(freq), "强度列缺失。", "Incomplete intensity columns.")
            return vals
        rows.extend(zip(freq, values(r"IR Inten"), values("Raman Activ")))
    return rows


def orbital_tokens(spec, homo, count):
    output = []
    for token in re.split(r"[,，\s]+", spec.strip().upper().replace("HOMO","H").replace("LUMO","L")):
        m = re.fullmatch(r"([HL])([+-]\d+)?", token)
        if m:
            index = homo + (m[1]=="L") + int(m[2] or 0)
        elif token.isdecimal():
            index = int(token)
        else:
            raise ValueError(tr("轨道格式示例 H-1,H,L,L+1 或 5,6", "Use H-1,H,L,L+1 or 5,6."))
        require(1 <= index <= count, f"轨道 {token} 超出范围。",f"Orbital {token} is out of range.")
        if index not in output:
            output.append(index)
    return output


def esp_numbers(log):
    stats = []
    for label in ["Volume","Overall surface area","Positive surface area","Negative surface area"]:
        m = re.search(re.escape(label)+r":.*?\(\s*("+NUM+r")\s+Angstrom\^([23])", log)
        if m:
            stats.append([label, ce.to_float(m[1]), "Å³" if m[2]=="3" else "Å²"])
    for label in ["Minimal value","Maximal value","Overall average value","Positive average value",
                  "Negative average value","Molecular polarity index (MPI)","Internal charge separation (Pi)"]:
        m = re.search(re.escape(label)+r":[^\n]*?("+NUM+r")\s+kcal/mol",log)
        if m:
            stats.append([label,ce.to_float(m[1]),"kcal/mol"])
    for label in ["Overall variance (sigma^2_tot)","Positive variance","Negative variance"]:
        m = re.search(re.escape(label)+r":[^\n]*?\(\s*("+NUM+r")\s+\(kcal/mol\)\^2",log)
        if m:
            stats.append([label,ce.to_float(m[1]),"(kcal/mol)²"])
    m = re.search(r"Balance of charges \(nu\):\s*("+NUM+r")",log)
    if m:
        stats.append(["Balance of charges",ce.to_float(m[1]),"1"])
    values = {k:v for k,v,_ in stats}
    require({"Volume","Overall surface area","Minimal value","Maximal value"} <= values.keys(),
            "未读取到完整的表面分析结果，请查看 Multiwfn 日志。", "Incomplete surface analysis. Check the Multiwfn log.")
    return stats, values


def external(program, args, cwd, log, cancel, commands="", env=None, seconds=1800):
    require(program and Path(program).is_file(), "请在外部程序设置中选择可执行文件。", "Select the required executable in Settings.")
    if commands:
        (log.parent/(log.stem+".in")).write_text(commands,encoding="ascii")
    with log.open("wb") as stream:
        with subprocess.Popen([str(program), *args], cwd=cwd, env=env, stdin=subprocess.PIPE,
                         stdout=stream, stderr=subprocess.STDOUT, creationflags=getattr(subprocess,"CREATE_NO_WINDOW",0)) as p:
            try:
                end = time.monotonic() + seconds
                p.stdin.write(commands.encode("ascii"))
                p.stdin.close()
                while p.poll() is None:
                    cancel()
                    if time.monotonic() >= end:
                        raise TimeoutError(tr("外部程序超时。","External program timed out."))
                    time.sleep(.12)
            finally:
                if p.poll() is None:
                    p.kill()
                    p.wait()
            require(p.returncode == 0, "外部程序未正常结束，检查 "+log.name, "External process failed. Check "+log.name)
    return read_text(log)


class Job:
    def __init__(self, cfg, root):
        self.cfg = cfg
        fg.load_fonts()
        self.root = Path(root)
        self.key = cfg["key"]
        self.pixels = int(cfg.get("pixels",3840))
        self.grid = int(cfg.get("grid",2))
        self.levels = []
        self.results = []
        self.notes = []
        self.images = []
        self.scenes = []
        self.engines = {}

    def cancel(self):
        if (self.root/"STOP").exists():
            raise InterruptedError(tr("已停止。","Stopped."))

    def progress(self, value):
        self.cancel()
        (self.root/"progress.txt").write_text(value,encoding="utf-8")

    def note(self, zh, en):
        self.notes.append(tr(zh,en))

    def wave(self, source, stem="wave"):
        ext = source.suffix.lower()
        path = self.temp / (stem + ext)
        shutil.copyfile(source,path)
        if ext == ".chk":
            exe = self.cfg.get("formchk")
            require(exe and Path(exe).is_file(), "需要 Gaussian 的 formchk.exe，或直接提供 FCHK。", "Select Gaussian formchk.exe or supply an FCHK file.")
            dest = path.with_suffix(".fchk")
            external(exe,[path.name,dest.name],self.temp,self.out/(stem+"_formchk.log"),self.cancel,seconds=600)
            require(dest.is_file(), "formchk 未生成 FCHK。", "formchk did not create an FCHK.")
            return dest
        return path

    def mw(self, source, commands, name):
        exe = self.cfg.get("mw")
        require(exe and Path(exe).is_file(), "请配置 Multiwfn.exe。", "Select Multiwfn.exe.")
        log=external(exe,[source.name,"-nt",str(self.cfg.get("threads",2))],self.temp,
                     self.out/(name+".log"),self.cancel,commands+"\n",multiwfn_environment(Path(exe)))
        found = re.search(r"^\s*Version\s+(.+)",log,re.M)
        if found:
            self.engines["Multiwfn"] = found[1].strip()
        return log

    def cube(self, name, atoms=None):
        path = self.temp / name
        require(path.is_file(), "Multiwfn 未输出 "+name, "Multiwfn did not produce "+name)
        cube=ce.parse_cube(path)
        if atoms is not None:
            require(ce.same_geometry(atoms,cube["atoms"],tolerance=2e-5),
                    "网格文件与输入坐标不符。", "Cube coordinates do not match the input.")
        return cube

    def image(self, file):
        self.images.append(file.name)

    def reorg(self, files):
        require(len(files)==4 and len(set(files))==4, "请按顺序选择四个不同的文件。", "Select four distinct files in order.")
        records = [energy_record(self.wave(p, f"state{i}") if p.suffix.lower()==".chk" else p) for i,p in enumerate(files)]
        la,lb,total = four_point(records)
        if geometry_match(records[0]["atoms"],records[2]["atoms"]):
            self.partial=True
            self.note("A 与 B 的构型在容差内相同，请检查是否重复使用了同一构型。此时零值不证明弛豫能为零。",
                      "Geometries A and B coincide within tolerance. Check for duplicate geometries before interpreting a zero value.")
        write_table(self.out/"four_points.csv",["State @ geometry","Source","SCF / Eh","Charge","Multiplicity","Method","Basis"],
                    [(k,p.name,r["E"],r["q"],r["mult"],r["method"],r["basis"]) for k,p,r in zip(["A@A","B@A","B@B","A@B"],files,records)])
        write_table(self.out/"lambda.csv",["Component","eV","kcal/mol"],[(n,v,v*KCAL/EV) for n,v in zip(["A@B - A@A","B@A - B@B","Total"],[la,lb,total])])
        self.image(fg.reorg(self.out,self.pixels,la,lb))
        self.note("四点法采用 SCF 电子能。请核对两组优化构型、溶剂模型和电子态，FCHK 不证明收敛。",
                  "Four-point SCF electronic energies. Verify optimized geometries, solvent and electronic states. FCHK alone does not prove convergence.")
        return f"λA = {la:.5f} eV   ·   λB = {lb:.5f} eV   ·   λ = {total:.5f} eV"

    def spectrum(self, source):
        width = self.cfg.get("width", .3 if self.key=="uv" else 12.)
        require(width>0, "展宽须为正值。", "FWHM must be positive.")
        if self.key == "uv":
            text = normal_log(source)
            states = []
            for state in ce.parse_excited_states(text):
                if states and state["index"] <= states[-1]["index"]:
                    states = []
                states.append(state)
            require(states and all(s["ev"]>0 and s["nm"]>0 and s["f"]>=0 for s in states),
                    "没有完整的正能激发态，请选择 TD 输出文件。","No valid transitions. Choose a completed TD log.")
            write_table(self.out/"transitions.csv",["State","Symmetry","Energy / eV","Wavelength / nm","f"],
                        [[s[k] for k in ("index","multiplicity","ev","nm","f")] for s in states])
            lo,hi=min(s["ev"] for s in states),max(s["ev"] for s in states)
            x=np.linspace(1239.841984/(hi+2*width),1239.841984/max(lo-2*width,lo*.55),3000)
            y=broaden(1239.841984/x,[(s["ev"],s["f"]) for s in states],width)
            sticks = [(s["nm"],s["f"]) for s in states]
            write_table(self.out/"uv_curve.csv",["Wavelength / nm","Relative absorption"], zip(x,y))
            self.image(fg.spectrum(self.out,"UV-Vis",x,y,sticks,"Wavelength / nm","Relative absorption",width,"eV",self.pixels))
            bright = max(states,key=lambda s:s["f"])
            self.note("采用最后一组跃迁，在能量轴上按振子强度高斯展宽。", "Last transition set. Gaussian broadening in energy, weighted by oscillator strength.")
            return f"{len(states)} states   ·   max f = {bright['f']:.5g}   ·   {bright['nm']:.2f} nm"
        text, first_line = frequency_log(source)
        self.note(f"频率取自原文第 {first_line} 行起的振动表。", f"Vibrational modes start at line {first_line}.")
        rows=modes(text)
        require(rows, "没有读取到谐振频率。", "No harmonic frequencies found.")
        factor = self.cfg.get("scale",1.)
        require(factor>0, "频率缩放须为正值。", "Frequency scale must be positive.")
        write_table(self.out/"modes.csv",["Mode","Frequency / cm-1","Scaled / cm-1","IR / km mol-1","Raman activity / A4 amu-1","Imaginary"],
                    [(i,f,f*factor,a,b,f<0) for i,(f,a,b) in enumerate(rows,1)])
        count = sum(f<0 for f,_,_ in rows)
        if count:
            self.note(f"{count} 个虚频已标在表格中，未用于展宽。", f"{count} imaginary modes are flagged and excluded from broadening.")
        kinds=[]
        for i,name,unit in [(1,"IR","IR intensity / km mol⁻¹"),(2,"Raman","Raman activity / Å⁴ amu⁻¹")]:
            sticks=[(row[0]*factor,row[i]) for row in rows if row[0]>0 and row[i] is not None]
            if not sticks:
                self.partial=True
                self.note(f"输出中没有可用的 {name} 数据。",f"No usable {name} data.")
                continue
            kinds.append(name)
            x=np.linspace(0,max(4000,max(f for f,_ in sticks)+3*width),5000)
            y=broaden(x,sticks,width)
            write_table(self.out/(name+"_curve.csv"),["Wavenumber / cm-1",unit],zip(x,y))
            self.image(fg.spectrum(self.out,name,x,y,sticks,"Wavenumber / cm⁻¹",unit,width,"cm⁻¹",self.pixels,reverse=True))
        require(kinds,"缺少 IR 强度和 Raman 活性。","Missing both IR intensities and Raman activities.")
        if "Raman" in kinds:
            self.note("Raman 图展示计算活性，未作激光波长或温度修正。","Raman activity without laser or temperature corrections.")
        return " + ".join(kinds)+f"   ·   {len(rows)} modes   ·   {count} imaginary"

    def plane(self, source):
        import chemview_app as cv
        if source.suffix.lower()==".chk":
            source=self.wave(source)
        if source.suffix.lower() in (".log",".out"):
            data=cv.parse_gaussian(normal_log(source),source.name)
        else:
            data=cv.parse_content(read_text(source),source.name)
        require(data.get("frames"), "无分子结构。", "No structure was found.")
        atoms=data["frames"][-1]["atoms"]
        used,center,normal,d=molecular_plane(atoms,self.cfg.get("selection","heavy"))
        if len(used)==3:
            self.note("三个不共线的点总能确定平面。比较平面性时请选择至少四个原子。",
                      "Three non-collinear atoms always define a plane. Select four or more for a planarity comparison.")
        labels=[cv.Z_SYMBOL.get(atoms[i][0],str(atoms[i][0]))+str(i+1) for i in used]
        mpp,span=float(np.sqrt(np.mean(d*d))),float(np.ptp(d))
        write_table(self.out/"deviations.csv",["Atom","X / Å","Y / Å","Z / Å","Signed distance / Å","Absolute distance / Å"],
                    [(label,*atoms[i][1:4],dist,abs(dist)) for label,i,dist in zip(labels,used,d)])
        write_table(self.out/"plane.csv",["MPP / Å","SDP / Å","max abs / Å","center X / Å","center Y / Å","center Z / Å","nx","ny","nz"],
                    [(mpp,span,max(abs(d)),*center,*normal)])
        self.image(fg.bars(self.out,"Planarity","Signed distance / Å",labels,d,self.pixels))
        self.note("末帧所选原子等权拟合。MPP 为均方根偏离，SDP 为两侧最大跨度。", "Unweighted least squares on the last frame. MPP is RMS deviation and SDP is the distance range.")
        return f"MPP = {mpp:.5f} Å   ·   SDP = {span:.5f} Å   ·   max |d|  {labels[int(np.argmax(abs(d)))]}"


    def surface(self, source):
        import chemview_app as cv
        wave=self.wave(source)
        text=read_text(wave)
        frame=cv.parse_fchk(text,wave.name)["frames"][0]
        log=self.mw(wave, "12\n0\n1\n-1\n-1\nq", "surface")
        stats, values = esp_numbers(log)
        require("Electrostatic potential (ESP)" in log and re.search(r"Electron density,\s*iso:\s+0\.0010+",log),
                "请核查 Multiwfn 表面类型和等值面。","Check the Multiwfn surface and isovalue.")
        spacing = re.search(r'Spacing of grid points for generating molecular surface:\s*('+NUM+r')',log)
        if spacing:
            stats.append(["Grid spacing",ce.to_float(spacing[1]),"bohr"])
        stats.append(["Density isovalue",.001,"e/bohr³"])
        write_table(self.out/"esp.csv",["Property","Value","Unit"],stats)
        atoms=frame["atoms"]
        xyz=coords(atoms)
        points=[]
        raw=self.temp/"surfanalysis.txt"
        for line in (read_text(raw) if raw.exists() else log).splitlines():
            if "umber of surface minima:" in line:
                kind="min"
            elif "umber of surface maxima:" in line:
                kind="max"
            elif "coordinate(Angstrom)" in line:
                continue
            elif re.match(r'^\s*\*?\s*\d+\s+[+-]?\d+\.\d+',line):
                fields=line.strip(" *").split()
                if len(fields)!=7 or "kind" not in locals():
                    continue
                au,ev,kcal,x,y,z=map(ce.to_float,fields[1:])
                dist=np.linalg.norm(xyz-[x,y,z],axis=1)
                n=int(np.argmin(dist))
                points.append([kind,au,ev,kcal,x,y,z,cv.Z_SYMBOL.get(atoms[n][0],"?")+str(n+1),float(dist[n])])
        require(points, "未找到表面极值。", "No surface extrema found.")
        points.sort(key=lambda r:(r[0]=="max",r[3] if r[0]=="min" else -r[3]))
        write_table(self.out/"extrema.csv",["Type","ESP / au","eV","kcal/mol","X / Å","Y / Å","Z / Å","Nearest atom","Distance / Å"],points)
        ordered=sorted(points,key=lambda r:abs(r[3]),reverse=True)[:16]
        self.image(fg.bars(self.out,"Surface ESP","ESP / kcal mol⁻¹",[f"{r[7]} · {r[0]}" for r in ordered],[r[3] for r in ordered],self.pixels))
        self.note("密度等值面为 0.001 e/bohr³。极值位于表面，最近原子仅用于定位。", "Density isosurface 0.001 e/bohr³. Nearest atoms label surface locations only.")
        if self.key=="sites":
            self.note("负静电势极小值提示易受亲电进攻区域，正极大值提示易受亲核进攻区域。仅反映静电趋势，未考虑位阻、溶剂与能垒。",
                      "Negative minima suggest sites for electrophilic attack and positive maxima for nucleophilic attack. Electrostatic screening only, without steric or kinetic evidence.")
            ranked=[]
            labels=[]
            for kind,attack,zh,en in [("min","Electrophilic","亲电进攻","Electrophilic attack"),
                                      ("max","Nucleophilic","亲核进攻","Nucleophilic attack")]:
                hits=[r for r in points if r[0]==kind and (r[3]<0 if kind=="min" else r[3]>0)]
                for rank,r in enumerate(hits,1):
                    ranked.append([attack,rank,r[7],r[3],*r[4:7],r[8]])
                if hits:
                    labels.append(tr(zh,en)+"  "+hits[0][7]+f"  ({hits[0][3]:+.2f} kcal/mol)")
            write_table(self.out/"sites.csv",["Attack","Rank","Nearest atom","ESP / kcal mol-1","X / Å","Y / Å","Z / Å","Distance / Å"],ranked)
            return "   ·   ".join(labels) or tr("没有符合符号条件的极值。","No extrema with the relevant sign.")
        return f"ESP   {values['Minimal value']:.3f} … {values['Maximal value']:.3f} kcal/mol   ·   {len(points)} extrema"

    def fukui(self, files):
        import chemview_app as cv
        require(len(files)==3 and len(set(files))==3,"需要 N、N+1、N−1 三份波函数。","Supply three wavefunctions in N, N+1, N−1 order.")
        populations=[]
        reference=None
        methods=[]
        for i,source in enumerate(files):
            stem=["N","Np1","Nm1"][i]
            path=self.wave(source,stem)
            if path.suffix in (".fch",".fchk"):
                method=read_text(path).splitlines()[1].upper().split()[1:]
                if method:
                    methods.append([re.sub("^(RO|U|R)","",method[0]),*method[1:]])
            log=self.mw(path,"7\n1\n1\ny\n0\nq",stem+"_hirshfeld")
            row=re.search(r"Net charge:\s*("+NUM+r")",log)
            require(row and "Hirshfeld charge of atom" in log,"无法确认 Hirshfeld 电荷。","Cannot verify Hirshfeld charges.")
            q=ce.to_float(row[1])
            parts=[line.split() for line in read_text(path.with_suffix(".chg")).splitlines() if line.strip()]
            atoms=[[cv.z_from_symbol(r[0]), *map(ce.to_float,r[1:4])] for r in parts]
            vals=np.array([ce.to_float(r[4]) for r in parts])
            if i==0:
                reference=atoms
                q0=q
            require(geometry_match(reference,atoms) and abs(q-(q0+[0,-1,1][i]))<.001 and abs(sum(vals)-q)<.005,
                    "需同一构型、相同原子顺序，依次为 N、N+1、N−1 电子且电荷守恒。", "Check geometry, atom order, charge sum and N, N+1, N−1 electron order.")
            populations.append(vals)
        require(not methods or all(m==methods[0] for m in methods),"三组波函数的方法或基组不一致。","Different methods or bases.")
        neutral,anion,cation=populations
        plus,minus=neutral-anion,cation-neutral
        dual=plus-minus
        labels=[cv.Z_SYMBOL.get(a[0],"?")+str(i+1) for i,a in enumerate(reference)]
        write_table(self.out/"fukui.csv",["Atom","q(N)","q(N+1)","q(N-1)","f+","f-","f0","f+ - f-"],
                    zip(labels,neutral,anion,cation,plus,minus,(plus+minus)/2,dual))
        self.image(fg.bars(self.out,"Condensed Fukui","Dual descriptor   f⁺ − f⁻",labels,dual,self.pixels))
        self.note("Hirshfeld 电荷差分。f⁺ 大提示易受亲核进攻，f⁻ 大提示易受亲电进攻。请核对三态理论水平和自旋，排序不能代替能垒。",
                  "Hirshfeld charge differences. Large f+ suggests nucleophilic attack, large f− electrophilic attack. Verify theory and spin. Rankings do not establish barriers.")
        return f"max f⁺   {labels[int(plus.argmax())]}  {plus.max():.4f}   ·   max f⁻   {labels[int(minus.argmax())]}  {minus.max():.4f}"

    def scene(self,name,files,iso):
        if not self.cfg.get("keep",True):
            return
        folder=self.out/name
        folder.mkdir()
        for item in files:
            shutil.copyfile(self.temp/item,folder/item)
        fg.write_vmd(folder,files,iso,self.cfg)
        self.scenes.append(str((folder/"view.tcl").relative_to(self.out)))

    def raytrace(self,name,files,iso):
        if not self.cfg.get("ray"):
            return
        self.progress(name+"   ·   VMD / Tachyon")
        try:
            # Render in a fresh temporary directory with fixed names, including for
            # inputs under non-ASCII paths. Never execute scripts from the input.
            folder=self.temp/("ray_"+name)
            folder.mkdir()
            for file in files:
                shutil.copyfile(self.temp/file,folder/file)
            fg.write_vmd(folder,files,iso,self.cfg)
            script=('if {[catch {\nsource view.tcl\nrender Tachyon scene.dat "echo %s"\n'
                    '} message]} {puts "RENDER ERROR: $message"} else {puts "CHEMVIEW_SCENE_READY"}\nquit\n')
            (folder/"render.tcl").write_text(script,encoding="ascii")
            log=external(self.cfg["vmd"],["-dispdev","text","-e","render.tcl"],folder,
                         self.out/(name+"_vmd.log"),self.cancel,seconds=300)
            require("CHEMVIEW_SCENE_READY" in log and (folder/"scene.dat").is_file(),
                    "VMD 场景未生成。","VMD did not generate the scene.")
            args=["scene.dat","-aasamples","12","-mediumshade","-trans_vmd","-res",str(self.pixels),
                  str(self.pixels),"-format","BMP","-o","scene.bmp"]
            external(self.cfg["tachyon"],args,folder,self.out/(name+"_tachyon.log"),self.cancel)
            image=fg.QImage(str(folder/"scene.bmp"))
            require(not image.isNull() and image.width()==image.height()==self.pixels,
                    "Tachyon 图像无效。","Invalid Tachyon image.")
            self.image(fg.save(image,self.out/(name+"_VMD.png")))
            self.note("VMD 图为额外的光线追踪视图。定量色标请看 ChemView 原图。",
                      "The VMD image is an additional ray-traced view. Refer to the ChemView image for the color scale.")
        except InterruptedError:
            raise
        except Exception as exc:
            self.partial=True
            self.notes.append(tr("已保留 ChemView 图。VMD 渲染失败。","ChemView image preserved. VMD rendering failed. ")+str(exc))

    def esp_map(self, source):
        import chemview_app as cv
        wave=self.wave(source)
        atoms=cv.parse_fchk(read_text(wave),wave.name)["frames"][0]["atoms"]
        self.mw(wave, f"5\n1\n{self.grid}\n2\n0\n5\n12\n{self.grid}\n2\n0\nq","esp_grid")
        density=self.cube("density.cub",atoms)
        potential=self.cube("totesp.cub",atoms)
        require(density["shape"]==potential["shape"] and all(np.allclose(density[key],potential[key],rtol=0,atol=1e-6) for key in ("origin","steps")),
                "两份网格不匹配。","Density and ESP grids do not match.")
        self.progress("ESP  ·  "+tr("渲染等值面","Rendering isosurface"))
        self.scene("ESP",["density.cub","totesp.cub"],.001)
        sampled=[]
        result=fg.surface_image(self.out,"ESP",density,self.cfg,.001,potential,sampled)
        write_table(self.out/"mesh_range.csv",["Sampled range","ESP / kcal mol-1","X / Å","Y / Å","Z / Å"],sampled)
        self.image(self.out/"ESP.png")
        self.raytrace("ESP",["density.cub","totesp.cub"],.001)
        self.note("在 0.001 e/bohr³ 电子密度面插值。红色为负，蓝色为正，色阶外饱和。网格采样范围与精确极值可能不同。",
                  "Interpolated on 0.001 e/bohr³ density. Negative red, positive blue. Colors saturate at the limits. Mesh samples differ from exact extrema.")
        return f"ESP   ·   ±{self.cfg.get('bound',40):g} kcal/mol   ·   "+result

    def orbitals(self, source):
        import chemview_app as cv
        wave=self.wave(source)
        text=read_text(wave)
        sets=wavefunction_orbitals(text)
        atoms=cv.parse_fchk(text,wave.name)["frames"][0]["atoms"]
        energies=[]
        todo=[]
        summary=[]
        levels=[]
        if "Shared" in sets and any(o.occupation==1 for o in sets["Shared"]):
            self.note("限制性开壳层共用空间轨道，HOMO 按最高占据（含单占）定义。","Shared open-shell spatial orbitals. HOMO includes singly occupied levels.")
        for spin,orbitals in sets.items():
            if spin!="Shared" and self.cfg.get("spin","Both") not in ("Both",spin):
                continue
            h=next((o for o in orbitals if o.frontier=="HOMO"),None)
            l=next((o for o in orbitals if o.frontier=="LUMO"),None)
            if not h or not l:
                self.note(f"{spin} 无完整的前线轨道对。", f"No complete {spin} frontier pair.")
                continue
            gap=(l.energy-h.energy)*EV
            levels.append((self.out.name,spin,h.number,l.number,h.energy*EV,l.energy*EV,gap))
            summary.append(f"{spin}  Δε = {gap:.4f} eV")
            for o in orbitals:
                energies.append((spin,o.number,o.engine_index,o.occupation,o.frontier,o.energy,o.energy*EV))
            for index in orbital_tokens(self.cfg.get("spec","H,L"),h.number,len(orbitals)) if self.cfg.get("render",True) else ():
                offset=index-h.number
                name = ("HOMO"+(str(offset) if offset else "")) if offset<=0 else ("LUMO"+("+"+str(offset-1) if offset>1 else ""))
                todo.append((orbitals[index-1],(spin+"_" if spin!="Shared" else "")+name))
        require(summary,"无可用的 HOMO/LUMO 轨道对。","No usable HOMO/LUMO pair.")
        write_table(self.out/"orbitals.csv",["Spin","MO","Multiwfn ID","Occupation","Label","Energy / Eh","Energy / eV"],energies)
        self.levels.extend(levels)
        self.note("能隙为同一自旋通道的轨道能之差，不能直接当作光学带隙。",
                  "The same-spin orbital energy gap is not an optical gap.")
        if self.cfg.get("render",True):
            if not self.cfg.get("mw") or not Path(self.cfg["mw"]).is_file():
                self.note("未找到 Multiwfn，仅生成了能级和表格。","Multiwfn not found. Levels and tables only.")
                self.partial=True
            else:
                pos,neg=fg.OrbitalColors.for_job(self.cfg).phase_hex().values()
                self.note(f"正相位 {pos.upper()}，负相位 {neg.upper()}。",
                          f"Positive phase {pos.upper()}, negative phase {neg.upper()}.")
                for orbital,name in todo:
                    self.progress(source.name+"   ·   "+name+"   ·   Multiwfn")
                    try:
                        self.mw(wave,f"200\n3\n{orbital.engine_index}\n{self.grid}\n2\n0\nq",name)
                        cube=self.cube("orbital.cub",atoms)
                        require(cube["dataset_ids"]==[orbital.engine_index],"Multiwfn 输出的轨道编号与所选编号不符。","Orbital number mismatch in cube.")
                        iso=self.cfg.get("iso",.02)
                        self.scene(name,["orbital.cub"],iso)
                        self.progress(name+"   ·   "+tr("渲染轨道","Rendering orbital"))
                        fg.surface_image(self.out,name,cube,self.cfg,iso)
                        self.image(self.out/(name+".png"))
                        self.raytrace(name,["orbital.cub"],iso)
                    except InterruptedError:
                        raise
                    except Exception as exc:
                        self.partial=True
                        self.notes.append(name+" · "+error_text(exc))
                        (self.out/(name+"_diagnostic.txt")).write_text(traceback.format_exc(),encoding="utf-8")
                    finally:
                        (self.temp/"orbital.cub").unlink(missing_ok=True)
        return "   ·   ".join(summary)

    def run(self):
        files = [Path(p).resolve() for p in self.cfg["files"]]
        grouped=self.key=="reorg" or (self.key=="sites" and self.cfg.get("fukui"))
        batches=[files] if grouped else [[p] for p in files]
        for i, group in enumerate(batches,1):
            self.cancel()
            name=re.sub(r'[^\w .()+-]',"_",group[0].stem)[:60].rstrip(". ")
            self.out=self.root/f"{i:03}_{name}"
            self.out.mkdir()
            self.progress(f"{i}/{len(batches)}    {group[0].name}")
            self.images,self.notes,self.scenes,self.partial=[],[],[],False
            item=dict(folder=self.out.name,files=[str(p) for p in group],images=self.images,notes=self.notes,scenes=self.scenes)
            try:
                item["sha256"]={}
                for p in group:
                    with p.open("rb") as f:
                        item["sha256"][p.name+" "+str(len(item["sha256"])+1)]=hashlib.file_digest(f,"sha256").hexdigest()
                with tempfile.TemporaryDirectory(prefix="cvfig-") as temp:
                    self.temp=Path(temp)
                    source=group[0]
                    if self.key=="reorg":
                        msg=self.reorg(group)
                    elif self.key in ("uv","ir"):
                        msg=self.spectrum(source)
                    elif self.key=="esp" or self.key=="sites" and not grouped:
                        msg=self.surface(source)
                    elif self.key=="sites":
                        msg=self.fukui(group)
                    elif self.key=="plane":
                        msg=self.plane(source)
                    elif self.key=="map":
                        msg=self.esp_map(source)
                    elif self.key=="mo":
                        msg=self.orbitals(source)
                    else:
                        raise ValueError("Unknown analysis")
                    item.update(status="partial" if self.partial else "ok",summary=msg)
            except InterruptedError:
                raise
            except Exception as exc:
                (self.out/"diagnostic.txt").write_text(traceback.format_exc(),encoding="utf-8")
                item.update(status="error",summary=error_text(exc))
            self.results.append(item)
            self.record()
        if self.levels:
            write_table(self.root/"levels.csv",["File","Spin","HOMO","LUMO","HOMO / eV","LUMO / eV","Gap / eV"],self.levels)
            for j in range(0,len(self.levels),8):
                self.cancel()
                fg.levels(self.root,self.levels[j:j+8],self.pixels,j//8+1)
        self.record()

    def record(self):
        report=dict(analysis=self.key,settings=self.cfg,engines=self.engines,results=self.results)
        (self.root/"results.json").write_text(json.dumps(report,ensure_ascii=False,indent=2,allow_nan=False),encoding="utf-8")
        def links(folder):
            return ' '.join(f'<a href="{quote(p.relative_to(self.root).as_posix())}">{html.escape(p.name)}</a>'
                for p in sorted(folder.glob("*.csv")))
        title=tr(*TASKS[self.key])
        body=[f'<!doctype html><meta charset="utf-8"><title>ChemView · {title}</title>',
              '<style>body{max-width:960px;margin:40px auto;padding:0 20px;background:#f2f6fa;color:#152f44;font:16px/1.6 sans-serif}article{border:1px solid #d7e4ed;background:white;padding:20px;margin:18px 0;border-radius:14px}img{max-width:100%}a{display:inline-block;color:#007586;margin-right:14px}small{color:#547081}.error{color:#b13226}h2{overflow-wrap:anywhere}</style>',
              f'<small>CHEMVIEW &nbsp; / &nbsp; 2.0.0</small><h1>{title}</h1>{links(self.root)}',
              '<a href="results.json">JSON</a>']
        for path in sorted(self.root.glob("levels*.png")):
            body.append(f'<img src="{path.name}">')
        for item in self.results:
            folder=self.root/item["folder"]
            body.append(f'<article><h2>{html.escape(item["folder"])}</h2><b class="{item["status"]}">{html.escape(item["summary"])}</b><p>{links(folder)}</p>')
            for f in item["images"]:
                body.append(f'<img src="{quote(item["folder"]+"/"+f)}">')
            for msg in item["notes"]:
                body.append(f'<p>{html.escape(msg)}</p>')
            body.append('</article>')
        if self.engines:
            body.append('<p>Multiwfn · '+html.escape(self.engines["Multiwfn"])+' · DOI 10.1002/jcc.22885 · 10.1063/5.0216272</p>')
            if self.key in ("esp","sites") and not self.cfg.get("fukui"):
                body.append('<p>Surface analysis: J. Mol. Graph. Model. 38, 314–323 (2012). MPI: 10.1016/j.carbon.2020.09.048</p>')
        body.append('<small>'+tr("关键几何参数和轨道结论，务必回到原始输出文件交叉核对，别只信渲染图。","Cross-check geometry and orbital conclusions against the original output.")+'</small>')
        (self.root/"index.html").write_text("\n".join(body),encoding="utf-8")


def main(directory):
    from PySide6.QtWidgets import QApplication
    from PySide6.QtCore import Qt
    from chemview_i18n import set_language
    root=Path(directory).resolve()
    cfg=json.loads(read_text(root/"request.json"))
    os.environ["QT_QPA_PLATFORM"]="offscreen"
    QApplication.setAttribute(Qt.ApplicationAttribute.AA_ShareOpenGLContexts,True)
    app=QApplication.instance() or QApplication([])
    set_language(app,cfg.get("language","zh"))
    try:
        Job(cfg,root).run()
    except InterruptedError:
        return 2
    except Exception:
        (root/"failure.txt").write_text(traceback.format_exc(),encoding="utf-8")
        return 1
    return 0


if __name__=="__main__":
    sys.exit(main(sys.argv[1]))
