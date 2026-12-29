"""Folder audit, reusable screening recipe, traceable electronic/thermal energies."""
import io, math, re, json, threading, zipfile
from pathlib import Path
from xml.sax.saxutils import escape
from PySide6.QtCore import Qt,QSignalBlocker
from PySide6.QtGui import QColor
from PySide6.QtWidgets import (QDialog,QVBoxLayout,QHBoxLayout,QLineEdit,QLabel,QComboBox,
                               QFileDialog,QMessageBox,QCheckBox,QInputDialog)
from chemview_tasks import tr,button,table,fill,background
from chemview_research import parse_job,HARTREE2KCAL
from chemview_session import write_bytes

def alpha(n):
    text=""
    while n:
        n,r=divmod(n-1,26)
        text=chr(65+r)+text
    return text

def spreadsheet(path,rows):
    """Minimal OOXML workbook. Strings are never evaluated as formulas."""
    doc='http://schemas.openxmlformats.org/officeDocument/2006/relationships'
    sheet='http://schemas.openxmlformats.org/spreadsheetml/2006/main'
    rel='http://schemas.openxmlformats.org/package/2006/relationships'
    def cell(x,r,c):
        ref=f"{alpha(c)}{r}"
        if type(x) in (float,int) and math.isfinite(x):
            return f'<c r="{ref}"><v>{x}</v></c>'
        text=escape(re.sub('[\x00-\x08\x0b-\x0c\x0e-\x1f]','',str(x)))[:32767] if x is not None else ''
        return f'<c r="{ref}" t="inlineStr"><is><t xml:space="preserve">{text}</t></is></c>'
    payload=io.BytesIO()
    with zipfile.ZipFile(payload,"w",zipfile.ZIP_DEFLATED) as z:
        z.writestr("[Content_Types].xml",'<Types xmlns="http://schemas.openxmlformats.org/package/2006/content-types"><Default Extension="rels" ContentType="application/vnd.openxmlformats-package.relationships+xml"/><Default Extension="xml" ContentType="application/xml"/><Override PartName="/xl/workbook.xml" ContentType="application/vnd.openxmlformats-officedocument.spreadsheetml.sheet.main+xml"/><Override PartName="/xl/worksheets/sheet1.xml" ContentType="application/vnd.openxmlformats-officedocument.spreadsheetml.worksheet+xml"/></Types>')
        z.writestr("_rels/.rels",f'<Relationships xmlns="{rel}"><Relationship Id="rId1" Type="{doc}/officeDocument" Target="xl/workbook.xml"/></Relationships>')
        z.writestr("xl/workbook.xml",f'<workbook xmlns="{sheet}" xmlns:r="{doc}"><sheets><sheet name="ChemView" sheetId="1" r:id="rId1"/></sheets></workbook>')
        z.writestr("xl/_rels/workbook.xml.rels",f'<Relationships xmlns="{rel}"><Relationship Id="rId1" Type="{doc}/worksheet" Target="worksheets/sheet1.xml"/></Relationships>')
        with z.open('xl/worksheets/sheet1.xml','w') as file:
            file.write(f'<worksheet xmlns="{sheet}"><sheetViews><sheetView workbookViewId="0"><pane ySplit="1" topLeftCell="A2" state="frozen"/></sheetView></sheetViews><cols><col min="1" max="1" width="34" customWidth="1"/><col min="2" max="80" width="21" customWidth="1"/></cols><sheetData>'.encode())
            for r,row in enumerate(rows,1):
                file.write((f'<row r="{r}">'+''.join(cell(x,r,c) for c,x in enumerate(row,1))+'</row>').encode('utf8'))
            file.write(f'</sheetData><autoFilter ref="A1:{alpha(len(rows[0]))}{len(rows)}"/></worksheet>'.encode())
    write_bytes(path,payload.getvalue())

def specs(text):
    out=[]
    for code in re.split('[,;，；]',text):
        if not code.strip():
            continue
        ids=[int(x)-1 for x in re.split(r"[-\s–]+",code.strip())]
        if len(ids) not in (2,3,4) or min(ids)<0 or len(set(ids))!=len(ids):
            raise ValueError(tr("请输入原子序号，例如 1-2, 2-1-3","Use atom IDs, e.g. 1-2, 2-1-3"))
        out.append(ids)
    return out

def scan_one(path,measure):
    import chemview_app as cv
    text=Path(path).read_text(encoding='utf-8',errors='replace')
    r=parse_job(path,text)
    r.measure=[None]*len(measure)
    r.formula=''
    r.geometry_line=None
    r.note=''
    if r.kind=='Gaussian':
        st=list(cv.STOICH_RE.finditer(text))
        if st:
            r.formula=st[-1][1]
    if measure:
        part='\n'.join(text.splitlines()[r.segment_line-1:])
        try:
            # Never take a geometry out of a previous Link1.
            data=(cv.parse_orca if r.kind=='ORCA' else cv.parse_gaussian)(part,r.name)
            frames=data['frames']
            f=next((f for f in reversed(frames) if f.get('scfLine') and f['scfLine']+r.segment_line-1==r.energy_line),None)
            if f:
                r.geometry_line=f['line']+r.segment_line-1
                atoms=f['atoms']
                for i,ids in enumerate(measure):
                    if max(ids)<len(atoms):
                        points=[atoms[idx][1:4] for idx in ids]
                        r.measure[i]=[cv.distance,cv.angle_deg,cv.dihedral_deg][len(ids)-2](*points)
            if None in r.measure:
                r.note="Check geometry mapping or atom IDs"
        except Exception as exc:
            r.note=str(exc)
    return r

def scan(inputs,measure,stop,progress):
    paths=[]
    for name in inputs:
        if stop.is_set():
            return []
        p=Path(name)
        if p.is_dir():
            logs=[]
            for x in p.rglob('*'):
                if stop.is_set():
                    return []
                if x.suffix.lower() in ('.out','.log') and x.is_file():
                    logs.append(x)
            paths.extend(sorted(logs))
        elif p.is_file():
            paths.append(p)
    result=[]
    for p in dict.fromkeys(paths):
        if stop.is_set():
            break
        try:
            r=scan_one(p,measure)
        except Exception as e:
            r=parse_job(p,'')
            r.measure=[None]*len(measure)
            r.error=str(e)
            r.note="";r.formula="";r.geometry_line=None
        result.append(r)
        progress[0]=len(result)
    return result

class Manager(QDialog):
    def __init__(self,main):
        super().__init__(main)
        self.main=main
        self.setWindowTitle(tr("计算管理 · 批量筛选","Calculation manager · Screening"))
        self.resize(1190,690)
        self.records=[];self.measure=[];self.paths=[];self.rows=[]
        self.stop=threading.Event()
        self.busy=False
        root=QVBoxLayout(self)
        top=QHBoxLayout();root.addLayout(top)
        button(top,"扫描文件夹","Scan folder",self.folder,True)
        button(top,"选文件","Add files",self.files)
        button(top,"已打开的日志","Open logs",self.opened)
        button(top,"重新分析","Refresh",lambda:self.start(self.paths))
        self.stop_btn=button(top,"停止","Stop",lambda:self.stop.set())
        self.stop_btn.setEnabled(False)
        self.reset_btn=button(top,"重置","Reset",self.reset)
        self.reset_btn.setToolTip(tr("停止扫描，清空当前列表、测量和筛选条件。保留原文件及已保存的方案。",
                                     "Stop scanning and clear the list, measurements and filters. Files and saved recipes are kept."))
        top.addStretch()
        button(top,"保存筛选方案","Save recipe",self.save)
        button(top,"载入并运行","Run recipe",self.load)
        button(top,"导出 Excel","Export Excel",self.export)
        line=QHBoxLayout();root.addLayout(line)
        self.ids=QLineEdit()
        self.ids.setPlaceholderText(tr("可选测量，扫描前填 1-2, 2-1-3, 2-1-3-4","Optional measurements before scan, e.g. 1-2, 2-1-3"))
        line.addWidget(self.ids,2)
        button(line,"从选择填入","Use selection",self.selected_atoms)
        self.search=QLineEdit()
        self.search.setPlaceholderText(tr("文件名、路径或方法","File, path or method"))
        line.addWidget(self.search)
        self.filter=QComboBox()
        self.filter.addItems([tr("全部","All"),tr("需排查","Review"),tr("无虚频且有频率","0 imaginary"),tr("单虚频候选","1 imaginary"),tr("有 G","G available")])
        line.addWidget(self.filter)
        self.order=QComboBox()
        self.order.addItems([tr("原顺序","Original"),"G ↑","E ↑",tr("能隙 ↑","Gap ↑"),tr("首项测量 ↑","Measurement ↑")])
        line.addWidget(self.order)
        self.table=table();root.addWidget(self.table,1)
        self.table.cellDoubleClicked.connect(lambda *_:self.locate(False))
        self.search.textChanged.connect(self.refresh)
        self.filter.currentIndexChanged.connect(self.refresh)
        self.order.currentIndexChanged.connect(self.refresh)
        self.info=QLabel(tr("递归扫描 .log / .out。终止状态与几何收敛分列。双击打开原文件。","Scan .log / .out recursively. Exit and optimization are separate. Double-click for source."))
        self.info.setWordWrap(True)
        self.initial_info=self.info.text()
        root.addWidget(self.info)
        self.advice=QLabel(tr("能量和终止状态取末段。前序频率须匹配结构、电荷和多重度。跨体系能量不可直接排序作结论。","Energies and exit status refer to the final job. Earlier modes require matching geometry, charge and multiplicity. Verify systems before comparing energies."))
        self.advice.setWordWrap(True)
        root.addWidget(self.advice)
        foot=QHBoxLayout();root.addLayout(foot)
        button(foot,"定位原文 / 报错","Source / error",lambda:self.locate(True))
        button(foot,"从末结构重建 GJF…","Rebuild GJF…",lambda:self.locate(False,True))
        button(foot,"选两行计算能垒","Barrier from two rows",self.barrier)
        button(foot,"所选生成路径图","Plot selected",self.plot)
        foot.addStretch()
        button(foot,"关闭","Close",self.close)
        from PySide6.QtCore import QTimer
        self.timer=QTimer(self)
        self.timer.timeout.connect(lambda:self.info.setText(tr("正在读取文件 … ","Scanning … ")+str(self.progress[0])))
    def reset(self):
        # Each worker owns its cancellation token. A late completion from a
        # previous scan must never overwrite a new batch, even after a reset.
        self.stop.set()
        self.stop=threading.Event()
        self.timer.stop()
        self.busy=False
        self.stop_btn.setEnabled(False)
        self.ids.setEnabled(True)
        self.progress=[0]
        self.paths=[];self.records=[];self.measure=[];self.rows=[];self.sheet=[]
        with QSignalBlocker(self.search), QSignalBlocker(self.filter), QSignalBlocker(self.order):
            self.search.clear()
            self.ids.clear()
            self.filter.setCurrentIndex(0)
            self.order.setCurrentIndex(0)
        self.table.clearSelection()
        self.table.setRowCount(0)
        self.table.setColumnCount(0)
        self.table.horizontalScrollBar().setValue(0)
        self.table.verticalScrollBar().setValue(0)
        self.info.setText(self.initial_info)
        if getattr(self,"_waiting_language",False):
            self.refresh_language()
    def refresh_language(self):
        if self.busy:
            self._waiting_language=True
            return
        current=self.isVisible()
        fresh=Manager(self.main)
        fresh.records=self.records;fresh.measure=self.measure;fresh.paths=self.paths
        fresh.ids.setText(self.ids.text());fresh.filter.setCurrentIndex(self.filter.currentIndex())
        fresh.order.setCurrentIndex(self.order.currentIndex());fresh.search.setText(self.search.text())
        fresh.setGeometry(self.geometry())
        fresh.refresh()
        self.main.screening=fresh
        if current:fresh.show()
        self.hide()
        self.deleteLater()
    def selected_atoms(self):
        ids=self.main.view.selected
        if len(ids) not in (2,3,4):
            raise ValueError(tr("先选 2–4 个原子","Select 2–4 atoms first"))
        self.ids.setText((self.ids.text()+', ' if self.ids.text() else '')+'-'.join(str(i+1) for i in ids))
    def folder(self):
        path=QFileDialog.getExistingDirectory(self)
        if path:self.start([path])
    def files(self):
        paths=QFileDialog.getOpenFileNames(self,'ChemView','','Logs (*.log *.out)')[0]
        if paths:self.start(list(dict.fromkeys(self.paths+paths)))
    def opened(self):
        self.start([str(d.path) for d in self.main.documents() if d.path and Path(d.path).suffix.lower() in ('.log','.out')])
    def start(self,paths):
        if self.busy:return
        if not paths or not all(Path(p).exists() for p in paths):
            raise ValueError(tr("请选择有效文件或文件夹。","Choose existing logs or a folder."))
        ids=specs(self.ids.text())
        self.busy=True
        stop=self.stop=threading.Event()
        progress=self.progress=[0]
        self.stop_btn.setEnabled(True)
        self.timer.start(250)
        self.ids.setEnabled(False)
        def finish(rows):
            if self.stop is not stop:return
            self.timer.stop()
            self.busy=False
            self.stop_btn.setEnabled(False)
            self.ids.setEnabled(True)
            if rows is not None and not stop.is_set():
                self.records=rows;self.paths=paths;self.measure=ids
            self.refresh()
            if getattr(self,"_waiting_language",False):self.refresh_language()
        def failed(error):
            if self.stop is not stop:return
            finish(None)
            QMessageBox.warning(self,"ChemView",error)
        background(self,lambda:scan(paths,ids,stop,progress),finish,failed)
    def refresh(self,*args):
        if self.busy:return
        k=self.filter.currentIndex()
        q=self.search.text().lower()
        self.rows=[r for r in self.records if q in (r.path+' '+r.method).lower() and
                   [True,not r.usable or r.n_imag or r.note,r.usable and r.freqs and not r.imag,r.usable and r.n_imag==1,r.usable and r.g_thermal is not None][k]]
        order=self.order.currentIndex()
        if order:
            def key(r):
                val=[None,r.g_thermal,r.energy,r.gap,(r.measure or [None])[0]][order]
                return (not r.usable,val is None,val)
            self.rows.sort(key=key)
        desc=['-'.join(str(i+1) for i in ids)+(' / Å' if len(ids)==2 else ' / °') for ids in self.measure]
        head=[tr('文件','File'),tr("终止","Exit"),tr("优化","Opt"),tr("虚频数","Imag"),"ν < 0 / cm⁻¹","E / Eh","H / Eh","G / Eh","Gap / eV"]+desc+["HOMO / eV","LUMO / eV","Q","2S+1","T / K","P / atm","Formula",tr("方法 / 基组","Route / basis"),"Engine","Job line","E line","Geometry line",tr("频率原文行","Freq line"),"Error line",tr("备注","Review"),tr("路径","Path")]
        def flag(x):
            return {True:'OK',False:tr('检查','Check'),None:'—'}[x]
        out=[[r.name,flag(r.converged),flag(r.optimized),r.n_imag if r.freqs else None,', '.join(str(x) for x in r.imag),r.energy,r.thermo.get('H_thermal'),r.g_thermal,r.gap]+r.measure+[r.homo,r.lumo,r.charge,r.mult,r.temperature,r.pressure,r.formula,r.method,r.kind,r.segment_line,r.energy_line,r.geometry_line,r.freq_line,r.error_line,r.error or r.note,r.path] for r in self.rows]
        self.sheet=[head]+out
        fill(self.table,head,out)
        for i,r in enumerate(self.rows):
            if r.freq_line:
                self.table.item(i,3).setToolTip(tr("频率原文第 %d 行","Frequencies at line %d") % r.freq_line)
            if not r.usable:
                self.table.item(i,1).setBackground(QColor('#facbc4'))
                self.table.item(i,1).setForeground(QColor('#902c20'))
            if r.imag:
                self.table.item(i,4).setForeground(QColor('#e23838'))
        self.info.setText(tr("显示","Showing")+f"  {len(out)} / {len(self.records)}   ·   "+tr("需核查终止或优化状态","Check exit or opt")+f"  {sum(not r.usable for r in self.rows)}")
    def selected(self):
        return [self.rows[i.row()] for i in sorted(self.table.selectionModel().selectedRows(),key=lambda i:i.row())]
    def locate(self,source,gjf=False):
        idx=self.table.currentRow()
        if idx<0:return
        r=self.rows[idx]
        def ready():
            if source:self.main.goto_line(r.error_line or r.energy_line or r.segment_line)
            elif gjf:
                candidates=[i for i,f in enumerate(self.main.view.frames) if f.get('line',0)>=r.segment_line]
                if candidates:
                    self.main.jump_frame(candidates[-1])
                    self.main.results.export_frame_gjf(self.main,candidates[-1])
                else:
                    QMessageBox.warning(self.main,'ChemView',tr("末任务无结构。","No geometry in final job."))
        self.hide()
        self.main.open_in_background(r.path,on_ready=ready)
    def barrier(self):
        rows=self.selected()
        if len(rows)!=2 or not all(r.usable and r.g_thermal is not None and r.freqs for r in rows):
            raise ValueError(tr("选两条有频率、G 和正常结束状态的记录。","Select two complete results with frequencies and G."))
        rows.sort(key=lambda r:r.n_imag)
        a,b=rows
        if a.imag or b.n_imag!=1:
            raise ValueError(tr("需要无虚频参照与单虚频候选。","Requires a reference with no imaginary modes and one candidate with a single imaginary mode."))
        for attr in ['formula','charge','mult','temperature','pressure']:
            if getattr(a,attr)!=getattr(b,attr):
                raise ValueError(tr("体系条件不一致，检查 ","Mismatch in ")+attr)
        msg=f"{a.name} → {b.name}\n{a.method}\n{b.method}\n"+tr("已确认组成、计算级别、标准态、振型和 IRC 连接关系？","Have you checked composition, level, standards, mode and IRC connectivity?")
        if QMessageBox.question(self,"ΔG‡",msg,QMessageBox.Yes|QMessageBox.No,QMessageBox.No)==QMessageBox.Yes:
            QMessageBox.information(self,"ΔG‡",f"{b.name} − {a.name}\nΔG‡ = {(b.g_thermal-a.g_thermal)*HARTREE2KCAL:.4f} kcal/mol")
    def plot(self):
        from chemview_publication import Paths
        rows=self.selected()
        if not rows:raise ValueError(tr("请先选择计算记录","Select records first"))
        Paths(self,self.main,rows).exec()
    def save(self):
        p=QFileDialog.getSaveFileName(self,"ChemView","screen.json","JSON (*.json)")[0]
        if p:write_bytes(p,json.dumps(dict(paths=self.paths,ids=self.ids.text(),search=self.search.text(),order=self.order.currentIndex(),filter=self.filter.currentIndex()),ensure_ascii=False,indent=2).encode())
    def load(self):
        p=QFileDialog.getOpenFileName(self,"ChemView","","JSON (*.json)")[0]
        if p:
            params=json.loads(Path(p).read_text(encoding='utf8'))
            self.ids.setText(params["ids"]);self.search.setText(params["search"])
            self.order.setCurrentIndex(params["order"]);self.filter.setCurrentIndex(params["filter"])
            self.start(params['paths'])
    def export(self):
        if not self.rows:return
        p=QFileDialog.getSaveFileName(self,'ChemView','screening.xlsx','Excel (*.xlsx)')[0]
        if p:
            sheet=self.sheet
            background(self,lambda:spreadsheet(p,sheet),lambda _:self.info.setText(p) if self.sheet is sheet else None)
