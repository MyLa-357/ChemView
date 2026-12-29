"""Eight analysis tools for the Windows workbench."""
from datetime import datetime
import csv
import json
import os
from pathlib import Path
import shutil
import sys
import tempfile

from PySide6.QtCore import (Qt, QProcess, QProcessEnvironment, QSettings, QTimer, QUrl,
                            QStandardPaths, QSize, Signal)
from PySide6.QtGui import QDesktopServices, QPixmap, QImageReader
from PySide6.QtWidgets import (QAbstractItemView, QButtonGroup, QCheckBox, QComboBox, QDialog,
    QDialogButtonBox, QDoubleSpinBox, QFileDialog, QFormLayout, QFrame, QGridLayout,
    QHBoxLayout, QLabel, QLineEdit, QListWidget, QListWidgetItem, QMessageBox, QProgressBar,
    QPushButton, QSizePolicy, QSpinBox, QStackedWidget, QTableWidget, QTableWidgetItem, QVBoxLayout, QWidget)

import chemview_quick as engine
from chemview_quick import tr, TASKS
from chemview_i18n import Message, add_item, bind_text, in_english, text_widget
from chemview_multiwfn import EXECUTABLE_SETTING, external_dll_search
from chemview_orbital_surface import OrbitalColorButton

WAVE=(".fchk",".fch",".chk")
LOG=(".log",".out")
FORMATS=dict(reorg=LOG+WAVE,uv=LOG,ir=LOG,mo=WAVE,esp=WAVE,map=WAVE,sites=WAVE,
             plane=LOG+WAVE+(".xyz",".gjf",".com",".mol",".sdf",".mol2"))
HINTS={
    "reorg":("四点法计算内重组能。A、B 相差一个电子，@ 后表示几何构型；请按下方顺序添加文件。",
             "Inner reorganization energy. Use two adjacent charge states. The letter after @ denotes the geometry. Add in the order below."),
    "uv":("从 Gaussian TD 输出提取跃迁和振子强度，在能量轴上展宽并绘制波长谱。","Read Gaussian TD transitions and oscillator strengths. Broaden in energy and plot against wavelength."),
    "esp":("用 Multiwfn 分析电子密度 0.001 e/bohr³ 表面的静电势、面积、极值、方差和极性指数。","Analyze ESP, area, extrema, variance and polarity index on the 0.001 e/bohr³ density surface with Multiwfn."),
    "sites":("可按表面静电势极值定位，或用三态波函数做凝聚 Fukui 分析。结果用于候选位点筛选。","Screen sites using surface extrema or condensed Fukui functions from three charge states."),
    "ir":("在同一输出中读取 IR 强度和 Raman 活性。虚频单独记录，缺失的光谱会提示。","Read IR intensities and Raman activities. Flag imaginary modes and missing data."),
    "plane":("对末帧的所选原子做最小二乘平面拟合，输出 MPP、SDP 和逐原子偏离。","Fit a least-squares plane to the last structure. Report MPP, SDP and signed atom deviations."),
    "mo":("批量绘制轨道和能级，导出 CSV。非限制性波函数按 α、β 通道分别计算。","Batch orbital images, energy levels and CSV. Unrestricted calculations use separate α and β channels."),
    "map":("将 Multiwfn 静电势映射到 0.001 e/bohr³ 电子密度面，负红正蓝，附统一色标。","Map ESP onto the 0.001 e/bohr³ density surface. Red is negative and blue is positive."),
}


def button(text,callback,primary=False):
    b=text_widget(QPushButton,text)
    b.setAutoDefault(False)
    if primary:
        b.setProperty("primary",True)
    b.clicked.connect(callback)
    return b


def label(txt,large=0):
    w=QLabel()
    if txt:
        bind_text(w,"setText",txt)
    w.setTextFormat(Qt.TextFormat.PlainText)
    if large:
        f=w.font()
        f.setPointSize(max(f.pointSize(),10)+large)
        f.setBold(True)
        w.setFont(f)
    return w


def combo(entries,default=0):
    w=QComboBox()
    for title,key in entries:
        add_item(w,title,key)
    w.setCurrentIndex(default)
    return w


def decimal(v,low,high,decimals,step):
    w=QDoubleSpinBox()
    w.setDecimals(decimals)
    w.setRange(low,high)
    w.setSingleStep(step)
    w.setValue(v)
    return w


def line(*parts):
    box=QHBoxLayout()
    box.setSpacing(7)
    for w in parts:
        if w is None:
            box.addStretch(1)
        elif isinstance(w,str):
            box.addWidget(label(w))
        else:
            box.addWidget(w)
    return box


def find_engine(name,path):
    hints={"mw":["Multiwfn.exe","Multiwfn_noGUI.exe"],
           "formchk":["formchk.exe"],"vmd":["vmd.exe"],"tachyon":["tachyon_WIN32.exe","tachyon_WIN64.exe","tachyon.exe"]}[name]
    candidates=[path]+[shutil.which(s) for s in hints]
    if name=="mw":
        candidates.extend([str(Path(os.environ.get("Multiwfnpath",""))/"Multiwfn.exe")] if os.environ.get("Multiwfnpath") else [])
    if name=="formchk":
        candidates.extend(f"{drive}:/{version}/formchk.exe" for drive in "CDEF" for version in ("G16W","G09W"))
    if name=="vmd":
        candidates.extend(str(Path(folder)/"VMD"/"vmd.exe") for folder in
                          filter(None,(os.environ.get("ProgramFiles"),os.environ.get("ProgramFiles(x86)"))))
        candidates.extend(str(Path(folder)/"University of Illinois"/"VMD"/"vmd.exe") for folder in
                          filter(None,(os.environ.get("ProgramFiles"),os.environ.get("ProgramFiles(x86)"))))
    return next((str(Path(v).resolve()) for v in candidates if v and Path(v).is_absolute() and Path(v).is_file()),"")


class QuickAnalysis(QWidget):
    busy_changed=Signal(bool)
    executable_changed=Signal(str)

    def __init__(self,main,start="mo",parent=None):
        super().__init__(parent)
        self.main=main
        self.settings=QSettings("ChemView","ChemView")
        bind_text(self,"setWindowTitle",Message("一键分析","Quick Analysis"))
        self.setAcceptDrops(True)
        self.paths={key:[] for key in [*TASKS,"fukui"]}
        self.auto_paths={}
        self.last=None
        self.busy=False
        self.tools={}
        for k in ("mw","formchk","vmd","tachyon"):
            key=EXECUTABLE_SETTING if k=="mw" else "quick/"+k
            self.tools[k]=find_engine(k,self.settings.value(key,"",type=str))
        self.threads=self.settings.value("quick/threads",min(4,os.cpu_count() or 1),type=int)
        self.job=QProcess(self)
        self.job.finished.connect(self.worker_done)
        self.job.errorOccurred.connect(self.problem)
        self.timer=QTimer(self)
        self.timer.setInterval(350)
        self.timer.timeout.connect(self.refresh)
        root=QHBoxLayout(self)
        root.setContentsMargins(16,16,16,16)
        root.setSpacing(20)
        nav=QVBoxLayout()
        nav.setSpacing(7)
        nav.addWidget(label(Message("分析类型","Analysis type"),4))
        nav.addSpacing(10)
        self.nav=QButtonGroup(self)
        self.buttons={}
        for i,(key,captions) in enumerate(TASKS.items(),1):
            b=button(f"{i:02d}    "+Message(*captions), lambda checked=False,key=key:self.switch(key))
            b.setStyleSheet("text-align:left; padding:9px 13px; border-radius:6px;")
            b.setMinimumWidth(202)
            b.setCheckable(True)
            self.nav.addButton(b)
            self.buttons[key]=b
            nav.addWidget(b)
        nav.addStretch()
        self.config_btn=button(Message("外部程序设置…","External programs…"),self.configure)
        nav.addWidget(button(Message("使用说明","Analysis guide"),lambda:self.open_file(Path(__file__).with_name("QuickAnalysis.html"))))
        nav.addWidget(self.config_btn)
        root.addLayout(nav)
        separator=QFrame()
        separator.setFrameShape(QFrame.Shape.VLine)
        separator.setStyleSheet("color:#bfcedb;")
        root.addWidget(separator)
        self.stack=QStackedWidget()
        root.addWidget(self.stack,1)
        form=QWidget()
        self.stack.addWidget(form)
        right=QVBoxLayout(form)
        right.setContentsMargins(0,0,0,0)
        right.setSpacing(10)
        self.title=label("",5)
        self.badge=label("")
        right.addLayout(line(self.title,None,self.badge))
        self.hint=label("")
        self.hint.setWordWrap(True)
        self.hint.setMinimumHeight(35)
        right.addWidget(self.hint)
        self.inputs=QWidget()
        setup=QVBoxLayout(self.inputs)
        setup.setContentsMargins(0,0,0,0)
        self.mode=combo([(Message("静电势极值 · 单文件","ESP extrema · one file"),False),
                         (Message("凝聚 Fukui · 三态 Hirshfeld 电荷","Condensed Fukui · three Hirshfeld charge sets"),True)])
        self.mode.currentIndexChanged.connect(lambda:self.switch("sites"))
        setup.addWidget(self.mode)
        self.list=QListWidget()
        self.list.setSelectionMode(QAbstractItemView.SelectionMode.ExtendedSelection)
        self.list.setMinimumHeight(110)
        self.list.setAcceptDrops(False)
        self.list.setAlternatingRowColors(True)
        self.list.itemDoubleClicked.connect(self.replace)
        setup.addLayout(line(button(Message("添加文件…","Add files…"),self.pick),
                             button(Message("已打开文件","Open tabs"),self.tabs),
                             button(Message("移除","Remove"),self.remove),
                             button(Message("清空","Clear"),self.clear),None,
                             button("↑",lambda:self.move_row(-1)),button("↓",lambda:self.move_row(1))))
        setup.addWidget(self.list,1)
        self.instructions=label("")
        self.instructions.setWordWrap(True)
        setup.addWidget(self.instructions)
        self.options=QStackedWidget()
        setup.addWidget(self.options)
        self.widgets={}
        for k in TASKS:
            w=QWidget()
            self.options.addWidget(w)
            box=QVBoxLayout(w)
            box.setContentsMargins(0,3,0,2)
            box.setAlignment(Qt.AlignmentFlag.AlignTop)
            self.widgets[k]=box
        self.uvwidth=decimal(.30,.01,3.,2,.05)
        self.widgets["uv"].addLayout(line(Message("半峰全宽","FWHM"),self.uvwidth,"eV",None))
        self.irwidth=decimal(12.,.5,200.,1,1.)
        self.scale=decimal(1.,.1,2.,5,.001)
        self.widgets["ir"].addLayout(line(Message("半峰全宽","FWHM"),self.irwidth,"cm⁻¹",None,Message("频率缩放","Scale"),self.scale))
        self.atoms=combo([(Message("全部重原子","Heavy atoms"),"heavy"),(Message("所有原子","All atoms"),"all"),(Message("指定原子","Atom range"),"custom")])
        self.indices=QLineEdit()
        bind_text(self.indices,"setPlaceholderText",Message("原子序号，如 1-6,9","Atom IDs, e.g. 1-6,9"))
        if main.view.selected:
            self.indices.setText(",".join(str(i+1) for i in main.view.selected))
            if len(main.view.selected)>=3: self.atoms.setCurrentIndex(2)
        self.indices.setEnabled(self.atoms.currentIndex()==2)
        self.atoms.currentIndexChanged.connect(lambda i:self.indices.setEnabled(i==2))
        self.widgets["plane"].addLayout(line(self.atoms,self.indices))
        self.typed=QLineEdit("H,L")
        four=text_widget(QPushButton,Message("四轨道","Four MOs"))
        four.setAutoDefault(False)
        four.clicked.connect(lambda:self.typed.setText("H-1,H,L,L+1"))
        self.typed.setToolTip("H-1,H,L,L+1   /   HOMO,LUMO   /   5,6")
        self.spin=combo([("α + β","Both"),("α","Alpha"),("β","Beta")])
        self.iso=decimal(.02,.0001,2.,4,.005)
        self.render=text_widget(QCheckBox,Message("生成轨道图","Render orbitals"))
        self.render.setChecked(True)
        self.render.toggled.connect(self.render_state)
        self.color_button=OrbitalColorButton(main.view.orbital_colors)
        self.color_button.clicked.connect(self.color_button.edit)
        self.custom_mo_colors=False
        self.color_button.colorsChanged.connect(self.mark_mo_colors)
        self.widgets["mo"].addLayout(line(Message("轨道","Orbitals"),self.typed,four,self.spin,self.render))
        self.widgets["mo"].addLayout(line(Message("等值面","Isovalue"),self.iso,self.color_button,None))
        self.bound=decimal(40.,.1,1000.,1,5.)
        self.widgets["map"].addLayout(line(Message("色标范围","Color range"),"±",self.bound,"kcal/mol",None))
        self.widgets["reorg"].addWidget(label("λ = [ E(A@B) − E(A@A) ] + [ E(B@A) − E(B@B) ]"))
        self.widgets["esp"].addWidget(label(Message("输出面积、体积、极值坐标、MPI 和原始日志。","Outputs include area, volume, extrema, MPI and the calculation log.")))
        self.widgets["sites"].addWidget(label(Message("位点排序用于筛选，请另行核对溶剂、位阻和反应能垒。","Check solvent, steric effects and barriers before assigning sites.")))
        self.grid=combo([(Message("快速","Quick"),1),(Message("标准","Standard"),2),(Message("精细","Fine"),3)],1)
        self.keep=text_widget(QCheckBox,Message("保留 Cube 与 VMD 场景","Keep cubes and VMD scenes"))
        self.keep.setChecked(True)
        self.rotate=text_widget(QCheckBox,Message("沿用工作台视角","Use workbench orientation"))
        self.rotate.setChecked(bool(main.view.current()))
        self.rotate.setEnabled(bool(main.view.current()))
        self.crop=text_widget(QCheckBox,Message("裁白边","Crop"))
        self.crop.setChecked(True)
        self.extra=QWidget()
        extra=line(Message("网格","Grid"),self.grid,self.keep,self.rotate,self.crop,None)
        extra.setContentsMargins(0,0,0,0)
        self.extra.setLayout(extra)
        setup.addWidget(self.extra)
        self.px=combo([("1920 px",1920),("3840 px",3840),("5760 px",5760)],1)
        self.ray=text_widget(QCheckBox,Message("另用 VMD + Tachyon 渲染","Also render with VMD + Tachyon"))
        bind_text(self.ray,"setToolTip",Message("另外输出光线追踪 PNG，需在外部程序设置中选择两个程序。",
                               "Additional ray-traced PNG. Select both tools in External programs."))
        setup.addLayout(line(Message("出图尺寸","PNG size"),self.px,"600 dpi",None,self.ray))
        default=Path(QStandardPaths.writableLocation(QStandardPaths.StandardLocation.DocumentsLocation) or Path.home())/"ChemView"/"Analysis"
        self.dest=QLineEdit(self.settings.value("quick/dest",str(default),type=str))
        setup.addLayout(line(Message("保存到","Save to"),self.dest,button(Message("浏览…","Browse…"),self.directory)))
        right.addWidget(self.inputs,1)
        self.status=label("")
        self.status.setWordWrap(True)
        self.progress=QProgressBar()
        self.progress.setRange(0,0)
        self.progress.setFixedHeight(5)
        self.progress.hide()
        right.addWidget(self.progress)
        right.addWidget(self.status)
        self.start_btn=button(Message("开始分析","Run analysis"),self.run,True)
        self.start_btn.setMinimumWidth(130)
        self.stop_btn=button(Message("停止","Stop"),self.stop)
        self.stop_btn.hide()
        self.history=button(Message("上次结果","Last results"),lambda:self.stack.setCurrentIndex(1))
        self.history.hide()
        right.addLayout(line(self.history,None,self.stop_btn,self.start_btn))
        self.make_results()
        self.switch(start)

    def make_results(self):
        page=QWidget()
        self.stack.addWidget(page)
        box=QVBoxLayout(page)
        box.setContentsMargins(0,0,0,0)
        self.summary=label("",3)
        self.summary.setWordWrap(True)
        box.addWidget(self.summary)
        self.outputs=QComboBox()
        self.outputs.currentIndexChanged.connect(self.preview)
        box.addWidget(self.outputs)
        self.preview_label=label("")
        self.preview_label.setMinimumSize(280,195)
        self.preview_label.setSizePolicy(QSizePolicy.Policy.Ignored,QSizePolicy.Policy.Ignored)
        self.preview_label.setAlignment(Qt.AlignmentFlag.AlignCenter)
        self.preview_label.setWordWrap(True)
        self.preview_label.setStyleSheet("background:white;color:#243c51;border-radius:7px;")
        box.addWidget(self.preview_label,1)
        self.notes=label("")
        self.notes.setWordWrap(True)
        self.notes.setTextInteractionFlags(Qt.TextInteractionFlag.TextSelectableByMouse)
        box.addWidget(self.notes)
        self.vmd=button(Message("用 VMD 查看","Open in VMD"),self.open_scene)
        self.table_btn=button(Message("查看数据","Data tables"),self.show_tables)
        self.folder=button(Message("输出目录","Output folder"),lambda:self.open_file(self.last))
        self.report=button(Message("完整报告","Full report"),lambda:self.open_file(self.last/"index.html"),True)
        box.addLayout(line(button(Message("返回设置","Back"),lambda:self.stack.setCurrentIndex(0)),None,
                           self.vmd,self.table_btn,self.folder,self.report))

    def switch(self,key):
        if self.busy: return
        self.stack.setCurrentIndex(0)
        self.key=key
        self.buttons[key].setChecked(True)
        self.mode.setVisible(key=="sites")
        self.group="fukui" if key=="sites" and self.mode.currentData() else key
        self.ext=FORMATS[key]+((".wfn",".wfx") if self.group=="fukui" else ())
        self.roles={"reorg":["A@A","B@A","B@B","A@B"],"fukui":["N","N+1","N−1"]}.get(self.group,[])
        bind_text(self.title,"setText",Message(*TASKS[key]))
        bind_text(self.hint,"setText",Message(*HINTS[key]))
        self.badge.setText("Gaussian  ·  Multiwfn" if key in ("esp","mo","sites","map") else "ChemView")
        self.options.setCurrentWidget(self.widgets[key].parentWidget())
        self.extra.setVisible(key in ("mo","map"))
        self.ray.setVisible(key in ("mo","map"))
        self.render_state()
        self.status.setText(tr("每次运行新建结果目录，保留原文件。","Each run uses a separate folder and keeps the original files."))
        self.prefill(self.main.path)
        self.populate()

    def prefill(self,source):
        if self.roles or self.busy: return
        paths=self.paths[self.group]
        if paths and paths!=[self.auto_paths.get(self.group)]: return
        path=Path(source) if source else None
        if path and path.suffix.lower() in self.ext and path.is_file():
            self.auto_paths[self.group]=str(path.resolve())
            paths[:]=[self.auto_paths[self.group]]
        elif self.group in self.auto_paths:
            paths.clear()
            self.auto_paths.pop(self.group)

    def follow_document(self,path,task=None):
        if self.busy: return
        if not self.custom_mo_colors:
            self.color_button.set_colors(self.main.view.orbital_colors)
        active=bool(self.main.view.current())
        if active!=self.rotate.isEnabled():
            self.rotate.setEnabled(active)
            self.rotate.setChecked(active)
        if task:
            self.switch(task)
            if path and Path(path).suffix.lower() in self.ext:
                self.add_paths([path])
        elif self.stack.currentIndex()==0:
            before=self.paths[self.group].copy()
            self.prefill(path)
            if self.paths[self.group]!=before: self.populate()

    def refresh_language(self):
        if not self.busy:
            self.populate()
            if not self.last:
                self.status.setText(tr("每次运行新建结果目录，保留原文件。","Each run uses a separate folder and keeps the original files."))
        if hasattr(self,"counts"):
            self.update_summary()

    def mark_mo_colors(self,colors):
        self.custom_mo_colors=True

    def render_state(self):
        enabled=self.key!="mo" or self.render.isChecked()
        self.extra.setEnabled(enabled)
        self.ray.setEnabled(enabled)
        self.iso.setEnabled(enabled)
        self.color_button.setEnabled(enabled)

    def populate(self):
        self.list.clear()
        values=self.paths[self.group]
        self.instructions.setText(("   →   ".join(self.roles)+"    |    " if self.roles else "")+
              tr("拖放或双击换文件    ","Drop files or double-click to replace    ")+"  ".join(self.ext))
        for i in range(max(len(values),len(self.roles))):
            role=self.roles[i] if self.roles else f"{i+1:02d}"
            path=values[i] if i<len(values) else ""
            item=QListWidgetItem(f"  {role}     "+(Path(path).name if path else tr("双击选择…","Double-click to select…")))
            item.setToolTip(path)
            item.setSizeHint(QSize(0,30))
            self.list.addItem(item)
        self.start_btn.setEnabled(bool(values) and (not self.roles or len(values)==len(self.roles)))

    def pick(self):
        files,_=QFileDialog.getOpenFileNames(self,self.title.text(),str(Path(self.main.path).parent) if self.main.path else "",
                                           "Files ("+" ".join("*"+s for s in self.ext)+")")
        self.add_paths(files)

    def tabs(self):
        self.add_paths([d.path for d in self.main.documents() if d.path and Path(d.path).suffix.lower() in self.ext])

    def add_paths(self,paths):
        values=self.paths[self.group]
        rejected=[]
        for raw in paths:
            if not raw: continue
            p=Path(raw).resolve()
            if str(p) in values: continue
            if not p.is_file() or p.suffix.lower() not in self.ext or (self.roles and len(values)>=len(self.roles)):
                rejected.append(p.name)
                continue
            values.append(str(p))
        self.populate()
        if rejected:
            self.status.setText(tr("不匹配或已超出输入数量，已跳过 ","Unsupported or too many files. Skipped ")+", ".join(rejected[:3]))

    def replace(self,item):
        i=self.list.row(item)
        values=self.paths[self.group]
        if i>len(values):
            self.status.setText(tr("请依次选择文件。","Fill the slots in order."))
            return
        path,_=QFileDialog.getOpenFileName(self,self.title.text(),"","Files ("+" ".join("*"+s for s in self.ext)+")")
        if path and path not in values and Path(path).suffix.lower() in self.ext:
            self.auto_paths.pop(self.group,None)
            values[i:i+1]=[str(Path(path).resolve())]
            self.populate()

    def remove(self):
        values=self.paths[self.group]
        for index in sorted([self.list.row(item) for item in self.list.selectedItems()],reverse=True):
            if index<len(values): values.pop(index)
        self.populate()

    def clear(self):
        self.paths[self.group].clear()
        self.populate()

    def move_row(self,delta):
        v=self.paths[self.group]
        i=self.list.currentRow()
        j=i+delta
        if 0<=i<len(v) and 0<=j<len(v):
            v[i],v[j]=v[j],v[i]
            self.populate()
            self.list.setCurrentRow(j)

    def dragEnterEvent(self,event):
        if not self.busy and event.mimeData().hasUrls():
            event.acceptProposedAction()

    def dropEvent(self,event):
        if not self.busy:
            self.stack.setCurrentIndex(0)
            self.add_paths([url.toLocalFile() for url in event.mimeData().urls() if url.isLocalFile()])
            event.acceptProposedAction()

    def directory(self):
        path=QFileDialog.getExistingDirectory(self,self.title.text(),self.dest.text())
        if path: self.dest.setText(path)

    def configure(self):
        dialog=QDialog(self)
        dialog.setWindowTitle(self.config_btn.text().rstrip("…"))
        dialog.resize(680,320)
        box=QFormLayout(dialog)
        helptext=label(tr("CHK 转换需要 Gaussian formchk，波函数分析使用 Multiwfn。VMD 为可选查看器，ChemView 可以直接渲染。",
                         "Gaussian formchk converts CHK files. Wavefunction analysis uses Multiwfn. VMD is optional for viewing scenes."))
        helptext.setWordWrap(True)
        box.addRow(helptext)
        edits={}
        def choose(edit):
            path,_=QFileDialog.getOpenFileName(dialog,"Windows",edit.text(),"Programs (*.exe)")
            if path: edit.setText(path)
        for k,n in [("mw","Multiwfn.exe"),("formchk","formchk.exe"),("vmd","vmd.exe"),("tachyon","Tachyon")]:
            edit=edits[k]=QLineEdit(self.tools[k])
            edit.setPlaceholderText(tr("未配置","Not configured"))
            box.addRow(n,line(edit,button(tr("浏览…","Browse…"),lambda checked=False,e=edit:choose(e))))
        spin=QSpinBox()
        spin.setRange(1,os.cpu_count() or 1)
        spin.setValue(self.threads)
        box.addRow(tr("Multiwfn 线程","Multiwfn threads"),spin)
        btn=QDialogButtonBox(QDialogButtonBox.StandardButton.Ok|QDialogButtonBox.StandardButton.Cancel)
        btn.accepted.connect(dialog.accept)
        btn.rejected.connect(dialog.reject)
        box.addRow(btn)
        if not dialog.exec(): return False
        values={k:edit.text().strip().strip('"') for k,edit in edits.items()}
        for path in values.values():
            if path and (not Path(path).is_file() or Path(path).suffix.lower()!=".exe"):
                QMessageBox.warning(self,self.windowTitle(),tr("请选择有效程序。","Select a valid executable.")+"\n"+path)
                return False
        self.tools=values
        for k,v in values.items():
            self.settings.setValue(EXECUTABLE_SETTING if k=="mw" else "quick/"+k,v)
        self.threads=spin.value()
        self.settings.setValue("quick/threads",self.threads)
        self.settings.sync()
        self.executable_changed.emit(self.tools["mw"])
        return True

    def run(self):
        if self.busy: return
        files=list(self.paths[self.group])
        if not files or self.roles and len(files)!=len(self.roles): return
        for path in files:
            if not Path(path).is_file():
                self.status.setText(tr("文件不存在。","Missing file. ")+path)
                return
            idx=self.main.find_document(path)
            if idx>=0 and self.main.documents()[idx].editor.is_plain_modified():
                self.status.setText(tr("分析使用磁盘上的文件，请先保存修改。","Save edits before analyzing this file. ")+Path(path).name)
                return
        needs=[]
        if any(Path(p).suffix.lower()==".chk" for p in files): needs.append("formchk")
        if self.key in ("map","esp","sites") or self.key=="mo" and self.render.isChecked(): needs.append("mw")
        ray=self.ray.isChecked() and self.key in ("mo","map") and self.ray.isEnabled()
        if ray: needs.extend(["vmd","tachyon"])
        if any(not Path(self.tools[k]).is_file() for k in needs):
            if not self.configure(): return
            if any(not Path(self.tools[k]).is_file() for k in needs):
                missing=", ".join({"vmd":"VMD","mw":"Multiwfn","tachyon":"Tachyon","formchk":"formchk"}[k] for k in needs if not Path(self.tools[k]).is_file())
                self.status.setText(tr("缺少外部程序  ","Missing programs  ")+missing)
                return
        base=Path(self.dest.text().strip()).expanduser()
        if not base.is_absolute():
            self.status.setText(tr("请选择完整的输出目录。","Choose an absolute output directory."))
            return
        q=self.main.view.rotation
        selection=self.atoms.currentData()
        cfg=dict(key=self.key,files=files,threads=self.threads,fukui=self.group=="fukui",ray=ray,
                 pixels=self.px.currentData(),grid=self.grid.currentData(),render=self.render.isChecked(),
                 iso=self.iso.value(),bound=self.bound.value(),keep=self.keep.isChecked(),crop=self.crop.isChecked(),
                 rotation=[q.scalar(),q.x(),q.y(),q.z()] if self.rotate.isChecked() else None,
                 spin=self.spin.currentData(),spec=self.typed.text().strip(),scale=self.scale.value(),
                 selection=self.indices.text().strip() if selection=="custom" else selection,
                 width=self.uvwidth.value() if self.key=="uv" else self.irwidth.value(),
                 language="en" if in_english() else "zh",**self.tools)
        if self.key=="mo" and self.render.isChecked():
            cfg["orbital_colors"]=self.color_button.colors.to_record()
        try:
            base.mkdir(parents=True,exist_ok=True)
            dest=Path(tempfile.mkdtemp(prefix=datetime.now().strftime("%Y%m%d-%H%M%S_")+self.group+"_",dir=base))
            (dest/"request.json").write_text(json.dumps(cfg,ensure_ascii=False,indent=2),encoding="utf-8")
        except OSError as e:
            self.status.setText(str(e))
            return
        self.settings.setValue("quick/dest",str(base))
        self.last=dest
        self.history.hide()
        self.set_busy(True)
        self.status.setText(tr("正在启动分析…","Starting analysis…"))
        script=Path(engine.__file__).resolve()
        env=QProcessEnvironment.systemEnvironment()
        env.insert("QT_QPA_PLATFORM","offscreen")
        self.job.setProcessEnvironment(env)
        self.job.setWorkingDirectory(str(script.parent))
        self.job.setProcessChannelMode(QProcess.ProcessChannelMode.MergedChannels)
        self.job.setStandardOutputFile(str(dest/"worker.log"))
        args = (["--quick-worker", str(dest)] if getattr(sys, "frozen", False)
                else ["-B", "-X", "utf8", str(script), str(dest)])
        self.job.start(sys.executable, args)

    def set_busy(self,value):
        self.busy=value
        self.busy_changed.emit(value)
        self.inputs.setEnabled(not value)
        self.config_btn.setEnabled(not value)
        for b in self.buttons.values(): b.setEnabled(not value)
        self.start_btn.setEnabled(not value)
        self.stop_btn.setVisible(value)
        self.stop_btn.setEnabled(value)
        self.progress.setVisible(value)
        if value: self.timer.start()
        else: self.timer.stop()

    def stop(self):
        if not self.busy: return
        try:
            (self.last/"STOP").touch()
            self.status.setText(tr("正在停止，等待当前操作结束…","Stopping after the current operation…"))
            self.stop_btn.setEnabled(False)
        except OSError as exc:
            self.status.setText(str(exc))

    def refresh(self):
        if not self.busy or not self.stop_btn.isEnabled(): return
        try:
            value=(self.last/"progress.txt").read_text(encoding="utf-8")
            if value: self.status.setText(value)
        except (OSError,UnicodeError): pass

    def problem(self,error):
        if error==QProcess.ProcessError.FailedToStart:
            self.set_busy(False)
            self.status.setText(self.job.errorString())

    def update_summary(self):
        canceled,interrupted,ok,partial,failed=self.counts
        headline=tr("已停止","Stopped") if canceled else tr("分析中断","Interrupted") if interrupted else tr("分析完成","Analysis complete")
        self.summary.setText(headline+tr(f"    成功 {ok}    部分结果 {partial}    失败 {failed}",
                                         f"    {ok} complete    {partial} partial    {failed} failed"))
        if not self.busy: self.status.setText(self.summary.text())
        return headline

    def worker_done(self,code,state):
        self.set_busy(False)
        canceled=code==2 and (self.last/"STOP").exists()
        try:
            data=json.loads((self.last/"results.json").read_text(encoding="utf-8"))["results"]
        except (OSError,ValueError,KeyError):
            data=[]
        ok=sum(r["status"]=="ok" for r in data)
        partial=sum(r["status"]=="partial" for r in data)
        self.counts=(canceled,bool(code or not data),ok,partial,len(data)-ok-partial)
        headline=self.update_summary()
        self.report.setEnabled((self.last/"index.html").is_file())
        self.tables=sorted(self.last.glob("*.csv"))+sorted(self.last.glob("*/*.csv"))
        self.table_btn.setEnabled(bool(self.tables))
        self.history.show()
        self.gallery=[]
        self.outputs.blockSignals(True)
        self.outputs.clear()
        def add(name,img,txt,details,scene=None):
            self.outputs.addItem(name)
            self.gallery.append((img,txt,details,scene))
        if not data or code and not canceled:
            detail=tr("请查看输出目录中的 worker.log 或 failure.txt。","Check worker.log or failure.txt in the output folder.")
            add(headline,None,headline,"" if canceled else detail)
        for img in sorted(self.last.glob("levels*.png")):
            add(img.name,img,tr("轨道能级","Orbital energies"),tr("完整数据见 levels.csv。","See levels.csv for all values."))
        for item in data:
            folder=self.last/item["folder"]
            txt=item["summary"]
            notes="   ".join(item["notes"])
            scenes=[folder/s for s in item["scenes"]]
            for filename in item["images"] or [None]:
                img=folder/filename if filename else None
                scene=next((p for p in scenes if img and p.parent.name==img.stem.removesuffix("_VMD") and p.is_file()),None)
                add(folder.name+"    /    "+(filename or item["status"]),img,txt,notes,scene)
        self.outputs.blockSignals(False)
        self.stack.setCurrentIndex(1)
        self.outputs.setCurrentIndex(0)
        self.preview()
        QTimer.singleShot(80,self.preview)

    def preview(self,*args):
        i=self.outputs.currentIndex()
        if i<0 or not hasattr(self,"gallery") or i>=len(self.gallery): return
        image,summary,notes,self.selected_scene=self.gallery[i]
        self.vmd.setVisible(bool(self.selected_scene))
        self.notes.setToolTip(notes)
        self.notes.setText((summary+"\n" if image else "")+(notes if len(notes)<=220 else notes[:217]+"…"))
        self.preview_label.setText(summary)
        if image:
            reader=QImageReader(str(image))
            reader.setScaledSize(reader.size().scaled(self.preview_label.size(),Qt.AspectRatioMode.KeepAspectRatio))
            pix=QPixmap.fromImage(reader.read())
            if not pix.isNull(): self.preview_label.setPixmap(pix)

    def resizeEvent(self,event):
        super().resizeEvent(event)
        if hasattr(self,"gallery") and self.stack.currentIndex()==1:
            if not hasattr(self,"repaint_timer"):
                self.repaint_timer=QTimer(self)
                self.repaint_timer.setSingleShot(True)
                self.repaint_timer.timeout.connect(self.preview)
            self.repaint_timer.start(100)

    def open_file(self,path):
        if not QDesktopServices.openUrl(QUrl.fromLocalFile(str(path))):
            QMessageBox.warning(self,"ChemView",str(path))

    def show_tables(self):
        dialog=QDialog(self)
        dialog.resize(940,580)
        dialog.setWindowTitle(self.table_btn.text())
        layout=QVBoxLayout(dialog)
        picker=QComboBox()
        table=QTableWidget()
        table.setEditTriggers(QAbstractItemView.EditTrigger.NoEditTriggers)
        table.setAlternatingRowColors(True)
        layout.addWidget(picker)
        layout.addWidget(table)
        for path in self.tables:
            picker.addItem(path.relative_to(self.last).as_posix())
        def fill(i):
            table.clear()
            path=self.tables[i]
            try:
                with path.open(encoding="utf-8-sig",newline="") as stream:
                    rows=csv.reader(stream)
                    header=next(rows)
                    values=list(rows)
            except (OSError,ValueError,StopIteration,csv.Error) as exc:
                QMessageBox.warning(dialog,"ChemView",str(exc))
                return
            table.setColumnCount(len(header))
            table.setHorizontalHeaderLabels(header)
            table.setRowCount(len(values))
            for row,fields in enumerate(values):
                for col,val in enumerate(fields):
                    table.setItem(row,col,QTableWidgetItem(val))
            table.resizeColumnsToContents()
            table.scrollToTop()
        picker.currentIndexChanged.connect(fill)
        filename=self.gallery[self.outputs.currentIndex()][0]
        idx=next((i for i,p in enumerate(self.tables) if filename and p.parent==filename.parent),0)
        if idx: picker.setCurrentIndex(idx)
        else: fill(0)
        dialog.exec()
        dialog.deleteLater()

    def open_scene(self):
        if not self.selected_scene: return
        if not Path(self.tools["vmd"]).is_file():
            if not self.configure() or not Path(self.tools["vmd"]).is_file(): return
        with external_dll_search():
            ok,_=QProcess.startDetached(self.tools["vmd"],["-e","view.tcl"],str(self.selected_scene.parent))
        if not ok:
            QMessageBox.warning(self,"VMD",tr("无法启动 VMD，请检查程序路径。","Check the path to VMD."))
