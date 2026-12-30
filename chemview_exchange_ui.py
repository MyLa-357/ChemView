"""Replace one recognized ligand. Explicit source choice, donor review and ranked 3D poses."""
from pathlib import Path
import re
import numpy as np
from PySide6.QtGui import QMatrix3x3, QQuaternion
from PySide6.QtCore import Qt, QTimer, QSignalBlocker
from PySide6.QtWidgets import (QAbstractItemView, QCheckBox, QComboBox, QDialog, QDoubleSpinBox,
    QFileDialog, QFrame, QHBoxLayout, QHeaderView, QLabel, QLineEdit, QPlainTextEdit, QPushButton,
    QSizePolicy, QSpinBox, QSplitter, QStackedWidget, QTableWidget, QTableWidgetItem, QVBoxLayout, QWidget)
import chemview_app as cv
import chemview_exchange as geo
import chemview_exchange_sources as sources
from chemview_ligand_recognition import LigandHit, split_fragments
from chemview_tasks import tr, background, guarded

SHEET = """
QDialog#exchange {background:#f4f6fa;}
QDialog#exchange QWidget {font-family:"Segoe UI Variable","Segoe UI","Microsoft YaHei UI","Microsoft YaHei";
  font-size:14px;color:#1b2d42;}
QDialog#exchange QFrame[panel="true"] {background:white;border-radius:10px;border:1px solid #dce3eb;}
QDialog#exchange QLabel {background:transparent;border:none;padding:0;}
QDialog#exchange QLabel[role="title"] {font-size:20px;font-weight:600;}
QDialog#exchange QLabel[role="heading"] {font-size:16px;font-weight:600;}
QDialog#exchange QLabel[role="note"] {color:#52657a;font-size:13px;}
QDialog#exchange QComboBox,QDialog#exchange QLineEdit,QDialog#exchange QPushButton,
QDialog#exchange QAbstractSpinBox,QDialog#exchange QPlainTextEdit {
  background:#fff;color:#1b2d42;border:1px solid #d3dde8;border-bottom-color:#aab9c9;
  border-radius:6px;padding:4px 8px;min-height:23px;}
QDialog#exchange QComboBox {padding-right:22px;}
QDialog#exchange QComboBox QAbstractItemView {background:white;color:#1b2d42;selection-background-color:#e3effb;selection-color:#143658;}
QDialog#exchange QLineEdit:focus,QDialog#exchange QPlainTextEdit:focus {border-bottom:2px solid #0067b8;}
QDialog#exchange QPushButton:hover {background:#eaf4ff;border-color:#98bee0;}
QDialog#exchange QPushButton[primary="true"] {background:#0067b8;color:#fff;border-color:#0059a0;font-weight:600;padding:5px 16px;}
QDialog#exchange QPushButton[primary="true"]:hover {background:#005a9e;}
QDialog#exchange QPushButton:disabled,QDialog#exchange QAbstractSpinBox:disabled {background:#edf1f6;color:#8793a3;border-color:#dce4ec;}
QDialog#exchange QTableWidget {border:1px solid #e0e6ee;background:white;alternate-background-color:#f8fafc;
  selection-background-color:#dceeff;selection-color:#0b477f;outline:none;}
QDialog#exchange QTableWidget::item {border:none;padding:0 4px;}
QDialog#exchange QTableWidget::item:selected {background:#dceeff;color:#0b477f;}
QDialog#exchange QHeaderView::section {border:none;background:#eef3f9;color:#3c5369;font-weight:600;padding:6px;}
QDialog#exchange QCheckBox {background:transparent; spacing:5px;}
QDialog#exchange QSplitter::handle {background:transparent;}
"""


def label(text="",role="note",wrap=False):
    w = QLabel(text)
    w.setTextFormat(Qt.TextFormat.PlainText)
    w.setProperty("role",role)
    w.setWordWrap(wrap)
    if wrap:
        w.setMinimumWidth(60)
        w.setSizePolicy(QSizePolicy.Ignored,QSizePolicy.Preferred)
    return w


def button(text,slot,primary=False):
    b = QPushButton(text)
    b.setAutoDefault(False)
    b.setProperty("primary",primary)
    b.clicked.connect(lambda checked=False:guarded(b,slot))
    return b


def row(layout,*items):
    h = QHBoxLayout()
    h.setSpacing(7)
    for item in items:
        if item is None:
            h.addStretch()
        else:
            h.addWidget(item)
    layout.addLayout(h)
    return h


def combo():
    w = QComboBox()
    w.setMinimumContentsLength(5)
    w.setSizeAdjustPolicy(QComboBox.AdjustToMinimumContentsLengthWithIcon)
    w.setSizePolicy(QSizePolicy.Expanding,QSizePolicy.Fixed)
    return w


def panel():
    w = QFrame()
    w.setProperty("panel",True)
    layout = QVBoxLayout(w)
    layout.setSpacing(10)
    layout.setContentsMargins(15,15,15,15)
    return w,layout


def atom_name(atoms,index):
    return f"{cv.Z_SYMBOL.get(atoms[index][0],'?')}{index+1}"


class DonorView(cv.MolView):
    # Selection order and IDs already have dedicated fields beside this view.
    def draw_scene_info(self,*args):
        pass


def presentation(view,focus=None):
    """Show the broad face of the ligand, with the site on the left. Camera only."""
    xyz=geo.points(view.current()['atoms'])
    if len(xyz)<2:
        return
    rel=xyz-xyz.mean(0)
    if focus:
        local=xyz[list(focus.indices)]
        direction=local.mean(0)-xyz[list(focus.metals)].mean(0)
    else:
        local=xyz
        direction=np.linalg.svd(rel,full_matrices=False)[2][0]
    if np.linalg.norm(direction)<1e-7:
        return
    right=geo.unit(direction)
    shape=local-local.mean(0)
    transverse=shape-(shape@right)[:,None]*right
    up=np.linalg.svd(transverse,full_matrices=False)[2][0]
    if np.linalg.norm(transverse)<1e-6:
        up=np.eye(3)[np.argmin(abs(right))]
    depth=geo.unit(np.cross(right,up))
    up=np.cross(depth,right)
    basis=QMatrix3x3([*right,*up,*depth])
    view._set_rotation(QQuaternion.fromEulerAngles(9,-13,0)*QQuaternion.fromRotationMatrix(basis))
    xy=np.array([view.rotate(v)[:2] for v in rel])
    w,h=max(1,view.width()),max(1,view.height())
    span=np.ptp(xy,axis=0)+1.55
    scale=min(.90*w/span[0],.91*h/span[1])
    view.zoom=min(3.0,scale*max(.9,np.linalg.norm(rel,axis=1).max())/(min(w,h)*.36))
    mid=(xy.min(0)+xy.max(0))/2
    view.pan=cv.QPointF(-mid[0]*scale,mid[1]*scale)
    view.update()


def snapshot(main, hit):
    v = main.view
    if not v.current() or v.current().get('cell'):
        raise ValueError(tr("请在独立分子结构中替换配体。","Replace ligands in a molecular, nonperiodic structure."))
    atoms = [list(a) for a in v.current()['atoms']]
    bonds = list(v.displayed_bonds())
    groups,_ = split_fragments(atoms,bonds)
    if not any(h is hit for h in v.ligand_hits) or not any(
            (tuple(g),d,m)==(hit.indices,hit.donors,hit.metals) for g,d,m in groups):
        raise ValueError(tr("结构或配位关系已变，请重新识别。","The structure changed. Identify ligands again."))
    return atoms,bonds


class ExchangeDialog(QDialog):
    def __init__(self,main,hit):
        super().__init__(main.ligand_dialog or main)
        self.main,self.hit,self.view,self.frame = main,hit,main.view,main.view.current()
        self.atoms,self.bonds = snapshot(main,hit)
        self.pairs = geo.contacts(hit,self.bonds)
        if not self.pairs:
            raise ValueError(tr("当前片段没有连接的金属。","This fragment has no metal contact."))
        self.source_name = f"{main.document.name} · Step {main.view.idx+1}"
        self.db = sources.databases()
        self.serial = self.revision = 0
        self.entries,self.pool = [],[]
        self.item = self.fit = self.result = None
        self.offset = 0
        self.setObjectName("exchange")
        self.setWindowTitle(tr("替换配体","Replace Ligand"))
        self.setWindowFlags(self.windowFlags() | Qt.WindowMaximizeButtonHint)
        self.setStyleSheet(SHEET)
        self.setAcceptDrops(True)
        root = QVBoxLayout(self)
        root.setContentsMargins(17,14,17,14)
        root.setSpacing(12)
        self.site = combo()
        self.site.setMinimumWidth(220)
        name = lambda i:atom_name(self.atoms,i)
        site_labels = [f"{name(m)}–{name(d)}" for m,d in self.pairs]
        if len(self.pairs)>1:
            self.site.addItem(tr("全部位点","All sites")+" · "+" / ".join(site_labels),self.pairs)
        for pair,text in zip(self.pairs,site_labels):
            m,d = pair
            self.site.addItem(f"{text}   ·   {cv.distance(self.atoms[m],self.atoms[d]):.3f} Å",(pair,))
        self.site.currentIndexChanged.connect(self.change_sites)
        title = label(tr("替换配体","Replace Ligand"),"title")
        old = label(f"{hit.label[:34]}   ·   {hit.formula}   ·   {len(hit.indices)} "+tr("个原子","atoms"))
        old.setToolTip(self.source_name+"\n"+', '.join(name(i) for i in hit.indices))
        row(root,title,old,None,label(tr("原配位位点","Original site")),self.site)
        self.split=QSplitter(Qt.Horizontal)
        self.split.setChildrenCollapsible(False)
        self.split.setHandleWidth(12)
        root.addWidget(self.split,1)
        left,l = panel()
        right,r = panel()
        left.setMinimumWidth(295)
        right.setMinimumWidth(490)
        self.split.addWidget(left)
        self.split.addWidget(right)
        self.split.setStretchFactor(0,0)
        self.split.setStretchFactor(1,1)
        self._source_controls(l)
        self._preview_controls(r)
        self.confirm=button(tr("在新标签页打开","Open in New Tab"),self.commit,True)
        self.confirm.setEnabled(False)
        note=label(tr("生成未优化初猜，保留原文件。请复核供体、氢原子、电荷及自旋多重度。",
                      "Unoptimized guess. Original preserved. Check donors, H atoms, charge and spin."),wrap=True)
        row(root,note,button(tr("取消","Cancel"),self.reject),self.confirm).setStretch(0,1)
        self.query_timer=QTimer(self,interval=220,singleShot=True)
        self.query_timer.timeout.connect(lambda:self.populate(0))
        self.fit_timer=QTimer(self,interval=145,singleShot=True)
        self.fit_timer.timeout.connect(self.start_fit)
        self.finished.connect(self.stop)
        screen=main.screen().availableGeometry()
        self.resize(min(1140,screen.width()-38),min(747,screen.height()-65))
        self.split.setSizes([370,715])
        self.switch()

    def add_collections(self):
        for key in self.db:
            if key.startswith("user:") and self.source.findData(key)<0:
                self.source.addItem(tr("我的库 · ","My library · ")+key[5:],key)

    def import_library(self):
        from chemview_import_ui import choose_import
        result=choose_import(self,sources.personal_library_path(),cv.parse_content)
        if not result:
            return
        catalog=getattr(self.main.rare_earth_dialog,"catalog",None)
        if catalog is not None:
            catalog.show_import(*result)
        self.db=sources.databases()
        if self.source.findData("personal")<0:
            self.source.addItem(tr("个人配体库","Personal library"),"personal")
        self.add_collections()
        kind=result[0] if result[0].startswith("user:") else "personal"
        with QSignalBlocker(self.source):
            self.source.setCurrentIndex(self.source.findData(kind))
        self.switch()

    def _source_controls(self,l):
        row(l,label(tr("选择新配体","Choose a Ligand"),"heading"),None,
            button(tr("导入库…","Import library…"),self.import_library))
        self.source=combo()
        choices=[('rare',tr("稀土配体库 · 三维记录","Rare Earth · 3D records")),
                 ('screen',tr("tmcinvdes·配体初筛库","tmcinvdes · Ligand Screening")),
                 ('tmqmg',"tmQMg-L"),('personal',tr("个人配体库","Personal library")),
                 ('open',tr("工作台 · 已打开结构及片段","Open structures & fragments")),
                 ('templates',tr("常用分子模板","Molecular templates")),
                 ('file',tr("本地文件 · 支持拖入","Local file · drag and drop")),
                 ('paste',tr("粘贴坐标 / XYZ","Paste coordinates / XYZ")),
                 ('pubchem',tr("PubChem · 在线查询","PubChem · online lookup"))]
        for kind,text in choices:
            if kind in ('rare','screen','tmqmg','personal') and kind not in self.db:
                continue
            if kind=='templates' and not sources.TEMPLATE_DIR.is_dir():
                continue
            self.source.addItem(text,kind)
        self.add_collections()
        self.source.currentIndexChanged.connect(self.switch)
        l.addWidget(self.source)
        self.query=QLineEdit()
        self.query.setClearButtonEnabled(True)
        self.query.setPlaceholderText(tr("名称、编号、分子式或 SMILES","Name, ID, formula or SMILES"))
        self.query.textChanged.connect(self.filter_changed)
        self.query.returnPressed.connect(self.query_now)
        l.addWidget(self.query)
        self.read_file=button(tr("选择文件…","Choose File…"),self.browse)
        self.read_file.setToolTip("XYZ · MOL · SDF · MOL2 · GJF · COM · LOG · OUT · FCHK")
        l.addWidget(self.read_file)
        self.raw=QPlainTextEdit()
        self.raw.setPlaceholderText(tr("粘贴完整 XYZ 或每行「元素 x y z」，单位 Å。","Paste XYZ or element x y z per line in Å."))
        self.raw.setMaximumHeight(125)
        self.raw.textChanged.connect(self.clear_pool)
        l.addWidget(self.raw)
        self.read_text=button(tr("读取坐标","Read Coordinates"),self.read_coordinates)
        l.addWidget(self.read_text)
        self.online=QWidget()
        net=QVBoxLayout(self.online)
        net.setContentsMargins(0,0,0,0)
        self.lookup=combo()
        for key,desc in [('name',tr("英文名称","Name")),('cid','CID'),('smiles','SMILES'),('inchi','InChI'),('inchikey','InChIKey')]:
            self.lookup.addItem(desc,key)
        self.lookup.currentIndexChanged.connect(self.clear_pool)
        self.fetch=button(tr("查询三维结构","Fetch 3D"),self.query_now)
        row(net,self.lookup,self.fetch)
        net.addWidget(label(tr("点击查询或按回车，仅向 PubChem 发送上方检索词。","Only the query is sent to PubChem on Fetch or Enter."),wrap=True))
        l.addWidget(self.online)
        self.list=QTableWidget(0,2)
        self.list.setHorizontalHeaderLabels([tr("配体 / 编号","Ligand / ID"),tr("分子式","Formula")])
        self.list.setSelectionBehavior(QAbstractItemView.SelectRows)
        self.list.setSelectionMode(QAbstractItemView.SingleSelection)
        self.list.setEditTriggers(QAbstractItemView.NoEditTriggers)
        self.list.setAlternatingRowColors(True)
        self.list.setShowGrid(False)
        self.list.verticalHeader().hide()
        self.list.verticalHeader().setDefaultSectionSize(34)
        self.list.horizontalHeader().setSectionResizeMode(0,QHeaderView.Stretch)
        self.list.setColumnWidth(1,114)
        self.list.currentCellChanged.connect(self.pick)
        l.addWidget(self.list,1)
        self.previous=button("‹",lambda:self.populate(max(self.offset-sources.PAGE,0)))
        self.next=button("›",lambda:self.populate(self.offset+sources.PAGE))
        self.previous.setToolTip(tr("上一页","Previous page"))
        self.next.setToolTip(tr("下一页","Next page"))
        self.count=label()
        row(l,self.count,None,self.previous,self.next)

    def _preview_controls(self,r):
        self.title=label(tr("放置预览","Placement"),"heading")
        self.title.setSizePolicy(QSizePolicy.Ignored,QSizePolicy.Preferred)
        self.focus=QCheckBox(tr("突出配体","Focus ligand"))
        self.focus.setChecked(True)
        self.focus.toggled.connect(self.show_focus)
        self.mode=combo()
        self.mode.addItems([tr("替换预览","Preview"),tr("新配体 · 点选供体","Ligand · pick donors"),tr("原结构","Original")])
        self.mode.setMinimumWidth(172)
        self.mode.setMaximumWidth(210)
        row(r,self.title,self.focus,self.mode).setStretch(0,1)
        self.stack=QStackedWidget()
        self.preview,self.donor_view,self.original=cv.MolView(pick_atoms=False),DonorView(),cv.MolView(pick_atoms=False)
        for v in (self.preview,self.donor_view,self.original):
            v.chemcraft_view=False
            v.setMinimumSize(160,140)
            v.set_background('#f4f8fc')
            self.stack.addWidget(v)
        self.original.set_data({'frames':[dict(atoms=self.atoms,label="",bonds=[(i,j) for i,j,*_ in self.bonds],
                                                bond_orders=self.bonds)]})
        self.original.ligand_focus=self.hit
        self.donor_view.show_element_labels=True
        self.donor_view.show_atom_numbers=True
        self.donor_view.selectionChanged.connect(self.picked_atom)
        self.mode.currentIndexChanged.connect(self.stack.setCurrentIndex)
        self.mode.currentIndexChanged.connect(self.orient_donor)
        self.mode.currentIndexChanged.connect(self.show_focus)
        r.addWidget(self.stack,1)
        self.meta=label("",wrap=True)
        self.meta.setTextInteractionFlags(Qt.TextSelectableByMouse)
        r.addWidget(self.meta)
        self.donors=QLineEdit()
        self.donors.setMinimumWidth(60)
        self.donors.setMaximumWidth(145)
        self.donors.setPlaceholderText("1, 2")
        self.donors.textEdited.connect(self.edited)
        self.pick_btn=button(tr("点选","Pick"),lambda:self.mode.setCurrentIndex(1))
        self.length=QDoubleSpinBox()
        self.length.setRange(.0,12.)
        self.length.setDecimals(3)
        self.length.setSpecialValueText(tr("自动","Auto"))
        self.length.setSuffix(" Å")
        self.length.setSingleStep(.05)
        self.length.setMinimumWidth(100)
        self.length.setKeyboardTracking(False)
        self.length.setToolTip(tr("默认沿用原距离，加上新旧供体共价半径之差。","Original length plus the difference in donor covalent radii."))
        self.length.valueChanged.connect(self.schedule)
        self.auto=button(tr("自动摆放","Auto Fit"),self.schedule)
        self.auto.setToolTip(tr("按当前供体和距离重新搜索，清零角度微调。","Search again with the current donors and length. Reset roll."))
        row(r,label(tr("供体序号","Donor IDs")),self.donors,self.pick_btn,None,label("M–L"),self.length,self.auto)
        self.poses=combo()
        self.poses.currentIndexChanged.connect(self.change_pose)
        self.adjust=QSpinBox()
        self.adjust.setRange(-180,180)
        self.adjust.setSuffix("°")
        self.adjust.setSingleStep(5)
        self.adjust.setKeyboardTracking(False)
        self.adjust.valueChanged.connect(self.twist)
        self.adjust.setMinimumWidth(88)
        row(r,label(tr("候选","Pose")),self.poses,label(tr("微调","Roll")),self.adjust)
        self.status=label("",wrap=True)
        self.status.setMinimumHeight(38)
        r.addWidget(self.status)

    def stop(self,*_):
        self.serial+=1
        self.revision+=1
        self.query_timer.stop()
        self.fit_timer.stop()

    def message(self,text,level="wait"):
        palette={"wait":("#435a76","#eff4fa"),"ok":("#116850","#e3f6ee"),"error":("#963a17","#fff0e6")}
        fg,bg=palette[level]
        self.status.setStyleSheet(f"QLabel{{color:{fg};background:{bg};padding:6px 10px;border-radius:6px;}}")
        self.status.setText(str(text))
        self.status.setToolTip(str(text))

    def invalidate(self):
        self.revision+=1
        self.fit_timer.stop()
        self.result=self.fit=None
        self.confirm.setEnabled(False)
        with QSignalBlocker(self.poses):
            self.poses.clear()
        with QSignalBlocker(self.adjust):
            self.adjust.setValue(0)
        self.adjust.setEnabled(False)
        self.preview.set_data(None)

    def clear_item(self):
        self.invalidate()
        self.item=None
        self.title.setText(tr("原配体","Original ligand")+" · "+self.hit.formula)
        self.meta.clear()
        self.donors.clear()
        self.donor_view.set_data(None)
        self.mode.setCurrentIndex(2)
        for w in (self.donors,self.auto,self.pick_btn,self.length):
            w.setEnabled(False)

    def clear_pool(self,*_):
        self.serial+=1
        self.pool=[]
        self.rows([],0)
        self.message(tr("请选择或载入新配体。","Choose or load a ligand."))

    def switch(self,*_):
        self.query_timer.stop()
        kind=self.source.currentData()
        with QSignalBlocker(self.query):
            self.query.clear()
        self.query.setVisible(kind not in ('paste','file'))
        self.query.setPlaceholderText(tr("输入查询内容后点击查询","Enter a query and click Fetch") if kind=='pubchem'
                                      else tr("名称、编号、分子式或 SMILES","Name, ID, formula or SMILES"))
        self.read_file.setVisible(kind=='file')
        self.raw.setVisible(kind=='paste')
        self.read_text.setVisible(kind=='paste')
        self.online.setVisible(kind=='pubchem')
        self.clear_pool()
        if kind in self.db:
            self.populate(0)
        elif kind=='open':
            for doc in self.main.documents():
                frame=doc.view.current()
                if frame and not frame.get("cell") and (doc.data or {}).get("type")!="SMILES" and not (doc.data or {}).get("sketch"):
                    self.pool.extend(sources.fragments(f"{doc.name} · Step {doc.view.idx+1}",frame,doc.data.get("charge"),
                                                       list(doc.view.displayed_bonds())))
            self.populate(0)
        elif kind=='templates':
            self.pool=sources.templates()
            self.populate(0)

    def filter_changed(self,*_):
        if self.source.currentData()=='pubchem':
            self.clear_pool()
            return
        self.serial+=1
        self.rows([],0)
        self.query_timer.start()

    def query_now(self):
        self.query_timer.stop()
        if self.source.currentData()=='pubchem':
            term=self.query.text().strip()
            method=self.lookup.currentData()
            self.clear_pool()
            if term:
                self.request(lambda:sources.pubchem(method,term),self.receive)
        else:
            self.populate(0)

    def browse(self):
        path=QFileDialog.getOpenFileName(self,tr("选择配体结构","Choose ligand"),"",
             "3D (*.xyz *.mol *.mol2 *.sdf *.gjf *.com *.log *.out *.fch *.fchk);;All (*)")[0]
        if path:
            self.load_file(path)

    def dragEnterEvent(self,event):
        if event.mimeData().hasUrls() and all(url.isLocalFile() for url in event.mimeData().urls()):
            event.acceptProposedAction()

    def dropEvent(self,event):
        paths=[url.toLocalFile() for url in event.mimeData().urls() if url.isLocalFile()]
        if paths:
            event.acceptProposedAction()
            self.load_file(*paths)

    def load_file(self,*paths):
        self.source.setCurrentIndex(self.source.findData("file"))
        self.clear_pool()
        self.request(lambda:[x for path in paths for x in sources.from_file(path)],self.receive)

    def read_coordinates(self):
        text=self.raw.toPlainText()
        self.clear_pool()
        self.request(lambda:[sources.coordinates(text,"XYZ")],self.receive)

    def receive(self,items):
        self.pool=items
        self.populate(0)

    def request(self,fn,done):
        self.serial+=1
        serial=self.serial
        self.message(tr("正在读取配体…","Loading ligand…"))
        background(self,fn,lambda data:done(data) if self.serial==serial else None,
                   lambda e:self.message(e,"error") if self.serial==serial else None)

    def populate(self,offset):
        kind=self.source.currentData()
        term=self.query.text().strip()
        if kind in self.db:
            path=self.db[kind]
            self.rows([],offset)
            self.request(lambda:sources.page(path,kind,term,offset),lambda data:self.rows(data,offset))
        else:
            items=[(i,x.label,x.formula,'',x.label) for i,x in enumerate(self.pool)
                   if kind=='pubchem' or term.lower() in (x.label+' '+x.formula).lower()]
            self.rows(items[offset:offset+sources.PAGE+1],offset)

    def rows(self,items,offset):
        self.clear_item()
        self.entries=items[:sources.PAGE]
        self.offset=offset
        self.previous.setEnabled(offset>0)
        self.next.setEnabled(len(items)>sources.PAGE)
        self.count.setText(f"{offset+1} – {offset+len(self.entries)}" if items else "0")
        with QSignalBlocker(self.list):
            self.list.setRowCount(0)
            self.list.setRowCount(len(self.entries))
            for i,(_,name,formula,donor,detail) in enumerate(self.entries):
                for j,value in enumerate((name,formula)):
                    cell=QTableWidgetItem(str(value))
                    cell.setToolTip(" · ".join(str(v) for v in (detail,donor) if v))
                    self.list.setItem(i,j,cell)
        if items:
            self.list.setCurrentCell(0,0)
        else:
            self.message(tr("没有匹配的三维配体。","No matching 3D ligand."))

    def pick(self,index,*_):
        if not 0<=index<len(self.entries):
            return
        self.clear_item()
        key=self.entries[index][0]
        kind=self.source.currentData()
        if kind in self.db:
            path=self.db[kind]
            k=len(self.site.currentData())
            self.request(lambda:sources.load(path,kind,key,k),self.set_item)
        else:
            self.set_item(self.pool[key])

    def set_item(self,item):
        self.item=item
        self.title.setText(item.formula+"   ·   "+str(len(item.atoms))+tr(" 个原子"," atoms"))
        self.title.setToolTip(item.label)
        with QSignalBlocker(self.donor_view):
            self.donor_view.set_data({'frames':[dict(label='',atoms=item.atoms,
                bonds=[(i,j) for i,j,*_ in item.bonds],bond_orders=item.bonds)]})
        self.defaults()

    def orient_donor(self,idx):
        if idx==1 and self.item is not None:
            presentation(self.donor_view)

    def change_sites(self,*_):
        if self.list.currentRow()>=0:
            self.pick(self.list.currentRow())

    def defaults(self):
        if self.item is None:
            return
        self.invalidate()
        k=len(self.site.currentData())
        with QSignalBlocker(self.length):
            self.length.setValue(0)
        try:
            ids,known=geo.suggest(self.item.atoms,self.item.bonds,k,self.item.modes)
        except ValueError as exc:
            self.mode.setCurrentIndex(1)
            self.message(exc,"error")
            return
        self.length.setEnabled(k==1)
        self.pick_btn.setEnabled(True)
        self.donors.setEnabled(True)
        self.auto.setEnabled(True)
        self.donors.setText(", ".join(str(i+1) for i in ids))
        self.hint=tr("记录供体","Recorded donor") if known else tr("推测供体，请核对","Suggested · verify")
        self.schedule()

    def edited(self,*_):
        self.hint=tr("手选供体","Manual")
        self.schedule()

    def picked_atom(self,selection):
        if self.item is None or self.mode.currentIndex()!=1 or not selection:
            return
        i=selection[-1]
        k=len(self.site.currentData())
        try:
            ids=list(self.parse_ids())
        except ValueError:
            ids=[]
        if len(ids)>=k:
            ids=[]
        if i not in ids:
            ids.append(i)
        self.donors.setText(", ".join(str(j+1) for j in ids))
        self.edited()

    def parse_ids(self):
        return tuple(int(v)-1 for v in re.split(r"[\s,，;]+",self.donors.text().strip()) if v)

    def schedule(self,*_):
        self.invalidate()
        if self.item is not None:
            self.message(tr("正在比较配位方向和空间冲突…","Comparing coordination geometry and crowding…"))
            self.fit_timer.start()

    def start_fit(self):
        item,sites,rev=self.item,self.site.currentData(),self.revision
        try:
            ids=self.parse_ids()
            if any(i<0 or i>=len(item.atoms) for i in ids):
                raise ValueError
        except ValueError:
            self.message(tr("请输入有效的供体序号。","Enter valid donor indices."),"error")
            return
        self.donor_view.selected=list(ids)
        self.donor_view.update()
        donors=", ".join(atom_name(item.atoms,i) for i in ids)
        q="?" if item.charge is None else str(item.charge)
        self.meta.setText(f"{self.hint}  {donors}    ·    q(L) = {q}    ·    {item.label[:55]}"+("  ⚠" if item.note else ""))
        self.meta.setToolTip(item.label+"\n"+item.note)
        if len(ids)!=len(sites):
            self.mode.setCurrentIndex(1)
            self.message(tr("请点选或填写 %d 个不同供体，按位点顺序用逗号分隔。","Pick or enter %d distinct donors, separated by commas.")%len(sites),"error")
            return
        lengths=(self.length.value(),) if self.length.value() else ()
        args=(self.atoms,self.hit.indices,sites,item.atoms,item.bonds,ids,lengths)
        background(self,lambda:geo.search(*args),
            lambda data:self.receive_fit(data) if self.revision==rev else None,
            lambda e:self.message(e,"error") if self.revision==rev else None)

    def receive_fit(self,fit):
        self.fit=fit
        with QSignalBlocker(self.poses):
            self.poses.clear()
            for i,p in enumerate(fit.poses):
                name=tr("推荐","Best fit") if i==0 and p.feasible else f"#{i+1}"
                anchors=" / ".join(atom_name(self.item.atoms,j) for j in p.anchors)
                self.poses.addItem(f"{name}   ·   {anchors}   ·   {p.angle}°   ·   "+tr("碰撞 ","Clashes ")+str(p.clashes))
        self.adjust.setEnabled(len(fit.sites)<=2 and len(self.item.atoms)>1)
        self.change_pose(0)

    def change_pose(self,index):
        if self.fit and index>=0:
            with QSignalBlocker(self.adjust):
                self.adjust.setValue(0)
            self.render_pose(self.fit.poses[index])

    def twist(self,delta):
        if not self.fit:
            return
        pose=self.fit.poses[self.poses.currentIndex()]
        if not delta:
            self.render_pose(pose)
            return
        self.result=None
        self.confirm.setEnabled(False)
        item=self.item
        manual=geo.search(self.atoms,self.hit.indices,self.fit.sites,item.atoms,item.bonds,
                          self.fit.anchors,self.fit.lengths,pose.angle+delta,pose.anchors,pose.tilt)
        self.render_pose(manual.poses[0])

    def render_pose(self,pose):
        f=self.fit
        item=self.item
        self.result=geo.assembled(self.atoms,self.bonds,item.atoms,item.bonds,f,pose,
                                  self.source_name+" → "+item.label)
        frame=self.result[0]['frames'][0]
        camera=self.preview.camera_pose() if self.preview.current() else None
        self.preview.set_data({'frames':[dict(frame,label="")]})
        n=len(f.keep)
        self.placed=LigandHit(tuple(range(n,n+len(item.atoms))),(),item.formula,
             donors=tuple(n+i for i in pose.anchors),metals=tuple(sorted({f.keep.index(m) for m,d in f.sites})))
        self.mode.setCurrentIndex(0)
        if camera:
            self.preview.apply_camera(camera)
        else:
            presentation(self.preview,self.placed)
        self.original._set_rotation(self.preview.rotation)
        self.show_focus()
        distances=" / ".join(f"{d:.3f}" for d in pose.distances)
        info=(tr("已比较 %d 种放法","%d placements tested")%f.tested+
              f"    ·    M–L  {distances} Å    ·    "+tr("碰撞 ","Clashes ")+str(pose.clashes))
        if pose.tilt[0]:
            info+=tr("    ·    倾斜 ","    ·    Tilt ")+f"{pose.tilt[0]}°"
        if pose.clashes:
            i,j,r=pose.closest
            info+="\n"+tr("过近","Too close")+f"   {atom_name(self.atoms,i)} – {atom_name(item.atoms,j)}   {r:.3f} Å"
        elif pose.mismatch>.35:
            info+="\n"+tr("位点偏差过大","Site mismatch")+f"   {pose.mismatch:.3f} Å"
        elif len(f.sites)!=len(self.pairs):
            info+="\n"+tr("将移除整个原配体，仅保留选中的配位位点。","Whole ligand removed. Only the chosen site will be filled.")
        elif len(f.sites)>1:
            info+="\n"+tr("最大对位偏差","Max. site offset")+f"   {pose.mismatch:.3f} Å"
        else:
            info+="\n"+tr("按空间拥挤程度排序，未计算能量。","Ranked by steric fit. No energy calculation.")
        self.message(info,"ok" if pose.feasible and len(f.sites)==len(self.pairs) else "error")
        self.confirm.setEnabled(bool(pose.feasible))

    def show_focus(self,*_):
        self.focus.setEnabled(self.mode.currentIndex()!=1)
        self.preview.ligand_focus=getattr(self,'placed',None) if self.focus.isChecked() else None
        self.original.ligand_focus=self.hit if self.focus.isChecked() else None
        self.preview.update()
        self.original.update()

    def commit(self):
        if self.result and self.confirm.isEnabled():
            if self.view is not self.main.view or self.view.current() is not self.frame or snapshot(self.main,self.hit)!=(self.atoms,self.bonds):
                self.message(tr("原结构已变，请重新识别配体。","Structure changed. Identify ligands again."),"error")
                self.confirm.setEnabled(False)
                return
            self.accept()


def launch(main,hit):
    if main.timer.isActive():
        main.toggle_play()
    if main.view.vib_timer.isActive():
        main.set_vibration(False)
    dlg=ExchangeDialog(main,hit)
    try:
        if dlg.exec() and dlg.result is not None:
            main.ligand_dialog.hide()
            main.exit_editor_full()
            main.open_document(*dlg.result)
            main.view._set_rotation(dlg.preview.rotation)
            main.view.update()
            main.editor._saved_plain=""
            main.editor.document().setModified(True)
    finally:
        dlg.deleteLater()
