"""Figure composition and asynchronous output. All QWidget capture is on the GUI thread."""
import math,io,re
from pathlib import Path
from PySide6.QtCore import Qt,QPointF,QRectF,QSize,QSizeF,QMarginsF,QBuffer,QIODevice,QTimer
from PySide6.QtGui import QImage,QPicture,QPainter,QPen,QColor,QFont,QPixmap,QPdfWriter,QPageSize,QPageLayout
from PySide6.QtWidgets import (QDialog,QVBoxLayout,QHBoxLayout,QLabel,QLineEdit,QComboBox,QFileDialog,
    QCheckBox,QListWidget,QListWidgetItem,QAbstractItemView,QSpinBox,QMessageBox,QTableWidget,QTableWidgetItem,
    QInputDialog,QHeaderView,QProgressBar)
from PySide6.QtSvg import QSvgGenerator
from chemview_tasks import tr,button,guarded,background
from chemview_session import write_bytes
from chemview_i18n import display
from chemview_orbital_surface import OrbitalColorButton,phase_icon
from chemview_geometry import fit_structure,matching_pairs
import chemview_interact as interact
import numpy as np

WHITE=QColor('#ffffff')
INK=QColor('#173451')
TEAL=QColor('#087e89')
RUST=QColor('#ab432e')

def record(draw):
    pic=QPicture()
    p=QPainter(pic)
    try:
        p.setRenderHint(QPainter.Antialiasing)
        draw(p)
    finally:
        p.end()
    return pic

class Layered:
    """Replay expensive surfaces at final resolution, away from QWidget access."""
    def __init__(self,play):
        self.play=play

def picture(v,w,h,bg=WHITE,info=False,selection=False,marks=True):
    if v.cube and v.iso_jobs.pending is not None:
        raise ValueError(tr("等值面仍在计算，请等更新后再导出。","Please wait for the isosurface to finish."))
    def draw(p):
        v.draw_scene(p,w,h,background=bg,show_info=info,show_selection=selection,show_measurements=marks)
    if v.cube is None:
        return record(draw)
    import chemview_iso_jobs
    v.export_surfaces=[]
    try:
        overlay=record(draw)
        layers=v.export_surfaces
    finally:
        del v.export_surfaces
    def play(p):
        p.save()
        try:
            if bg is not None:p.fillRect(QRectF(0,0,w,h),bg)
            p.setRenderHint(QPainter.Antialiasing)
            for mesh,camera in layers:
                chemview_iso_jobs.draw_surface(p,mesh,camera)
            overlay.play(p)
        finally:
            p.restore()
    return Layered(play)

def raster(pic,w,h,size,dpi=600,transparent=False):
    if size.width()*size.height()>145000000:raise ValueError("Image exceeds 145 MP. Reduce width or DPI.")
    im=QImage(size,QImage.Format_ARGB32_Premultiplied)
    if im.isNull():raise MemoryError("Image allocation failed")
    im.fill(Qt.transparent if transparent else Qt.white)
    p=QPainter(im)
    try:
        p.setRenderHints(QPainter.Antialiasing|QPainter.TextAntialiasing|QPainter.SmoothPixmapTransform)
        p.scale(size.width()/w,size.height()/h)
        pic.play(p)
    finally:p.end()
    im.setDotsPerMeterX(round(dpi/.0254));im.setDotsPerMeterY(round(dpi/.0254))
    return im

def pil_image(im):
    from PIL import Image
    raw=im.convertToFormat(QImage.Format_RGBA8888)
    return Image.frombytes("RGBA",(raw.width(),raw.height()),bytes(raw.constBits())).convert('RGB')

def save_figure(pic,w,h,path,dpi=600,mm=170,size=None,transparent=False):
    path=Path(path)
    ext=path.suffix.lower()
    if size is None:size=QSize(round(mm*dpi/25.4),round(mm*dpi/25.4*h/w))
    buf=QBuffer();buf.open(QIODevice.WriteOnly)
    if ext in ('.pdf','.svg'):
        if ext=='.svg':
            dev=QSvgGenerator()
            dev.setOutputDevice(buf)
            dev.setResolution(dpi)
            dev.setSize(size)
            dev.setViewBox(QRectF(0,0,w,h))
            dev.setTitle("ChemView 2.0.0")
        else:
            dev=QPdfWriter(buf)
            dev.setResolution(dpi)
            dev.setCreator('ChemView 2.0.0')
            dev.setPageSize(QPageSize(QSizeF(mm,mm*h/w),QPageSize.Millimeter,"ChemView",QPageSize.ExactMatch))
            dev.setPageMargins(QMarginsF(0,0,0,0),QPageLayout.Millimeter)
        p=QPainter(dev)
        if not p.isActive():raise OSError(str(path))
        if ext=='.pdf':p.scale(dev.width()/w,dev.height()/h)
        try:pic.play(p)
        finally:p.end()
        del dev
    else:
        im=raster(pic,w,h,size,dpi,transparent)
        if ext in ('.tif','.tiff'):
            f=io.BytesIO()
            pil_image(im).save(f,format='TIFF',compression='tiff_lzw',dpi=(dpi,dpi))
            write_bytes(path,f.getvalue())
            return str(path)
        if ext!='.png' or not im.save(buf,'PNG'):raise OSError(str(path))
    buf.close()
    if buf.data().isEmpty():raise OSError(str(path))
    write_bytes(path,bytes(buf.data()))
    return str(path)

def save_png_async(main,settings,size,path):
    v=settings.view
    bg={'current':v.background,'white':WHITE,'transparent':None,'custom':settings.custom_background}[settings.background.currentData()]
    w,h=v.width(),v.height()
    pic=picture(v,w,h,bg,settings.show_info.isChecked(),settings.show_selection.isChecked(),settings.show_measurements.isChecked())
    main.statusBar().showMessage(tr("正在后台导出 PNG…","Exporting PNG in the background…"))
    background(main,lambda:save_figure(pic,w,h,path,size=size,transparent=bg is None),
               lambda _:main.statusBar().showMessage(f"{size.width()} × {size.height()} px   ·   {path}",7000))

def label(p,x,y,w,h,text,size=15,color=INK,bold=False,align=Qt.AlignCenter):
    font=QFont("Times New Roman")
    font.setPixelSize(size);font.setBold(bold)
    p.setFont(font);p.setPen(color)
    text=p.fontMetrics().elidedText(str(text),Qt.ElideRight,int(w)-2)
    p.drawText(QRectF(x,y,w,h),align,text)

def compose(p,pic,x,y,w,h,sw,sh):
    p.save()
    scale=min(w/sw,h/sh)
    p.translate(x+(w-sw*scale)/2,y+(h-sh*scale)/2)
    p.scale(scale,scale)
    p.setClipRect(QRectF(0,0,sw,sh))
    if isinstance(pic,QImage):p.drawImage(QRectF(0,0,sw,sh),pic)
    else:pic.play(p)
    p.restore()

def clone_view(v,frame=None):
    import chemview_app as cv
    import chemview_view_file as vf
    copy=cv.MolView(pick_atoms=False)
    f=frame or v.current()
    copy.set_data(dict(frames=[f]))
    settings,grids=vf.capture(v,'')
    vf.restore_view(copy,settings,{})
    if grids and frame is None:
        if v.iso_jobs.pending is not None:raise ValueError(tr('等值面尚未完成','Pending isosurface'))
        for k in ('cube','cube_dataset','iso_value','iso_detail','iso_positive','iso_negative','esp_cube',
                  '_iso_key','iso_triangles','orbital_mesh','iso_normals','esp_values','esp_range','orbital_colors'):
            setattr(copy,k,getattr(v,k))
        copy.cube_frame=f
    copy.chemcraft_view=v.chemcraft_view
    copy.vesta_view=v.vesta_view
    copy.vib_timer.stop()
    return copy

class Figure(QDialog):
    def bottom(self,root):
        self.preview=QLabel(tr("点击预览检查排版","Preview to check the layout"))
        self.preview.setMinimumSize(400,190)
        self.preview.setAlignment(Qt.AlignCenter)
        self.preview.setStyleSheet("background:white; color:#6c8198;border:1px solid #dce5ea;")
        root.addWidget(self.preview,3)
        foot=QHBoxLayout();root.addLayout(foot)
        self.widthmm=QSpinBox();self.widthmm.setRange(40,250);self.widthmm.setValue(170);self.widthmm.setSuffix(' mm')
        self.dpi=QComboBox();self.dpi.addItems(['600','1200','300'])
        foot.addWidget(QLabel(tr("宽度","Width")));foot.addWidget(self.widthmm);foot.addWidget(QLabel("DPI"));foot.addWidget(self.dpi)
        self.ext=QComboBox();self.ext.addItems(['PNG','TIFF','PDF','SVG']);foot.addWidget(self.ext)
        foot.addStretch()
        button(foot,"预览","Preview",self.update_preview)
        self.export_btn=button(foot,"导出…","Export…",self.export,True)
        button(foot,"关闭","Close",self.close)
    def update_preview(self):
        pic,w,h=self.build()
        size=QSize(w,h)
        size.scale(self.preview.width()-16,self.preview.height()-12,Qt.KeepAspectRatio)
        self.preview.clear()
        self.preview.setText(tr("正在生成预览…","Rendering preview…"))
        self.preview_ticket=getattr(self,"preview_ticket",0)+1
        ticket=self.preview_ticket
        def ready(im):
            if self.preview_ticket==ticket:self.preview.setPixmap(QPixmap.fromImage(im))
        background(self,lambda:raster(pic,w,h,size),ready)
    def export(self):
        pic,w,h=self.build()
        ext=self.ext.currentText().lower()
        p=QFileDialog.getSaveFileName(self,"ChemView","figure."+ext,ext.upper()+" (*."+ext+")")[0]
        if not p:return
        dpi=int(self.dpi.currentText());mm=self.widthmm.value()
        self.send(lambda:save_figure(pic,w,h,p,dpi,mm))
    def send(self,fn):
        self.export_btn.setEnabled(False)
        self.setWindowTitle(tr("正在后台导出…","Exporting in the background…"))
        def finish(s):
            self.export_btn.setEnabled(True)
            self.setWindowTitle('ChemView  ·  '+str(s))
        def fail(e):
            finish(tr('导出失败','Export failed'))
            QMessageBox.warning(self,'ChemView',e)
        background(self,fn,finish,fail)

class Plates(Figure):
    def __init__(self,main,kind):
        super().__init__(main)
        self.main=main
        self.kind=kind
        self.setWindowTitle(tr('结构拼版 · 双击改题，拖动排序','Plates · Double-click labels to edit, drag to reorder'))
        self.resize(900,720)
        root=QVBoxLayout(self)
        self.items=QListWidget();self.items.setDragDropMode(QAbstractItemView.InternalMove)
        self.sources=[]
        self.mo_colors={}
        docs=[d for d in main.documents() if d.view.current()]
        if kind=='mo':
            docs=[d for d in docs if d.view.cube]
        for i,d in enumerate(docs):
            title=display(d.name)
            if kind=='mo':
                metadata=d.view.cube.get("orbital",{})
                parent=Path(d.path).parent.name if d.path else ""
                if isinstance(metadata,dict) and metadata.get("label"):
                    title=str(metadata["label"])
                elif re.fullmatch(r"(?i)(?:alpha_|beta_)?(?:HOMO|LUMO)(?:[+-]\d+)?",parent):
                    title=parent
                elif d.view.cube.get("dataset_ids"):
                    title+=f" · #{d.view.cube['dataset_ids'][d.view.cube_dataset]}"
            self.add(d,title,i<4)
        root.addWidget(self.items,1)
        if kind=='mo':
            style=QHBoxLayout();root.addLayout(style)
            self.color_button=OrbitalColorButton()
            style.addWidget(self.color_button)
            tip=QLabel(tr("选中一行可单独调整轨道 Cube 配色。已导入的图片保留原色。",
                          "Select a row to change its orbital cube colors. Imported images retain their colors."))
            tip.setWordWrap(True)
            style.addWidget(tip,1)
            self.color_button.clicked.connect(self.color_button.edit)
            self.color_button.colorsChanged.connect(self.color_current)
            self.items.currentItemChanged.connect(self.sync_colors)
            self.items.setCurrentRow(0)
            self.sync_colors()
        mid=QHBoxLayout();root.addLayout(mid)
        self.cols=QSpinBox();self.cols.setRange(1,6);self.cols.setValue(2)
        mid.addWidget(QLabel(tr('列数','Columns')));mid.addWidget(self.cols)
        self.uniform=QCheckBox(tr('结构同尺度','Same scale'));self.uniform.setChecked(True);mid.addWidget(self.uniform)
        self.axis=QCheckBox(tr('统一视角','Same view'));self.axis.setChecked(True);mid.addWidget(self.axis)
        self.align=QCheckBox(tr('按序号叠合','Fit by atom order'));mid.addWidget(self.align)
        self.align.setEnabled(kind!='mo')
        mid.addStretch()
        button(mid,'添加图片','Add images',self.images)
        button(mid,'分图导出','Export individually',self.batch)
        if kind=='mo':
            text=tr("选择四张已打开的轨道 Cube 或添加 Multiwfn 导出的图片。按实际轨道号核对标题，图片沿用原视角与比例。","Check four orbital cubes or import rendered images. Check orbital IDs. Imported images retain their original view and scale.")
            button(mid,'四联图标题','Set MO labels',self.mo_names)
        else:
            text=tr("统一视角采用第一项。按序号叠合仅支持原子顺序一致的分子。图片保持原比例。","Camera follows the first structure. Fit requires identical atom order. Images retain original scales.")
        note=QLabel(text);note.setWordWrap(True);root.addWidget(note)
        self.bottom(root)
    def add(self,src,title,checked):
        item=QListWidgetItem(title)
        item.setFlags(item.flags()|Qt.ItemIsEditable|Qt.ItemIsUserCheckable)
        item.setCheckState(Qt.Checked if checked else Qt.Unchecked)
        index=len(self.sources)
        item.setData(Qt.UserRole,index)
        if self.kind=='mo' and not isinstance(src,str) and src.view.has_orbital_surface():
            self.mo_colors[index]=src.view.orbital_colors
            item.setIcon(phase_icon(tuple(self.mo_colors[index].phase_hex().values()),14))
        self.sources.append(src);self.items.addItem(item)
    def sync_colors(self,*_):
        item=self.items.currentItem()
        colors=self.mo_colors.get(item.data(Qt.UserRole)) if item is not None else None
        self.color_button.setEnabled(colors is not None)
        if colors is not None:
            self.color_button.set_colors(colors)
    def color_current(self,colors):
        item=self.items.currentItem()
        if item is None or item.data(Qt.UserRole) not in self.mo_colors:return
        self.mo_colors[item.data(Qt.UserRole)]=colors
        item.setIcon(phase_icon(tuple(colors.phase_hex().values()),14))
        if self.checked():
            guarded(self,self.update_preview)
    def images(self):
        paths=QFileDialog.getOpenFileNames(self,'ChemView','','Images (*.png *.jpg *.tif *.tiff *.bmp)')[0]
        def order(path):
            name=Path(path).stem.upper()
            return next((i for i,key in enumerate(('HOMO-1','HOMO','LUMO','LUMO+1')) if name.endswith(key)),9)
        for p in sorted(paths,key=order) if self.kind=='mo' else paths:
            self.add(p,Path(p).stem,True)
    def checked(self):
        items=[self.items.item(i) for i in range(self.items.count())]
        return [item for item in items if item.checkState()==Qt.Checked]
    def mo_names(self):
        items=self.checked()
        if len(items)!=4:raise ValueError(tr('先勾选四项并确认顺序。','Check four entries in the correct order.'))
        if QMessageBox.question(self,'ChemView',tr("已核对顺序为 HOMO−1、HOMO、LUMO、LUMO+1？","Verified order HOMO−1, HOMO, LUMO, LUMO+1?"),QMessageBox.Yes|QMessageBox.No,QMessageBox.No)==QMessageBox.Yes:
            for i,name in zip(items,['HOMO−1','HOMO','LUMO','LUMO+1']):i.setText(name)
    def panels(self):
        items=self.checked()
        if not 1<=len(items)<=36:raise ValueError(tr('请勾选 1 至 36 项。','Check 1 to 36 entries.'))
        views=[];radius=.9;ref=None;rotation=None
        for item in items:
            doc=self.sources[item.data(Qt.UserRole)]
            if isinstance(doc,str):
                obj=QImage(doc)
                if obj.isNull():raise ValueError(doc)
            else:
                v=doc.view
                f=v.current();atoms=f['atoms']
                frame=None
                if ref is None:
                    ref=atoms;rotation=v.rotation
                elif self.align.isChecked():
                    if v.cube or f.get('cell'):raise ValueError(tr('晶体和等值面请取消按序号叠合。','Uncheck fitting for crystals and surfaces.'))
                    atoms,_=fit_structure(ref,atoms,matching_pairs(ref,atoms,''))
                    frame=dict(f,atoms=atoms)
                obj=clone_view(v,frame)
                if item.data(Qt.UserRole) in self.mo_colors:
                    obj.orbital_colors=self.mo_colors[item.data(Qt.UserRole)]
                obj.apply_camera((rotation if self.axis.isChecked() or self.align.isChecked() else v.rotation,1.,0.,0.))
                xyz=np.asarray(atoms)[:,1:]
                c=xyz.mean(0)
                if f.get('cell') is not None:
                    import itertools
                    cell=np.asarray(f['cell'])
                    c=cell.sum(0)/2
                    xyz=np.vstack((xyz,np.asarray(list(itertools.product((0,1),repeat=3)))@cell))
                if v.cube and v.iso_triangles:
                    verts=v.iso_triangles.vertices.reshape(-1,3)
                    radius=max(radius,float(np.linalg.norm(verts-c,axis=1).max()))
                elif v.cube:
                    import itertools
                    corners=np.array(list(itertools.product(*[(0,n-1) for n in v.cube['shape']])))
                    xyz=np.vstack((xyz,np.array(v.cube['origin'])+corners@np.array(v.cube['steps'])))
                radius=max(radius,float(np.linalg.norm(xyz-c,axis=1).max()))
            views.append((item.text(),obj))
        out=[]
        for title,obj in views:
            if isinstance(obj,QImage):out.append((title,obj,obj.width(),obj.height()))
            else:
                if self.uniform.isChecked():obj.uniform_scale=126/radius
                out.append((title,picture(obj,420,320),420,320))
                obj.deleteLater()
        return out
    def build(self):
        panels=self.panels()
        cols=min(self.cols.value(),len(panels));w=cols*430;h=math.ceil(len(panels)/cols)*372
        def draw(p):
            p.fillRect(0,0,w,h,WHITE)
            for k,(name,pic,sw,sh) in enumerate(panels):
                x=k%cols*430;y=k//cols*372
                compose(p,pic,x+6,y+4,418,320,sw,sh)
                label(p,x+10,y+325,410,35,f"({chr(65+k) if k<26 else k+1})   {name}",20,INK,True)
        return Layered(draw),w,h
    def batch(self):
        folder=QFileDialog.getExistingDirectory(self)
        if not folder:return
        panels=self.panels();dpi=int(self.dpi.currentText());mm=self.widthmm.value()
        ext=self.ext.currentText().lower()
        jobs=[]
        for i,(name,pic,w,h) in enumerate(panels):
            path=Path(folder)/(f'{i+1:02d}_'+re.sub(r'[^\w.+-]','_',name)[:65]+'.'+ext)
            if path.exists():raise FileExistsError(path)
            if isinstance(pic,QImage):pic=record(lambda p,img=pic:p.drawImage(0,0,img))
            jobs.append((pic,w,h,path))
        def save_all():
            for job in jobs:save_figure(*job,dpi,mm)
            return folder
        self.send(save_all)


class Paths(Figure):
    def __init__(self,parent,main,rows):
        super().__init__(parent)
        self.main=main
        self.setWindowTitle(tr("多路径能量图 · 双击编辑","Reaction pathways · Edit cells to arrange"))
        self.resize(990,790)
        root=QVBoxLayout(self)
        top=QHBoxLayout();root.addLayout(top)
        button(top,"加入日志","Add logs",self.logs)
        button(top,"手填一行","Manual row",lambda:self.add(None))
        button(top,"移除行","Remove",self.remove)
        self.source=QComboBox();self.source.addItems(['G / Eh','E / Eh','H / Eh'])
        self.source.currentIndexChanged.connect(self.choose)
        top.addWidget(self.source)
        self.units=QComboBox();self.units.addItems(['kcal/mol','kJ/mol','eV','Eh'])
        top.addWidget(self.units)
        self.shared=QCheckBox(tr('共用首行参照','Reference all to first row'))
        top.addWidget(self.shared)
        self.grid=QTableWidget(0,6)
        self.grid.setHorizontalHeaderLabels([tr('路径','Path'),tr('顺序','Order'),tr('名称','Label'),'Eh','TS',tr('插图 · 文件标签号','Inset · Tab #')])
        self.grid.horizontalHeader().setSectionResizeMode(QHeaderView.Stretch)
        self.grid.horizontalHeader().setSectionResizeMode(2,QHeaderView.Interactive)
        self.grid.setColumnWidth(2,230)
        root.addWidget(self.grid,2)
        for r in rows:self.add(r)
        hint=QLabel(tr('同名路径按顺序排列，各自首点为零。TS 需手动勾选，标出相对前一步的差值。插图填工作台标签序号，从 1 开始。请核对体系和参考态。','Paths are grouped by name and sorted by order. Each starts at zero. Check TS manually for a difference vs. the previous step. Inset numbers start at tab 1. Verify composition and reference states.'))
        hint.setWordWrap(True);root.addWidget(hint)
        self.bottom(root)
    def logs(self):
        paths=QFileDialog.getOpenFileNames(self,'ChemView','','Logs (*.log *.out)')[0]
        if not paths:return
        from chemview_research import parse_job
        background(self,lambda:[parse_job(p) for p in paths],lambda rows:[self.add(r) for r in rows])
    def add(self,r):
        idx=self.grid.rowCount();self.grid.insertRow(idx)
        for j,s in enumerate(['A',str(idx+1),r.label if r else '', '', '', '']):
            item=QTableWidgetItem(s);self.grid.setItem(idx,j,item)
        self.grid.item(idx,4).setCheckState(Qt.Unchecked)
        if r:
            target=self.grid.item(idx,3)
            target.setData(Qt.UserRole,r)
            target.setToolTip(f"{r.path}   ·   {r.method}\n{r.imag}")
            target.setFlags(target.flags()&~Qt.ItemIsEditable)
            self.set_energy(idx)
    def set_energy(self,i):
        item=self.grid.item(i,3);r=item.data(Qt.UserRole)
        if r is not None:
            val=[r.g_thermal,r.energy,r.thermo.get('H_thermal')][self.source.currentIndex()]
            item.setText(str(val) if r.usable and val is not None else '—')
            item.setForeground(TEAL if r.usable and val is not None else RUST)
    def choose(self,*_):
        for i in range(self.grid.rowCount()):
            if self.grid.item(i,3).data(Qt.UserRole) is None:self.grid.item(i,3).setText('')
            else:self.set_energy(i)
    def remove(self):
        for i in sorted({i.row() for i in self.grid.selectedIndexes()},reverse=True):self.grid.removeRow(i)
    def build(self):
        from chemview_research import HARTREE2KCAL,HARTREE2KJ,HARTREE2EV
        factor=[HARTREE2KCAL,HARTREE2KJ,HARTREE2EV,1][self.units.currentIndex()]
        paths={};reference=None;panels={}
        for i in range(self.grid.rowCount()):
            group,order,title,val,_,tab=[self.grid.item(i,j).text().strip() for j in range(6)]
            if not group or not title or not order.isdigit() or not val or val=='—' or not math.isfinite(float(val)):
                raise ValueError(tr('该行缺少有效数据或未通过终止检查','Missing value or incomplete calculation')+f'   #{i+1}')
            ts=self.grid.item(i,4).checkState()==Qt.Checked
            if tab:
                idx=int(tab)-1
                if not 0<=idx<len(self.main.documents()):raise ValueError("Tab # "+tab)
                v=self.main.documents()[idx].view
                if not v.current():raise ValueError("Tab # "+tab)
                panels[i]=picture(v,360,240)
            if reference is None:reference=float(val)
            paths.setdefault(group,[]).append((int(order),title,float(val),ts,i))
        if not paths:raise ValueError(tr("请加入日志或填写能量","Add logs or enter energies"))
        values=[]
        for name,seq in paths.items():
            if len({k[0] for k in seq})!=len(seq):raise ValueError(tr('同一路径中顺序不能重复','Duplicate order within a path'))
            seq.sort()
            base=reference if self.shared.isChecked() else seq[0][2]
            paths[name]=[(title,(val-base)*factor,ts,i) for _,title,val,ts,i in seq]
            values.extend(e for _,e,_,_ in paths[name])
        symbol=self.source.currentText()[0];unit=self.units.currentText()
        low=min(values);high=max(values);span=max(high-low,1e-6)
        w=max(820,120+max(map(len,paths.values()))*155)
        row_h=438 if panels else 330
        h=row_h*len(paths)+22
        colors=[TEAL,QColor('#4763b1'),QColor('#8c5793')]
        def draw(p):
            p.fillRect(0,0,w,h,WHITE)
            for n,(name,seq) in enumerate(paths.items()):
                y=n*row_h
                ink=colors[n%len(colors)]
                label(p,14,y+3,w-28,30,f'{name}     ·     Δ{symbol} / {unit}',16,ink,True,Qt.AlignLeft|Qt.AlignVCenter)
                bottom=y+268;top=y+62
                for j in range(5):
                    line=bottom-(bottom-top)*j/4
                    p.setPen(QPen(QColor('#dfe8ed'),.8))
                    p.drawLine(QPointF(88,line),QPointF(w-25,line))
                    label(p,5,line-12,77,24,f"{low+span*j/4:.4g}",13)
                advance=(w-112)/len(seq)
                prev=None
                for k,(title,val,ts,idx) in enumerate(seq):
                    x=88+(k+.5)*advance
                    level=bottom-(val-low)/span*(bottom-top)
                    half=min(50,advance*.25)
                    if prev:
                        p.setPen(QPen(QColor('#7d8a99'),1.5,Qt.DashLine if ts or prev[3] else Qt.SolidLine))
                        p.drawLine(QPointF(prev[0]+half,prev[1]),QPointF(x-half,level))
                    color=RUST if ts else ink
                    p.setPen(QPen(color,3.4))
                    p.drawLine(QPointF(x-half,level),QPointF(x+half,level))
                    label(p,x-66,level-28,132,24,f"{val:.4g}",16,color,True)
                    if ts and prev:
                        label(p,x-73,level+4,146,24,f"Δ{symbol}‡  {val-prev[2]:.4g}",14,RUST)
                    label(p,x-advance/2+3,y+297,advance-6,25,title,16,INK,True)
                    if idx in panels:compose(p,panels[idx],x-73,y+323,146,103,360,240)
                    prev=x,level,val,ts
        return Layered(draw),w,h

def gif_bytes(images,fps):
    output=io.BytesIO()
    images[0].save(output,format="GIF",save_all=True,append_images=images[1:],duration=round(1000/fps),loop=0,optimize=False,disposal=2)
    return output.getvalue()

class Movie(QDialog):
    def __init__(self,main):
        super().__init__(main)
        self.main=main
        self.setWindowTitle(tr('动画 · GIF','Animation · GIF'))
        self.resize(550,210)
        layout=QVBoxLayout(self)
        self.kind=QComboBox()
        self.kind.addItems([tr("结构步骤","Trajectory"),tr("当前振型","Selected mode")])
        self.kind.setCurrentIndex(int(main.view.has_vibration()))
        layout.addWidget(self.kind)
        line=QHBoxLayout();layout.addLayout(line)
        n=len(main.view.frames)
        for field,name,mx,val in [('start','Start',n,1),('end','End',n,n),('fps','FPS',40,15),('width','px',1600,900)]:
            box=QSpinBox();box.setRange(1,mx);box.setValue(val)
            if field=='width':box.setMinimum(240)
            line.addWidget(QLabel(name));line.addWidget(box);setattr(self,field,box)
        note=QLabel(tr("振型导出一个周期。长轨迹均匀抽样，最多 120 帧。使用当前视角、白底，输出几何结构。","One mode cycle or up to 120 uniformly spaced steps. Current view, white background, geometry only."))
        note.setWordWrap(True);layout.addWidget(note)
        self.progress=QProgressBar();layout.addWidget(self.progress)
        footer=QHBoxLayout();layout.addLayout(footer)
        self.go=button(footer,"导出 GIF","Export GIF",self.save,True)
        button(footer,"关闭","Close",self.reject)
        self.cancel=False
    def reject(self):
        self.cancel=True
        super().reject()
    def save(self):
        v=self.main.view
        mode=self.kind.currentIndex()==1
        if mode and not v.has_vibration():raise ValueError(tr("请先选择振型。","Choose a mode first."))
        start=self.start.value()-1;end=self.end.value()-1
        if not mode and end<=start:raise ValueError(tr("至少选择两个步骤。","Select at least two steps."))
        path=QFileDialog.getSaveFileName(self,'ChemView','motion.gif','GIF (*.gif)')[0]
        if not path:return
        self.go.setEnabled(False)
        copy=clone_view(v)
        copy.clear_cube()
        if not mode:
            copy.set_vibration([])
            copy.frames=list(v.frames)
            copy._automatic_bond_orders.clear()
            copy.bond_overrides=dict(v.bond_overrides)
        fps=self.fps.value();w=self.width.value();h=round(w*.70)
        frames=list(range(36)) if mode else np.linspace(start,end,min(120,end-start+1),dtype=int).tolist()
        self.progress.setRange(0,len(frames)+1)
        self.progress.setValue(0)
        images=[]
        def failed(exc):
            self.go.setEnabled(True);QMessageBox.warning(self,'GIF',str(exc))
        def finish(_):
            self.progress.setValue(len(frames)+1);self.go.setEnabled(True);self.setWindowTitle(path)
        def write():
            if not self.cancel:write_bytes(path,gif_bytes(images,fps))
        def advance(image=None):
            if self.cancel:return
            if image is not None:images.append(image)
            i=len(images)
            self.progress.setValue(i)
            if i==len(frames):
                copy.deleteLater()
                background(self,write,finish,failed)
                return
            try:
                if mode:copy.vib_phase=math.tau*i/len(frames)
                else:copy.set_index(frames[i])
                pic=picture(copy,800,560,marks=False)
                def make():
                    return pil_image(raster(pic,800,560,QSize(w,h))).quantize(colors=256)
                background(self,make,advance,failed)
            except Exception as e:failed(e)
        advance()
