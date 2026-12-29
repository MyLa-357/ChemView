"""Geometric screening. Candidate contacts are not electronic bond assignments."""
import math,itertools
import numpy as np
from PySide6.QtCore import Qt
from PySide6.QtGui import QImage,QPixmap,QColor
from PySide6.QtWidgets import (QDialog,QVBoxLayout,QHBoxLayout,QLabel,QComboBox,
    QDoubleSpinBox,QCheckBox,QFileDialog,QSpinBox,QInputDialog,QMessageBox,QLineEdit)
from chemview_tasks import button,tr,table,fill,guarded,background

METALS={3,4,11,12,13,19,20,37,38,55,56,87,88}|set(range(21,32))|set(range(39,51))|set(range(57,84))|set(range(89,113))

def adjacency(atoms,bonds):
    g=[set() for a in atoms]
    for i,j,*_ in bonds:
        g[i].add(j);g[j].add(i)
    return g

def fragment(g,donor,metal):
    visited=set();front=[donor]
    while front:
        i=front.pop()
        if i==metal or i in visited:continue
        visited.add(i)
        front.extend(g[i]-visited)
    return visited

def analyze(atoms,bonds,m,donors=None):
    import chemview_app as cv
    g=adjacency(atoms,bonds)
    def tag(i):return cv.Z_SYMBOL.get(atoms[i][0],'?')+str(i+1)
    ns=sorted(g[m]) if donors is None else sorted(set(donors))
    if any(i<0 or i>=len(g) or i==m for i in ns):
        raise ValueError(tr("配位原子序号超出范围或与中心相同","Invalid donor IDs"))
    rows=[]
    for i in ns:
        role=tr("配位接触","Contact")
        if atoms[m][0] in METALS and atoms[i][0]==1:
            others=g[i]-{m}
            if any(atoms[j][0] in METALS for j in others):role=tr("桥氢候选","Bridging H?")
            elif any(atoms[j][0]==1 for j in others):role=tr("H₂ 候选","H₂?")
            elif not others:role=tr("端氢候选","Terminal H?")
            else:role=tr("近邻氢，需复核","H contact")
        rows.append([role,tag(m)+'–'+tag(i),cv.distance(atoms[m],atoms[i]),'Å',[m,i]])
    if len(ns)>64:
        raise ValueError(tr("近邻过多，请手动指定供体。","Too many contacts. Enter donors manually."))
    for i,j in itertools.combinations(ns,2):
        a=cv.angle_deg(atoms[i],atoms[m],atoms[j])
        role=tr('可能的咬合角','Bite angle?') if j in fragment(g,i,m) and 1 not in (atoms[i][0],atoms[j][0]) else tr('配位角','Angle')
        rows.append([role,'–'.join(map(tag,[i,m,j])),a,'°',[i,m,j]])
    for i,j in itertools.combinations([i for i in ns if atoms[i][0]==1],2):
        d=cv.distance(atoms[i],atoms[j])
        if d<1.15:
            rows.append([tr('短 H···H 接触','Short H···H'),tag(i)+'–'+tag(j),d,'Å',[i,j]])
    shape='—'
    ref={2:[('linear',[180])],3:[('trigonal planar',[120]*3)],4:[('tetrahedral',[109.471]*6),('square planar',[90]*4+[180]*2)],5:[('trigonal bipyramidal',[90]*6+[120]*3+[180]),('square pyramidal',[90]*8+[180]*2)],6:[('octahedral',[90]*12+[180]*3)]}
    angles=sorted(row[2] for row in rows if row[3]=='°' and row[2] is not None)
    if len(ns) in ref and len(angles)==math.comb(len(ns),2):
        err,s=min((float(np.sqrt(np.mean((np.array(angles)-target)**2))),s) for s,target in ref[len(ns)])
        shape=f"{s}  ·  RMS {err:.1f}°"
    return ns,shape,rows

def buried(atoms,m,ids,radius,step,scale,rotation):
    """Voxel-centre quadrature in current camera axes. Map = occupied chord fraction."""
    import gemmi
    center=np.array(atoms[m][1:])
    pos=(np.array([a[1:] for a in atoms])-center)@np.array(rotation).reshape(3,3)
    n=2*math.ceil(radius/step)+1
    axis=(np.arange(n)-n//2)*step
    sq=axis**2
    inside=sq[:,None,None]+sq[None,:,None]+sq[None,None,:]<=radius**2
    occupied=np.zeros_like(inside)
    count=0
    for i in ids:
        if i==m:continue
        r=gemmi.Element(int(atoms[i][0])).vdw_r*scale
        if r<=0:raise ValueError('Missing vdW radius, atom '+str(i+1))
        x,y,z=pos[i]
        if np.linalg.norm(pos[i])>radius+r:continue
        ix,iy,iz=[np.flatnonzero(abs(axis-a)<=r) for a in (x,y,z)]
        if not len(ix)*len(iy)*len(iz):continue
        occupied[np.ix_(ix,iy,iz)] |= ((axis[ix]-x)[:,None,None]**2+(axis[iy]-y)[None,:,None]**2+(axis[iz]-z)[None,None,:]**2<=r*r)
        count+=1
    if not count:raise ValueError(tr('所选原子均不在球内','No selected atom intersects the sphere.'))
    occupied &= inside
    den=inside.sum(2)
    f=occupied.sum(2)/np.maximum(den,1)
    rgb=np.stack([np.interp(f,[0,.5,1],c) for c in [[232,41,11],[246,185,43],[249,176,93]]],axis=2).astype('uint8')
    rgb[den==0]=255
    rgb=np.ascontiguousarray(rgb.transpose(1,0,2)[::-1])
    image=QImage(rgb.data,n,n,rgb.strides[0],QImage.Format_RGB888).copy()
    return 100*occupied.sum()/inside.sum(),image,axis,den,occupied.sum(2)

class Coordination(QDialog):
    def __init__(self,main):
        super().__init__(main)
        self.main=main
        self.v=main.view
        self.atoms=self.v.current()['atoms']
        self.bonds=list(self.v.displayed_bonds())
        self.saved=list(self.v.selected)
        self.last=None
        self.setWindowTitle(tr("配位环境与空间占据","Coordination and steric environment"))
        self.resize(1000,660)
        import chemview_app as cv
        root=QVBoxLayout(self)
        top=QHBoxLayout();root.addLayout(top)
        top.addWidget(QLabel(tr("中心","Center")))
        self.center=QComboBox()
        for i,a in enumerate(self.atoms):
            self.center.addItem(cv.Z_SYMBOL[a[0]]+str(i+1),i)
        self.center.setCurrentIndex(next(iter(self.saved),next((i for i,a in enumerate(self.atoms) if a[0] in METALS),0)))
        top.addWidget(self.center)
        self.custom=QLineEdit()
        self.custom.setPlaceholderText(tr("自动按显示键识别，或键入供体序号，例如 2,3,5","Display bonds or enter donor IDs, e.g. 2,3,5"))
        top.addWidget(self.custom,1)
        button(top,"重新识别","Analyze",self.refresh,True)
        self.title=QLabel();root.addWidget(self.title)
        line=QHBoxLayout();root.addLayout(line,1)
        self.grid=table();line.addWidget(self.grid,1)
        self.grid.cellClicked.connect(self.highlight)
        aside=QVBoxLayout();line.addLayout(aside)
        self.map=QLabel(tr("点击下方计算空间占据率","Compute the occupied fraction below"))
        self.map.setMinimumSize(300,300)
        self.map.setAlignment(Qt.AlignCenter)
        aside.addWidget(self.map)
        self.result=QLabel("0%   ░▒▓   100%  ·  X →   Y ↑")
        aside.addWidget(self.result)
        options=QHBoxLayout();root.addLayout(options)
        for attr,label,value,lo,hi in [('radius','R / Å',3.5,.5,8),('step','Δ / Å',.10,.08,.4),('scale','vdW ×',1.17,.5,2.)]:
            w=QDoubleSpinBox();w.setRange(lo,hi);w.setSingleStep(.01 if attr=='step' else .1);w.setValue(value)
            options.addWidget(QLabel(label));options.addWidget(w);setattr(self,attr,w)
            w.valueChanged.connect(self.clear_map)
        self.only=QCheckBox(tr("仅打开时所选原子","Initial selection only"))
        self.only.setChecked(len(self.saved)>1)
        self.h=QCheckBox(tr("包括氢","Include H"));self.h.setChecked(True)
        for c in (self.only,self.h):
            options.addWidget(c);c.toggled.connect(self.clear_map)
        self.calc=button(options,"计算 %Vbur","Compute %Vbur",self.compute,True)
        button(options,"导出","Export",self.export)
        note=QLabel(tr("按当前显示键推断接触。几何类型仅按角度均方根偏差匹配。%Vbur 排除中心，采用 Gemmi 范德华半径及当前视角。色图为各投影柱内的占据分数。","Contacts follow displayed bonds. Shape is an angular RMS match only. %Vbur excludes the center and uses Gemmi vdW radii and camera axes. Color encodes occupied fraction along the viewing axis."))
        note.setWordWrap(True);root.addWidget(note)
        self.center.currentIndexChanged.connect(self.changed)
        self.refresh()
    def clear_map(self,*args):
        self.last=None;self.map.clear();self.result.setText("0%   ░▒▓   100%  ·  X →   Y ↑")
    def changed(self,*args):
        self.custom.clear()
        guarded(self,self.refresh)
    def refresh(self):
        self.clear_map()
        donor=[int(i)-1 for i in self.custom.text().replace(',',' ').replace('，',' ').split()] or None
        ns,shape,self.rows=analyze(self.atoms,self.bonds,self.center.currentIndex(),donor)
        self.title.setText(f"CN = {len(ns)}     ·     {shape}")
        fill(self.grid,[tr("判别","Contact"),tr("原子","Atoms"),tr("数值","Value"),tr("单位","Unit")],[r[:-1] for r in self.rows])
    def highlight(self,i,j):
        self.v.selected=list(self.rows[i][-1]);self.v.selectionChanged.emit(self.v.selected);self.v.update()
    def compute(self):
        ids=[i for i in (self.saved if self.only.isChecked() else range(len(self.atoms))) if self.h.isChecked() or self.atoms[i][0]!=1]
        if not ids:raise ValueError(tr("请指定分析原子。","Specify atoms."))
        args=(self.atoms,self.center.currentIndex(),ids,self.radius.value(),self.step.value(),self.scale.value(),tuple(self.v.rotation_matrix))
        self.clear_map()
        self.setEnabled(False)
        def done(answer):
            self.setEnabled(True)
            val,image,*_=answer
            self.last=(args,answer)
            self.map.setPixmap(QPixmap.fromImage(image.scaled(300,300,Qt.KeepAspectRatio,Qt.SmoothTransformation)))
            self.result.setText(f"%Vbur ≈ {val:.2f}%   ·   0% ░▒▓ 100%   X →  Y ↑")
        def fail(e):
            self.setEnabled(True);QMessageBox.warning(self,'ChemView',e)
        background(self,lambda:buried(*args),done,fail)
    def export(self):
        from chemview_batch import spreadsheet
        p=QFileDialog.getSaveFileName(self,'ChemView','coordination.xlsx','Excel (*.xlsx)'+(';;PNG (*.png)' if self.last else ''))[0]
        if not p:return
        rows=[['ChemView',self.main.path,self.center.currentText(),self.title.text()],['Contact','Atoms','Value','Unit']]+[r[:-1] for r in self.rows]
        if self.last:
            (atoms,m,ids,r,s,k,rot),(v,img,axis,den,occ)=self.last
            if p.lower().endswith('.png'):
                if not img.scaled(1800,1800,Qt.KeepAspectRatio,Qt.FastTransformation).save(p):raise OSError(p)
                return
            rows+=[['%Vbur',float(v),'R / Å',r,'step / Å',s,'vdW scale',k],['Camera',*rot],['Atom IDs',','.join(str(i+1) for i in ids if i!=m)],['x / Å','y / Å','inside','occupied']]
            rows.extend([float(axis[x]),float(axis[y]),int(den[x,y]),int(occ[x,y])] for x,y in zip(*np.nonzero(den)))
        spreadsheet(p,rows)

def differences(a,b,mode=None):
    import chemview_app as cv
    atoms=a['atoms'];other=b['atoms']
    if [i[0] for i in atoms]!=[i[0] for i in other]:
        raise ValueError(tr("需要元素逐一对应的结构。","Atom order and elements must match."))
    edges=lambda f:{tuple(sorted(pair[:2])) for pair in f['bonds']}
    first=edges(a);last=edges(b)
    pairs=first|last
    if len(atoms)<=350:
        pairs.update((i,j) for i,j in itertools.combinations(range(len(atoms)),2)
                     if min(cv.distance(atoms[i],atoms[j]),cv.distance(other[i],other[j]))<=2.7)
    rows=[]
    for i,j in pairs:
        d=cv.distance(atoms[i],atoms[j]);e=cv.distance(other[i],other[j])
        action=tr("新增接触","Gain") if (i,j) in last-first else tr("失去接触","Loss") if (i,j) in first-last else "—"
        if mode is not None:
            axis=np.subtract(atoms[i][1:],atoms[j][1:])
            shift=float(axis@np.subtract(mode[i],mode[j])/max(d,1e-9))
        else:shift=e-d
        rows.append([f"{cv.Z_SYMBOL[atoms[i][0]]}{i+1}–{cv.Z_SYMBOL[atoms[j][0]]}{j+1}",action,d,e,shift,[i,j]])
    return sorted(rows,key=lambda r:-abs(r[4]))

class Changes(QDialog):
    def __init__(self,main):
        super().__init__(main)
        self.main=main;v=main.view
        self.setWindowTitle(tr("反应中心候选 · 距离变化","Reaction center candidates · Distance changes"))
        self.resize(830,610)
        root=QVBoxLayout(self)
        top=QHBoxLayout();root.addLayout(top)
        self.frames=[]
        self.refs=[]
        for doc in main.documents():
            for i,f in enumerate(doc.view.frames):
                self.frames.append(f)
                self.refs.append((doc,i))
        for name in ('a','b'):
            box=QComboBox()
            for doc,i in self.refs:box.addItem(f"{display_name(doc)}  ·  {i+1}")
            top.addWidget(box,1);setattr(self,name,box)
        self.a.setCurrentIndex(self.refs.index((main.document,0)))
        self.b.setCurrentIndex(self.refs.index((main.document,len(v.frames)-1)))
        if len(v.frames)==1 and len(self.refs)>1:self.b.setCurrentIndex((self.a.currentIndex()+1)%len(self.refs))
        button(top,"比较","Compare",self.refresh,True)
        button(top,"IRC 两端","IRC ends",self.irc)
        button(top,"当前振型","Active mode",lambda:self.refresh(True))
        self.table=table();root.addWidget(self.table)
        self.table.cellClicked.connect(self.mark)
        self.note=QLabel(tr("按原子顺序配对，变化仅为几何线索。振型按相对位移投影排序。","Verify atom order. Contacts are geometric clues only. Mode scores are relative projections."))
        self.note.setWordWrap(True);root.addWidget(self.note)
        foot=QHBoxLayout();root.addLayout(foot)
        button(foot,"导出 Excel","Export Excel",self.save)
        foot.addStretch()
        button(foot,"转到 A","Go to A",lambda:self.jump(self.a))
        button(foot,"转到 B","Go to B",lambda:self.jump(self.b))
        self.rows=[]
        for box in (self.a,self.b):
            box.currentIndexChanged.connect(self.invalidate)
        if v.has_vibration():self.refresh(True)
        elif len(v.frames)>1:guarded(self,self.refresh)
    def invalidate(self,*_):
        self.table.setRowCount(0)
        self.rows=[]
    def irc(self):
        import chemview_results as rr
        lines=self.main.editor.toPlainText().splitlines()
        for end,ref,rows in reversed(rr.irc_tables(lines)):
            job=rr.gaussian_irc_job(lines,end)
            points=rr.irc_geometry_map(lines,self.main.view.frames,job.start,end,rows)
            if points and points[0] is not None and points[-1] is not None:
                self.a.setCurrentIndex(self.refs.index((self.main.document,points[0])))
                self.b.setCurrentIndex(self.refs.index((self.main.document,points[-1])))
                self.refresh()
                return
        raise ValueError(tr("未能唯一定位 IRC 端点，请手选结构。","No unique IRC endpoints. Select steps manually."))
    def refresh(self,mode=False):
        v=self.main.view
        if mode and not v.has_vibration():raise ValueError(tr("先选择一个振型。","Select a vibration first."))
        if mode:
            for c in [self.a,self.b]:c.setCurrentIndex(self.refs.index((self.main.document,v.idx)))
        a,b=[self.frames[c.currentIndex()] for c in (self.a,self.b)]
        self.rows=differences(a,b,v.vib_mode if mode else None)
        self.header=['Pair','Contact','A / Å','B / Å','Projection' if mode else 'Δr / Å']
        fill(self.table,self.header,[r[:-1] for r in self.rows[:2000]])
    def mark(self,row,col):
        if self.frames[self.a.currentIndex()] is self.main.view.current():
            self.main.view.selected=self.rows[row][-1];self.main.view.update()
    def jump(self,combo):
        doc,i=self.refs[combo.currentIndex()]
        self.main.document_tabs.setCurrentIndex(self.main.documents().index(doc))
        self.main.jump_frame(i)
        if self.table.currentRow()>=0:
            self.main.view.selected=self.rows[self.table.currentRow()][-1]
            self.main.view.update()
    def save(self):
        if not self.rows:return
        from chemview_batch import spreadsheet
        p=QFileDialog.getSaveFileName(self,"ChemView","changes.xlsx","Excel (*.xlsx)")[0]
        if p:spreadsheet(p,[[self.a.currentText(),self.b.currentText()],self.header]+[r[:-1] for r in self.rows])
def display_name(doc):
    from chemview_i18n import display
    return display(doc.name)
