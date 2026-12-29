"""ChemView 2.0 workbench menu wiring and model previews."""
from pathlib import Path
import numpy as np
from PySide6.QtCore import Qt
from PySide6.QtGui import QAction,QColor,QQuaternion,QVector3D
from PySide6.QtWidgets import QDialog,QVBoxLayout,QHBoxLayout,QSlider,QLabel,QColorDialog,QInputDialog,QMessageBox,QSpinBox,QDoubleSpinBox,QFormLayout
from chemview_i18n import Message,add_action,text_widget
from chemview_tasks import button,tr,guarded
import chemview_interact as interact

def require_view(main):
    if not main.view.current() or not main.view.current()['atoms']:
        raise ValueError(tr("请先打开结构。","Open a structure first."))
    return main.view

def select(v,tool):
    v.selection_mode=tool;v.trace=[]
    if tool:v.setCursor(Qt.CrossCursor)
    else:v.unsetCursor()
    v.update()

def change(v,kind):
    if kind=='reset':
        interact.reset(v)
    elif kind=='h':
        v.smart_h=not v.smart_h
        if v.smart_h:v.hide_hydrogens=False
    elif kind=='grid':
        if not v.current().get('probes'):raise ValueError(tr("本步骤没有 Bq 采样点。","No Bq probes in this step."))
        v.show_probes=not v.show_probes
    elif kind=='clip':
        dialog=QDialog(v)
        dialog.setWindowTitle(tr("前裁切平面 · 保留深度","Front clipping · retained depth"))
        layout=QHBoxLayout(dialog)
        slider=QSlider(Qt.Horizontal);slider.setRange(0,100);slider.setValue(v.clip_depth);slider.setMinimumWidth(280)
        label=QLabel(f"{v.clip_depth}%")
        def move(n):
            v.clip_depth=n;label.setText(f"{n}%");v.update()
        slider.valueChanged.connect(move);layout.addWidget(slider);layout.addWidget(label)
        button(layout,"重置","Reset",lambda:slider.setValue(100))
        dialog.exec()
    else:
        sel=list(v.selected)
        if not sel:raise ValueError(tr("请先选择原子。","Select atoms first."))
        if kind=='opacity':
            n,ok=QInputDialog.getInt(v,"ChemView",tr("不透明度 (%)","Opacity (%)"),45,5,100)
            if ok:v.atom_alpha.update({i:n/100 for i in sel})
        else:
            if kind=='bond' and (len(sel)!=2 or not any({i,j}==set(sel) for i,j,_ in v.displayed_bonds())):
                raise ValueError(tr("请依次选择一条键的两个端点。","Select both ends of one displayed bond."))
            c=QColorDialog.getColor(QColor('#0b94a5'),v)
            if c.isValid():
                if kind=='bond':v.bond_ink[tuple(sorted(sel))]=c.name()
                else:v.atom_ink.update({i:c.name() for i in sel})
    v.update()

def install(main,m,lab,pub):
    def act(menu,z,e,fn):
        return add_action(menu,Message(z,e),lambda checked=False:guarded(main,fn))
    def run(dialog):
        main.timer.stop()
        dialog.exec()
        dialog.deleteLater()
    def manager():
        from chemview_batch import Manager
        if not hasattr(main,'screening'):
            main.screening=Manager(main)
        main.screening.show();main.screening.raise_();main.screening.activateWindow()
    def coord(kind):
        from chemview_coordination import Coordination,Changes
        require_view(main)
        main.timer.stop()
        run((Coordination if kind=='coord' else Changes)(main))
    def drawings(kind):
        from chemview_publication import Plates,Paths,Movie
        if kind=='paths':
            run(Paths(main,main,[]))
        elif kind=='movie':
            require_view(main);main.timer.stop();run(Movie(main))
        else:
            run(Plates(main,kind))
    def fast():
        require_view(main)
        from chemview_gpu import Preview
        run(Preview(main))
    def library():
        v=require_view(main)
        if len(v.selected)<2:raise ValueError(tr("先选中心金属，再选原配体的供体。可继续选定需要移除的配体原子。","Select the metal first, then the old donor. Optionally select the rest of the atoms to remove."))
        main.show_rare_earth("catalog")
    act(m,"自动取景","Best orientation",lambda:interact.best_view(require_view(main)))
    act(m,"大结构快速预览 · OpenGL","Large structure preview · OpenGL",fast)
    m.addSeparator()
    for mode,z,e in [('box','框选一次','Rectangle select'),('lasso','套索选择一次','Lasso select'),('','恢复旋转','Rotate')]:
        act(m,z,e,lambda mode=mode:select(require_view(main),mode))
    m.addSeparator()
    for key,z,e in [('h','切换隐藏 C–H 上的氢','Toggle carbon-bound H'),('grid','切换 Bq 采样点','Toggle Bq probes'),('clip','前裁切平面…','Clipping plane…'),('atom','所选原子颜色…','Atom color…'),('bond','所选键颜色…','Bond color…'),('opacity','所选片段透明度…','Fragment opacity…'),('reset','清除三维工具设置','Clear 3D overrides')]:
        if key in ('atom','reset'):m.addSeparator()
        act(m,z,e,lambda k=key:change(require_view(main),k))

    main.calculations_action=text_widget(QAction,Message("计算管理","Calculations"),main)
    main.calculations_action.triggered.connect(lambda checked=False:guarded(main,manager))
    main.calculations_action.setShortcut("Ctrl+Shift+M")
    act(lab,"配位环境与空间占据…","Coordination and %Vbur…",lambda:coord("coord"))
    act(lab,"反应中心 · IRC 和振型…","Reaction centers · IRC and modes…",lambda:coord("diff"))
    act(lab,"从配体库替换配体…","Replace ligand from library…",library)

    act(pub,"结构拼版与批量出图…","Structure plates and batch export…",lambda:drawings("structure"))
    act(pub,"前线轨道四联图…","Frontier orbital panels…",lambda:drawings("mo"))
    act(pub,"多路径能量图…","Reaction pathways…",lambda:drawings("paths"))
    act(pub,"轨迹与振动动画…","Trajectory and vibration GIF…",lambda:drawings("movie"))

def replace_fragment(atoms,metal,removed,donor,incoming,anchor,length,roll):
    import chemview_app as cv
    src=np.array([a[1:] for a in atoms])
    new=np.array([a[1:] for a in incoming])
    new-=new[anchor].copy()
    axis=src[donor]-src[metal]
    if np.linalg.norm(axis)<1e-8:raise ValueError('Overlapping anchor atoms')
    axis/=np.linalg.norm(axis)
    direction=new.mean(0)
    if np.linalg.norm(direction)<1e-7:
        direction=new[np.argmax(np.linalg.norm(new,axis=1))]
    q=QQuaternion.fromAxisAndAngle(QVector3D(*axis),roll)
    if np.linalg.norm(direction)>1e-8:
        q=q*QQuaternion.rotationTo(QVector3D(*direction).normalized(),QVector3D(*axis))
    xyz=new@np.asarray(q.toRotationMatrix().data()).reshape(3,3)+src[metal]+axis*length
    remain=[i for i in range(len(atoms)) if i not in removed]
    result=[atoms[i] for i in remain]+[[a[0],*point] for a,point in zip(incoming,xyz.tolist())]
    clashes=[]
    radii=np.array([cv.RADII.get(atoms[j][0],.9) for j in remain])
    for k,pt in enumerate(xyz):
        dist=np.linalg.norm(src[remain]-pt,axis=1)
        for i in np.where(dist<.85*(radii+cv.RADII.get(incoming[k][0],.9)))[0]:
            if remain[i]==metal and k==anchor:continue
            clashes.append((i+1,len(remain)+k+1,float(dist[i])))
    return result,clashes

def exchange(main,record,data):
    from chemview_coordination import adjacency,fragment
    import chemview_app as cv
    def build():
        v=require_view(main)
        if len(v.selected)<2:
            raise ValueError(tr("请在工作台先选金属，再选原配体供体。","Select the metal and old donor in the workbench first."))
        m,d,*rest=v.selected
        atoms=v.current()['atoms']
        g=adjacency(atoms,v.displayed_bonds())
        if not rest and d not in g[m]:raise ValueError(tr("请先核对金属–供体键。","Check the original donor contact."))
        removed={d,*rest} if rest else fragment(g,d,m)
        if len(removed)>=len(atoms)-1:
            raise ValueError(tr("将移除整个骨架，请手选要移除的原子。","This would remove the entire scaffold. Select the leaving fragment explicitly."))
        incoming=data['frames'][data.get('defaultFrame',0)]['atoms']
        dlg=QDialog(main.rare_earth_dialog)
        dlg.setWindowTitle(tr("配体替换 · 未优化初猜","Ligand exchange · unoptimized guess"))
        dlg.resize(760,630)
        root=QVBoxLayout(dlg)
        info=QLabel(f"{data.get('ligand_id','')}   ·   M #{m+1}   ·   "+tr("移除原子 ","Remove ")+' '.join(str(i+1) for i in sorted(removed)))
        info.setWordWrap(True);root.addWidget(info)
        line=QHBoxLayout();root.addLayout(line)
        anchor=QSpinBox();anchor.setRange(1,len(incoming));anchor.setValue(int(record['donor_index'] or 1) if 'donor_index' in record.keys() else 1)
        length=QDoubleSpinBox();length.setDecimals(4);length.setRange(.5,10);length.setValue(cv.distance(atoms[m],atoms[d]))
        roll=QSpinBox();roll.setRange(-180,180);roll.setSingleStep(10)
        for name,w in [(tr("新供体序号","New donor #"),anchor),("M–L / Å",length),(tr('旋转 / °','Roll / °'),roll)]:
            line.addWidget(QLabel(name));line.addWidget(w)
        preview=cv.MolView(pick_atoms=False);root.addWidget(preview,1)
        note=QLabel();note.setWordWrap(True);root.addWidget(note)
        foot=QHBoxLayout();root.addLayout(foot)
        button(foot,"取消","Cancel",dlg.reject)
        confirm=button(foot,"确认并在新标签页打开","Confirm and open new tab",dlg.accept,True)
        def update(*args):
            confirm.setEnabled(False)
            result,clashes=replace_fragment(atoms,m,removed,d,incoming,anchor.value()-1,length.value(),roll.value())
            dlg.text=cv.MainWindow.xyz_text(dict(label=f"Unoptimized ligand exchange {data.get('ligand_id','')} M{m+1} donor{anchor.value()} r={length.value()} roll={roll.value()}",atoms=result))
            dlg.data=cv.parse_xyz(dlg.text,"exchange.xyz")
            dlg.data.update(charge=None,mult=None)
            preview.set_data(dlg.data)
            note.setText(tr("初始距离沿用原结构。跨片段距离小于共价半径和的 85% 计为碰撞。请检查供体、电荷、多重度并重新优化。","Initial distance from original geometry. Clash if <85% of summed covalent radii. Verify anchor, charge and spin, then optimize.")+f"\n{len(clashes)}   "+'   '.join(f"{i}–{j}  {r:.2f} Å" for i,j,r in clashes[:6]))
            confirm.setEnabled(True)
        for w in (anchor,length,roll):w.valueChanged.connect(lambda *_:guarded(dlg,update))
        update()
        if dlg.exec():
            main.rare_earth_dialog.hide();main.exit_editor_full()
            main.open_document(dlg.data,dlg.text)
    guarded(main.rare_earth_dialog,build)


def batch_exchange(main,panel):
    """Score rotations for selected catalog ligands without invoking any engine."""
    import zlib
    from chemview_coordination import fragment,adjacency
    from chemview_tasks import background,table,fill
    from chemview_batch import spreadsheet
    from chemview_session import write_bytes
    from PySide6.QtWidgets import QFileDialog,QSplitter
    import chemview_app as cv
    def start():
        v=require_view(main)
        if len(v.selected)<2:raise ValueError(tr('先在工作台选金属及原供体。','Select the metal and leaving donor in the workbench first.'))
        m,d,*rest=v.selected
        source=str(main.path or main.document.name)
        step=v.idx+1
        atoms=v.current()['atoms']
        g=adjacency(atoms,v.displayed_bonds())
        gone={d,*rest} if rest else fragment(g,d,m)
        if len(gone)>=len(atoms)-1 or (not rest and m not in g[d]):raise ValueError(tr("请手选需要移除的整个片段。","Select the entire leaving fragment manually."))
        selection=panel.ligands.selectionModel().selectedRows()
        rows=[panel.ligands.model().rows[s.row()] for s in selection]
        if not 1<=len(rows)<=200 or any(r['source']!='bundled' for r in rows):
            raise ValueError(tr("按 Ctrl 多选 1–200 条已标注供体的 tmcinvdes 记录。其他来源请手选供体替换。","Ctrl-select 1–200 tmcinvdes records with donor IDs. Use manual exchange for other sources."))
        length,ok=QInputDialog.getDouble(panel,"M–L",tr("预筛距离 / Å，初值来自原结构","Screening distance / Å, initially from the source"),cv.distance(atoms[m],atoms[d]),.5,10.,4)
        if not ok:return
        inputs=[dict(panel.db.execute("SELECT id,formula,donor,donor_index,issue_count,mol_block FROM ligands WHERE id=?",(r["id"],)).fetchone()) for r in rows]
        dialog=QDialog(panel)
        dialog.resize(1040,660)
        dialog.setWindowTitle(tr('配体批量替换 · 刚性几何初筛','Batch exchange · Rigid geometry screen'))
        root=QVBoxLayout(dialog)
        msg=QLabel(tr('计算 12 个转角…','Scanning 12 rotations…'))
        msg.setWordWrap(True);root.addWidget(msg)
        split=QSplitter()
        grid=table();split.addWidget(grid)
        preview=cv.MolView(pick_atoms=False);split.addWidget(preview)
        split.setSizes([535,455]);root.addWidget(split,1)
        note=QLabel(tr('以 30° 为间隔旋转。距离小于 0.85 倍共价半径和的跨片段原子对计为碰撞。这里只检查几何冲突，不预测稳定性或活性。','30° increments. Cross-fragment pairs below 0.85× summed covalent radii count as clashes. Geometry only, no energy or activity prediction.'))
        note.setWordWrap(True);root.addWidget(note)
        bar=QHBoxLayout();root.addLayout(bar)
        results=[]
        head=['ID','Donor','M–L / Å',tr('碰撞数','Clashes'),tr('转角','Roll / °'),tr('来源复核数','Source flags'),'Formula','Notes']
        def analyze():
            records=[]
            for row in inputs:
                name=row['id']
                try:
                    ligand=cv.parse_content(zlib.decompress(row["mol_block"]).decode(),name+'.mol')['frames'][0]['atoms']
                    anchor=row['donor_index']-1
                    if anchor<0 or cv.Z_SYMBOL[ligand[anchor][0]]!=row['donor']:raise ValueError("Donor mismatch")
                    best=None
                    for roll in range(0,360,30):
                        trial,bad=replace_fragment(atoms,m,gone,d,ligand,anchor,length,roll)
                        key=(len(bad),-min((x[2] for x in bad),default=0))
                        if best is None or key<best[0]:best=(key,roll,trial)
                    key,roll,trial=best
                    text=cv.MainWindow.xyz_text(dict(label=f"UNOPTIMIZED {name} M{m+1} donor{anchor+1} r={length} roll={roll} clashes={key[0]}",atoms=trial))
                    records.append(([name,row['donor']+str(anchor+1),length,key[0],roll,row['issue_count'],row['formula'],''],text))
                except Exception as exc:
                    records.append(([name,None,length,None,None,None,row['formula'],str(exc)],None))
            return sorted(records,key=lambda item:(item[1] is None,item[0][3] or 0,item[0][0]))
        def show(i,*_):
            if i>=0 and results:
                text=results[i][1]
                preview.set_data(cv.parse_xyz(text,"trial.xyz") if text else {})
        grid.currentCellChanged.connect(show)
        def done(items):
            results.extend(items)
            msg.setText(f"{source} · Step {step} · #{m+1} → #{d+1} · "+tr("移除 ","Remove ")+",".join(str(i+1) for i in sorted(gone)))
            fill(grid,head,[x[0] for x in items]);grid.selectRow(0)
        def export():
            if not results:return
            path=QFileDialog.getSaveFileName(dialog,'ChemView','ligand-screen.xlsx','Excel (*.xlsx)')[0]
            if path:spreadsheet(path,[head+['Source','Step','Metal','Removed','Method']]+[r+[source,step,m+1,','.join(str(i+1) for i in sorted(gone)),'rigid 12 x 30 deg, clash <0.85 covalent sum'] for r,t in results])
        def xyz():
            chosen=[results[q.row()] for q in grid.selectionModel().selectedRows()]
            if not chosen or any(not t for r,t in chosen):raise ValueError(tr("请只选有效记录。","Select valid records."))
            folder=QFileDialog.getExistingDirectory(dialog)
            if not folder:return
            paths=[Path(folder)/(r[0]+'_guess.xyz') for r,t in chosen]
            if any(p.exists() for p in paths):raise FileExistsError(tr("存在同名文件，请换用空目录。","Name collision. Choose an empty folder."))
            prompt=tr('个未优化初猜，已检查供体、碰撞与替换范围？','unoptimized guesses. Have you reviewed anchors, clashes and removed atoms?')
            if QMessageBox.question(dialog,"XYZ",f"{len(paths)} {prompt}",QMessageBox.Yes|QMessageBox.No,QMessageBox.No)==QMessageBox.Yes:
                for path,(r,t) in zip(paths,chosen):write_bytes(path,t.encode())
                msg.setText(folder)
        button(bar,"导出初筛表","Export scores",export)
        button(bar,"确认并导出所选 XYZ","Review and export selected XYZ",xyz,True)
        bar.addStretch()
        button(bar,"关闭","Close",dialog.reject)
        background(dialog,analyze,done)
        dialog.exec()
        dialog.deleteLater()
    guarded(panel,start)
