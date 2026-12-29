"""High-resolution plots and native ChemView surface rendering for batch jobs."""
import json
import math
import os
from pathlib import Path

import numpy as np
from PySide6.QtCore import QPointF, QRectF, QSize, Qt
from PySide6.QtGui import (QColor, QFont, QFontDatabase, QImage, QLinearGradient, QPainter,
                           QPainterPath, QPen, QQuaternion)
import chemview_extras as ce
from chemview_orbital_surface import surface_mesh, paint_tiles, paint_surface, OrbitalColors

INK, MUTED, TEAL, BLUE, RED = "#193046","#48647a","#057c79","#2865b2","#c54c36"
CENTER=Qt.AlignmentFlag.AlignCenter


def load_fonts():
    # The offscreen platform on Windows need not enumerate installed fonts.
    ce.load_bundled_chinese_font()
    if os.name=="nt":
        for name in ("arial.ttf","arialbd.ttf","seguisym.ttf"):
            QFontDatabase.addApplicationFont(str(Path(os.environ.get("WINDIR","C:/Windows"))/"Fonts"/name))
    if not QFontDatabase.families():
        raise RuntimeError("No fonts available for plotting.")


def chart_font():
    font=QFont()
    font.setFamilies(["Arial","Segoe UI Symbol","Source Han Serif CN"])
    return font


def save(image,path):
    if image.isNull():
        raise MemoryError("Image allocation failed")
    image.setDotsPerMeterX(round(600/.0254))
    image.setDotsPerMeterY(round(600/.0254))
    if not image.save(str(path),"PNG"):
        raise OSError(f"Cannot write {path.name}")
    return path


class Plot:
    def __init__(self,out,name,pixels,title,subtitle,height=648,width=1080):
        self.path=out/(name+".png")
        self.w,self.h=width,height
        self.image=QImage(pixels,round(pixels*height/width), QImage.Format.Format_RGB32)
        if self.image.isNull():
            raise MemoryError("Image allocation failed")
        self.image.fill(QColor("white"))
        p=self.p=QPainter(self.image)
        p.setRenderHint(QPainter.RenderHint.Antialiasing)
        p.setRenderHint(QPainter.RenderHint.TextAntialiasing)
        p.scale(pixels/width,pixels/width)
        self.text(32,14,width-64,44,title,27,INK,True,"left")
        self.text(34,59,width-68,26,subtitle,16,MUTED,False,"left")
        self.line(34,93,width-34,93,"#d6e2ea",1)

    def text(self,x,y,w,h,msg,sz=15,color=INK,bold=False,align="center"):
        font=chart_font()
        font.setPixelSize(sz)
        font.setBold(bold)
        self.p.setFont(font)
        self.p.setPen(QColor(color))
        flags={"left":Qt.AlignmentFlag.AlignLeft, "right":Qt.AlignmentFlag.AlignRight,"center":CENTER}
        text=self.p.fontMetrics().elidedText(str(msg),Qt.TextElideMode.ElideMiddle,max(1,int(w-2)))
        self.p.drawText(QRectF(x,y,w,h),flags[align]|Qt.AlignmentFlag.AlignVCenter,text)

    def line(self,x1,y1,x2,y2,color=INK,size=1.3):
        self.p.setPen(QPen(QColor(color),size))
        self.p.drawLine(QPointF(x1,y1),QPointF(x2,y2))

    def end(self):
        self.p.end()
        return save(self.image,self.path)


def levels(out,rows,pixels,page):
    width=max(850,len(rows)*190+130)
    fig=Plot(out,f"levels_{page:02d}",pixels,"Frontier orbital energies",
             "HOMO    /    LUMO                    Orbital energies and gaps in eV",690,width)
    lo=min(min(r[4:6]) for r in rows)
    hi=max(max(r[4:6]) for r in rows)
    pad=max(.3,(hi-lo)*.15)
    lo,hi=lo-pad,hi+pad
    y=lambda value: 555-420*(value-lo)/(hi-lo)
    for val in np.linspace(lo,hi,6):
        fig.line(85,y(val),width-35,y(val),"#e1e8ee")
        fig.text(10,y(val)-13,65,26,f"{val:.2f}",15,MUTED,False,"right")
    step=(width-130)/len(rows)
    for i,(name,spin,h,l,eh,el,gap) in enumerate(rows):
        x=90+step*(i+.5)
        yh,yl=y(eh),y(el)
        fig.line(x,yh,x,yl,"#abc0ce",1.7)
        for label,value,pos,ink,off in [("L",el,yl,BLUE,-33),("H",eh,yh,TEAL,7)]:
            fig.line(x-56,pos,x+56,pos,ink,4)
            fig.text(x-85,pos+off,170,26,f"{label}  {value:.3f}",17,ink,True)
        if abs(yh-yl)>48:
            fig.p.fillRect(QRectF(x-42,(yh+yl)/2-13,84,26),QColor("white"))
            fig.text(x-42,(yh+yl)/2-13,84,26,f"{gap:.3f}",16,INK,True)
        fig.text(x-step/2+3,580,step-6,28,name,18,INK,True)
        fig.text(x-step/2+3,609,step-6,26,f"{spin}   ·   MO {h} / {l}",15,MUTED)
        fig.text(x-step/2+3,638,step-6,24,f"Gap   {gap:.4f} eV",16,TEAL,True)
    fig.end()


def spectrum(out,name,x,y,sticks,xlabel,ylabel,width,unit,pixels,reverse=False):
    fig=Plot(out,name,pixels,name+" spectrum",f"Gaussian broadening    ·    FWHM  {width:g} {unit}    ·    {len(sticks)} transitions")
    a,b=115,1030
    x1,x2=(x[-1],x[0]) if reverse else (x[0],x[-1])
    peak=max(float(y.max()),max(v for _,v in sticks)) or 1.
    xp=lambda val:a+(val-x1)/(x2-x1)*(b-a)
    yp=lambda val:555-390*val/peak
    for v in np.linspace(0,peak,6):
        fig.line(a,yp(v),b,yp(v),"#e0e8ee")
        fig.text(34,yp(v)-13,a-43,26,f"{v:.4g}",14,MUTED,False,"right")
    for f,v in sticks:
        fig.line(xp(f),555,xp(f),yp(v),"#98bfd0",1.6)
    for val in np.linspace(x1,x2,7):
        fig.line(xp(val),555,xp(val),561)
        fig.text(xp(val)-47,564,94,26,f"{val:.1f}",15)
    fig.line(a,126,a,555)
    fig.line(a,555,b,555)
    path=QPainterPath(QPointF(xp(x[0]),yp(y[0])))
    for px,py in zip(x[1:],y[1:]):
        path.lineTo(xp(px),yp(py))
    fig.p.setPen(QPen(QColor(TEAL),2.65))
    fig.p.drawPath(path)
    fig.text(a,596,b-a,34,xlabel,18)
    fig.p.save()
    fig.p.translate(4,555)
    fig.p.rotate(-90)
    fig.text(0,0,430,26,ylabel,16)
    fig.p.restore()
    return fig.end()


def bars(out,title,subtitle,labels,values,pixels):
    values=np.asarray(values,float)
    idx=np.argsort(-abs(values),kind="stable")[:18]
    height=155+32*len(idx)
    fig=Plot(out,title.replace(" ","_"),pixels,title,subtitle+f"    ·    {len(idx)} / {len(values)}    ·    sorted by magnitude",height)
    peak=max(float(abs(values).max()),1e-8)
    fig.line(550,112,550,height-25,"#9fb6c6")
    for j,i in enumerate(idx):
        y=127+32*j
        val=values[i]
        w=val/peak*365
        ink=RED if val<0 else BLUE
        fig.text(18,y-12,138,24,labels[i],16,INK,True,"right")
        fig.p.fillRect(QRectF(550+min(0,w),y-8,abs(w),16),QColor(ink))
        fig.text(930,y-12,118,24,f"{val:+.5f}",16,ink,True,"right")
    return fig.end()


def reorg(out,pixels,la,lb):
    fig=Plot(out,"reorganization",pixels,"Inner reorganization energy","Four-point method    ·    SCF electronic energies    ·    eV",520)
    for j,(label,val,c) in enumerate([("A@B − A@A",la,TEAL),("B@A − B@B",lb,BLUE),("Total λ",la+lb,INK)]):
        y=150+115*j
        fig.text(26,y,168,48,label,19,c,True,"right")
        fig.p.fillRect(QRectF(210,y,660*max(0,val)/max(la+lb,la,lb,1e-9),48),QColor(c))
        fig.text(880,y,165,48,f"{val:.5f} eV",19,c,True,"right")
    return fig.end()


def surface_image(out,name,cube,cfg,iso,esp=None,sampled=None):
    import chemview_app as cv
    from chemview_i18n import Message
    pixels=cfg.get("pixels",3840)
    grid=cube["data"][0]
    stride=max(1,math.ceil((max(grid.shape)-1)/159))
    grid=grid[::stride,::stride,::stride]
    origin=cube["origin"]
    steps=cube["steps"]*stride
    tris=ce.marching_triangles(grid,origin,steps,iso,1)
    if esp is None:
        tris.extend(ce.marching_triangles(grid,origin,steps,iso,-1))
    if not tris:
        raise ValueError(Message("当前等值面无网格交点，请减小等值面或提高网格密度。","Empty surface. Reduce the isovalue or refine the grid."))
    mesh=surface_mesh(tris,grid,origin,steps)
    del tris
    verts,normals,faces,phase=mesh
    atoms=cube["atoms"]
    xyz=np.asarray([a[1:4] for a in atoms])
    center=xyz.mean(axis=0)
    view=cv.MolView(pick_atoms=False)
    view.resize(900,900)
    view.set_data({"frames":[{"label":"","atoms":atoms,"bonds":cv.make_bonds(atoms)}]})
    if cfg.get("rotation"):
        view._set_rotation(QQuaternion(*cfg["rotation"]))
    rotation=np.asarray(view.rotation_matrix).reshape(3,3)
    unit=900.
    corners=(verts.reshape(-1,3)-center) @ rotation
    flat=(xyz-center) @ rotation
    ext=np.maximum(np.max(abs(corners[:,:2]),axis=0),np.max(abs(flat[:,:2]),axis=0)+.65)
    scale=unit*.454/max(ext)
    radius=max(np.linalg.norm(xyz-center,axis=1).max(),.9)
    view.zoom=scale*radius/(unit*.36)
    image=QImage(pixels,pixels,QImage.Format.Format_ARGB32_Premultiplied)
    if image.isNull():
        raise MemoryError("Image allocation failed")
    image.fill(Qt.GlobalColor.transparent)
    p=QPainter(image)
    p.scale(pixels/unit,pixels/unit)
    p.setRenderHint(QPainter.RenderHint.Antialiasing)
    p.setRenderHint(QPainter.RenderHint.SmoothPixmapTransform)
    try:
        if esp is None:
            palette=OrbitalColors.for_job(cfg)
            paint_surface(p,mesh,rotation,center,scale,(unit/2,unit/2),unit,unit,palette)
            view.draw_scene(p,unit,unit,background=None,show_info=False,show_selection=False,show_measurements=False)
        else:
            ids=faces @ rotation[:,2]>0
            points=(verts[ids]-center) @ rotation
            xy=(points[:,:,:2]*(scale,-scale)+unit/2)*pixels/unit
            vertices=verts.reshape(-1,3)
            field=np.empty(len(vertices))
            for start in range(0,len(vertices),60000):
                block=slice(start,start+60000)
                field[block]=ce.sample_cube(esp,vertices[block])*ce.ENERGY_FACTORS["kcal/mol"]
            if not np.isfinite(field).all():
                raise ValueError("ESP grid does not cover the surface")
            if sampled is not None:
                for key,index in [("mesh min",field.argmin()),("mesh max",field.argmax())]:
                    sampled.append([key,field[index],*vertices[index]])
            field=field.reshape(-1,3)[ids]
            bound=cfg.get("bound",40.)
            mix=np.clip(field/bound,-1,1)[...,None]
            rgb=247+np.abs(mix)*(np.where(mix>0,[39,93,205],[205,44,45])-247)
            norm=normals[ids] @ rotation
            light=np.maximum(norm @ np.array([-.36,.46,.81]),0.)
            rgb=np.clip(rgb*(.58+.42*light[...,None])+25*light[...,None]**32,0,255)
            paint_tiles(p,QRectF(0,0,unit,unit),xy,points[:,:,2],rgb,pixels,pixels,unit/pixels,unit/pixels)
    finally:
        p.end()
    alpha=np.frombuffer(image.constBits(),dtype=np.uint8).reshape(pixels,pixels,4)[:,:,3]
    rows,cols=np.flatnonzero(alpha.any(axis=1)),np.flatnonzero(alpha.any(axis=0))
    if not len(rows) or not len(cols):
        raise ValueError("No visible surface")
    padding=round(.024*pixels)
    left,top=max(0,int(cols[0])-padding),max(0,int(rows[0])-padding)
    w,h=min(pixels,int(cols[-1])+padding+1)-left,min(pixels,int(rows[-1])+padding+1)-top
    if not cfg.get("crop",True):
        left=top=0
        w=h=pixels
    legend=round(pixels*.090) if esp is not None else 0
    width=max(w,round(.58*pixels)) if legend else w
    final=QImage(width,h+legend,QImage.Format.Format_RGB32)
    final.fill(QColor("white"))
    p=QPainter(final)
    try:
        p.drawImage(QRectF((width-w)/2,0,w,h),image,QRectF(left,top,w,h))
        if legend:
            axis=width*.64
            start=width*.18
            ramp=QLinearGradient(start,0,start+axis,0)
            for pos,c in [(0,"#cd2c2d"),(.5,"#f7f7f7"),(1,"#275dcd")]:
                ramp.setColorAt(pos,QColor(c))
            p.fillRect(QRectF(start,h+legend*.12,axis,legend*.2),ramp)
            font=chart_font()
            font.setPixelSize(round(legend*.245))
            p.setFont(font)
            p.setPen(QColor(INK))
            for frac,t in [(0,f"−{bound:g}"),(.5,"0   /   kcal mol⁻¹"),(1,f"+{bound:g}")]:
                p.drawText(QRectF(start+frac*axis-width*.15,h+legend*.37,width*.30,legend*.45),CENTER,t)
    finally:
        p.end()
    save(final,out/(name+".png"))
    params=dict(iso=iso,grid_xyz=cube["shape"],stride=stride,camera=rotation.tolist(),
                projection="orthographic",pixels=[width,h+legend],dpi=600,orbital_id=cube["dataset_ids"],
                colors={"negative":"#cd2c2d","positive":"#275dcd","range_kcal_mol":bound} if esp is not None
                else palette.phase_hex())
    if esp is None:
        params["orbital_colors"]=palette.to_record()
    (out/(name+".json")).write_text(json.dumps(params,indent=2),encoding="utf-8")
    return f"{width} × {h+legend} px"


def write_vmd(folder,files,iso,cfg):
    # Only fixed, local cube filenames are used in generated Tcl.
    scene=['cd [file dirname [file normalize [info script]]]','display projection Orthographic',
           'color Display Background white','axes location Off','display depthcue off',
           f'mol new {files[0]} type cube waitfor all','mol delrep 0 top',
           'mol representation CPK 0.72 0.24 30 30','mol color Name','mol material Opaque','mol addrep top']
    if len(files)==2:
        limit=cfg.get("bound",40)/ce.ENERGY_FACTORS["kcal/mol"]
        scene+=['mol addfile totesp.cub type cube waitfor all','color scale method RWB',
                f'mol representation Isosurface {iso:g} 0 0 0 1 1','mol color Volume 1','mol addrep top',
                f'mol scaleminmax top 1 {-limit:.9f} {limit:.9f}']
    else:
        palette=OrbitalColors.for_job(cfg).phase_hex()
        for value,color,phase in [(iso,30,"positive"),(-iso,31,"negative")]:
            rgb=" ".join(f"{v/255:.8f}" for v in QColor(palette[phase]).getRgb()[:3])
            scene+=[f'color change rgb {color} {rgb}',
                    f'mol representation Isosurface {value:.8g} 0 0 0 1 1',
                    f'mol color ColorID {color}','mol material Glossy','mol addrep top']
    scene+=['display resetview']
    if cfg.get("rotation"):
        mat=np.asarray(QQuaternion(*cfg["rotation"]).toRotationMatrix().data()).reshape(3,3).T
        affine=np.eye(4)
        affine[:3,:3]=mat
        rotation=" ".join("{"+" ".join(f"{v:.9f}" for v in row)+"}" for row in affine)
        scene+=['molinfo top set rotate_matrix [list {'+rotation+'}]']
    (folder/"view.tcl").write_text("\n".join(scene)+"\n",encoding="ascii")
