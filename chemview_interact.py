"""Additional tools shared by workbench and comparison viewports."""
from PySide6.QtCore import QPointF,QRectF,Qt
from PySide6.QtGui import QColor,QPen,QPolygonF,QQuaternion,QVector3D
import math
import numpy as np

def reset(v):
    v.atom_ink={}
    v.atom_alpha={}
    v.bond_ink={}
    v.pin_shift={}
    v.pin_boxes={}
    v.smart_h=False
    v.clip_depth=100
    v.show_probes=False
    v.selection_mode=""
    v.trace=[]
    v.moving_pin=None

def visible(v,atoms):
    hidden=set()
    if v.smart_h and v.current():
        carbon=set()
        other=set()
        for i,j,_ in v.displayed_bonds():
            for a,b in ((i,j),(j,i)):
                if atoms[a][0]==1:
                    (carbon if atoms[b][0]==6 else other).add(a)
        hidden=carbon-other
    indices=[i for i,a in enumerate(atoms) if a[0]!=1 or i in v.shown_hydrogens or
             (not v.hide_hydrogens and i not in hidden)]
    if v.clip_depth<100 and indices:
        z=np.array([v.rotate(a[1:4])[2] for a in atoms])
        cutoff=z.min()+np.ptp(z)*v.clip_depth/100
        indices=[i for i in indices if z[i]<=cutoff]
    return indices

def draw_probes(v,p,probes,origin,w,h,scale):
    p.save()
    p.setPen(QPen(QColor(10,162,144,144),2))
    points=QPolygonF([QPointF(*v.project(tuple(x-y for x,y in zip(a,origin)),w,h,scale)[:2])
                      for a in probes[::max(1,math.ceil(len(probes)/20000))]])
    p.drawPoints(points)
    p.restore()

def region(v):
    if v.selection_mode=='box':
        return QPolygonF(QRectF(v.trace[0],v.trace[-1]).normalized())
    return QPolygonF(v.trace)

def draw_tool(v,p):
    if v.trace:
        p.setPen(QPen(QColor('#008ba3'),1.6,Qt.DashLine))
        p.setBrush(QColor(22,159,175,42))
        p.drawPolygon(region(v))

def pointer(v,e,kind):
    pt=e.position()
    if kind=='Press':
        if e.button()!=Qt.LeftButton or not v.pick_atoms:
            return False
        if v.selection_mode:
            v.trace=[pt]
        else:
            for key,rect in v.pin_boxes.items():
                if rect.contains(pt):
                    v.moving_pin=(key,pt,v.pin_shift.get(key,(0,0)))
                    break
            else:
                return False
    elif v.moving_pin:
        key,start,(dx,dy)=v.moving_pin
        v.pin_shift[key]=(dx+(pt.x()-start.x())/max(1,v.width()),dy+(pt.y()-start.y())/max(1,v.height()))
        if kind=='Release':
            v.moving_pin=None
    elif v.trace:
        v.trace.append(pt)
        if kind=='Release':
            poly=region(v)
            result=list(v.selected) if e.modifiers() & Qt.ShiftModifier else []
            for i in v.visible_atom_indices(v.current()["atoms"] if v.current() else []):
                if i<len(v._pts) and poly.containsPoint(QPointF(*v._pts[i][:2]),Qt.OddEvenFill) and i not in result:
                    result.append(i)
            v.trace=[]
            v.selection_mode=""
            v.unsetCursor()
            v.selected=result
            v.selectionChanged.emit(result)
    else:
        return False
    e.accept()
    v.update()
    return True

def best_view(v):
    """Choose a wide projection with few overlapping heavy atoms."""
    atoms=v.current()['atoms']
    xyz=np.asarray([a[1:4] for a in atoms if a[0]!=1] or [a[1:4] for a in atoms],float)
    xyz=xyz[::max(1,math.ceil(len(xyz)/280))]
    xyz-=xyz.mean(0)
    if len(xyz)<2:
        v.reset_camera()
        return
    axes=np.linalg.eigh(xyz.T@xyz)[1].T[::-1]
    best=-float("inf")
    ij=np.triu_indices(len(xyz),1)
    for u in (0,.24,-.24,.53,-.53):
        for w in (0,.31,-.31,.7,-.7):
            z=axes[2]+u*axes[0]+w*axes[1]
            z/=np.linalg.norm(z)
            y=np.cross(z,axes[0]);y/=np.linalg.norm(y)
            x=np.cross(y,z)
            pts=xyz@np.stack([x,y]).T
            d=pts[ij[0]]-pts[ij[1]]
            score=np.sum(pts**2)/(1+np.sum(xyz**2))-.12*np.maximum(0,1-(d*d).sum(1)/.45).sum()
            if score>best:
                best=score
                q=QQuaternion.fromAxes(QVector3D(*x),QVector3D(*y),QVector3D(*z)).conjugated()
    v.apply_camera((q,1.,0.,0.))
    v.cameraChanged.emit()

def appearance(v):
    return dict(colors=list(v.atom_ink.items()),alpha=list(v.atom_alpha.items()),
                bonds=[[i,j,c] for (i,j),c in v.bond_ink.items()],
                pins=[[list(k),list(d)] for k,d in v.pin_shift.items()],
                clip=v.clip_depth,carbon_h=v.smart_h,probes=v.show_probes)

def apply_appearance(v,state):
    n=len(v.current()['atoms'])
    valid=lambda i:type(i)==int and 0<=i<n
    v.atom_ink={i:c for i,c in state.get('colors',[]) if valid(i) and isinstance(c,str) and QColor.isValidColorName(c)}
    v.atom_alpha={i:x for i,x in state.get('alpha',[]) if valid(i) and isinstance(x,(float,int)) and 0<=x<=1}
    v.bond_ink={(i,j):c for i,j,c in state.get('bonds',[]) if valid(i) and valid(j) and isinstance(c,str) and QColor.isValidColorName(c)}
    v.pin_shift={tuple(k):d for k,d in state.get('pins',[]) if all(valid(i) for i in k) and len(d)==2 and all(math.isfinite(t) for t in d)}
    v.clip_depth=max(0,min(100,int(state.get('clip',100))))
    v.smart_h=bool(state.get('carbon_h'))
    v.show_probes=bool(state.get('probes'))
    v.update()
