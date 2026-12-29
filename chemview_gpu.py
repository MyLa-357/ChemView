"""Optional large-model interaction viewport with resident GPU vertex buffers."""
import numpy as np
from PySide6.QtWidgets import QDialog,QHBoxLayout,QVBoxLayout,QLabel
from PySide6.QtCore import Qt,QTimer,Signal
from PySide6.QtGui import QQuaternion,QMatrix4x4,QColor,QSurfaceFormat
from PySide6.QtOpenGLWidgets import QOpenGLWidget
from PySide6.QtOpenGL import QOpenGLShader,QOpenGLShaderProgram,QOpenGLBuffer
from chemview_tasks import button,tr

def vertices(v):
    import chemview_app as cv
    atoms=v.current()['atoms']
    visible=v.visible_atom_indices(atoms)
    if not visible:raise ValueError(tr("无可见原子","No visible atoms"))
    ids=set(visible)
    xyz=np.asarray(atoms,dtype=np.float32)[:,1:4]
    xyz-=xyz[visible].mean(axis=0)
    xyz/=max(float(np.linalg.norm(xyz[visible],axis=1).max()),.8)
    colors=np.array([QColor(v.atom_ink.get(i,cv.COLORS.get(a[0],'#a0a9ac'))).getRgbF()[:3] for i,a in enumerate(atoms)],np.float32)
    data=np.column_stack([xyz,colors]).astype(np.float32)
    edges=[i for a,b,_ in v.displayed_bonds() if a in ids and b in ids for i in (a,b)]
    # Camera-facing triangles also work on drivers that cap point sizes.
    stride=np.empty((len(edges)+len(visible)*6,8),np.float32)
    stride[:len(edges),:6]=data[edges]
    stride[:len(edges),6:]=0
    stride[len(edges):,:6]=np.repeat(data[visible],6,axis=0)
    stride[len(edges):,6:]=np.tile([[-1,-1],[1,-1],[1,1],[1,1],[-1,1],[-1,-1]],(len(visible),1))
    return stride,len(edges)

VS="""#version 120
attribute vec3 pos;
attribute vec3 tint;
uniform mat4 view;
attribute vec2 corner;\nuniform vec2 size;
varying vec3 rgb;\nvarying vec2 coord;\nvarying float isAtom;
void main(){
    gl_Position=view*vec4(pos,1.0);
    coord=corner;isAtom=abs(corner.x);
    gl_Position.xy+=corner*size;
    gl_Position.z-=.004*abs(corner.x);
    rgb=tint;
}"""
FS="""#version 120
varying vec3 rgb;\nvarying vec2 coord;\nvarying float isAtom;

void main(){
    if(isAtom<.5){gl_FragColor=vec4(mix(rgb,vec3(.37,.50,.60),.58),1.);return;}
    vec2 q=coord;
    float s=dot(q,q);
    if(s>1.) discard;
    vec3 n=normalize(vec3(q.x,q.y,sqrt(1.-s)));
    float l=max(0.,dot(n,normalize(vec3(-.4,.55,.75))));
    gl_FragColor=vec4(rgb*(.46+.54*l)+.30*pow(l,12.),1.);
}"""

class Canvas(QOpenGLWidget):
    failed=Signal(str)
    def __init__(self,parent,v):
        super().__init__(parent)
        fmt=QSurfaceFormat()
        fmt.setVersion(2,1);fmt.setDepthBufferSize(24)
        self.setFormat(fmt)
        self.array,self.count=vertices(v)
        self.initial=v.rotation
        self.ready=False
        self.reset()
    def reset(self):
        self.q=self.initial
        self.zoom=1.
        self.update()
    def initializeGL(self):
        try:
            self.gl=self.context().functions()
            self.gl.initializeOpenGLFunctions()
            self.prog=QOpenGLShaderProgram(self)
            for k,src in [(QOpenGLShader.Vertex,VS),(QOpenGLShader.Fragment,FS)]:
                if not self.prog.addShaderFromSourceCode(k,src):raise RuntimeError(self.prog.log())
            if not self.prog.link():raise RuntimeError(self.prog.log())
            self.buffer=QOpenGLBuffer(QOpenGLBuffer.VertexBuffer)
            if not self.buffer.create() or not self.buffer.bind():raise RuntimeError("OpenGL buffer unavailable")
            payload=self.array.tobytes()
            self.buffer.allocate(payload,len(payload))
            self.buffer.release()
            self.gl.glEnable(0x0B71)
            self.gl.glEnable(0x8642)
            self.gl.glEnable(0x8861)
            self.gl.glClearColor(.965,.98,.99,1.)
            self.ready=True
        except Exception as exc:self.failed.emit(str(exc))
    def paintGL(self):
        if not self.ready:return
        try:
            gl=self.gl
            gl.glClear(0x4000|0x0100)
            w,h=max(self.width(),1),max(self.height(),1)
            scale=.86*min(w,h)*self.zoom
            mat=QMatrix4x4();mat.scale(scale/w,scale/h,-.8);mat.rotate(self.q)
            self.prog.bind();self.buffer.bind()
            for key,offset,dim in (("pos",0,3),("tint",12,3),("corner",24,2)):
                self.prog.enableAttributeArray(key)
                self.prog.setAttributeBuffer(key,0x1406,offset,dim,32)
            self.prog.setUniformValue(self.prog.uniformLocation("view"),mat)
            diameter=min(70.,max(3.,scale*.36/((len(self.array)-self.count)/6)**.38))
            self.prog.setUniformValue(self.prog.uniformLocation("size"),diameter/w,diameter/h)
            gl.glDrawArrays(1,0,self.count)
            gl.glDrawArrays(4,self.count,len(self.array)-self.count)
            self.buffer.release();self.prog.release()
        except Exception as exc:
            self.ready=False
            self.failed.emit(str(exc))
    def mousePressEvent(self,e):self.last=e.position()
    def mouseMoveEvent(self,e):
        if e.buttons() and hasattr(self,'last'):
            d=e.position()-self.last
            self.q=(QQuaternion.fromEulerAngles(d.y()*.52,d.x()*.52,0)*self.q).normalized()
            self.last=e.position()
            self.update()
    def wheelEvent(self,e):
        self.zoom=max(.1,min(self.zoom*1.15**(e.angleDelta().y()/120),25))
        self.update()

class Preview(QDialog):
    def __init__(self,main):
        super().__init__(main)
        self.setWindowTitle(tr("大结构预览 · OpenGL","Large structure preview · OpenGL"))
        self.resize(1080,720)
        import chemview_app as cv
        self.root=QVBoxLayout(self)
        self.label=QLabel(tr("简化键线与原子 · 拖动旋转，滚轮缩放","Simplified connectivity · Drag to rotate, scroll to zoom"))
        self.root.addWidget(self.label)
        self.v=main.view
        self.canvas=Canvas(self,self.v)
        self.canvas.failed.connect(self.fallback,Qt.QueuedConnection)
        self.root.addWidget(self.canvas,1)
        self.cpu=None
        line=QHBoxLayout();self.root.addLayout(line)
        button(line,'重置','Reset',lambda:self.cpu.reset_camera() if self.cpu else self.canvas.reset())
        line.addStretch()
        button(line,'应用方向','Use orientation',self.apply,True)
        button(line,'关闭','Close',self.close)
        QTimer.singleShot(550,self,self.check)
    def apply(self):
        self.v._set_rotation(self.cpu.rotation if self.cpu else self.canvas.q)
        self.v.cameraChanged.emit();self.v.update();self.accept()
    def check(self):
        if not self.canvas.ready:self.fallback('Context unavailable')
    def fallback(self,why):
        if self.cpu:return
        from chemview_publication import clone_view
        self.canvas.hide()
        self.cpu=clone_view(self.v)
        self.cpu.clear_cube()
        self.root.insertWidget(1,self.cpu,1)
        self.label.setText(tr("当前驱动不支持，已改用 CPU 预览","CPU fallback for this driver"))
        self.label.setToolTip(why)
