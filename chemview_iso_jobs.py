"""Coalesce interactive isovalues and prepare the matching surface off the GUI thread."""
from dataclasses import dataclass
from threading import Event

import numpy as np
from PySide6.QtCore import QObject, QPointF, QRunnable, QThreadPool, QTimer, Qt, Signal, Slot
from PySide6.QtGui import QColor, QImage, QPainter
from chemview_orbital_surface import paint_surface


# Same cell order, six tetrahedra and diagonal choices as marching_triangles.
_CORNERS = np.array([(0,0,0),(1,0,0),(1,1,0),(0,1,0),
                     (0,0,1),(1,0,1),(1,1,1),(0,1,1)])
_TETS = np.array([(0,5,1,6),(0,1,2,6),(0,2,3,6),
                  (0,3,7,6),(0,7,4,6),(0,4,5,6)])


def _lookup():
    edges = np.zeros((16, 2, 3, 2), dtype=np.intp)
    counts = np.zeros(16, dtype=np.intp)
    for code in range(1, 15):
        above = [i for i in range(4) if code & (1 << i)]
        below = [i for i in range(4) if i not in above]
        if len(above) == 2:
            a, b = above
            c, d = below
            edges[code] = [[(a,c),(a,d),(b,d)], [(a,c),(b,d),(b,c)]]
            counts[code] = 2
        else:
            edges[code, 0] = [(a,b) for a in above for b in below]
            counts[code] = 1
    return edges, counts


_EDGES, _COUNTS = _lookup()


class Triangles:
    def __init__(self, vertices, phases):
        self.vertices = vertices
        self.phases = phases

    def __len__(self):
        return len(self.phases)

    def __iter__(self):
        return zip(self.vertices, self.phases)


def extract(grid, origin, steps, level, positive, negative):
    """Vectorized interpolation of crossing cells on the existing display grid."""
    parts, phases = [], []
    nz, ny, nx = grid.shape
    offsets = _CORNERS @ steps
    for sign, enabled in ((1, positive), (-1, negative)):
        if not enabled or level <= 0 or min(grid.shape) < 2:
            continue
        field = grid if sign > 0 else -grid
        corners = [field[z:nz-1+z,y:ny-1+y,x:nx-1+x] for x,y,z in _CORNERS]
        crossing = (np.minimum.reduce(corners) < level) & (np.maximum.reduce(corners) >= level)
        cells = np.argwhere(crossing)
        produced = 0
        for start in range(0, len(cells), 2048):
            chunk = cells[start:start+2048]
            z, y, x = chunk.T
            samples = np.column_stack([corner[z,y,x] for corner in corners]).astype(float, copy=False)
            codes = (samples[:,_TETS] >= level) @ np.array([1,2,4,8])
            cell, tet = np.nonzero(_COUNTS[codes])
            code = codes[cell, tet]
            end = _COUNTS[code].cumsum()
            # Keep the existing per-sign face limit, including both faces of a split.
            n = min(len(code), int(end.searchsorted(80000-produced)) + 1)
            owners = np.repeat(np.arange(n), _COUNTS[code[:n]])
            if not len(owners):
                continue
            second = (np.arange(len(owners)) + _COUNTS[code[owners]] - end[owners])
            edges = _EDGES[code[owners], second]
            t = tet[owners, None]
            i = cell[owners, None]
            a, b = _TETS[t, edges[:,:,0]], _TETS[t, edges[:,:,1]]
            va, vb = samples[i,a], samples[i,b]
            fractions = ((level-va)/(vb-va))[:,:,None]
            bases = origin + chunk[:,::-1] @ steps
            parts.append(bases[i]+offsets[a]+fractions*(offsets[b]-offsets[a]))
            phases.append(np.full(len(owners), sign, dtype=np.int8))
            produced += len(owners)
            if produced >= 80000:
                break
    if not parts:
        return Triangles(np.empty((0,3,3)), np.empty(0, dtype=np.int8))
    return Triangles(np.concatenate(parts), np.concatenate(phases))


@dataclass(frozen=True)
class Camera:
    rotation: tuple
    center: tuple
    scale: float
    screen_center: tuple
    width: int
    height: int
    dpr: float
    palette: object
    esp_field: bool
    dragging: bool


def draw_surface(painter, surface, camera):
    _, triangles, mesh, normals, values, bound = surface
    rotation = np.asarray(camera.rotation).reshape(3,3)
    if mesh is not None:
        paint_surface(painter, mesh, rotation, camera.center, camera.scale, camera.screen_center,
                      camera.width, camera.height, camera.palette, dragging=camera.dragging)
        return
    if not triangles:
        return
    projected = (triangles.vertices - camera.center) @ rotation
    xy = projected[:,:,:2] * (camera.scale, -camera.scale) + camera.screen_center
    depths = projected[:,:,2].mean(axis=1)
    order = np.argsort(-depths if values is None else depths, kind="stable")
    shading = .67 + .33*np.abs(np.asarray(normals) @ rotation[:,2])
    if values is not None:
        finite = np.isfinite(values)
        amount = np.where(finite, np.abs(values)/(bound or 1.), 0.)[:,None]
        endpoint = np.where((values>0)[:,None], (48,108,223), (221,60,59))
        base = np.where(finite[:,None], np.rint(245 + amount*(endpoint-245)), (145,150,160))
        alpha = np.where(finite,172,140)
    else:
        negative = (217,64,68) if camera.esp_field else (255,138,61)
        base = np.where((triangles.phases>0)[:,None], (79,156,249), negative)
        alpha = np.full(len(order),120)
    rgba = np.column_stack((np.rint(base*shading[:,None]),alpha)).astype(int).tolist()
    painter.setPen(Qt.PenStyle.NoPen)
    for i in order:
        painter.setBrush(QColor(*rgba[i]))
        painter.drawPolygon([QPointF(x,y) for x,y in xy[i]])


def raster(surface, camera):
    image = QImage(round(camera.width*camera.dpr), round(camera.height*camera.dpr),
                   QImage.Format.Format_ARGB32_Premultiplied)
    if image.isNull():
        raise MemoryError("Could not allocate surface image")
    image.setDevicePixelRatio(camera.dpr)
    image.fill(Qt.GlobalColor.transparent)
    painter = QPainter(image)
    try:
        painter.setRenderHint(QPainter.RenderHint.Antialiasing)
        draw_surface(painter, surface, camera)
    finally:
        painter.end()
    return image


class Reply(QObject):
    ready = Signal(object)


class Build(QRunnable):
    """Only immutable view snapshots and array references enter the worker."""
    def __init__(self, build, args, camera, cancel, reply):
        super().__init__()
        self.build, self.args, self.camera = build, args, camera
        self.cancel, self.reply = cancel, reply

    def run(self):
        surface = image = error = None
        try:
            if not self.cancel.is_set():
                surface = self.build(*self.args)
            if self.camera and not self.cancel.is_set():
                image = raster(surface, self.camera)
        except Exception as exc:
            error = str(exc) or type(exc).__name__
        self.reply.ready.emit((self.cancel, self.camera, surface, image, error))


class SurfaceUpdates(QObject):
    """One active build and a replaceable request per view, never a slider backlog."""
    def __init__(self, view, build):
        super().__init__(view)
        self.view = view
        self.build = build
        self.active = self.pending = self.camera = self.cache = self.error = None
        self.timer = QTimer(self)
        self.timer.setSingleShot(True)
        self.timer.timeout.connect(self.launch)
        self.reply = Reply()
        self.reply.ready.connect(self.complete, Qt.ConnectionType.QueuedConnection)

    def cancel(self):
        if self.active:
            self.active.set()
        self.timer.stop()
        self.pending = self.error = None

    def reset(self):
        self.cancel()
        self.camera = self.cache = None

    def request(self, args, key):
        self.cancel()
        if key is None or self.view._iso_key == key and self.view.iso_triangles is not None:
            self.view.update()
            return
        self.pending = args
        self.timer.start(95)

    def flush(self):
        if self.pending:
            self.timer.stop()
            self.launch()

    def launch(self):
        if self.active is not None or self.pending is None:
            return
        self.active = Event()
        self.view.update()
        QThreadPool.globalInstance().start(Build(self.build, self.pending, self.camera, self.active, self.reply))

    @Slot(object)
    def complete(self, result):
        token, camera, surface, image, error = result
        self.active = None
        if not token.is_set() and self.pending is not None:
            self.pending = None
            self.error = error
            if not error:
                self.view.set_surface(surface)
                self.cache = (camera, image) if image is not None else None
            self.view.update()
        elif not self.timer.isActive():
            self.launch()

    def paint(self, painter, surface, camera):
        self.camera = camera
        if self.cache and self.cache[0] == camera:
            painter.drawImage(QPointF(0,0), self.cache[1])
        elif camera.dragging:
            draw_surface(painter, surface, camera)
        else:
            image = raster(surface, camera)
            self.cache = (camera, image)
            painter.drawImage(QPointF(0,0), image)
