"""Small scalable line icons for the workbench, tinted to the active palette."""
from PySide6.QtCore import Qt, QRectF
from PySide6.QtGui import QIcon, QPainter, QPixmap, QPen, QPalette
from PySide6.QtWidgets import QApplication


def workbench_icon(name, primary=False):
    pixmap = QPixmap(72, 72)
    pixmap.fill(Qt.GlobalColor.transparent)
    pixmap.setDevicePixelRatio(3)
    p = QPainter(pixmap)
    p.setRenderHint(QPainter.RenderHint.Antialiasing)
    role = QPalette.ColorRole.BrightText if primary else QPalette.ColorRole.Accent
    color = QApplication.palette().color(role)
    p.setPen(QPen(color, 1.85, Qt.PenStyle.SolidLine, Qt.PenCapStyle.RoundCap, Qt.PenJoinStyle.RoundJoin))

    def path(*points):
        for a, b in zip(points, points[1:]):
            p.drawLine(*a, *b)

    if name == "library":
        for x in (4, 8, 12):
            path((x, 5), (x, 19))
        path((16, 5), (20, 19))
    elif name == "manual":
        path((4, 4), (15, 4), (20, 9), (20, 21), (4, 21), (4, 4))
        path((15, 4), (15, 9), (20, 9))
        path((8, 12), (15, 12))
        path((8, 16), (13, 16))
    elif name == "sites":
        path((6, 15), (12, 9), (18, 15))
        for x, y in ((5, 17), (12, 6), (19, 17)):
            p.drawEllipse(QRectF(x-3, y-3, 6, 6))
    elif name == "open":
        path((3, 19), (3, 5), (10, 5), (12, 8), (20, 8), (20, 11))
        path((3, 19), (6, 11), (22, 11), (19, 19), (3, 19))
    elif name == "save":
        path((4, 4), (16, 4), (20, 8), (20, 20), (4, 20), (4, 4))
        path((8, 4), (8, 9), (15, 9), (15, 4))
        path((8, 20), (8, 14), (16, 14), (16, 20))
    elif name == "curve":
        path((4, 4), (4, 20), (21, 20))
        path((7, 5), (10, 12), (14, 15), (20, 16))
    elif name == "edit":
        path((4, 20), (5, 15), (17, 3), (21, 7), (9, 19), (4, 20))
        path((14, 6), (18, 10))
        path((14, 20), (21, 20))
    elif name == "crystal":
        path((12, 2), (21, 7), (21, 17), (12, 22), (3, 17), (3, 7), (12, 2))
        path((3, 7), (12, 12), (21, 7))
        path((12, 12), (12, 22))
    elif name == "reset":
        p.drawArc(QRectF(4, 4, 16, 16), 205 * 16, 310 * 16)
        path((3, 4), (4, 10), (10, 9))
    elif name == "screen":
        for x, u in ((4, 5), (20, -5)):
            for y, v in ((4, 5), (20, -5)):
                path((x + u, y), (x, y), (x, y + v))
    elif name == "export":
        path((3, 15), (3, 20), (21, 20), (21, 15))
        path((12, 3), (12, 15))
        path((7, 10), (12, 15), (17, 10))
    p.end()
    return QIcon(pixmap)
