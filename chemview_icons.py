"""Small scalable workbench icons drawn on a 24-unit grid."""
from PySide6.QtCore import QPointF, QRectF, Qt
from PySide6.QtGui import QColor, QIcon, QPainter, QPalette, QPen, QPixmap, QPolygonF
from PySide6.QtWidgets import QApplication


def _draw_astral(p, name, primary):
    """Celestial tools with a darker outline on gold action buttons."""
    ink = QColor("#202445" if primary else "#d5efff")
    sky = QColor("#6d8fe8" if primary else "#93caff")
    shade = QColor("#404777")
    gold = QColor("#ffe6a1" if primary else "#ffda8a")

    def pen(color, width):
        return QPen(color, width, Qt.PenStyle.SolidLine,
                    Qt.PenCapStyle.RoundCap, Qt.PenJoinStyle.RoundJoin)

    def line(*points, color=ink, width=1.9):
        p.setPen(pen(color, width))
        p.drawPolyline(QPolygonF([QPointF(*point) for point in points]))

    def shape(color, *points, outline=None):
        p.setPen(Qt.PenStyle.NoPen if outline is None else pen(outline, 1.7))
        p.setBrush(color)
        p.drawPolygon(QPolygonF([QPointF(*point) for point in points]))

    def star(x, y, r, color=gold):
        a = r * .35
        shape(color, (x, y-r), (x+a, y-a), (x+r, y), (x+a, y+a),
              (x, y+r), (x-a, y+a), (x-r, y), (x-a, y-a))

    if name == "open":
        shape(sky, (2, 19), (2, 4), (9, 4), (12, 7), (20, 7), (20, 19), outline=ink)
        shape(shade, (2, 20), (5, 10), (22, 10), (19, 20), outline=ink)
        star(12, 15, 4.5)
    elif name == "save":
        shape(shade, (3, 3), (16, 3), (21, 8), (21, 21), (3, 21), outline=ink)
        shape(sky, (7, 3), (15, 3), (15, 9), (7, 9))
        line((12, 5), (12, 7), color=shade)
        line((7, 20), (7, 13), (13, 13), color=ink, width=1.6)
        star(18, 17, 5.7)
    elif name == "curve":
        line((3, 3), (3, 20), (21, 20))
        line((7, 5), (11, 12), (15, 15), (21, 15), color=sky)
        star(8, 6, 3.8)
        star(15, 15, 3.6)
    elif name == "edit":
        shape(sky, (3, 21), (4, 15), (16, 3), (21, 8), (9, 20), outline=ink)
        line((13, 7), (17, 11), color=shade)
        shape(gold, (3, 21), (4, 14), (10, 20))
        star(18, 18, 4.8)
    elif name == "crystal":
        shape(sky, (12, 2), (21, 8), (18, 17), (12, 22), (6, 17), (3, 8), outline=ink)
        shape(gold, (12, 3), (16, 9), (8, 9))
        shape(shade, (8, 9), (12, 21), (16, 9))
        line((4, 8), (12, 10), (20, 8), width=1.5)
    elif name == "reset":
        p.setPen(pen(ink, 2.2))
        p.drawArc(QRectF(3, 3, 18, 18), 205 * 16, 310 * 16)
        shape(sky, (1, 2), (2, 11), (11, 10))
        star(12, 12, 5.7)
    elif name == "screen":
        for x, u in ((3, 5), (21, -5)):
            for y, v in ((3, 5), (21, -5)):
                line((x+u, y), (x, y), (x, y+v), width=2.1)
        star(12, 12, 6)
    elif name == "export":
        line((3, 15), (3, 21), (21, 21), (21, 15), color=sky)
        line((12, 3), (12, 16), width=2.2)
        line((7, 11), (12, 16), (17, 11), width=2.2)
        star(19, 5, 4.4)
    elif name == "appearance":
        shape(sky, (2, 19), (12, 9), (15, 12), (5, 22), outline=ink)
        star(16, 8, 7.7)
        star(6, 5, 3.6, sky)
        star(19, 18, 3.6, ink)
    elif name == "library":
        line((4, 6), (4, 20), color=sky, width=3)
        line((9, 4), (9, 20), width=3)
        line((14, 10), (19, 20), color=sky, width=3)
        star(17, 5, 4.7)
    elif name == "manual":
        shape(shade, (4, 3), (15, 3), (20, 8), (20, 21), (4, 21), outline=ink)
        shape(sky, (14, 3), (14, 9), (20, 9))
        star(10, 11, 4.8)
        line((8, 17), (16, 17))
    elif name == "sites":
        line((5, 17), (12, 6), (19, 17))
        for x in (5, 19):
            shape(sky, (x, 13), (x+4, 17), (x, 21), (x-4, 17), outline=ink)
        star(12, 6, 6)


def workbench_icon(name, primary=False):
    pixmap = QPixmap(72, 72)
    pixmap.fill(Qt.GlobalColor.transparent)
    pixmap.setDevicePixelRatio(3)
    p = QPainter(pixmap)
    p.setRenderHint(QPainter.RenderHint.Antialiasing)
    if QApplication.instance().property("chemviewThemeKey") == "anime":
        _draw_astral(p, name, primary)
        p.end()
        return QIcon(pixmap)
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
    elif name == "appearance":
        path((3, 18), (14, 7), (17, 10), (6, 21), (3, 18))
        path((11, 10), (14, 13))
        for x, y in ((6, 6), (19, 4), (19, 17)):
            path((x-2, y), (x+2, y))
            path((x, y-2), (x, y+2))
    p.end()
    return QIcon(pixmap)
