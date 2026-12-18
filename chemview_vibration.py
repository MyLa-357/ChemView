"""Draw the displacement range and participating atoms of a normal mode."""

import math

from PySide6.QtCore import QPointF, Qt
from PySide6.QtGui import QColor, QPen


VIBRATION_SCALE = 0.9
RELATIVE_HIGHLIGHT = 0.25
AMPLITUDE_OPTIONS = (0.5, 1.0, 1.5, 2.0, 3.0, 4.0)


def draw_motion_path(painter, start, end, dark):
    dx, dy = end.x() - start.x(), end.y() - start.y()
    length = math.hypot(dx, dy)
    if length < 5:
        return
    direction = (end - start) / length
    normal = QPointF(-direction.y(), direction.x())
    head = min(9.5, length * 0.2)
    wing = normal * (head * 0.48)
    segments = [(start, end)]
    for tip, inward in ((start, direction), (end, -direction)):
        base = tip + inward * head
        segments.extend(((tip, base + wing), (tip, base - wing)))

    for color, width in (("#202a30" if dark else "#ffffff", 4.0),
                         ("#76f2d6" if dark else "#087e68", 1.9)):
        pen = QPen(QColor(color), width, Qt.PenStyle.SolidLine, Qt.PenCapStyle.RoundCap)
        painter.setPen(pen)
        for a, b in segments:
            painter.drawLine(a, b)


def draw_vibrating_atom(painter, center, radius, strength, dark):
    painter.setBrush(Qt.BrushStyle.NoBrush)
    painter.setPen(QPen(QColor("#202a30" if dark else "#ffffff"), 4.6))
    painter.drawEllipse(center, radius + 4, radius + 4)
    painter.setPen(QPen(QColor("#64e9cf" if dark else "#087e68"), 1.6 + strength * 1.3))
    painter.drawEllipse(center, radius + 4, radius + 4)
