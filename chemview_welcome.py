"""Welcome artwork lives entirely outside the scientific rendering path."""
from PySide6.QtCore import QPointF, QRectF, Qt
from PySide6.QtGui import QColor, QPainter, QPainterPath, QPalette, QPen, QRadialGradient
from PySide6.QtWidgets import QApplication, QHBoxLayout, QVBoxLayout, QWidget

from chemview_theme import SKIN_IMAGE_PROPERTY, mix


class WelcomePane(QWidget):
    def __init__(self):
        super().__init__()
        self.setObjectName("viewportEmpty")
        self.setAttribute(Qt.WidgetAttribute.WA_StyledBackground)
        self.row = QHBoxLayout(self)
        self.row.setContentsMargins(18, 18, 18, 18)
        self.row.setSpacing(0)
        self.intro = QVBoxLayout()
        self.intro.setSpacing(12)
        self.row.addStretch(1)
        self.row.addLayout(self.intro, 6)
        self.row.addStretch(7)

    def resizeEvent(self, event):
        super().resizeEvent(event)
        # Keep the actions usable in the narrow pane beside calculation results.
        self.row.setStretch(0, int(self.width() >= 1000))
        self.row.setStretch(2, 7 if self.width() >= 780 else 0)

    def paintEvent(self, event):
        app = QApplication.instance()
        if app.property(SKIN_IMAGE_PROPERTY) is not None:
            return
        rect = QRectF(self.rect())
        with QPainter(self) as painter:
            painter.setRenderHint(QPainter.RenderHint.Antialiasing)
            clip = QPainterPath()
            clip.addRoundedRect(rect, 10, 10)
            painter.setClipPath(clip)
            if rect.width() >= 780:
                self.paint_molecule(painter, rect)

    def paint_molecule(self, painter, rect):
        """A decorative water model with theme-tinted orbit lines."""
        accent = self.palette().color(QPalette.ColorRole.Accent)
        base = QApplication.instance().property("chemviewViewport")
        painter.translate(.735 * rect.width(), .50 * rect.height())
        scale = min(rect.width() / 1260, rect.height() / 600)
        painter.scale(scale, scale)
        glow = QRadialGradient(0, 0, 370)
        glow.setColorAt(0, mix(base, accent, .18))
        glow.setColorAt(1, base)
        painter.fillRect(QRectF(-370, -370, 740, 740), glow)
        painter.setPen(QPen(mix(base, accent, .22), 1.35))
        for angle, width, height in ((-28, 284, 154), (39, 259, 147), (0, 198, 198)):
            painter.save()
            painter.rotate(angle)
            painter.drawEllipse(QPointF(), width, height)
            painter.setPen(Qt.PenStyle.NoPen)
            painter.setBrush(mix(base, accent, .60))
            for sign in (-1, 1):
                painter.drawEllipse(QPointF(sign * width, 0), 5, 5)
            painter.restore()

        def sphere(center, radius, color):
            light = QRadialGradient(center, radius, center + QPointF(-.36 * radius, -.45 * radius))
            light.setColorAt(0, mix(color, QColor("white"), .85))
            light.setColorAt(.34, color.lighter(114))
            light.setColorAt(.82, color.darker(132))
            light.setColorAt(1, color.darker(110))
            painter.setPen(Qt.PenStyle.NoPen)
            painter.setBrush(light)
            painter.drawEllipse(center, radius, radius)

        painter.rotate(-14)
        oxygen = QPointF(0, -52)
        ends = (QPointF(-137, 54), QPointF(137, 54))
        for end in ends:
            painter.setPen(QPen(mix(QColor("#849cb6"), accent, .23), 18))
            painter.drawLine(oxygen, end)
            painter.setPen(QPen(QColor("#bfd7ea"), 6))
            painter.drawLine(oxygen, end)
        sphere(oxygen, 80, QColor("#db4059"))
        for end in ends:
            sphere(end, 49, QColor("#deedf6"))
