"""Short, optional release highlight for workbench controls."""

from PySide6.QtCore import QEasingCurve, QRectF, Qt, QVariantAnimation
from PySide6.QtGui import QPainter, QPalette, QPen
from PySide6.QtWidgets import QApplication, QPushButton, QStyle, QToolButton, QWidget


class _ReleaseHighlight(QWidget):
    """Paint inside the button without moving it or intercepting its events."""

    def __init__(self, button):
        super().__init__(button)
        self.setAttribute(Qt.WidgetAttribute.WA_TransparentForMouseEvents)
        self.setFocusPolicy(Qt.FocusPolicy.NoFocus)
        self.hide()
        self.fade = QVariantAnimation(self)
        self.fade.setDuration(160)
        self.fade.setStartValue(1.0)
        self.fade.setEndValue(0.0)
        self.fade.setEasingCurve(QEasingCurve.Type.OutQuad)
        self.fade.valueChanged.connect(lambda _: self.update())
        self.fade.finished.connect(self.hide)
        button.pressed.connect(self.hide)
        button.released.connect(self.flash)

    def flash(self):
        button = self.parentWidget()
        if (not button.isVisible() or not button.isEnabled()
                or not QApplication.instance().property("chemviewClickEffects")
                or not button.style().styleHint(QStyle.StyleHint.SH_Widget_Animate)):
            return
        self.fade.stop()
        self.setGeometry(button.rect())
        self.raise_()
        self.show()
        self.fade.start()

    def paintEvent(self, event):
        button = self.parentWidget()
        color = QApplication.palette().color(QPalette.ColorRole.BrightText if button.property("primary")
                                             else QPalette.ColorRole.Accent)
        opacity = self.fade.currentValue()
        with QPainter(self) as painter:
            painter.setRenderHint(QPainter.RenderHint.Antialiasing)
            color.setAlphaF(.58 * opacity)
            painter.setPen(QPen(color, 1.5))
            color.setAlphaF(.16 * opacity)
            painter.setBrush(color)
            painter.drawRoundedRect(QRectF(self.rect()).adjusted(1, 1, -1, -1), 6, 6)


def enable_button_feedback(container):
    for kind in (QPushButton, QToolButton):
        for button in container.findChildren(kind):
            if button.objectName().startswith(("qt_", "Scroll")):
                continue
            button.setCursor(Qt.CursorShape.PointingHandCursor)
            _ReleaseHighlight(button)
