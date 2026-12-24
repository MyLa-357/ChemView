"""Color schemes and appearance preferences for the ChemView workbench."""

from dataclasses import dataclass, replace
from pathlib import Path
import re
from string import Template

from PySide6.QtCore import QDir, QIODevice, QRectF, QSaveFile, QSize, QStandardPaths, Qt, Signal
from PySide6.QtGui import QColor, QIcon, QImage, QImageReader, QPainter, QPainterPath, QPalette, QPen, QPixmap
from PySide6.QtWidgets import (
    QButtonGroup, QCheckBox, QColorDialog, QDialog, QDialogButtonBox, QFileDialog,
    QGridLayout, QHBoxLayout, QLabel, QMessageBox, QPushButton, QToolButton, QVBoxLayout, QWidget,
)

from chemview_feedback import enable_button_feedback
from chemview_i18n import Message, bind_text, display, text_widget


PRESETS = {
    "white": (Message("白色", "White"), "#126c84", False),
    "red": (Message("红色", "Red"), "#ab3653", False),
    "black": (Message("黑色", "Black"), "#8e9bab", True),
    "blue": (Message("蓝色", "Blue"), "#245cba", False),
    "cyan": (Message("青色", "Cyan"), "#087f87", False),
}
CUSTOM = Message("自定义", "Custom")
IMAGE = Message("图片皮肤", "Image Skin")
CUSTOM_COLOR = "#754ca2"
SKIN_IMAGE_PROPERTY = "chemviewSkinImage"
THEME_KEY_PROPERTY = "chemviewThemeKey"
STYLESHEET = Template(Path(__file__).with_name("chemview_theme.qss").read_text(encoding="utf-8"))
IMAGE_STYLES = Template("""
QMainWindow#chemviewWindow QMenuBar, QMainWindow#chemviewWindow QToolBar,
QMainWindow#chemviewWindow QStatusBar, QMainWindow#chemviewWindow QFrame#documentBar {
    background: rgba($band_rgb, 210);
}
QMainWindow#chemviewWindow QFrame[workspaceCard="true"] { background: rgba($surface_rgb, 207); }
QMainWindow#chemviewWindow QFrame#structureCard { background: rgba($surface_rgb, 48); }
QMainWindow#chemviewWindow QFrame#editorCard { background: rgba($surface_rgb, 135); }
QMainWindow#chemviewWindow QFrame#editorCard QTextEdit { background: rgba($surface_rgb, 163); }
QMainWindow#chemviewWindow QLabel[sceneCaption="true"] {
    background: rgba($surface_rgb, 223); border-radius: 5px; padding: 3px 6px;
}
QMainWindow#chemviewWindow QWidget#viewportEmpty { background: rgba($viewport_rgb, 148); }
QMainWindow#chemviewWindow QSplitter::handle { background: transparent; }
QMainWindow#chemviewWindow QSplitter::handle:hover { background: $hover; }
""")


def theme_caption(key):
    return Message("计算化学工作台", "COMPUTATIONAL CHEMISTRY")


def toolbar_mark(theme_key):
    return QIcon(str(Path(__file__).with_name("chemview_1024.png"))).pixmap(32, 32)


def image_storage_path():
    directory = QStandardPaths.writableLocation(QStandardPaths.StandardLocation.AppLocalDataLocation)
    if not directory:
        raise OSError(display(Message("无法访问应用数据目录。", "The application data folder is unavailable.")))
    return Path(directory) / "theme-image.png"


def read_skin_image(path):
    reader = QImageReader(str(path))
    reader.setAutoTransform(True)
    size = reader.size()
    bounds = QSize(2560, 2560)
    if size.width() > bounds.width() or size.height() > bounds.height():
        reader.setScaledSize(size.scaled(bounds, Qt.AspectRatioMode.KeepAspectRatio))
    image = reader.read()
    if image.isNull():
        raise OSError(reader.errorString())
    return image.convertToFormat(QImage.Format.Format_ARGB32_Premultiplied)


def store_skin_image(image):
    path = image_storage_path()
    path.parent.mkdir(parents=True, exist_ok=True)
    output = QSaveFile(str(path))
    if not output.open(QIODevice.OpenModeFlag.WriteOnly):
        raise OSError(output.errorString())
    if not image.save(output, "PNG"):
        output.cancelWriting()
        raise OSError(display(Message("无法保存皮肤图片。", "The skin image could not be saved.")))
    if not output.commit():
        raise OSError(output.errorString())


@dataclass(frozen=True)
class ThemePreferences:
    key: str = "white"
    custom_color: str = CUSTOM_COLOR
    custom_dark: bool = False
    image: QImage | None = None
    image_dark: bool = False
    click_effects: bool = True

    @property
    def active_image(self):
        return self.image if self.key == "image" else None

    @classmethod
    def load(cls, settings):
        key = settings.value("ui/theme", "white", type=str)
        color = settings.value("ui/theme_color", CUSTOM_COLOR, type=str)
        dark = settings.value("ui/theme_dark", False, type=bool)
        image_dark = settings.value("ui/theme_image_dark", False, type=bool)
        try:
            path = image_storage_path()
            image = read_skin_image(path) if path.is_file() else None
        except OSError:
            image = None
        valid = key in PRESETS or key == "custom" or (key == "image" and image is not None)
        return cls(key if valid else "white",
                   color if re.fullmatch(r"#[0-9a-fA-F]{6}", color) else CUSTOM_COLOR, dark, image, image_dark,
                   settings.value("ui/click_effects", True, type=bool))

    def save(self, settings, previous=None):
        if self.image is not None and (previous is None or self.image is not previous.image):
            store_skin_image(self.image)
        settings.setValue("ui/theme", self.key)
        settings.setValue("ui/theme_color", self.custom_color)
        settings.setValue("ui/theme_dark", self.custom_dark)
        settings.setValue("ui/theme_image_dark", self.image_dark)
        settings.setValue("ui/click_effects", self.click_effects)
        settings.sync()

    def colors(self, key=None):
        key = self.key if key is None else key
        if key == "image":
            hue, saturation, _, _ = average_color(self.image).getHsvF()
            accent = (QColor.fromHsvF(hue, min(.82, max(.40, saturation)), .70).name()
                      if hue >= 0 and saturation > .15 else "#557896")
            return color_scheme(accent, self.image_dark)
        _, accent, dark = PRESETS.get(key, (CUSTOM, self.custom_color, self.custom_dark))
        colors = color_scheme(accent, dark, neutral=(key == "white"))
        return colors


def mix(base, color, amount):
    return QColor(*(round(a + (b - a) * amount) for a, b in
                    zip(base.getRgb()[:3], color.getRgb()[:3])))


def luminance(color):
    channels = (c / 12.92 if c <= .04045 else ((c + .055) / 1.055) ** 2.4
                for c in (color.redF(), color.greenF(), color.blueF()))
    return sum(weight * value for weight, value in zip((.2126, .7152, .0722), channels))


def contrast(a, b):
    low, high = sorted((luminance(a), luminance(b)))
    return (high + .05) / (low + .05)


def average_color(image):
    if image is None:
        return QColor("#ffffff")
    return image.scaled(1, 1, Qt.AspectRatioMode.IgnoreAspectRatio,
                        Qt.TransformationMode.SmoothTransformation).pixelColor(0, 0)


def paint_cover(painter, rect, image):
    """Draw a centered crop without changing the image's aspect ratio."""
    scale = max(rect.width() / image.width(), rect.height() / image.height())
    if scale <= 0:
        return
    width, height = rect.width() / scale, rect.height() / scale
    source = QRectF((image.width() - width) / 2, (image.height() - height) / 2, width, height)
    painter.setRenderHint(QPainter.RenderHint.SmoothPixmapTransform)
    painter.drawImage(rect, image, source)


def color_scheme(hue, dark, *, neutral=False):
    seed = QColor(hue)
    white, black = QColor("#ffffff"), QColor("#000000")
    surface = QColor("#252830" if dark else "#ffffff")
    text = QColor("#eff2f6" if dark else "#212d40")
    accent = next(color for amount in (0, .2, .4, .65, 1)
                  if contrast(color := mix(seed, text, amount), surface) >= 3)
    on_accent = max((white, black), key=lambda ink: contrast(ink, accent))
    tint = QColor("#7595ae") if neutral else accent

    def blend(amount):
        return mix(surface, tint, amount)

    return {
        "surface": surface,
        "window": mix(QColor("#181b21"), tint, .05) if dark else blend(.115 if neutral else .10),
        "text": text,
        "muted": mix(text, surface, .30),
        "disabled": mix(text, surface, .47),
        "band": blend(.18 if dark else .13),
        "alt": blend(.06),
        "soft": blend(.095),
        "border": blend(.26 if dark else .22),
        "control_border": blend(.44 if dark else .32),
        "hover": blend(.23 if dark else .12),
        "selected": mix(surface, accent, .26 if dark else .15),
        "pressed": mix(surface, accent, .36 if dark else .24),
        "accent": accent,
        "accent_hover": mix(accent, white if on_accent == black else black, .13),
        "accent_pressed": mix(accent, white if on_accent == black else black, .27),
        "on_accent": on_accent,
        "viewport": QColor("#303844") if dark else blend(.052),
    }


def apply_theme(app, preferences=ThemePreferences()):
    # Once QSS is installed Qt wraps Fusion in an unnamed proxy. Replacing the
    # style again during a button event can invalidate the active proxy.
    if app.property(THEME_KEY_PROPERTY) is None:
        QDir.setSearchPaths("chemview", [str(Path(__file__).resolve().parent)])
        if app.style().objectName().lower() != "fusion":
            app.setStyle("Fusion")
    colors = preferences.colors()
    palette = QPalette(app.style().standardPalette())
    roles = QPalette.ColorRole
    for role, name in (
        (roles.Window, "window"), (roles.WindowText, "text"), (roles.Text, "text"),
        (roles.Base, "surface"), (roles.AlternateBase, "alt"), (roles.Button, "soft"),
        (roles.ButtonText, "text"), (roles.PlaceholderText, "muted"),
        (roles.Highlight, "selected"), (roles.HighlightedText, "text"),
        (roles.Accent, "accent"), (roles.Link, "accent"), (roles.LinkVisited, "accent"),
        (roles.ToolTipBase, "surface"), (roles.ToolTipText, "text"),
        (roles.Light, "hover"), (roles.Midlight, "border"), (roles.Mid, "control_border"),
        (roles.Dark, "border"), (roles.Shadow, "border"), (roles.BrightText, "on_accent"),
    ):
        palette.setColor(role, colors[name])
    for role in (roles.WindowText, roles.Text, roles.ButtonText):
        palette.setColor(QPalette.ColorGroup.Disabled, role, colors["disabled"])
    app.setPalette(palette)
    app.setProperty(THEME_KEY_PROPERTY, preferences.key)
    app.setProperty("chemviewClickEffects", preferences.click_effects)
    app.setProperty("chemviewViewport", colors["viewport"])
    image = preferences.active_image
    app.setProperty(SKIN_IMAGE_PROPERTY, image)
    css = {name: color.name() for name, color in colors.items()}
    stylesheet = STYLESHEET.substitute(css)
    if image is not None:
        rgb = {name + "_rgb": ", ".join(map(str, colors[name].getRgb()[:3]))
               for name in ("surface", "band", "viewport")}
        stylesheet += IMAGE_STYLES.substitute(css | rgb)
    app.setStyleSheet(stylesheet)


def status_color(widget, success=False):
    dark = widget.palette().color(QPalette.ColorRole.Base).lightnessF() < .5
    if success:
        return "#8fe6aa" if dark else "#16803b"
    return "#ff9da8" if dark else "#a52632"


def preview_icon(colors):
    """A small preview of the workbench with the selected palette."""
    pixmap = QPixmap(288, 156)
    pixmap.setDevicePixelRatio(2)
    pixmap.fill(Qt.GlobalColor.transparent)
    painter = QPainter(pixmap)
    painter.setRenderHint(QPainter.RenderHint.Antialiasing)
    painter.setPen(Qt.PenStyle.NoPen)

    def rect(name, x, y, width, height, radius):
        painter.setBrush(colors[name])
        painter.drawRoundedRect(QRectF(x, y, width, height), radius, radius)

    rect("window", 0, 0, 144, 78, 7)
    rect("band", 1, 1, 142, 18, 6)
    rect("accent", 9, 7, 32, 6, 3)
    rect("control_border", 48, 8, 18, 4, 2)
    rect("surface", 7, 25, 48, 46, 4)
    rect("accent", 14, 32, 20, 3, 1.5)
    for y in (42, 49, 56, 63):
        rect("border", 14, y, 33, 3, 1.5)
    rect("viewport", 61, 25, 76, 46, 4)
    painter.setBrush(colors["accent"])
    painter.drawEllipse(QRectF(93, 39, 14, 14))
    painter.setBrush(colors["control_border"])
    painter.drawEllipse(QRectF(83, 51, 10, 10))
    painter.drawEllipse(QRectF(107, 51, 10, 10))
    painter.end()
    return QIcon(pixmap)


def image_icon(image):
    pixmap = QPixmap(288, 156)
    pixmap.setDevicePixelRatio(2)
    pixmap.fill(Qt.GlobalColor.transparent)
    painter = QPainter(pixmap)
    frame = QRectF(0, 0, 144, 78)
    clip = QPainterPath()
    clip.addRoundedRect(frame, 7, 7)
    painter.setRenderHint(QPainter.RenderHint.Antialiasing)
    painter.setClipPath(clip)
    paint_cover(painter, frame, image)
    painter.end()
    return QIcon(pixmap)


class ThemeDialog(QDialog):
    preview_changed = Signal(object)

    def __init__(self, parent, preferences):
        super().__init__(parent)
        self.preferences = preferences
        bind_text(self, "setWindowTitle", Message("换肤", "Appearance"))
        layout = QVBoxLayout(self)
        layout.setContentsMargins(18, 18, 18, 16)
        layout.setSpacing(12)
        heading = text_widget(QLabel, Message("选择皮肤", "Choose a theme"))
        heading.setProperty("role", "heading")
        layout.addWidget(heading)
        cards = QGridLayout()
        cards.setSpacing(8)
        self.group = QButtonGroup(self)
        self.cards = {}
        choices = [(key, values[0]) for key, values in PRESETS.items()]
        choices += [("custom", CUSTOM), ("image", IMAGE)]
        for index, (key, label) in enumerate(choices):
            button = text_widget(QToolButton, label)
            button.setProperty("themeCard", True)
            button.setToolButtonStyle(Qt.ToolButtonStyle.ToolButtonTextUnderIcon)
            button.setFocusPolicy(Qt.FocusPolicy.StrongFocus)
            button.setIconSize(QSize(144, 78))
            button.setCheckable(True)
            button.setChecked(preferences.key == key)
            art = None
            if key == "image":
                art = preferences.image
            button.setIcon(image_icon(art) if art is not None and not art.isNull()
                           else preview_icon(preferences.colors(key)))
            bind_text(button, "setAccessibleName", label)
            button.clicked.connect(lambda checked, name=key: self.update_preview(key=name))
            self.group.addButton(button)
            self.cards[key] = button
            cards.addWidget(button, index // 4, index % 4)
        layout.addLayout(cards)
        self.group.checkedButton().setFocus()

        self.custom_controls = QWidget()
        custom_layout = QHBoxLayout(self.custom_controls)
        custom_layout.setContentsMargins(0, 0, 0, 0)
        self.choose_btn = text_widget(QPushButton, Message("选择颜色…", "Choose Color…"))
        self.choose_btn.clicked.connect(self.choose_color)
        self.dark = text_widget(QCheckBox, Message("深色底", "Dark Background"))
        self.dark.setChecked(preferences.custom_dark)
        self.dark.toggled.connect(lambda checked: self.update_preview(custom_dark=checked))
        custom_layout.addWidget(self.choose_btn)
        custom_layout.addStretch()
        custom_layout.addWidget(self.dark)
        self.custom_controls.setVisible(preferences.key == "custom")
        layout.addWidget(self.custom_controls)

        self.image_controls = QWidget()
        image_layout = QHBoxLayout(self.image_controls)
        image_layout.setContentsMargins(0, 0, 0, 0)
        self.image_btn = text_widget(QPushButton, Message("选择本地图片…", "Choose Local Image…"))
        self.image_btn.clicked.connect(self.choose_image)
        self.image_dark = text_widget(QCheckBox, Message("深色底", "Dark Background"))
        self.image_dark.setChecked(preferences.image_dark)
        self.image_dark.toggled.connect(lambda checked: self.update_preview(image_dark=checked))
        image_layout.addWidget(self.image_btn)
        image_layout.addStretch()
        image_layout.addWidget(self.image_dark)
        self.image_controls.setVisible(preferences.key == "image")
        layout.addWidget(self.image_controls)

        buttons = QDialogButtonBox(QDialogButtonBox.StandardButton.Ok | QDialogButtonBox.StandardButton.Cancel)
        self.apply_button = buttons.button(QDialogButtonBox.StandardButton.Ok)
        bind_text(self.apply_button, "setText", Message("应用", "Apply"))
        self.apply_button.setProperty("primary", True)
        buttons.accepted.connect(self.accept)
        buttons.rejected.connect(self.reject)
        bind_text(buttons.button(QDialogButtonBox.StandardButton.Cancel), "setText", Message("取消", "Cancel"))
        self.click_effects = text_widget(QCheckBox, Message("按钮点击动效", "Button click effects"))
        self.click_effects.setChecked(preferences.click_effects)
        self.click_effects.toggled.connect(lambda checked: self.update_preview(click_effects=checked))
        footer = QHBoxLayout()
        footer.addWidget(self.click_effects)
        footer.addStretch()
        footer.addWidget(buttons)
        layout.addLayout(footer)
        enable_button_feedback(self)

    def choose_color(self):
        color = QColorDialog.getColor(QColor(self.preferences.custom_color), self,
                                      display(Message("自定义皮肤颜色", "Custom Theme Color")))
        if color.isValid():
            self.update_preview(custom_color=color.name())

    def choose_image(self):
        path, _ = QFileDialog.getOpenFileName(
            self, display(Message("选择皮肤图片", "Choose Skin Image")), "",
            display(Message("图片 (*.png *.jpg *.jpeg *.bmp *.webp)",
                            "Images (*.png *.jpg *.jpeg *.bmp *.webp)")))
        if not path:
            return
        try:
            image = read_skin_image(path)
        except OSError as exc:
            QMessageBox.warning(self, display(IMAGE), display(Message(
                "无法打开图片。\n%s", "The image could not be opened.\n%s")) % exc)
            return
        self.cards["image"].setIcon(image_icon(image))
        dark = luminance(average_color(image)) < .32
        self.image_dark.blockSignals(True)
        self.image_dark.setChecked(dark)
        self.image_dark.blockSignals(False)
        self.update_preview(image=image, image_dark=dark)

    def update_preview(self, **changes):
        self.preferences = replace(self.preferences, **changes)
        self.custom_controls.setVisible(self.preferences.key == "custom")
        image_selected = self.preferences.key == "image"
        self.image_controls.setVisible(image_selected)
        if self.preferences.key == "custom":
            self.cards["custom"].setIcon(preview_icon(self.preferences.colors("custom")))
        ready = not image_selected or self.preferences.image is not None
        self.apply_button.setEnabled(ready)
        if ready:
            self.preview_changed.emit(self.preferences)
