"""Smooth lighting and display colors for molecular orbital isosurfaces."""

from dataclasses import dataclass, replace
import math
import re

import numpy as np
from PySide6.QtCore import QPoint, QRectF, QSize, Qt, Signal, QSignalBlocker, QTimer
from PySide6.QtGui import QColor, QIcon, QImage, QPainter, QPixmap, QRadialGradient
from PySide6.QtWidgets import (
    QColorDialog, QDialog, QDialogButtonBox, QGridLayout, QHBoxLayout, QLabel, QPushButton,
    QSlider, QVBoxLayout,
)

from chemview_extras import sample_cube
from chemview_i18n import Message, bind_text, display, text_widget


@dataclass(frozen=True)
class OrbitalColors:
    positive: str = "#397cda"
    negative: str = "#e8713c"
    tone: int = 50

    def shades(self):
        colors = np.array([QColor(name).getRgb()[:3] for name in (self.positive, self.negative)], dtype=float)
        offset = (self.tone - 50) / 50
        amount = max(offset, 0) * .60
        return colors * (1 - amount + min(offset, 0) * .65) + 255 * amount

    def to_record(self):
        return [self.positive, self.negative, self.tone]

    def phase_hex(self):
        """Base colors after tone adjustment, before lighting and shading."""
        return {key: rgba_color(rgb).name() for key, rgb in
                zip(("positive", "negative"), np.rint(self.shades()))}

    @classmethod
    def for_job(cls, cfg):
        return cls.from_record(cfg["orbital_colors"]) if "orbital_colors" in cfg else cls()

    @classmethod
    def from_record(cls, entry):
        p, n, tone = entry
        if (not all(isinstance(code, str) and re.fullmatch(r"#[0-9a-fA-F]{6}", code) for code in (p, n))
                or type(tone) is not int or not 0 <= tone <= 100):
            raise ValueError("Invalid orbital colors")
        return cls(p, n, tone)


def surface_mesh(triangles, grid, origin, steps):
    """Get outward vertex normals from the scalar field on the original isosurface."""
    if hasattr(triangles, "vertices") and hasattr(triangles, "phases"):
        vertices, phases = triangles.vertices, triangles.phases
    else:
        vertices = np.asarray([triangle for triangle, _ in triangles])
        phases = np.asarray([sign for _, sign in triangles], dtype=np.int8)
    positions = vertices.reshape(-1, 3)
    xyz_gradients = np.gradient(grid, axis=(2, 1, 0))
    gradients = np.column_stack([
        sample_cube({"origin": origin, "steps": steps, "shape": grid.shape[::-1], "data": [g]}, positions)
        for g in xyz_gradients
    ])
    normals = (gradients @ np.linalg.inv(steps).T).reshape(vertices.shape)
    normals *= -phases[:, None, None]
    normals = np.nan_to_num(normals)
    lengths = np.linalg.norm(normals, axis=2, keepdims=True)
    normals /= np.maximum(lengths, 1e-12)
    faces = np.cross(vertices[:, 1] - vertices[:, 0], vertices[:, 2] - vertices[:, 0])
    # Marching tetrahedra have arbitrary winding. Use the field to orient faces.
    faces *= np.where(np.einsum("ij,ij->i", faces, normals.mean(axis=1)) < 0, -1, 1)[:, None]
    fallback = faces / np.maximum(np.linalg.norm(faces, axis=1, keepdims=True), 1e-12)
    normals = np.where(lengths > 1e-12, normals, fallback[:, None, :])
    return vertices, normals, faces, phases


def shade_vertices(normals, palette, phases):
    light = np.array([-.38, .47, .80])
    light /= np.linalg.norm(light)
    half_angle = light + [0, 0, 1]
    half_angle /= np.linalg.norm(half_angle)
    diffuse = (normals @ light).clip(0, 1)
    specular = (normals @ half_angle).clip(0, 1)**22
    illumination = .34 + .66 * diffuse + .30 * specular
    base = palette.shades()[(phases < 0).astype(int), None, :]
    colors = base * illumination.clip(0, 1)[..., None]
    colors += (255 - base) * (illumination - 1).clip(0, 1)[..., None] * 1.65
    return colors.clip(0, 255).astype(np.float32)


def rgba_color(rgb):
    return QColor(*(int(component) for component in rgb))


def paint_surface(painter, mesh, rotation, center, scale, screen_center, width, height, palette, *, dragging=False):
    vertices, normals, faces, phases = mesh
    # Front-facing facets suffice for a closed isosurface.
    candidates = np.flatnonzero(faces @ rotation[:, 2] > 0)
    if not len(candidates):
        return
    transformed = (vertices[candidates] - center) @ rotation
    xy = transformed[..., :2] * (scale, -scale) + screen_center
    min_xy, max_xy = xy.min(axis=1), xy.max(axis=1)
    on_screen = ((max_xy[:, 0] >= 0) & (max_xy[:, 1] >= 0)
                 & (min_xy[:, 0] <= width) & (min_xy[:, 1] <= height))
    if not on_screen.any():
        return
    ids = candidates[on_screen]
    xy = xy[on_screen]
    z = transformed[on_screen, :, 2]
    colors = shade_vertices(normals[ids] @ rotation, palette, phases[ids])

    # Supersample the outline as one image. Anti-aliasing each triangle would
    # paint its internal edges twice and produce a visible mesh pattern.
    x0, y0 = np.floor(xy.min(axis=(0, 1))).astype(int) - 2
    x1, y1 = np.ceil(xy.max(axis=(0, 1))).astype(int) + 2
    bounds = QRectF(float(x0), float(y0), float(x1 - x0), float(y1 - y0)).intersected(QRectF(0, 0, width, height))
    if bounds.isEmpty():
        return
    transform = painter.deviceTransform()
    factor = max(1.0 if dragging else 2.0, abs(transform.m11()), abs(transform.m22()))
    ww, hh = math.ceil(bounds.width() * factor), math.ceil(bounds.height() * factor)
    xy = (xy - (bounds.x(), bounds.y())) * (ww / bounds.width(), hh / bounds.height())
    painter.save()
    painter.setRenderHint(QPainter.RenderHint.SmoothPixmapTransform)
    xscale, yscale = bounds.width() / ww, bounds.height() / hh
    if max(ww, hh) <= 2048:
        pixels = rasterize(xy, z, colors, ww, hh)
        image = QImage(pixels.data, ww, hh, ww * 4, QImage.Format.Format_ARGB32_Premultiplied)
        painter.drawImage(bounds, image)
    else:
        paint_tiles(painter, bounds, xy, z, colors, ww, hh, xscale, yscale)
    painter.restore()


def paint_tiles(painter, bounds, points, depth, colors, width, height, xscale, yscale):
    lower, upper = points.min(axis=1), points.max(axis=1)
    tile = 2048
    for y in range(0, height, tile):
        hh = min(tile, height - y)
        for x in range(0, width, tile):
            ww = min(tile, width - x)
            visible = ((upper[:, 0] >= x) & (lower[:, 0] < x + ww)
                       & (upper[:, 1] >= y) & (lower[:, 1] < y + hh))
            if not visible.any():
                continue
            pixels = rasterize(points[visible] - (x, y), depth[visible], colors[visible], ww, hh)
            image = QImage(pixels.data, ww, hh, ww * 4, QImage.Format.Format_ARGB32_Premultiplied)
            target = QRectF(bounds.x() + x*xscale, bounds.y() + y*yscale, ww*xscale, hh*yscale)
            painter.drawImage(target, image)


def rasterize(points, depth, colors, width, height):
    """Paint indexed triangles in bounded batches with barycentric shading and a depth buffer."""
    origin = points[:, 0]
    a, b = points[:, 1] - origin, points[:, 2] - origin
    det = a[:, 0] * b[:, 1] - a[:, 1] * b[:, 0]
    lower = np.floor(points.min(axis=1)).astype(int).clip(0, (width - 1, height - 1))
    upper = np.ceil(points.max(axis=1)).astype(int).clip(0, (width - 1, height - 1))
    widths, heights = (upper - lower + 1).T
    counts = np.where(abs(det) > 1e-12, widths * heights, 0)
    offsets = np.r_[0, counts.cumsum()]
    z_buffer = np.full(width * height, -np.inf, dtype=np.float32)
    pixels = np.zeros(width * height, dtype=np.uint32)

    # Bound temporary arrays even for high-resolution PNGs and zoomed surfaces.
    batch = 180_000
    for start in range(0, offsets[-1], batch):
        samples = np.arange(start, min(start + batch, offsets[-1]))
        triangle = np.searchsorted(offsets[1:], samples, side="right")
        row, col = np.divmod(samples - offsets[triangle], widths[triangle])
        x = lower[triangle, 0] + col
        y = lower[triangle, 1] + row
        dx = x + .5 - origin[triangle, 0]
        dy = y + .5 - origin[triangle, 1]
        u = (dx * b[triangle, 1] - dy * b[triangle, 0]) / det[triangle]
        v = (dy * a[triangle, 0] - dx * a[triangle, 1]) / det[triangle]
        w = 1 - u - v
        inside = (u >= -1e-8) & (v >= -1e-8) & (w >= -1e-8)
        triangle = triangle[inside]
        weights = np.column_stack((w[inside], u[inside], v[inside])).astype(np.float32)
        index = y[inside] * width + x[inside]
        z = np.einsum("ij,ij->i", weights, depth[triangle]).astype(np.float32)
        np.maximum.at(z_buffer, index, z)
        front = z == z_buffer[index]
        rgb = np.rint(np.einsum("ij,ijk->ik", weights[front], colors[triangle[front]])).clip(0, 255)
        red, green, blue = rgb.astype(np.uint32).T
        pixels[index[front]] = 0xff000000 | (red << 16) | (green << 8) | blue
    return pixels


# Left to right: positive and negative lobes. Never use these pairs for ESP.
ORBITAL_PALETTES = (
    (Message("经典蓝橙", "Blue / Orange"), OrbitalColors()),
    (Message("红蓝", "Red / Blue"), OrbitalColors("#e62b40", "#244be0")),
    (Message("青绿", "Cyan / Green"), OrbitalColors("#0fbbd8", "#84d538")),
    (Message("靛灰", "Indigo / Silver"), OrbitalColors("#62569e", "#b8c0cf")),
    (Message("青黄", "Cyan / Gold"), OrbitalColors("#00bfcf", "#ffce1e")),
    (Message("紫橙", "Violet / Amber"), OrbitalColors("#8846be", "#ef9224")),
)


def phase_icon(colors, diameter=16):
    """Small shaded samples, drawn at high resolution for high-DPI screens."""
    width = (diameter + 2) * len(colors)
    pixmap = QPixmap(width * 3, (diameter + 2) * 3)
    pixmap.setDevicePixelRatio(3)
    pixmap.fill(Qt.transparent)
    painter = QPainter(pixmap)
    painter.setRenderHint(QPainter.Antialiasing)
    painter.setPen(Qt.NoPen)
    for i, name in enumerate(colors):
        color = QColor(name)
        x = i * (diameter + 2) + 1
        gradient = QRadialGradient(x + .34 * diameter, .33 * diameter, .76 * diameter)
        gradient.setColorAt(0, QColor("#ffffff"))
        gradient.setColorAt(.32, color.lighter(115))
        gradient.setColorAt(.58, color)
        gradient.setColorAt(1, color.darker(165))
        painter.setBrush(gradient)
        painter.drawEllipse(QRectF(x, 1, diameter, diameter))
    painter.end()
    return QIcon(pixmap)


class OrbitalColorButton(QPushButton):
    """One color control for current surfaces and jobs that have no mesh yet."""
    colorsChanged = Signal(object)

    def __init__(self, colors=None, *, compact=False):
        super().__init__()
        self.setAutoDefault(False)
        bind_text(self, "setText", Message("配色…", "Colors…") if compact
                  else Message("轨道配色…", "Orbital Colors…"))
        bind_text(self, "setAccessibleName", Message("轨道配色", "Orbital Colors"))
        self.setIconSize(QSize(32, 16))
        self.set_colors(colors or OrbitalColors())

    def set_colors(self, colors):
        if colors == getattr(self, "colors", None):
            return
        self.colors = colors
        positive, negative = colors.phase_hex().values()
        self.setIcon(phase_icon((positive, negative), 14))
        bind_text(self, "setToolTip", Message("正相位 %s    负相位 %s", "Positive %s    Negative %s")
                  % (positive.upper(), negative.upper()))

    def edit(self, checked=False, *, view=None):
        dialog = OrbitalColorDialog(self.window(), view, colors=self.colors)
        if dialog.exec() == QDialog.Accepted:
            self.set_colors(dialog.colors)
            self.colorsChanged.emit(dialog.colors)
        dialog.deleteLater()


class OrbitalColorDialog(QDialog):
    def __init__(self, parent, view=None, *, colors=None):
        super().__init__(parent)
        self.view = view
        self.original = view.orbital_colors if view is not None else colors or OrbitalColors()
        self.colors = self.original
        bind_text(self, "setWindowTitle", Message("轨道配色", "Orbital Colors"))
        root = QVBoxLayout(self)
        root.setContentsMargins(16, 14, 16, 14)
        root.setSpacing(11)
        head = QHBoxLayout()
        title = text_widget(QLabel, Message("配色预设", "Presets"))
        title.setProperty("role", "heading")
        head.addWidget(title)
        head.addStretch()
        order = text_widget(QLabel, Message("左 · 正相位     右 · 负相位", "Left  +     Right  −"))
        order.setProperty("role", "muted")
        head.addWidget(order)
        root.addLayout(head)
        presets = QGridLayout()
        presets.setSpacing(7)
        self.presets = []
        for i, (caption, palette) in enumerate(ORBITAL_PALETTES):
            button = text_widget(QPushButton, caption)
            button.setAutoDefault(False)
            button.setCheckable(True)
            button.setIcon(phase_icon((palette.positive, palette.negative), 22))
            button.setIconSize(QSize(48, 24))
            button.setMinimumSize(164, 41)
            button.clicked.connect(lambda checked=False, p=palette: self.set_palette(p))
            presets.addWidget(button, i // 2, i % 2)
            self.presets.append(button)
        root.addLayout(presets)
        custom = QGridLayout()
        custom.setHorizontalSpacing(8)
        self.swatches = {}
        for i, (key, label) in enumerate((("positive", Message("正相位  +", "Positive  +")),
                                           ("negative", Message("负相位  −", "Negative  −")))):
            column = i * 2
            custom.addWidget(text_widget(QLabel, label), 0, column)
            button = QPushButton()
            button.setAutoDefault(False)
            button.setIconSize(QSize(22, 22))
            bind_text(button, "setAccessibleName", label)
            bind_text(button, "setToolTip", Message("点击自定义颜色", "Click to choose a custom color"))
            button.clicked.connect(lambda checked=False, name=key: self.choose_color(name))
            self.swatches[key] = button
            custom.addWidget(button, 1, column)
            custom.setColumnStretch(column, 1)
        self.swap = text_widget(QPushButton, Message("互换", "Swap"))
        self.swap.setAutoDefault(False)
        self.swap.clicked.connect(lambda: self.preview(positive=self.colors.negative, negative=self.colors.positive))
        custom.addWidget(self.swap, 1, 1)
        root.addLayout(custom)
        line = QHBoxLayout()
        line.addWidget(text_widget(QLabel, Message("深", "Darker")))
        self.tone = QSlider(Qt.Horizontal)
        self.tone.setRange(0, 100)
        bind_text(self.tone, "setAccessibleName", Message("颜色深浅", "Color Tone"))
        self.tone.valueChanged.connect(lambda value: self.preview(tone=value))
        line.addWidget(self.tone, 1)
        line.addWidget(text_widget(QLabel, Message("浅", "Lighter")))
        root.addLayout(line)
        self.buttons = QDialogButtonBox(QDialogButtonBox.Ok | QDialogButtonBox.Cancel
                                        | QDialogButtonBox.RestoreDefaults)
        self.buttons.accepted.connect(self.accept)
        self.buttons.rejected.connect(self.reject)
        self.buttons.button(QDialogButtonBox.RestoreDefaults).clicked.connect(self.reset_colors)
        self.buttons.button(QDialogButtonBox.Ok).setProperty("primary", True)
        root.addWidget(self.buttons)
        self.redraw = QTimer(self)
        self.redraw.setSingleShot(True)
        self.redraw.timeout.connect(self.apply_preview)
        self.refresh_swatches()
        if view is not None and parent is not None:
            # Keep the orbital visible in the center of the workbench.
            self.adjustSize()
            screen = parent.screen().availableGeometry()
            target = parent.mapToGlobal(QPoint(18, max(40, (parent.height() - self.height()) // 2)))
            self.move(max(screen.left(), min(target.x(), screen.right() - self.width())),
                      max(screen.top(), min(target.y(), screen.bottom() - self.height())))

    def choose_color(self, key):
        # Start from the visible swatch. A typed RGB value is the exact base
        # color, so fold the current tone into the other swatch only once.
        shades = self.colors.phase_hex()
        color = QColorDialog.getColor(QColor(shades[key]), self,
                                      display(Message("轨道相位颜色", "Orbital Phase Color")))
        if color.isValid() and color.name() != shades[key]:
            shades[key] = color.name()
            self.preview(**shades, tone=50)

    def refresh_swatches(self):
        with QSignalBlocker(self.tone):
            self.tone.setValue(self.colors.tone)
        for button, (_, palette) in zip(self.presets, ORBITAL_PALETTES):
            button.setChecked(self.colors == palette)
        for key, code in self.colors.phase_hex().items():
            self.swatches[key].setIcon(phase_icon((code,), 20))
            self.swatches[key].setText(code.upper())

    def preview(self, **kwargs):
        self.colors = replace(self.colors, **kwargs)
        self.refresh_swatches()
        if self.view is not None:
            if "tone" in kwargs and self.tone.isSliderDown():
                self.redraw.start(55)
            else:
                self.apply_preview()

    def apply_preview(self):
        self.redraw.stop()
        if self.view is not None and self.view.orbital_colors != self.colors:
            self.view.orbital_colors = self.colors
            self.view.update()

    def set_palette(self, palette):
        self.preview(positive=palette.positive, negative=palette.negative, tone=palette.tone)

    def reset_colors(self):
        self.set_palette(OrbitalColors())

    def done(self, result):
        if result != QDialog.Accepted:
            self.colors = self.original
        self.apply_preview()
        super().done(result)
