"""Smooth lighting and display colors for molecular orbital isosurfaces."""

from dataclasses import dataclass, replace
import math
import re

import numpy as np
from PySide6.QtCore import QRectF, Qt
from PySide6.QtGui import QColor, QIcon, QImage, QPainter, QPixmap
from PySide6.QtWidgets import (
    QColorDialog, QDialog, QDialogButtonBox, QFormLayout, QLabel, QPushButton, QSlider,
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


class OrbitalColorDialog(QDialog):
    def __init__(self, parent, view):
        super().__init__(parent)
        self.view = view
        self.original = view.orbital_colors
        bind_text(self, "setWindowTitle", Message("轨道配色", "Orbital Colors"))
        self.resize(360, 190)
        form = QFormLayout(self)
        self.swatches = {}
        for key, label in (("positive", Message("正相位", "Positive Phase")),
                           ("negative", Message("负相位", "Negative Phase"))):
            button = text_widget(QPushButton, Message("选择颜色…", "Choose Color…"))
            bind_text(button, "setAccessibleName", label + Message("颜色", " color"))
            button.clicked.connect(lambda checked=False, name=key: self.choose_color(name))
            self.swatches[key] = button
            form.addRow(text_widget(QLabel, label), button)
        self.tone = QSlider(Qt.Orientation.Horizontal)
        self.tone.setRange(0, 100)
        self.tone.setValue(self.original.tone)
        self.tone.valueChanged.connect(lambda value: self.preview(tone=value))
        label = Message("颜色深浅", "Color Tone")
        bind_text(self.tone, "setAccessibleName", label)
        bind_text(self.tone, "setToolTip", Message("左边较深，右边较浅", "Darker on the left, lighter on the right"))
        form.addRow(text_widget(QLabel, label), self.tone)
        buttons = QDialogButtonBox(QDialogButtonBox.StandardButton.Ok | QDialogButtonBox.StandardButton.Cancel
                                   | QDialogButtonBox.StandardButton.RestoreDefaults)
        buttons.accepted.connect(self.accept)
        buttons.rejected.connect(self.reject)
        buttons.button(QDialogButtonBox.StandardButton.RestoreDefaults).clicked.connect(self.reset_colors)
        form.addRow(buttons)
        self.refresh_swatches()

    def choose_color(self, key):
        color = QColorDialog.getColor(QColor(getattr(self.view.orbital_colors, key)), self,
                                      display(Message("轨道相位颜色", "Orbital Phase Color")))
        if color.isValid():
            self.preview(**{key: color.name()})

    def refresh_swatches(self):
        for button, rgb in zip(self.swatches.values(), self.view.orbital_colors.shades()):
            swatch = QPixmap(16, 12)
            swatch.fill(rgba_color(np.rint(rgb)))
            button.setIcon(QIcon(swatch))

    def preview(self, **kwargs):
        self.view.orbital_colors = replace(self.view.orbital_colors, **kwargs)
        self.refresh_swatches()
        self.view.update()

    def reset_colors(self):
        defaults = OrbitalColors()
        self.tone.setValue(defaults.tone)
        self.preview(positive=defaults.positive, negative=defaults.negative, tone=defaults.tone)

    def reject(self):
        self.view.orbital_colors = self.original
        self.view.update()
        super().reject()
