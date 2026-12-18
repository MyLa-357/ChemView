#!/usr/bin/env python3
"""ChemView 的解析与绘图扩展：轨道能级、光谱、SCF 收敛、cube 等值面。"""
import math
import os
import re
from itertools import pairwise
from pathlib import Path

import numpy as np
from chemview_i18n import (
    Message, add_item, display, in_english,
)

from PySide6.QtCore import QPointF, QRectF, QSize, Signal, Qt
from PySide6.QtGui import (
    QColor, QFont, QFontDatabase, QFontMetrics, QImage, QPageSize, QPainter, QPainterPath,
    QPdfWriter, QPen, QTextCharFormat, QTextLayout,
)
from PySide6.QtSvg import QSvgGenerator
from PySide6.QtWidgets import QApplication, QComboBox, QHeaderView, QRubberBand, QStyle, QStyleOptionHeader, QWidget

# 全局界面字体（由「字体」菜单统一修改）
# 字号层级（以 UI_FONT_SIZE 为基准 B）：
#   B-2 图表细注 / B-1 图表刻度 / B 正文·表格·控件 / B+1 编辑器 / B+2 强调数值
CHINESE_UI_FONT_FAMILY = 'Source Han Serif CN'
CHINESE_UI_FONT_FILE = 'SourceHanSerifCN-Regular.otf'
ENGLISH_UI_FONT_FAMILY = 'Times New Roman'
DEFAULT_UI_FONT_SIZE = 10
UI_FONT_FAMILY = CHINESE_UI_FONT_FAMILY
UI_FONT_SIZE = DEFAULT_UI_FONT_SIZE


def load_bundled_chinese_font():
    """Register the bundled font with Qt for this process only."""
    QFontDatabase.addApplicationFont(str(Path(__file__).with_name(CHINESE_UI_FONT_FILE)))


def default_ui_font_family():
    return ENGLISH_UI_FONT_FAMILY if in_english() else CHINESE_UI_FONT_FAMILY


def font_size(delta=0, minimum=8):
    """相对当前基准字号的协调字号；delta 为相对偏移。"""
    return max(minimum, UI_FONT_SIZE + delta)


def ui_font(size=None, bold=False):
    """按当前全局设置构造字体；size 为绝对字号，None 表示基准字号。"""
    f = QFont(UI_FONT_FAMILY, UI_FONT_SIZE if size is None else size)
    families = (UI_FONT_FAMILY, CHINESE_UI_FONT_FAMILY, ENGLISH_UI_FONT_FAMILY)
    f.setFamilies(list(dict.fromkeys(families)))
    f.setBold(bold)
    return f


def ui_font_rel(delta=0, bold=False, minimum=8):
    """按相对基准字号的偏移构造字体，保证菜单调字体时全区同步。"""
    return ui_font(font_size(delta, minimum), bold)


def set_ui_font(family, size):
    global UI_FONT_FAMILY, UI_FONT_SIZE
    UI_FONT_FAMILY = family
    UI_FONT_SIZE = int(size)


NUM = r"[-+]?\d*\.?\d+(?:[DdEe][-+]?\d+)?"
BOHR_TO_ANG = 0.529177210903
# Hartree factors from the CODATA energy equivalents, with 1 kcal = 4.184 kJ.
ENERGY_FACTORS = {"kcal/mol": 627.5094740631, "kJ/mol": 627.5094740631 * 4.184,
                  "eV": 27.211386245981, "A.U.": 1.0}
DELTA_VARIABLE = re.compile(r"[Δ∆]\s*([EG])")
Z_TO_SYMBOL = {1: 'H', 5: 'B', 6: 'C', 7: 'N', 8: 'O', 9: 'F', 14: 'Si',
               15: 'P', 16: 'S', 17: 'Cl', 21: 'Sc', 35: 'Br', 39: 'Y',
               53: 'I', 57: 'La', 71: 'Lu'}

OCC_A_RE = re.compile(r"Alpha\s+occ\.\s+eigenvalues\s*--\s*(.*)", re.I)
VIRT_A_RE = re.compile(r"Alpha\s+virt\.\s+eigenvalues\s*--\s*(.*)", re.I)
OCC_B_RE = re.compile(r"Beta\s+occ\.\s+eigenvalues\s*--\s*(.*)", re.I)
VIRT_B_RE = re.compile(r"Beta\s+virt\.\s+eigenvalues\s*--\s*(.*)", re.I)
SCF_E_RE = re.compile(r"^\s*E=\s*(" + NUM + r")\s+Delta-E=")
EXCITED_RE = re.compile(
    r"Excited State\s+(\d+):\s*(\S+)\s+(" + NUM + r")\s+eV\s+(" + NUM +
    r")\s+nm\s+f=(" + NUM + r")", re.I)
DIPOLE_RE = re.compile(
    r"Dipole moment[^\n]*\n\s*X=\s*(" + NUM + r")\s+Y=\s*(" + NUM +
    r")\s+Z=\s*(" + NUM + r")\s+Tot=\s*(" + NUM + r")", re.I)


def to_float(s):
    return float(str(s).strip().replace('D', 'E').replace('d', 'e'))


def energy_units():
    combo = QComboBox()
    add_item(combo, Message("原始数值", "Original values"), "original")
    for unit in ENERGY_FACTORS:
        add_item(combo, unit, unit)
    combo.setCurrentIndex(combo.findData("kcal/mol"))
    combo.setSizeAdjustPolicy(QComboBox.SizeAdjustPolicy.AdjustToContents)
    return combo


def energy_label(unit, *, relative_to_ts=False):
    if relative_to_ts:
        return Message("ΔE 相对 TS / %s", "ΔE relative to TS / %s") % ("Eh" if unit == "original" else unit)
    if unit == "original":
        return Message("能量（原始数值） / Eh", "Original energy / Eh")
    return Message("相对能量 ΔE / %s", "Relative energy ΔE / %s") % unit


def energy_value(value, unit, reference=0.0):
    factor = ENERGY_FACTORS.get(unit)
    return (value - reference) * factor if value is not None and factor is not None else value


def energy_reference_note(unit, reference):
    if unit == "original" or reference is None:
        return ""
    return Message(" · 末个能量点为参考（%.12g Eh）",
                   " · Reference: last energy point (%.12g Eh)") % reference


def delta_layout(text, font):
    layout = QTextLayout(text, font)
    italic = QTextCharFormat()
    italic.setFontItalic(True)
    ranges = []
    for match in DELTA_VARIABLE.finditer(text):
        span = QTextLayout.FormatRange()
        span.start = len(text[:match.start(1)].encode("utf-16-le")) // 2
        span.length = 1
        span.format = italic
        ranges.append(span)
    layout.setFormats(ranges)
    layout.beginLayout()
    line = layout.createLine()
    line.setLineWidth(1_000_000)
    layout.endLayout()
    return layout, line


def draw_plot_text(painter, position, text, *, centered=False):
    if not DELTA_VARIABLE.search(text):
        shift = painter.fontMetrics().horizontalAdvance(text) / 2 if centered else 0
        painter.drawText(position - QPointF(shift, 0), text)
        return
    layout, line = delta_layout(text, painter.font())
    shift = line.horizontalAdvance() / 2 if centered else 0
    layout.draw(painter, position - QPointF(shift, line.ascent()))


class ScientificHeader(QHeaderView):
    """Paint delta variables in italics while preserving plain header text for copying."""

    def paintSection(self, painter, rect, index):
        text = self.model().headerData(index, self.orientation(), Qt.ItemDataRole.DisplayRole)
        if not rect.isValid() or not isinstance(text, str) or not DELTA_VARIABLE.search(text):
            super().paintSection(painter, rect, index)
            return
        style = self.style()
        option = QStyleOptionHeader()
        self.initStyleOption(option)
        self.initStyleOptionForIndex(option, index)
        option.rect = rect
        label_rect = style.subElementRect(QStyle.SubElement.SE_HeaderLabel, option, self)
        option.text = ""
        painter.save()
        painter.setClipRect(rect, Qt.ClipOperation.IntersectClip)
        style.drawControl(QStyle.ControlElement.CE_Header, option, painter, self)
        font = QFont(self.font())
        font.setBold(True)
        text = QFontMetrics(font).elidedText(text, self.textElideMode(), label_rect.width())
        if text:
            layout, line = delta_layout(text, font)
            x = label_rect.left()
            if option.textAlignment & Qt.AlignmentFlag.AlignHCenter:
                x += (label_rect.width() - line.horizontalAdvance()) / 2
            elif option.textAlignment & Qt.AlignmentFlag.AlignRight:
                x += label_rect.width() - line.horizontalAdvance()
            painter.setPen(QColor('#354f73'))
            layout.draw(painter, QPointF(x, label_rect.top() + (label_rect.height() - line.height()) / 2))
        painter.restore()


def _last_alpha_block(lines):
    events = []
    for i, line in enumerate(lines):
        for kind, regex in [("occ_a", OCC_A_RE), ("virt_a", VIRT_A_RE),
                            ("occ_b", OCC_B_RE), ("virt_b", VIRT_B_RE)]:
            m = regex.search(line)
            if m:
                try:
                    vals = [to_float(v) for v in m.group(1).split()]
                except ValueError:
                    continue
                events.append((i, kind, vals))
    if not events:
        return {"occ_a": [], "virt_a": [], "occ_b": [], "virt_b": []}
    groups = []
    current = [events[0]]
    for prev, item in zip(events, events[1:]):
        if item[0] - prev[0] <= 3:
            current.append(item)
        else:
            groups.append(current)
            current = [item]
    groups.append(current)
    good = [g for g in groups if any(e[1] == "occ_a" for e in g)
            and any(e[1] == "virt_a" for e in g)]
    if not good:
        return {"occ_a": [], "virt_a": [], "occ_b": [], "virt_b": []}
    chosen = {"occ_a": [], "virt_a": [], "occ_b": [], "virt_b": []}
    for _, kind, vals in good[-1]:
        chosen[kind].extend(vals)
    return chosen


def parse_orbital_energies(text):
    block = _last_alpha_block(text.splitlines())
    occ = block["occ_a"]
    virt = block["virt_a"]
    return {
        "alphaOcc": occ, "alphaVirt": virt,
        "betaOcc": block["occ_b"], "betaVirt": block["virt_b"],
        "homoIndex": len(occ),
        "homo": occ[-1] if occ else None,
        "lumo": virt[0] if virt else None,
        "gap": (virt[0] - occ[-1]) if occ and virt else None,
    }


def parse_scf(text):
    return [points for points, _, _ in scf_segments(text)]


def scf_segments(text):
    """Retain the real source range of each fixed-geometry SCF calculation."""
    segments = []
    current = []
    first = 0
    lines = text.splitlines()
    for number, line in enumerate(lines, 1):
        m = SCF_E_RE.match(line)
        if m:
            try:
                if not current:
                    first = number
                current.append((len(current) + 1, to_float(m.group(1))))
            except ValueError:
                pass
        if current and ("SCF Done:" in line or line.lstrip().startswith(
                ("Normal termination", "Error termination", "--Link1--"))):
            segments.append((current, first, number))
            current = []
    if current:
        segments.append((current, first, len(lines)))
    return segments


def parse_excited_states(text):
    states = []
    for m in EXCITED_RE.finditer(text):
        try:
            states.append({
                "index": int(m.group(1)),
                "multiplicity": m.group(2),
                "ev": to_float(m.group(3)),
                "nm": to_float(m.group(4)),
                "f": to_float(m.group(5)),
            })
        except ValueError:
            continue
    return states


def parse_dipole(text):
    m = DIPOLE_RE.search(text)
    if not m:
        return None
    try:
        return {"x": to_float(m.group(1)), "y": to_float(m.group(2)),
                "z": to_float(m.group(3)), "tot": to_float(m.group(4))}
    except ValueError:
        return None


def broaden(x, centers, heights, width=10.0, kind="gaussian"):
    x = np.asarray(x, dtype=float)
    out = np.zeros_like(x)
    for c, h in zip(centers, heights):
        d = (x - c) / width
        if kind == "lorentzian":
            out += h / (1.0 + d * d)
        else:
            out += h * np.exp(-0.5 * d * d)
    return out


def parse_cube(path, *, text=None, name=None):
    if text is None:
        with open(path, 'r', encoding='utf-8', errors='replace') as fh:
            text = fh.read()
    lines = text.splitlines()
    if len(lines) < 6:
        raise ValueError(Message("Cube 文件头不完整。"))
    first = lines[2].split()
    if len(first) < 4:
        raise ValueError(Message("Cube 缺少网格原点。"))
    natoms = int(first[0])
    na = abs(natoms)
    steps = []
    counts = []
    for i in range(3, 6):
        parts = lines[i].split()
        counts.append(int(parts[0]))
        steps.append([to_float(v) for v in parts[1:4]])
    if not all(counts) or not (all(n > 0 for n in counts) or all(n < 0 for n in counts)):
        raise ValueError(Message("Cube 的网格点数必须非零且符号一致。"))
    scale = BOHR_TO_ANG if counts[0] > 0 else 1.0
    nx, ny, nz = map(abs, counts)
    origin = np.array([to_float(v) for v in first[1:4]]) * scale
    steps = np.array(steps) * scale
    if steps.shape != (3, 3) or not np.all(np.isfinite(steps)) or abs(np.linalg.det(steps)) < 1e-14:
        raise ValueError(Message("Cube 网格轴无效。"))
    if len(lines) < 6 + na:
        raise ValueError(Message("Cube 原子表不完整。"))
    atoms = []
    for line in lines[6:6 + na]:
        parts = line.split()
        if len(parts) < 5:
            raise ValueError(Message("Cube 原子坐标行不完整。"))
        try:
            z = int(float(parts[0]))
            xyz = [to_float(v) * scale for v in parts[2:5]]
        except ValueError as exc:
            raise ValueError(Message("Cube 原子坐标行无效。")) from exc
        atoms.append([z, *xyz])
    fields = int(first[4]) if len(first) > 4 else 1
    ids = None
    tab = " ".join(lines[6 + na:]).lstrip()
    if natoms < 0 and re.match(r"^[1-9]\d*\s", tab):
        pieces = tab.split(maxsplit=1)
        fields = int(pieces[0])
        if fields > 100000 or len(pieces) != 2:
            raise ValueError(Message("Cube 数据集编号无效。"))
        rest = pieces[1].split(maxsplit=fields)
        if len(rest) != fields + 1:
            raise ValueError(Message("Cube 数据集编号不完整。"))
        ids = list(map(int, rest[:fields]))
        tab = rest[-1]
    if fields <= 0:
        raise ValueError(Message("Cube 数据集计数必须为正。"))
    values = np.fromstring(tab.replace("D", "E").replace("d", "e"), sep=' ', dtype=np.float32)
    per = nx * ny * nz
    if values.size != per * fields or not np.all(np.isfinite(values)):
        raise ValueError(Message("Cube 网格数据无效，期望 %d 个有限值，读取到 %d 个。")
                         % (per * fields, values.size))
    # Gaussian stores X outermost, Z innermost, and interleaves fields at each voxel.
    data = values.reshape(nx, ny, nz, fields).transpose(3, 2, 1, 0)
    return {
        "name": name or (os.path.basename(path) if path else "cube"), "atoms": atoms,
        "origin": origin, "steps": steps, "data": data, "dataset_ids": ids,
        "shape": (nx, ny, nz), "comment": lines[0].strip() or lines[1].strip(),
    }


def sample_cube(cube, points):
    """Trilinear interpolation in Å using the cube's full grid basis."""
    xyz = (np.asarray(points) - cube["origin"]) @ np.linalg.inv(cube["steps"])
    upper = np.asarray(cube["shape"]) - 1
    inside = np.all((xyz >= -1e-8) & (xyz <= upper + 1e-8), axis=1)
    xyz = np.clip(xyz[inside], 0, upper)
    low = np.floor(xyz).astype(int)
    high = np.minimum(low + 1, upper)
    fraction = xyz - low
    grid = cube["data"][0]
    values = np.zeros(len(xyz))
    for dx in (0, 1):
        for dy in (0, 1):
            for dz in (0, 1):
                corner = (dx, dy, dz)
                ix, iy, iz = np.where(corner, high, low).T
                weights = np.where(corner, fraction, 1 - fraction).prod(axis=1)
                values += weights * grid[iz, iy, ix]
    result = np.full(len(inside), np.nan)
    result[inside] = values
    return result


def same_geometry(first, second, tolerance=0.002):
    """Match ordered atoms in the same Cartesian coordinate system."""
    return bool(first) and len(first) == len(second) and all(
        a[0] == b[0] and math.dist(a[1:4], b[1:4]) <= tolerance for a, b in zip(first, second))



def marching_triangles(data, origin, steps, iso, sign=1):
    """Marching tetrahedra：返回 (triangle_xyz, sign) 列表。"""
    if iso <= 0:
        return []
    vol = data if sign > 0 else -data
    nz, ny, nx = vol.shape
    vx, vy, vz = steps
    tris = []
    corners = [(0, 0, 0), (1, 0, 0), (1, 1, 0), (0, 1, 0),
               (0, 0, 1), (1, 0, 1), (1, 1, 1), (0, 1, 1)]
    tetra = [(0, 5, 1, 6), (0, 1, 2, 6), (0, 2, 3, 6),
             (0, 3, 7, 6), (0, 7, 4, 6), (0, 4, 5, 6)]
    samples = [vol[dz:nz - 1 + dz, dy:ny - 1 + dy, dx:nx - 1 + dx]
               for dx, dy, dz in corners]
    crossing = (np.minimum.reduce(samples) < iso) & (np.maximum.reduce(samples) >= iso)
    offsets = [dx * vx + dy * vy + dz * vz for dx, dy, dz in corners]
    for k, j, i in np.argwhere(crossing):
        cell_values = [float(sample[k, j, i]) for sample in samples]
        base = origin + i * vx + j * vy + k * vz
        for tet in tetra:
            above = [c for c in tet if cell_values[c] >= iso]
            below = [c for c in tet if cell_values[c] < iso]
            if not above or not below:
                continue

            def interpolate(a, b):
                fraction = (iso - cell_values[a]) / (cell_values[b] - cell_values[a])
                return base + offsets[a] + fraction * (offsets[b] - offsets[a])

            if len(above) == 2:
                a, b = above
                c, d = below
                p0, p1, p2, p3 = (interpolate(a, c), interpolate(a, d),
                                  interpolate(b, d), interpolate(b, c))
                tris.extend((((p0, p1, p2), sign), ((p0, p2, p3), sign)))
            else:
                tris.append((tuple(interpolate(a, b) for a in above for b in below), sign))
            if len(tris) >= 80000:
                return tris
    return tris


def save_png(image, path, dpi=600):
    if image.isNull():
        return False
    pixels_per_meter = round(dpi / .0254)
    image.setDotsPerMeterX(pixels_per_meter)
    image.setDotsPerMeterY(pixels_per_meter)
    return image.save(path, "PNG")


def smooth_plot_path(points):
    """Interpolate plot points with bounded cubic slopes on each monotone x run."""
    if not points:
        return QPainterPath()
    path = QPainterPath(points[0])
    if len(points) <= 2:
        for point in points[1:]:
            path.lineTo(point)
        return path

    widths = [b.x() - a.x() for a, b in pairwise(points)]
    secants = [(b.y() - a.y()) / dx if dx else 0.0
               for (a, b), dx in zip(pairwise(points), widths)]
    slopes = [secants[0]]
    for i in range(1, len(secants)):
        dx0, dx1 = widths[i - 1:i + 1]
        slope0, slope1 = secants[i - 1:i + 1]
        if dx0 * dx1 <= 0 or slope0 * slope1 <= 0:
            slopes.append(0.0)
            continue
        # A weighted harmonic mean flattens extrema and avoids new peaks between samples.
        h0, h1 = abs(dx0), abs(dx1)
        w0, w1 = 2 * h1 + h0, h1 + 2 * h0
        slopes.append((w0 + w1) / (w0 / slope0 + w1 / slope1))
    slopes.append(secants[-1])

    for i, (a, b) in enumerate(pairwise(points)):
        dx = widths[i]
        if not dx:
            path.lineTo(b)
            continue
        span = dx / 3
        low, high = sorted((a.y(), b.y()))
        c1 = max(low, min(high, a.y() + span * slopes[i]))
        c2 = max(low, min(high, b.y() - span * slopes[i + 1]))
        path.cubicTo(a.x() + span, c1, b.x() - span, c2, b.x(), b.y())
    return path


def tick_interval(requested):
    decade = 10 ** math.floor(math.log10(requested))
    return next(multiplier * decade for multiplier in (1, 2, 5, 10)
                if multiplier * decade >= requested)


def numeric_ticks(low, high, divisions):
    step = tick_interval((high - low) / divisions)
    decimals = max(0, math.ceil(-math.log10(step)))
    first, last = math.ceil(low / step - 1e-9), math.floor(high / step + 1e-9)
    ticks = []
    for index in range(first, last + 1):
        value = index * step
        label = f"{value:.{decimals}f}"
        ticks.append((value, label.rstrip("0").rstrip(".") if decimals else label))
    return ticks


class PlotWidget(QWidget):
    """通用折线 / 棒图，支持 PNG 导出。"""

    point_clicked = Signal(int)

    def __init__(self, *, integer_x=False, drag_zoom=False):
        super().__init__()
        self.title = ""
        self.xlabel = ""
        self.ylabel = ""
        self.series = []
        self.sticks = []
        self.markers = False
        self.grid = False
        # All line plots share the same quiet black-line style by default.
        self.monochrome = True
        self.selected = None
        self.x_padding = 0.0
        self.integer_x = integer_x
        self.reverse_x = False
        self.include_zero = True
        self.scale = 1.0  # 标记/边距缩放；收敛窗口用更大值提高可读性
        self.font_delta = 0  # 图表字号相对界面基准的偏移（收敛窗口 +1）
        self._plot_rect = None
        self._marker_positions = []
        self.point_annotation = None
        self._zoom_levels = []
        self._drag_start = None
        self._drag_moved = False
        self._zoom_band = QRubberBand(QRubberBand.Shape.Rectangle, self) if drag_zoom else None
        self.setMinimumHeight(140)

    def set_data(self, title, xlabel, ylabel, series, sticks=None,
                 markers=None, grid=None, *, point_annotation=None):
        self.title = title
        self.xlabel = xlabel
        self.ylabel = ylabel
        if self._zoom_band is not None and (self.series != (series or []) or self.sticks != (sticks or [])):
            self._zoom_levels.clear()
            self._drag_start = None
            self._zoom_band.hide()
        self.series = series or []
        self.point_annotation = point_annotation
        self._marker_positions = []
        self.sticks = sticks or []
        if markers is not None:
            self.markers = bool(markers)
        if grid is not None:
            self.grid = bool(grid)
        self.update()

    def _data_ranges(self):
        xs, ys = [], []
        for s in self.series:
            xs.extend(float(p[0]) for p in s["points"])
            ys.extend(float(p[1]) for p in s["points"])
        for x, h, c in self.sticks:
            xs.append(float(x)); ys.append(float(h))
        if not xs:
            return None
        return (min(xs), max(xs)), (min(ys), max(ys))

    def _limits(self, ranges=None):
        if self._zoom_levels:
            return self._zoom_levels[-1]
        if ranges is None:
            ranges = self._data_ranges()
        if ranges is None:
            return (0, 1), (0, 1)
        (xmin, xmax), (ymin, ymax) = ranges
        if xmax - xmin < 1e-9:
            xmin -= 0.5
            xmax += 0.5
        padding = (xmax - xmin) * self.x_padding
        if self.integer_x:
            padding = max(padding, 0.5, (xmax - xmin) * 0.04)
        xmin, xmax = xmin - padding, xmax + padding
        if self.include_zero or self.sticks:
            ymin = min(0, ymin)
        if ymax - ymin < 1e-9:
            if self.include_zero or self.sticks:
                ymax = ymin + 1
            else:
                ymin -= 0.0005
                ymax += 0.0005
        if self.monochrome:
            padding = (ymax - ymin) * 0.04
            ymin, ymax = ymin - padding, ymax + padding
        return (xmin, xmax), (ymin, ymax)

    def paintEvent(self, event):
        p = QPainter(self)
        self.draw(p, self.rect(), on_screen=True)

    def draw(self, p, rect, *, on_screen=False):
        p.setRenderHint(QPainter.RenderHint.Antialiasing, True)
        p.setRenderHint(QPainter.RenderHint.TextAntialiasing, True)
        p.fillRect(rect, QColor('#ffffff'))
        ranges = self._data_ranges()
        (xmin, xmax), (ymin, ymax) = self._limits(ranges)
        s = max(0.8, float(self.scale))
        fd = int(getattr(self, 'font_delta', 0))
        small_font = ui_font_rel(-1 + fd)
        title_font = ui_font_rel(fd, True)
        metrics = QFontMetrics(small_font)
        title_metrics = QFontMetrics(title_font)
        xfmt = "%.2f" if xmax - xmin >= 0.1 else "%.4f"
        xstart, xend = (xmax, xmin) if self.reverse_x else (xmin, xmax)
        if self.integer_x:
            first, last = ((max(1, math.ceil(max(xmin, ranges[0][0]))),
                            math.floor(min(xmax, ranges[0][1]))) if ranges else (1, 0))
            xlabels = [str(first), str(last)] if first <= last else []
        else:
            xlabels = [xfmt % (xstart + (xend - xstart) * k / 4) for k in range(5)]
        xwidth = max(map(metrics.horizontalAdvance, xlabels), default=0)
        xlabel, ylabel, title = map(display, (self.xlabel, self.ylabel, self.title))
        pad = int(10 * s)
        gap = max(5, int(7 * s))
        tick = int((3 if self.monochrome else 4) * s)
        T = rect.top() + pad + (title_metrics.height() + gap if title else metrics.height() // 2)
        B = rect.bottom() - pad - tick - gap - metrics.height() - (gap + metrics.height() if xlabel else 0)
        yspan = ymax - ymin
        if self.monochrome:
            divisions = max(1, int((B - T) / max(18, metrics.height() + 2)))
            yticks = numeric_ticks(ymin, ymax, divisions)
        else:
            y_indices = range(5) if B - T >= 4 * (metrics.height() + gap) else (
                (0, 2, 4) if B - T >= 2 * (metrics.height() + gap)
                else (0, 4) if B - T >= metrics.height() + gap else (2,))
            precision = max(4, math.ceil(-math.log10(yspan / 4))) if 0 < yspan < 0.1 else 2
            values = (ymin + yspan * k / 4 for k in y_indices)
            yticks = [(value, f"{value:.{precision}f}") for value in values]
        ywidth = max((metrics.horizontalAdvance(label) for _, label in yticks), default=0)
        ytitle_space = metrics.height() + gap if ylabel else 0
        left_space = max(ytitle_space + ywidth + gap + tick, (xwidth + 1) // 2)
        L = rect.left() + pad + left_space
        R = rect.right() - pad - (xwidth + 1) // 2
        # 只记录屏幕坐标系，避免高分辨率离屏导出覆盖点击映射
        if on_screen:
            self._plot_rect = (L, T, R, B)
            self._marker_positions = []
        if R <= L or B <= T:
            return
        ink = QColor('#202428')
        axis_w = 1.15 if self.monochrome else max(1.0, s)
        axis_pen = QPen(ink if self.monochrome else QColor('#cbd5e1'), axis_w)
        tick_color = ink if self.monochrome else QColor('#475569')
        p.setPen(axis_pen)
        p.drawLine(QPointF(L, T), QPointF(L, B))
        p.drawLine(QPointF(L, B), QPointF(R, B))
        px = lambda v: L + (float(v) - xstart) / (xend - xstart) * (R - L)
        py = lambda v: B - (float(v) - ymin) / yspan * (B - T)
        if self.integer_x:
            pixels_per_step = (R - L) / (xmax - xmin)
            spacing = max(40 if self.monochrome else 55, xwidth + 2 * gap)
            divisions = max(1, int((last - first) * pixels_per_step / spacing))
            interval = tick_interval(max(1, math.ceil((last - first) / divisions)))
            xticks = [(px(step), str(step)) for step in range(first, last + 1, interval)]
            if interval > 1 and pixels_per_step >= 5:
                for step in range(first + 1, last + 1):
                    if (step - first) % interval:
                        x = px(step)
                        p.drawLine(QPointF(x, B), QPointF(x, B + tick * 0.5))
        else:
            x_indices = range(5) if R - L >= 4 * (xwidth + gap) else (
                (0, 2, 4) if R - L >= 2 * (xwidth + gap) else (0, 4) if R - L >= xwidth + gap else (2,))
            xticks = [(L + (R - L) * k / 4, xlabels[k]) for k in x_indices]
        p.setFont(small_font)
        grid_pen = QPen(QColor('#eef1f5'), axis_w)
        for x, text in xticks:
            p.setPen(axis_pen)
            p.drawLine(QPointF(x, B), QPointF(x, B + tick))
            if self.grid:
                p.setPen(grid_pen)
                p.drawLine(QPointF(x, T), QPointF(x, B))
            p.setPen(tick_color)
            p.drawText(QPointF(x - metrics.horizontalAdvance(text) / 2, B + tick + gap + metrics.ascent()), text)
        if self.monochrome:
            p.setPen(QPen(ink, 0.65))
            for (a, _), (b, _) in pairwise(yticks):
                for fraction in (0.25, 0.5, 0.75):
                    y = py(a + (b - a) * fraction)
                    p.drawLine(QPointF(L - tick * 0.5, y), QPointF(L, y))
        for value, text in yticks:
            y = py(value)
            p.setPen(axis_pen)
            p.drawLine(QPointF(L - tick, y), QPointF(L, y))
            if self.grid:
                p.setPen(grid_pen)
                p.drawLine(QPointF(L, y), QPointF(R, y))
            p.setPen(tick_color)
            p.drawText(QPointF(L - tick - gap - metrics.horizontalAdvance(text),
                               y + (metrics.ascent() - metrics.descent()) / 2), text)
        area = QRectF(L, T, R - L, B - T)
        p.save()
        if self._zoom_levels:
            p.setClipRect(area, Qt.ClipOperation.IntersectClip)
        for x, h, color in self.sticks:
            p.setPen(QPen(QColor(color), axis_w))
            p.drawLine(QPointF(px(x), B), QPointF(px(x), py(h)))
        for srs in self.series:
            pts = srs["points"]
            if not pts:
                continue
            color = ink if self.monochrome else QColor(srs.get("color", '#2563eb'))
            width = 0.95 if self.monochrome else srs.get("width", 2) * s
            pen = QPen(color, width,
                       Qt.PenStyle.SolidLine, Qt.PenCapStyle.RoundCap, Qt.PenJoinStyle.RoundJoin)
            plot_points = [QPointF(px(a), py(b)) for a, b in pts]
            if on_screen and self.markers and len(self.series) == 1:
                self._marker_positions = plot_points
            if len(plot_points) > 1 and srs.get("connect", True):
                p.strokePath(smooth_plot_path(plot_points), pen)
            if self.markers and self.monochrome:
                p.setPen(Qt.PenStyle.NoPen)
                p.setBrush(ink)
                for point in plot_points:
                    p.drawEllipse(point, 1.7 * s, 1.7 * s)
                if on_screen and self.selected is not None and 0 <= self.selected < len(plot_points):
                    p.setBrush(Qt.BrushStyle.NoBrush)
                    p.setPen(QPen(QColor('#536174'), 1))
                    p.drawEllipse(plot_points[self.selected], 3.5 * s, 3.5 * s)
            elif self.markers:
                for k, point in enumerate(plot_points):
                    if k == self.selected:
                        p.setBrush(QColor('#dc2626'))
                        p.setPen(QPen(QColor('#991b1b'), max(1.0, 1.3 * s)))
                        p.drawEllipse(point, 5 * s, 5 * s)
                    else:
                        p.setBrush(QColor('#ffffff'))
                        p.setPen(QPen(QColor('#111827'), max(1.0, 1.3 * s)))
                        p.drawEllipse(point, 3.6 * s, 3.6 * s)
            if self.point_annotation is not None and len(self.series) == 1:
                index, label = self.point_annotation
                if 0 <= index < len(plot_points) and area.contains(plot_points[index]):
                    self._draw_point_annotation(p, area, plot_points[index], display(label), small_font, s)
        p.restore()
        p.setBrush(Qt.BrushStyle.NoBrush)
        p.setPen(QColor('#1f2937'))
        p.setFont(title_font)
        draw_plot_text(p, QPointF(L, rect.top() + pad + title_metrics.ascent()),
                       title_metrics.elidedText(title, Qt.TextElideMode.ElideRight, int(R - L)))
        p.setFont(small_font)
        if xlabel:
            text = metrics.elidedText(xlabel, Qt.TextElideMode.ElideRight, int(R - L))
            draw_plot_text(p, QPointF((L + R) / 2, rect.bottom() - pad - metrics.descent()), text, centered=True)
        if ylabel:
            text = metrics.elidedText(ylabel, Qt.TextElideMode.ElideRight, int(B - T))
            p.save()
            p.translate(rect.left() + pad + metrics.ascent(), (T + B) / 2)
            p.rotate(-90)
            draw_plot_text(p, QPointF(0, 0), text, centered=True)
            p.restore()

    @staticmethod
    def _draw_point_annotation(p, area, point, label, font, scale):
        accent = QColor('#087867')
        p.setPen(QPen(accent, 1.4))
        p.setBrush(QColor('#e3f5ef'))
        p.drawEllipse(point, 4 * scale, 4 * scale)
        metrics = QFontMetrics(font)
        inset = 6
        height = metrics.height() + 2 * inset
        if area.height() < height + 4 or area.width() < 60:
            return
        label = metrics.elidedText(label, Qt.TextElideMode.ElideRight, int(area.width()) - 2 * inset - 4)
        width = metrics.horizontalAdvance(label) + 2 * inset
        offset = 10 * scale
        x = point.x() + offset if point.x() + offset + width <= area.right() else point.x() - offset - width
        y = point.y() - offset - height if point.y() - offset - height >= area.top() else point.y() + offset
        rect = QRectF(max(area.left() + 2, min(x, area.right() - width - 2)),
                      max(area.top() + 2, min(y, area.bottom() - height - 2)), width, height)
        p.setPen(QPen(accent, 1))
        p.drawRoundedRect(rect, 4, 4)
        p.setFont(font)
        p.drawText(rect.adjusted(inset, 0, -inset, 0), Qt.AlignmentFlag.AlignVCenter, label)

    def x_to_value(self, x_pos):
        """控件像素 x → 数据 x（用于 ConvergenceDialog 点击选点）。"""
        if not self._plot_rect:
            return None
        L, _T, R, _B = self._plot_rect
        if R <= L:
            return None
        (xmin, xmax), _ = self._limits()
        xstart, xend = (xmax, xmin) if self.reverse_x else (xmin, xmax)
        return xstart + (float(x_pos) - L) / (R - L) * (xend - xstart)

    def mousePressEvent(self, event):
        if event.button() == Qt.MouseButton.LeftButton:
            point = event.position()
            if self._zoom_band is not None and self._marker_positions and self._screen_plot_area().contains(point):
                self._drag_start = point
                self._drag_moved = False
                event.accept()
                return
            if self._zoom_band is None and self._click_marker(point):
                event.accept()
                return
        super().mousePressEvent(event)

    def mouseMoveEvent(self, event):
        if self._drag_start is None:
            super().mouseMoveEvent(event)
            return
        self._drag_moved |= (event.position() - self._drag_start).manhattanLength() >= QApplication.startDragDistance()
        selection = self._zoom_selection(event.position())
        if selection.isEmpty():
            self._zoom_band.hide()
        else:
            self._zoom_band.setGeometry(selection.toAlignedRect())
            self._zoom_band.show()
        event.accept()

    def mouseReleaseEvent(self, event):
        if self._drag_start is None or event.button() != Qt.MouseButton.LeftButton:
            super().mouseReleaseEvent(event)
            return
        point = event.position()
        delta = point - self._drag_start
        selection = self._zoom_selection(point)
        self._drag_start = None
        self._zoom_band.hide()
        threshold = QApplication.startDragDistance()
        if not selection.isEmpty():
            area = self._screen_plot_area()
            _, (ymin, ymax) = self._limits()
            top = ymax - (selection.top() - area.top()) / area.height() * (ymax - ymin)
            bottom = ymax - (selection.bottom() - area.top()) / area.height() * (ymax - ymin)
            left, right = sorted((self.x_to_value(selection.left()), self.x_to_value(selection.right())))
            zoom = (left, right), (bottom, top)
            if left < right and bottom < top and zoom != self._limits():
                self._zoom_levels.append(zoom)
        elif delta.x() <= -threshold and delta.y() <= -threshold:
            if self._zoom_levels:
                self._zoom_levels.pop()
        elif not self._drag_moved and delta.manhattanLength() < threshold:
            self._click_marker(point)
        self.update()
        event.accept()

    def _screen_plot_area(self):
        if not self._plot_rect:
            return QRectF()
        left, top, right, bottom = self._plot_rect
        return QRectF(left, top, right - left, bottom - top)

    def _zoom_selection(self, point):
        rect = QRectF(self._drag_start, point)
        if rect.isEmpty():
            return QRectF()
        selection = rect.intersected(self._screen_plot_area())
        threshold = QApplication.startDragDistance()
        if selection.width() < threshold or selection.height() < threshold:
            return QRectF()
        return selection

    def _click_marker(self, point):
        area = self._screen_plot_area() if self._zoom_levels else None
        distance, index = min(
            ((math.hypot(point.x() - marker.x(), point.y() - marker.y()), index)
             for index, marker in enumerate(self._marker_positions) if area is None or area.contains(marker)),
            default=(math.inf, -1))
        if distance <= 7 * max(1.0, self.scale):
            self.point_clicked.emit(index)
            return True
        return False

    def export_png(self, path, width=4800, height=2700):
        img = QImage(width, height, QImage.Format.Format_RGB32)
        img.fill(Qt.white)
        p = QPainter(img)
        p.scale(width / 1600, height / 900)
        self.draw(p, QRectF(0, 0, 1600, 900))
        p.end()
        return save_png(img, path)

    def export_vector(self, path, kind, width=2400, height=1400):
        """Export the chart as SVG or PDF using the shared painter."""
        from pathlib import Path as _Path
        target = _Path(path)
        if kind == "svg":
            generator = QSvgGenerator()
            generator.setFileName(str(target))
            generator.setSize(QSize(width, height))
            generator.setViewBox(QRectF(0, 0, 1600, 900))
            generator.setTitle(display(self.title) if isinstance(self.title, Message) else str(self.title))
            painter = QPainter(generator)
            painter.scale(width / 1600, height / 900)
            self.draw(painter, QRectF(0, 0, 1600, 900))
            painter.end()
            return target.exists()
        if kind == "pdf":
            writer = QPdfWriter(str(target))
            writer.setPageSize(QPageSize(QPageSize.PageSizeId.A4))
            writer.setResolution(300)
            painter = QPainter(writer)
            self.draw(painter, QRectF(0, 0, writer.width(), writer.height()))
            painter.end()
            return target.exists()
        return False


class LevelWidget(QWidget):
    def __init__(self):
        super().__init__()
        self.levels = {}
        self.setMinimumHeight(140)

    def set_data(self, levels):
        self.levels = levels or {}
        self.update()

    def paintEvent(self, event):
        p = QPainter(self)
        self.draw(p, self.rect())

    def draw(self, p, r):
        p.fillRect(r, QColor('#ffffff'))
        occ = self.levels.get("alphaOcc", [])
        virt = self.levels.get("alphaVirt", [])
        if not occ and not virt:
            p.setPen(QColor('#94a3b8'))
            p.drawText(r, Qt.AlignmentFlag.AlignCenter, display(Message("未在日志中找到轨道能级")))
            return
        occ_show = occ[-8:]
        virt_show = virt[:8]
        vals = occ_show + virt_show
        lo, hi = min(vals), max(vals)
        if hi - lo < 1e-6:
            hi = lo + 1
        p.setFont(ui_font_rel(0, True))
        p.drawText(QPointF(14, 20), display(Message("Alpha 轨道能级 / Hartree（HOMO/LUMO 附近）")))
        y = lambda e: r.bottom() - 34 - (e - lo) / (hi - lo) * (r.height() - 78)
        x1, x2 = 140, r.right() - 130
        for k, e in enumerate(occ):
            if e not in occ_show:
                continue
            yy = y(e)
            p.setPen(QPen(QColor('#2563eb'), 2))
            p.drawLine(QPointF(x1, yy), QPointF(x1 + (x2 - x1) * 0.45, yy))
            if k >= len(occ) - 3:
                p.setPen(QColor('#1e3a8a'))
                p.setFont(ui_font_rel(-2))
                p.drawText(QPointF(x2 - 118, yy + 3), "occ #%d  %+.5f" % (k + 1, e))
        homo_idx = len(occ)
        for k, e in enumerate(virt):
            if e not in virt_show:
                continue
            yy = y(e)
            p.setPen(QPen(QColor('#ea580c'), 2))
            p.drawLine(QPointF(x1 + (x2 - x1) * 0.55, yy), QPointF(x2, yy))
            if k < 3:
                p.setPen(QColor('#9a3412'))
                p.setFont(ui_font_rel(-2))
                p.drawText(QPointF(x1 + 4, yy + 3), "virt #%d  %+.5f" % (homo_idx + k + 1, e))
        if occ and virt:
            yh, yl = y(occ[-1]), y(virt[0])
            p.setPen(QPen(QColor('#64748b'), 1, Qt.PenStyle.DashLine))
            p.drawLine(QPointF(x1 - 20, (yh + yl) / 2), QPointF(x2 + 20, (yh + yl) / 2))
            p.setPen(QColor('#334155'))
            p.setFont(ui_font_rel(-2))
            draw_plot_text(p, QPointF(14, (yh + yl) / 2 + 3),
                           "ΔE=%.3f eV" % ((virt[0] - occ[-1]) * ENERGY_FACTORS["eV"]))
        p.setPen(QColor('#475569'))
        p.setFont(ui_font_rel(-2))
        p.drawText(QPointF(x1 - 52, r.bottom() - 12), "%.3f" % lo)
        p.drawText(QPointF(x1 - 52, r.top() + 32), "%.3f" % hi)

    def export_png(self, path):
        img = QImage(4800, 2700, QImage.Format.Format_RGB32)
        img.fill(Qt.white)
        p = QPainter(img)
        p.scale(3, 3)
        self.draw(p, QRectF(0, 0, 1600, 900))
        p.end()
        return save_png(img, path)


def zmatrix_text(atoms):
    if not atoms:
        return Message("未载入结构")
    lines = []
    for i, atom in enumerate(atoms):
        sym = atom[0]
        name = sym if isinstance(sym, str) else Z_TO_SYMBOL.get(sym, str(sym))
        if i == 0:
            lines.append(name)
        elif i == 1:
            lines.append("%s  1  %.5f" % (name, math.dist(atom[1:4], atoms[0][1:4])))
        else:
            prior = list(range(i))
            prior.sort(key=lambda j: math.dist(atom[1:4], atoms[j][1:4]))
            r1, r2, r3 = (prior + [0, 0, 0])[:3]
            d = math.dist(atom[1:4], atoms[r1][1:4])
            v1 = [atoms[i][k + 1] - atoms[r1][k + 1] for k in range(3)]
            v2 = [atoms[r2][k + 1] - atoms[r1][k + 1] for k in range(3)]
            n1 = math.sqrt(sum(x * x for x in v1)); n2 = math.sqrt(sum(x * x for x in v2))
            ang = 90.0
            if n1 > 1e-10 and n2 > 1e-10:
                c = sum(v1[k] * v2[k] for k in range(3)) / (n1 * n2)
                ang = math.degrees(math.acos(max(-1, min(1, c))))
            b0 = [atoms[i][k + 1] - atoms[r1][k + 1] for k in range(3)]
            b1 = [atoms[r2][k + 1] - atoms[r1][k + 1] for k in range(3)]
            b2 = [atoms[r3][k + 1] - atoms[r2][k + 1] for k in range(3)]
            nb1 = math.sqrt(sum(x * x for x in b1))
            dihed = 0.0
            if nb1 > 1e-10:
                u = [x / nb1 for x in b1]
                dot0 = sum(b0[k] * u[k] for k in range(3))
                dot2 = sum(b2[k] * u[k] for k in range(3))
                vv = [b0[k] - dot0 * u[k] for k in range(3)]
                ww = [b2[k] - dot2 * u[k] for k in range(3)]
                xx = sum(vv[k] * ww[k] for k in range(3))
                cr = [u[1] * vv[2] - u[2] * vv[1],
                      u[2] * vv[0] - u[0] * vv[2],
                      u[0] * vv[1] - u[1] * vv[0]]
                yy = sum(cr[k] * ww[k] for k in range(3))
                dihed = math.degrees(math.atan2(yy, xx))
            lines.append("%s  %d  %.5f  %d  %.2f  %d  %.2f" %
                         (name, r1 + 1, d, r2 + 1, ang, r3 + 1, dihed))
    return "\n".join(lines) + "\n"
