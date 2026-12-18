"""Display styles and icon picker for manually drawn bonds."""

import math

import numpy as np
from PySide6.QtCore import QPointF, QRectF, QSize, Qt
from PySide6.QtGui import QIcon, QPainter, QPalette, QPen, QPixmap
from PySide6.QtWidgets import (
    QApplication, QButtonGroup, QDialog, QDialogButtonBox, QHBoxLayout,
    QLabel, QToolButton, QVBoxLayout,
)

from chemview_i18n import Message, bind_text, text_widget


SOLID_DASH = "solid-dash"
DASHED = "dashed"
BOND_ORDER_CHOICES = {
    None: Message("恢复自动判断", "Use Automatic Connectivity"),
    0: Message("不成键", "No Bond"),
    1: Message("单键", "Single Bond"),
    2: Message("双键", "Double Bond"),
    3: Message("三键", "Triple Bond"),
    SOLID_DASH: Message("单虚键", "Solid and Dashed Bond"),
    DASHED: Message("虚键", "Dashed Bond"),
}
# Each stroke is marked solid (False) or dashed (True).
BOND_STROKES = {
    0: (), 1: (False,), 2: (False, False), 3: (False, False, False),
    SOLID_DASH: (False, True), DASHED: (True,),
}

_VALENCE = {6: 4, 7: 3, 8: 2, 16: 2}
# Conservative distance windows (Å) for common main-group multiple bonds.
# See Pyykkö and Atsumi, doi:10.1002/chem.200901472, for bond-length trends.
_MULTIPLE_BONDS = {
    (6, 6): ((3, 1.14, 1.24), (2, 1.28, 1.38)),
    (6, 7): ((3, 1.09, 1.20), (2, 1.23, 1.32)),
    (6, 8): ((2, 1.16, 1.28),),
    (6, 16): ((2, 1.51, 1.68),),
    (7, 7): ((3, 1.03, 1.16), (2, 1.19, 1.30)),
    (7, 8): ((2, 1.10, 1.25),),
    (8, 8): ((2, 1.15, 1.25),),
}
_AROMATIC_RING_LENGTHS = {(6, 6): (1.34, 1.46), (6, 7): (1.28, 1.41), (7, 7): (1.27, 1.40)}


def aromatic_ring_orders(atoms, neighbors, available, lengths):
    """Draw isolated, planar six-membered C/N rings as alternating bonds."""
    eligible = [[] for _ in atoms]
    for (a, b), length in lengths.items():
        bounds = _AROMATIC_RING_LENGTHS.get(tuple(sorted((atoms[a][0], atoms[b][0]))))
        if bounds and bounds[0] <= length <= bounds[1] and min(available[a], available[b]) >= 1:
            eligible[a].append(b)
            eligible[b].append(a)

    def cycles(path):
        start, end = path[0], path[-1]
        if len(path) == 6:
            if end > path[1] and start in eligible[end]:
                yield path
            return
        for candidate in eligible[end]:
            if candidate > start and candidate not in path:
                yield from cycles((*path, candidate))

    rings = []
    ring_counts = [0] * len(atoms)
    for start, adjacent in enumerate(eligible):
        if len(adjacent) < 2:
            continue
        for ring in cycles((start,)):
            members = set(ring)
            if any(len(members.intersection(neighbors[index])) != 2 for index in ring):
                continue
            points = np.asarray([atoms[index][1:4] for index in ring])
            centered = points - points.mean(axis=0)
            _, _, axes = np.linalg.svd(centered, full_matrices=False)
            if np.max(np.abs(centered @ axes[-1])) > 0.12:
                continue
            rings.append(ring)
            for index in ring:
                ring_counts[index] += 1

    orders = {}
    for ring in rings:
        if any(ring_counts[index] != 1 for index in ring):
            continue
        edges = [tuple(sorted(pair)) for pair in zip(ring, (*ring[1:], ring[0]))]
        first, second = sorted((sorted(edges[::2]), sorted(edges[1::2])))
        # Break near-ties by atom order so tiny geometry changes preserve the drawing.
        if sum(lengths[pair] for pair in first) - sum(lengths[pair] for pair in second) > .01:
            first = second
        orders.update(dict.fromkeys(first, 2))
        for index in ring:
            available[index] -= 1
    return orders


def infer_bond_orders(atoms, bonds):
    """Return geometric estimates of display bond orders."""
    neighbors = [[] for _ in atoms]
    for a, b in bonds:
        neighbors[a].append(b)
        neighbors[b].append(a)
    available = [_VALENCE.get(atom[0], 0) - len(adjacent) for atom, adjacent in zip(atoms, neighbors)]
    lengths = {(min(a, b), max(a, b)): math.dist(atoms[a][1:4], atoms[b][1:4])
               for a, b in bonds if min(available[a], available[b]) >= 1}
    orders = aromatic_ring_orders(atoms, neighbors, available, lengths)
    candidates = []
    incident = [[] for _ in atoms]
    for (a, b), length in lengths.items():
        if min(available[a], available[b]) < 1 or (a, b) in orders:
            continue
        elements = tuple(sorted((atoms[a][0], atoms[b][0])))
        windows = _MULTIPLE_BONDS.get(elements)
        if not windows:
            continue
        if elements == (6, 8) and len(atoms) == 2 and 1.08 <= length <= 1.15:
            return {(min(a, b), max(a, b)): 3}
        for order, low, high in windows:
            if not low <= length <= high or min(available[a], available[b]) < order - 1:
                continue
            if elements == (7, 7) and len(atoms) == 2 and order == 2:
                continue
            if order == 3 and not (linear_at(atoms, neighbors, a, b) and linear_at(atoms, neighbors, b, a)):
                continue
            candidate = (order, length, a, b)
            candidates.append(candidate)
            incident[a].append(candidate)
            incident[b].append(candidate)

    for candidate in sorted(candidates, key=lambda edge: (-edge[0], edge[1])):
        order, length, a, b = candidate
        extra = order - 1
        if min(available[a], available[b]) < extra:
            continue
        # Equivalent short bonds can share a valence deficit, e.g. carboxylates.
        if any(other != candidate and other[0] == order and abs(length - other[1]) <= .025
               and available[atom] < 2 * extra for atom in (a, b) for other in incident[atom]):
            continue
        orders[min(a, b), max(a, b)] = order
        available[a] -= extra
        available[b] -= extra
    return orders


def linear_at(atoms, neighbors, center, end):
    others = [index for index in neighbors[center] if index != end]
    if not others:
        return True
    if len(others) != 1:
        return False
    origin = atoms[center][1:4]
    a = [x - y for x, y in zip(atoms[end][1:4], origin)]
    b = [x - y for x, y in zip(atoms[others[0]][1:4], origin)]
    return sum(x * y for x, y in zip(a, b)) <= -.92 * math.hypot(*a) * math.hypot(*b)


def bond_icon(order):
    pixmap = QPixmap(88, 56)
    pixmap.setDevicePixelRatio(2)
    pixmap.fill(Qt.GlobalColor.transparent)
    p = QPainter(pixmap)
    p.setRenderHint(QPainter.RenderHint.Antialiasing)
    ink = QApplication.palette().color(QPalette.ColorRole.ButtonText)
    pen = QPen(ink, 1.75, Qt.PenStyle.SolidLine, Qt.PenCapStyle.RoundCap)
    p.setPen(pen)
    if order is None:
        p.drawArc(QRectF(14, 6, 16, 16), 40 * 16, 305 * 16)
        p.drawLine(QPointF(28.4, 9), QPointF(24, 9))
        p.drawLine(QPointF(28.4, 9), QPointF(28.4, 4.6))
    elif order == 0:
        for x in (9.5, 34.5):
            p.drawEllipse(QPointF(x, 14), 2.2, 2.2)
        p.drawLine(QPointF(18, 18), QPointF(26, 10))
    else:
        strokes = BOND_STROKES[order]
        for index, dashed in enumerate(strokes):
            y = 14 + 5 * (index - (len(strokes) - 1) / 2)
            if dashed:
                for x in (7, 15, 23, 31):
                    p.drawLine(QPointF(x, y), QPointF(x + 4, y))
            else:
                p.drawLine(QPointF(7, y), QPointF(35, y))
    p.end()
    return QIcon(pixmap)


class BondOrderDialog(QDialog):
    def __init__(self, parent, pair_label, distance, order):
        super().__init__(parent)
        bind_text(self, "setWindowTitle", Message("手动设置键级", "Set Displayed Bond Order"))
        layout = QVBoxLayout(self)
        layout.setSpacing(10)
        layout.addWidget(text_widget(QLabel, f"{pair_label}  ·  {distance:.4f} Å"))
        row = QHBoxLayout()
        row.setSpacing(5)
        self.group = QButtonGroup(self)
        self.options = {}
        for index, (value, title) in enumerate(BOND_ORDER_CHOICES.items()):
            button = QToolButton()
            button.setProperty("bondOrderChoice", True)
            button.setToolButtonStyle(Qt.ToolButtonStyle.ToolButtonIconOnly)
            button.setIcon(bond_icon(value))
            button.setIconSize(QSize(44, 28))
            button.setFixedSize(50, 38)
            button.setFocusPolicy(Qt.FocusPolicy.StrongFocus)
            button.setCheckable(True)
            bind_text(button, "setToolTip", title)
            bind_text(button, "setAccessibleName", title)
            self.group.addButton(button, index)
            self.options[value] = button
            row.addWidget(button)
            if value is None:
                row.addSpacing(6)
        layout.addLayout(row)
        caption = QLabel()
        layout.addWidget(caption)
        self.group.idToggled.connect(lambda index, checked: bind_text(
            caption, "setText", tuple(BOND_ORDER_CHOICES.values())[index]) if checked else None)
        self.options[order].setChecked(True)
        self.options[order].setFocus()
        buttons = QDialogButtonBox(QDialogButtonBox.StandardButton.Ok | QDialogButtonBox.StandardButton.Cancel)
        buttons.accepted.connect(self.accept)
        buttons.rejected.connect(self.reject)
        layout.addWidget(buttons)

    def selected_order(self):
        return tuple(BOND_ORDER_CHOICES)[self.group.checkedId()]
