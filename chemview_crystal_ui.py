"""Native crystal structure and powder diffraction views."""
from pathlib import Path

import numpy as np
from PySide6.QtCore import Qt, QTimer, QPointF
from PySide6.QtGui import QColor, QPen, QQuaternion, QVector3D
from PySide6.QtWidgets import (
    QAbstractItemView, QCheckBox, QComboBox, QDialog, QDoubleSpinBox, QFileDialog,
    QFrame, QHBoxLayout, QHeaderView, QLabel, QMessageBox, QPushButton, QScrollArea,
    QSpinBox, QSplitter, QTableWidget, QTableWidgetItem, QTabWidget, QVBoxLayout, QWidget,
)

import chemview_crystal as cr
import chemview_extras as ce
from chemview_i18n import Message, display, error_text


def tr(zh, en):
    return display(Message(zh, en))


def draw_faces(painter, layers, project, dark):
    """Depth-order translucent plane and coordination faces in the structure coordinate system."""
    polygons = []
    for kind, faces in layers:
        for face in faces:
            projected = [project(pt) for pt in face]
            polygons.append((sum(pt[2] for pt in projected) / len(face), kind, projected))
    painter.save()
    for _, kind, pts in sorted(polygons, key=lambda entry: entry[0]):
        plane = kind == "plane"
        color = QColor(("#ffb652" if dark else "#c66912") if plane else ("#50e4d7" if dark else "#078c8d"))
        painter.setPen(QPen(color, 1.6 if plane else .9))
        color.setAlpha(64 if plane else 59)
        painter.setBrush(color)
        painter.drawPolygon([QPointF(x, y) for x, y, _ in pts])
    painter.restore()


def button(text, callback, primary=False):
    btn = QPushButton(text)
    btn.setProperty("primary", primary)
    btn.clicked.connect(callback)
    return btn


def row(*widgets):
    layout = QHBoxLayout()
    layout.setSpacing(6)
    for item in widgets:
        if item is None:
            layout.addStretch()
        else:
            layout.addWidget(QLabel(item) if isinstance(item, str) else item)
    return layout


def spin(low, high, value, decimals=0):
    box = QDoubleSpinBox() if decimals else QSpinBox()
    if decimals:
        box.setDecimals(decimals)
        box.setSingleStep(.1)
    box.setRange(low, high)
    box.setValue(value)
    box.setKeyboardTracking(False)
    box.setAlignment(Qt.AlignmentFlag.AlignCenter)
    return box


def note(text):
    label = QLabel(text)
    label.setWordWrap(True)
    label.setProperty("role", "muted")
    return label


def heading(text):
    label = QLabel(text)
    label.setProperty("role", "section")
    return label


class CrystalDialog(QDialog):
    def __init__(self, main, frame):
        super().__init__(main)
        self.main = main
        self.cell = cr.valid_cell(frame["cell"])
        self.sites = cr.unit_sites(frame)
        self.site_colors = frame.get("atom_colors")
        self.contact_rules = frame.get("contact_rules", ())
        self.bounds = frame.get("crystal_bounds", True)
        self.setWindowTitle(tr("晶体工作台", "Crystal Studio") + "  ·  " + str(display(main.document.name)))
        self.setWindowFlag(Qt.WindowType.WindowMinMaxButtonsHint, True)
        self.resize(1160, 775)
        self.view = type(main.view)()
        self.view.apply_camera(main.view.camera_pose())
        self.view.zoom = 1.14
        self.view.pan = QPointF()
        self.view.set_background(main.view.background)
        self.cache_key = None
        self.tabs = QTabWidget()
        self.tabs.addTab(self.build_scene(), tr("晶体结构", "Crystal structure"))
        self.tabs.addTab(self.build_diffraction(), tr("粉末 XRD", "Powder XRD"))
        a, b, c, alpha, beta, gamma = cr.cell_parameters(self.cell)
        sg = frame.get("space_group") or tr("仅显式位点", "Explicit sites only")
        volume = abs(np.linalg.det(self.cell))
        info = QLabel(f"{sg}      a  {a:.5g}    b  {b:.5g}    c  {c:.5g} Å      "
                      f"α  {alpha:.5g}°    β  {beta:.5g}°    γ  {gamma:.5g}°      V  {volume:.6g} Å³")
        info.setProperty("role", "metadata")
        info.setWordWrap(True)
        layout = QVBoxLayout(self)
        layout.setContentsMargins(14, 12, 14, 12)
        layout.addWidget(info)
        if np.any(self.sites[:, 4] != 1):
            layout.addWidget(note(tr("包含部分占有位点。预览叠加显示，衍射按占有率加权。",
                                     "Partial occupancies are overlaid. Diffraction is occupancy-weighted.")))
        layout.addWidget(self.tabs, 1)
        self.timer = QTimer(self)
        self.timer.setSingleShot(True)
        self.timer.timeout.connect(self.refresh)
        for widget in self.repeats + self.hkl + [self.offset, self.cutoff]:
            widget.valueChanged.connect(self.schedule)
        for box in (self.edges, self.boundary, self.plane, self.poly):
            box.toggled.connect(self.schedule)
        for box in (self.center, self.neighbor):
            box.currentIndexChanged.connect(self.schedule)
        self.refresh()

    def build_scene(self):
        split = QSplitter()
        scene = QWidget()
        layout = QVBoxLayout(scene)
        layout.setContentsMargins(9, 9, 9, 9)
        self.labels = QCheckBox(tr("元素", "Elements"))
        self.labels.toggled.connect(self.set_labels)
        self.box = QCheckBox(tr("晶胞边框", "Cell"))
        self.box.setChecked(True)
        self.box.toggled.connect(self.view.set_cell_visible)
        layout.addLayout(row(tr("沿轴查看", "View along"), *[
            button(axis, lambda checked=False, i=i: self.orient(self.cell[i]))
            for i, axis in enumerate("abc")], button(tr("复位", "Reset"), self.view.reset_camera),
            None, self.labels, self.box))
        self.view.setMinimumSize(330, 270)
        layout.addWidget(self.view, 1)
        self.status = note("")
        layout.addWidget(self.status)
        layout.addLayout(row(button(tr("导出 PNG", "Export PNG"), self.export_png),
                             button(tr("导出 CIF", "Export CIF"), self.save_cif),
                             None, button(tr("在工作台打开超胞", "Open Supercell in Workbench"), self.open_supercell, True)))
        split.addWidget(scene)
        form = QFrame()
        form.setObjectName("crystalSettings")
        panel = QVBoxLayout(form)
        panel.setContentsMargins(14, 14, 14, 14)
        panel.setSpacing(10)
        panel.addWidget(heading(tr("扩胞  ·  a × b × c", "Supercell  ·  a × b × c")))
        self.repeats = [spin(1, 10, 1) for _ in range(3)]
        panel.addLayout(row(*self.repeats))
        self.boundary = QCheckBox(tr("按工程边界补齐等价原子", "Show sites within project bounds")
                                  if self.bounds is not True else tr("补齐边界等价原子", "Show equivalent boundary sites"))
        self.boundary.setChecked(True)
        self.edges = QCheckBox(tr("按工程距离规则显示连线", "Contacts by project cutoffs") if self.contact_rules
                               else tr("按共价半径显示近邻连线", "Contacts by covalent radii"))
        self.edges.setChecked(True)
        panel.addWidget(self.boundary)
        panel.addWidget(self.edges)
        panel.addWidget(heading(tr("晶面  ·  h k l", "Lattice plane  ·  h k l")))
        self.plane = QCheckBox(tr("显示晶面", "Show plane"))
        self.hkl = [spin(-9999, 9999, i) for i in (1, 1, 1)]
        self.offset = spin(-99, 99, 0, 2)
        panel.addLayout(row(*self.hkl))
        panel.addLayout(row(tr("中心偏移 / d", "Offset from center / d"), None, self.offset))
        panel.addLayout(row(self.plane, None, button(tr("沿法向查看", "View normal"), self.normal)))
        self.spacing = note("")
        panel.addWidget(self.spacing)
        panel.addWidget(heading(tr("配位多面体", "Coordination polyhedra")))
        self.poly = QCheckBox(tr("显示周期配位壳层", "Show periodic coordination shell"))
        self.center, self.neighbor = QComboBox(), QComboBox()
        elements = [cr.gemmi.Element(z) for z in sorted(set(self.sites[:, 0].astype(int).tolist()))]
        for box in (self.center, self.neighbor):
            for e in elements:
                box.addItem(e.name, e.atomic_number)
        self.center.setCurrentIndex(next((i for i, el in enumerate(elements) if el.is_metal), 0))
        self.neighbor.setCurrentIndex(next((i for i, el in enumerate(elements) if el.name == "O"), 0))
        self.cutoff = spin(.1, 15., 2.8, 2)
        panel.addWidget(self.poly)
        panel.addLayout(row(tr("中心", "Center"), self.center, None, tr("近邻", "Neighbor"), self.neighbor))
        panel.addLayout(row(tr("截断距离 / Å", "Cutoff / Å"), None, self.cutoff))
        self.coordination = note("")
        panel.addWidget(self.coordination)
        panel.addStretch()
        panel.addWidget(note(tr("近邻连线和多面体仅供几何参考。导出 CIF 时保留占有率，去除边界副本。",
                                "Contacts and polyhedra are geometric guides. CIF retains occupancies and omits boundary copies.")))
        scroll = QScrollArea()
        scroll.setWidgetResizable(True)
        scroll.setWidget(form)
        scroll.setFrameShape(QFrame.Shape.NoFrame)
        scroll.setMinimumWidth(280)
        split.addWidget(scroll)
        split.setChildrenCollapsible(False)
        split.setSizes([800, 310])
        return split

    def set_labels(self, checked):
        self.view.show_element_labels = checked
        self.view.update()

    def orient(self, direction):
        v = QVector3D(*map(float, direction)).normalized()
        rotation = QQuaternion.rotationTo(v, QVector3D(0, 0, 1))
        self.view.apply_camera((rotation, self.view.zoom, 0., 0.))

    def plane_geometry(self):
        return cr.plane_section(self.cell, self.counts(), [b.value() for b in self.hkl], self.offset.value())

    def normal(self):
        try:
            self.orient(self.plane_geometry()[2])
        except ValueError as exc:
            self.spacing.setText(error_text(exc))

    def counts(self):
        return tuple(box.value() for box in self.repeats)

    def schedule(self):
        self.timer.start(100)

    def refresh(self):
        self.timer.stop()
        counts = self.counts()
        key = counts, self.bounds if self.boundary.isChecked() else False, self.edges.isChecked()
        self.view.crystal_layers = []
        self.coordination.clear()
        self.spacing.clear()
        try:
            if self.cache_key != key:
                frame = cr.scene_frame(self.cell, self.sites, *key, colors=self.site_colors, rules=self.contact_rules)
                self.view.clear_selection()
                self.view.set_data({"frames": [frame]})
                self.cache_key = key
            self.status.setText(tr("原晶胞 %d 个位点    ·    扩胞 %d 个位点    ·    含边界显示 %d 个",
                                   "Unit cell  %d sites    ·    Supercell  %d    ·    Displayed  %d") %
                                (len(self.sites), len(self.sites) * np.prod(counts), len(self.view.current()["atoms"])))
        except ValueError as exc:
            self.cache_key = None
            self.view.set_data(None)
            self.status.setText(error_text(exc))
            return
        try:
            polygon, spacing, _ = self.plane_geometry()
            self.spacing.setText(f"d = {spacing:.6f} Å")
            if self.plane.isChecked():
                self.view.crystal_layers.append(("plane", [polygon]))
        except ValueError as exc:
            self.spacing.setText(error_text(exc))
        if self.poly.isChecked():
            try:
                faces, numbers = cr.coordination(self.cell, self.sites, counts, self.center.currentData(),
                                                 self.neighbor.currentData(), self.cutoff.value())
                self.coordination.setText(tr("几何配位数  ", "Neighbor counts  ") + ", ".join(map(str, numbers)) +
                                          ("" if faces else tr("  ·  未形成多面体", "  ·  No 3D hull")))
                if faces:
                    self.view.crystal_layers.append(("shell", faces))
            except ValueError as exc:
                self.coordination.setText(error_text(exc))
        self.view.update()

    def export_png(self):
        self.refresh()
        if self.cache_key is not None:
            self.main.export_view_png(self.view)

    def snapshot(self):
        self.refresh()
        if self.cache_key is not None:
            return cr.cif_text(self.cell, self.sites, self.counts())

    def save_cif(self):
        text = self.snapshot()
        if text:
            path, _ = QFileDialog.getSaveFileName(self, tr("导出晶胞", "Export cell"), "supercell.cif", "CIF (*.cif)")
            if path:
                try:
                    Path(path).write_text(text, encoding="utf-8")
                except OSError as exc:
                    QMessageBox.warning(self, "CIF", str(exc))

    def open_supercell(self):
        text = self.snapshot()
        if text:
            name = "supercell-" + "x".join(map(str, self.counts())) + ".cif"
            self.main.open_supercell(text, name)
            self.accept()

    def build_diffraction(self):
        page = QWidget()
        layout = QVBoxLayout(page)
        self.wavelength = spin(.1, 5., 1.5406, 5)
        self.low, self.high = spin(.1, 178., 5., 1), spin(1., 179., 80., 1)
        layout.addLayout(row("λ / Å", self.wavelength, None, "2θ / °", self.low, "–", self.high, None,
                             button(tr("计算衍射图", "Calculate pattern"), self.diffraction, True)))
        self.pattern = ce.PlotWidget(drag_zoom=True)
        self.pattern.x_padding = .015
        self.pattern.monochrome = False
        self.peaks = QTableWidget(0, 4)
        self.peaks.setEditTriggers(QAbstractItemView.EditTrigger.NoEditTriggers)
        self.peaks.setSelectionBehavior(QAbstractItemView.SelectionBehavior.SelectRows)
        self.peaks.setHorizontalHeaderLabels(["2θ / °", "d / Å", "I / %", "h k l"])
        self.peaks.setAlternatingRowColors(True)
        self.peaks.setShowGrid(False)
        self.peaks.verticalHeader().hide()
        self.peaks.horizontalHeader().setSectionResizeMode(QHeaderView.ResizeMode.Stretch)
        self.peaks.cellClicked.connect(self.peak_plane)
        split = QSplitter()
        split.addWidget(self.pattern)
        split.addWidget(self.peaks)
        split.setSizes([740, 370])
        layout.addWidget(split, 1)
        layout.addWidget(note(tr("理想粉末棒图，基于原晶胞，计入占有率、原子散射因子与洛伦兹偏振因子。未计热振动、择优取向和仪器展宽。单击峰表查看代表晶面。",
                                 "Ideal stick pattern of the unit cell with occupancy, atomic scattering and Lorentz–polarization factors. No thermal motion, texture or instrument broadening. Click a peak to view a representative plane.")))
        self.png = button(tr("导出 PNG", "Export PNG"), self.save_pattern)
        self.csv = button(tr("导出峰表", "Export peaks"), self.save_peaks)
        self.summary = note("")
        layout.addLayout(row(self.summary, None, self.csv, self.png))
        for field in (self.low, self.high, self.wavelength):
            field.valueChanged.connect(self.clear_pattern)
        self.clear_pattern()
        return page

    def clear_pattern(self):
        self.rows = []
        self.pattern.set_data("", "2θ / °", "I / %", [])
        self.peaks.setRowCount(0)
        self.csv.setEnabled(False)
        self.png.setEnabled(False)
        self.summary.setText(tr("请核对波长及 2θ 范围后点击计算。", "Check λ and the 2θ range, then calculate."))

    def diffraction(self):
        self.clear_pattern()
        try:
            self.rows = cr.powder(self.cell, self.sites, self.wavelength.value(), self.low.value(), self.high.value())
        except (RuntimeError, ValueError) as exc:
            self.summary.setText(error_text(exc))
            return
        self.pattern.set_data(f"XRD    λ = {self.wavelength.value():.5f} Å", "2θ / °", "I / %", [],
                              [(x, y, "#1565a3") for x, d, y, hkl in self.rows])
        self.peaks.setRowCount(len(self.rows))
        for i, (x, d, y, hkl) in enumerate(self.rows):
            for j, content in enumerate((f"{x:.4f}", f"{d:.5f}", f"{y:.3f}", " ".join(map(str, hkl)))):
                item = QTableWidgetItem(content)
                item.setTextAlignment(Qt.AlignmentFlag.AlignCenter)
                self.peaks.setItem(i, j, item)
        self.csv.setEnabled(bool(self.rows))
        self.png.setEnabled(bool(self.rows))
        self.summary.setText(tr("共 %d 个峰", "%d peaks") % len(self.rows))

    def peak_plane(self, index, column):
        for box, v in zip(self.hkl, self.rows[index][3]):
            box.setValue(v)
        self.offset.setValue(0)
        self.plane.setChecked(True)
        self.tabs.setCurrentIndex(0)
        self.refresh()

    def save_pattern(self):
        path, _ = QFileDialog.getSaveFileName(self, "XRD", "XRD.png", "PNG (*.png)")
        if path and not self.pattern.export_png(path):
            QMessageBox.warning(self, "XRD", tr("写入失败。", "Could not save image."))

    def save_peaks(self):
        path, _ = QFileDialog.getSaveFileName(self, "XRD", "XRD.csv", "CSV (*.csv)")
        if path:
            try:
                with open(path, "w", encoding="utf-8-sig") as out:
                    out.write("wavelength_A,2theta_deg,d_A,I_percent,h,k,l\n")
                    for x, d, y, hkl in self.rows:
                        out.write(",".join(map(str, (self.wavelength.value(), x, d, y, *hkl))) + "\n")
            except OSError as exc:
                QMessageBox.warning(self, "XRD", str(exc))
