"""Research-oriented analysis tools for ChemView.

This module is intentionally self-contained so it can be added without
disturbing the main application.  It provides:

* energetic reaction profiles assembled from several calculation outputs,
* a thermochemistry summary table with 1 atm -> 1 M and qRRHO corrections,
* enriched spectra (broadening, peak labels, overlay) and vector export.

All user-facing strings go through :class:`chemview_i18n.Message` so the
widgets follow the live Chinese/English language switch.
"""

from __future__ import annotations

import csv
import math
import re
from pathlib import Path

import numpy as np

from chemview_i18n import (
    Message, add_action, add_item, add_items, bind_text, combo_text, display,
    error_text, text_widget,
)
from PySide6.QtCore import QPointF, QRectF, QSize, Qt, Signal
from PySide6.QtGui import (
    QColor, QFontMetricsF, QImage, QPainter, QPen, QPdfWriter, QPageSize,
)
from PySide6.QtSvg import QSvgGenerator
from PySide6.QtWidgets import (
    QAbstractItemView, QApplication, QCheckBox, QComboBox, QDialog, QDoubleSpinBox,
    QFileDialog, QHBoxLayout, QHeaderView, QLabel, QLineEdit, QMessageBox, QPlainTextEdit,
    QPushButton, QSpinBox, QSplitter, QTableWidget, QTableWidgetItem, QVBoxLayout, QWidget,
)

# --------------------------------------------------------------------------
# Shared constants and text helpers
# --------------------------------------------------------------------------

HARTREE2KCAL = 627.5094740631
HARTREE2KJ = 2625.4996394799
HARTREE2EV = 27.211386245988
R_KCAL = 0.00198720425864083  # kcal / (mol K)
R_HARTREE = R_KCAL / HARTREE2KCAL      # Eh / (mol K)  (= R_KCAL / HARTREE2KCAL)
# Ideal-gas standard-state change 1 atm (24.465 L/mol) -> 1 M at 298.15 K.
STANDARD_STATE_1ATM_TO_1M_KCAL = R_KCAL * 298.15 * math.log(24.4654)

ENERGY_UNITS = (
    ("kcal/mol", HARTREE2KCAL),
    ("kJ/mol", HARTREE2KJ),
    ("eV", HARTREE2EV),
    ("Eh", 1.0),
)

_NUM = r"[-+]?(?:\d+\.?\d*|\.\d+)(?:[DdEe][-+]?\d+)?"


def _to_float(text):
    return float(str(text).strip().replace("D", "E").replace("d", "e"))


def _fmt(value, digits=4):
    return "—" if value is None else f"{value:.{digits}f}"


# --------------------------------------------------------------------------
# Parsing calculation outputs
# --------------------------------------------------------------------------

_THERMO_LABELS = (
    ("ZPE", "Zero-point correction="),
    ("E_thermal_corr", "Thermal correction to Energy="),
    ("H_thermal_corr", "Thermal correction to Enthalpy="),
    ("G_thermal_corr", "Thermal correction to Gibbs Free Energy="),
    ("E_ZPE", "Sum of electronic and zero-point Energies="),
    ("E_thermal", "Sum of electronic and thermal Energies="),
    ("H_thermal", "Sum of electronic and thermal Enthalpies="),
    ("G_thermal", "Sum of electronic and thermal Free Energies="),
)
_SCF_RE = re.compile(r"SCF Done:\s*E\([^)]*\)\s*=\s*(" + _NUM + r")")
_METHOD_RE = re.compile(r"^\s*#p?\s", re.I)
_CHARGE_RE = re.compile(r"Charge =\s*(-?\d+)\s+Multiplicity =\s*(\d+)")


class JobRecord:
    """ thermochemistry / energy snapshot of one calculation output. """

    def __init__(self, path):
        self.path = str(path)
        self.name = Path(path).name
        self.label = Path(path).stem
        self.method = ""
        self.charge = None
        self.mult = None
        self.energy = None          # electronic energy (last SCF Done)
        self.thermo = {}            # key -> float (Eh)
        self.freqs = []             # all harmonic frequencies (cm^-1)
        self.freq_line = None       # first mode in the source log (1-based)
        self.imag = []              # negative frequencies (cm^-1)
        self.converged = None       # True / False / None (unknown)
        self.ts = False             # user-marked transition state
        self.kind = ""
        self.error = ""

    @property
    def g_thermal(self):
        return self.thermo.get("G_thermal")

    @property
    def n_imag(self):
        return len(self.imag)

    def energy_by_kind(self, kind):
        if kind == "E_elec":
            return self.energy
        return self.thermo.get(kind)


def parse_job(path, text=None):
    """Parse a Gaussian / ORCA output into a :class:`JobRecord`.

    Parsing is deliberately tolerant: missing fields stay ``None`` and do not
    raise, so one incomplete job cannot break a whole reaction profile.
    """
    record = JobRecord(path)
    if text is None:
        if str(path).lower().endswith(".gz"):
            import gzip
            with gzip.open(path,"rt",encoding="utf-8",errors="replace") as stream:
                text=stream.read()
        else:
            text = Path(path).read_text(encoding="utf-8", errors="replace")
    from chemview_audit import job_meta
    return job_meta(record, text)


# --------------------------------------------------------------------------
# Thermochemistry corrections
# --------------------------------------------------------------------------

def standard_state_correction(kind="1atm_to_1M", temperature=298.15):
    """Ideal-gas standard state correction per species, Eh."""
    if not math.isfinite(temperature) or temperature<=0 or kind not in ("1atm_to_1M","1M_to_1atm"):
        raise ValueError("Invalid standard state or temperature")
    value=R_HARTREE*temperature*math.log(.08205736608096*temperature)
    return value if kind=="1atm_to_1M" else -value


def qrrho_entropy_correction(freqs, temperature=298.15, cutoff=100.):
    from chemview_audit import entropy_shift
    return entropy_shift(freqs,temperature,cutoff,R_HARTREE)


ENERGY_KINDS = (
    ("E_elec", Message("电子能 E(elec)", "Electronic energy E(elec)")),
    ("E_ZPE", Message("电子 + ZPE", "Electronic + ZPE")),
    ("E_thermal", Message("电子 + 热能 E", "Electronic + thermal E")),
    ("H_thermal", Message("电子 + 热能 H", "Electronic + thermal H")),
    ("G_thermal", Message("电子 + 自由能 G", "Electronic + Gibbs G")),
)


# --------------------------------------------------------------------------
# Reaction profile plot widget (self-contained painter, vector export)
# --------------------------------------------------------------------------

class ProfileWidget(QWidget):
    """Profile diagram: one horizontal step per stationary point.

    ``points`` is a list of dicts with keys ``label``, ``value`` (relative
    energy), ``absolute`` (Eh), ``ts`` (bool), ``imag`` (int) and ``note``.
    The painter is shared by screen rendering and vector export.
    """

    point_clicked = Signal(int)

    def __init__(self, parent=None):
        super().__init__(parent)
        self.points = []
        self.unit = "kcal/mol"
        self.title = Message("反应能量剖面", "Reaction Energy Profile")
        self._step_rects = []
        self.setMinimumHeight(260)
        from chemview_extras import ui_font_rel
        self._font = ui_font_rel

    def set_data(self, points, unit):
        self.points = list(points)
        self.unit = unit
        self.update()

    def _range(self):
        values = [p["value"] for p in self.points if p.get("value") is not None]
        if not values:
            return -1.0, 1.0
        low, high = min(values + [0.0]), max(values + [0.0])
        span = high - low
        pad = span * 0.15 if span > 1e-9 else 1.0
        return low - pad, high + pad

    def paintEvent(self, event):
        painter = QPainter(self)
        self.draw(painter, QRectF(self.rect()), on_screen=True)
        painter.end()

    def draw(self, painter, rect, *, on_screen=False):
        painter.setRenderHint(QPainter.RenderHint.Antialiasing, True)
        painter.setRenderHint(QPainter.RenderHint.TextAntialiasing, True)
        painter.fillRect(rect, QColor("#ffffff"))
        if not self.points:
            return
        font_small = self._font(-1)
        font_bold = self._font(0, True)
        metrics = QFontMetricsF(font_small)
        pad = 22.0
        title_h = QFontMetricsF(font_bold).height() + 8
        top = rect.top() + pad + title_h
        bottom = rect.bottom() - pad - metrics.height() * 2.6
        left = rect.left() + pad + metrics.height() * 3.2
        right = rect.right() - pad
        if right <= left or bottom <= top:
            return
        low, high = self._range()
        n = len(self.points)
        step = (right - left) / max(n, 1)
        centers = [left + step * (i + 0.5) for i in range(n)]

        def y_of(value):
            return bottom - (value - low) / (high - low) * (bottom - top)

        ink = QColor("#202428")
        axis = QPen(ink, 1.1)
        painter.setPen(axis)
        painter.drawLine(QPointF(left, top), QPointF(left, bottom))
        painter.drawLine(QPointF(left, bottom), QPointF(right, bottom))
        # Energy ticks.
        span = high - low
        ticks = 5
        for k in range(ticks + 1):
            value = low + span * k / ticks
            y = y_of(value)
            painter.setPen(QPen(QColor("#e2e8f0"), 0.8))
            painter.drawLine(QPointF(left, y), QPointF(right, y))
            painter.setPen(QPen(ink, 0.8))
            painter.drawLine(QPointF(left - 4, y), QPointF(left, y))
            label = f"{value:.1f}"
            painter.setFont(font_small)
            painter.drawText(QPointF(left - 6 - metrics.horizontalAdvance(label), y + metrics.ascent() / 2), label)
        # Reference (zero) line.
        if low < 0 < high:
            painter.setPen(QPen(QColor("#94a3b8"), 1.0, Qt.PenStyle.DashLine))
            painter.drawLine(QPointF(left, y_of(0.0)), QPointF(right, y_of(0.0)))

        # Connecting path.
        painter.setPen(QPen(QColor("#64748b"), 1.6, Qt.PenStyle.SolidLine))
        prev = None
        for point, cx in zip(self.points, centers):
            if point.get("value") is None:
                prev = None
                continue
            here = QPointF(cx, y_of(point["value"]))
            if prev is not None:
                painter.drawLine(prev, here)
            prev = here

        # Steps and labels.
        rects = []
        for i, (point, cx) in enumerate(zip(self.points, centers)):
            value = point.get("value")
            color = QColor("#c2410c") if point.get("ts") else QColor("#1d4ed8")
            if value is None:
                rects.append((0,0,-1,-1))
                continue
            y = y_of(value)
            half = step * 0.32
            painter.setPen(QPen(color, 2.6))
            painter.drawLine(QPointF(cx - half, y), QPointF(cx + half, y))
            # vertical drop to baseline
            painter.setPen(QPen(QColor("#cbd5e1"), 1.0, Qt.PenStyle.DotLine))
            painter.drawLine(QPointF(cx, y), QPointF(cx, bottom))
            # label above step
            painter.setFont(font_bold)
            painter.setPen(color)
            name = QFontMetricsF(font_bold).elidedText(str(display(point.get("label", ""))),Qt.ElideRight,max(1,int(step-6)))
            tw = metrics.horizontalAdvance(name)
            painter.drawText(QPointF(cx - tw / 2, y - 9), name)
            # energy value below step
            painter.setFont(font_small)
            val_text = _fmt(value, 1)
            painter.setPen(ink)
            painter.drawText(QPointF(cx - metrics.horizontalAdvance(val_text) / 2, y + 15), val_text)
            # imag marker
            if point.get("ts") and point.get("imag"):
                im = f"{point['imag']}×i"
                painter.setPen(QColor("#c2410c"))
                painter.drawText(QPointF(cx - metrics.horizontalAdvance(im) / 2, y + 28), im)
            rects.append((cx - half, y - 12, cx + half, y + 12))

        # Title and axis caption.
        painter.setFont(font_bold)
        painter.setPen(ink)
        painter.drawText(QPointF(left, rect.top() + pad + QFontMetricsF(font_bold).ascent()),
                         str(display(self.title)))
        painter.setFont(font_small)
        caption = Message("相对能量 / %s", "Relative energy / %s") % self.unit
        painter.drawText(QPointF((left + right) / 2 - metrics.horizontalAdvance(str(display(caption))) / 2,
                                 rect.bottom() - pad / 2), str(display(caption)))
        if on_screen:
            self._step_rects = rects

    def export(self, path, kind, width=2400, height=1400):
        """Export the diagram as PNG, SVG or PDF.  Returns True on success."""
        target = Path(path)
        if kind == "png":
            image = QImage(width, height, QImage.Format.Format_RGB32)
            image.fill(Qt.white)
            painter = QPainter(image)
            painter.scale(width / 1200, height / 700)
            self.draw(painter, QRectF(0, 0, 1200, 700))
            painter.end()
            return image.save(str(target), "PNG")
        if kind == "svg":
            generator = QSvgGenerator()
            generator.setFileName(str(target))
            generator.setSize(QSize(width, height))
            generator.setViewBox(QRectF(0, 0, 1200, 700))
            generator.setTitle(str(display(self.title)))
            painter = QPainter(generator)
            self.draw(painter, QRectF(0, 0, 1200, 700))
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

    def mousePressEvent(self, event):
        pos = event.position()
        for i, (x0, y0, x1, y1) in enumerate(self._step_rects):
            if x0 <= pos.x() <= x1 and y0 <= pos.y() <= y1:
                self.point_clicked.emit(i)
                return
        super().mousePressEvent(event)


# --------------------------------------------------------------------------
# Shared table helpers
# --------------------------------------------------------------------------

def _make_table():
    table = QTableWidget()
    table.setEditTriggers(QAbstractItemView.EditTrigger.NoEditTriggers)
    table.setSelectionBehavior(QAbstractItemView.SelectionBehavior.SelectRows)
    table.setAlternatingRowColors(True)
    table.verticalHeader().hide()
    table.horizontalHeader().setSectionResizeMode(QHeaderView.ResizeMode.ResizeToContents)
    table.horizontalHeader().setStretchLastSection(True)
    return table


def _export_table_csv(table, headers, parent, filename="table.csv"):
    path, _ = QFileDialog.getSaveFileName(parent, display(Message("保存 CSV")), filename,
                                          "CSV (*.csv)")
    if not path:
        return False
    with open(path, "w", newline="", encoding="utf-8-sig") as stream:
        writer = csv.writer(stream)
        writer.writerow([display(h) for h in headers])
        for row in range(table.rowCount()):
            writer.writerow([table.item(row, col).text() if table.item(row, col) else ""
                             for col in range(table.columnCount())])
    return True


# --------------------------------------------------------------------------
# Feature 1a: Reaction energy profile
# --------------------------------------------------------------------------

class ReactionProfileDialog(QDialog):
    """Build an energy profile from several calculation output files.

    Files are listed in reaction order; rows can be reordered, renamed and
    toggled as transition states.  Relative energies are computed from the
    chosen energy kind and reference point.
    """

    def __init__(self, parent=None, paths=None):
        super().__init__(parent)
        bind_text(self, "setWindowTitle", Message("反应能量剖面", "Reaction Energy Profile"))
        self.resize(1120, 760)
        self.records = []
        self.headers = [
            Message("标签", "Label"), Message("类型", "Type"), Message("文件", "File"),
            Message("方法", "Method"), Message("电荷/自旋", "Charge/Mult"),
            Message("能量 / Eh", "Energy / Eh"), Message("虚频", "Imag. freq"),
            Message("正常终止", "Normal exit"), Message("TS", "TS"),
        ]

        layout = QVBoxLayout(self)
        controls = QHBoxLayout()
        controls.addWidget(text_widget(QPushButton, Message("添加文件…", "Add Files…")))
        self.add_btn = controls.itemAt(controls.count() - 1).widget()
        self.add_btn.clicked.connect(self.add_files)
        for text, slot in ((Message("上移", "Move Up"), self.move_up),
                           (Message("下移", "Move Down"), self.move_down),
                           (Message("移除", "Remove"), self.remove_selected)):
            btn = text_widget(QPushButton, text)
            btn.clicked.connect(slot)
            controls.addWidget(btn)
        controls.addStretch(1)
        controls.addWidget(text_widget(QLabel, Message("能量基准", "Energy basis")))
        self.kind_combo = QComboBox()
        for key, name in ENERGY_KINDS:
            add_item(self.kind_combo, name, key)
        self.kind_combo.setCurrentIndex(self.kind_combo.findData("G_thermal"))
        controls.addWidget(self.kind_combo)
        controls.addWidget(text_widget(QLabel, Message("参考点", "Reference")))
        self.ref_combo = QComboBox()
        add_item(self.ref_combo, Message("第一个点", "First point"), "first")
        add_item(self.ref_combo, Message("最低点", "Lowest point"), "lowest")
        add_item(self.ref_combo, Message("手动指定…", "Choose…"), "manual")
        controls.addWidget(self.ref_combo)
        self.reference_step = QSpinBox()
        self.reference_step.setRange(1,1000000)
        self.reference_step.setPrefix("N° ")
        self.reference_step.setEnabled(False)
        self.reference_step.valueChanged.connect(self.refresh)
        self.ref_combo.currentIndexChanged.connect(lambda: self.reference_step.setEnabled(self.ref_combo.currentData()=="manual"))
        controls.addWidget(self.reference_step)
        controls.addWidget(text_widget(QLabel, Message("单位", "Unit")))
        self.unit_combo = QComboBox()
        for unit, _ in ENERGY_UNITS:
            add_item(self.unit_combo, unit)
        self.unit_combo.setCurrentIndex(0)
        controls.addWidget(self.unit_combo)
        layout.addLayout(controls)

        self.table = _make_table()
        self.table.setColumnCount(len(self.headers))
        bind_text(self.table, "setHorizontalHeaderLabels", self.headers)
        self.table.setEditTriggers(QAbstractItemView.DoubleClicked|QAbstractItemView.EditKeyPressed)
        self.table.itemChanged.connect(self.on_item_changed)
        layout.addWidget(self.table, 1)

        self.plot = ProfileWidget(self)
        self.plot.point_clicked.connect(self.on_point_clicked)
        layout.addWidget(self.plot, 2)

        footer = QHBoxLayout()
        for text, slot in ((Message("导出图…", "Export Figure…"), self.export_figure),
                           (Message("导出表 CSV…", "Export Table CSV…"), self.export_csv)):
            btn = text_widget(QPushButton, text)
            btn.clicked.connect(slot)
            footer.addWidget(btn)
        footer.addStretch(1)
        self.hint = text_widget(QLabel, Message(
            "双击标签可改名；勾选 TS 标记为过渡态。",
            "Double-click a label to rename; tick TS to mark transition states."))
        self.hint.setProperty("role", "muted")
        footer.addWidget(self.hint)
        close_btn = text_widget(QPushButton, Message("关闭", "Close"))
        close_btn.clicked.connect(self.close)
        footer.addWidget(close_btn)
        layout.addLayout(footer)

        self.kind_combo.currentIndexChanged.connect(self.refresh)
        self.ref_combo.currentIndexChanged.connect(self.refresh)
        self.unit_combo.currentIndexChanged.connect(self.refresh)
        if paths:
            self.load_paths(paths)
        self.refresh()

    # -- data management ---------------------------------------------------
    def add_files(self):
        paths, _ = QFileDialog.getOpenFileNames(
            self, display(Message("选择计算输出文件", "Select calculation outputs")), "",
            "Log/Out (*.log *.out *.log.gz);;All files (*)")
        if paths:
            self.load_paths(paths)

    def load_paths(self, paths):
        for path in paths:
            try:
                self.records.append(parse_job(path))
            except (OSError, ValueError) as exc:
                QMessageBox.warning(self, self.windowTitle(), f"{path}\n{error_text(exc)}")
        self.rebuild_table()
        self.refresh()

    def current_row(self):
        return self.table.currentRow()

    def move_up(self):
        row = self.current_row()
        if row > 0:
            self.records[row - 1], self.records[row] = self.records[row], self.records[row - 1]
            self.rebuild_table()
            self.table.selectRow(row - 1)
            self.refresh()

    def move_down(self):
        row = self.current_row()
        if 0 <= row < len(self.records) - 1:
            self.records[row + 1], self.records[row] = self.records[row], self.records[row + 1]
            self.rebuild_table()
            self.table.selectRow(row + 1)
            self.refresh()

    def remove_selected(self):
        row = self.current_row()
        if row >= 0:
            self.records.pop(row)
            self.rebuild_table()
            self.refresh()

    def rebuild_table(self):
        self.table.blockSignals(True)
        self.table.setRowCount(len(self.records))
        for i, record in enumerate(self.records):
            values = [
                record.label, record.kind, record.name, record.method,
                f"{record.charge if record.charge is not None else '-'}/{record.mult or '-'}", _fmt(record.energy, 6),
                str(record.n_imag) if record.freqs else "—",
                {True: "YES", False: "NO", None: "—"}[record.converged],
                "YES" if record.ts else "NO",
            ]
            for j, value in enumerate(values):
                item = QTableWidgetItem(str(value))
                if j == 6 and record.freq_line:
                    item.setToolTip(display(Message("频率原文第 %d 行", "Frequencies at line %d") % record.freq_line))
                if j!=0:
                    item.setFlags(item.flags() & ~Qt.ItemIsEditable)
                if j==8:
                    item.setFlags(item.flags() | Qt.ItemIsUserCheckable)
                    item.setCheckState(Qt.Checked if record.ts else Qt.Unchecked)
                    item.setText("")
                if j in (5, 6, 7):
                    item.setTextAlignment(Qt.AlignmentFlag.AlignCenter)
                self.table.setItem(i, j, item)
        self.table.blockSignals(False)
        if self.records:
            self.table.selectRow(0)

    def on_item_changed(self, item):
        if item.column() == 0 and 0 <= item.row() < len(self.records):
            self.records[item.row()].label = item.text()
            self.refresh()
        elif item.column() == 8 and 0 <= item.row() < len(self.records):
            self.records[item.row()].ts = item.checkState()==Qt.Checked
            self.refresh()

    def on_point_clicked(self, index):
        if 0 <= index < len(self.records):
            self.table.selectRow(index)

    # -- computation -------------------------------------------------------
    def _relative_values(self):
        kind = self.kind_combo.currentData()
        factor = dict(ENERGY_UNITS)[self.unit_combo.currentText()]
        records = self.records
        absolute = [r.energy_by_kind(kind) if r.usable else None for r in records]
        usable = [v for v in absolute if v is not None]
        if not usable:
            return [None] * len(records), None
        mode = self.ref_combo.currentData()
        if mode == "first":
            reference = absolute[0]
        elif mode == "lowest":
            reference = min(usable)
        else:
            idx=self.reference_step.value()-1
            reference=absolute[idx] if idx<len(absolute) else None
        if reference is None:
            return [None]*len(records),None
        relative = [(v - reference) * factor if v is not None else None for v in absolute]
        return relative, reference

    def refresh(self):
        relative, reference = self._relative_values()
        unit = self.unit_combo.currentText()
        points = []
        for record, value in zip(self.records, relative):
            if record.ts:
                is_ts = True
            else:
                is_ts = False  # require explicit assignment
            points.append({
                "label": record.label,
                "value": value,
                "absolute": record.energy_by_kind(self.kind_combo.currentData()),
                "ts": is_ts,
                "imag": record.n_imag,
            })
        self.plot.set_data(points, unit)

    # -- export ------------------------------------------------------------
    def export_figure(self):
        formats = "SVG (*.svg);;PDF (*.pdf);;PNG (*.png)"
        path, selected = QFileDialog.getSaveFileName(
            self, display(Message("导出反应剖面图", "Export Reaction Profile")), "reaction-profile.svg",
            formats)
        if not path:
            return
        kind = "svg" if "SVG" in selected else "pdf" if "PDF" in selected else "png"
        if not self.plot.export(path, kind):
            QMessageBox.warning(self, self.windowTitle(),
                                display(Message("无法导出图形。", "Could not export the figure.")))

    def export_csv(self):
        relative, reference = self._relative_values()
        path,_=QFileDialog.getSaveFileName(self,"ChemView","reaction-profile.csv","CSV (*.csv)")
        if not path:return
        import io
        from chemview_session import write_bytes
        output=io.StringIO(newline="")
        writer=csv.writer(output)
        kind=self.kind_combo.currentData()
        writer.writerow(["Label","Source","Route","TS","Usable",kind+" / Eh","Reference / Eh","Relative / "+self.unit_combo.currentText()])
        for r,value in zip(self.records,relative):
            writer.writerow([r.label,r.path,r.method,r.ts,r.usable,r.energy_by_kind(kind),reference,value])
        write_bytes(path,output.getvalue().encode("utf-8-sig"))


# --------------------------------------------------------------------------
# Feature 1b: Thermochemistry summary
# --------------------------------------------------------------------------

class ThermoSummaryDialog(QDialog):
    """Tabulate thermochemistry from many outputs with corrections."""

    def __init__(self, parent=None, paths=None):
        super().__init__(parent)
        bind_text(self, "setWindowTitle", Message("热力学汇总表", "Thermochemistry Summary"))
        self.resize(1180, 640)
        self.records = []
        self.temperature = 298.15
        self.apply_1m = False
        self.apply_qrrho = False

        layout = QVBoxLayout(self)
        controls = QHBoxLayout()
        add_btn = text_widget(QPushButton, Message("添加文件…", "Add Files…"))
        add_btn.clicked.connect(self.add_files)
        controls.addWidget(add_btn)
        self.temp_spin = QDoubleSpinBox()
        self.temp_spin.setRange(50, 2000)
        self.temp_spin.setValue(self.temperature)
        self.temp_spin.setSuffix(" K")
        self.temp_spin.valueChanged.connect(self._on_options)
        controls.addWidget(text_widget(QLabel, Message("温度", "Temperature")))
        controls.addWidget(self.temp_spin)
        self.corr_1m = text_widget(QCheckBox, Message("1 atm → 1 M 修正", "1 atm → 1 M correction"))
        self.corr_1m.toggled.connect(self._on_options)
        controls.addWidget(self.corr_1m)
        self.corr_qrrho = text_widget(QCheckBox, Message("qRRHO 熵修正", "qRRHO entropy correction"))
        self.corr_qrrho.toggled.connect(self._on_options)
        self.vary = text_widget(QCheckBox,Message("恒压 RRHO 变温估算","Isobaric RRHO estimate"))
        self.vary.toggled.connect(self.rebuild)
        controls.addWidget(self.vary)
        hint = text_widget(QLabel, Message("原始 H、G 保持不变。变温仅对资料齐全的 Gaussian 频率任务作恒压估算。qRRHO 仅修正正频熵，阈值 100 cm⁻¹。缺数据或末段异常时校正列留空。","Raw H and G remain unchanged. Temperature estimates assume constant pressure and complete Gaussian frequencies. qRRHO uses positive modes only, 100 cm⁻¹. Missing or failed inputs give blank corrections."))
        hint.setWordWrap(True)
        layout.addWidget(hint)
        controls.addWidget(self.corr_qrrho)
        controls.addStretch(1)
        self.table = _make_table()
        layout.addLayout(controls)
        layout.addWidget(self.table, 1)

        footer = QHBoxLayout()
        csv_btn = text_widget(QPushButton, Message("导出 CSV…", "Export CSV…"))
        csv_btn.clicked.connect(self.export_csv)
        footer.addWidget(csv_btn)
        footer.addStretch(1)
        close_btn = text_widget(QPushButton, Message("关闭", "Close"))
        close_btn.clicked.connect(self.close)
        footer.addWidget(close_btn)
        layout.addLayout(footer)

        self.headers = [
            Message("文件", "File"), Message("方法", "Method"),
            Message("ZPE / Eh", "ZPE / Eh"), Message("E(ZPE) / Eh", "E(ZPE) / Eh"),
            Message("H / Eh", "H / Eh"), Message("G / Eh", "G / Eh"),
            Message("G(校正) / Eh", "G (corr.) / Eh"),
            Message("虚频", "Imag. freq"), Message("正常终止", "Normal exit"),
            Message("原温度 / K","Source T / K"), "T / K", "H(T) / Eh", "G(T) RRHO / Eh",
            "ΔG qRRHO / Eh", "ΔG 1 M / Eh",
        ]
        if paths:
            self.load_paths(paths)
        self.rebuild()

    def add_files(self):
        paths, _ = QFileDialog.getOpenFileNames(
            self, display(Message("选择计算输出文件", "Select calculation outputs")), "",
            "Log/Out (*.log *.out);;All files (*)")
        if paths:
            self.load_paths(paths)

    def load_paths(self, paths):
        for path in paths:
            try:
                self.records.append(parse_job(path))
            except (OSError, ValueError) as exc:
                QMessageBox.warning(self, self.windowTitle(), f"{path}\n{error_text(exc)}")
        self.rebuild()

    def _on_options(self):
        self.temperature = self.temp_spin.value()
        self.apply_1m = self.corr_1m.isChecked()
        self.apply_qrrho = self.corr_qrrho.isChecked()
        self.rebuild()

    def _values(self,record):
        from chemview_audit import rrho_at
        blank=(None,)*5
        if not record.usable or record.g_thermal is None:return blank
        h=record.thermo.get("H_thermal")
        g=record.g_thermal
        if self.vary.isChecked():
            pair=rrho_at(record,self.temperature)
            if not pair:return blank
            h,g=pair
        elif (self.apply_1m or self.apply_qrrho) and (record.temperature is None or abs(record.temperature-self.temperature)>.02):
            return blank
        if self.apply_qrrho and not any(v>0 for v in record.freqs):return blank
        if self.apply_1m and (record.pressure is None or abs(record.pressure-1)>.001):return blank
        std=standard_state_correction(temperature=self.temperature) if self.apply_1m else 0.
        entropy=qrrho_entropy_correction(record.freqs,self.temperature) if self.apply_qrrho else 0.
        return g+std+entropy,h,g,entropy,std

    def _corrected_g(self,record):
        return self._values(record)[0]

    def rebuild(self):
        self.table.setColumnCount(len(self.headers))
        bind_text(self.table, "setHorizontalHeaderLabels", self.headers)
        self.table.setRowCount(len(self.records))
        for i, record in enumerate(self.records):
            value,h,g,entropy,std=self._values(record)
            values = [
                record.name, record.method,
                _fmt(record.thermo.get("ZPE"), 6),
                _fmt(record.thermo.get("E_ZPE"), 6),
                _fmt(record.thermo.get("H_thermal"), 6),
                _fmt(record.g_thermal, 6),
                _fmt(value, 8),
                str(record.n_imag) if record.freqs else "—",
                {True: "YES", False: "NO", None: "—"}[record.converged],
                _fmt(record.temperature,3),_fmt(self.temperature if self.vary.isChecked() else record.temperature,3),
                _fmt(h,8),_fmt(g,8),_fmt(entropy,9),_fmt(std,9),
            ]
            for j, value in enumerate(values):
                item = QTableWidgetItem(str(value))
                if j == 7 and record.freq_line:
                    item.setToolTip(display(Message("频率原文第 %d 行", "Frequencies at line %d") % record.freq_line))
                self.table.setItem(i, j, item)

    def export_csv(self):
        _export_table_csv(self.table, self.headers, self, "thermochemistry.csv")


# --------------------------------------------------------------------------
# Shared geometry helpers
# --------------------------------------------------------------------------

def _center_of_mass(atoms):
    """atoms: [[symbol, x, y, z], ...] -> centroid (mass-weighted)."""
    import gemmi
    total = 0.0
    acc = np.zeros(3)
    for atom in atoms:
        mass = gemmi.Element(str(atom[0]).capitalize()).weight
        acc += mass * np.asarray(atom[1:4], dtype=float)
        total += mass
    return acc / total if total else np.zeros(3)


def atoms_to_xyz(atoms, comment="Edited structure"):
    lines = [str(len(atoms)), comment]
    for atom in atoms:
        lines.append(" ".join([str(atom[0]), *(repr(float(x)) for x in atom[1:4])]))
    return "\n".join(lines) + "\n"


# --------------------------------------------------------------------------
# Feature 4: Density difference and NCI / RDG
# --------------------------------------------------------------------------

def cube_grids_compatible(a, b, tol=1e-4):
    return (a["shape"] == b["shape"] and
            np.allclose(a["origin"], b["origin"], atol=tol) and
            np.allclose(a["steps"], b["steps"], atol=tol))


def density_difference_cube(cube_a, cube_b, comment="Density difference"):
    """Return a cube dict for (A - B), reusing A's geometry and grid."""
    if not cube_grids_compatible(cube_a, cube_b):
        raise ValueError(Message("两个 cube 的网格不一致，无法相减。",
                                 "The two cubes have incompatible grids."))
    result = dict(cube_a)
    a_data = np.asarray(cube_a["data"])
    b_data = np.asarray(cube_b["data"])
    if b_data.ndim == 4 and a_data.ndim == 3:
        b_data = b_data[0]
    if a_data.ndim == 4 and b_data.ndim == 3:
        b_data = np.stack([b_data] * a_data.shape[0])
    result["data"] = a_data - b_data[:a_data.shape[0]]
    result["comment"] = comment
    result["name"] = (cube_a.get("name", "A") + " - " + cube_b.get("name", "B"))
    return result


def write_cube(cube, path, field=0):
    """Write one data field of a cube dict to a Gaussian cube file."""
    natoms = len(cube["atoms"])
    nx, ny, nz = cube["shape"]
    data = np.asarray(cube["data"])
    if data.ndim == 4:
        data = data[field]
    bohr = 0.529177210903
    origin = np.asarray(cube["origin"]) / bohr
    steps = np.asarray(cube["steps"]) / bohr
    flat = np.asarray(data).transpose(2, 1, 0).ravel()
    lines = [cube.get("comment", "ChemView cube"),
             "Generated by ChemView",
             f"{natoms:6d} {origin[0]:12.6f} {origin[1]:12.6f} {origin[2]:12.6f}"]
    for axis, count in enumerate((nx, ny, nz)):
        lines.append(f"{count:6d} {steps[axis][0]:12.6f} {steps[axis][1]:12.6f} {steps[axis][2]:12.6f}")
    symbols_z = {"H": 1, "C": 6, "N": 7, "O": 8, "F": 9, "P": 15, "S": 16,
                 "Cl": 17, "Br": 35, "I": 53}
    for atom in cube["atoms"]:
        z = atom[0]
        if isinstance(z, str):
            z = symbols_z.get(z.capitalize(), 0)
        lines.append(f"{int(z):6d} {0.0:12.6f} {float(atom[1]) / bohr:12.6f} "
                     f"{float(atom[2]) / bohr:12.6f} {float(atom[3]) / bohr:12.6f}")
    for i in range(0, len(flat), 6):
        lines.append(" ".join(f"{v:13.5E}" for v in flat[i:i + 6]))
    Path(path).write_text("\n".join(lines) + "\n", encoding="utf-8")
    return True


def rdg_scatter(rdg_cube, sign_cube, rdg_max=0.5, sign_range=0.05, max_points=60000):
    """Return (x, y) arrays of sign(lambda2)rho vs RDG for plotting."""
    rdg = np.asarray(rdg_cube["data"])
    sgn = np.asarray(sign_cube["data"])
    if rdg.shape[:3] != sgn.shape[:3]:
        raise ValueError(Message("RDG 与 sign(λ2)ρ 的网格维度不一致。",
                                 "RDG and sign(lambda2)rho grids differ."))
    if rdg.ndim == 4:
        rdg = rdg[0]
    if sgn.ndim == 4:
        sgn = sgn[0]
    mask = (rdg >= 0) & (rdg <= rdg_max) & (np.abs(sgn) <= sign_range)
    x, y = sgn[mask], rdg[mask]
    if x.size > max_points:
        idx = np.linspace(0, x.size - 1, max_points).astype(int)
        x, y = x[idx], y[idx]
    return x, y


class ScatterWidget(QWidget):
    """RDG vs sign(lambda2)rho scatter plot with NCI colouring."""

    def __init__(self, parent=None):
        super().__init__(parent)
        self.x = np.array([])
        self.y = np.array([])
        self.c = np.array([])
        self.setMinimumHeight(220)

    def set_data(self, x, y):
        self.x = np.asarray(x, dtype=float)
        self.y = np.asarray(y, dtype=float)
        self.c = self.x  # colour by sign(lambda2)rho
        self.update()

    def _color(self, value):
        # blue (attractive) -> green (weak) -> red (repulsive)
        v = np.clip((value + 0.05) / 0.10, 0, 1)
        if v < 0.5:
            t = v / 0.5
            return (int(30 * (1 - t) + 0 * t), int(60 * (1 - t) + 150 * t), int(200 * (1 - t) + 60 * t))
        t = (v - 0.5) / 0.5
        return (int(0 * (1 - t) + 220 * t), int(150 * (1 - t) + 30 * t), int(60 * (1 - t) + 40 * t))

    def paintEvent(self, event):
        painter = QPainter(self)
        painter.fillRect(self.rect(), QColor("#ffffff"))
        rect = self.rect()
        pad = 34
        L, R = rect.left() + pad, rect.right() - 10
        T, B = rect.top() + 10, rect.bottom() - pad
        painter.setPen(QPen(QColor("#334155"), 1.1))
        painter.drawLine(QPointF(L, T), QPointF(L, B))
        painter.drawLine(QPointF(L, B), QPointF(R, B))
        if self.x.size == 0:
            painter.end()
            return
        xmin, xmax = -0.05, 0.05
        ymin, ymax = 0.0, 0.6
        px = lambda v: L + (v - xmin) / (xmax - xmin) * (R - L)
        py = lambda v: B - (v - ymin) / (ymax - ymin) * (B - T)
        # zero line
        painter.setPen(QPen(QColor("#cbd5e1"), 1.0, Qt.PenStyle.DashLine))
        painter.drawLine(QPointF(px(0), T), QPointF(px(0), B))
        step = max(1, len(self.x) // 20000)
        for i in range(0, len(self.x), step):
            color = self._color(self.c[i])
            painter.setPen(QPen(QColor(*color), 1.0))
            painter.drawPoint(QPointF(px(self.x[i]), py(self.y[i])))
        painter.setPen(QColor("#334155"))
        painter.drawText(QPointF((L + R) / 2 - 30, rect.bottom() - 6), "sign(λ2)ρ")
        painter.drawText(QPointF(4, (T + B) / 2), "RDG")
        painter.end()

    def export(self, path, kind="png", width=2000, height=1400):
        target = Path(path)
        if kind == "png":
            from PySide6.QtGui import QImage
            img = QImage(width, height, QImage.Format.Format_RGB32)
            img.fill(Qt.white)
            painter = QPainter(img)
            self.render(painter, QRectF(0, 0, width, height))
            painter.end()
            return img.save(str(target), "PNG")
        if kind == "svg":
            generator = QSvgGenerator()
            generator.setFileName(str(target))
            generator.setSize(QSize(width, height))
            generator.setViewBox(QRectF(0, 0, self.width(), self.height()))
            painter = QPainter(generator)
            self.render(painter, QRectF(0, 0, self.width(), self.height()))
            painter.end()
            return target.exists()
        return False


class NciDialog(QDialog):
    """Density-difference and NCI/RDG analysis from cube files."""

    def __init__(self, parent=None, parse_cube=None):
        super().__init__(parent)
        bind_text(self, "setWindowTitle", Message("NCI / RDG 与密度差分析", "NCI / RDG and Density Difference"))
        self.resize(900, 700)
        self.parse_cube = parse_cube
        self.cube_a = None
        self.cube_b = None
        self.sign_cube = None
        self.rdg_cube = None
        self.diff_cube = None

        layout = QVBoxLayout(self)
        tabs = None
        from PySide6.QtWidgets import QTabWidget
        tabs = QTabWidget()
        layout.addWidget(tabs)

        # -- density difference tab
        diff_tab = QWidget()
        dv = QVBoxLayout(diff_tab)
        dv.addWidget(text_widget(QLabel, Message(
            "载入两个网格一致的 cube，生成差值 cube（A − B）并保存，然后用“载入 Cube”查看正负等值面。",
            "Load two cubes on the same grid, save their difference (A - B), then open it with Load Cube to view +/- isosurfaces.")))
        h1 = QHBoxLayout()
        self.a_label = text_widget(QLabel, Message("A：未选择", "A: none"))
        self.b_label = text_widget(QLabel, Message("B：未选择", "B: none"))
        ba = text_widget(QPushButton, Message("选择 cube A…", "Choose cube A…"))
        bb = text_widget(QPushButton, Message("选择 cube B…", "Choose cube B…"))
        ba.clicked.connect(self.load_a)
        bb.clicked.connect(self.load_b)
        h1.addWidget(ba); h1.addWidget(self.a_label, 1)
        dv.addLayout(h1)
        h2 = QHBoxLayout()
        h2.addWidget(bb); h2.addWidget(self.b_label, 1)
        dv.addLayout(h2)
        make_diff = text_widget(QPushButton, Message("生成并保存差值 cube…", "Generate and Save Difference Cube…"))
        make_diff.clicked.connect(self.make_difference)
        dv.addWidget(make_diff)
        dv.addStretch(1)
        tabs.addTab(diff_tab, display(Message("密度差", "Density Difference")))

        # -- RDG tab
        rdg_tab = QWidget()
        rv = QVBoxLayout(rdg_tab)
        rv.addWidget(text_widget(QLabel, Message(
            "载入 RDG cube 与 sign(λ2)ρ cube（通常由 Multiwfn 生成），绘制 NCI 散点图。",
            "Load an RDG cube and a sign(lambda2)rho cube (usually from Multiwfn) to plot the NCI scatter.")))
        rb1 = QHBoxLayout()
        self.rdg_label = text_widget(QLabel, Message("RDG：未选择", "RDG: none"))
        self.sign_label = text_widget(QLabel, Message("sign(λ2)ρ：未选择", "sign(lambda2)rho: none"))
        br = text_widget(QPushButton, Message("选择 RDG cube…", "Choose RDG cube…"))
        bs = text_widget(QPushButton, Message("选择 sign(λ2)ρ cube…", "Choose sign(lambda2)rho cube…"))
        br.clicked.connect(self.load_rdg)
        bs.clicked.connect(self.load_sign)
        rb1.addWidget(br); rb1.addWidget(self.rdg_label, 1)
        rv.addLayout(rb1)
        rb2 = QHBoxLayout()
        rb2.addWidget(bs); rb2.addWidget(self.sign_label, 1)
        rv.addLayout(rb2)
        self.scatter = ScatterWidget()
        rv.addWidget(self.scatter, 1)
        plot_btn = text_widget(QPushButton, Message("绘制散点图", "Plot Scatter"))
        plot_btn.clicked.connect(self.plot_scatter)
        rv.addWidget(plot_btn)
        exp_btn = text_widget(QPushButton, Message("导出散点图…", "Export Scatter…"))
        exp_btn.clicked.connect(self.export_scatter)
        rv.addWidget(exp_btn)
        tabs.addTab(rdg_tab, display(Message("NCI / RDG", "NCI / RDG")))

        footer = QHBoxLayout()
        close_btn = text_widget(QPushButton, Message("关闭", "Close"))
        close_btn.clicked.connect(self.close)
        footer.addStretch(1); footer.addWidget(close_btn)
        layout.addLayout(footer)

    def _pick_cube(self):
        path, _ = QFileDialog.getOpenFileName(self, display(Message("选择 cube 文件")), "", "Cube (*.cub *.cube);;All files (*)")
        if not path:
            return None
        try:
            return self.parse_cube(path)
        except Exception as exc:
            QMessageBox.warning(self, self.windowTitle(), error_text(exc))
            return None

    def load_a(self):
        cube = self._pick_cube()
        if cube:
            self.cube_a = cube
            bind_text(self.a_label, "setText", Message("A：%s" % cube["name"], "A: %s" % cube["name"]))

    def load_b(self):
        cube = self._pick_cube()
        if cube:
            self.cube_b = cube
            bind_text(self.b_label, "setText", Message("B：%s" % cube["name"], "B: %s" % cube["name"]))

    def load_rdg(self):
        cube = self._pick_cube()
        if cube:
            self.rdg_cube = cube
            bind_text(self.rdg_label, "setText", Message("RDG：%s" % cube["name"], "RDG: %s" % cube["name"]))

    def load_sign(self):
        cube = self._pick_cube()
        if cube:
            self.sign_cube = cube
            bind_text(self.sign_label, "setText", Message("sign(λ2)ρ：%s" % cube["name"], "sign(lambda2)rho: %s" % cube["name"]))

    def make_difference(self):
        if not self.cube_a or not self.cube_b:
            QMessageBox.information(self, self.windowTitle(), display(Message("请先载入 A 和 B 两个 cube。", "Load cubes A and B first.")))
            return
        try:
            self.diff_cube = density_difference_cube(self.cube_a, self.cube_b)
        except ValueError as exc:
            QMessageBox.warning(self, self.windowTitle(), error_text(exc))
            return
        path, _ = QFileDialog.getSaveFileName(self, display(Message("保存差值 cube")), "density-diff.cube", "Cube (*.cub *.cube)")
        if path:
            write_cube(self.diff_cube, path)
            QMessageBox.information(self, self.windowTitle(),
                                    display(Message("已保存。请用“载入 Cube 等值面”打开它以查看密度差。",
                                                    "Saved. Open it with Load Cube Isosurface to view the density difference.")))

    def plot_scatter(self):
        if not self.rdg_cube or not self.sign_cube:
            QMessageBox.information(self, self.windowTitle(), display(Message("请先载入 RDG 与 sign(λ2)ρ cube。", "Load RDG and sign(lambda2)rho cubes first.")))
            return
        try:
            x, y = rdg_scatter(self.rdg_cube, self.sign_cube)
            self.scatter.set_data(x, y)
        except ValueError as exc:
            QMessageBox.warning(self, self.windowTitle(), error_text(exc))

    def export_scatter(self):
        if self.scatter.x.size == 0:
            QMessageBox.information(self, self.windowTitle(), display(Message("请先绘制散点图。", "Plot the scatter first.")))
            return
        path, selected = QFileDialog.getSaveFileName(self, display(Message("导出散点图")), "nci-scatter.svg",
                                                     "SVG (*.svg);;PNG (*.png)")
        if not path:
            return
        kind = "png" if "PNG" in selected else "svg"
        if not self.scatter.export(path, kind):
            QMessageBox.warning(self, self.windowTitle(), display(Message("导出失败。", "Export failed.")))


# --------------------------------------------------------------------------
# Feature 5: 3D structure editing primitives
# --------------------------------------------------------------------------

VALID_ELEMENTS = (
    "H He Li Be B C N O F Ne Na Mg Al Si P S Cl Ar K Ca Sc Ti V Cr Mn Fe Co Ni Cu Zn "
    "Ga Ge As Se Br Kr Rb Sr Y Zr Nb Mo Tc Ru Rh Pd Ag Cd In Sn Sb Te I Xe "
    "La Ce Pr Nd Pm Sm Eu Gd Tb Dy Ho Er Tm Yb Lu Hf Ta W Re Os Ir Pt Au Hg Tl Pb Bi"
).split()


def add_atom(atoms, symbol, xyz):
    result = [[str(a[0]), float(a[1]), float(a[2]), float(a[3])] for a in atoms]
    result.append([symbol, float(xyz[0]), float(xyz[1]), float(xyz[2])])
    return result


def delete_atoms(atoms, indices):
    keep = set(indices)
    return [[str(a[0]), float(a[1]), float(a[2]), float(a[3])]
            for i, a in enumerate(atoms) if i not in keep]


def translate_atoms(atoms, vector):
    delta = np.asarray(vector, dtype=float)
    return [[a[0], *(np.asarray(a[1:4], dtype=float) + delta).tolist()] for a in atoms]


def rotate_atoms(atoms, axis, degrees):
    """Rotate all atoms about the molecular centroid around ``axis``."""
    axis = np.asarray(axis, dtype=float)
    norm = np.linalg.norm(axis)
    if norm < 1e-10:
        return [list(a) for a in atoms]
    axis = axis / norm
    theta = math.radians(degrees)
    # Rodrigues rotation matrix
    k = np.array([[0, -axis[2], axis[1]], [axis[2], 0, -axis[0]], [-axis[1], axis[0], 0]])
    rot = np.eye(3) + math.sin(theta) * k + (1 - math.cos(theta)) * (k @ k)
    center = _center_of_mass(atoms)
    xyz = np.asarray([a[1:4] for a in atoms], dtype=float)
    rotated = (xyz - center) @ rot.T + center
    return [[a[0], *rotated[i].tolist()] for i, a in enumerate(atoms)]


def merge_fragments(atoms_a, atoms_b, offset=(0.0, 0.0, 0.0)):
    shifted = translate_atoms(atoms_b, offset)
    return [[str(a[0]), float(a[1]), float(a[2]), float(a[3])] for a in atoms_a] + shifted


def guess_bonds(atoms, tolerance=1.22):
    """Infer bonds from covalent radii (same rule as the viewer)."""
    radii = {"H": 0.31, "B": 0.84, "C": 0.76, "N": 0.71, "O": 0.66, "F": 0.57,
             "Si": 1.11, "P": 1.06, "S": 1.05, "Cl": 1.02, "Br": 1.20, "I": 1.39}
    n = len(atoms)
    xyz = np.asarray([a[1:4] for a in atoms], dtype=float)
    rad = np.array([radii.get(str(a[0]).capitalize(), 0.9) for a in atoms])
    bonds = []
    for i in range(n):
        for j in range(i + 1, n):
            d = float(np.linalg.norm(xyz[i] - xyz[j]))
            if 0.40 < d < tolerance * (rad[i] + rad[j]):
                bonds.append((i, j, round(d, 3)))
    return bonds


class StructureEditorDialog(QDialog):
    """Edit atoms and bonds in a table, with 3D preview and XYZ export."""

    def __init__(self, parent=None, atoms=None, make_bonds=None):
        super().__init__(parent)
        bind_text(self, "setWindowTitle", Message("3D 结构编辑器", "3D Structure Editor"))
        self.resize(860, 680)
        import chemview_app as cv
        from PySide6.QtCore import QTimer
        from chemview_tasks import button
        self.resize(1030,700)
        self.main=parent
        self.atoms=[[cv.Z_SYMBOL.get(a[0],str(a[0])),*map(float,a[1:4])] for a in (atoms or [])]
        self.history=[]
        self.delay=QTimer(self)
        self.delay.setSingleShot(True)
        self.delay.timeout.connect(self.preview_changes)
        self.make_bonds = make_bonds or guess_bonds

        layout = QVBoxLayout(self)
        layout.addWidget(text_widget(QLabel, Message(
            "直接编辑原子表；支持增删、平移、旋转、片段拼接与成键推断。修改后可导出 XYZ。",
            "Edit the atom table directly; supports add/delete, translate, rotate, fragment merge and bond inference. Export XYZ when done.")))

        self.table = _make_table()
        self.headers = [Message("元素", "Element"), Message("X", "X"), Message("Y", "Y"), Message("Z", "Z")]
        self.table.setColumnCount(4)
        self.table.setEditTriggers(QAbstractItemView.DoubleClicked|QAbstractItemView.EditKeyPressed)
        self.table.verticalHeader().show()
        self.table.horizontalHeader().setSectionResizeMode(QHeaderView.Stretch)
        self.table.itemChanged.connect(lambda *_:self.delay.start(230))
        bind_text(self.table,"setHorizontalHeaderLabels",self.headers)
        split=QSplitter()
        split.addWidget(self.table)
        self.preview=cv.MolView()
        split.addWidget(self.preview)
        split.setSizes([465,545])
        layout.addWidget(split,1)
        self.preview.selectionChanged.connect(self.from_view)
        self.table.itemSelectionChanged.connect(self.from_grid)

        add_row = QHBoxLayout()
        self.symbol_combo = QComboBox()
        for el in [cv.Z_SYMBOL[z] for z in sorted(cv.Z_SYMBOL) if z>0]:
            add_item(self.symbol_combo, el)
        add_row.addWidget(self.symbol_combo)
        self.x_spin = QDoubleSpinBox(); self.x_spin.setRange(-1000, 1000); self.x_spin.setDecimals(8)
        self.y_spin = QDoubleSpinBox(); self.y_spin.setRange(-1000, 1000); self.y_spin.setDecimals(8)
        self.z_spin = QDoubleSpinBox(); self.z_spin.setRange(-1000, 1000); self.z_spin.setDecimals(8)
        for spin, label in ((self.x_spin, "X"), (self.y_spin, "Y"), (self.z_spin, "Z")):
            add_row.addWidget(text_widget(QLabel, label)); add_row.addWidget(spin)
        add_btn = text_widget(QPushButton, Message("添加原子", "Add Atom"))
        add_btn.clicked.connect(self.add_atom_row)
        add_row.addWidget(add_btn)
        del_btn = text_widget(QPushButton, Message("删除选中", "Delete Selected"))
        del_btn.clicked.connect(self.delete_selected)
        add_row.addWidget(del_btn)
        layout.addLayout(add_row)

        ops = QHBoxLayout()
        rot_btn = text_widget(QPushButton, Message("绕 Z 轴旋转 90°", "Rotate 90° about Z"))
        rot_btn.clicked.connect(lambda: self.rotate((0, 0, 1), 90))
        ops.addWidget(rot_btn)
        center_btn = text_widget(QPushButton, Message("移到质心", "Center at Centroid"))
        center_btn.clicked.connect(self.center)
        ops.addWidget(center_btn)
        bond_btn = text_widget(QPushButton, Message("推断成键", "Infer Bonds"))
        bond_btn.clicked.connect(self.show_bonds)
        ops.addWidget(bond_btn)
        button(ops,"移动所选…","Move selection…",self.shift)
        button(ops,"并入 XYZ…","Merge XYZ…",self.merge)
        button(ops,"撤销","Undo",self.undo)
        layout.addLayout(ops)

        self.bond_label = text_widget(QLabel, "")
        self.bond_label.setWordWrap(True)
        layout.addWidget(self.bond_label)

        footer = QHBoxLayout()
        save_btn = text_widget(QPushButton, Message("保存 XYZ…", "Save XYZ…"))
        save_btn.clicked.connect(self.save_xyz)
        footer.addWidget(save_btn)
        button(footer,"作为初猜打开","Open as guess",self.open_guess,True)
        footer.addStretch(1)
        close_btn = text_widget(QPushButton, Message("关闭", "Close"))
        close_btn.clicked.connect(self.close)
        footer.addWidget(close_btn)
        layout.addLayout(footer)
        self.rebuild()

    def rebuild(self,remember=True):
        self.delay.stop()
        self.table.blockSignals(True)
        self.table.setRowCount(len(self.atoms))
        for i,atom in enumerate(self.atoms):
            for j,value in enumerate(atom):
                self.table.setItem(i,j,QTableWidgetItem(str(value)))
        self.table.blockSignals(False)
        self.preview_changes(remember)

    def sync_from_table(self):
        import chemview_app as cv
        atoms=[]
        for i in range(self.table.rowCount()):
            try:
                symbol=self.table.item(i,0).text().strip().capitalize()
                xyz=[float(self.table.item(i,j).text()) for j in range(1,4)]
                if not cv.z_from_symbol(symbol) or not all(math.isfinite(x) for x in xyz):raise ValueError()
                atoms.append([symbol,*xyz])
            except (AttributeError,ValueError):
                self.bond_label.setText(f"⚠  #{i+1}  ·  "+display(Message("请检查元素和坐标。","Check element and coordinates.")))
                return False
        self.atoms=atoms
        return True

    def preview_changes(self,remember=True):
        import chemview_app as cv
        if not self.sync_from_table():return
        if remember and (not self.history or self.history[-1]!=self.atoms):
            self.history=(self.history+[self.atoms])[-30:]
        items=[[cv.z_from_symbol(a[0]),*a[1:]] for a in self.atoms]
        old=self.preview.camera_pose() if self.preview.current() else None
        bonds=cv.make_bonds(items)
        self.preview.set_data({"frames":[dict(label="Draft",atoms=items,bonds=bonds,energy=None)]} if items else {})
        if old:self.preview.apply_camera(old)
        self.bond_label.setText(display(Message("原子 %d · 推断键 %d · 未优化","Atoms %d · Inferred bonds %d · Unoptimized")%(len(items),len(bonds))))
        self.from_grid()

    def from_grid(self):
        self.preview.selected=sorted({i.row() for i in self.table.selectedIndexes()})
        self.preview.update()

    def from_view(self,ids):
        from PySide6.QtCore import QItemSelectionModel
        self.table.blockSignals(True)
        self.table.clearSelection()
        for i in ids:
            self.table.selectionModel().select(self.table.model().index(i,0),QItemSelectionModel.Select|QItemSelectionModel.Rows)
        self.table.blockSignals(False)
    def undo(self):
        if len(self.history)>1:self.history.pop()
        if self.history:
            self.atoms=self.history[-1]
            self.rebuild(False)

    def offset(self):
        from PySide6.QtWidgets import QInputDialog
        value,ok=QInputDialog.getText(self,"XYZ / Å","ΔX, ΔY, ΔZ / Å",text="0, 0, 0")
        if ok:
            shift=list(map(float,value.replace(","," ").split()))
            if len(shift)!=3 or not all(map(math.isfinite,shift)):raise ValueError("ΔX, ΔY, ΔZ")
            return shift

    def shift(self):
        if not self.sync_from_table():return
        idx=set(self.preview.selected)
        if not idx:raise ValueError(display(Message("请先选择要移动的原子。","Select atoms to move first.")))
        delta=self.offset()
        if delta is not None:
            self.atoms=[x if i in idx else self.atoms[i] for i,x in enumerate(translate_atoms(self.atoms,delta))]
            self.rebuild()

    def merge(self):
        if not self.sync_from_table():return
        import chemview_app as cv
        p=QFileDialog.getOpenFileName(self,"ChemView","","XYZ (*.xyz)")[0]
        if not p:return
        atoms=cv.parse_xyz(Path(p).read_text(encoding="utf-8-sig"),p)["frames"][0]["atoms"]
        delta=self.offset()
        if delta is not None:
            self.atoms=merge_fragments(self.atoms,[[cv.Z_SYMBOL[a[0]],*a[1:]] for a in atoms],delta)
            self.rebuild()

    def open_guess(self):
        import chemview_app as cv
        if not self.sync_from_table() or not self.atoms:return
        text=atoms_to_xyz(self.atoms,"ChemView draft - not optimized")
        data=cv.parse_xyz(text,"draft.xyz")
        data.update(charge=None,mult=None)
        self.main.open_document(data,text)
        self.accept()

    def add_atom_row(self):
        if not self.sync_from_table():return
        self.atoms = add_atom(self.atoms, self.symbol_combo.currentText(),
                              (self.x_spin.value(), self.y_spin.value(), self.z_spin.value()))
        self.rebuild()

    def delete_selected(self):
        if not self.sync_from_table():return
        rows = sorted({item.row() for item in self.table.selectedItems()}, reverse=True)
        if rows:
            self.atoms = delete_atoms(self.atoms, rows)
            self.rebuild()

    def rotate(self, axis, degrees):
        if not self.sync_from_table():return
        if not self.atoms:return
        self.atoms = rotate_atoms(self.atoms, axis, degrees)
        self.rebuild()

    def center(self):
        if not self.sync_from_table():return
        centroid = _center_of_mass(self.atoms)
        self.atoms = translate_atoms(self.atoms, -centroid)
        self.rebuild()

    def show_bonds(self):
        if not self.sync_from_table():return
        import chemview_app as cv
        bonds=cv.make_bonds([[cv.z_from_symbol(a[0]),*a[1:]] for a in self.atoms])
        text = Message("推断出 %d 个键。" % len(bonds), "Inferred %d bonds." % len(bonds))
        bind_text(self.bond_label, "setText", text)

    def save_xyz(self):
        if not self.sync_from_table():return
        path, _ = QFileDialog.getSaveFileName(self, display(Message("保存结构 XYZ")), "structure.xyz", "XYZ (*.xyz)")
        if path:
            from chemview_session import write_bytes
            from chemview_tasks import guarded
            guarded(self,lambda:write_bytes(path,atoms_to_xyz(self.atoms,"Unoptimized ChemView draft").encode()))


# --------------------------------------------------------------------------
# Feature 6: Workspace persistence and Python console
# --------------------------------------------------------------------------

WORKSPACE_SUFFIX = ".cvworkspace"


from chemview_session import collect_workspace, apply_workspace


class WorkspaceDialog(QDialog):
    """Save and restore the full working session (documents + view state)."""

    def __init__(self, parent=None, main=None):
        super().__init__(parent)
        bind_text(self, "setWindowTitle", Message("工作区", "Workspace"))
        self.resize(520, 320)
        self.main = main
        layout = QVBoxLayout(self)
        layout.addWidget(text_widget(QLabel, Message(
            "保存磁盘文件的路径、步骤和视角。未保存文本或临时结构请先另存，等值面可另存为独立视图。",
            "Store paths, steps and cameras. Save unsaved text and temporary structures first. Save surfaces as individual views.")))
        self.status = text_widget(QLabel, "")
        self.status.setWordWrap(True)
        layout.addWidget(self.status)
        save_btn = text_widget(QPushButton, Message("保存工作区…", "Save Workspace…"))
        save_btn.clicked.connect(self.save)
        layout.addWidget(save_btn)
        load_btn = text_widget(QPushButton, Message("打开工作区…", "Open Workspace…"))
        load_btn.clicked.connect(self.load)
        layout.addWidget(load_btn)
        layout.addStretch(1)
        close_btn = text_widget(QPushButton, Message("关闭", "Close"))
        close_btn.clicked.connect(self.close)
        layout.addWidget(close_btn)

        self.refresh_status()

    def refresh_status(self):
        count = len([d for d in self.main.documents() if getattr(d, "path", None)]) if self.main else 0
        bind_text(self.status, "setText",
                  Message("当前打开 %d 个文件。" % count, "%d files currently open." % count))

    def save(self):
        import json
        path, _ = QFileDialog.getSaveFileName(
            self, display(Message("保存工作区")), "session" + WORKSPACE_SUFFIX,
            "ChemView Workspace (*.cvworkspace);;JSON (*.json)")
        if not path:
            return
        state = collect_workspace(self.main)
        from chemview_session import write_bytes
        try:
            write_bytes(path,json.dumps(state,indent=2,ensure_ascii=False).encode("utf8"))
        except Exception as exc:
            QMessageBox.warning(self,self.windowTitle(),str(exc))
            return
        bind_text(self.status, "setText", Message("已保存工作区。", "Workspace saved."))

    def load(self):
        import json
        path, _ = QFileDialog.getOpenFileName(
            self, display(Message("打开工作区")), "",
            "ChemView Workspace (*.cvworkspace *.json);;All files (*)")
        if not path:
            return
        try:
            state = json.loads(Path(path).read_text(encoding="utf-8"))
            apply_workspace(self.main, state)
        except Exception as exc:
            QMessageBox.warning(self, self.windowTitle(), error_text(exc))
            return
        self.accept()


class ScriptConsoleDialog(QDialog):
    """A small Python console bound to the running ChemView window.

    A curated namespace (main window, Qt app, numpy, Path) is exposed so
    advanced users can script repetitive analysis.  Output is captured from
    ``stdout``/``stderr`` into the read-only pane.
    """

    def __init__(self, parent=None, main=None):
        super().__init__(parent)
        bind_text(self, "setWindowTitle", Message("Python 控制台", "Python Console"))
        self.resize(760, 560)
        self.main = main
        layout = QVBoxLayout(self)
        layout.addWidget(text_widget(QLabel, Message(
            "可用变量：main（主窗口）、app、np、Path、view、data。仅用于本机脚本，注意安全。",
            "Available: main (window), app, np, Path, view, data. Local use only; use with care.")))
        self.output = QPlainTextEdit()
        self.output.setReadOnly(True)
        layout.addWidget(self.output, 2)
        self.code = QPlainTextEdit()
        self.code.setPlaceholderText("# e.g. print(main.view.current()['atoms'][0])")
        layout.addWidget(self.code, 1)
        run_row = QHBoxLayout()
        run_btn = text_widget(QPushButton, Message("运行 (Ctrl+Return)", "Run (Ctrl+Return)"))
        run_btn.clicked.connect(self.run)
        run_row.addWidget(run_btn)
        clear_btn = text_widget(QPushButton, Message("清空输出", "Clear Output"))
        clear_btn.clicked.connect(self.output.clear)
        run_row.addWidget(clear_btn)
        run_row.addStretch(1)
        close_btn = text_widget(QPushButton, Message("关闭", "Close"))
        close_btn.clicked.connect(self.close)
        run_row.addWidget(close_btn)
        layout.addLayout(run_row)

    def run(self):
        import contextlib
        import io
        from PySide6.QtWidgets import QApplication
        namespace = {
            "main": self.main,
            "app": QApplication.instance(),
            "view": getattr(self.main, "view", None),
            "data": getattr(self.main, "data", None),
            "np": np,
            "Path": Path,
            "__builtins__": __builtins__,
        }
        source = self.code.toPlainText()
        buffer = io.StringIO()
        try:
            with contextlib.redirect_stdout(buffer), contextlib.redirect_stderr(buffer):
                exec(compile(source, "<chemview-console>", "exec"), namespace)
        except Exception:
            import traceback
            buffer.write(traceback.format_exc())
        self.output.appendPlainText(buffer.getvalue() or "(no output)")
