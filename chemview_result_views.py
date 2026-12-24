"""Result tables, plots, and file monitors for the ChemView workspace."""

import math
from collections import Counter
from itertools import combinations
import os
from pathlib import Path
import re

import numpy as np
from chemview_i18n import (
    Message, add_item, add_items, bind_text, combo_text, display, error_text,
    text_widget,
)

from PySide6.QtCore import QPoint, QPointF, QRectF, Signal, Qt, QTimer
from PySide6.QtGui import QColor, QImage, QLinearGradient, QPainter, QPen, QPixmap, QTransform
from PySide6.QtWidgets import (
    QAbstractItemView, QApplication, QCheckBox, QComboBox, QDialog, QDialogButtonBox, QDoubleSpinBox,
    QFileDialog, QFormLayout, QFrame, QHBoxLayout, QHeaderView, QInputDialog, QLabel, QLineEdit, QMessageBox,
    QPlainTextEdit, QPushButton, QScrollArea, QSpinBox, QSplitter, QTableWidget, QTableWidgetItem,
    QVBoxLayout, QWidget,
)

import chemview_extras as ce
import chemview_results as read
from chemview_bonds import BOND_ORDER_CHOICES
from chemview_theme import status_color
from chemview_geometry import coordinate_fields
from chemview_topology import TopologyDialog, topology_file

DEBYE_PER_AU = 2.541746473


def label(text):
    widget = text_widget(QLabel, text)
    widget.setTextFormat(Qt.TextFormat.PlainText)
    widget.setWordWrap(True)
    return widget


def cell_text(value):
    if value is None:
        return "—"
    if isinstance(value, float):
        return f"{value:.9g}"
    return str(display(value))


def color_status_column(table, column):
    """Render YES/NO cells as convergence states instead of plain strings."""
    table.setProperty("statusColumn", column)
    for row in range(table.rowCount()):
        item = table.item(row, column)
        if item is None:
            continue
        text = item.text().strip().upper()
        if text not in ("YES", "NO"):
            continue
        passed = text == "YES"
        item.setForeground(QColor(status_color(table, passed)))
        font = item.font()
        font.setBold(True)
        item.setFont(font)
        item.setTextAlignment(Qt.AlignmentFlag.AlignHCenter | Qt.AlignmentFlag.AlignVCenter)


class ResultDialog(QDialog):
    def __init__(self, parent, title):
        super().__init__(parent)
        bind_text(self, "setWindowTitle", title)
        self.resize(850, 620)
        self.setAttribute(Qt.WidgetAttribute.WA_DeleteOnClose)
        self.details = label("")
        self.details.setProperty("role", "muted")
        self.details.setTextInteractionFlags(Qt.TextInteractionFlag.TextSelectableByMouse)
        self.options = QHBoxLayout()
        self.table = QTableWidget()
        self.table.setHorizontalHeader(ce.ScientificHeader(Qt.Orientation.Horizontal, self.table))
        self.table.setAlternatingRowColors(True)
        self.table.setEditTriggers(QAbstractItemView.EditTrigger.NoEditTriggers)
        self.table.setSelectionBehavior(QAbstractItemView.SelectionBehavior.SelectRows)
        self.table.verticalHeader().hide()
        self.table.horizontalHeader().setSectionResizeMode(QHeaderView.ResizeMode.ResizeToContents)
        self.table.horizontalHeader().setStretchLastSection(True)
        self.table.verticalHeader().setDefaultSectionSize(26)
        self.plot = ce.PlotWidget()
        self.plot.x_padding = .05
        self.plot.hide()
        self.body = QSplitter(Qt.Orientation.Vertical)
        self.body.addWidget(self.plot)
        self.body.addWidget(self.table)
        self.body.setStretchFactor(0, 3)
        self.body.setStretchFactor(1, 2)
        self.body.setSizes([350, 220])
        self.footer = QHBoxLayout()
        self.copy_btn = text_widget(QPushButton, Message("复制表格"))
        self.copy_btn.clicked.connect(self.copy_table)
        self.png_btn = text_widget(QPushButton, Message("保存图表…", "Save Figure…"))
        self.png_btn.clicked.connect(self.export_plot)
        self.png_btn.hide()
        self.footer.addWidget(self.copy_btn)
        self.footer.addWidget(self.png_btn)
        self.footer.addStretch(1)
        self.close_btn = self.add_button(Message("关闭"), self.close, self.footer)

        self.layout_ = QVBoxLayout(self)
        self.layout_.setContentsMargins(14, 13, 14, 13)
        self.layout_.addWidget(self.details)
        self.layout_.addLayout(self.options)
        self.layout_.addWidget(self.body, 1)
        self.layout_.addLayout(self.footer)
        self.rows = []
        self.headers = []

    def add_button(self, text, callback, layout=None):
        button = text_widget(QPushButton, text)
        button.clicked.connect(callback)
        (self.options if layout is None else layout).addWidget(button)
        return button

    def add_energy_units(self):
        units = ce.energy_units()
        self.options.addWidget(text_widget(QLabel, Message("能量单位", "Energy Unit")))
        self.options.addWidget(units)
        return units

    def configure_plot_dialog(self):
        """Use a wider plot and a compact, readable data table."""
        self.resize(980, 680)
        self.layout_.setSpacing(8)
        self.details.setProperty("role", "metadata")
        self.details.setWordWrap(True)
        self.details.style().unpolish(self.details)
        self.details.style().polish(self.details)
        self.body.setStretchFactor(0, 4)
        self.body.setStretchFactor(1, 2)
        self.body.setSizes([420, 190])

    def set_table(self, headers, rows, details):
        self.headers, self.rows = headers, list(rows)
        bind_text(self.details, "setText", details)
        self.table.clearContents()
        self.table.setColumnCount(len(headers))
        bind_text(self.table, "setHorizontalHeaderLabels", headers)
        self.table.setRowCount(len(self.rows))
        left = Qt.AlignmentFlag.AlignLeft | Qt.AlignmentFlag.AlignVCenter
        right = Qt.AlignmentFlag.AlignRight | Qt.AlignmentFlag.AlignVCenter
        for column in range(len(headers)):
            header_item = self.table.horizontalHeaderItem(column)
            if header_item is not None:
                numeric = all(isinstance(row[column], (int, float)) for row in self.rows) if self.rows else False
                header_item.setTextAlignment(right if numeric else left)
        for i, row in enumerate(self.rows):
            for j, value in enumerate(row):
                item = QTableWidgetItem(cell_text(value))
                item.setTextAlignment(right if isinstance(value, (int, float)) else left)
                self.table.setItem(i, j, item)
        self.copy_btn.setEnabled(bool(self.rows))

    def refresh_language(self):
        for row, values in enumerate(self.rows):
            for column, value in enumerate(values):
                if isinstance(value, Message):
                    self.table.item(row, column).setText(display(value))

    def set_curve(self, title, xlabel, ylabel, points, *, sticks=False, reverse_x=False,
                  include_zero=True, integer_x=False):
        self.plot.setVisible(bool(points))
        self.png_btn.setVisible(bool(points))
        self.plot.reverse_x = reverse_x
        self.plot.include_zero = include_zero
        self.plot.integer_x = integer_x
        self.plot.set_data(title, xlabel, ylabel,
                           [] if sticks else [{"color": "#2459a3", "points": points}],
                           [(x, y, "#2459a3") for x, y in points] if sticks else [],
                           markers=not sticks, grid=False)

    def copy_table(self):
        lines = ["\t".join(display(list(self.headers)))]
        lines.extend("\t".join(cell_text(v).replace("\t", " ") for v in row)
                     for row in self.rows)
        QApplication.clipboard().setText("\n".join(lines))

    def export_plot(self):
        path, selected = QFileDialog.getSaveFileName(
            self, display(Message("保存图表")), "plot.svg",
            "SVG (*.svg);;PDF (*.pdf);;PNG (*.png)")
        if not path:
            return
        if "PNG" in selected:
            ok = self.plot.export_png(path)
        else:
            kind = "pdf" if "PDF" in selected else "svg"
            ok = self.plot.export_vector(path, kind)
        if not ok:
            QMessageBox.warning(self, self.windowTitle(),
                                display(Message("无法保存该格式的图表；请选择其他格式或路径。")))


class BondAnalysisDialog(ResultDialog):
    """Shared presentation for the bond-property and key-geometry tables."""

    def __init__(self, parent, title):
        super().__init__(parent, title)
        self.setObjectName("bondAnalysisDialog")
        self.resize(820, 600)
        self.layout_.setContentsMargins(14, 12, 14, 12)
        self.layout_.setSpacing(9)

        self.details.setProperty("role", "metadata")
        self.details.setWordWrap(True)
        self.details.style().unpolish(self.details)
        self.details.style().polish(self.details)

        self.table.setShowGrid(False)
        self.table.setCornerButtonEnabled(False)
        self.table.setSelectionMode(QAbstractItemView.SelectionMode.SingleSelection)
        self.table.verticalHeader().setDefaultSectionSize(28)
        header = self.table.horizontalHeader()
        header.setStretchLastSection(False)
        header.setMinimumSectionSize(64)

        self.options.setSpacing(20)
        self.copy_btn.setMinimumWidth(96)
        self.close_btn.setProperty("primary", True)
        self.close_btn.style().unpolish(self.close_btn)
        self.close_btn.style().polish(self.close_btn)

        # Put the option checkboxes and a locating hint in one quiet band so
        # both bond-analysis dialogs use the same visual rhythm.
        self.options_bar = QFrame()
        self.options_bar.setObjectName("analysisBar")
        bar = QHBoxLayout(self.options_bar)
        bar.setContentsMargins(10, 6, 10, 6)
        bar.setSpacing(18)
        self.layout_.removeItem(self.options)
        bar.addLayout(self.options)
        bar.addStretch(1)
        self.hint = label(Message("单击行可定位", "Click a row to locate"))
        self.hint.setProperty("role", "muted")
        self.hint.setWordWrap(False)
        bar.addWidget(self.hint)
        self.layout_.insertWidget(1, self.options_bar)

    def set_table(self, headers, rows, details):
        super().set_table(headers, rows, details)
        self.table.clearSelection()
        self.table.setCurrentCell(-1, -1)

    def set_column_widths(self, widths, *, stretch_index=None):
        """Use fixed, readable widths with at most one flexible column."""
        header = self.table.horizontalHeader()
        for column, width in enumerate(widths[:self.table.columnCount()]):
            if width is None or column == stretch_index:
                header.setSectionResizeMode(column, QHeaderView.ResizeMode.Stretch)
            else:
                header.setSectionResizeMode(column, QHeaderView.ResizeMode.Interactive)
                header.resizeSection(column, width)

    def align_columns(self, *, numeric=(), centered=()):
        """Keep numbers and units in the same place in every row."""
        for column in range(self.table.columnCount()):
            flags = Qt.AlignmentFlag.AlignVCenter
            if column in numeric:
                flags |= Qt.AlignmentFlag.AlignRight
            elif column in centered:
                flags |= Qt.AlignmentFlag.AlignHCenter
            else:
                flags |= Qt.AlignmentFlag.AlignLeft
            for row in range(self.table.rowCount()):
                item = self.table.item(row, column)
                if item is not None:
                    item.setTextAlignment(flags)


class FramePlotLink:
    """Keep the plot markers, result rows and workbench on the same source geometry."""

    def __init__(self, controller, dialog):
        self.controller = controller
        self.dialog = dialog
        self.frames = []
        self.plotted_rows = []
        self.markers = {}
        self.status = label("")
        dialog.layout_.insertWidget(dialog.layout_.indexOf(dialog.body) + 1, self.status)
        self.export = dialog.add_button(Message("导出 GJF…", "Export GJF…"), self.export_frame, dialog.footer)
        self.workbench = dialog.add_button(Message("查看工作台", "View Workbench"), self.view_workbench, dialog.footer)
        dialog.footer.removeWidget(self.export)
        dialog.footer.removeWidget(self.workbench)
        dialog.footer.insertWidget(2, self.export)
        dialog.footer.insertWidget(3, self.workbench)
        self.export.setEnabled(False)
        self.workbench.setEnabled(False)
        dialog.plot.point_clicked.connect(self.select_marker)
        dialog.table.currentCellChanged.connect(self.select_row)

    def update(self, frames, plotted_rows, selected_row=-1):
        self.frames = frames
        self.plotted_rows = plotted_rows
        self.markers = {row: marker for marker, row in enumerate(plotted_rows)}
        blocked = self.dialog.table.blockSignals(True)
        self.dialog.table.setCurrentCell(selected_row, 0 if selected_row >= 0 else -1)
        self.dialog.table.blockSignals(blocked)
        self.select_row(selected_row)

    def select_marker(self, marker):
        if 0 <= marker < len(self.plotted_rows):
            row = self.plotted_rows[marker]
            if self.dialog.table.currentRow() == row:
                self.select_row(row)
            else:
                self.dialog.table.setCurrentCell(row, 0)
            self.dialog.table.scrollToItem(self.dialog.table.item(row, 0))

    def select_row(self, row, *_):
        self.dialog.plot.selected = self.markers.get(row)
        self.dialog.plot.update()
        frame = self.frames[row] if 0 <= row < len(self.frames) else None
        self.export.setEnabled(frame is not None)
        self.workbench.setEnabled(frame is not None)
        if frame is None:
            text = (Message("日志中缺少此数据点与结构的明确对应关系。",
                            "The log does not link this data point to a unique geometry.") if row >= 0 else
                    Message("点击圆点或表格行查看对应结构。", "Click a marker or table row to view its geometry."))
        else:
            self.controller.locate_geometry(frame)
            text = Message("工作台已显示结构帧 %d", "Workbench shows geometry %d") % (frame + 1)
        bind_text(self.status, "setText", text)

    def export_frame(self):
        row = self.dialog.table.currentRow()
        if 0 <= row < len(self.frames) and self.frames[row] is not None:
            self.controller.export_frame_gjf(self.dialog, self.frames[row])

    def view_workbench(self):
        self.controller.reveal_workbench(self.dialog)


class LogStreamDialog(QDialog):
    TAIL_BYTES = 512 * 1024

    def __init__(self, parent, path):
        super().__init__(parent)
        bind_text(self, "setWindowTitle", Message("实时查看输出"))
        self.resize(920, 650)
        self.setAttribute(Qt.WidgetAttribute.WA_DeleteOnClose)
        self.path = Path(path)
        self.last_stat = None
        self.source = label(str(self.path))
        self.source.setTextInteractionFlags(Qt.TextInteractionFlag.TextSelectableByMouse)
        self.status = label("")
        self.editor = QPlainTextEdit()
        self.editor.setReadOnly(True)
        self.editor.setLineWrapMode(QPlainTextEdit.LineWrapMode.NoWrap)
        self.follow = text_widget(QCheckBox, Message("跟随文件末尾"))
        self.follow.setChecked(True)
        self.follow.toggled.connect(self.scroll_end)
        self.poll = QTimer(self)
        self.poll.setInterval(800)
        self.poll.timeout.connect(self.refresh)
        self.finished.connect(self.poll.stop)
        pause = text_widget(QPushButton, Message("暂停刷新"))
        pause.setCheckable(True)

        def toggle(paused):
            bind_text(pause, "setText", Message("继续刷新") if paused else Message("暂停刷新"))
            if paused:
                self.poll.stop()
            else:
                self.refresh()
                self.poll.start()

        pause.toggled.connect(toggle)
        refresh = text_widget(QPushButton, Message("立即刷新"))
        refresh.clicked.connect(self.refresh)
        close = text_widget(QPushButton, Message("关闭"))
        close.clicked.connect(self.close)
        controls = QHBoxLayout()
        controls.addWidget(self.follow)
        controls.addWidget(pause)
        controls.addWidget(refresh)
        controls.addStretch(1)
        controls.addWidget(close)
        layout = QVBoxLayout(self)
        layout.addWidget(self.source)
        layout.addLayout(controls)
        layout.addWidget(self.editor, 1)
        layout.addWidget(self.status)
        self.refresh()
        self.poll.start()

    def scroll_end(self, checked):
        if checked:
            bar = self.editor.verticalScrollBar()
            bar.setValue(bar.maximum())

    def refresh(self):
        try:
            with self.path.open("rb") as stream:
                stat = os.fstat(stream.fileno())
                signature = (stat.st_ino, stat.st_mtime_ns, stat.st_size)
                if signature == self.last_stat:
                    return
                start = max(0, stat.st_size - self.TAIL_BYTES)
                stream.seek(start)
                if start:
                    stream.readline(self.TAIL_BYTES)
                data = stream.read(self.TAIL_BYTES).decode("utf-8", errors="replace")
        except OSError as exc:
            self.last_stat = None
            self.status.setText(str(exc))
            return
        self.last_stat = signature
        bar = self.editor.verticalScrollBar()
        offset = bar.value()
        self.editor.setPlainText(data)
        bar.setValue(bar.maximum() if self.follow.isChecked() else offset)
        bind_text(self.status, "setText", Message("文件大小 %s 字节%s") %
                            (f"{stat.st_size:,}", Message(" · 显示文件末尾 512 KiB") if start else ""))


CUBE_AXIS_NAMES = (Message("第一"), Message("第二"), Message("第三"))


def contour_segments(grid, x_indices, y_indices, level):
    """Intersect each partly crossed grid cell's two triangles."""
    if min(grid.shape) < 2:
        return []
    corners = ((0, 0), (1, 0), (1, 1), (0, 1))
    values = [grid[di:grid.shape[0] - 1 + di, dj:grid.shape[1] - 1 + dj]
              for di, dj in corners]
    crossing = (np.minimum.reduce(values) < level) & (np.maximum.reduce(values) >= level)
    segments = []
    for i, j in np.argwhere(crossing):
        samples = [values[k][i, j] for k in range(4)]
        positions = [(x_indices[i + di], y_indices[j + dj]) for di, dj in corners]
        for tri in ((0, 1, 2), (0, 2, 3)):
            hits = []
            for a, b in zip(tri, (tri[1], tri[2], tri[0])):
                va, vb = samples[a], samples[b]
                if (va < level) != (vb < level):
                    t = (level - va) / (vb - va)
                    xa, ya = positions[a]
                    xb, yb = positions[b]
                    hits.append((xa + t * (xb - xa), ya + t * (yb - ya)))
            if len(hits) == 2:
                segments.append(tuple(hits))
    return segments


class ContourWidget(QWidget):
    probeChanged = Signal(str)

    def __init__(self):
        super().__init__()
        self.size_x = self.size_y = 1
        self.basis = (1, 0, 1)
        self.curves = []
        self.heatmap = QImage()
        self.color_range = (0.0, 1.0)
        self.grid = None
        self.probe_transform = None
        self.filled = True
        self.setMouseTracking(True)
        self.setMinimumHeight(280)

    def set_slice(self, grid, u, v, level, origin=None, caption=""):
        self.caption = caption
        self.grid, self.origin, self.u, self.v = grid, origin, u, v
        self.level = level
        self.probeChanged.emit("")
        norm = float(np.linalg.norm(u))
        offset = float(np.dot(v, u) / norm)
        height = float(np.linalg.norm(v - u * offset / norm))
        self.basis = (norm, offset, height)
        self.size_x, self.size_y = (n - 1 for n in grid.shape)
        ix = np.unique(np.linspace(0, self.size_x, min(145, grid.shape[0]), dtype=int))
        iy = np.unique(np.linspace(0, self.size_y, min(145, grid.shape[1]), dtype=int))
        sampled = grid[np.ix_(ix, iy)]
        self.heatmap = self.color_image(grid, sampled)
        self.curves = [(color, contour_segments(sampled, ix, iy, value))
                       for color, value in (("#2860b5", level), ("#c24b35", -level))]
        self.update()

    def color_image(self, grid, sampled):
        low, high = float(grid.min()), float(grid.max())
        if low < 0 < high:
            extent = max(-low, high)
            low, high = -extent, extent
        self.color_range = low, high
        self.color_zero = (0 - low) / (high - low) if low < 0 < high else None
        neutral = np.array((246, 249, 254))
        negative = np.array((180, 53, 27))
        positive = np.array((37, 91, 172))
        t = (sampled.T.astype(float) - low) / (high - low or 1.0)
        if self.color_zero is not None:
            signed = t * 2 - 1
            color = neutral + abs(signed[..., None]) * np.where(signed[..., None] < 0, negative - neutral, positive - neutral)
            self.legend_colors = (negative, neutral, positive)
        else:
            first, second = (negative, neutral) if high <= 0 and low < 0 else (neutral, positive)
            color = first + t[..., None] * (second - first)
            self.legend_colors = (first, second)
        pixels = np.ascontiguousarray(color, dtype=np.uint8)
        return QImage(pixels.data, pixels.shape[1], pixels.shape[0],
                      pixels.strides[0], QImage.Format.Format_RGB888).copy()

    def paintEvent(self, event):
        p = QPainter(self)
        self.probe_transform = self.draw(p, QRectF(self.rect())).inverted()

    def mouseMoveEvent(self, event):
        if self.grid is None or self.origin is None or self.probe_transform is None:
            return
        transform, invertible = self.probe_transform
        p = transform.map(event.position())
        if invertible and 0 <= p.x() <= 1 and 0 <= p.y() <= 1:
            i, j = round(p.x() * self.size_x), round(p.y() * self.size_y)
            xyz = self.origin + i * self.u + j * self.v
            self.probeChanged.emit(f"X {xyz[0]:.4f}  Y {xyz[1]:.4f}  Z {xyz[2]:.4f} Å   ·   {float(self.grid[i, j]):.7g}")
        else:
            self.probeChanged.emit("")

    def leaveEvent(self, event):
        self.probeChanged.emit("")
        super().leaveEvent(event)

    def draw(self, p, rect):
        p.setRenderHint(QPainter.RenderHint.Antialiasing)
        p.fillRect(rect, QColor("#ffffff"))
        u, vx, vy = self.basis
        xmax = self.size_x * u + max(0.0, vx * self.size_y)
        xmin = min(0.0, vx * self.size_y)
        ymax = vy * self.size_y
        scale = min(max(1, rect.width() - 86) / max(0.1, xmax - xmin),
                    max(1, rect.height() - 100) / max(0.1, ymax))

        def point(x, y):
            return QPointF(rect.center().x() + (u*x + vx*y - (xmax+xmin)/2) * scale,
                           rect.center().y() - 15 - (vy*y - ymax/2) * scale)

        bounds = [point(0, 0), point(self.size_x, 0),
                  point(self.size_x, self.size_y), point(0, self.size_y)]
        origin, right, _, top = bounds
        dx, dy = right - origin, top - origin
        transform = QTransform(dx.x(), dx.y(), dy.x(), dy.y(), origin.x(), origin.y())
        if self.filled and not self.heatmap.isNull():
            p.save()
            p.setRenderHint(QPainter.RenderHint.SmoothPixmapTransform)
            p.setTransform(transform, True)
            p.drawImage(QRectF(0, 0, 1, 1), self.heatmap)
            p.restore()
        p.setPen(QPen(QColor("#a6b7ce"), 1))
        for a, b in zip(bounds, bounds[1:] + bounds[:1]):
            p.drawLine(a, b)
        for color, segments in self.curves:
            p.setPen(QPen(QColor(color), 1.7))
            for a, b in segments:
                p.drawLine(point(*a), point(*b))
        p.setFont(ce.ui_font())
        p.setPen(QColor("#435674"))
        if self.grid is not None and self.caption:
            title = p.fontMetrics().elidedText(display(self.caption), Qt.TextElideMode.ElideMiddle,
                                               max(0, int(rect.width()) - 24))
            p.drawText(rect.adjusted(12, 8, -12, 0), Qt.AlignmentFlag.AlignTop | Qt.AlignmentFlag.AlignHCenter, title)
        if self.filled and not self.heatmap.isNull():
            width = min(240.0, rect.width() * 0.45)
            bar = QRectF(rect.center().x() - width / 2, rect.bottom() - 49, width, 9)
            gradient = QLinearGradient(bar.topLeft(), bar.topRight())
            for i, rgb in enumerate(self.legend_colors):
                gradient.setColorAt(i / (len(self.legend_colors) - 1), QColor(*map(int, rgb)))
            p.fillRect(bar, gradient)
            p.drawText(QRectF(bar.left() - 45, bar.bottom(), 90, 18),
                       Qt.AlignmentFlag.AlignHCenter, f"{self.color_range[0]:.4g}")
            p.drawText(QRectF(bar.right() - 45, bar.bottom(), 90, 18),
                       Qt.AlignmentFlag.AlignHCenter, f"{self.color_range[1]:.4g}")
            if self.color_zero is not None:
                p.drawText(QRectF(bar.center().x() - 25, bar.bottom(), 50, 18),
                           Qt.AlignmentFlag.AlignHCenter, "0")
        legend = Message("蓝线 +%.4g · 橙线 −%.4g", "Blue line +%.4g · Orange line −%.4g") % (self.level, self.level) if self.grid is not None else ""
        p.drawText(rect.adjusted(14, 0, -14, -5),
                   Qt.AlignmentFlag.AlignBottom | Qt.AlignmentFlag.AlignHCenter, display(legend))
        return transform

    def export_png(self, path):
        image = QImage(4800, 3150, QImage.Format.Format_RGB32)
        painter = QPainter(image)
        painter.scale(3, 3)
        self.draw(painter, QRectF(0, 0, 1600, 1050))
        painter.end()
        return ce.save_png(image, path)


class ResultsController:
    def __init__(self, main, parse_content, symbols, geometry):
        self.main = main
        self.parse_content = parse_content
        self.symbols = symbols
        self.geometry = geometry
        self.dialog = None
        self.revision = None
        self._lines = []
        self.group_datasets = {}

    @property
    def lines(self):
        revision = self.main.editor.plain_revision()
        if revision != self.revision:
            self._lines = self.main.editor.toPlainText().splitlines()
            self.revision = revision
        return self._lines

    @property
    def source(self):
        return self.main.path or (self.main.data or {}).get("name", Message("当前文档"))

    def invalidate(self):
        self.revision = None
        self._lines = []
        if self.dialog:
            self.dialog.close()

    def show(self, dialog):
        if self.dialog:
            self.dialog.close()
        self.dialog = dialog
        dialog.finished.connect(self.clear_dialog)
        dialog.show()
        return dialog

    def clear_dialog(self):
        self.dialog = None

    def message(self, title, text):
        QMessageBox.information(self.main, display(title), display(text))

    def source_button(self, dialog):
        dialog.add_button(Message("定位原文"), lambda: self.locate_row(dialog))
        dialog.table.itemDoubleClicked.connect(lambda item: self.locate_row(dialog))

    def locate_row(self, dialog):
        row = dialog.table.currentRow()
        if 0 <= row < len(dialog.rows):
            line = dialog.rows[row][-1]
            if isinstance(line, int) and line > 0:
                dialog.close()
                self.main.goto_line(line)

    def choose_file(self, parent, title, filters):
        name, _ = QFileDialog.getOpenFileName(parent, display(title), str(Path(self.source).parent), display(filters))
        return Path(name) if name else None

    def frame_for_line(self, line):
        if self.main.data_revision != self.main.editor.plain_revision():
            return None
        frames = (self.main.data or {}).get("frames", [])
        valid = [(frame["line"], i) for i, frame in enumerate(frames)
                 if frame.get("line") and frame["line"] <= line]
        return max(valid)[1] if valid else None

    def frames_for_current_log(self):
        if self.main.data_revision == self.main.editor.plain_revision():
            return self.main.view.frames
        return []

    def locate_geometry(self, frame):
        if self.main.timer.isActive():
            self.main.toggle_play()
        self.main.jump_frame(frame)
        self.main.exit_editor_full()

    def position_geometry_dialog(self, dialog):
        area = self.main.screen().availableGeometry()
        viewport_x = self.main.view.mapToGlobal(QPoint()).x()
        width = min(dialog.width(), area.width() - 24, max(620, viewport_x - area.left() - 24))
        height = min(dialog.height(), area.height() - 64)
        dialog.resize(width, height)
        dialog.move(max(area.left() + 8, viewport_x - width - 16),
                    max(area.top() + 12, min(area.bottom() - height - 16, self.main.y() + 85)))

    def reveal_workbench(self, dialog):
        self.main.exit_editor_full()
        dialog.hide()
        self.main.raise_()
        self.main.activateWindow()

    def export_frame_gjf(self, parent, index):
        frames = self.main.view.frames
        if not 0 <= index < len(frames):
            return
        if self.main.data_revision != self.main.editor.plain_revision():
            self.message(Message("导出 GJF…", "Export GJF…"), Message(
                "计算文本已修改，请刷新结构后再导出。", "Refresh the geometry from the edited text before exporting."))
            return
        frame = frames[index]
        data = self.main.data or {}
        line = frame.get("line")
        if data.get("type") == "Gaussian log" and line:
            job = read.gaussian_job_at_frame(self.lines, line)
        else:
            charge_spin = (data.get("charge"), data.get("mult"))
            trusted_spin = (charge_spin if data.get("type") == "Gaussian fchk"
                            and all(isinstance(value, int) for value in charge_spin) else None)
            job = read.GaussianIrcJob(0, 0, "", trusted_spin, "", "", "")
        title = Message("导出结构验证输入", "Export Geometry Verification Input")
        description = f"Geometry frame {index + 1}" + (f", source line {line}" if line else "")
        optimize = Message("优化与频率", "Optimization and Frequencies")
        self.export_geometry_gjf(parent, frame, job, title, description, f"frame-{index + 1}", optimize)

    def charge_blocks(self):
        blocks = read.charges(self.lines)
        return blocks + (self.main.data or {}).get("charge_blocks", [])

    def show_charges(self):
        title = Message("电荷分布")
        blocks = self.charge_blocks()
        if not blocks:
            self.message(title, Message("当前文件没有可识别的原子电荷表。请打开包含布居分析或 ESP 电荷的日志。"))
            return
        dialog = ResultDialog(self.main, title)
        methods = QComboBox()
        for method, line, _ in blocks:
            add_item(methods, Message("%s · 第 %d 行") % (method, line))
        methods.setCurrentIndex(len(blocks) - 1)
        dialog.options.addWidget(methods)

        def update():
            method, line, rows = blocks[methods.currentIndex()]
            dialog.set_table([Message("原子"), Message("元素"), Message("电荷 / e"), Message("原文行")], rows,
                             Message("%s\n%s · 原文第 %d 行 · 电荷总和 %.8g e",
                                     "%s\n%s · Source line %d · Charge sum %.8g e")
                             % (self.source, method, line, math.fsum(row[2] for row in rows)))

        def color_atoms():
            method, line, rows = blocks[methods.currentIndex()]
            index = self.frame_for_line(line)
            if (self.main.data and self.main.data["type"] == "Gaussian fchk"
                    and self.main.data_revision == self.main.editor.plain_revision()):
                index = 0
            if index is None:
                self.message(title, Message("这张电荷表缺少可关联的结构帧。如果修改过文本，请先刷新结构。"))
                return
            atoms = self.main.view.frames[index]["atoms"]
            ordered = sorted(rows)
            if len(atoms) != len(rows) or any(
                r[0] != i or self.symbols.get(atom[0], str(atom[0])) != r[1]
                for i, (atom, r) in enumerate(zip(atoms, ordered), 1)
            ):
                self.message(title, Message("电荷表的原子编号与结构帧不一致。可查看和复制原表。"))
                return
            self.main.jump_frame(index)
            values = [r[2] for r in ordered]
            self.main.view.charge_overlay = (index, method, values, max(map(abs, values), default=0.0))
            self.main.view.update()

        dialog.add_button(Message("着色对应结构"), color_atoms)
        dialog.add_button(Message("恢复元素颜色"), self.clear_charge_colors)
        self.source_button(dialog)
        methods.currentIndexChanged.connect(update)
        update()
        self.show(dialog)

    def open_multiwfn_output(self, path):
        suffix = path.suffix.lower()
        if suffix == ".chg":
            self.show_imported_charges(path=path)
        elif topology_file(path) or (path.name.lower().startswith("cpprop") and suffix in {".out", ".log"}):
            self.show_aim(path=path)
        elif suffix in {".cube", ".cub"}:
            title = Message("载入 Multiwfn Cube", "Load Multiwfn Cube")
            try:
                cube = ce.parse_cube(path)
            except (OSError, ValueError, IndexError) as exc:
                self.message(title, error_text(exc))
                return
            frame = self.main.view.current()
            if ((frame is None and not cube["atoms"])
                    or (frame is not None and cube["atoms"] and not ce.same_geometry(frame["atoms"], cube["atoms"]))):
                self.show_surfaces(cube_data=cube)
                return
            # The generic Cube exporter does not identify the scalar field unambiguously.
            cube["field"] = "cube"
            if self.main.open_cube_path(str(path), cube=cube):
                self.show_surfaces()
        elif suffix in {".xyz", ".fch", ".fchk"}:
            self.main.open_in_background(str(path))
        elif suffix in {".png", ".bmp"}:
            image = QImage(str(path))
            if image.isNull():
                self.message(Message("图片预览", "Image Preview"), Message("无法读取图片。", "Could not read the image."))
                return
            dialog = QDialog(self.main)
            dialog.setAttribute(Qt.WidgetAttribute.WA_DeleteOnClose)
            dialog.setWindowTitle(path.name)
            dialog.resize(900, 650)
            scroll = QScrollArea()
            scroll.setWidgetResizable(True)
            picture = QLabel()
            picture.setAlignment(Qt.AlignmentFlag.AlignCenter)
            picture.setPixmap(QPixmap.fromImage(image))
            scroll.setWidget(picture)
            QVBoxLayout(dialog).addWidget(scroll)
            self.show(dialog)
        elif suffix in {".txt", ".dat", ".csv", ".tsv", ".out", ".log"}:
            if suffix in {".out", ".log"} or not self.show_numeric_output(path):
                self.show(LogStreamDialog(self.main, str(path)))
        else:
            self.message(Message("Multiwfn 输出", "Multiwfn Output"),
                         Message("可在输出目录中使用对应工具打开此格式。",
                                 "Open this format from the output directory with its corresponding tool."))

    def show_numeric_output(self, path):
        try:
            if path.stat().st_size > 8 * 1024 * 1024:
                return False
            rows = read.numeric_output(path.read_text(encoding="utf-8-sig", errors="replace"))
        except OSError:
            return False
        if len(rows) < 2:
            return False
        dialog = ResultDialog(self.main, Message("Multiwfn 数值曲线", "Multiwfn Numerical Plot"))
        columns = [Message("第 %d 列", "Column %d") % (i + 1) for i in range(len(rows[0]))]
        x_axis = QComboBox()
        y_axis = QComboBox()
        add_items(x_axis, columns)
        add_items(y_axis, columns)
        y_axis.setCurrentIndex(1)
        for widget in (label(Message("横轴")), x_axis, label(Message("纵轴", "Y axis")), y_axis):
            dialog.options.addWidget(widget)

        def update():
            x, y = x_axis.currentIndex(), y_axis.currentIndex()
            points = [(row[x], row[y]) for row in rows]
            dialog.set_table([columns[x], columns[y]], points[:2000],
                             Message("%s · %d 个数据点，预览前 2000 行",
                                     "%s · %d data points, first 2000 rows in the table")
                             % (str(path), len(points)))
            dialog.set_curve(path.name, columns[x], columns[y], points)

        x_axis.currentIndexChanged.connect(update)
        y_axis.currentIndexChanged.connect(update)
        update()
        self.show(dialog)
        return True

    def show_imported_charges(self, *, path=None):
        title = Message("导入原子电荷", "Import Atomic Charges")
        path = path or self.choose_file(self.main, title, "Multiwfn (*.chg)")
        if not path:
            return
        try:
            rows = read.charge_file(path.read_text(encoding="utf-8-sig"))
        except (OSError, ValueError) as exc:
            self.message(title, error_text(exc))
            return
        if not rows:
            self.message(title, Message("电荷文件为空。", "The charge file is empty."))
            return
        dialog = ResultDialog(self.main, title)
        dialog.set_table([Message("原子"), Message("元素"), "X / Å", "Y / Å", "Z / Å",
                          Message("电荷 / e"), Message("原文行")], rows,
                         Message("%s\n电荷总和 %.8g e · 确切的电荷方法以生成文件时的设置为准。",
                                 "%s\nCharge sum %.8g e · The method is determined by the calculation used to make the file.")
                         % (str(path), math.fsum(row[5] for row in rows)))

        def color():
            view = self.main.view
            frame = view.current()
            atom_positions = [(self.symbols.get(a[0], str(a[0])), *a[1:4])
                              for a in frame["atoms"]] if frame else []
            if not ce.same_geometry(atom_positions, [row[1:5] for row in rows]):
                self.message(title, Message("当前帧的元素、原子顺序或坐标与 .chg 文件不一致。",
                                            "The current frame and .chg file differ in elements, atom order, or coordinates."))
                return
            values = [row[5] for row in rows]
            view.charge_overlay = (view.idx, path.name, values, max(map(abs, values)))
            view.update()

        dialog.add_button(Message("着色对应结构"), color)
        dialog.add_button(Message("恢复元素颜色"), self.clear_charge_colors)
        self.show(dialog)

    def clear_charge_colors(self):
        self.main.view.charge_overlay = None
        self.main.view.update()

    def read_cube_dialog(self, title):
        path = self.choose_file(self.main, title, "Gaussian Cube (*.cube *.cub)")
        if path is None:
            return None, None
        try:
            return path, ce.parse_cube(path)
        except (OSError, ValueError, IndexError) as exc:
            self.message(title, error_text(exc))
            return None, None

    def show_esp(self):
        title = Message("静电势 Cube", "Electrostatic Potential Cube")
        path, cube = self.read_cube_dialog(title)
        if cube is None or not self.match_cube_frame(title, cube):
            return
        cube["field"] = "esp"
        if self.main.open_cube_path(path, cube=cube):
            self.main.panel.iso_pos.setChecked(True)
            self.main.panel.iso_neg.setChecked(True)
            self.main.set_cube_level(0.02)
            self.show_surfaces()

    def match_cube_frame(self, title, cube):
        frame = self.main.view.current()
        if not frame and not cube["atoms"]:
            self.message(title, Message("该 Cube 没有原子坐标，请先载入对应结构。",
                                        "This cube has no atom coordinates. Open its molecular structure first."))
            return False
        if frame and cube["atoms"] and not ce.same_geometry(frame["atoms"], cube["atoms"]):
            self.message(title, Message("Cube 与当前帧的原子顺序或坐标不同。请切换到相同构型和坐标系后再打开。",
                                        "The cube and current frame differ in atom order or coordinates. Open the matching geometry first."))
            return False
        return True

    def show_esp_surface(self):
        title = Message("分子表面静电势", "Electrostatic Potential on Molecular Surface")
        path, density = self.read_cube_dialog(Message("选择电子密度 Cube", "Choose Electron Density Cube"))
        if density is None or not self.match_cube_frame(title, density):
            return
        _, esp = self.read_cube_dialog(Message("选择静电势 Cube（原子单位）", "Choose Electrostatic Potential Cube (Atomic Units)"))
        if esp is None:
            return
        if any(cube["data"].shape[0] != 1 for cube in (density, esp)):
            self.message(title, Message("请分别选择单数据集的电子密度 Cube 和静电势 Cube。",
                                        "Select one single-dataset density cube and one single-dataset ESP cube."))
            return
        if not ce.same_geometry(density["atoms"], esp["atoms"]):
            self.message(title, Message("两个 Cube 的原子顺序或坐标不一致，无法可靠映射。",
                                        "The cube files differ in atom order or coordinates, so reliable mapping is unavailable."))
            return
        density["field"] = "density"
        if not self.main.open_cube_path(path, cube=density):
            return
        view = self.main.view
        view.esp_cube = esp
        self.main.panel.iso_pos.setChecked(True)
        self.main.panel.iso_neg.setChecked(False)
        self.main.set_cube_level(0.001)
        view._prepare_iso(density["atoms"])
        if not view.iso_triangles:
            self.message(title, Message("当前 0.001 e/bohr³ 密度等值面为空，可在视窗下方调节等值。",
                                        "The 0.001 e/bohr³ isosurface is empty. Adjust the isovalue below the viewport."))
        elif not np.isfinite(view.esp_values).any():
            self.message(title, Message("静电势网格未覆盖当前密度面，超出网格的区域显示为灰色。",
                                        "The ESP grid misses the current density surface. Out-of-grid regions are gray."))

    def show_aim(self, *, path=None, geometry=None, quick=False):
        title = Message("波函数拓扑 · AIM / BCP", "Wavefunction Topology · AIM / BCP")
        path = path or self.choose_file(self.main, title, "Multiwfn topology (*.txt *.out *.log)")
        if not path:
            return False
        try:
            dialog = TopologyDialog(self.main, Path(path), geometry, quick=quick)
        except (OSError, ValueError) as exc:
            self.message(title, error_text(exc))
            return False
        self.show(dialog)
        return True

    def show_key_geometry(self):
        title = Message("重点键长与键角", "Key Bond Lengths and Angles")
        frame = self.require_frame(title)
        if not frame:
            return
        view = self.main.view
        index = view.idx
        atoms = frame["atoms"]
        bonds = {(min(a, b), max(a, b)) for a, b, _ in view.displayed_bonds()}
        neighbors = [[] for atom in atoms]
        for a, b in sorted(bonds):
            neighbors[a].append(b)
            neighbors[b].append(a)
        selected = frozenset(view.selected)
        dialog = BondAnalysisDialog(self.main, title)
        hydrogens = text_widget(QCheckBox, Message("包括氢原子", "Include hydrogen atoms"))
        has_heavy_bond = any(atoms[a][0] > 1 and atoms[b][0] > 1 for a, b in bonds)
        hydrogens.setChecked(bool(selected) or not has_heavy_bond)
        focus = text_widget(QCheckBox, Message("仅涉及打开时所选原子", "Only involve the initial atom selection"))
        focus.setEnabled(bool(selected))
        focus.setChecked(bool(selected))
        dialog.options.addWidget(hydrogens)
        dialog.options.addWidget(focus)
        visible = []

        def included(indices):
            return ((hydrogens.isChecked() or all(atoms[i][0] != 1 for i in indices))
                    and (not focus.isChecked() or bool(selected.intersection(indices))))

        def update():
            visible.clear()
            for pair in sorted(bonds):
                if included(pair):
                    visible.append((pair, self.geometry[0](*(atoms[i] for i in pair))))
            for center, adjacent in enumerate(neighbors):
                for a, b in combinations(sorted(adjacent), 2):
                    indices = (a, center, b)
                    if included(indices):
                        value = self.geometry[1](*(atoms[i] for i in indices))
                        if value is not None:
                            visible.append((indices, value))
            rows = []
            for indices, value in visible:
                pair = len(indices) == 2
                names = "–".join(f"{self.symbols.get(atoms[i][0], atoms[i][0])}{i + 1}" for i in indices)
                rows.append((Message("键长", "Bond length") if pair else Message("键角", "Bond angle"),
                             names, value, "Å" if pair else "°"))
            dialog.set_table([Message("类型"), Message("原子组合", "Atoms"), Message("数值", "Value"),
                              Message("单位")], rows,
                             Message("第 %d 帧 · 按结构连接关系汇总，角度中间原子为顶点。单击表格可定位原子。",
                                     "Frame %d · Based on structure connectivity. The middle atom is the angle vertex. Click a row to locate its atoms.")
                             % (index + 1))
            dialog.set_column_widths([120, 210, 150, 90], stretch_index=1)
            dialog.align_columns(numeric=(2,), centered=(1, 3))

        def locate(row, column):
            if 0 <= row < len(visible):
                self.main.jump_frame(index)
                self.select_atoms(visible[row][0])

        hydrogens.toggled.connect(update)
        focus.toggled.connect(update)
        dialog.table.cellClicked.connect(locate)
        update()
        self.show(dialog)

    def require_frame(self, title):
        frame = self.main.view.current()
        if not frame or not frame.get("atoms"):
            self.message(title, Message("请先载入分子结构。"))
            return None
        return frame

    def select_atoms(self, indices):
        self.main.view.selected = list(indices)
        self.main.view.selectionChanged.emit(list(indices))
        self.main.view.update()

    def show_atoms(self):
        title = Message("原子属性")
        frame = self.require_frame(title)
        if not frame:
            return
        index = self.main.view.idx
        dialog = ResultDialog(self.main, title)
        columns = [Message("原子"), Message("元素"), Message("原子序数"), "X / Å", "Y / Å", "Z / Å"]
        is_fchk = ((self.main.data or {}).get("type") == "Gaussian fchk"
                   and self.main.data_revision == self.main.editor.plain_revision())
        blocks = [(method, line, rows) for method, line, rows in self.charge_blocks()
                  if len(rows) == len(frame["atoms"]) and
                  (self.frame_for_line(line) == index or is_fchk)]
        charge = {}
        if blocks:
            method, _, values = blocks[-1]
            charge = {(i, sym): q for i, sym, q, _ in values}
            columns.append(method + " / e")
        rows = []
        for i, (z, x, y, spatial_z) in enumerate(frame["atoms"], 1):
            symbol = self.symbols.get(z, str(z))
            row = (i, symbol, z, x, y, spatial_z)
            rows.append((*row, charge.get((i, symbol))) if charge else row)
        dialog.set_table(columns, rows, Message("%s\n第 %d 帧 · 单击原子行可在三维视图中定位。") %
                         (self.source, index + 1))
        dialog.table.cellClicked.connect(lambda row, col: (
            self.main.jump_frame(index), self.select_atoms([row])))

        def look_up():
            row = dialog.table.currentRow()
            if 0 <= row < len(frame["atoms"]):
                self.main.show_periodic_table(frame["atoms"][row][0])

        lookup_btn = dialog.add_button(Message("查元素性质…"), look_up)
        lookup_btn.setEnabled(False)
        dialog.table.currentCellChanged.connect(
            lambda row, *_: lookup_btn.setEnabled(0 <= row < len(frame["atoms"])))
        self.show(dialog)

    def show_bonds(self):
        title = Message("键属性")
        frame = self.require_frame(title)
        if not frame:
            return
        index = self.main.view.idx
        dialog = BondAnalysisDialog(self.main, title)
        matrix = {}
        for line, block in read.wiberg_matrices(self.lines):
            if self.frame_for_line(line) == index:
                matrix = block
        rows = []
        bonds = list(self.main.view.displayed_bonds())
        for i, j, order in bonds:
            a, b = frame["atoms"][i], frame["atoms"][j]
            rows.append((i + 1, self.symbols.get(a[0], str(a[0])),
                         j + 1, self.symbols.get(b[0], str(b[0])),
                         self.geometry[0](a, b), BOND_ORDER_CHOICES[order] if isinstance(order, str) else order,
                         matrix.get((i + 1, j + 1), matrix.get((j + 1, i + 1)))))
        dialog.set_table([Message("原子 A"), Message("元素 A"), Message("原子 B"), Message("元素 B"),
                          Message("距离 / Å"), Message("显示键级", "Displayed Order"), Message("Wiberg 键指数")],
                         rows, Message("%s\n连接与键级来自当前视图。Wiberg 值取自该步的原始 NBO 输出。",
                                       "%s\nConnectivity and order reflect the current view. Wiberg indices come from the original NBO output for this step.") % self.source)
        dialog.set_column_widths([64, 74, 64, 74, 122, 120, 155], stretch_index=6)
        dialog.align_columns(numeric=(4,), centered=(5, 6))
        dialog.table.cellClicked.connect(lambda row, col: (
            self.main.jump_frame(index), self.select_atoms(bonds[row][:2])))
        self.show(dialog)

    def show_pcm(self):
        dialog = ResultDialog(self.main, Message("PCM 溶剂化空腔"))
        metadata = read.pcm_metadata(self.lines)
        dialog.set_table([Message("日志记录"), Message("原文行")], metadata,
                         Message("可读取 Gaussian GeomView 的 points.off，或导入四列 X Y Z 半径。\n") + self.source)
        self.source_button(dialog)

        def load():
            frame = self.require_frame(dialog.windowTitle())
            if not frame:
                return
            path = self.choose_file(dialog, Message("载入 PCM 空腔数据"), Message("空腔数据 (*.off *.csv *.tsv *.txt *.dat);;所有文件 (*.*)"))
            if not path:
                return
            unit, accepted = QInputDialog.getItem(dialog, display(Message("空腔长度单位")),
                                                   display(Message("文件坐标和半径的长度单位")), ["Å", "bohr"], 0, False)
            if not accepted:
                return
            try:
                text = path.read_text(encoding="utf-8-sig", errors="replace")
                index = self.main.view.idx
                if path.suffix.lower() == ".off" or text.lstrip().startswith("OFF"):
                    vertices, faces = read.cavity_off(text, unit)
                    sphere_rows = []
                    summary = Message("%s · %d 个顶点 · %d 个面") % (path.name, len(vertices), len(faces))
                else:
                    sphere_rows = read.cavity_spheres(text, unit)
                    if not sphere_rows:
                        raise ValueError(Message("文件没有空腔球体。"))
                    vertices, faces = [], []
                    summary = Message("%s · %d 个空腔球") % (path.name, len(sphere_rows))
                self.main.view.cavity_overlay = (index, summary, [row[:4] for row in sphere_rows],
                                                 vertices, faces)
                self.main.view.update()
                bind_text(dialog.details, "setText", Message("%s\n已叠加到第 %d 帧。请确认坐标系与该帧一致。") % (summary, index + 1))
            except (OSError, ValueError) as exc:
                QMessageBox.warning(dialog, display(Message("空腔读取失败")), error_text(exc))

        def clear():
            self.main.view.cavity_overlay = None
            self.main.view.update()

        dialog.add_button(Message("载入空腔…"), load)
        dialog.add_button(Message("清除叠加"), clear)
        self.show(dialog)

    def show_surfaces(self, *, cube_data=None):
        if cube_data is None and self.main.view.cube is None:
            self.main.load_cube()
        cube = cube_data if cube_data is not None else self.main.view.cube
        if cube is None:
            return
        dialog = QDialog(self.main)
        dialog.setAttribute(Qt.WidgetAttribute.WA_DeleteOnClose)
        is_esp = cube.get("field") == "esp"
        bind_text(dialog, "setWindowTitle", Message("静电势等值线", "Electrostatic Potential Contours")
                  if is_esp else Message("等值面与等值线"))
        dialog.resize(800, 640)
        dataset = QComboBox()
        ids = cube["dataset_ids"]
        for i in range(cube["data"].shape[0]):
            add_item(dataset, Message("轨道 %d") % ids[i] if ids else Message("数据集 %d") % (i + 1))
        dataset.setCurrentIndex(self.main.view.cube_dataset if cube_data is None else 0)
        plane = QComboBox()
        for name in CUBE_AXIS_NAMES:
            add_item(plane, Message("固定%s网格轴") % name)
        plane.setCurrentIndex(2)
        layer = QSpinBox()
        level = QDoubleSpinBox()
        level.setDecimals(8)
        level.setRange(0.00000001, 1e6)
        level.setValue(self.main.view.iso_value)
        level.setSingleStep(0.005)
        contour = ContourWidget()
        details = label("")
        probe = label("")
        probe.setMinimumHeight(20)
        contour.probeChanged.connect(probe.setText)
        filled = text_widget(QCheckBox, Message("色彩图", "Color map"))
        filled.setChecked(True)
        detail = QComboBox()
        add_item(detail, Message("标准（32）", "Standard (32)"), 32)
        add_item(detail, Message("精细（64）", "Detailed (64)"), 64)
        detail.setCurrentIndex(detail.findData(self.main.view.iso_detail))
        preview = QTimer(dialog)
        preview.setSingleShot(True)
        preview.setInterval(85)

        def update():
            preview.stop()
            axis = plane.currentIndex()
            other = [i for i in range(3) if i != axis]
            volume = cube["data"][dataset.currentIndex()].transpose(2, 1, 0)
            # np.take can copy the entire transposed volume on every keystroke.
            index = [slice(None)] * 3
            index[axis] = layer.value() - 1
            grid = volume[tuple(index)]
            origin = cube["origin"] + (layer.value() - 1) * cube["steps"][axis]
            contour.filled = filled.isChecked()
            caption = Message("%s · 数据集 %d · 网格轴 %d · 第 %d 层",
                              "%s · Dataset %d · Grid axis %d · Slice %d") % (
                                  cube["name"], dataset.currentIndex() + 1, axis + 1, layer.value())
            if is_esp:
                caption += " · ESP (a.u.)"
            elif cube.get("unit"):
                caption += " · " + cube["unit"]
            contour.set_slice(grid, cube["steps"][other[0]], cube["steps"][other[1]], level.value(), origin, caption)
            bind_text(details, "setText", Message("%s · 层原点 (%.4f, %.4f, %.4f) Å · 切片值域 %.5g 至 %.5g")
                            % (cube["name"], *origin, float(grid.min()), float(grid.max()))
                      + (Message(" a.u.（静电势）", " a.u. (ESP)") if is_esp else " " + cube.get("unit", "")))

        def change_plane():
            n = cube["shape"][plane.currentIndex()]
            layer.blockSignals(True)
            layer.setRange(1, n)
            layer.setValue((n + 1) // 2)
            layer.blockSignals(False)
            update()

        def change_surface():
            if preview.isActive():
                update()
            self.main.panel.cube_combo.setCurrentIndex(dataset.currentIndex())
            self.main.view.iso_detail = detail.currentData()
            self.main.set_cube_level(level.value())
            self.main.view.iso_jobs.flush()

        def open_other():
            previous = self.main.view.cube
            self.main.load_cube()
            if self.main.view.cube is not previous:
                dialog.close()
                self.show_surfaces()

        def save():
            if preview.isActive():
                update()
            path, _ = QFileDialog.getSaveFileName(dialog, display(Message("保存等值线图")), "contour.png", "PNG (*.png)")
            if path and not contour.export_png(path):
                QMessageBox.warning(dialog, display(Message("导出失败")), display(Message("无法保存图像。")))

        controls = QHBoxLayout()
        for widget in (dataset, plane, text_widget(QLabel, Message("层号")), layer, text_widget(QLabel, Message("等值")), level):
            controls.addWidget(widget)
        controls.addWidget(filled)
        controls.addStretch(1)
        footer = QHBoxLayout()
        footer.addWidget(label(Message("3D 网格", "3D mesh")))
        footer.addWidget(detail)
        for text, action in ((Message("载入其他 Cube…"), open_other), (Message("应用到三维等值面"), change_surface),
                             (Message("保存等值线 PNG…"), save), (Message("关闭"), dialog.close)):
            button = text_widget(QPushButton, text)
            button.clicked.connect(action)
            if cube_data is not None and action == change_surface:
                button.setEnabled(False)
                bind_text(button, "setToolTip", Message("请先打开 Cube 对应的结构，再载入三维等值面。",
                                                        "Open the matching structure before loading the 3D isosurface."))
            footer.addWidget(button)
        layout = QVBoxLayout(dialog)
        layout.addWidget(details)
        layout.addLayout(controls)
        layout.addWidget(contour, 1)
        layout.addWidget(probe)
        layout.addLayout(footer)
        filled.toggled.connect(update)
        plane.currentIndexChanged.connect(change_plane)
        dataset.currentIndexChanged.connect(update)
        preview.timeout.connect(update)
        for widget in (layer, level):
            widget.valueChanged.connect(lambda _value: preview.start())
        change_plane()
        self.show(dialog)

    def show_nmr(self):
        title = Message("NMR 屏蔽与化学位移")
        blocks = read.nmr(self.lines)
        if not blocks:
            self.message(title, Message("当前文件没有 Gaussian NMR 磁屏蔽表。"))
            return
        dialog = ResultDialog(self.main, title)
        dataset, element = QComboBox(), QComboBox()
        for name, line, _ in blocks:
            add_item(dataset, Message("%s · 第 %d 行") % (name, line))
        dataset.setCurrentIndex(len(blocks) - 1)
        reference = QLineEdit()
        bind_text(reference, "setPlaceholderText", Message("参考屏蔽值 / ppm"))
        bind_text(reference, "setToolTip", Message("输入当前元素的参考屏蔽值。化学位移 δ = σ(参考) − σ(原子)。"))
        for widget in (dataset, element, reference):
            dialog.options.addWidget(widget)

        def update():
            _, line, values = blocks[dataset.currentIndex()]
            filtered = [row for row in values if row[1] == element.currentText()]
            ref = reference.text().strip()
            sigma = read.to_float(ref) if read.NUMBER.fullmatch(ref) else None
            if sigma is not None and not math.isfinite(sigma):
                sigma = None
            rows = [(i, symbol, iso, aniso, None if sigma is None else sigma - iso, source)
                    for i, symbol, iso, aniso, source in filtered]
            dialog.set_table([Message("原子"), Message("元素"), Message("等方屏蔽 / ppm"), Message("各向异性 / ppm"),
                              Message("化学位移 δ / ppm"), Message("原文行")], rows,
                             Message("%s · 第 %d 行\n%s") % (self.source, line,
                              Message("化学位移参考 σ = %s ppm") % sigma if sigma is not None else
                              Message("当前为屏蔽值。输入同元素的参考屏蔽值后可换算 δ。")))
            column = 2 if sigma is None else 4
            title_text = Message("磁屏蔽") if sigma is None else Message("化学位移")
            peaks = Counter(row[column] for row in rows)
            dialog.set_curve(title_text, title_text + " / ppm", Message("原子计数"),
                             sorted(peaks.items()), sticks=True, reverse_x=sigma is not None)

        def change_dataset():
            element.blockSignals(True)
            element.clear()
            element.addItems(sorted({row[1] for row in blocks[dataset.currentIndex()][2]}))
            element.blockSignals(False)
            reference.clear()
            update()

        def change_element():
            reference.clear()
            update()

        self.source_button(dialog)
        dataset.currentIndexChanged.connect(change_dataset)
        element.currentIndexChanged.connect(change_element)
        reference.editingFinished.connect(update)
        change_dataset()
        self.show(dialog)

    def show_ord(self):
        title = Message("ORD 旋光色散")
        rows = read.optical_rotation(self.lines)
        if not rows:
            self.message(title, Message("当前文件没有可识别的 Gaussian 比旋光度 [Alpha] 输出。"))
            return
        dialog = ResultDialog(self.main, title)
        dialog.set_table([Message("波长 / nm"), Message("[α] / °（日志原值）"), Message("类型"), Message("原文行")], rows,
                         self.source + Message("\n曲线采用日志明确给出波长的数据。"))
        points = sorted((x, y) for x, y, _, _ in rows if x is not None)
        dialog.set_curve(title, Message("波长 / nm"), Message("[α] / °（日志原值）"), points)
        self.source_button(dialog)
        self.show(dialog)

    def show_vibronic(self):
        dialog = ResultDialog(self.main, Message("振电光谱"))
        source = self.source
        available = []
        transitions = read.vibronic_transitions(self.lines)
        if transitions:
            available.append((Message("日志中的振电跃迁"), (transitions, Message("波数 / cm⁻¹"), Message("强度（原值）"), source), False))
        for line, matrix in read.duschinsky_matrices(self.lines):
            available.append((Message("Duschinsky 矩阵 · 第 %d 行") % line, (line, matrix), True))
        modes = QComboBox()
        dialog.options.addWidget(modes)
        add_items(modes, [item[0] for item in available])

        def update():
            if modes.currentIndex() < 0:
                dialog.set_table([Message("波数"), Message("强度"), Message("来源行")], [],
                    Message("可查看日志中的 Duschinsky 矩阵，或导入振电谱的两列文本数据。"))
                return
            name, payload, matrix_mode = available[modes.currentIndex()]
            if matrix_mode:
                line, matrix = payload
                rows = sorted({r for r, _ in matrix})
                columns = sorted({c for _, c in matrix})
                dialog.set_table([Message("初态模式")] + [Message("末态 %d") % c for c in columns],
                                 [(r, *[matrix.get((r, c)) for c in columns]) for r in rows],
                                 Message("%s\n初态为行，末态为列 · 原文第 %d 行") % (source, line))
                for i, row in enumerate(rows):
                    for j, col in enumerate(columns, 1):
                        value = matrix.get((row, col))
                        if value is not None:
                            saturation = min(1, abs(value))
                            ink = QColor("#235ba8" if value >= 0 else "#b54434")
                            item = dialog.table.item(i, j)
                            item.setBackground(QColor.fromRgbF(
                                1 - (1 - ink.redF()) * saturation,
                                1 - (1 - ink.greenF()) * saturation,
                                1 - (1 - ink.blueF()) * saturation))
                            if saturation > .67:
                                item.setForeground(QColor("#ffffff"))
                dialog.set_curve("", "", "", [])
            else:
                points, xlabel, ylabel, origin = payload
                dialog.set_table([xlabel, ylabel, Message("来源行")], points, origin)
                dialog.set_curve(name, xlabel, ylabel, sorted((x, y) for x, y, _ in points),
                                 sticks=origin == source)

        def import_spectrum():
            path = self.choose_file(dialog, Message("导入振电光谱"), Message("两列光谱 (*.csv *.tsv *.dat *.txt);;所有文件 (*.*)"))
            if not path:
                return
            units = [Message("波数 / cm⁻¹"), Message("能量 / eV"), Message("波长 / nm"),
                     Message("横轴（文件原值）")]
            labels = display(units)
            choice, ok = QInputDialog.getItem(dialog, display(Message("横轴单位")),
                                             display(Message("选择文件横轴所用单位")), labels, 0, False)
            if not ok:
                return
            units = units[labels.index(choice)]
            try:
                points = read.spectrum_file(path.read_text(encoding="utf-8-sig", errors="replace"))
                if not points:
                    raise ValueError(Message("没有可读取的两列数值。"))
            except (OSError, ValueError) as exc:
                QMessageBox.warning(dialog, display(Message("导入失败")), error_text(exc))
                return
            available.append((path.name, (points, units, Message("强度（文件原值）"), str(path)), False))
            add_item(modes, path.name)
            modes.setCurrentIndex(len(available) - 1)

        def locate():
            index = modes.currentIndex()
            if index < 0:
                return
            _, payload, matrix_mode = available[index]
            if matrix_mode:
                dialog.close()
                self.main.goto_line(payload[0])
            elif payload[-1] == source:
                self.locate_row(dialog)

        dialog.add_button(Message("导入光谱…"), import_spectrum)
        locate_btn = dialog.add_button(Message("定位日志原文"), locate)

        def change_mode():
            update()
            i = modes.currentIndex()
            locate_btn.setEnabled(i >= 0 and (available[i][2] or available[i][1][-1] == source))

        modes.currentIndexChanged.connect(change_mode)
        change_mode()
        self.show(dialog)

    def show_scan(self):
        tables = read.scan_tables(self.lines)
        if not tables:
            self.message(Message("扫描"), Message("未找到已打印的 Gaussian 刚性或柔性扫描汇总。"))
            return
        dialog = ResultDialog(self.main, Message("势能面扫描"))
        self.position_geometry_dialog(dialog)
        link = FramePlotLink(self, dialog)
        groups, axis = QComboBox(), QComboBox()
        add_items(groups, [Message("%s · 第 %d 行") % (name, line) for name, line, _, _ in tables])
        groups.setCurrentIndex(len(tables) - 1)
        dialog.options.addWidget(groups)
        dialog.options.addWidget(text_widget(QLabel, Message("横轴")))
        dialog.options.addWidget(axis)
        units = dialog.add_energy_units()

        def update(keep_selection=False):
            selected_row = dialog.table.currentRow() if keep_selection else -1
            group = groups.currentIndex()
            title, line, points, definitions = tables[group]
            unit = units.currentData()
            reference = points[-1][1]
            ylabel = ce.energy_label(unit)
            names = list(dict.fromkeys(key for _, _, values, _ in points for key in values))
            headers = [Message("扫描点"), ylabel] + [definitions.get(key, key) for key in names] + [Message("原文行")]
            rows = [(i, ce.energy_value(e, unit, reference), *[coords.get(k) for k in names], source)
                    for i, e, coords, source in points]
            dialog.set_table(headers, rows, Message("%s\n%s · 第 %d 行 · 扫描坐标按日志原值显示") %
                             (self.source, title, line) + ce.energy_reference_note(unit, reference))
            key = axis.currentData()
            xy = [(coords.get(key) if key else i, rows[row][1])
                  for row, (i, _, coords, _) in enumerate(points)]
            plotted = [i for i, (x, _) in enumerate(xy) if x is not None]
            dialog.set_curve(title, combo_text(axis), ylabel, [xy[i] for i in plotted],
                             include_zero=unit != "original", integer_x=key is None)
            if keep_selection:
                mapped = link.frames
            else:
                start = read.gaussian_irc_job(self.lines, line).start + 1
                if group:
                    start = max(start, tables[group - 1][2][-1][3] + 1)
                mapped = read.matching_energy_frames(self.lines, self.frames_for_current_log(), start, line,
                                                     [energy for _, energy, _, _ in points],
                                                     optimized=title == "柔性扫描")
            link.update(mapped, plotted, selected_row)

        def group_changed():
            _, _, points, definitions = tables[groups.currentIndex()]
            variables = list(dict.fromkeys(key for _, _, values, _ in points for key in values))
            axis.blockSignals(True)
            axis.clear()
            add_item(axis, Message("扫描点"), None)
            for key in variables:
                add_item(axis, definitions.get(key, key), key)
            if len(definitions) == 1:
                axis.setCurrentIndex(max(0, axis.findData(next(iter(definitions)))))
            elif len(variables) == 1:
                axis.setCurrentIndex(1)
            axis.blockSignals(False)
            update()

        self.source_button(dialog)
        groups.currentIndexChanged.connect(group_changed)
        axis.currentIndexChanged.connect(lambda: update())
        units.currentIndexChanged.connect(lambda: update(keep_selection=True))
        group_changed()
        self.show(dialog)

    def show_irc(self):
        revision = self.main.editor.plain_revision()
        if self.dialog and self.dialog.property("ircRevision") == revision:
            self.dialog.show()
            self.dialog.raise_()
            self.dialog.activateWindow()
            return
        title = Message("IRC / 反应路径")
        tables = read.irc_tables(self.lines)
        if not tables:
            frames = [(i, frame) for i, frame in enumerate(self.main.view.frames)
                      if "point" in frame["label"].lower() or frame["label"] == "final geometry"]
            if not frames:
                self.message(title, Message("未找到 IRC 路径汇总或已识别的路径帧。"))
                return
            self.frame_plot(title, frames, Message(
                "已识别的路径帧。横轴为步号。", "Identified path steps plotted against step number."))
            return
        dialog = ResultDialog(self.main, title)
        dialog.setProperty("ircRevision", revision)
        self.position_geometry_dialog(dialog)
        group = QComboBox()
        add_items(group, [Message("反应路径 · 第 %d 行") % line for line, _, _ in tables])
        group.setCurrentIndex(len(tables) - 1)
        dialog.options.addWidget(group)
        units = dialog.add_energy_units()
        selection = label("")
        dialog.layout_.insertWidget(dialog.layout_.indexOf(dialog.body) + 1, selection)
        export = text_widget(QPushButton, Message("导出 GJF…", "Export GJF…"))
        dialog.footer.insertWidget(2, export)
        workbench = text_widget(QPushButton, Message("查看工作台", "View Workbench"))
        dialog.footer.insertWidget(3, workbench)
        measures = text_widget(QPushButton, Message("固定测量曲线…", "Pinned Measurements…"))
        dialog.footer.insertWidget(4, measures)
        jobs = [read.gaussian_irc_job(self.lines, line) for line, _, _ in tables]
        frame_indices = []
        plotted_rows = []
        updating = False

        def select_row(row, *_):
            if updating or not 0 <= row < len(frame_indices):
                return
            dialog.plot.selected = plotted_rows.index(row)
            dialog.plot.update()
            index = frame_indices[row]
            export.setEnabled(index is not None)
            workbench.setEnabled(index is not None)
            if index is None:
                bind_text(selection, "setText", Message("日志中没有能与此路径点对应的几何坐标。",
                                                        "No matching geometry was found for this IRC point."))
                return
            frame = self.main.view.frames[index]
            self.locate_geometry(index)
            bind_text(selection, "setText", Message("工作台已显示路径点 %d · 几何坐标见第 %d 行",
                                                    "Workbench shows path point %d · Geometry at line %d")
                      % (dialog.rows[row][0], frame["line"]))

        def update(keep_selection=False):
            nonlocal frame_indices, plotted_rows, updating
            index = group.currentIndex()
            line, reference, original = tables[index]
            unit = units.currentData()
            relative_to_ts = reference is not None
            offset = 0.0 if relative_to_ts else original[-1][2]
            y = ce.energy_label(unit, relative_to_ts=relative_to_ts)
            ref = (Message(" · TS 参考能 %.12g Eh", " · TS reference energy %.12g Eh") % reference
                   if relative_to_ts else ce.energy_reference_note(unit, offset))
            x = Message("反应坐标（日志原值）")
            row = dialog.table.currentRow() if keep_selection else -1
            if not 0 <= row < len(original):
                row = min(range(len(original)), key=lambda i: abs(original[i][1]))
            rows = [(point, coord, ce.energy_value(energy, unit, offset), source)
                    for point, coord, energy, source in original]
            updating = True
            dialog.set_table([Message("路径点"), x, y, Message("原文行")], rows,
                             Message("%s · 第 %d 行%s") % (self.source, line, ref))
            plotted_rows = sorted(range(len(rows)), key=lambda row: rows[row][1])
            dialog.set_curve(title, x, y, [(rows[i][1], rows[i][2]) for i in plotted_rows],
                             include_zero=relative_to_ts or unit != "original")
            if not keep_selection:
                if self.main.data_revision == revision and (self.main.data or {}).get("type") == "Gaussian log":
                    start = jobs[index].start
                    if index:
                        start = max(start, tables[index - 1][2][-1][-1])
                    frame_indices = read.irc_geometry_map(self.lines, self.main.view.frames, start, line - 1, original)
                else:
                    frame_indices = [None] * len(rows)
            dialog.table.setCurrentCell(row, 0)
            updating = False
            select_row(row)

        def export_current():
            row = dialog.table.currentRow()
            if row < 0 or frame_indices[row] is None or self.main.editor.plain_revision() != revision:
                return
            source_job = jobs[group.currentIndex()]
            number, coordinate, _, line = dialog.rows[row]
            endpoint = coordinate != 0 and row in (plotted_rows[0], plotted_rows[-1])
            self.export_irc_gjf(dialog, self.main.view.frames[frame_indices[row]], source_job,
                                number, coordinate, line, endpoint)

        def show_workbench():
            self.reveal_workbench(dialog)

        def plot_measurements():
            self.main.plot_measurement_trend(
                [(dialog.rows[row][1], frame_indices[row]) for row in plotted_rows],
                Message("反应坐标（日志原值）", "Reaction Coordinate (Log Values)"), parent=dialog)

        def select_marker(index):
            row = plotted_rows[index]
            if dialog.table.currentRow() == row:
                select_row(row)
            else:
                dialog.table.setCurrentCell(row, 0)
            dialog.table.scrollToItem(dialog.table.item(row, 0))

        self.source_button(dialog)
        dialog.table.currentCellChanged.connect(select_row)
        dialog.plot.point_clicked.connect(select_marker)
        export.clicked.connect(export_current)
        workbench.clicked.connect(show_workbench)
        measures.clicked.connect(plot_measurements)
        group.currentIndexChanged.connect(lambda: update())
        units.currentIndexChanged.connect(lambda: update(keep_selection=True))
        update()
        self.show(dialog)

    def export_irc_gjf(self, parent, frame, source_job, number, coord, line, endpoint):
        title = Message("导出 IRC 验证输入", "Export IRC Verification Input")
        description = f"IRC point {number}, RxCoord {coord:.9g}, summary line {line}, geometry line {frame['line']}"
        optimize = Message("端点优化与频率", "Endpoint optimization and frequencies") if endpoint else None
        self.export_geometry_gjf(parent, frame, source_job, title, description, f"IRC-{number}", optimize)

    def export_geometry_gjf(self, parent, frame, source_job, title, description, suffix, optimize):
        dialog = QDialog(parent)
        bind_text(dialog, "setWindowTitle", title)
        dialog.resize(760, 500)
        form = QFormLayout(dialog)
        route = QLineEdit(read.gaussian_verification_route(source_job.route))
        memory = QLineEdit(source_job.memory)
        processors = QLineEdit(source_job.processors)
        charge_spin = source_job.charge_spin
        charge = QLineEdit(str(charge_spin[0]) if charge_spin else "")
        mult = QLineEdit(str(charge_spin[1]) if charge_spin else "")
        cards = QPlainTextEdit()
        cards.setMinimumHeight(170)
        status = label("")
        atom_labels = [(atom[0], self.symbols.get(atom[0], "")) for atom in frame["atoms"]]
        log_path = Path(self.source)
        log_cards, complete = read.gaussian_cards_from_log(self.lines, source_job, frame["atoms"])

        def import_cards(path):
            try:
                extra = read.gaussian_original_cards(path.read_text(encoding="utf-8-sig", errors="replace"),
                                                      source_job, atom_labels)
            except OSError:
                return None
            return extra if extra is not None and extra.isascii() else None

        def set_original_cards(path, extra):
            cards.setPlainText(extra)
            bind_text(status, "setText", Message("附加输入来自 %s。请核对其中引用的外部文件。",
                                                "Additional input from %s. Check any external file references.")
                      % path.name)

        cards.setPlainText(log_cards)
        if log_cards and complete:
            bind_text(status, "setText", Message("附加输入按日志打印精度恢复。若有原始输入，优先使用原始段。",
                                                "Additional input was recovered at log precision. Prefer the original cards when available."))
        elif not complete:
            bind_text(status, "setText", Message("日志中的附加输入不完整。请导入原始 GJF / COM 或补齐输入段。",
                                                "Additional input is incomplete. Import the original GJF / COM or complete the cards."))
        original = None
        requires_cards = any(read.gaussian_card_requirements(route.text()))
        if log_path.is_absolute():
            # Only try the log basename and the log's checkpoint basename in the same directory.
            stems = [log_path.stem]
            checkpoint = Path(source_job.checkpoint.replace("\\", "/")).stem
            if checkpoint and checkpoint not in stems:
                stems.append(checkpoint)
            for stem in stems:
                candidates = [(path, extra) for suffix in (".gjf", ".com")
                              if (path := log_path.with_name(stem + suffix)).is_file()
                              and (extra := import_cards(path)) is not None and (extra or not requires_cards)]
                if candidates and len({extra for _, extra in candidates}) == 1:
                    original, extra = candidates[0]
                    set_original_cards(original, extra)
                    break

        def choose_original():
            nonlocal original
            path = self.choose_file(dialog, Message("导入原始 Gaussian 输入", "Import Original Gaussian Input"),
                                    Message("Gaussian 输入 (*.gjf *.com)", "Gaussian Input (*.gjf *.com)"))
            if path is None:
                return
            extra = import_cards(path)
            if extra is None or (requires_cards and not extra):
                QMessageBox.warning(dialog, dialog.windowTitle(), display(Message(
                    "找不到与日志的计算设置、电荷和原子顺序相匹配的输入段。请核对文件，或手动粘贴附加输入。",
                    "No section matches the log settings, charge and atom order. Check the file or paste the cards.")))
                return
            original = path
            set_original_cards(path, extra)

        job = QComboBox()
        add_item(job, Message("单点能", "Single-point energy"), "")
        if optimize:
            add_item(job, optimize, "Opt Freq")
        form.addRow(label(Message("验证任务", "Verification job")), job)
        form.addRow(label(Message("方法、基组与计算设置", "Method, basis and settings")), route)
        form.addRow(label(Message("内存", "Memory")), memory)
        form.addRow(label(Message("共享核数", "Shared processors")), processors)
        form.addRow(label(Message("总电荷", "Total charge")), charge)
        form.addRow(label(Message("自旋多重度", "Spin multiplicity")), mult)
        form.addRow(label(Message("基组、ECP 或其他附加输入", "Basis, ECP or other input cards")), cards)
        import_button = text_widget(QPushButton, Message("导入原始 GJF / COM…", "Import Original GJF / COM…"))
        import_button.clicked.connect(choose_original)
        form.addRow(import_button, status)
        buttons = QDialogButtonBox(QDialogButtonBox.StandardButton.Save | QDialogButtonBox.StandardButton.Cancel)
        form.addRow(buttons)
        buttons.rejected.connect(dialog.reject)

        def save():
            settings = " ".join(read.gaussian_route_tokens(route.text()))
            extra = cards.toPlainText().strip()
            try:
                total_charge, multiplicity = int(charge.text()), int(mult.text())
                if not settings or multiplicity < 1 or "--link1--" in (settings + extra).lower():
                    raise ValueError(Message("请输入方法、基组与有效的电荷和多重度。",
                                             "Enter the method, basis and valid charge and multiplicity."))
                resources = []
                mem, cores = memory.text().strip(), processors.text().strip()
                if (mem and not read.GAUSSIAN_MEMORY.fullmatch(mem)) or (
                        cores and (not cores.isascii() or not cores.isdecimal() or int(cores) < 1)):
                    raise ValueError(Message("内存格式如 24GB，核数应为正整数。",
                                             "Use a memory value such as 24GB and a positive processor count."))
                if mem:
                    resources.append(f"%mem={mem}")
                if cores:
                    resources.append(f"%nprocshared={cores}")
                basis_required, ecp_required, extra_required = read.gaussian_card_requirements(settings)
                uses_include = any(line.lstrip().startswith("@") for line in extra.splitlines())
                basis_end = extra.rfind("****")
                missing_basis = basis_required and basis_end < 0 and not uses_include
                missing_ecp = ecp_required and (not extra or (basis_required and basis_end >= 0
                                                             and not extra[basis_end + 4:].strip()))
                unchanged_partial = original is None and not complete and extra == log_cards
                if missing_basis or missing_ecp or ((basis_required or ecp_required or extra_required)
                                                    and unchanged_partial) or (extra_required and not extra):
                    raise ValueError(Message("请补齐所选计算设置需要的基组、ECP 或其他附加输入。",
                                             "Provide the basis, ECP or other cards required by the selected settings."))
                atoms = frame["atoms"]
                if any(z not in self.symbols or not 1 <= z <= 118 for z, *_ in atoms):
                    raise ValueError(Message("此路径点含有无法自动导出的中心，请从原输入核对。",
                                             "This geometry contains centers that require the original input."))
                coordinates = [" ".join([self.symbols[z], *coordinate_fields(xyz)]) for z, *xyz in atoms]
                route_line = " ".join(part for part in (settings, job.currentData()) if part)
                content = "\n".join([*resources, f"#p {route_line}"]) + (
                           "\n\n"
                           f"{description}\n\n"
                           f"{total_charge} {multiplicity}\n" + "\n".join(coordinates) + "\n\n")
                if extra:
                    content += extra + "\n\n"
                encoded = content.encode("ascii")
            except (ValueError, UnicodeEncodeError) as exc:
                QMessageBox.warning(dialog, dialog.windowTitle(), error_text(exc))
                return
            name = Path(self.source).stem + f"-{suffix}.gjf"
            destination, _ = QFileDialog.getSaveFileName(
                dialog, dialog.windowTitle(), name, display(Message("Gaussian 输入 (*.gjf)", "Gaussian Input (*.gjf)")))
            if not destination:
                return
            path = Path(destination)
            if path.suffix.lower() != ".gjf":
                path = path.with_name(path.name + ".gjf")
                if path.exists() and QMessageBox.question(
                    dialog, dialog.windowTitle(),
                    display(Message("目标文件已存在，是否覆盖？", "Replace the existing destination file?")),
                    defaultButton=QMessageBox.StandardButton.No) != QMessageBox.StandardButton.Yes:
                    return
            try:
                path.write_bytes(encoded)
            except OSError as exc:
                QMessageBox.warning(dialog, dialog.windowTitle(), str(exc))
                return
            dialog.accept()

        buttons.accepted.connect(save)
        dialog.exec()

    def show_abstract(self):
        """Show the compact SCF/dipole/force/convergence summary from a job log."""
        data = self.main.data or {}
        if self.main.data_revision != self.main.editor.plain_revision():
            try:
                data = self.parse_content("\n".join(self.lines), self.source)
            except Exception as exc:
                self.message(Message("任务摘要", "Job Abstract"),
                             Message("无法解析当前文本：%s", "Could not parse the current text: %s") % exc)
                return
        abstract = data.get("abstract") or {}
        rows = []

        def add(name, value, unit="", status="", line=None):
            rows.append([name, value, unit, status, line if isinstance(line, int) else "—"])

        scf = abstract.get("scf")
        if scf:
            add(Message("SCF 能量 E(%s)", "SCF energy E(%s)") % (scf.get("method") or "—"),
                "%.10f" % scf["energy"], "A.U.",
                Message("after %s cycles", "after %s cycles") %
                (scf.get("cycles") if scf.get("cycles") is not None else "—"), scf.get("line"))

        dipole = abstract.get("dipole") or data.get("dipole")
        if dipole:
            for suffix, key in (("X", "x"), ("Y", "y"), ("Z", "z"),
                                (Message("Tot", "Tot"), "tot")):
                value = dipole.get(key)
                if value is None:
                    continue
                add(Message("偶极矩 %s" % suffix, "Dipole %s" % suffix),
                    "%.6f" % value, "Debye",
                    "%.6f a.u." % (value / DEBYE_PER_AU), dipole.get("line"))

        for title, key in ((Message("Cartesian Forces", "Cartesian Forces"), "cartesian"),
                           (Message("Internal Forces", "Internal Forces"), "internal")):
            force = abstract.get(key)
            if not force:
                continue
            add(Message("%s · Max" % title, "%s · Max" % title),
                "%.9g" % force["max"], "Eh/bohr", "", force.get("line"))
            add(Message("%s · RMS" % title, "%s · RMS" % title),
                "%.9g" % force["rms"], "Eh/bohr", "", force.get("line"))

        for row in abstract.get("convergence") or []:
            add(row["item"], "%.6f" % row["value"], "%.6f" % row["threshold"],
                "YES" if row["converged"] else "NO", row.get("line"))

        predicted = abstract.get("predicted")
        if predicted:
            add(Message("Predicted change in Energy", "Predicted change in Energy"),
                "%.9g" % predicted["value"], "Eh", "", predicted.get("line"))

        if not rows:
            add(Message("没有解析到摘要数据", "No abstract data found"), "—", "", "", None)

        details = [self.source]
        if data.get("method"):
            details.append(Message("方法: %s", "Method: %s") % data["method"])
        details.append(Message("电荷 / 多重度: %s / %s", "Charge / multiplicity: %s / %s") %
                       (data.get("charge", "—"), data.get("mult", "—")))
        details.append(display(Message(
            "数值取日志中最后一次完整记录；双击表格行或点“定位原文”可跳到源文件。",
            "Values are taken from the last complete record in the log. Double-click a row or "
            "choose Locate Source to jump to the original line.")))

        dialog = ResultDialog(self.main, Message("任务摘要", "Job Abstract"))
        self.position_geometry_dialog(dialog)
        dialog.set_table([Message("项目", "Item"), Message("数值", "Value"),
                          Message("阈值 / 单位", "Threshold / Unit"),
                          Message("状态", "Status"), Message("原文行", "Line")],
                         rows, Message("\n").join(details))
        dialog.table.setColumnWidth(0, 300)
        dialog.table.setColumnWidth(1, 170)
        dialog.table.setColumnWidth(2, 150)
        dialog.table.setColumnWidth(3, 150)
        color_status_column(dialog.table, 3)
        dialog.close_btn.setProperty("primary", True)
        dialog.close_btn.style().unpolish(dialog.close_btn)
        dialog.close_btn.style().polish(dialog.close_btn)
        self.source_button(dialog)
        self.show(dialog)
        return dialog

    def show_optimization(self):
        rows = read.optimization(self.lines)
        if not rows:
            self.main.open_convergence()
            return
        dialog = ResultDialog(self.main, Message("结构优化收敛"))
        self.position_geometry_dialog(dialog)
        link = FramePlotLink(self, dialog)
        item = QComboBox()
        item.addItems(list(dict.fromkeys(row[1] for row in rows)))
        dialog.options.addWidget(item)
        dialog.add_button(Message("能量收敛窗口…"), self.main.open_convergence)

        def update():
            selected = [row for row in rows if row[1] == item.currentText()]
            unit = "Eh/bohr" if "Force" in item.currentText() else "bohr"
            dialog.set_table([Message("步"), Message("指标"), Message("值 / ") + unit, Message("阈值 / ") + unit, Message("收敛"), Message("原文行")],
                             selected, self.source + Message("\n收敛判定取自输出中的 YES / NO。"))
            color_status_column(dialog.table, 4)
            dialog.set_curve(item.currentText(), Message("打印的优化步"), Message("数值 / ") + unit,
                             [(step, value) for step, _, value, _, _, _ in selected], integer_x=True)
            mapped = read.geometry_by_log_ranges(self.lines, self.frames_for_current_log(),
                                                 [(line, line) for *_, line in selected])
            link.update(mapped, list(range(len(selected))))

        self.source_button(dialog)
        item.currentIndexChanged.connect(update)
        update()
        self.show(dialog)

    def frame_plot(self, title, frames, description):
        if not frames:
            self.message(title, Message("当前没有可查看的结构帧。"))
            return
        indices = tuple(self.main.view.selected)
        dialog = ResultDialog(self.main, title)
        dialog.configure_plot_dialog()
        link = FramePlotLink(self, dialog)
        self.position_geometry_dialog(dialog)
        item = QComboBox()
        add_item(item, Message("记录能量", "Recorded Energy"), None)
        if 2 <= len(indices) <= 4 and title == "轨迹":
            names = {2: Message("距离 / Å"), 3: Message("键角 / °"), 4: Message("二面角 / °")}
            add_item(item, Message("%s · %s") % (names[len(indices)], "–".join(str(i + 1) for i in indices)),
                         len(indices) - 2)
        dialog.options.addWidget(item)
        item.setVisible(item.count() > 1)
        units = dialog.add_energy_units()
        units.setFixedWidth(180)
        dialog.options.addStretch(1)
        reference = next((frame["energy"] for _, frame in reversed(frames)
                          if frame.get("energy") is not None), None)

        def update(keep_selection=False):
            selected_row = dialog.table.currentRow() if keep_selection else -1
            is_energy = item.currentData() is None
            unit = units.currentData()
            units.setEnabled(is_energy and reference is not None)
            ylabel = ce.energy_label(unit) if is_energy else combo_text(item)
            details = self.source + "\n" + description
            if is_energy:
                details += ce.energy_reference_note(unit, reference)
            points = []
            for i, frame in frames:
                if is_energy:
                    value = ce.energy_value(frame.get("energy"), unit, reference or 0.0)
                else:
                    atoms = frame["atoms"]
                    first = frames[0][1]["atoms"]
                    value = None
                    if all(k < len(atoms) and k < len(first) and atoms[k][0] == first[k][0]
                           for k in indices):
                        value = self.geometry[item.currentData()](*(atoms[k] for k in indices))
                points.append((i + 1, frame["label"], value))
            dialog.set_table([Message("步", "Step"), Message("结构"), ylabel], points, details)
            header = dialog.table.horizontalHeader()
            header.setSectionResizeMode(0, QHeaderView.ResizeMode.Fixed)
            header.resizeSection(0, 58)
            header.setSectionResizeMode(1, QHeaderView.ResizeMode.Fixed)
            header.resizeSection(1, 110)
            header.setSectionResizeMode(2, QHeaderView.ResizeMode.Stretch)
            center = Qt.AlignmentFlag.AlignHCenter | Qt.AlignmentFlag.AlignVCenter
            left = Qt.AlignmentFlag.AlignLeft | Qt.AlignmentFlag.AlignVCenter
            right = Qt.AlignmentFlag.AlignRight | Qt.AlignmentFlag.AlignVCenter
            for column, alignment in enumerate((center, left, right)):
                header_item = dialog.table.horizontalHeaderItem(column)
                if header_item is not None:
                    header_item.setTextAlignment(alignment)
            for row in range(dialog.table.rowCount()):
                dialog.table.item(row, 0).setTextAlignment(center)
                dialog.table.item(row, 1).setTextAlignment(left)
                dialog.table.item(row, 2).setTextAlignment(right)
            plotted = [row for row, (_, _, value) in enumerate(points) if value is not None]
            dialog.set_curve(title, Message("步号", "Step number"), ylabel,
                             [(points[row][0], points[row][2]) for row in plotted],
                             include_zero=not is_energy or unit != "original", integer_x=True)
            link.update([i for i, _ in frames], plotted, selected_row)

        if title == "轨迹":
            play_btn = dialog.add_button(Message("播放 / 暂停"), self.main.toggle_play)
            play_btn.setFixedWidth(132)
        item.currentIndexChanged.connect(lambda: update())
        units.currentIndexChanged.connect(lambda: update(keep_selection=True))
        update()
        self.show(dialog)

    def show_trajectory(self):
        tables = read.trajectory(self.lines)
        if not tables:
            self.frame_plot(Message("轨迹"), list(enumerate(self.main.view.frames)), Message(
                "浏览结构步。先在三维视窗选中 2 至 4 个原子，可绘制对应几何量。",
                "Browse structure steps. Select 2–4 atoms in the 3D viewport to plot their geometry."))
            return
        dialog = ResultDialog(self.main, Message("轨迹"))
        self.position_geometry_dialog(dialog)
        link = FramePlotLink(self, dialog)
        groups, metric = QComboBox(), QComboBox()
        add_items(groups, [Message("时间轨迹 · 第 %d 行") % line for line, _, _ in tables])
        dialog.options.addWidget(groups)
        dialog.options.addWidget(metric)

        def update():
            group = groups.currentIndex()
            line, headers, rows = tables[group]
            dialog.set_table(headers + [Message("原文行")], rows, Message("%s · 第 %d 行") % (self.source, line))
            index = metric.currentIndex() + 1
            dialog.set_curve(Message("轨迹"), headers[0], headers[index], [(row[0], row[index]) for row in rows])
            potential = next((i for i, header in enumerate(headers) if re.search(
                r"(?:potential|pot\.?)\b.* / (?:eh|hartrees?|a\.?u\.?)$", header, re.I)), None)
            mapped = [None] * len(rows)
            if potential is not None:
                start = read.gaussian_irc_job(self.lines, line).start + 1
                if group:
                    start = max(start, tables[group - 1][2][-1][-1] + 1)
                mapped = read.matching_energy_frames(self.lines, self.frames_for_current_log(), start, line,
                                                     [row[potential] for row in rows])
            link.update(mapped, list(range(len(rows))))

        def change_group():
            metric.blockSignals(True)
            metric.clear()
            metric.addItems(tables[groups.currentIndex()][1][1:])
            metric.blockSignals(False)
            update()

        self.source_button(dialog)
        dialog.add_button(Message("浏览结构帧"), lambda: self.frame_plot(
            Message("轨迹"), list(enumerate(self.main.view.frames)),
            Message("横轴为步号。", "The x axis shows the step number.")))
        groups.currentIndexChanged.connect(change_group)
        metric.currentIndexChanged.connect(update)
        change_group()
        self.show(dialog)

    def show_energy(self):
        self.frame_plot(Message("能量图"), list(enumerate(self.main.view.frames)),
                        Message("各结构步记录能量。点击圆点或表格行可定位对应结构。",
                                "Recorded energy by structure step. Click a marker or row to locate its geometry."))

    def show_group(self):
        dialog = ResultDialog(self.main, Message("分子组表"))
        if self.main.path and self.main.data:
            self.group_datasets[self.main.path] = self.main.data
        targets = []

        def update():
            rows = []
            targets.clear()
            datasets = list(self.group_datasets.items())
            if self.main.path is None and self.main.data:
                datasets.insert(0, (None, self.main.data))
            for n, (path, data) in enumerate(datasets, 1):
                for index, frame in enumerate(data.get("frames", [])):
                    rows.append((n, Path(path or data["name"]).name, data["type"], index + 1,
                                 len(frame["atoms"]), frame.get("energy"), frame["label"]))
                    targets.append((path, index, data is self.main.data))
            dialog.set_table([Message("组"), Message("文件"), Message("类型"), Message("帧"), Message("原子数"), Message("记录能量 / Eh"), Message("结构")],
                             rows, Message("汇总当前结构帧或多个结果文件。双击可打开对应结构。"))

        def add():
            paths, _ = QFileDialog.getOpenFileNames(
                dialog, display(Message("添加分子或日志")), str(Path(self.source).parent),
                display(Message(
                    "结构和计算结果 (*.log *.out *.xyz *.fchk *.mol2 *.sdf);;所有文件 (*.*)",
                    "Calculation output and structures (*.log *.out *.xyz *.fchk *.mol2 *.sdf);;All Files (*.*)")))
            failed = []
            for path in paths:
                if path in self.group_datasets:
                    continue
                try:
                    source = Path(path).read_text(encoding="utf-8", errors="replace")
                    data = self.parse_content(source, path)
                except (OSError, ValueError):
                    failed.append(Path(path).name)
                    continue
                if not data.get("frames"):
                    failed.append(Path(path).name)
                    continue
                self.group_datasets[path] = data
            update()
            if failed:
                QMessageBox.warning(dialog, display(Message("部分文件未读取")), display(Message("\n").join(failed)))

        def open_frame(row, col):
            path, index, current = targets[row]
            if current:
                self.main.jump_frame(index)
            elif path:
                def locate():
                    self.main.jump_frame(index)
                    self.show_group()
                self.main.open_in_background(path, on_ready=locate)

        def keep_current():
            self.group_datasets.clear()
            if self.main.path and self.main.data:
                self.group_datasets[self.main.path] = self.main.data
            update()

        dialog.add_button(Message("添加文件…"), add)
        dialog.add_button(Message("仅保留当前文件"), keep_current)
        dialog.table.cellDoubleClicked.connect(open_frame)
        update()
        self.show(dialog)

    def ampac_file(self):
        path = self.choose_file(self.main, Message("打开 AMPAC 输出"),
                                Message("AMPAC (*.out *.log);;所有文件 (*.*)",
                                        "AMPAC (*.out *.log);;All Files (*.*)"))
        if path:
            self.main.open_in_background(str(path), result_type="AMPAC", on_ready=self.show_ampac)

    def show_ampac(self):
        rows = read.ampac_summary(self.lines)
        dialog = ResultDialog(self.main, Message("AMPAC 输出"))
        dialog.set_table([Message("报告量（保留原单位）"), Message("原文行")], rows,
                         self.source + Message("\n可读取已有的 AMPAC 输出或归档。"))
        dialog.add_button(Message("打开 AMPAC 输出…"), self.ampac_file)
        self.source_button(dialog)
        self.show(dialog)

    def stream(self):
        path = self.main.path
        if not path or Path(path).suffix.lower() not in (".log", ".out"):
            path = self.choose_file(self.main, Message("选择输出文件"),
                                    Message("输出文件 (*.log *.out);;所有文件 (*.*)",
                                            "Output files (*.log *.out);;All Files (*.*)"))
        if path:
            LogStreamDialog(self.main, path).show()
