"""Modeless result panel for ligand recognition in the molecular viewport."""

from PySide6.QtCore import Qt, QSignalBlocker
from PySide6.QtGui import QColor, QIcon, QPainter, QPixmap
from PySide6.QtWidgets import (
    QAbstractItemView, QDialog, QHBoxLayout, QHeaderView, QLabel, QPushButton,
    QTableWidget, QTableWidgetItem, QVBoxLayout,
)

from chemview_i18n import Message, bind_text, display
from chemview_ligand_recognition import (
    CONFIDENCE_FORMULA, CONFIDENCE_NONE, CONFIDENCE_TOPOLOGY,
)

CONFIDENCE_TEXT = {
    CONFIDENCE_TOPOLOGY: Message("拓扑匹配", "Topology match"),
    CONFIDENCE_FORMULA: Message("分子式候选", "Formula candidate"),
    CONFIDENCE_NONE: Message("未收录片段", "Unknown fragment"),
}

_MARK_COLUMN, _NAME_COLUMN, _SMILES_COLUMN = 0, 1, 6

# Bigger, tinted check boxes and a calm row selection; no focus rectangle.
TABLE_QSS = """
QTableView { selection-background-color: #e5f2f5; selection-color: #16232e; }
QTableView::item { padding: 0 6px; }
QTableView::item:focus { outline: 0px; }
QTableView::indicator {
    width: 16px; height: 16px; border: 1px solid #aab6c6;
    border-radius: 4px; background: #ffffff;
}
QTableView::indicator:hover { border-color: #12a0b3; }
QTableView::indicator:checked { border: 1px solid #0e7c8b; background: #12a0b3; }
"""


def _colour_dot(color):
    """Small round swatch matching that ligand's outline in the viewport."""
    pixmap = QPixmap(16, 16)
    pixmap.fill(Qt.GlobalColor.transparent)
    painter = QPainter(pixmap)
    painter.setRenderHint(QPainter.RenderHint.Antialiasing, True)
    painter.setBrush(QColor(color))
    painter.setPen(QColor(color).darker(160))
    painter.drawEllipse(3, 3, 10, 10)
    painter.end()
    return QIcon(pixmap)


class LigandRecognitionDialog(QDialog):
    """List recognised fragments and choose which ones are marked.

    Column 0 is a check box controlling whether that fragment's outline and
    name label are drawn.  Clicking any other column selects the fragment's
    atoms in the structure viewport.  ``on_visibility`` receives the set of
    ``hit.indices`` tuples that should stay marked.  ``colors`` mirrors the
    viewport's outline palette so rows can be matched to the structure.
    """

    def __init__(self, parent, hits, on_select, on_clear, on_refresh,
                 on_visibility=None, colors=None, on_replace=None):
        super().__init__(parent)
        bind_text(self, "setWindowTitle", Message("配体识别结果", "Ligand Recognition"))
        self.setWindowFlags(self.windowFlags()
                            | Qt.WindowMinimizeButtonHint
                            | Qt.WindowMaximizeButtonHint)
        self.resize(940, 385)
        self.setMinimumSize(680, 300)
        self.on_select = on_select
        self.on_replace = on_replace
        self.on_visibility = on_visibility
        self.colors = tuple(colors or ())
        self.hits = []
        layout = QVBoxLayout(self)
        layout.setContentsMargins(14, 12, 14, 12)
        layout.setSpacing(9)

        heading = QHBoxLayout()
        self.summary = QLabel()
        self.summary.setWordWrap(True)
        heading.addWidget(self.summary, 1)
        self.counter = QLabel()
        self.counter.setAlignment(Qt.AlignmentFlag.AlignCenter)
        heading.addWidget(self.counter)
        layout.addLayout(heading)

        self.table = QTableWidget(0, 7)
        self.table.setStyleSheet(TABLE_QSS)
        self.table.setEditTriggers(QAbstractItemView.EditTrigger.NoEditTriggers)
        self.table.setSelectionBehavior(QAbstractItemView.SelectionBehavior.SelectRows)
        self.table.setSelectionMode(QAbstractItemView.SelectionMode.SingleSelection)
        self.table.setAlternatingRowColors(True)
        self.table.setWordWrap(False)
        self.table.setTextElideMode(Qt.TextElideMode.ElideRight)
        self.table.verticalHeader().setVisible(False)
        self.table.verticalHeader().setDefaultSectionSize(30)
        self.table.setFocusPolicy(Qt.FocusPolicy.NoFocus)
        for column, title in enumerate((
            Message("标注", "Mark"), Message("识别名称", "Ligand"),
            Message("分子式", "Formula"), Message("重原子", "Heavy"),
            Message("供体原子", "Donor"), Message("匹配依据", "Basis"),
            Message("来源 / SMILES", "Source / SMILES"),
        )):
            self.table.setHorizontalHeaderItem(column, QTableWidgetItem(display(title)))
        header = self.table.horizontalHeader()
        header.setSectionResizeMode(QHeaderView.ResizeMode.ResizeToContents)
        header.setSectionResizeMode(_MARK_COLUMN, QHeaderView.ResizeMode.Fixed)
        header.resizeSection(_MARK_COLUMN, 62)
        header.setSectionResizeMode(_SMILES_COLUMN, QHeaderView.ResizeMode.Stretch)
        self.table.cellClicked.connect(self._cell_clicked)
        self.table.cellDoubleClicked.connect(self._double_click)
        self.table.itemChanged.connect(self._item_changed)
        layout.addWidget(self.table, 1)

        buttons = QHBoxLayout()
        refresh = bind_text(QPushButton(), "setText", Message("重新识别", "Recognise Again"))
        bind_text(refresh, "setToolTip", Message("重新识别当前帧，尽量保留已勾选的配体",
                                                 "Recognise the current frame again, keeping ticked ligands"))
        refresh.clicked.connect(on_refresh)
        buttons.addWidget(refresh)
        buttons.addSpacing(10)
        all_on = bind_text(QPushButton(), "setText", Message("全部标注", "Mark All"))
        all_on.clicked.connect(lambda: self.set_all(True))
        buttons.addWidget(all_on)
        all_off = bind_text(QPushButton(), "setText", Message("全部取消", "Mark None"))
        all_off.clicked.connect(lambda: self.set_all(False))
        buttons.addWidget(all_off)
        buttons.addStretch(1)
        self.unfocus = bind_text(QPushButton(), "setText", Message("恢复全貌", "Show All Atoms"))
        self.unfocus.clicked.connect(lambda: self.on_select(()))
        buttons.addWidget(self.unfocus)
        self.replace_btn = bind_text(QPushButton(), "setText", Message("替换配体…", "Replace Ligand…"))
        self.replace_btn.setProperty("primary", True)
        self.replace_btn.clicked.connect(self.replace_current)
        buttons.addWidget(self.replace_btn)
        clear = bind_text(QPushButton(), "setText", Message("清除标注", "Clear Marks"))
        clear.clicked.connect(on_clear)
        buttons.addWidget(clear)
        close = bind_text(QPushButton(), "setText", Message("关闭", "Close"))
        close.clicked.connect(self.close)
        buttons.addWidget(close)
        layout.addLayout(buttons)
        self.update_hits(hits)

    def _summary_text(self, marked):
        named = sum(1 for h in self.hits if h.confidence != CONFIDENCE_NONE)
        return display(
            Message("共 %d 个片段，%d 个匹配，%d 个已标注。单击聚焦配体，双击替换。首列控制标注。",
                    "%d fragments, %d matches, %d marked. Click to focus, double-click to replace. Tick to mark.")
            % (len(self.hits), named, marked))

    def _update_counter(self, marked):
        self.counter.setText(display(Message("%d / %d 已标注", "%d / %d marked")
                                     % (marked, len(self.hits))))
        active = marked > 0
        self.counter.setStyleSheet(
            "QLabel{padding:3px 11px;border-radius:11px;font-weight:600;"
            "background:%s;color:%s}" % ("#e3f2f5" if active else "#eef1f4",
                                         "#0b6b78" if active else "#6b7787"))

    def update_hits(self, hits, enabled=None):
        """Reload rows; ``enabled`` is a set of hit.indices or None for all."""
        self.hits = list(hits)
        self.focus_hit(None)
        marked = sum(1 for h in self.hits if enabled is None or h.indices in enabled)
        self.summary.setText(self._summary_text(marked))
        self._update_counter(marked)
        with QSignalBlocker(self.table):
            self.table.setRowCount(len(self.hits))
            for row, hit in enumerate(self.hits):
                checked = enabled is None or hit.indices in enabled
                check = QTableWidgetItem("")
                check.setFlags(Qt.ItemFlag.ItemIsEnabled
                               | Qt.ItemFlag.ItemIsSelectable
                               | Qt.ItemFlag.ItemIsUserCheckable)
                check.setTextAlignment(Qt.AlignmentFlag.AlignCenter)
                check.setCheckState(Qt.CheckState.Checked if checked
                                    else Qt.CheckState.Unchecked)
                check.setToolTip(display(Message("标注此配体", "Mark this ligand")))
                self.table.setItem(row, _MARK_COLUMN, check)
                donors = ", ".join(str(i + 1) for i in hit.donors) or "—"
                values = (hit.label, hit.formula, str(len(hit.heavy_indices)),
                          donors, display(CONFIDENCE_TEXT[hit.confidence]),
                          (hit.source + " · " if hit.source else "") + hit.detail)
                for column, value in enumerate(values, 1):
                    item = QTableWidgetItem(value)
                    if column == _NAME_COLUMN and self.colors:
                        item.setIcon(_colour_dot(self.colors[row % len(self.colors)]))
                    if column in (3, 4, 5):
                        item.setTextAlignment(Qt.AlignmentFlag.AlignCenter)
                    if column == _SMILES_COLUMN:
                        item.setToolTip(value)
                    self.table.setItem(row, column, item)

    def checked_keys(self):
        return {self.hits[row].indices for row in range(len(self.hits))
                if self.table.item(row, 0) is not None
                and self.table.item(row, 0).checkState() == Qt.CheckState.Checked}

    def set_all(self, checked):
        state = Qt.CheckState.Checked if checked else Qt.CheckState.Unchecked
        with QSignalBlocker(self.table):
            for row in range(len(self.hits)):
                item = self.table.item(row, _MARK_COLUMN)
                if item is not None:
                    item.setCheckState(state)
        self._emit_visibility()

    def _emit_visibility(self):
        keys = self.checked_keys()
        marked = len(keys)
        self.summary.setText(self._summary_text(marked))
        self._update_counter(marked)
        if self.on_visibility:
            self.on_visibility(keys)

    def _item_changed(self, item):
        if item.column() == _MARK_COLUMN:
            self._emit_visibility()

    def _cell_clicked(self, row, column):
        if not 0 <= row < len(self.hits):
            return
        if column == _MARK_COLUMN:
            # Qt toggles the check box itself; itemChanged carries the callback.
            self.focus_hit(self.focused)
            return
        self.focus_hit(self.hits[row])
        self.on_select(self.hits[row].indices)

    def focus_hit(self, hit):
        self.focused = hit
        self.unfocus.setEnabled(hit is not None)
        self.replace_btn.setEnabled(bool(hit and hit.metals and hit.donors and self.on_replace))
        self.replace_btn.setToolTip(display(
            Message("请先选中与金属连接的配体", "Select a metal-bound ligand first")
            if not self.replace_btn.isEnabled() else
            Message("选择新配体并预览配位方式", "Choose a ligand and preview coordination")))
        if hit is None:
            self.table.clearSelection()
        elif hit in self.hits:
            self.table.selectRow(self.hits.index(hit))

    def _double_click(self, row, column):
        if column != _MARK_COLUMN:
            self._cell_clicked(row, column)
            self.replace_current()

    def replace_current(self):
        if self.replace_btn.isEnabled():
            self.on_replace(self.focused)

    def ensure_view_visible(self):
        """Anchor over the result panel on first use, keeping the metal visible."""
        if self.isMaximized() or getattr(self, "_positioned", False):
            return
        self._positioned = True
        area = self.parentWidget().screen().availableGeometry()
        centre = self.parentWidget().view.mapToGlobal(self.parentWidget().view.rect().center())
        self.resize(min(self.width(), max(748, centre.x()-area.left()-210)), self.height())
        self.move(area.left()+8, max(area.top(), min(centre.y()-self.height()//2,
                                                       area.bottom()-self.height()-50)))
