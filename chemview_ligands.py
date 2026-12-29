"""Structure and import page of the rare-earth ligand library."""

from pathlib import Path
import sqlite3
import zlib

from PySide6.QtCore import QAbstractTableModel, QModelIndex, QSignalBlocker, QStandardPaths, QThread, Qt, QUrl, Signal
from PySide6.QtGui import QColor, QDesktopServices
from PySide6.QtWidgets import (
    QAbstractItemView, QCheckBox, QComboBox, QFileDialog, QGridLayout, QHBoxLayout, QLabel, QLineEdit,
    QInputDialog, QMenu, QMessageBox, QPushButton, QSplitter, QStackedWidget, QTableView, QVBoxLayout, QWidget,
)

from chemview_i18n import Message, add_item, bind_text, display, error_text, text_widget
from chemview_library_import import STRUCTURE_SUFFIXES, import_structures, read_personal
from chemview_theme import status_color


LIBRARY_FILE = "chemview_ligands.sqlite3"
TMQMG_LIBRARY_FILE = "tmQMg-L.sqlite3"
TMQMG_SOURCE = "tmqmg-l"
TMQMG_PREFIX = TMQMG_SOURCE + ":"
SC_SCREEN_DOI = "10.1021/jacsau.5c00242"
LIBRARY_TITLE = Message("稀土配体库 · 结构与导入", "Rare Earth Ligand Library · Structures and Import")
REVIEW = Message("需复核", "Review")
IN_RANGE = Message("范围内", "In Range")
SOURCES = {
    "bundled": Message("tmcinvdes·配体初筛库", "tmcinvdes·Ligand Screening"),
    TMQMG_SOURCE: "tmQMg-L",
    "complexbuild": "Complex Build", "ccdc": "CCDC", "file": Message("本地文件", "Local Files"),
}
IMPORT_TITLE = Message("批量导入配体库…", "Import into Library…")
IMPORT_FILTER = Message("结构与压缩包 (%s)", "Structures and ZIP Files (%s)") % " ".join(
    f"*{extension}" for extension in (*STRUCTURE_SUFFIXES, ".zip"))
ROW_ID = Qt.ItemDataRole.UserRole
ONLINE_RESOURCES = (
    ("Complex Build", "https://complexbuild.sparkle.pro.br/", Message(
        "在浏览器打开稀土配合物建模工具官网。配体库在 Complex Build 中提供。",
        "Open the rare-earth complex builder website. Its ligand library is available in Complex Build.")),
    ("CCDC Access Structures", "https://www.ccdc.cam.ac.uk/structures/", Message(
        "在浏览器按 CCDC 编号、CSD Refcode 或 DOI 等检索结构。",
        "Search for structures by CCDC number, CSD Refcode, DOI and more in your browser.")),
)


def open_catalog(path=None):
    path = Path(path) if path else Path(__file__).with_name(LIBRARY_FILE)
    db = sqlite3.connect(path.resolve().as_uri() + "?mode=ro&immutable=1", uri=True)
    db.row_factory = sqlite3.Row
    if db.execute("PRAGMA user_version").fetchone()[0] != 2:
        db.close()
        raise ValueError(Message("配体库版本无法识别。", "Unrecognized ligand database version."))
    return db


def personal_library_path():
    directory = QStandardPaths.writableLocation(QStandardPaths.StandardLocation.AppLocalDataLocation)
    if not directory:
        raise OSError(Message("无法访问应用数据目录。", "The application data folder is unavailable."))
    return Path(directory).resolve() / "personal-structures.sqlite3"


class LibraryImport(QThread):
    def __init__(self, parent, path, files, source, parse_structure):
        super().__init__(parent)
        self.path, self.files, self.source = path, files, source
        self.parse_structure = parse_structure
        self.results = None
        self.error = None

    def run(self):
        try:
            self.results = import_structures(self.path, self.files, self.source, self.parse_structure)
        except (OSError, sqlite3.Error) as exc:
            self.error = exc


class CatalogModel(QAbstractTableModel):
    """Keep source IDs separate and materialize only the visible table cells."""
    def __init__(self, table, headers):
        super().__init__(table)
        self.headers = headers
        self.rows = []

    def rowCount(self, parent=QModelIndex()):
        return 0 if parent.isValid() else len(self.rows)

    def columnCount(self, parent=QModelIndex()):
        return 0 if parent.isValid() else len(self.headers)

    def headerData(self, section, orientation, role):
        if role == Qt.ItemDataRole.DisplayRole and orientation == Qt.Orientation.Horizontal:
            return display(self.headers[section])
        return None

    def data(self, index, role=Qt.ItemDataRole.DisplayRole):
        if not index.isValid() or index.row() >= len(self.rows):
            return None
        row, col = self.rows[index.row()], index.column()
        if role == ROW_ID:
            return row["id"]
        if role == Qt.ItemDataRole.ForegroundRole and col == 3 and row["issue_count"]:
            return QColor(status_color(self.parent()))
        if role in (Qt.ItemDataRole.DisplayRole, Qt.ItemDataRole.ToolTipRole):
            audit = (Message("未复核", "Not Audited") if row["issue_count"] is None else
                     REVIEW if row["issue_count"] else IN_RANGE)
            return display((row["name"], row["donor"] or "—", row["formula"], audit,
                            SOURCES.get(row["source"], row["source"]))[col])
        return None

    def replace(self, rows):
        self.beginResetModel()
        self.rows = rows
        self.endResetModel()


class CatalogTable(QTableView):
    def resizeEvent(self, event):
        super().resizeEvent(event)
        # The selected record's full source is always visible in the details.
        self.setColumnHidden(4, self.width() < 542)


def catalog_table(headers):
    table = CatalogTable()
    table.setModel(CatalogModel(table, headers))
    table.setSelectionMode(QAbstractItemView.SelectionMode.ExtendedSelection)
    table.setSelectionBehavior(QAbstractItemView.SelectionBehavior.SelectRows)
    table.setEditTriggers(QAbstractItemView.EditTrigger.NoEditTriggers)
    table.setAlternatingRowColors(True)
    table.verticalHeader().hide()
    table.horizontalHeader().setStretchLastSection(True)
    return table


class LigandLibraryPanel(QWidget):
    structure_requested = Signal(object, object, str)
    exchange_requested = Signal(object, object)
    screen_requested = Signal()

    def __init__(self, parent, db, preview, parse_structure, personal_path=None):
        super().__init__(parent)
        self.db = db
        self.preview = preview
        self.parse_structure = parse_structure
        self.personal_path = personal_path
        self.tmqmg_path = personal_path.with_name(TMQMG_LIBRARY_FILE) if personal_path is not None else None
        self.import_worker = None
        self.record = None
        self.structure_text = ""
        self.structure_data = None
        self.bundled_records = db.execute("""
            SELECT id, id AS name, donor, formula, smiles, issue_count, 'bundled' AS source, ? AS reference
            FROM ligands ORDER BY id
        """, (SC_SCREEN_DOI,)).fetchall()
        self.records = []
        bind_text(self, "setWindowTitle", LIBRARY_TITLE)
        self.setObjectName("structureCatalog")
        layout = QVBoxLayout(self)
        layout.setContentsMargins(22,18,22,18)
        layout.setSpacing(12)
        title = QHBoxLayout()
        heading = text_widget(QLabel, Message("结构与导入","Structures and import"))
        heading.setObjectName("catalogTitle")
        title.addWidget(heading)
        title.addStretch()
        resources = text_widget(QPushButton,Message("在线资源","Online resources"))
        menu = QMenu(resources)
        for name, url, tip in ONLINE_RESOURCES:
            action = menu.addAction(name)
            bind_text(action,"setToolTip",tip)
            action.triggered.connect(lambda checked=False, link=url: self.open_resource(link))
        resources.setMenu(menu)
        title.addWidget(resources)
        self.import_btn = text_widget(QPushButton, IMPORT_TITLE)
        self.import_btn.setAutoDefault(False)
        self.import_btn.setEnabled(self.personal_path is not None)
        self.import_btn.clicked.connect(self.start_import)
        title.addWidget(self.import_btn)
        layout.addLayout(title)

        filters = QHBoxLayout()
        self.query = QLineEdit()
        self.query.setClearButtonEnabled(True)
        bind_text(self.query, "setPlaceholderText", Message(
            "搜索编号、文件名、分子式、SMILES 或 DOI", "Search ID, filename, formula, SMILES or DOI"))
        filters.addWidget(self.query, 1)
        self.source = QComboBox()
        add_item(self.source, Message("全部来源", "All Sources"), "")
        for key, name in SOURCES.items():
            if key == TMQMG_SOURCE and (self.tmqmg_path is None or not self.tmqmg_path.is_file()):
                continue
            add_item(self.source, name, key)
        filters.addWidget(self.source)
        self.donor = QComboBox()
        add_item(self.donor, Message("全部供体", "All donors"), "")
        for element in "NOPS":
            self.donor.addItem(element, element)
        filters.addWidget(self.donor)
        self.review_only = text_widget(QCheckBox, Message("仅需复核", "Needs review only"))
        bind_text(self.review_only, "setToolTip", Message(
            "仅显示几何筛查中有异常标记的配体。", "Show only ligands flagged by the geometry audit."))
        filters.addWidget(self.review_only)
        layout.addLayout(filters)

        splitter = QSplitter()
        self.ligands = catalog_table([Message("编号 / 文件", "ID / File"), Message("供体", "Donor"),
                                     Message("分子式", "Formula"), Message("键长检查", "Bond check"),
                                     Message("来源", "Source")])
        self.ligands.setWordWrap(False)
        for col, width in enumerate((145, 64, 96, 104)):
            self.ligands.setColumnWidth(col, width)
        self.ligands.verticalHeader().setDefaultSectionSize(40)
        self.ligands.horizontalHeader().setMinimumHeight(40)
        self.ligands.setShowGrid(False)
        splitter.addWidget(self.ligands)

        detail = QWidget()
        detail_layout = QVBoxLayout(detail)
        detail.setObjectName("catalogInfo")
        detail_layout.setContentsMargins(14, 14, 14, 14)
        detail_layout.setSpacing(7)
        self.preview_stack = QStackedWidget()
        self.preview_stack.setMinimumHeight(160)
        self.preview_empty = QLabel()
        self.preview_empty.setAlignment(Qt.AlignmentFlag.AlignCenter)
        self.preview_empty.setWordWrap(True)
        self.preview_stack.addWidget(self.preview_empty)
        self.preview_stack.addWidget(self.preview)
        bind_text(self.preview, "setToolTip", Message(
            "拖动旋转 · 滚轮缩放 · 双击复位", "Drag to rotate · Scroll to zoom · Double-click to reset"))
        detail_layout.addWidget(self.preview_stack, 1)

        heading = text_widget(QLabel, Message("配体参数", "Ligand Parameters"))
        heading.setProperty("role", "heading")
        detail_layout.addWidget(heading)
        parameters = QGridLayout()
        parameters.setHorizontalSpacing(12)
        parameters.setColumnStretch(1, 1)
        parameters.setColumnStretch(3, 1)
        self.parameters = {}
        self.parameter_labels = {}
        fields = (
            ("formula", Message("分子式", "Formula")), ("mass", Message("摩尔质量", "Molar Mass")),
            ("donor", Message("供体原子", "Donor Atom")), ("charge", Message("总电荷", "Total Charge")),
            ("atoms", Message("原子数", "Atoms")), ("rotors", Message("可旋转键数", "Rotatable Bonds")),
            ("source", Message("来源", "Source")), ("reference", Message("编号 / DOI", "Identifier / DOI")),
        )
        for index, (key, name) in enumerate(fields):
            row, column = divmod(index, 2)
            label = text_widget(QLabel, name)
            label.setProperty("role", "muted")
            self.parameter_labels[key] = label
            parameters.addWidget(label, row, 2 * column)
            value = QLabel()
            value.setTextFormat(Qt.TextFormat.PlainText)
            value.setWordWrap(True)
            value.setTextInteractionFlags(Qt.TextInteractionFlag.TextSelectableByMouse)
            parameters.addWidget(value, row, 2 * column + 1)
            self.parameters[key] = value
        self.smiles = QLineEdit()
        self.smiles.setReadOnly(True)
        bind_text(self.smiles, "setAccessibleName", "SMILES")
        smiles_label = QLabel("SMILES")
        smiles_label.setProperty("role", "muted")
        parameters.addWidget(smiles_label, 4, 0)
        parameters.addWidget(self.smiles, 4, 1, 1, 3)
        detail_layout.addLayout(parameters)
        splitter.addWidget(detail)
        splitter.setHandleWidth(12)
        splitter.setSizes([620, 552])
        layout.addWidget(splitter, 1)

        footer = QHBoxLayout()
        self.count = QLabel()
        footer.addWidget(self.count, 1)
        self.open_btn = text_widget(QPushButton, Message("在工作台打开", "Open in Workbench"))
        self.open_btn.setProperty("primary", True)
        self.open_btn.setAutoDefault(False)
        self.open_btn.clicked.connect(self.open_selected)
        self.exchange_btn=text_widget(QPushButton,Message("替换选中配体…","Replace selected ligand…"))
        self.exchange_btn.clicked.connect(lambda: self.exchange_requested.emit(self.record,self.structure_data))
        screen=text_widget(QPushButton,Message("批量替换初筛…","Screen replacements…"))
        screen.clicked.connect(lambda:self.screen_requested.emit())
        footer.addWidget(screen)
        footer.addWidget(self.exchange_btn)
        footer.addWidget(self.open_btn)
        layout.addLayout(footer)

        self.query.textChanged.connect(self.filter_rows)
        self.source.currentIndexChanged.connect(self.filter_rows)
        self.donor.currentIndexChanged.connect(self.filter_rows)
        self.review_only.toggled.connect(self.filter_rows)
        self.ligands.selectionModel().currentRowChanged.connect(self.show_ligand)
        self.ligands.doubleClicked.connect(self.open_selected)
        self.reload_records()
        self.filter_rows()

    def reload_records(self):
        personal = read_personal(self.personal_path, """
            SELECT id, name, filename, '' AS donor, formula, smiles, NULL AS issue_count, source, reference
            FROM structures ORDER BY name COLLATE NOCASE, id
        """)
        tmqmg = read_personal(self.tmqmg_path, """
            SELECT ? || id AS id, name, filename, '' AS donor, formula, smiles, NULL AS issue_count, source, reference
            FROM structures ORDER BY name COLLATE NOCASE, id
        """, (TMQMG_PREFIX,))
        self.records = [*self.bundled_records, *tmqmg, *personal]

    def filter_rows(self, *_, selection=None):
        smiles_query = self.query.text().strip()
        term = smiles_query.casefold()
        compact_formula = "".join(term.split())
        donor = self.donor.currentData()
        source = self.source.currentData()
        rows = [row for row in self.records if (not donor or row['donor'] == donor)
                and (not source or row['source'] == source)
                and (not self.review_only.isChecked() or row['issue_count'])
                and (not term or any(term in row[key].casefold() for key in ('name', 'reference'))
                     or compact_formula in "".join(row['formula'].casefold().split())
                     or ('filename' in row.keys() and term in row['filename'].casefold())
                     or smiles_query in row['smiles'])]
        previous = self.current_id() if selection is None else selection
        selected = next((i for i, row in enumerate(rows) if row['id'] == previous), 0)
        model = self.ligands.model()
        with QSignalBlocker(self.ligands.selectionModel()):
            model.replace(rows)
            if rows:
                index = model.index(selected, 0)
                self.ligands.setCurrentIndex(index)
                self.ligands.scrollTo(index)
        bind_text(self.count, "setText", Message("显示 %s / %s 个配体", "%s / %s ligands shown") %
                  (f"{len(rows):,}", f"{len(self.records):,}"))
        self.show_ligand()

    def current_id(self):
        return self.ligands.currentIndex().data(ROW_ID)

    def refresh_language(self):
        model = self.ligands.model()
        model.headerDataChanged.emit(Qt.Orientation.Horizontal, 0, model.columnCount()-1)
        self.ligands.viewport().update()

    def show_ligand(self, *_):
        ligand_id = self.current_id()
        entry_key = f"personal:{ligand_id}" if isinstance(ligand_id, int) else ligand_id
        if self.structure_data is not None and self.structure_data['ligand_id'] == entry_key:
            return
        self.record = None
        self.structure_text = ""
        self.structure_data = None
        self.exchange_btn.setEnabled(False)
        self.open_btn.setEnabled(False)
        if ligand_id is None:
            self.clear_preview(Message("无匹配配体", "No matching ligands"))
            return
        try:
            tmqmg = isinstance(ligand_id, str) and ligand_id.startswith(TMQMG_PREFIX)
            if tmqmg or isinstance(ligand_id, int):
                path = self.tmqmg_path if tmqmg else self.personal_path
                record_id = int(ligand_id.removeprefix(TMQMG_PREFIX)) if tmqmg else ligand_id
                matches = read_personal(path, """
                    SELECT *, '' AS donor, NULL AS issue_count, NULL AS rotatable_bonds FROM structures WHERE id = ?
                """, (record_id,))
                row = matches[0] if matches else None
            else:
                row = self.db.execute("""
                    SELECT *, 'bundled' AS source, id || '.mol' AS filename, ? AS reference,
                           1 AS declared_formula, mol_block AS text FROM ligands WHERE id = ?
                """, (SC_SCREEN_DOI, ligand_id)).fetchone()
            if row is None:
                raise ValueError(str(ligand_id))
            text = zlib.decompress(row['text']).decode()
            data = self.parse_structure(text, row['filename'])
        except (ValueError, sqlite3.Error, zlib.error) as exc:
            self.clear_preview(Message("无法读取配体结构。\n%s", "Could not load the ligand structure.\n%s") % error_text(exc))
            return
        data.update(ligand_id=entry_key, charge=row['charge'])
        self.record = row
        self.structure_text = text
        self.structure_data = data
        bind_text(self.parameter_labels['formula'], "setText", Message("分子式", "Formula") if row['declared_formula'] else
                  Message("坐标组成", "Coordinate Composition"))
        values = {
            "formula": row['formula'], "mass": f"{row['molecular_weight']:.3f} g/mol" if row['molecular_weight'] is not None else "—",
            "donor": f"{row['donor']}{row['donor_index']}" if row['donor'] else "—",
            "charge": str(row['charge']) if row['charge'] is not None else "—",
            "atoms": Message("%d（重原子 %d）", "%d (%d heavy)") % (row['atom_count'], row['heavy_atoms']),
            "rotors": str(row['rotatable_bonds']) if row['rotatable_bonds'] is not None else "—",
            "source": SOURCES[row['source']], "reference": row['reference'] or "—",
        }
        for name, value in values.items():
            bind_text(self.parameters[name], "setText", value)
        self.smiles.setText(row['smiles'])
        self.smiles.setCursorPosition(0)
        self.preview.set_data(data)
        self.preview.reset_camera()
        self.preview_stack.setCurrentWidget(self.preview)
        self.exchange_btn.setEnabled(True)
        self.open_btn.setEnabled(True)

    def clear_preview(self, message):
        bind_text(self.preview_empty, "setText", message)
        self.preview_stack.setCurrentWidget(self.preview_empty)
        self.preview.set_data(None)
        self.smiles.clear()
        for value in self.parameters.values():
            bind_text(value, "setText", "—")

    def open_resource(self, link):
        if not QDesktopServices.openUrl(QUrl(link)):
            QMessageBox.warning(self, display(LIBRARY_TITLE), display(Message(
                "无法打开浏览器。可以复制此网址：\n%s", "Could not open the browser. Copy this address:\n%s") % link))

    def start_import(self):
        directory = QStandardPaths.writableLocation(QStandardPaths.StandardLocation.DownloadLocation)
        files, _ = QFileDialog.getOpenFileNames(self, display(IMPORT_TITLE), directory, display(IMPORT_FILTER))
        if not files:
            return
        choices = {display(name): key for key, name in SOURCES.items() if key not in ("bundled", TMQMG_SOURCE)}
        source, ok = QInputDialog.getItem(self, display(IMPORT_TITLE), display(Message("结构来源", "Structure Source")),
                                          list(choices), 0, False)
        if not ok:
            return
        self.import_worker = LibraryImport(self, self.personal_path, files, choices[source], self.parse_structure)
        self.import_worker.finished.connect(self.finish_import)
        self.import_btn.setEnabled(False)
        bind_text(self.import_btn, "setText", Message("正在导入…", "Importing…"))
        self.import_worker.start()

    def finish_import(self):
        worker = self.import_worker
        self.import_worker = None
        worker.deleteLater()
        self.import_btn.setEnabled(True)
        bind_text(self.import_btn, "setText", IMPORT_TITLE)
        if worker.error is not None:
            QMessageBox.warning(self, display(IMPORT_TITLE), error_text(worker.error))
            return
        imported, duplicates, errors = worker.results
        if imported:
            self.reload_records()
            with QSignalBlocker(self.source), QSignalBlocker(self.donor), QSignalBlocker(self.query), QSignalBlocker(self.review_only):
                self.source.setCurrentIndex(self.source.findData(worker.source))
                self.donor.setCurrentIndex(0)
                self.query.clear()
                self.review_only.setChecked(False)
            self.filter_rows(selection=imported[0])
        result = display(Message("已导入 %d 个结构，跳过 %d 个重复项，%d 个无法读取。",
                                 "Imported %d structures. Skipped %d duplicates. %d could not be read.")
                         % (len(imported), duplicates, len(errors)))
        if errors:
            details = "\n".join(f"{name} · {error_text(error)}" for name, error in errors[:8])
            QMessageBox.warning(self, display(IMPORT_TITLE), result + "\n\n" + details)
        else:
            QMessageBox.information(self, display(IMPORT_TITLE), result)

    def open_selected(self, *_):
        if self.record is not None:
            self.structure_requested.emit(self.record, self.structure_data, self.structure_text)
