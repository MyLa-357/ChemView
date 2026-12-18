"""Interactive ChemView review for the SI extraction workflow."""

import json
from pathlib import Path

from pypdf.errors import PdfReadError
from PySide6.QtCore import QThread, Qt, Signal
from PySide6.QtWidgets import (
    QCheckBox, QComboBox, QDialog, QDialogButtonBox, QFileDialog, QFormLayout, QHBoxLayout, QHeaderView,
    QInputDialog, QLabel, QLineEdit, QMessageBox, QPlainTextEdit, QPushButton, QSplitter, QTabWidget,
    QTableWidget, QTableWidgetItem, QVBoxLayout, QWidget,
)

from chemview_ai import StructureBuilder
from chemview_i18n import Message, add_item, add_tab, bind_text, display, text_widget
from si_extract import (
    ExtractionError, apply_review, export_structures, extract, gaussian_route, load_for_review,
    write_report,
)


class ExtractionThread(QThread):
    result = Signal(object, object)
    failed = Signal(str)
    progress = Signal(str)

    def __init__(self, parent, pdf=None, outdir=None, pages=None, report_path=None, local=True):
        super().__init__(parent)
        self.pdf, self.outdir, self.pages, self.report_path = pdf, outdir, pages, report_path
        self.local = local

    def run(self):
        try:
            if self.report_path:
                self.progress.emit("Revalidating the original PDF and the saved review…")
                result = load_for_review(self.report_path), self.report_path
            else:
                result = extract(self.pdf, self.outdir, self.pages, self.progress.emit, local=self.local)
        except (ExtractionError, PdfReadError, OSError, ValueError, KeyError, TypeError) as exc:
            self.failed.emit(str(exc))
        else:
            self.result.emit(*result)


class SIExtractionPanel(QWidget):
    def __init__(self, main):
        super().__init__(main)
        self.report = self.report_path = self.worker = None
        self.gjf_route = self.gjf_cards = ""
        form = QFormLayout()
        self.pdf = self.path_row(form, Message("SI 文件（PDF / 文本）", "SI File (PDF / Text)"), self.select_pdf)
        self.folder = self.path_row(form, Message("输出目录", "Output Folder"), self.select_folder)
        self.pages = QLineEdit()
        bind_text(self.pages, "setPlaceholderText", Message("留空为全部，或输入 117–119", "All pages or a range, e.g. 117–119"))
        form.addRow(text_widget(QLabel, Message("PDF 页码", "PDF Pages")), self.pages)
        head = QHBoxLayout()
        self.method = QComboBox()
        add_item(self.method, Message("本地提取", "Local Extraction"), "local")
        add_item(self.method, Message("AI API 提取", "AI API Extraction"), "api")
        self.method.currentIndexChanged.connect(self.update_hint)
        head.addWidget(self.method)
        self.extract_button = self.button(head, Message("提取并校验", "Extract and Validate"), self.run_extract)
        self.extract_button.setProperty("primary", True)
        self.open_report_button = self.button(head, Message("打开 extracted.json…", "Open extracted.json…"), self.open_report)
        self.paste_button = self.button(head, Message("粘贴 SI 文本…", "Paste SI Text…"), self.paste_source)
        head.addStretch(1)
        self.hint = QLabel()
        self.hint.setWordWrap(True)
        self.update_hint()
        self.table = QTableWidget(0, 5)
        bind_text(self.table, "setHorizontalHeaderLabels", [
            "ID", Message("结构", "Structure"), Message("状态", "Status"), Message("PDF 页", "PDF Page"),
            Message("问题数", "Issues")])
        self.table.setSelectionBehavior(QTableWidget.SelectionBehavior.SelectRows)
        self.table.setSelectionMode(QTableWidget.SelectionMode.ExtendedSelection)
        self.table.setEditTriggers(QTableWidget.EditTrigger.NoEditTriggers)
        self.table.horizontalHeader().setSectionResizeMode(1, QHeaderView.ResizeMode.Stretch)
        self.table.currentCellChanged.connect(self.show_record)
        self.details = QPlainTextEdit()
        self.details.setReadOnly(True)
        body = QSplitter(Qt.Orientation.Vertical)
        body.addWidget(self.table)
        body.addWidget(self.details)
        body.setSizes([200, 300])
        self.status = QLabel()
        self.status.setWordWrap(True)
        self.status.setTextFormat(Qt.TextFormat.PlainText)
        self.status.setTextInteractionFlags(Qt.TextInteractionFlag.TextSelectableByMouse)
        review = QHBoxLayout()
        self.overrides = QLineEdit()
        self.overrides.setPlaceholderText('{"unit":"Angstrom","charge":0,"multiplicity":1}')
        review.addWidget(text_widget(QLabel, Message("人工修订 JSON", "Review Overrides (JSON)")))
        review.addWidget(self.overrides, 1)
        self.apply_button = self.button(review, Message("重新校验所选", "Revalidate Selected"), self.apply_changes)
        export = QHBoxLayout()
        export.addStretch(1)
        self.xyz_button = self.button(export, Message("导出 XYZ…", "Export XYZ…"),
                                      lambda: self.confirm_export())
        self.gjf_button = self.button(export, Message("导出 GJF…", "Export GJF…"),
                                      lambda: self.confirm_export(gjf=True))
        self.table.itemSelectionChanged.connect(self.update_actions)
        bind_text(self.table, "setToolTip", Message(
            "按 Ctrl 或 Shift 多选，表格获得焦点时按 Ctrl+A 全选。",
            "Use Ctrl or Shift to select rows, or Ctrl+A to select all while the table has focus."))
        layout = QVBoxLayout(self)
        layout.addLayout(form)
        layout.addWidget(self.hint)
        layout.addLayout(head)
        layout.addWidget(body, 1)
        layout.addLayout(review)
        layout.addLayout(export)
        layout.addWidget(self.status)
        self.show_record(-1)

    @staticmethod
    def button(layout, title, callback):
        button = text_widget(QPushButton, title)
        button.clicked.connect(callback)
        layout.addWidget(button)
        return button

    def path_row(self, form, title, callback):
        layout = QHBoxLayout()
        edit = QLineEdit()
        layout.addWidget(edit, 1)
        self.button(layout, Message("浏览…", "Browse…"), callback)
        form.addRow(text_widget(QLabel, title), layout)
        return edit

    def notify(self, message):
        bind_text(self.status, "setText", message)

    def select_pdf(self):
        name, _ = QFileDialog.getOpenFileName(self, "SI", self.pdf.text(), "SI (*.pdf *.txt *.xyz *.log)")
        if name:
            self.pdf.setText(name)

    def paste_source(self):
        if not self.folder.text().strip():
            self.notify(Message("先选择输出目录。粘贴文本会保存在该目录内。",
                                "Choose the output folder first. Pasted text is saved there."))
            return
        text, ok = QInputDialog.getMultiLineText(self, display(Message("粘贴 SI 文本", "Paste SI Text")),
                                                display(Message("原文坐标表", "Source coordinate table")))
        if not ok or not text.strip():
            return
        try:
            folder = Path(self.folder.text().strip())
            folder.mkdir(parents=True, exist_ok=True)
            for index in range(1, 1000):
                source = folder / ("si-source.txt" if index == 1 else f"si-source_{index}.txt")
                try:
                    with source.open("x", encoding="utf-8") as handle:
                        handle.write(text)
                    break
                except FileExistsError:
                    continue
            else:
                raise OSError("Choose a new output folder.")
        except OSError as exc:
            self.notify(str(exc))
            return
        self.pdf.setText(str(source))
        self.pages.clear()

    def update_hint(self):
        if self.method.currentData() == "api":
            text = Message("API 读取 SI_API_KEY、SI_API_BASE 和 SI_MODEL。点击提取会提交所选文本。",
                           "The API reads SI_API_KEY, SI_API_BASE and SI_MODEL. Extraction sends the selected text.")
        else:
            text = Message("从 PDF 文本或粘贴的坐标表读取原始数值。扫描件需先做 OCR。",
                           "Reads coordinate values from the PDF text layer or pasted tables. Scans require OCR.")
        bind_text(self.hint, "setText", text)

    def select_folder(self):
        path = QFileDialog.getExistingDirectory(self, display(Message("输出目录", "Output Folder")), self.folder.text())
        if path:
            self.folder.setText(path)

    def start_worker(self, **kwargs):
        if self.worker is not None:
            return
        self.worker = ExtractionThread(self, **kwargs)
        self.worker.progress.connect(self.notify)
        self.worker.result.connect(self.load_result)
        self.worker.failed.connect(self.notify)
        self.worker.finished.connect(self.worker_done)
        self.extract_button.setEnabled(False)
        self.open_report_button.setEnabled(False)
        self.paste_button.setEnabled(False)
        self.method.setEnabled(False)
        self.update_actions()
        self.worker.start()

    def worker_done(self):
        self.worker.deleteLater()
        self.worker = None
        self.extract_button.setEnabled(True)
        self.open_report_button.setEnabled(True)
        self.paste_button.setEnabled(True)
        self.method.setEnabled(True)
        self.show_record(self.table.currentRow())

    def run_extract(self):
        if not self.pdf.text().strip() or not self.folder.text().strip():
            self.notify(Message("请选择 SI 文件和输出目录。", "Select the SI file and the output folder."))
            return
        self.start_worker(pdf=Path(self.pdf.text().strip()), outdir=Path(self.folder.text().strip()),
                          pages=self.pages.text().strip(), local=self.method.currentData() == "local")

    def open_report(self):
        name, _ = QFileDialog.getOpenFileName(self, "extracted.json", self.folder.text(), "JSON (*.json)")
        if name:
            self.start_worker(report_path=Path(name))

    def load_result(self, report, path):
        self.report, self.report_path = report, path
        self.refresh_table()
        failed = len(report["failed_chunks"])
        unreadable = report["pages_without_usable_text"]
        warning = Message(" %d 个区块请求失败，详见 JSON。", " %d chunks failed. See the JSON report.") % failed if failed else ""
        if unreadable:
            warning += Message(" 无文本页 %s，请核对是否需要 OCR。",
                               " No usable text on pages %s. Check whether OCR is needed.") % ", ".join(map(str, unreadable))
        if not report["structures"]:
            warning += Message(" 未找到可识别的坐标表。", " No recognizable coordinate tables found.")
        self.notify(Message("报告：%s", "Report: %s") % str(path) + warning)

    def refresh_table(self, row=0):
        records = self.report["structures"] if self.report else []
        self.table.blockSignals(True)
        self.table.clearSelection()
        self.table.setRowCount(len(records))
        for i, rec in enumerate(records):
            values = (rec["id"], rec["label"], rec["status"], rec["source_page"], len(rec["issues"]))
            for j, val in enumerate(values):
                self.table.setItem(i, j, QTableWidgetItem("—" if val is None else str(val)))
        if records and 0 <= row < len(records):
            self.table.setCurrentCell(row, 0)
        self.table.blockSignals(False)
        self.show_record(row)

    def selected_rows(self):
        return sorted(index.row() for index in self.table.selectionModel().selectedRows())

    def update_actions(self):
        rows = self.selected_rows()
        ready = self.worker is None and bool(rows)
        self.apply_button.setEnabled(ready)
        can_export = ready and all(self.selected_record(row)["status"] == "ok" for row in rows)
        self.xyz_button.setEnabled(can_export)
        self.gjf_button.setEnabled(can_export)

    def selected_record(self, row=None):
        row = self.table.currentRow() if row is None else row
        records = self.report["structures"] if self.report else []
        return records[row] if 0 <= row < len(records) else None

    def show_record(self, row, *_):
        record = self.selected_record(row)
        self.update_actions()
        if record is None:
            self.details.clear()
            self.overrides.clear()
            return
        issues = "\n".join("• " + issue for issue in record["issues"])
        self.details.setPlainText((issues + "\n\n" if issues else "") + json.dumps(record, ensure_ascii=False, indent=2))
        self.overrides.setText(json.dumps(record.get("review_overrides", {}), ensure_ascii=False))

    def apply_changes(self):
        rows = self.selected_rows()
        if not rows or self.worker is not None:
            return
        records = [self.selected_record(row) for row in rows]
        previous = [dict(record) for record in records]
        try:
            changes = json.loads(self.overrides.text().strip() or "{}")
            if not isinstance(changes, dict):
                raise ValueError("Review overrides must be a JSON object.")
            if len(records) > 1:
                message = Message("将此参数应用于选中的 %d 个结构？\n%s",
                                  "Apply these settings to all %d selected structures?\n%s") % (
                                      len(records), json.dumps(changes, ensure_ascii=False))
                if not self.confirm(message):
                    return
            for record in records:
                overrides = {**record.get("review_overrides", {}), **changes} if len(records) > 1 else changes
                apply_review(record, overrides)
            write_report(self.report_path, self.report, replace=True)
        except (OSError, ValueError, TypeError) as exc:
            for record, original in zip(records, previous):
                record.clear()
                record.update(original)
            self.notify(str(exc))
            return
        for row, record in zip(rows, records):
            self.table.item(row, 2).setText(record["status"])
            self.table.item(row, 4).setText(str(len(record["issues"])))
        self.show_record(self.table.currentRow())
        ready = sum(record["status"] == "ok" for record in records)
        self.notify(Message("已重新校验。%d / %d 个所选结构可导出。",
                            "Revalidated. %d of %d selected structures can be exported.") % (ready, len(records)))

    def confirm(self, message):
        response = QMessageBox.question(self, self.window().windowTitle(), display(message),
                                        QMessageBox.StandardButton.Yes | QMessageBox.StandardButton.Cancel,
                                        QMessageBox.StandardButton.Cancel)
        return response == QMessageBox.StandardButton.Yes

    def gaussian_options(self, count):
        dialog = QDialog(self)
        bind_text(dialog, "setWindowTitle", Message("导出 Gaussian 输入", "Export Gaussian Input"))
        dialog.resize(660, 360)
        form = QFormLayout(dialog)
        hint = text_widget(QLabel, Message("选中的 %d 个结构将使用同一计算设置。",
                                           "%d selected structures will use these Gaussian settings.") % count)
        hint.setWordWrap(True)
        form.addRow(hint)
        route = QLineEdit(self.gjf_route)
        bind_text(route, "setPlaceholderText", Message("输入已确认的 Gaussian route", "Enter the reviewed Gaussian route"))
        cards = QPlainTextEdit(self.gjf_cards)
        bind_text(cards, "setPlaceholderText", Message("可粘贴 Gen/GenECP 基组、赝势或其他附加输入。",
                                                       "Paste Gen/GenECP basis blocks, ECPs or other input cards."))
        form.addRow(text_widget(QLabel, Message("计算设置", "Gaussian route")), route)
        form.addRow(text_widget(QLabel, Message("附加输入", "Additional input")), cards)
        xyz = text_widget(QCheckBox, Message("同时导出 XYZ", "Also export XYZ"))
        slurm = text_widget(QCheckBox, Message("同时生成 Slurm 脚本", "Include Slurm scripts"))
        form.addRow(xyz)
        form.addRow(slurm)
        buttons = QDialogButtonBox(QDialogButtonBox.StandardButton.Ok | QDialogButtonBox.StandardButton.Cancel)
        bind_text(buttons.button(QDialogButtonBox.StandardButton.Ok), "setText", Message("继续…", "Continue…"))
        form.addRow(buttons)

        def accept_settings():
            try:
                self.gjf_route = gaussian_route(route.text(), cards.toPlainText())
            except ValueError as exc:
                QMessageBox.warning(dialog, dialog.windowTitle(), str(exc))
                return
            self.gjf_cards = cards.toPlainText()
            dialog.accept()

        buttons.accepted.connect(accept_settings)
        buttons.rejected.connect(dialog.reject)
        if dialog.exec() != QDialog.DialogCode.Accepted:
            return None
        return {"xyz": xyz.isChecked(), "gjf": True, "slurm": slurm.isChecked(),
                "level": self.gjf_route, "cards": self.gjf_cards}

    def confirm_export(self, *, gjf=False):
        records = [self.selected_record(row) for row in self.selected_rows()]
        if self.worker is not None or not records or any(record["status"] != "ok" for record in records):
            return
        options = self.gaussian_options(len(records)) if gjf else {"xyz": True}
        if options is None:
            return
        directory = QFileDialog.getExistingDirectory(
            self, display(Message("选择导出目录", "Choose Export Folder")), str(self.report_path.parent))
        if not directory:
            return
        formats = ", ".join(label for key, label in (("xyz", "XYZ"), ("gjf", "GJF"), ("slurm", "Slurm"))
                            if options.get(key))
        selection = records[0]["label"] if len(records) == 1 else Message(
            "%d 个所选结构", "%d selected structures") % len(records)
        message = Message("为 %s 导出 %s？\n%s", "Export %s as %s?\n%s") % (selection, formats, directory)
        if gjf:
            message += "\n" + options["level"]
        if not self.confirm(message):
            return
        try:
            outputs = export_structures(records, Path(directory), confirmed=True, **options)
            self.notify(Message("已导出 %d 个文件至 %s", "Exported %d files to %s") % (len(outputs), directory))
        except (OSError, ValueError) as exc:
            self.notify(str(exc))

class StructureWorkspace(QDialog):
    def __init__(self, main, to_z, symbols, bonds):
        super().__init__(main)
        bind_text(self, "setWindowTitle", Message("结构助手", "Structure Assistant"))
        self.resize(1110, 760)
        self.extraction = SIExtractionPanel(main)
        self.builder = StructureBuilder(main, to_z, symbols, bonds)
        self.tabs = QTabWidget()
        add_tab(self.tabs, self.extraction, Message("SI 结构提取", "SI Structure Extraction"))
        add_tab(self.tabs, self.builder, Message("AI 建模", "AI Structure Builder"))
        QVBoxLayout(self).addWidget(self.tabs)

    def closeEvent(self, event):
        if self.extraction.worker is not None:
            event.ignore()
            return
        self.builder.abort()
        super().closeEvent(event)
