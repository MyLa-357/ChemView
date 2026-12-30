"""Scan first, then import selected ligand data into a named local collection."""
from collections import defaultdict
from pathlib import Path
from threading import Event

from PySide6.QtCore import Qt, QTimer
from PySide6.QtWidgets import (
    QAbstractItemView, QCheckBox, QComboBox, QDialog, QFileDialog, QHBoxLayout,
    QHeaderView, QLabel, QLineEdit, QPlainTextEdit, QProgressBar, QPushButton,
    QTableWidget, QTableWidgetItem, QVBoxLayout, QWidget,
)

from chemview_library_sources import FORMATS, DATABASES, github_files, local_files
from chemview_personal import collections, import_library
from chemview_tasks import background, tr


def action(text, fn, primary=False):
    b = QPushButton(text)
    b.setAutoDefault(False)
    b.setProperty("primary",primary)
    b.clicked.connect(lambda _=False: fn())
    return b


class ImportDialog(QDialog):
    def __init__(self, parent, target, parser):
        super().__init__(parent)
        self.target, self.parser = target, parser
        self.groups = {}
        self.outcome = ()
        self.stop = None
        self.labels = {tr("本地文件","Local Files"):"file", "Complex Build":"complexbuild","CCDC":"ccdc"}
        self.setWindowTitle(tr("批量导入配体库","Import Ligand Libraries"))
        self.resize(820,570)
        outer = QVBoxLayout(self)
        outer.setContentsMargins(20,18,20,16)
        outer.setSpacing(10)
        self.inputs = QWidget()
        outer.addWidget(self.inputs,1)
        body = QVBoxLayout(self.inputs)
        body.setContentsMargins(0,0,0,0)
        body.setSpacing(10)
        line = QHBoxLayout()
        line.addWidget(action(tr("选择文件…","Choose files…"),self.files))
        line.addWidget(action(tr("选择文件夹…","Choose folder…"),self.folder))
        line.addStretch()
        line.addWidget(QLabel("XYZ   ·   MOL / SDF   ·   MOL2   ·   PDB   ·   CIF   ·   GJF   ·   SMI   ·   CSV   ·   ZIP   ·   SQLite"))
        body.addLayout(line)
        line = QHBoxLayout()
        self.url = QLineEdit()
        self.url.setPlaceholderText(tr("公开 GitHub 仓库、子目录或文件链接，也可填 owner/repo",
                                       "Public GitHub repository, folder, file URL or owner/repo"))
        self.url.setClearButtonEnabled(True)
        self.url.returnPressed.connect(self.remote)
        self.url.textChanged.connect(self.clear_list)
        line.addWidget(self.url,1)
        line.addWidget(action(tr("识别 GitHub 库","Scan GitHub"),self.remote))
        body.addLayout(line)
        self.summary = QLabel()
        self.summary.setTextFormat(Qt.PlainText)
        self.summary.setWordWrap(True)
        body.addWidget(self.summary)
        self.table = QTableWidget(0,4)
        self.table.setHorizontalHeaderLabels([tr("目录","Folder"),tr("格式","Format"),tr("文件数","Files"),tr("示例文件","Example file")])
        self.table.setEditTriggers(QAbstractItemView.NoEditTriggers)
        self.table.setSelectionBehavior(QAbstractItemView.SelectRows)
        self.table.verticalHeader().hide()
        self.table.horizontalHeader().setSectionResizeMode(0,QHeaderView.Stretch)
        self.table.horizontalHeader().setSectionResizeMode(3,QHeaderView.Stretch)
        self.table.itemChanged.connect(self.count)
        body.addWidget(self.table,1)
        line = QHBoxLayout()
        self.all = QCheckBox(tr("全选","Select all"))
        self.all.clicked.connect(self.select_all)
        line.addWidget(self.all)
        self.split = QCheckBox(tr("按一级子目录、独立 ZIP 或数据库分库","Separate top folders, archives and databases"))
        line.addWidget(self.split)
        line.addStretch()
        self.total = QLabel()
        line.addWidget(self.total)
        body.addLayout(line)
        line = QHBoxLayout()
        line.addWidget(QLabel(tr("配体库名称","Library name")))
        self.name = QComboBox()
        self.name.setEditable(True)
        self.name.setInsertPolicy(QComboBox.NoInsert)
        self.name.lineEdit().setMaxLength(160)
        self.name.lineEdit().setPlaceholderText(tr("输入新名称，或选择已有库追加","New name or choose a library to append"))
        self.name.addItems([key[5:] for key in collections(target)]+list(self.labels))
        self.name.setCurrentIndex(-1)
        self.name.editTextChanged.connect(self.count)
        line.addWidget(self.name,1)
        body.addLayout(line)
        self.info = QLabel(tr("只写入本机个人库。同一库内按内容去重。SMILES 用于二维预览，替换配体需三维坐标。",
                              "Stored locally. Identical records in the same library are skipped. SMILES is for 2D preview only."))
        self.info.setWordWrap(True)
        body.addWidget(self.info)
        self.bar = QProgressBar()
        self.bar.hide()
        outer.addWidget(self.bar)
        self.details = QPlainTextEdit()
        self.details.setReadOnly(True)
        self.details.setMaximumHeight(108)
        self.details.hide()
        outer.addWidget(self.details)
        footer = QHBoxLayout()
        self.status = QLabel()
        self.status.setTextFormat(Qt.PlainText)
        self.status.setWordWrap(True)
        footer.addWidget(self.status,1)
        self.cancel = action(tr("取消","Cancel"),self.reject)
        footer.addWidget(self.cancel)
        self.commit = action(tr("确认导入","Import selected"),self.save,True)
        footer.addWidget(self.commit)
        outer.addLayout(footer)
        self.timer = QTimer(self)
        self.timer.timeout.connect(self.tick)
        self.clear_list()

    def clear_list(self,*_):
        if self.outcome:
            return
        self.groups = {}
        self.table.setRowCount(0)
        self.status.clear()
        self.details.hide()
        self.summary.setText(tr("选择本地文件或文件夹，或粘贴链接后点击「识别 GitHub 库」。",
                                "Choose local files or a folder, or paste a link and click Scan GitHub."))
        self.count()

    def files(self):
        mask = " ".join("*"+x for x in FORMATS+DATABASES+(".zip",))
        paths,_ = QFileDialog.getOpenFileNames(self,self.windowTitle(),"",tr("配体数据","Ligand data")+f" ({mask})")
        if paths:
            self.local(paths)

    def folder(self):
        path = QFileDialog.getExistingDirectory(self,self.windowTitle())
        if path:
            self.local([path])

    def local(self,paths):
        self.url.clear()
        p = Path(paths[0])
        name = (p.name if p.is_dir() else p.stem) if len(paths)==1 else p.parent.name
        self.run(lambda stop:(name,local_files(paths,self.target,stop)),self.preview)

    def remote(self):
        url = self.url.text().strip()
        if url and not self.stop:
            self.run(lambda stop:github_files(url,stop),self.preview)

    def run(self,work,done,size=0):
        if not size:
            self.clear_list()
        self.progress = [0,0]
        self.stop = stop = Event()
        self.inputs.setEnabled(False)
        self.commit.setEnabled(False)
        self.bar.setRange(0,size)
        self.bar.setValue(0)
        self.bar.show()
        self.status.setText(tr("正在识别数据文件…","Scanning data files…"))
        self.timer.start(180)
        def finished(value=None,error=None):
            self.stop = None
            self.timer.stop()
            self.bar.hide()
            self.inputs.setEnabled(True)
            self.cancel.setEnabled(True)
            self.count()
            if error:
                self.status.setText(error)
            else:
                done(value)
        background(self,lambda:work(stop),finished,lambda message:finished(error=message))

    def tick(self):
        if self.bar.maximum():
            self.bar.setValue(self.progress[0])
            self.status.setText(tr("正在导入，已处理 %d 条记录…","Importing, %d records processed…") % self.progress[1])

    def preview(self,result):
        name,items = result
        groups = defaultdict(list)
        for item in items:
            groups[item.group].append(item)
        self.groups = dict(sorted(groups.items()))
        self.name.setEditText(name if name not in self.labels else name+" · 1")
        self.table.blockSignals(True)
        self.table.setRowCount(len(groups))
        for i,((folder,ext),entries) in enumerate(self.groups.items()):
            for j,value in enumerate([folder or tr("根目录","Root"),ext[1:].upper(),str(len(entries)),entries[0].name]):
                cell = QTableWidgetItem(value)
                if j==0:
                    cell.setFlags(cell.flags()|Qt.ItemIsUserCheckable)
                    cell.setCheckState(Qt.Checked)
                if j==3:
                    cell.setToolTip("\n".join(f.name for f in entries[:12]))
                self.table.setItem(i,j,cell)
        self.table.blockSignals(False)
        self.status.clear()
        self.summary.setText((tr("已识别 %d 个数据文件。请勾选需要导入的目录和格式。",
                                 "Found %d data files. Select folders and formats to import.")%len(items))
                             if items else tr("没有找到支持的配体数据文件。","No supported ligand files found."))
        self.count()

    def select_all(self,checked):
        self.table.blockSignals(True)
        for i in range(self.table.rowCount()):
            self.table.item(i,0).setCheckState(Qt.Checked if checked else Qt.Unchecked)
        self.table.blockSignals(False)
        self.count()

    def chosen(self):
        return [group for i,group in enumerate(self.groups.values())
                if self.table.item(i,0) and self.table.item(i,0).checkState()==Qt.Checked]

    def count(self,*_):
        groups = self.chosen()
        self.all.setChecked(bool(groups) and len(groups)==len(self.groups))
        self.total.setText(tr("已选 %d 个文件","%d files selected")%sum(map(len,groups)))
        self.commit.setEnabled(bool(groups and self.name.currentText().strip() and not self.stop))

    def save(self):
        items = [entry for group in self.chosen() for entry in group]
        name = self.name.currentText().strip()
        split = self.split.isChecked()
        source = self.labels.get(name,"user:"+name) if not split else "user:"+name
        if not name or not items or self.stop:
            return
        self.run(lambda stop:import_library(self.target,items,source,self.parser,split,stop,self.progress),
                 self.report,len(items))

    def report(self,result):
        self.status.setText(tr("导入 %d 条，重复 %d 条，失败 %d 条。","Imported %d, skipped %d duplicates, %d failed.")
                            %(result.imported,result.duplicates,result.failed))
        if result.encoded:
            self.status.setText(self.status.text()+tr(" 其中 %d 条配位编码仅供检索。"," %d encoded entries are search-only.")%result.encoded)
        self.details.setPlainText("\n".join(result.errors))
        self.details.setVisible(bool(result.errors))
        if result.first:
            self.outcome = result.first
            self.inputs.setEnabled(False)
            self.commit.hide()
            self.cancel.setText(tr("完成","Done"))
            self.cancel.setProperty("primary",True)

    def reject(self):
        if self.stop:
            self.stop.set()
            self.cancel.setEnabled(False)
        elif self.outcome:
            self.accept()
        else:
            super().reject()

    def closeEvent(self,event):
        if self.stop:
            self.reject()
            event.ignore()
        else:
            super().closeEvent(event)


def choose_import(parent,path,parser):
    dialog = ImportDialog(parent,path,parser)
    dialog.exec()
    outcome = dialog.outcome
    dialog.deleteLater()
    return outcome
