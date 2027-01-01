"""Element substitution on a copy of one workbench step. Never edit calculation results."""
from collections import Counter
from pathlib import Path
import re

import numpy as np
from PySide6.QtCore import Qt, QSignalBlocker
from PySide6.QtWidgets import (QCheckBox, QDialog, QGridLayout, QHBoxLayout, QLineEdit,
                               QPushButton, QSizePolicy, QVBoxLayout)

import chemview_app as cv
from chemview_exchange_ui import SHEET, DonorView, atom_name, button, label, panel, row
from chemview_i18n import Message, error_text
from chemview_periodic_table import POSITIONS, CATEGORIES, CHINESE_NAMES, load_elements
from chemview_tasks import tr


def read_ids(text, count):
    """One-based inclusive ranges, with bounded expansion even for pasted input."""
    ids = set()
    if text.strip():
        for part in re.split(r"[,，;；\s]+", text.strip()):
            m = re.fullmatch(r"(\d{1,9})(?:[-–](\d{1,9}))?", part)
            if not m or not 1 <= int(m[1]) <= int(m[2] or m[1]) <= count:
                raise ValueError(tr("请填写有效原子序号，如 1,3-5。", "Enter valid atom numbers, e.g. 1,3-5."))
            ids.update(range(int(m[1])-1, int(m[2] or m[1])))
    return sorted(ids)


def compact_ids(ids):
    parts = []
    for i in sorted(set(ids)):
        if parts and i == parts[-1][1] + 1:
            parts[-1][1] = i
        else:
            parts.append([i, i])
    return ",".join(str(i+1) if i == j else f"{i+1}-{j+1}" for i, j in parts)


def formula(atoms):
    counts = Counter(cv.Z_SYMBOL[a[0]] for a in atoms)
    order = sorted(counts)
    if "C" in counts:
        order = [s for s in ("C", "H") if s in counts] + sorted(counts.keys() - {"C", "H"})
    return "".join(s + (str(counts[s]) if counts[s] > 1 else "") for s in order)


def source_sites(frame):
    """Map artificial boundary copies back to the unique sites of a full cell."""
    if not frame or not frame.get("atoms"):
        raise ValueError(tr("请先打开结构。", "Open a structure first."))
    if frame.get("comparison") or frame.get("crystal_error"):
        raise ValueError(tr("请使用独立分子或已完整展开的晶胞。",
                            "Use a single molecule or a fully resolved unit cell."))
    atoms = [list(a[:4]) for a in frame["atoms"]]
    if any(len(a) != 4 or a[0] not in cv.Z_SYMBOL for a in atoms) or not np.isfinite(atoms).all():
        raise ValueError(tr("请先核对元素和坐标。", "Check the elements and coordinates first."))
    ids = list(range(len(atoms)))
    if "crystal_sites" in frame:
        sites = cv.crystal.unit_sites(frame)
        if not np.allclose(sites[:, 4], 1., rtol=0, atol=1e-9):
            raise ValueError(tr("部分占有的位点无法无损保存为 XYZ。请先确定有序结构。",
                                "XYZ cannot retain partial occupancy. Resolve the disordered sites first."))
        if frame.get("vesta_scene"):
            # Same order as crystal.scene_frame, including edges and corners.
            points = cv.crystal.repeat_sites(np.column_stack((sites, np.arange(len(sites)))), (1, 1, 1), True)
            ids = points[:, -1].astype(int).tolist()
            if len(ids) != len(atoms) or not np.allclose(points[:, 1:4] @ frame["cell"],
                                                        np.asarray(atoms)[:, 1:4], rtol=0, atol=1e-7):
                raise ValueError(tr("无法核对晶胞边界位点。", "Cannot match unit cell boundary sites."))
            atoms = atoms[:len(sites)]
        if len(atoms) != len(sites) or any(a[0] != s[0] for a, s in zip(atoms, sites)):
            raise ValueError(tr("请先展开完整晶胞。", "Expand the complete cell first."))
    return atoms, ids


def substitute(atoms, ids, target):
    if target not in cv.Z_SYMBOL or not ids or any(not 0 <= i < len(atoms) for i in ids):
        raise ValueError(tr("请选择原子和目标元素。", "Choose atoms and a target element."))
    changed = sorted(i for i in set(ids) if atoms[i][0] != target)
    if not changed:
        raise ValueError(tr("所选原子已是该元素。", "The selected atoms already have that element."))
    result = [list(a) for a in atoms]
    for i in changed:
        result[i][0] = target
    return result, changed


def geometry(atoms, cell, orders):
    if orders is not None:
        graph = dict(bonds=[[i, j] for i, j, _ in orders], bond_orders=orders)
    elif cell:
        if len(atoms) > 6000:
            raise ValueError(tr("大晶胞请沿用原显示键。", "Keep displayed bonds for large cells."))
        xyz = np.asarray(atoms)
        edges = cv.crystal.contacts(xyz[:, 1:4], xyz[:, 0].astype(int), skip_metal_pairs=True)
        graph = dict(bonds=edges, bond_orders=[])
    else:
        graph = dict(bonds=cv.make_bonds(atoms))
    if cell:
        graph["cell"] = [list(v) for v in cell]
    return dict(label="", atoms=atoms, energy=None, **graph)


def document(old, frame, changed, name, step):
    """A new XYZ, never a copy of the source job, wavefunction or electronic state."""
    atoms = frame["atoms"]
    sym = cv.Z_SYMBOL[atoms[changed[0]][0]]
    first = atom_name(old, changed[0])
    code = first if len(changed) == 1 else f"{len(changed)}sites"
    stem = Path(str(name)).stem[:55]
    if step > 1:
        stem += f"_step{step}"
    tag = code if len(changed) == 1 else "sites" + compact_ids(changed).replace(",", "_")
    filename = f"{stem}_{tag if len(tag) <= 40 else code}-{sym}.xyz"
    changes = " ".join(f"{cv.Z_SYMBOL[z]}({compact_ids(i for i in changed if old[i][0] == z)})"
                       for z in sorted({old[i][0] for i in changed}))
    comment = f"Unoptimized | Step {step} | {changes} -> {sym}"
    if frame.get("cell"):
        cell = " ".join(v for vec in frame["cell"] for v in cv.coordinate_fields(vec))
        comment = f'Lattice="{cell}" Properties=species:S:1:pos:R:3 ' + comment
    text = cv.MainWindow.xyz_text(dict(frame, label=comment))
    data = cv.parse_xyz(text, filename)
    if len(data["frames"]) != 1 or data["frames"][0]["atoms"] != atoms:
        raise ValueError(tr("导出坐标校验失败。", "XYZ coordinate verification failed."))
    data.update(atom_replacement=dict(step=step, indices=changed, target=sym), stoich=formula(atoms))
    title = Message("替换原子 · 未优化", "Atom substitution · Unoptimized")
    data["frames"][0].update(frame, xyz_comment=comment, label=title + f" · {code} → {sym}")
    return data, text


class SiteView(DonorView):
    link_selection = False

    def atom_label(self, index, atomic_number, **kwargs):
        if index in self.marked:
            return f"{cv.Z_SYMBOL[atomic_number]}{index+1}"
        return cv.Z_SYMBOL[atomic_number] if len(self.current()["atoms"]) <= 80 else ""


class AtomDialog(QDialog):
    def __init__(self, main):
        super().__init__(main)
        self.main = main
        self.source = main.view
        self.frame = self.source.current()
        self.step = self.source.idx
        self.atoms, mapping = source_sites(self.frame)
        self.cell = self.frame.get("cell")
        self.orders = [[min(a, b), max(a, b), order] for a, b, order in self.source.displayed_bonds()
                       if max(a, b) < len(self.atoms)]
        self.original = geometry(self.atoms, self.cell, self.orders)
        self.elements = load_elements()
        self.target = None
        self.output = None
        self.setObjectName("exchange")
        self.setStyleSheet(SHEET + """
            QDialog#exchange QLabel[role="change"] {color:#0067b8;font-size:17px;font-weight:600;}
            QDialog#exchange QPushButton:checked {background:#e3effb;border:1px solid #0067b8;}
            QDialog#exchange QPushButton[primary="true"]:disabled {background:#e7edf4;color:#78889c;border-color:#dde4ed;}
        """)
        self.setWindowTitle(tr("替换原子", "Replace Atoms"))
        self.setWindowFlag(Qt.WindowMaximizeButtonHint)
        self.resize(1100, 595)
        root = QVBoxLayout(self)
        root.setContentsMargins(16, 14, 16, 14)
        root.setSpacing(12)
        self.change = label("", "change")
        self.change.setSizePolicy(QSizePolicy.Ignored, QSizePolicy.Preferred)
        header = row(root, label(self.windowTitle(), "title"), label(f"  Step {self.step+1}   ·  "),
                     self.change)
        header.setStretch(2, 1)
        body = QHBoxLayout()
        root.addLayout(body, 1)
        left, l = panel()
        right, r = panel()
        body.addWidget(left, 4)
        body.addWidget(right, 6)
        self.same = button(tr("选中同种元素", "Select same element"), self.select_same)
        self.clear = button(tr("清空", "Clear"), lambda: self.pick([]))
        row(l, label(tr("选择原子", "Select atoms"), "heading"), None, self.same, self.clear)
        self.preview = SiteView()
        self.preview.marked = set()
        self.preview.chemcraft_view = False
        self.preview.set_background("#f3f7fb")
        self.preview.setMinimumSize(275, 185)
        self.preview.set_data(dict(frames=[self.original]))
        self.preview.apply_camera(self.source.camera_pose())
        self.preview.selectionChanged.connect(self.pick)
        l.addWidget(self.preview, 1)
        self.ids = QLineEdit()
        self.ids.setPlaceholderText(tr("序号，如 1,3-5", "Numbers, e.g. 1,3-5"))
        self.ids.setMaxLength(max(100, len(self.atoms)*7))
        self.ids.textChanged.connect(self.refresh)
        self.compare = QPushButton()
        self.compare.setAutoDefault(False)
        self.compare.setCheckable(True)
        self.compare.toggled.connect(self.refresh)
        row(l, label(tr("序号", "Sites")), self.ids, self.compare)
        l.addWidget(label(tr("点击原子，按 Ctrl 或 Shift 多选。拖动旋转，滚轮缩放。",
                             "Click atoms. Ctrl/Shift adds sites. Drag to rotate, scroll to zoom."), wrap=True))
        self.search = QLineEdit()
        self.search.setPlaceholderText(tr("元素符号、名称或原子序数", "Symbol, name or atomic number"))
        self.search.setClearButtonEnabled(True)
        row(r, label(tr("目标元素", "New element"), "heading"), self.search)
        self.grid = QGridLayout()
        self.grid.setSpacing(3)
        r.addLayout(self.grid, 1)
        self.tiles = {}
        for z, (period, group) in POSITIONS.items():
            e = self.elements[z]
            color = CATEGORIES.get(e["GroupBlock"], ("", "#eff3f8"))[1]
            tile = QPushButton(e["Symbol"])
            tile.setAutoDefault(False)
            tile.setCheckable(True)
            tile.setSizePolicy(QSizePolicy.Ignored, QSizePolicy.Expanding)
            tile.setMinimumSize(26, 25)
            tile.setToolTip(f'{z}   {e["Symbol"]}   {CHINESE_NAMES[z-1]}   {e["Name"]}')
            tile.setAccessibleName(tile.toolTip())
            tile.setStyleSheet(f"""
                QDialog#exchange QPushButton {{padding:0; min-height:23px; font-size:14px; font-weight:600;
                    background:{color};color:#16334f;border:1px solid {color};border-radius:5px;}}
                QDialog#exchange QPushButton:hover, QDialog#exchange QPushButton:focus {{border:2px solid #0067b8;}}
                QDialog#exchange QPushButton:checked {{background:#0067b8; border-color:#004a90; color:white;}}
                QDialog#exchange QPushButton:disabled {{background:#f7f9fb; color:#bac6d1; border-color:#f7f9fb;}}
            """)
            tile.clicked.connect(lambda checked=False, number=z: self.choose(number))
            self.tiles[z] = tile
            self.grid.addWidget(tile, period-1, group-1)
        self.grid.setRowMinimumHeight(7, 6)
        for j in range(18):
            self.grid.setColumnStretch(j, 1)
        for period, series in ((5, "Ln"), (6, "An")):
            self.grid.addWidget(label(series), period, 2, Qt.AlignCenter)
            self.grid.addWidget(label(series), period+3, 1, Qt.AlignCenter)
        self.element = label("", "change")
        self.grid.addWidget(self.element, 0, 3, 3, 8, Qt.AlignCenter)
        self.search.textChanged.connect(self.filter_elements)
        self.keep = QCheckBox(tr("沿用原显示键", "Keep displayed bonds"))
        self.keep.setChecked(True)
        self.keep.toggled.connect(self.refresh)
        self.summary = label("", "heading")
        self.summary.setSizePolicy(QSizePolicy.Ignored, QSizePolicy.Preferred)
        row(r, self.summary, self.keep).setStretch(0, 1)
        r.addWidget(label(tr("取消勾选可按距离重新推断。XYZ 文件不保存键级。",
                             "Uncheck to infer bonds by distance. XYZ does not store bond orders."), wrap=True))
        note = tr("只替换当前步骤的元素，坐标不变。新结构未经优化，请复核成键、总电荷和自旋多重度。",
                  "Only elements change in this step. Coordinates stay fixed. Review bonds, charge and multiplicity before optimization.")
        if self.cell:
            note = tr("保留晶胞和坐标，按单个晶胞位点替换，不联动对称位点。请复核新结构。",
                      "Cell and coordinates are retained. Only selected cell sites change, not symmetry equivalents.")
        self.confirm = button(tr("替换并在新标签页打开", "Replace in New Tab"), self.commit, True)
        foot = row(root, label(note, wrap=True), button(tr("取消", "Cancel"), self.reject), self.confirm)
        foot.setStretch(0, 1)
        # A ligand click selects an entire fragment. It is not an explicit atom selection.
        self.pick([] if self.source.ligand_focus else [mapping[i] for i in self.source.selected])
        self.search.setFocus()

    def pick(self, indices):
        with QSignalBlocker(self.ids):
            self.ids.setText(compact_ids(indices))
        with QSignalBlocker(self.compare):
            self.compare.setChecked(False)
        self.refresh()

    def select_same(self):
        z = self.atoms[self.selected[0]][0]
        self.pick([i for i, a in enumerate(self.atoms) if a[0] == z])

    def choose(self, number):
        with QSignalBlocker(self.search):
            self.search.clear()
        for tile in self.tiles.values():
            tile.setEnabled(True)
        self.set_target(number)

    def set_target(self, number):
        self.target = number
        for z, tile in self.tiles.items():
            tile.setChecked(z == number)
        with QSignalBlocker(self.compare):
            self.compare.setChecked(False)
        self.refresh()

    def filter_elements(self, text):
        q = text.strip().casefold()
        exact, matched = None, []
        for z, e in self.elements.items():
            words = (str(z), e["Symbol"].casefold(), e["Name"].casefold(), CHINESE_NAMES[z-1])
            match = (q == words[0]) if q.isdecimal() else any(q in w for w in words[1:])
            self.tiles[z].setEnabled(match)
            if q in words:
                exact = z
            if match:
                matched.append(z)
        self.set_target(exact or (matched[0] if len(matched) == 1 else None))
        if not matched:
            self.element.setText(tr("未找到元素", "No match"))

    def refresh(self):
        self.output = None
        self.selected = []
        error = ""
        try:
            self.selected = read_ids(self.ids.text(), len(self.atoms))
        except ValueError as exc:
            error = str(exc)
        self.clear.setEnabled(bool(self.ids.text()))
        self.same.setEnabled(len({self.atoms[i][0] for i in self.selected}) == 1)
        if self.target:
            e = self.elements[self.target]
            self.element.setText(f'{self.target}   {e["Symbol"]}    ' + tr(CHINESE_NAMES[self.target-1] + "   ", "") + e["Name"])
        else:
            self.element.setText(tr("选择新元素", "Choose an element"))
        before = formula(self.atoms)
        after = before
        if not error and not self.selected:
            error = tr("请点选左侧原子或输入序号。", "Pick atoms in the preview or enter their numbers.")
        if self.selected and self.target is None:
            sites = ", ".join(atom_name(self.atoms, i) for i in self.selected[:4])
            if len(self.selected) > 4:
                sites += "…"
            error = tr("已选 %s · 请选择目标元素", "Selected %s · Choose a new element") % sites
        if not error:
            try:
                atoms, changed = substitute(self.atoms, self.selected, self.target)
                frame = geometry(atoms, self.cell, self.orders if self.keep.isChecked() else None)
                after = formula(atoms)
                self.output = frame, changed
            except ValueError as exc:
                error = error_text(exc)
        if self.output:
            frame, changed = self.output
            changes = [f"{atom_name(self.atoms,i)} → {atom_name(frame['atoms'],i)}" for i in changed[:3]]
            if len(changed) > 3:
                changes.append("…")
            desc = tr("替换 %d 个", "Change %d") % len(changed) + "    " + "   ·   ".join(changes)
        else:
            desc = error
        self.change.setText(desc)
        self.change.setToolTip(desc)
        self.summary.setText(before if after == before else f"{before}  →  {after}")
        self.summary.setToolTip(self.summary.text())
        self.confirm.setEnabled(bool(self.output) and not self.compare.isChecked())
        if not self.output:
            with QSignalBlocker(self.compare):
                self.compare.setChecked(False)
        self.compare.setEnabled(bool(self.output))
        self.compare.setText(tr("返回预览", "Show preview") if self.compare.isChecked() else tr("查看原结构", "Show original"))
        current = self.original if not self.output or self.compare.isChecked() else self.output[0]
        pose = self.preview.camera_pose()
        with QSignalBlocker(self.preview):
            self.preview.set_data(dict(frames=[current]))
            self.preview.marked = set(self.selected)
            self.preview.selected = self.selected.copy()
            self.preview.apply_camera(pose)

    def commit(self):
        if not self.output or self.compare.isChecked():
            return
        if (self.main.view is not self.source or self.source.current() is not self.frame
                or self.source.idx != self.step or self.main.data_revision != self.main.editor.plain_revision()
                or self.atoms != source_sites(self.frame)[0]):
            self.change.setText(tr("原结构已变，请重新打开替换窗口。", "The source has changed. Reopen this dialog."))
            self.confirm.setEnabled(False)
            return
        self.result_data = document(self.atoms, *self.output, self.main.document.name, self.step+1)
        self.accept()


def launch(main):
    if main.data_revision != main.editor.plain_revision():
        raise ValueError(tr("文本有修改，请按 Ctrl+Enter 刷新结构后再替换。",
                            "The source text has changed. Refresh with Ctrl+Enter before replacing atoms."))
    if main.timer.isActive():
        main.toggle_play()
    if main.view.vib_timer.isActive():
        main.set_vibration(False)
    dialog = AtomDialog(main)
    try:
        if dialog.exec() != QDialog.Accepted:
            return
        main.exit_editor_full()
        main.open_document(*dialog.result_data, result_tab=main.panel.tab_index["coords"])
        main.view.apply_camera(dialog.preview.camera_pose())
        main.editor.prepare_text()
        main.editor._saved_plain = ""
        main.editor.document().setModified(True)
        if len(main.view.current()["atoms"]) <= 80 or dialog.source.show_element_labels:
            main.label_buttons[0].setChecked(True)
        if len(dialog.output[1]) == 1:
            main.results.select_atoms(dialog.output[1])
        main.statusBar().showMessage(tr("已在新标签页打开未优化结构。请核对成键、电荷和自旋多重度。",
                                        "Unoptimized structure opened. Check bonds, charge and multiplicity."), 8000)
    finally:
        dialog.deleteLater()
