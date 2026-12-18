"""Interactive comparison of two loaded molecular geometries."""

import numpy as np
from PySide6.QtCore import QSignalBlocker, Qt
from PySide6.QtWidgets import (
    QCheckBox, QComboBox, QDialog, QDialogButtonBox, QFormLayout, QHBoxLayout,
    QLabel, QLineEdit, QPushButton, QSpinBox, QSplitter, QTabWidget, QVBoxLayout, QWidget,
)

from chemview_geometry import fit_structure, matching_pairs
from chemview_i18n import Message, add_tab, bind_text, display, error_text, text_widget


class ComparisonDialog(QDialog):
    def __init__(self, main, make_view):
        super().__init__(main)
        bind_text(self, "setWindowTitle", Message("结构对比与叠合", "Compare and Overlay Structures"))
        self.resize(1120, 720)
        self.documents = [doc for doc in main.documents() if doc.view.current()]
        self.reference, self.moving, self.overlay = [make_view() for _ in range(3)]
        self.views = (self.reference, self.moving, self.overlay)
        self.sources, self.steps = [], []
        layout = QVBoxLayout(self)
        form = QFormLayout()
        current = self.documents.index(main.document)
        for caption, index in ((Message("参考结构", "Reference"), current),
                               (Message("对比结构", "Comparison"), (current + 1) % len(self.documents))):
            row = QHBoxLayout()
            source = QComboBox()
            for doc in self.documents:
                source.addItem(display(doc.name))
                source.setItemData(source.count() - 1, doc.path or display(doc.name), Qt.ItemDataRole.ToolTipRole)
            source.setCurrentIndex(index)
            step = QSpinBox()
            bind_text(step, "setAccessibleName", caption + Message("步骤", " step"))
            row.addWidget(source, 1)
            row.addWidget(step)
            self.sources.append(source)
            self.steps.append(step)
            form.addRow(text_widget(QLabel, caption), row)
        self.pairs = QLineEdit()
        bind_text(self.pairs, "setPlaceholderText", Message(
            "留空按顺序配对，或输入 1:4, 2:6, 3:7", "Match by order, or enter pairs such as 1:4, 2:6, 3:7"))
        bind_text(self.pairs, "setAccessibleName", Message("原子配对", "Atom pairs"))
        form.addRow(text_widget(QLabel, Message("原子配对", "Atom pairs")), self.pairs)
        layout.addLayout(form)

        options = QHBoxLayout()
        self.use_selected = text_widget(QPushButton, Message("采用参考结构所选原子", "Use Reference Selection"))
        self.use_selected.clicked.connect(self.use_reference_selection)
        options.addWidget(self.use_selected)
        self.fit = text_widget(QPushButton, Message("应用配对", "Apply Pairs"))
        self.fit.clicked.connect(self.refresh)
        self.pairs.returnPressed.connect(self.refresh)
        options.addWidget(self.fit)
        self.sync = text_widget(QCheckBox, Message("同步视角", "Sync Views"))
        self.sync.setChecked(True)
        self.sync.toggled.connect(lambda checked: self.sync_camera(self.reference) if checked else None)
        options.addWidget(self.sync)
        numbers = text_widget(QCheckBox, Message("显示原子序号", "Show Atom Numbers"))
        numbers.toggled.connect(self.show_numbers)
        options.addWidget(numbers)
        options.addStretch()
        layout.addLayout(options)

        split = QSplitter(Qt.Orientation.Horizontal)
        for view, title in ((self.reference, Message("参考结构", "Reference")),
                            (self.moving, Message("对比结构", "Comparison"))):
            pane = QWidget()
            pane_layout = QVBoxLayout(pane)
            pane_layout.addWidget(text_widget(QLabel, title))
            pane_layout.addWidget(view, 1)
            split.addWidget(pane)
        self.tabs = QTabWidget()
        add_tab(self.tabs, split, Message("并排", "Side by Side"))
        add_tab(self.tabs, self.overlay, Message("叠合", "Overlay"))
        layout.addWidget(self.tabs, 1)
        self.summary = QLabel()
        self.summary.setWordWrap(True)
        layout.addWidget(self.summary)
        buttons = QDialogButtonBox(QDialogButtonBox.StandardButton.Close)
        buttons.rejected.connect(self.reject)
        png = text_widget(QPushButton, Message("导出 PNG", "Export PNG"))
        png.clicked.connect(lambda: main.export_view_png(self.overlay))
        buttons.addButton(png, QDialogButtonBox.ButtonRole.ActionRole)
        self.png = png
        self.save = text_widget(QPushButton, Message("保存叠合视图…", "Save Overlay View…"))
        self.save.clicked.connect(lambda: main.save_scene_as(self.overlay, "overlay.cvview", source=self.source_note))
        buttons.addButton(self.save, QDialogButtonBox.ButtonRole.ActionRole)
        self.tabs.currentChanged.connect(self.update_export_buttons)
        layout.addWidget(buttons)

        for side, (source, step) in enumerate(zip(self.sources, self.steps)):
            source.currentIndexChanged.connect(lambda _, i=side: self.change_source(i))
            step.valueChanged.connect(self.refresh)
            self.change_source(side, refresh=False)
        if len(self.documents) == 1:
            self.steps[1].setValue(1 if self.steps[0].value() != 1 else self.steps[1].maximum())
        for view in self.views:
            view.cameraChanged.connect(lambda changed=view: self.sync_camera(changed))
        self.refresh()

    def change_source(self, side, *, refresh=True):
        doc = self.documents[self.sources[side].currentIndex()]
        step = self.steps[side]
        with QSignalBlocker(step):
            step.setRange(1, len(doc.view.frames))
            step.setValue(doc.view.idx + 1)
        if refresh:
            self.refresh()

    def use_reference_selection(self):
        doc = self.documents[self.sources[0].currentIndex()]
        frame = doc.view.frames[self.steps[0].value() - 1]
        selected = self.reference.selected or (doc.view.selected if doc.view.current() is frame else [])
        if selected:
            self.pairs.setText(", ".join(str(i + 1) for i in selected))
            self.refresh()

    def show_numbers(self, checked):
        for view in (self.reference, self.moving):
            view.show_atom_numbers = checked
            view.update()

    def update_export_buttons(self):
        enabled = self.tabs.currentIndex() == 1 and self.overlay.current() is not None
        self.png.setEnabled(enabled)
        self.save.setEnabled(enabled)
        self.summary.setVisible(not enabled)

    def sync_camera(self, source):
        if self.sync.isChecked():
            for view in self.views:
                if view is not source:
                    view.apply_camera(source.camera_pose())

    def refresh(self):
        if any(step.minimum() == 0 for step in self.steps):
            return
        (a_view, a_step), (b_view, b_step) = [
            (self.documents[source.currentIndex()].view, step.value() - 1)
            for source, step in zip(self.sources, self.steps)
        ]
        a, b = a_view.frames[a_step], b_view.frames[b_step]
        a_bonds, b_bonds = a_view.bond_overrides.get(a_step, {}), b_view.bond_overrides.get(b_step, {})
        self.reference.set_data({"frames": [a]})
        self.reference.bond_overrides[0] = dict(a_bonds)
        self.moving.set_data({"frames": [b]})
        try:
            pairs = matching_pairs(a["atoms"], b["atoms"], self.pairs.text())
            aligned, delta = fit_structure(a["atoms"], b["atoms"], pairs)
        except (ValueError, np.linalg.LinAlgError) as exc:
            self.moving.bond_overrides[0] = dict(b_bonds)
            self.overlay.set_data(None)
            self.tabs.setTabEnabled(1, False)
            self.update_export_buttons()
            self.summary.setText(error_text(exc))
            return
        self.moving.set_data({"frames": [dict(b, atoms=aligned, cell=None)]})
        self.moving.bond_overrides[0] = dict(b_bonds)
        n = len(a["atoms"])
        a_orders = a_view.automatic_bond_orders(a_step)
        b_orders = b_view.automatic_bond_orders(b_step)
        frame = {"label": Message("叠合", "Overlay"), "atoms": a["atoms"] + aligned,
                 "bonds": list(a.get("bonds", ())) + [(i+n, j+n) for i, j in b.get("bonds", ())],
                 "bond_orders": [[i, j, order] for (i, j), order in a_orders.items()]
                                + [[i+n, j+n, order] for (i, j), order in b_orders.items()],
                 "atom_colors": ["#2373c2"] * n + ["#ca553d"] * len(aligned)}
        rmsd = float(np.sqrt(np.mean(delta**2)))
        frame["comparison"] = [len(pairs), rmsd, float(max(delta))]
        references = [f"{doc.path or display(doc.name)} [{step.value()}]"
                      for doc, step in zip((self.documents[box.currentIndex()] for box in self.sources), self.steps)]
        self.source_note = " | ".join(references)
        self.overlay.set_data({"frames": [frame]})
        self.overlay.bond_overrides[0] = {**a_bonds, **{(i+n, j+n): order for (i, j), order in b_bonds.items()}}
        self.overlay.set_molecule_style("stick")
        self.overlay.atom_styles = {k: "wire" for k in range(n, n + len(aligned))}
        self.tabs.setTabEnabled(1, True)
        self.update_export_buttons()
        self.summary.setText(display(Message(
            "%d 对原子 · RMSD %.6g Å · 最大偏差 %.6g Å · 蓝色参考 / 橙红色对比",
            "%d pairs · RMSD %.6g Å · Max deviation %.6g Å · Blue reference / Vermilion comparison")
            % (len(pairs), rmsd, max(delta))))
