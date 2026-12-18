"""Native ChemView viewer for Multiwfn critical points and topology paths."""

import math
from pathlib import Path
import re

from PySide6.QtCore import Qt

import chemview_extras as ce
from PySide6.QtWidgets import (
    QCheckBox, QComboBox, QDialog, QFileDialog, QHBoxLayout, QHeaderView, QLabel,
    QMessageBox, QPushButton, QSplitter, QTableWidget, QTableWidgetItem, QVBoxLayout,
)

from chemview_extras import BOHR_TO_ANG
from chemview_i18n import Message, add_item, bind_text, display, error_text, text_widget
from chemview_results import aim_critical_points, to_float


KINDS = {-3: "NCP (3,−3)", -1: "BCP (3,−1)", 1: "RCP (3,+1)", 3: "CCP (3,+3)"}
CP_SIGNS = dict(zip(range(1, 5), KINDS))
PROPERTIES = ("rho", "laplacian", "kinetic", "potential", "energy", "ellipticity", "esp")
OUTPUT_NAMES = {"properties": "cpprop.txt", "points": "cps.txt", "paths": "paths.txt"}
HEADERS = ("CP", Message("类型", "Type"), "X / Å", "Y / Å", "Z / Å", "ρ / e·bohr⁻³",
           "∇²ρ / e·bohr⁻⁵", "G / Eh·bohr⁻³", "V / Eh·bohr⁻³", "H / Eh·bohr⁻³",
           "ε", "ESP / a.u.")
TOPOLOGY_COMMANDS = "2\n2\n3\n7\n-1\n-4\n4\n0\n8\n\n-5\n4\n0\n-10\nq\n"


def topology_file(path):
    name = path.name.lower()
    for kind, suffix in OUTPUT_NAMES.items():
        if name.endswith(suffix):
            return kind
    return None


def coordinate_row(values, scale=1.0):
    xyz = tuple(to_float(value) * scale for value in values)
    if len(xyz) != 3 or not all(map(math.isfinite, xyz)):
        raise ValueError("Invalid topology coordinates.")
    return xyz


def critical_point_list(text):
    rows = [(i, s.split()) for i, s in enumerate(text.splitlines(), 1) if s.strip()]
    if not rows or len(rows[0][1]) != 1 or int(rows[0][1][0]) != len(rows) - 1:
        raise ValueError("Invalid CPs.txt point count.")
    result = []
    for line, row in rows[1:]:
        if len(row) != 5 or not row[-1].isdigit() or int(row[-1]) not in CP_SIGNS:
            raise ValueError(f"Invalid CPs.txt record on line {line}.")
        result.append({"index": int(row[0]), "xyz": coordinate_row(row[1:4], BOHR_TO_ANG),
                       "signature": CP_SIGNS[int(row[-1])], "line": line})
    return result


def path_list(text):
    rows = [s.strip() for s in text.splitlines() if s.strip()]
    if not rows:
        raise ValueError("Empty paths.txt file.")
    paths = []
    cursor = 1
    declared = int(rows[0])
    for _ in range(declared):
        if cursor + 1 >= len(rows) or not re.fullmatch(r"Path index:\s*\d+", rows[cursor], re.I):
            raise ValueError("Invalid paths.txt header.")
        count = int(rows[cursor + 1])
        cursor += 2
        if count < 1 or cursor + count > len(rows):
            raise ValueError("Incomplete paths.txt coordinates.")
        paths.append(tuple(coordinate_row(row.split(), BOHR_TO_ANG) for row in rows[cursor:cursor+count]))
        cursor += count
    if declared < 0 or cursor != len(rows):
        raise ValueError("Unexpected records in paths.txt.")
    return paths


def read_topology(path):
    folder = path if path.is_dir() else path.parent
    members = [(member, kind) for member in sorted(folder.iterdir())
               if (kind := topology_file(member)) and member.is_file()]
    groups = {member.name.lower()[:-len(OUTPUT_NAMES[kind])] for member, kind in members}
    groups.discard("")
    selected = topology_file(path) if path.is_file() else None
    prefix = path.name.lower()[:-len(OUTPUT_NAMES[selected])] if selected else ""
    if path.is_dir() and len(groups) > 1:
        raise ValueError(Message("目录中有多组拓扑结果，请选择其中一个具体文件。",
                                 "This folder contains multiple topology sets. Select a specific output file."))
    if path.is_dir() and groups:
        prefix = next(iter(groups))
    files = {}
    for member, kind in members:
        group = member.name.lower()[:-len(OUTPUT_NAMES[kind])]
        if group == prefix:
            files[kind] = member
        elif not group and len(groups) <= 1:
            files.setdefault(kind, member)
    if path.is_file():
        # Only combine named output siblings. A manually selected log supplies CP properties.
        files[topology_file(path) or "properties"] = path
    def contents(kind):
        return files[kind].read_text(encoding="utf-8-sig", errors="replace")
    points = critical_point_list(contents("points")) if "points" in files else []
    if "properties" in files:
        detailed = aim_critical_points(contents("properties"))
        if detailed:
            by_index = {point["index"]: point for point in points}
            for point in detailed:
                if point["index"] in by_index and math.dist(point["xyz"], by_index[point["index"]]["xyz"]) > .0002:
                    raise ValueError(Message("CPs 与 CPprop 的临界点坐标不一致，请选择同一次计算的结果。",
                                             "CPs and CPprop have different coordinates. Use results from the same run."))
                by_index[point["index"]] = point
            points = list(by_index.values())
    paths = path_list(contents("paths")) if "paths" in files else []
    if not points and not paths:
        raise ValueError(Message("未找到临界点或路径。请选择 CPprop.txt、CPs.txt 或 paths.txt。",
                                 "No critical points or paths found. Select CPprop.txt, CPs.txt or paths.txt."))
    return points, paths, tuple(files.values())


def wavefunction_atoms(text, suffix, to_number):
    if suffix == ".wfn":
        pattern = r"(?im)^[ \t]*([A-Za-z]{1,2})[0-9]*\s+\d+\s*\(CENTRE\s+\d+\)\s+(.+?)\s+CHARGE\s*="
        rows = re.findall(pattern, text)
        return [[to_number(symbol), *coordinate_row(xyz.split(), BOHR_TO_ANG)] for symbol, xyz in rows]
    if suffix == ".wfx":
        def block(name):
            match = re.search(rf"<{name}>\s*(.*?)\s*</{name}>", text, re.S | re.I)
            return match[1].split() if match else []
        numbers = list(map(int, block("Atomic Numbers")))
        coords = block("Nuclear Cartesian Coordinates")
        if len(coords) != len(numbers) * 3:
            raise ValueError("The WFX atomic numbers and coordinates do not match.")
        return [[z, *coordinate_row(coords[i*3:i*3+3], BOHR_TO_ANG)] for i, z in enumerate(numbers)]
    if suffix == ".molden":
        match = re.search(r"(?im)^\s*\[Atoms\]\s*([^\r\n]*)", text)
        if match is None:
            return []
        unit = match[1].strip(" ()").lower()
        if unit not in ("au", "angs", "ang", "angstrom"):
            raise ValueError("The Molden [Atoms] section has no recognized coordinate unit.")
        lines = re.split(r"(?m)^\s*\[", text[match.end():], maxsplit=1)[0].splitlines()
        return [[int(row[2]), *coordinate_row(row[3:6], BOHR_TO_ANG if unit == "au" else 1)]
                for line in lines if (row := line.split())]
    return []


class TopologyDialog(QDialog):
    def __init__(self, main, path, geometry=None, *, quick=False):
        super().__init__(main)
        self.setAttribute(Qt.WidgetAttribute.WA_DeleteOnClose)
        bind_text(self, "setWindowTitle", Message("波函数拓扑 · AIM / BCP", "Wavefunction Topology · AIM / BCP"))
        self.resize(1200, 740)
        self.points, self.paths, files = read_topology(path)
        self.visible = []
        self.view = type(main.view)()
        self.view.setMinimumSize(420, 340)
        self.view.set_axes_visible(True)
        self.frame = {"label": "", "atoms": [], "bonds": [], "energy": None}
        self.filter = QComboBox()
        add_item(self.filter, Message("全部临界点", "All Critical Points"), 0)
        for signature, name in KINDS.items():
            self.filter.addItem(name, signature)
        self.filter.currentIndexChanged.connect(self.update_scene)
        self.table = QTableWidget()
        self.table.setColumnCount(len(HEADERS))
        bind_text(self.table, "setHorizontalHeaderLabels", list(HEADERS))
        self.table.horizontalHeader().setSectionResizeMode(QHeaderView.ResizeMode.ResizeToContents)
        self.table.setEditTriggers(QTableWidget.EditTrigger.NoEditTriggers)
        self.table.setSelectionBehavior(QTableWidget.SelectionBehavior.SelectRows)
        self.table.setSelectionMode(QTableWidget.SelectionMode.SingleSelection)
        self.table.verticalHeader().hide()
        self.table.setAlternatingRowColors(True)
        self.table.currentCellChanged.connect(self.highlight)
        controls = QHBoxLayout()
        controls.addWidget(self.filter)
        self.paths_check = self.checkbox(controls, Message("路径", "Paths"), self.update_scene, bool(self.paths))
        self.paths_check.setEnabled(bool(self.paths))
        self.atoms_check = self.checkbox(controls, Message("原子", "Atoms"), self.view.set_atoms_visible, True)
        self.checkbox(controls, Message("坐标轴", "Axes"), self.view.set_axes_visible, True)
        self.checkbox(controls, Message("临界点编号", "CP Labels"), self.view.set_cp_labels_visible, False)
        controls.addStretch(1)
        tools = QHBoxLayout()
        for title, action in (
            (Message("打开源结构…", "Open Source Geometry…"), self.choose_geometry),
            (Message("复位视角", "Reset View"), self.view.reset_camera),
            (Message("导出 PNG", "Export PNG"), self.save_png),
            (Message("关闭", "Close"), self.close),
        ):
            button = text_widget(QPushButton, title)
            button.clicked.connect(action)
            tools.addWidget(button)
        tools.addStretch(1)
        self.info = QLabel()
        self.info.setWordWrap(True)
        self.source = QLabel()
        self.source.setWordWrap(True)
        self.info.setTextFormat(Qt.TextFormat.PlainText)
        self.source.setTextFormat(Qt.TextFormat.PlainText)
        summary = Message("临界点 %d · 路径 %d · %s", "%d critical points · %d paths · %s") % (
            len(self.points), len(self.paths), " · ".join(file.name for file in files))
        if quick:
            summary += Message("\n快速搜索的起点为原子核与原子对中点。",
                               "\nQuick search starts from nuclei and atomic-pair midpoints.")
        bind_text(self.info, "setText", summary)
        body = QSplitter(Qt.Orientation.Horizontal)
        body.addWidget(self.view)
        body.addWidget(self.table)
        body.setSizes([700, 500])
        layout = QVBoxLayout(self)
        layout.addWidget(self.info)
        layout.addWidget(self.source)
        layout.addLayout(controls)
        layout.addWidget(body, 1)
        layout.addLayout(tools)
        self.set_frame(self.frame, None)
        if geometry:
            self.open_geometry(geometry)

    def checkbox(self, layout, label, callback, checked):
        box = text_widget(QCheckBox, label)
        box.setChecked(checked)
        box.toggled.connect(callback)
        layout.addWidget(box)
        return box

    def set_frame(self, frame, source):
        self.frame = frame
        self.view.set_data({"frames": [frame]})
        self.atoms_check.setEnabled(bool(frame["atoms"]))
        if source:
            bind_text(self.source, "setText", Message("源结构：%s", "Source geometry: %s") % str(source))
        else:
            bind_text(self.source, "setText", Message("可打开生成这些结果时使用的波函数或结构文件。",
                                                     "Open the original wavefunction or geometry to overlay the atoms."))
        self.update_scene()

    def open_geometry(self, path):
        try:
            frame = self.parentWidget().topology_geometry(Path(path))
            self.set_frame(frame, path)
        except (OSError, ValueError, IndexError) as exc:
            bind_text(self.source, "setText", Message("源结构无法读取：%s", "Source geometry could not be read: %s") % error_text(exc))

    def choose_geometry(self):
        name, _ = QFileDialog.getOpenFileName(
            self, display(Message("打开源结构", "Open Source Geometry")), "",
            "Geometry (*.fch *.fchk *.wfn *.wfx *.molden *.xyz *.log *.out);;All files (*.*)")
        if name:
            self.open_geometry(name)

    def update_scene(self):
        signature = self.filter.currentData()
        self.visible = [point for point in self.points if not signature or point["signature"] == signature]
        self.table.blockSignals(True)
        self.table.clearContents()
        self.table.setRowCount(len(self.visible))
        for row, point in enumerate(self.visible):
            values = (point["index"], KINDS[point["signature"]], *point["xyz"],
                      *(point.get(key) for key in PROPERTIES))
            for col, value in enumerate(values):
                text = f"{value:.9g}" if isinstance(value, float) else "—" if value is None else str(value)
                self.table.setItem(row, col, QTableWidgetItem(text))
        self.table.clearSelection()
        self.table.setCurrentItem(None)
        self.table.blockSignals(False)
        self.view.aim_paths = self.paths if self.paths_check.isChecked() else []
        self.highlight(-1)

    def highlight(self, row, *_):
        active = self.visible[row] if 0 <= row < len(self.visible) else None
        self.view.aim_overlay = (self.frame, self.visible, active)
        self.view.update()

    def save_png(self):
        name, _ = QFileDialog.getSaveFileName(self, display(Message("导出 PNG", "Export PNG")), "topology.png", "PNG (*.png)")
        if name:
            if not name.lower().endswith(".png"):
                name += ".png"
            size = self.view.size().scaled(6000, 6000, Qt.AspectRatioMode.KeepAspectRatio)
            image = self.view.render_image(size, background=self.view.background)
            if not ce.save_png(image, name):
                QMessageBox.warning(self, self.windowTitle(), display(Message("PNG 保存失败。", "Could not save the PNG.")))
