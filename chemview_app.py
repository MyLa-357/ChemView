#!/usr/bin/env python3
"""ChemView — 日志与分子结构查看编辑器。"""
from collections import deque
from dataclasses import dataclass, field
from html import escape as html_escape
from io import TextIOWrapper
import math
import os
from pathlib import Path
import re
import sqlite3
import struct
import sys
import numpy as np
import chemview_audit as audit
import chemview_iso_jobs as iso_jobs

from chemview_i18n import (
    Message, add_action, add_item, add_items, add_menu, add_tab, bind_text,
    display, error_text, in_english, retranslate, set_language, text_widget,
)

from PySide6.QtCore import Qt, QPointF, QRectF, QSettings, QSignalBlocker, QSize, QStandardPaths, QThread, QTimer, QUrl, Signal
from PySide6.QtGui import (
    QAction, QActionGroup, QBrush, QColor, QDesktopServices, QFontDatabase, QFontMetricsF,
    QIcon, QImage, QKeySequence, QMatrix3x3, QPainter, QPalette, QPen, QPixmap, QQuaternion,
    QRadialGradient, QShortcut, QTextCursor, QTextFormat,
)
from PySide6.QtWidgets import (
    QAbstractItemView, QApplication, QBoxLayout, QCheckBox, QColorDialog, QComboBox, QDialog,
    QDialogButtonBox, QFileDialog, QFontDialog, QFrame, QHBoxLayout,
    QHeaderView, QInputDialog, QLabel, QLineEdit, QMainWindow, QMenu, QMessageBox,
    QPlainTextEdit, QPushButton, QTableWidget, QTableWidgetItem,
    QTabBar, QTabWidget, QTextEdit, QVBoxLayout, QSlider,
    QSizePolicy, QSplitter, QStackedWidget, QStatusBar, QStyle, QStyledItemDelegate, QStyleOptionViewItem,
    QToolBar, QToolButton, QWidget,
)

import chemview_extras as ce
import chemview_chk as chk_format
import chemview_materials as materials
import chemview_crystal as crystal
import chemview_crystal_files as crystal_files
from chemview_crystal_ui import CrystalDialog, draw_faces
from chemview_feedback import enable_button_feedback
from chemview_icons import workbench_icon
from chemview_welcome import WelcomePane
import chemview_molecules as molecules
import chemview_results as result_reader
import chemview_view_file as view_file
from chemview_bonds import BOND_ORDER_CHOICES, BOND_STROKES, DASHED, SOLID_DASH, BondOrderDialog, infer_bond_orders
from chemview_editor import CodeEditor, EditorToolbar
from chemview_comparison import ComparisonDialog
from chemview_geometry import atom_signature, coordinate_fields
from chemview_instance import ApplicationInstance
from chemview_ligands import LIBRARY_TITLE, LigandLibraryPanel, open_catalog, personal_library_path
import chemview_ligand_recognition as ligand_recognition
from chemview_ligand_ui import LigandRecognitionDialog
from chemview_periodic_table import PeriodicTableDialog, load_elements
from chemview_result_views import ResultDialog, ResultsController, color_status_column
from chemview_theme import (
    SKIN_IMAGE_PROPERTY, THEME_KEY_PROPERTY, ThemeDialog, ThemePreferences, apply_theme,
    paint_cover, status_color, theme_caption, toolbar_mark,
)
from chemview_multiwfn import MultiwfnDialog
from chemview_orbitals import OrbitalDialog, wavefunction_orbitals
from chemview_orbital_surface import OrbitalColorButton, OrbitalColors, paint_surface, surface_mesh
from chemview_topology import wavefunction_atoms
from chemview_si_dialog import StructureWorkspace
from chemview_vibration import (
    AMPLITUDE_OPTIONS, RELATIVE_HIGHLIGHT, VIBRATION_SCALE, draw_motion_path, draw_vibrating_atom,
)
from chemview_research import (
    ReactionProfileDialog, ThermoSummaryDialog, NciDialog,
    StructureEditorDialog, WorkspaceDialog, ScriptConsoleDialog,
)
from chemview_rare_earth import RareEarthDialog


KEINSCI_FORUM_URL = "http://bbs.keinsci.com/forum.php"
SCI_HUB_URL = "https://www.sci-hub.st/"


RADII = {1: 0.31, 6: 0.76, 7: 0.71, 8: 0.66, 9: 0.57, 14: 1.11, 15: 1.06,
         16: 1.05, 17: 1.02, 21: 1.70, 35: 1.20, 39: 1.90, 53: 1.39,
         57: 2.07, 71: 1.75}

SYMBOL_Z = {
    'H': 1, 'He': 2, 'B': 5, 'C': 6, 'N': 7, 'O': 8, 'F': 9, 'Ne': 10,
    'Na': 11, 'Mg': 12, 'Al': 13, 'Si': 14, 'P': 15, 'S': 16, 'Cl': 17,
    'Ar': 18, 'K': 19, 'Ca': 20, 'Sc': 21, 'Ti': 22, 'V': 23, 'Cr': 24,
    'Mn': 25, 'Fe': 26, 'Co': 27, 'Ni': 28, 'Cu': 29, 'Zn': 30, 'Br': 35,
    'Y': 39, 'Zr': 40, 'Mo': 42, 'Ag': 47, 'I': 53, 'La': 57, 'Ce': 58,
    'Nd': 60, 'Sm': 62, 'Eu': 63, 'Gd': 64, 'Lu': 71, 'Au': 79, 'Hg': 80,
}
try:
    SYMBOL_Z.update((row["Symbol"], number) for number, row in load_elements().items())
except (OSError, ValueError, KeyError):
    # The existing element list still serves the viewer if the reference data is unavailable.
    pass
Z_SYMBOL = {v: k for k, v in SYMBOL_Z.items()}

COLORS = {
    1: '#f5f7fa', 6: '#475569', 7: '#275ccb', 8: '#da3546', 9: '#61a830',
    15: '#e88527', 16: '#eab635', 17: '#389447', 21: '#a99bb6',
    39: '#789cae', 57: '#6e9eba', 71: '#658daf',
}

# VESTA 3.5.8 default element colours, from its elements.ini table.
# Data source: matterviz ELEMENT_COLOR_SCHEMES.Vesta (MIT), credited to
# K. Momma & F. Izumi, VESTA (https://jp-minerals.org/vesta/en/).
VESTA_COLORS = {
    "Ac": (112, 171, 250),
    "Ag": (192, 192, 192),
    "Al": (129, 178, 214),
    "Am": (84, 92, 242),
    "Ar": (207, 254, 196),
    "As": (116, 208, 87),
    "At": (117, 79, 69),
    "Au": (255, 209, 35),
    "B": (31, 162, 15),
    "Ba": (0, 201, 0),
    "Be": (94, 215, 123),
    "Bh": (224, 0, 56),
    "Bi": (158, 79, 181),
    "Bk": (138, 79, 227),
    "Br": (126, 49, 2),
    "C": (76, 76, 76),
    "Ca": (90, 150, 189),
    "Cd": (255, 217, 143),
    "Ce": (255, 255, 199),
    "Cf": (161, 54, 212),
    "Cl": (49, 252, 2),
    "Cm": (120, 92, 227),
    "Co": (0, 0, 175),
    "Cr": (0, 0, 158),
    "Cs": (87, 23, 143),
    "Cu": (34, 71, 220),
    "Db": (209, 0, 79),
    "Dy": (31, 255, 199),
    "Er": (0, 230, 117),
    "Es": (179, 31, 212),
    "Eu": (97, 255, 199),
    "F": (176, 185, 230),
    "Fe": (181, 113, 0),
    "Fm": (179, 31, 186),
    "Fr": (66, 0, 102),
    "Ga": (158, 227, 115),
    "Gd": (69, 255, 199),
    "Ge": (126, 110, 166),
    "H": (255, 204, 204),
    "He": (252, 232, 206),
    "Hf": (77, 194, 255),
    "Hg": (184, 184, 208),
    "Ho": (0, 255, 156),
    "Hs": (230, 0, 46),
    "I": (148, 0, 148),
    "In": (166, 117, 115),
    "Ir": (23, 84, 135),
    "K": (161, 33, 246),
    "Kr": (250, 193, 243),
    "La": (90, 196, 73),
    "Li": (134, 223, 115),
    "Lr": (199, 0, 102),
    "Lu": (0, 171, 36),
    "Md": (179, 13, 166),
    "Mg": (251, 123, 21),
    "Mn": (167, 8, 157),
    "Mo": (84, 181, 181),
    "Mt": (235, 0, 38),
    "N": (176, 185, 230),
    "Na": (249, 220, 60),
    "Nb": (115, 194, 201),
    "Nd": (199, 255, 199),
    "Ne": (254, 55, 181),
    "Ni": (183, 187, 189),
    "No": (189, 13, 135),
    "Np": (0, 128, 255),
    "O": (254, 3, 0),
    "Os": (38, 102, 150),
    "P": (192, 156, 194),
    "Pa": (0, 161, 255),
    "Pb": (87, 89, 97),
    "Pd": (0, 105, 133),
    "Pm": (163, 255, 199),
    "Po": (171, 92, 0),
    "Pr": (217, 255, 199),
    "Pt": (208, 208, 224),
    "Pu": (0, 107, 255),
    "Ra": (0, 125, 0),
    "Rb": (112, 46, 176),
    "Re": (38, 125, 171),
    "Rf": (204, 0, 89),
    "Rh": (10, 125, 140),
    "Rn": (66, 130, 150),
    "Ru": (36, 143, 143),
    "S": (255, 250, 0),
    "Sb": (158, 99, 181),
    "Sc": (181, 99, 171),
    "Se": (154, 239, 15),
    "Sg": (217, 0, 69),
    "Si": (27, 59, 250),
    "Sm": (143, 255, 199),
    "Sn": (154, 142, 185),
    "Sr": (0, 255, 0),
    "Ta": (77, 166, 255),
    "Tb": (48, 255, 199),
    "Tc": (59, 158, 158),
    "Te": (212, 122, 0),
    "Th": (0, 186, 255),
    "Ti": (120, 202, 255),
    "Tl": (166, 84, 77),
    "Tm": (0, 212, 82),
    "U": (0, 143, 255),
    "V": (229, 25, 0),
    "W": (33, 148, 214),
    "Xe": (66, 158, 176),
    "Y": (148, 255, 255),
    "Yb": (0, 191, 56),
    "Zn": (143, 143, 129),
    "Zr": (0, 255, 0),
}

# ChemCraft-style element colours for the molecular viewport on a black canvas.
# C/H/N/O are sampled from the ChemCraft reference screenshot supplied by the user:
#   C base #d500c7 (highlight #ff88f7, shadow #6f0068)
#   H base #00c2d4 (highlight #4bf0ff, shadow #0d596d)
#   N base #d67b27 (highlight #ff9e46, shadow #724318)
#   O base #d52c3a (highlight #ff505e, shadow #741820)
# Other elements follow the same saturated palette; anything absent falls back to COLORS.
CHEMCRAFT_COLORS = {
    "H": "#00c2d4", "C": "#d500c7", "N": "#d67b27", "O": "#d52c3a",
    "B": "#e8938f", "F": "#63d66b", "Si": "#d9b48a", "P": "#b46ade",
    "S": "#e2d23c", "Cl": "#3fc53f", "Br": "#a5482a", "I": "#8f4fbf",
    "Li": "#b48ae0", "Na": "#8f7ae6", "K": "#6f68d8", "Rb": "#5f5ac8", "Cs": "#4f4cb8",
    "Be": "#7ad8a8", "Mg": "#5fc98f", "Ca": "#4ab877", "Sr": "#3aa768", "Ba": "#2f9a5c",
    "Sc": "#9fb6c9", "Ti": "#93a9bd", "V": "#a8b6c4", "Cr": "#9aa8c8",
    "Mn": "#b48ac0", "Fe": "#d08a4a", "Co": "#c27a5a", "Ni": "#6fc2a8",
    "Cu": "#4aa8d8", "Zn": "#8f9fb0", "Y": "#8fa8bf", "Zr": "#8aa0b8",
    "La": "#7ab8d8", "Ce": "#8fc8e0", "Nd": "#9fc0e0", "Sm": "#a8b8d8",
    "Eu": "#b0b0d0", "Gd": "#b8a8c8", "Tb": "#c0a0c0", "Dy": "#c898b8",
    "Ho": "#d090b0", "Er": "#d888a8", "Tm": "#e080a0", "Yb": "#e87898",
    "Lu": "#c2ccd4", "Pt": "#d0c8a8", "Au": "#e8c84a", "Hg": "#a8b8c8",
}

# Distinct, bright colours for ligand outlines on both the black molecule canvas
# and the light crystal canvas.
LIGAND_MARK_COLORS = ("#ffd166", "#4cc9f0", "#80ed99", "#f4978e", "#c77dff",
                      "#ff9f1c", "#43aa8b", "#f15bb5", "#90e0ef")

VIEW_BACKGROUNDS = ((Message("浅蓝"), "#f2f6fc"), (Message("白色"), "#ffffff"), (Message("深色"), "#16243a"))
MOLECULE_STYLES = (("ball", Message("球棍")), ("stick", Message("棒状")), ("wire", Message("线框")))
ATOM_LABELS = (
    ("show_element_labels", "C", Message("元素符号", "Element Symbol")),
    ("show_atom_numbers", "#", Message("原子序号", "Atom Number")),
)
PLAYBACK_SPEEDS = (0.25, 0.5, 1.0, 1.5, 2.0, 4.0)
FRAME_INTERVAL_MS = 140
TEXT_FILE_EXTENSIONS = (".log", ".out", ".xyz", ".fchk", ".fch", ".gjf")
MOLECULE_FILE_EXTENSIONS = molecules.EXTENSIONS
CUBE_FILE_EXTENSIONS = (".cube", ".cub")
SUPPORTED_FILE_LABELS = Message("log、out、xyz、fchk、mol2、sdf、gjf、cif、cube",
                                "log, out, xyz, fchk, mol2, sdf, gjf, cif and cube")
OPEN_FILE_EXTENSIONS = (TEXT_FILE_EXTENSIONS + MOLECULE_FILE_EXTENSIONS + materials.EXTENSIONS
                        + CUBE_FILE_EXTENSIONS + crystal_files.EXTENSIONS + crystal_files.GRID_EXTENSIONS
                        + (view_file.EXTENSION,))
OPEN_FILE_FILTER = Message(
    "所有文件 (*.*);;晶体与材料 (*.cif *.vesta *.vst *.xsf *.axsf *.vasp POSCAR* CONTCAR* XDATCAR* OUTCAR* vasprun*.xml *.poscar *.contcar *.xdatcar *.outcar *.xsd *.xtd *.car *.arc);;分子与计算结果 (*.log *.out *.xyz *.fchk *.fch *.mol *.mol2 *.sdf *.pdb *.gjf *.cube *.cub *.cvview)",
    "All files (*.*);;Crystals (*.cif *.vesta *.vst *.xsf *.axsf *.vasp POSCAR* CONTCAR* XDATCAR* OUTCAR* vasprun*.xml *.poscar *.contcar *.xdatcar *.outcar *.xsd *.xtd *.car *.arc);;Molecules and results (*.log *.out *.xyz *.fchk *.fch *.mol *.mol2 *.sdf *.pdb *.gjf *.cube *.cub *.cvview)",
)
MANUAL_FILE_NAME = "ChemView_使用说明书.html"

def ui_label(text, role):
    label = text_widget(QLabel, text)
    label.setTextFormat(Qt.TextFormat.PlainText)
    label.setProperty("role", role)
    return label


def workspace_card(card_type=QFrame):
    card = card_type()
    card.setProperty("workspaceCard", True)
    layout = QVBoxLayout(card)
    layout.setContentsMargins(13, 11, 13, 11)
    layout.setSpacing(9)
    return card, layout


def centered_message(text):
    label = ui_label(text, "muted")
    label.setAlignment(Qt.AlignmentFlag.AlignCenter)
    label.setWordWrap(True)
    label.setMargin(16)
    return label


class StructureDropCard(QFrame):
    filesDropped = Signal(list)
    sizeChanged = Signal()

    def __init__(self):
        super().__init__()
        self.setAcceptDrops(True)
        self.setProperty("dragActive", False)

    @staticmethod
    def dropped_paths(event):
        if not event.possibleActions() & Qt.DropAction.CopyAction:
            return []
        paths = (url.toLocalFile() for url in event.mimeData().urls() if url.isLocalFile())
        return [path for path in paths if os.path.splitext(path)[1].lower() in OPEN_FILE_EXTENSIONS
                or materials.file_kind(path)]

    def resizeEvent(self, event):
        super().resizeEvent(event)
        self.sizeChanged.emit()

    def highlight_drop(self, active):
        if self.property("dragActive") != active:
            self.setProperty("dragActive", active)
            self.style().unpolish(self)
            self.style().polish(self)
            self.update()

    def dragEnterEvent(self, event):
        self.highlight_drop(bool(self.dropped_paths(event)))
        self.dragMoveEvent(event)

    def dragMoveEvent(self, event):
        if self.property("dragActive") and event.possibleActions() & Qt.DropAction.CopyAction:
            event.setDropAction(Qt.DropAction.CopyAction)
            event.accept()
        else:
            event.ignore()

    def dragLeaveEvent(self, event):
        self.highlight_drop(False)
        event.accept()

    def dropEvent(self, event):
        self.highlight_drop(False)
        paths = self.dropped_paths(event)
        if not paths:
            event.ignore()
            return
        event.setDropAction(Qt.DropAction.CopyAction)
        event.accept()
        self.filesDropped.emit(paths)


NUM = r"[-+]?\d*\.?\d+(?:[DdEe][-+]?\d+)?"
ATOM_RE = re.compile(
    r"^\s*(\d+)\s+(-?\d+)\s+(-?\d+)\s+(" + NUM + r")\s+(" + NUM + r")\s+(" + NUM + r")\s*$")
SCF_RE = re.compile(r"SCF Done:\s+E\([^)]*\)\s*=\s*(" + NUM + r")")
SCF_DONE_RE = re.compile(
    r"SCF Done:\s+E\((?P<method>[^)]*)\)\s*=\s*(?P<energy>" + NUM +
    r")\s+A\.U\.\s+after\s+(?P<cycles>\d+)\s+cycles?", re.I)
DIR_RE = re.compile(r"Point Number\s+(\d+)\s+in\s+(FORWARD|REVERSE)\s+path direction")
FREQ_RE = audit.FREQUENCY_LINE
IR_RE = re.compile(r"IR\s+Inten(?:sities)?\s*(?:\([^)]*\))?\s*--\s+(.*)", re.I)
CHARGE_RE = re.compile(r"Charge =\s*(-?\d+)\s+Multiplicity =\s*(\d+)")
STOICH_RE = re.compile(r"Stoichiometry\s+(\S+)")
FORCE_LINE_RE = re.compile(
    r"^\s*(Cartesian|Internal)\s+Forces:\s+Max\s+(" + NUM + r")\s+RMS\s+(" + NUM + r")", re.I)
CONV_ROW_RE = re.compile(
    r"^\s*(Maximum|RMS)\s+(Force|Displacement)\s+(" + NUM + r")\s+(" + NUM +
    r")\s+(YES|NO)\b", re.I)
PREDICTED_RE = re.compile(r"Predicted change in Energy\s*=\s*(" + NUM + r")", re.I)
DEBYE_PER_AU = 2.541746473
ORCA_ATOM_RE = re.compile(
    r"^\s*(?:\d+\s+)?([A-Za-z]{1,2})\s+(" + NUM + r")\s+(" + NUM + r")\s+(" + NUM + r")\s*$")
ORCA_E_RE = re.compile(r"FINAL SINGLE POINT ENERGY\s+(" + NUM + r")")

THERMO_LABELS = [
    ("ZPE", "Zero-point correction="),
    ("E_thermal_corr", "Thermal correction to Energy="),
    ("H_thermal_corr", "Thermal correction to Enthalpy="),
    ("G_thermal_corr", "Thermal correction to Gibbs Free Energy="),
    ("E_ZPE", "Sum of electronic and zero-point Energies="),
    ("E_thermal", "Sum of electronic and thermal Energies="),
    ("H_thermal", "Sum of electronic and thermal Enthalpies="),
    ("G_thermal", "Sum of electronic and thermal Free Energies="),
]
THERMO_NAMES = {
    "ZPE": Message("零点能校正"),
    "E_thermal_corr": Message("热能校正 E"),
    "H_thermal_corr": Message("热能校正 H"),
    "G_thermal_corr": Message("热能校正 G"),
    "E_ZPE": Message("电子 + ZPE"),
    "E_thermal": Message("电子 + 热能 E"),
    "H_thermal": Message("电子 + 热能 H"),
    "G_thermal": Message("电子 + 热能 G"),
}



def to_float(text):
    return float(str(text).strip().replace('D', 'E').replace('d', 'e'))


def z_from_symbol(sym):
    sym = sym.strip()
    if sym.isdigit():
        return int(sym)
    if sym in SYMBOL_Z:
        return SYMBOL_Z[sym]
    cap = sym[:1].upper() + sym[1:].lower()
    return SYMBOL_Z.get(cap, 0)


import chemview_interact as interact


def make_bonds(atoms):
    n = len(atoms)
    if n < 2:
        return []
    if n > 1000 or any(a[0]<=0 for a in atoms):
        return audit.spatial_bonds(atoms,RADII)
    xyz = np.asarray(atoms, dtype=float)[:, 1:4]
    radii = np.asarray([RADII.get(atom[0], .9) for atom in atoms])
    indices = np.arange(n)
    bonds = []
    for start in range(0, n, 64):
        end = min(start + 64, n)
        dx, dy, dz = (xyz[start:end, axis, None] - xyz[None, :, axis] for axis in range(3))
        distances = np.sqrt(dx * dx + dy * dy + dz * dz)
        cutoff = 1.22 * (radii[start:end, None] + radii[None, :])
        i, j = np.nonzero((indices[start:end, None] < indices) & (distances > .40) & (distances < cutoff))
        bonds.extend(np.column_stack((i + start, j)).tolist())
    return bonds


def line_of(text, pos):
    return text.count("\n", 0, pos) + 1


def parse_thermo(text, line_offset=0):
    result = {}
    for key, label in THERMO_LABELS:
        pattern = re.escape(label) + r"\s*(" + NUM + r")"
        found = list(re.finditer(pattern, text))
        if found:
            m = found[-1]
            result[key] = {"value": to_float(m.group(1)), "line": line_offset + line_of(text, m.start())}
    return result


def parse_abstract(text):
    """Read the compact job summary shown in Chemcraft's Abstract tab."""
    lines = text.splitlines()
    scf = []
    for index, raw in enumerate(lines):
        match = SCF_DONE_RE.search(raw)
        if match:
            scf.append({
                "method": match.group("method"),
                "energy": to_float(match.group("energy")),
                "cycles": int(match.group("cycles")),
                "line": index + 1,
            })

    forces = []
    for index, raw in enumerate(lines):
        match = FORCE_LINE_RE.match(raw)
        if match:
            forces.append({
                "kind": match.group(1).capitalize(),
                "max": to_float(match.group(2)),
                "rms": to_float(match.group(3)),
                "line": index + 1,
            })

    convergence = []
    current = []
    for index, raw in enumerate(lines):
        match = CONV_ROW_RE.match(raw)
        if match:
            prefix = "RMS" if match.group(1).lower() == "rms" else "Maximum"
            current.append({
                "item": "%s %s" % (prefix, match.group(2)),
                "value": to_float(match.group(3)),
                "threshold": to_float(match.group(4)),
                "converged": match.group(5).upper() == "YES",
                "line": index + 1,
            })
            if len(current) == 4:
                convergence.append(current)
                current = []
        elif current and raw.strip() and not PREDICTED_RE.search(raw):
            current = []

    predicted = None
    for index, raw in enumerate(lines):
        match = PREDICTED_RE.search(raw)
        if match:
            predicted = {"value": to_float(match.group(1)), "line": index + 1}

    dipole = ce.parse_dipole(text)
    if dipole:
        for index, raw in enumerate(lines):
            if re.search(r"Dipole moment", raw, re.I):
                dipole["line"] = index + 1
                break
    return {
        "scf": scf[-1] if scf else None,
        "dipole": dipole,
        "cartesian": next((f for f in reversed(forces)
                           if f["kind"] == "Cartesian"), None),
        "internal": next((f for f in reversed(forces)
                          if f["kind"] == "Internal"), None),
        "convergence": convergence[-1] if convergence else [],
        "predicted": predicted,
    }


def parse_mode_block(lines, freq_idx, n_modes):
    vecs = [[] for _ in range(n_modes)]
    header = None
    for j in range(freq_idx + 1, min(freq_idx + 12, len(lines))):
        if FREQ_RE.match(lines[j]):
            break
        if re.search(r"Atom\s+AN", lines[j], re.I):
            header = j
            break
    if header is None:
        return vecs
    for j in range(header + 1, len(lines)):
        raw = lines[j]
        parts = raw.split()
        if len(parts) < 2 + 3 * n_modes:
            break
        if not parts[0].isdigit() or not parts[1].isdigit():
            break
        try:
            nums = [to_float(v) for v in parts[2:2 + 3 * n_modes]]
        except ValueError:
            break
        for k in range(n_modes):
            vecs[k].append(tuple(nums[k * 3:k * 3 + 3]))
    return vecs


def parse_frequencies(text, line_offset=0):
    lines = text.splitlines()
    rows = []
    for i, raw in enumerate(lines):
        m = FREQ_RE.search(raw)
        if not m:
            continue
        try:
            vals = [to_float(v) for v in m.group(1).split()]
        except ValueError:
            continue
        irs = []
        for j in range(i + 1, min(i + 8, len(lines))):
            if FREQ_RE.match(lines[j]):
                break
            im = IR_RE.search(lines[j])
            if im:
                try:
                    irs = [to_float(v) for v in im.group(1).split()]
                except ValueError:
                    irs = []
                break
        disps = parse_mode_block(lines, i, len(vals))
        for k, freq in enumerate(vals):
            rows.append({
                "index": len(rows) + 1,
                "freq": freq,
                "ir": irs[k] if k < len(irs) else None,
                "imag": freq < 0,
                "line": line_offset + i + 1,
                "disp": disps[k] if k < len(disps) else [],
            })
    return rows


def common_meta(lines):
    method = ""
    for i, line in enumerate(lines[:250]):
        if re.match(r"^\s*#p?\s", line):
            parts = [line.strip()]
            for nxt in lines[i + 1:i + 12]:
                if re.match(r"^\s*-{6,}\s*$", nxt):
                    break
                parts.append(nxt.strip())
            method = " ".join(parts)
            break
    cm = CHARGE_RE.search("\n".join(lines[:800]))
    charge, mult = (int(cm.group(1)), int(cm.group(2))) if cm else (None, None)
    sm = STOICH_RE.search("\n".join(lines[:800]))
    stoich = sm.group(1) if sm else ""
    return method, charge, mult, stoich


def extract_orientations(lines, boundaries=()):
    # The preferred orientation can change from one Link1 job to the next.
    starts, lo = [], 0
    for hi in [*boundaries, len(lines)]:
        inputs = [i for i in range(lo, hi) if "Input orientation:" in lines[i]]
        starts.extend(inputs or [i for i in range(lo, hi) if "Standard orientation:" in lines[i]])
        lo = hi + 1
    return starts


def parse_gaussian(text, name):
    lines = text.splitlines()
    method, charge, mult, stoich = common_meta(lines)
    has_irc = any(DIR_RE.search(line) for line in lines)
    frames = []
    boundaries=[i for i,line in enumerate(lines) if audit._START.match(line) or
                "Normal termination of Gaussian" in line or "Error termination" in line]
    starts = extract_orientations(lines, boundaries)
    import bisect
    for k, start in enumerate(starts):
        atoms = [[int(m[2]), to_float(m[4]), to_float(m[5]), to_float(m[6])]
                 for _, m in result_reader.table_lines(lines, start + 1, ATOM_RE.fullmatch)]
        if not atoms:
            continue
        probes=[a[1:] for a in atoms if a[0]==0]
        source_ids=[i+1 for i,a in enumerate(atoms) if a[0]>0] if any(a[0]<=0 for a in atoms) else None
        if source_ids is not None:
            atoms=[a for a in atoms if a[0]>0]
        if not atoms:
            continue
        job=bisect.bisect_right(boundaries,start)
        end = starts[k + 1] if k + 1 < len(starts) else len(lines)
        if job<len(boundaries):
            end=min(end,boundaries[job])
        energy, scf_line = None, None
        for j in range(start, end):
            sm = SCF_RE.search(lines[j])
            if sm:
                energy = to_float(sm.group(1))
                scf_line = j + 1
                break
        reused = False
        if energy is None and frames and frames[-1]["segment"]==job and frames[-1]["atoms"]==atoms and frames[-1].get("probes")==probes:
            energy,scf_line=frames[-1]["energy"],frames[-1]["scfLine"]
            reused=energy is not None
        label = ("TS (point 0)" if (k == 0 and has_irc) else
                 ("final geometry" if (k == len(starts) - 1 and has_irc)
                  else "Step %d" % (k + 1)))
        for line in reversed(lines[max(0, start - 30):start]):
            dm = DIR_RE.search(line)
            if dm:
                p = int(dm.group(1))
                label = ("forward point %d" % p if dm.group(2) == "FORWARD"
                         else "reverse point %d" % p)
                break
        frames.append({
            "label": label,
            "energy": energy, "segment":job, "energy_repeated":reused,
            "probes":probes, "source_indices":source_ids,
            "scfLine": scf_line,
            "line": start + 1,
            "atoms": atoms,
            "bonds": make_bonds(atoms),
        })
    default = len(frames) - 1
    for i, frame in enumerate(frames):
        if "point 0" in frame["label"].lower():
            default = i
            break
    endings = list(re.finditer(r"^\s*(Normal termination of Gaussian[^\n]*|Error termination[^\n]*)",
                              text, re.MULTILINE))
    scf = ce.scf_segments(text)
    last_start,exit_flag = audit.last_segment(text)
    if last_start:
        final_lines=text[last_start:].splitlines()[:1000]
        final_header="\n".join(final_lines)
        cm=CHARGE_RE.search(final_header)
        charge,mult=(int(cm[1]),int(cm[2])) if cm else (None,None)
        st=STOICH_RE.search(final_header)
        stoich=st[1] if st else ""
        route=next((i for i,l in enumerate(final_lines) if re.match(r"^\s*#[pnt]?\s",l,re.I)),None)
        if route is not None:
            parts=[]
            for line in final_lines[route:route+12]:
                if not line.strip() or line.strip().startswith("-----"):break
                parts.append(line.strip())
            method=" ".join(parts)
    thermo = parse_thermo(text[last_start:], line_of(text, last_start) - 1)
    source = audit.gaussian_frequency_block(text)
    freq_rows, freq_frame, freq_thermo = [], None, {}
    if source:
        table = text[source.start:source.end]
        freq_rows = parse_frequencies(table, source.line - 1)
        if freq_rows:
            span = (freq_rows[0]["line"], freq_rows[-1]["line"])
            freq_frame, = result_reader.geometry_by_log_ranges(lines, frames, [span])
            if freq_frame is not None and frames[freq_frame]["line"] < line_of(text, source.job_start):
                freq_frame = None
            if source.normal and source.start < last_start:
                # Keep the earlier table separate from the final job's energy.
                freq_thermo = parse_thermo(table, source.line - 1)
    return {
        "unfinished":exit_flag is not True,
        "name": name, "type": "Gaussian log", "method": method, "charge": charge,
        "mult": mult, "stoich": stoich,
        "freqRows": freq_rows, "freqs": [r["freq"] for r in freq_rows],
        "freqFrame": freq_frame, "freqNormal": bool(source and source.normal),
        "freqThermo": freq_thermo,
        "thermo": thermo, "frames": frames, "defaultFrame": max(0, default),
        "orbitals": ce.parse_orbital_energies(text),
        "scfSegments": [points for points, _, _ in scf],
        "scfFrames": result_reader.geometry_by_log_ranges(lines, frames, [(start, end) for _, start, end in scf]),
        "dipole": ce.parse_dipole(text),
        "abstract": parse_abstract(text),
        "excited": ce.parse_excited_states(text),
        "termination": (endings[-1][1].strip(), line_of(text, endings[-1].start(1))) if endings else None,
    }


def parse_orca(text, name):
    lines = text.splitlines()
    starts = [i for i, line in enumerate(lines)
              if "CARTESIAN COORDINATES (ANGSTROEM)" in line]
    frames = []
    for k, start in enumerate(starts):
        atoms = []
        for row in range(start+1,starts[k+1] if k+1<len(starts) else len(lines)):
            line=lines[row]
            if not line.strip():
                if atoms:
                    break
                continue
            m = ORCA_ATOM_RE.match(line)
            if m:
                z = z_from_symbol(m.group(1))
                if z:
                    atoms.append([z, *[to_float(value) for value in m.groups()[1:]]])
            elif atoms:
                break
        if atoms:
            end = starts[k + 1] if k + 1 < len(starts) else len(lines)
            energy, energy_line = next(((to_float(match[1]), i + 1)
                                        for i in range(end - 1, start, -1)
                                        if (match := ORCA_E_RE.search(lines[i]))), (None, None))
            frames.append({
                "label": "ORCA geometry %d" % (k + 1),
                "energy": energy, "scfLine": energy_line, "line": start + 1,
                "atoms": atoms, "bonds": make_bonds(atoms),
            })
    from chemview_research import parse_job
    job=parse_job(name,text)
    return {
        "name": name, "type": "ORCA out", "method": job.method, "charge":job.charge,"mult":job.mult,
        "stoich": "", "freqRows": [], "freqs": job.freqs, "thermo": {}, "frames": frames,
        "defaultFrame": max(0, len(frames) - 1), "orbitals": {},
        "scfSegments": [], "dipole": None, "excited": [], "abstract": {},
    }


def parse_xyz(text, name):
    lines = text.splitlines()
    frames = []
    i = 0
    while i < len(lines):
        first = lines[i].strip()
        if not first:
            i += 1
            continue
        if not re.fullmatch(r"\d+", first):
            i += 1
            continue
        n = int(first)
        i += 1
        comment = lines[i].strip() if i < len(lines) else ""
        lattice = re.search(r'\bLattice="([^"]+)"', comment)
        cell = None
        if lattice:
            values = [to_float(value) for value in lattice[1].split()]
            if len(values) != 9:
                raise ValueError(Message("XYZ 晶胞需要 9 个数值。", "The XYZ lattice requires nine values."))
            cell = materials.valid_cell([values[j:j+3] for j in range(0, 9, 3)]).tolist()
        i += 1
        atoms = []
        for _ in range(n):
            if i >= len(lines):
                break
            parts = lines[i].split()
            i += 1
            if len(parts) < 4:
                continue
            z = z_from_symbol(parts[0])
            if not z:
                continue
            try:
                coords = [to_float(p) for p in (parts[1:4] if cell else parts[-3:])]
            except ValueError:
                continue
            atoms.append([z, *coords])
        if atoms:
            em = re.search(r"E(?:nergy)?\s*=\s*(" + NUM + r")", comment)
            frames.append({
                "label": comment or "Step %d" % (len(frames) + 1),
                "energy": to_float(em.group(1)) if em else None,
                "scfLine": None, "line": 1, "atoms": atoms,
                "bonds": [] if cell else make_bonds(atoms),
            })
            if cell:
                frames[-1]["cell"] = cell
    return {
        "name": name, "type": "XYZ", "method": "", "charge": None, "mult": None,
        "stoich": "", "freqRows": [], "freqs": [], "thermo": {}, "frames": frames,
        "defaultFrame": 0, "orbitals": {}, "scfSegments": [],
        "dipole": None, "excited": [],
    }


def gaussian_connectivity(lines, atom_count):
    pairs = {}
    for a, line in enumerate(lines[:atom_count]):
        fields = line.split()
        if not fields or fields[0] != str(a + 1) or len(fields) % 2 != 1:
            return None
        for index in range(1, len(fields), 2):
            try:
                b = int(fields[index]) - 1
                value = to_float(fields[index + 1])
            except ValueError:
                return None
            if not 0 <= b < atom_count or a == b or not math.isfinite(value) or value < 0:
                return None
            if value:
                order = {1.5: SOLID_DASH, 2.0: 2, 3.0: 3}.get(value, DASHED if value < 1 else 1)
                pairs[min(a, b), max(a, b)] = order
    return pairs if len(lines) >= atom_count else None


def parse_gjf(text, name):
    lines = text.splitlines()
    method = ""
    charge, mult = 0, 1
    atom_start = 0
    charge_line = re.compile(r"^\s*(-?\d+)\s+(\d+)\s*$")
    for i, line in enumerate(lines):
        route = re.match(r"^\s*#\s*[pP]?\s*(.*)$", line)
        if route:
            words = [route.group(1).strip()]
            j = i + 1
            while (j < len(lines) and lines[j].strip()
                   and not charge_line.match(lines[j])):
                words.append(lines[j].strip())
                j += 1
            method = "# " + " ".join(word for word in words if word)
        cm = charge_line.match(line)
        if cm:
            charge, mult = int(cm.group(1)), int(cm.group(2))
            atom_start = i + 1
            break
    atoms = []
    atom_end = len(lines)
    for index, line in enumerate(lines[atom_start:], atom_start):
        if not line.strip():
            if atoms:
                atom_end = index
                break
            continue
        parts = line.split()
        if len(parts) < 4:
            continue
        sym = re.match(r"[A-Za-z]+", parts[0])
        if not sym:
            continue
        z = z_from_symbol(sym.group(0))
        if not z:
            continue
        nums = []
        for token in parts[1:]:
            try:
                nums.append(to_float(token))
            except ValueError:
                pass
        if len(nums) < 3:
            continue
        # Prefer Gaussian's freeze flag immediately after the atom label.
        # Also accept the trailing flag used by older imported geometries.
        if len(nums) == 4 and parts[1] in ("-1", "0", "1"):
            coords = nums[1:]
        elif len(nums) == 4 and parts[-1] in ("-1", "0", "1"):
            coords = nums[:3]
        else:
            coords = nums[-3:]
        if all(math.isfinite(v) for v in coords):
            atoms.append([z, *coords])
    frames = []
    if atoms:
        frames.append({"label": Message("输入结构", "Input geometry"), "energy": None,
                       "scfLine": None, "line": 1,
                       "atoms": atoms, "bonds": make_bonds(atoms)})
        if re.search(r"\bgeom\s*=\s*(?:connectivity\b|\([^)]*\bconnectivity\b)", method, re.I):
            rest = lines[atom_end:]
            start = next((i for i, line in enumerate(rest) if line.strip()), len(rest))
            pairs = gaussian_connectivity(rest[start:], len(atoms))
            if pairs is not None:
                frames[0]["bonds"] = [list(pair) for pair in pairs]
                frames[0]["bond_orders"] = [[a, b, order] for (a, b), order in pairs.items() if order != 1]
    return {
        "name": name, "type": "Gaussian input (gjf)", "method": method,
        "charge": charge, "mult": mult, "stoich": "", "freqRows": [],
        "freqs": [], "thermo": {}, "frames": frames, "defaultFrame": 0,
        "orbitals": {}, "scfSegments": [], "dipole": None, "excited": [],
    }


def parse_fchk(text, name):
    keys = ["Atomic numbers", "Current cartesian coordinates", "Charge", "Multiplicity",
            "Total Energy", "SCF Energy", "Mulliken Charges", "Dipole Moment"]
    records = result_reader.fchk_records(text, keys)
    numbers, _ = records.get("Atomic numbers", ([], None))
    positions, line = records.get("Current cartesian coordinates", ([], None))
    if not numbers or len(positions) != 3 * len(numbers):
        raise ValueError(Message("格式化检查点缺少完整的原子序数或笛卡尔坐标。"))
    atoms = [[z, *[component * ce.BOHR_TO_ANG for component in positions[3*i:3*i + 3]]]
             for i, z in enumerate(numbers)]
    energy, energy_line = records.get("Total Energy", records.get("SCF Energy", (None, None)))
    charges, charge_line = records.get("Mulliken Charges", ([], None))
    blocks = []
    if len(charges) == len(atoms):
        blocks.append(("Mulliken", charge_line,
                       [(i, Z_SYMBOL.get(z, str(z)), value, charge_line)
                        for i, (z, value) in enumerate(zip(numbers, charges), 1)]))
    frame = {"label": Message("检查点结构"), "energy": energy, "scfLine": energy_line,
             "line": line, "atoms": atoms, "bonds": make_bonds(atoms)}
    lines = text.splitlines()
    dipole_values, dipole_line = records.get("Dipole Moment", ([], None))
    dipole = None
    if len(dipole_values) >= 3:
        dipole = {
            "x": dipole_values[0] * DEBYE_PER_AU,
            "y": dipole_values[1] * DEBYE_PER_AU,
            "z": dipole_values[2] * DEBYE_PER_AU,
            "tot": math.sqrt(sum(value * value for value in dipole_values[:3])) * DEBYE_PER_AU,
            "line": dipole_line,
        }
    abstract = {
        "scf": ({"method": lines[1].strip() if len(lines) > 1 else "",
                 "energy": energy, "cycles": None, "line": energy_line}
                if energy is not None else None),
        "dipole": dipole,
    }
    return {
        "name": name, "type": "Gaussian fchk", "method": lines[1].strip() if len(lines) > 1 else "",
        "charge": records.get("Charge", (None, None))[0],
        "mult": records.get("Multiplicity", (None, None))[0],
        "frames": [frame], "defaultFrame": 0, "charge_blocks": blocks,
        "dipole": dipole, "abstract": abstract,
    }


def parse_ampac(text, name):
    frames = []
    lines = text.splitlines()
    for i, line in enumerate(lines):
        if not line.strip().upper().startswith("CARTESIAN COORDINATES"):
            continue
        atoms = []
        for _, match in result_reader.table_lines(lines, i + 1, ORCA_ATOM_RE.fullmatch):
            z = z_from_symbol(match[1])
            if z:
                atoms.append([z, *[to_float(value) for value in match.groups()[1:]]])
        if atoms:
            frames.append({"label": Message("AMPAC 结构 %d") % (len(frames) + 1),
                           "energy": None, "scfLine": None, "line": i + 1,
                           "atoms": atoms, "bonds": make_bonds(atoms)})
    return {"name": name, "type": "AMPAC", "frames": frames,
            "defaultFrame": max(0, len(frames) - 1), "charge": None, "mult": None}


def parse_content(text, name):
    ext = os.path.splitext(name)[1].lower()
    if ext in crystal_files.EXTENSIONS:
        return crystal_files.read(text, name, z_from_symbol, make_bonds, parse_content)
    if ext == ".cif":
        parsed = crystal.read_cif(text, name, make_bonds)
        if parsed is not None:
            return parsed
    if ext not in TEXT_FILE_EXTENSIONS + MOLECULE_FILE_EXTENSIONS + CUBE_FILE_EXTENSIONS:
        kind = materials.file_kind(name)
        if kind:
            try:
                return materials.read_materials(text, name, kind, z_from_symbol, Z_SYMBOL, make_bonds)
            except (IndexError, KeyError, materials.ET.ParseError, OverflowError) as exc:
                raise ValueError(Message("材料文件格式错误或不完整。", "Invalid or incomplete materials file.")) from exc
    if ext not in OPEN_FILE_EXTENSIONS or ext == view_file.EXTENSION:
        raise ValueError(Message(
            "无法识别文件格式 %s。请检查文件名和文件内容。",
            "Unknown format %s. Check the filename and file contents."
        ) % (ext or Message("无扩展名", "no extension")))
    if ext in CUBE_FILE_EXTENSIONS:
        cube = ce.parse_cube(name, text=text, name=os.path.basename(str(name)))
        identify_orbital_cube(cube)
        atoms = cube["atoms"]
        frame = {"label": cube["comment"] or Message("Cube 结构", "Cube geometry"),
                 "energy": None, "scfLine": None, "line": 1,
                 "atoms": atoms, "bonds": make_bonds(atoms)}
        return {"name": name, "type": "Gaussian cube", "method": "", "charge": None,
                "mult": None, "frames": [frame], "defaultFrame": 0, "freqRows": [],
                "freqs": [], "thermo": {}, "cube": cube, "orbitals": {},
                "scfSegments": [], "dipole": None, "excited": []}
    if ext == ".xyz":
        return parse_xyz(text, name)
    if ext == ".gjf":
        return parse_gjf(text, name)
    if ext in (".fch", ".fchk"):
        return parse_fchk(text, name)
    if ext in MOLECULE_FILE_EXTENSIONS:
        try:
            return molecules.read_molecule(text, name, z_from_symbol, Z_SYMBOL, make_bonds)
        except (ValueError, IndexError) as exc:
            raise ValueError(error_text(exc)) from exc
    head = "\n".join(text.splitlines()[:250]).upper()
    if re.search(r"^\s*(?:\*+\s*)?AMPAC\b", head, re.MULTILINE):
        return parse_ampac(text, name)
    if 'CARTESIAN COORDINATES (ANGSTROEM)' in text and ('ORCA' in head or 'FINAL SINGLE POINT ENERGY' in text or 'O   R   C   A' in head):
        return parse_orca(text, name)
    return parse_gaussian(text, name)


def lighten(color, t):
    return QColor(int(color.red() + (255 - color.red()) * t),
                  int(color.green() + (255 - color.green()) * t),
                  int(color.blue() + (255 - color.blue()) * t))


def coords(atom):
    if len(atom) == 3:
        return (atom[0], atom[1], atom[2])
    return (atom[1], atom[2], atom[3])


def distance(a, b):
    pa, pb = coords(a), coords(b)
    return math.sqrt(sum((pa[i] - pb[i]) ** 2 for i in range(3)))


def angle_deg(a, b, c):
    pa, pb, pc = coords(a), coords(b), coords(c)
    v1 = [pa[i] - pb[i] for i in range(3)]
    v2 = [pc[i] - pb[i] for i in range(3)]
    n1 = math.sqrt(sum(v * v for v in v1))
    n2 = math.sqrt(sum(v * v for v in v2))
    if n1 < 1e-10 or n2 < 1e-10:
        return None
    cosv = sum(v1[i] * v2[i] for i in range(3)) / (n1 * n2)
    return math.degrees(math.acos(max(-1.0, min(1.0, cosv))))


def dihedral_deg(a, b, c, d):
    pa, pb, pc, pd = coords(a), coords(b), coords(c), coords(d)
    b0 = [pa[i] - pb[i] for i in range(3)]
    b1 = [pc[i] - pb[i] for i in range(3)]
    b2 = [pd[i] - pc[i] for i in range(3)]
    n1 = math.sqrt(sum(v * v for v in b1))
    if n1 < 1e-10:
        return None
    b1 = [v / n1 for v in b1]
    dot0 = sum(b0[i] * b1[i] for i in range(3))
    dot2 = sum(b2[i] * b1[i] for i in range(3))
    v = [b0[i] - dot0 * b1[i] for i in range(3)]
    w = [b2[i] - dot2 * b1[i] for i in range(3)]
    if min(math.hypot(*v), math.hypot(*w)) < 1e-10:
        return None
    x = sum(v[i] * w[i] for i in range(3))
    cross = [b1[1] * v[2] - b1[2] * v[1],
             b1[2] * v[0] - b1[0] * v[2],
             b1[0] * v[1] - b1[1] * v[0]]
    y = sum(cross[i] * w[i] for i in range(3))
    return math.degrees(math.atan2(y, x))


def measurement_value(atoms, indices):
    measure = {2: distance, 3: angle_deg, 4: dihedral_deg}[len(indices)]
    return measure(*(atoms[i] for i in indices))


def measurement_text(atoms, indices, *, reference=None):
    value = measurement_value(atoms, indices)
    if reference is None:
        reference = "–".join(str(i + 1) for i in indices)
    result = "—" if value is None else (f"{value:.4f} Å" if len(indices) == 2 else f"{value:.2f}°")
    return f"{reference}  ·  {result}" if reference else result


def identify_orbital_cube(cube):
    """Apply the same field test to standalone cubes and overlays."""
    if cube.get("field") or not cube.get("dataset_ids"):
        return
    label = (cube.get("comment", "") + " " + cube.get("name", "")).replace("_", " ")
    if re.search(r"(?i)\b(?:orbitals?|MO|HOMO|LUMO)\d*\b", label):
        cube["field"] = "orbital"


def surface_key(cube, dataset, level, detail, positive, negative, esp):
    if cube is None:
        return None
    data = cube["data"]
    dataset = min(dataset, data.shape[0] - 1)
    orbital = cube.get("field") == "orbital" and esp is None
    detail = max(96, detail) if orbital else detail
    stride = max(1, math.ceil((max(data[dataset].shape) - 1) / (detail - 1)))
    return dataset, level, stride, orbital, positive, negative, id(esp)


def make_surface(cube, dataset, level, detail, positive, negative, esp):
    key = surface_key(cube, dataset, level, detail, positive, negative, esp)
    if key is None:
        return None, [], None, (), None, 0.0
    dataset, level, stride, orbital, positive, negative, _ = key
    grid = cube["data"][dataset][::stride, ::stride, ::stride]
    origin, steps = cube["origin"], cube["steps"] * stride
    triangles = iso_jobs.extract(grid, origin, steps, level, positive, negative)
    if not triangles:
        return key, triangles, None, (), None, 0.0
    if orbital:
        return key, triangles, surface_mesh(triangles, grid, origin, steps), (), None, 0.0
    vertices = triangles.vertices
    normals = np.cross(vertices[:, 1] - vertices[:, 0], vertices[:, 2] - vertices[:, 0])
    lengths = np.linalg.norm(normals, axis=1)
    lengths[lengths == 0] = 1
    normals = normals / lengths[:, None]
    values, bound = None, 0.0
    if esp is not None:
        values = ce.sample_cube(esp, vertices.mean(axis=1))
        finite = values[np.isfinite(values)]
        bound = float(np.max(np.abs(finite))) if finite.size else 0.0
    return key, triangles, None, normals, values, bound


class MolView(QWidget):
    link_selection = True
    selectionChanged = Signal(list)
    ligandPicked = Signal(object)
    hoverChanged = Signal(int)
    cameraChanged = Signal()

    def __init__(self, *, pick_atoms=True):
        super().__init__()
        self.pick_atoms = pick_atoms
        self.frames = []
        self.idx = 0
        self.drag_button = Qt.MouseButton.NoButton
        self.moved = False
        self.last = QPointF(0, 0)
        self.press_at = QPointF(0, 0)
        self.press_mods = Qt.KeyboardModifier.NoModifier
        self.show_element_labels = False
        self.show_atom_numbers = False
        self.show_axes = False
        self.vesta_view = False
        self.chemcraft_view = True
        self.ligand_hits = []
        self.ligand_focus = None
        self.ligand_boxes = []
        self.pre_focus_pan = None
        self.ligand_mark_keys = None  # None = mark every recognised fragment
        self.shown_hydrogens = set()
        self.show_cell = True
        self.crystal_layers = []
        self._background = None
        self.use_skin_image = False
        self.molecule_style = "ball"
        self.atom_styles = {}
        self.bond_overrides = {}
        self._automatic_bond_orders = {}
        self.measurements = []
        interact.reset(self)
        self.charge_overlay = None
        self.cavity_overlay = None
        self.aim_overlay = None
        self.aim_paths = ()
        self.show_atoms = True
        self.hide_hydrogens = False
        self.show_cp_labels = False
        self.selected = []
        self._pts = []
        self._atom_radii = []
        self.cube = None
        self.cube_frame = None
        self.esp_cube = None
        self.esp_values = None
        self.esp_range = 0.0
        self.cube_dataset = 0
        self.iso_value = 0.02
        self.iso_detail = 32
        self.iso_normals = ()
        self.orbital_colors = OrbitalColors()
        self.orbital_mesh = None
        self.iso_positive = True
        self.iso_negative = True
        self.iso_triangles = None
        self._iso_key = None
        self.iso_jobs = iso_jobs.SurfaceUpdates(self, make_surface)
        self.vib_mode = []
        self.vib_frame = None
        self.vib_weights = []
        self.vib_phase = 0.0
        self.vib_amplitude = 1.0
        self.vib_speed = 1.0
        self.show_vib_paths = True
        self.show_vib_atoms = True
        self.vib_timer = QTimer(self)
        self.vib_timer.timeout.connect(self._tick_vibration)
        self.setMouseTracking(True)
        bind_text(self, "setAccessibleName", Message("三维分子结构"))
        self.reset_camera()

    def set_cube(self, cube, *, dataset=0, esp=None, surface=None):
        self.iso_jobs.reset()
        self.cube = cube
        self.cube_frame = None
        self.esp_cube = esp
        self.esp_values = None
        self.esp_range = 0.0
        self.cube_dataset = dataset
        self.iso_triangles = None
        self._iso_key = None
        if surface is None:
            self._prepare_iso([])
        else:
            self.set_surface(surface)
        self.update()

    def clear_cube(self):
        self.set_cube(None)

    def has_orbital_surface(self):
        return (self.cube is not None and self.cube.get("field") == "orbital"
                and self.esp_cube is None and (self.cube_frame is None or self.cube_frame is self.current()))

    def _prepare_iso(self, atoms):
        # Initial loads, explicit validation and exports always use the requested value.
        self.iso_jobs.cancel()
        key = surface_key(self.cube, self.cube_dataset, self.iso_value, self.iso_detail,
                          self.iso_positive, self.iso_negative, self.esp_cube)
        if self._iso_key != key or self.iso_triangles is None:
            self.set_surface(make_surface(self.cube, self.cube_dataset, self.iso_value, self.iso_detail,
                                          self.iso_positive, self.iso_negative, self.esp_cube))

    def set_surface(self, surface):
        self.iso_jobs.cache = None
        (self._iso_key, self.iso_triangles, self.orbital_mesh, self.iso_normals,
         self.esp_values, self.esp_range) = surface

    def set_data(self, data):
        old_atoms = self.current()["atoms"] if self.current() else []
        self.frames = data.get("frames", []) if data else []
        self.bond_overrides.clear()
        self._automatic_bond_orders.clear()
        self.charge_overlay = None
        self.cavity_overlay = None
        self.aim_overlay = None
        self.aim_paths = ()
        self.idx = data.get("defaultFrame", 0) if data else 0
        if self.idx >= len(self.frames):
            self.idx = 0
        new_atoms = self.current()["atoms"] if self.current() else []
        self.vesta_view = bool(new_atoms and self.current().get("cell"))
        if self.vesta_view:
            self.show_axes = True
        self.shown_hydrogens.clear()
        self.ligand_hits.clear()
        self.ligand_focus = None
        self.pre_focus_pan = None
        self.ligand_boxes.clear()
        self.ligand_mark_keys = None
        self.reset_styles_for_changed_atoms(old_atoms, new_atoms)
        self.reset_camera()
        self.set_vibration([])
        self.update()

    def set_index(self, i):
        if 0 <= i < len(self.frames):
            old_atoms = self.current()["atoms"] if self.current() else []
            self.idx = i
            atoms = self.current()["atoms"]
            self.shown_hydrogens &= set(self.hydrogen_indices())
            self.ligand_hits.clear()
            if self.pre_focus_pan is not None:
                self.pan = self.pre_focus_pan
                self.pre_focus_pan = None
            if self.ligand_focus:
                self.clear_selection()
            self.ligand_focus = None
            self.ligand_boxes.clear()
            self.ligand_mark_keys = None
            self.reset_styles_for_changed_atoms(old_atoms, atoms)
            if self.current() is not self.vib_frame:
                self.vib_timer.stop()
            self.update()

    def reset_styles_for_changed_atoms(self, before, after):
        if [atom[0] for atom in before] != [atom[0] for atom in after]:
            self.atom_styles.clear()
            interact.reset(self)
            self.clear_selection()

    def current(self):
        if self.frames and 0 <= self.idx < len(self.frames):
            return self.frames[self.idx]
        return None

    def current_bond_overrides(self):
        return self.bond_overrides.get(self.idx, {})

    def selected_bond_pair(self):
        frame = self.current()
        if frame and len(self.selected) == 2:
            a, b = sorted(self.selected)
            if 0 <= a < b < len(frame["atoms"]):
                return a, b
        return None

    def displayed_bonds(self):
        frame = self.current()
        if not frame:
            return
        overrides = self.current_bond_overrides()
        automatic = self.automatic_bond_orders()
        for i, j in frame.get("bonds", ()):
            pair = (min(i, j), max(i, j))
            if pair not in overrides:
                yield i, j, automatic.get(pair, 1)
        for (i, j), order in overrides.items():
            if order:
                yield i, j, order

    def automatic_bond_orders(self, step=None):
        index = self.idx if step is None else step
        if index not in self._automatic_bond_orders:
            frame = self.frames[index]
            if "bond_orders" in frame:
                orders = {(a, b): order for a, b, order in frame["bond_orders"]}
            else:
                orders = infer_bond_orders(frame["atoms"], frame.get("bonds", ()))
            self._automatic_bond_orders[index] = orders
        return self._automatic_bond_orders[index]

    def project(self, p, W, H, scale):
        x, y, z = self.rotate(p)
        return (W / 2 + x * scale + self._pan.x() * W, H / 2 - y * scale + self._pan.y() * H, z)

    def rotate(self, p):
        x, y, z = p
        xx, yx, zx, xy, yy, zy, xz, yz, zz = self.rotation_matrix
        return (xx * x + xy * y + xz * z,
                yx * x + yy * y + yz * z,
                zx * x + zy * y + zz * z)

    def _set_rotation(self, rotation):
        self.rotation = rotation.normalized()
        # Qt stores matrix data column by column.
        self.rotation_matrix = self.rotation.toRotationMatrix().data()

    def set_orientation(self, yaw, pitch):
        around_x = QQuaternion.fromAxisAndAngle(1, 0, 0, math.degrees(pitch))
        around_y = QQuaternion.fromAxisAndAngle(0, 1, 0, math.degrees(yaw))
        self._set_rotation(around_x * around_y)
        self.update()
        self.cameraChanged.emit()

    def set_vesta_orientation(self):
        """Parallel projection matching VESTA's initial crystal view.

        Screen basis fitted from VESTA 3.5.8: a → right/slightly up,
        b → upper right, c → upper left. This is a camera preset only;
        dragging, the orientation menu and zoom stay fully interactive.
        """
        right = (0.75068, 0.48317, -0.45059)
        up = (0.20730, 0.47532, 0.85504)
        depth = (0.62731, -0.73527, 0.25666)
        # QMatrix3x3 takes row-major values; rotate() reads them so that
        # screen x = p·right, screen y = p·up, depth = p·depth.
        matrix = QMatrix3x3([*right, *up, *depth])
        self._set_rotation(QQuaternion.fromRotationMatrix(matrix))
        self.update()
        self.cameraChanged.emit()

    def reset_camera(self):
        self.zoom = 0.92 if self.vesta_view else 1.0
        self.pan = QPointF()
        if self.vesta_view:
            self.set_vesta_orientation()
        else:
            self.set_orientation(-0.65, -0.28)

    @property
    def pan(self):
        return QPointF(self._pan.x() * self.width(), self._pan.y() * self.height())

    @pan.setter
    def pan(self, offset):
        self._pan = QPointF(offset.x() / max(self.width(), 1), offset.y() / max(self.height(), 1))

    def camera_pose(self):
        return self.rotation, self.zoom, self._pan.x(), self._pan.y()

    def apply_camera(self, pose):
        rotation, self.zoom, pan_x, pan_y = pose
        self._set_rotation(rotation)
        self._pan = QPointF(pan_x, pan_y)
        self.update()

    @property
    def chemcraft_active(self):
        """ChemCraft rendering applies to molecules; crystals keep the VESTA look."""
        return self.chemcraft_view and not self.vesta_view

    @property
    def background(self):
        if self._background is not None:
            return self._background
        if self.chemcraft_active:
            return QColor("#000000")
        themed = QApplication.instance().property("chemviewViewport")
        if themed is not None:
            return themed
        return QColor(VIEW_BACKGROUNDS[0][1])

    def set_background(self, color):
        self._background = None if color is None else QColor(color)
        self.update()

    def set_molecule_style(self, style):
        self.molecule_style = style
        self.update()

    def set_selected_style(self, style):
        for index in self.selected:
            if style is None:
                self.atom_styles.pop(index, None)
            else:
                self.atom_styles[index] = style
        self.update()

    def set_axes_visible(self, visible):
        self.show_axes = visible
        self.update()

    def set_atoms_visible(self, visible):
        self.show_atoms = visible
        self.update()

    def set_hydrogens_hidden(self, hidden):
        self.smart_h = False
        self.hide_hydrogens = hidden
        self.update()

    def set_shown_hydrogens(self, indices):
        """Keep selected hydrogen atoms visible while hiding the rest."""
        atoms = self.current()["atoms"] if self.current() else []
        self.shown_hydrogens = {i for i in indices
                                if isinstance(i, int) and 0 <= i < len(atoms) and atoms[i][0] == 1}
        self.update()

    def hydrogen_indices(self):
        frame = self.current()
        return [i for i, atom in enumerate(frame["atoms"]) if atom[0] == 1] if frame else []

    def set_cp_labels_visible(self, visible):
        self.show_cp_labels = visible
        self.update()

    def set_cell_visible(self, visible):
        self.show_cell = visible
        self.update()

    def set_iso_level(self, level):
        self.iso_value = level
        args = (self.cube, self.cube_dataset, level, self.iso_detail,
                self.iso_positive, self.iso_negative, self.esp_cube)
        self.iso_jobs.request(args, surface_key(*args))

    def display_atoms(self):
        frame = self.current()
        if not frame:
            return []
        atoms = frame["atoms"]
        if not self.has_vibration():
            return atoms
        s = math.sin(self.vib_phase) * VIBRATION_SCALE * self.vib_amplitude
        out = []
        for atom, disp in zip(atoms, self.vib_mode):
            out.append([atom[0],
                        atom[1] + disp[0] * s,
                        atom[2] + disp[1] * s,
                        atom[3] + disp[2] * s])
        return out

    def _tick_vibration(self):
        self.vib_phase = (self.vib_phase + 0.16 * self.vib_speed) % math.tau
        self.update()

    def has_vibration(self):
        return bool(self.vib_mode) and self.current() is self.vib_frame

    def set_vibration(self, mode, *, phase=0.0):
        frame = self.current()
        lengths = [math.hypot(*row) for row in mode] if frame and len(mode) == len(frame["atoms"]) else []
        peak = max(lengths, default=0.0)
        valid = peak > 0.0 and all(map(math.isfinite, lengths))
        self.vib_mode = list(mode) if valid else []
        self.vib_weights = [length / peak for length in lengths] if valid else []
        self.vib_frame = frame if valid else None
        self.vib_phase = phase if valid else 0.0
        if not valid:
            self.vib_timer.stop()
        self.update()

    def toggle_vibration(self):
        if self.vib_timer.isActive():
            self.vib_timer.stop()
        elif self.has_vibration():
            self.vib_timer.start(33)
        return self.vib_timer.isActive()

    def stop_vibration(self):
        self.vib_timer.stop()
        self.update()

    def clear_selection(self):
        if self.selected:
            self.selected = []
            self.selectionChanged.emit([])
            self.update()

    def _pick_atom(self, pos, modifiers):
        multi = bool(modifiers & Qt.KeyboardModifier.ShiftModifier or
                     modifiers & Qt.KeyboardModifier.ControlModifier)
        if self.ligand_hits and not multi:
            for rect, ligand in reversed(self.ligand_boxes):
                if rect.contains(pos) and ligand in self.ligand_hits:
                    self.ligandPicked.emit(ligand.indices)
                    return
        hit = self.atom_at(pos, 5.0, 9.0)
        if self.ligand_hits and not multi:
            ligand = next((h for h in self.ligand_hits if hit in h.indices), None)
            if ligand is not None or hit is None:
                self.ligandPicked.emit(ligand.indices if ligand else ())
                return
        if hit is None:
            if not multi:
                self.clear_selection()
            return
        if multi:
            if hit in self.selected:
                self.selected.remove(hit)
            else:
                self.selected.append(hit)
        else:
            self.selected = [hit]
        self.selectionChanged.emit(list(self.selected))
        self.update()

    def visible_atom_indices(self, atoms):
        if not self.show_atoms:
            return []
        return interact.visible(self,atoms)

    def atom_at(self, pos, padding, minimum):
        frame = self.current()
        hit, best = None, math.inf
        for i in self.visible_atom_indices(frame["atoms"] if frame else ()):
            if i >= len(self._pts):
                continue
            x, y, _ = self._pts[i]
            d2 = (pos.x() - x) ** 2 + (pos.y() - y) ** 2
            if d2 < min(best, max(self._atom_radii[i] + padding, minimum) ** 2):
                best, hit = d2, i
        return hit

    def paintEvent(self, event):
        p = QPainter(self)
        self.ligand_boxes.clear()
        background = QColor(self.background)
        if (self.use_skin_image and self._background is None
                and QApplication.instance().property(SKIN_IMAGE_PROPERTY) is not None):
            background.setAlpha(145)
        self.pin_boxes = {}
        self._pts, self._atom_radii = self.draw_scene(
            p, self.width(), self.height(), background=background,
            screen=True, dragging=self.moved and self.drag_button != Qt.MouseButton.NoButton)
        interact.draw_tool(self,p)

    def draw_scene(self, p, W, H, *, background, show_info=True, show_selection=True, show_measurements=True,
                   dragging=False, screen=False):
        p.setRenderHint(QPainter.RenderHint.Antialiasing)
        p.setRenderHint(QPainter.RenderHint.TextAntialiasing)
        if background is not None and not hasattr(self,"export_surfaces"):
            p.fillRect(QRectF(0, 0, W, H), background)
        dark_background = background is not None and background.lightnessF() < 0.45
        selection_ink = QColor('#ffc067' if dark_background else '#ad440d')
        selection_outline = QColor('#322119' if dark_background else '#fffaf1')
        foreground = QColor('#e1ebfb' if dark_background else '#344f73')
        frame = self.current()
        atoms = self.display_atoms()
        topology = self.aim_overlay if self.aim_overlay and self.aim_overlay[0] is frame else None
        paths = self.aim_paths if topology else ()
        locations = [atom[1:4] for atom in frame["atoms"]] if frame else []
        motion = []
        if self.has_vibration():
            amplitude = VIBRATION_SCALE * self.vib_amplitude
            for atom, vector in zip(locations, self.vib_mode):
                motion.append(tuple(tuple(coord + sign * amplitude * delta for coord, delta in zip(atom, vector))
                                    for sign in (-1, 1)))
        if topology:
            locations.extend(point["xyz"] for point in topology[1])
            locations.extend(xyz for path in paths for xyz in path)
        if not frame or not locations:
            return [], []
        n = len(atoms)
        center_points = locations[:n] if n else locations
        cx, cy, cz = (sum(axis) / len(center_points) for axis in zip(*center_points))
        cell = frame.get("cell") if self.show_cell or self.crystal_layers else None
        corners = []
        if cell is not None:
            a, b, c = np.asarray(cell)
            cx, cy, cz = (a + b + c) / 2
            corners = [((i & 1) * a + ((i >> 1) & 1) * b + ((i >> 2) & 1) * c)
                       for i in range(8)]
        max_r = max(math.dist((cx, cy, cz), xyz) for xyz in locations) or 1e-6
        if motion:
            max_r = max(max_r, max(math.dist((cx, cy, cz), point) for pair in motion for point in pair))
        if corners:
            max_r = max(max_r, max(math.dist((cx, cy, cz), corner) for corner in corners))
        for _, faces in self.crystal_layers:
            if faces:
                max_r = max(max_r, float(np.linalg.norm(np.vstack(faces) - (cx, cy, cz), axis=1).max()))
        cavity = self.cavity_overlay if self.cavity_overlay and self.cavity_overlay[0] == self.idx else None
        if cavity:
            _, _, spheres, vertices, _ = cavity
            bounds = [math.dist((cx, cy, cz), row[:3]) + row[3] for row in spheres]
            bounds.extend(math.dist((cx, cy, cz), xyz) for xyz in vertices)
            max_r = max(max_r, max(bounds, default=0))
        show_cube = self.cube is not None and (self.cube_frame is None or self.cube_frame is frame)
        if show_cube:
            shape = np.array(self.cube["shape"], dtype=float) - 1
            grid_corners = []
            for ix in (0, shape[0]):
                for iy in (0, shape[1]):
                    for iz in (0, shape[2]):
                        pt = self.cube["origin"] + ix * self.cube["steps"][0] + \
                             iy * self.cube["steps"][1] + iz * self.cube["steps"][2]
                        grid_corners.append(pt)
            grid_r = max(math.sqrt((pt[0]-cx)**2 + (pt[1]-cy)**2 + (pt[2]-cz)**2)
                         for pt in grid_corners)
            max_r = max(max_r, grid_r)
        scale = min(W, H) * 0.36 / max(max_r, 0.9) * self.zoom
        if getattr(self,"uniform_scale",None):
            scale=self.uniform_scale
        if self.show_probes and frame.get("probes"):
            interact.draw_probes(self,p,frame["probes"],(cx,cy,cz),W,H,scale)
        if self.crystal_layers:
            def project_face(xyz):
                return self.project(xyz - (cx, cy, cz), W, H, scale)
            draw_faces(p, self.crystal_layers, project_face, dark_background)
        if corners and self.show_cell:
            points = [QPointF(*self.project((x - cx, y - cy, z - cz), W, H, scale)[:2])
                      for x, y, z in corners]
            edge_color = "#707070" if dark_background else (
                "#757575" if self.vesta_view else "#7189a9")
            p.setPen(QPen(QColor(edge_color), 1.2))
            for i, point in enumerate(points):
                for bit in (1, 2, 4):
                    if not i & bit:
                        p.drawLine(point, points[i | bit])
        pts = [self.project((a[1]-cx, a[2]-cy, a[3]-cz), W, H, scale) for a in atoms]
        visible = self.visible_atom_indices(atoms)
        visible_set = set(visible)
        active = [i for i in self.selected if i in visible_set]
        selected = active if show_selection else []
        focus = self.ligand_focus if screen else None
        lit = set(focus.indices + focus.metals) if focus else set()
        central = set(focus.metals) if focus else set()
        if focus:
            # A fragment's atom order is not a measurement path.
            selected = []
        def default_color(z):
            if self.vesta_view:
                rgb = VESTA_COLORS.get(Z_SYMBOL.get(z, ""))
                if rgb:
                    return QColor(*rgb)
            elif self.chemcraft_view:
                rgb = CHEMCRAFT_COLORS.get(Z_SYMBOL.get(z, ""))
                if rgb:
                    return QColor(rgb)
            return QColor(COLORS.get(z, '#b8b8c0'))

        colors = [default_color(atom[0]) for atom in atoms]
        if frame.get("atom_colors"):
            colors = [QColor(color) for color in frame["atom_colors"]]
        charge = self.charge_overlay if self.charge_overlay and self.charge_overlay[0] == self.idx else None
        if charge and len(charge[2]) == n:
            _, _, values, bound = charge
            colors = [lighten(QColor('#bf3142' if value < 0 else '#2156ad'),
                              0.82 * (1 - abs(value)/bound) if bound else 0.82)
                      for value in values]
        for i,code in self.atom_ink.items():
            if 0<=i<n and charge is None:
                colors[i]=QColor(code)
        selected_set = set(selected)
        styles = [self.atom_styles.get(i, self.molecule_style) for i in range(n)]
        labels = [self.atom_label(i, atom[0]) for i, atom in enumerate(atoms)]
        if focus:
            for i in central & visible_set:
                labels[i] = labels[i] or Z_SYMBOL.get(atoms[i][0], "")
        radii = [max(8 if labels[i] else 3.5, math.sqrt(RADII.get(atom[0], 0.9) / 0.31) * scale * 0.25) if style == "ball"
                 else 9 if labels[i] or i in selected_set else 5 if style == "stick" else 3
                 for i, (atom, style) in enumerate(zip(atoms, styles))]
        if cavity:
            self.draw_cavity(p, cavity, (cx, cy, cz), W, H, scale, dark_background)
        if show_cube:
            if not screen or (self.iso_jobs.pending is None and not self.iso_jobs.error):
                self._prepare_iso(atoms)
            surface = (self._iso_key, self.iso_triangles, self.orbital_mesh, self.iso_normals,
                       self.esp_values, self.esp_range)
            camera = iso_jobs.Camera(tuple(self.rotation_matrix), (cx, cy, cz), scale,
                ((.5 + self._pan.x()) * W, (.5 + self._pan.y()) * H), W, H, self.devicePixelRatioF(),
                self.orbital_colors, self.cube.get("field") == "esp", dragging)
            if hasattr(self,"export_surfaces"):
                self.export_surfaces.append((surface,camera))
            elif screen:
                self.iso_jobs.paint(p, surface, camera)
            else:
                iso_jobs.draw_surface(p, surface, camera)

        centers = [QPointF(x, y) for x, y, _ in pts]
        bonds = [(i, j, order) for i, j, order in self.displayed_bonds() if i in visible_set and j in visible_set]
        # Form pairs before excluding hidden atoms so an angle never skips a hidden vertex.
        selection_pairs = {tuple(sorted((a, b))) for a, b in zip(self.selected, self.selected[1:])
                           if self.link_selection and a in selected_set and b in selected_set}
        if focus:
            selection_pairs = {(min(i,j),max(i,j)) for i,j,_ in bonds
                               if i in lit and j in lit and (i in central) != (j in central)}
            selection_ink = QColor("#ffaf37" if dark_background else "#c25a00")
        self.draw_bonds(p, bonds, centers, colors, styles, scale, dark_background,
                        selection_pairs, selection_ink, lit)
        p.setOpacity(1.)
        if selection_pairs:
            connected = {tuple(sorted((i, j))) for i, j, _ in bonds}
            unconnected = selection_pairs - connected
            if len(selected) == 2:
                unconnected -= self.current_bond_overrides().keys()
            p.setPen(QPen(selection_ink, 2.8, Qt.PenStyle.DashLine))
            for a, b in unconnected:
                p.drawLine(centers[a], centers[b])
        for i in sorted(visible, key=lambda i: (i in central, i in lit, pts[i][2])):
            center, r, base = centers[i], radii[i], colors[i]
            muted = focus and i not in lit
            p.setOpacity(.17 if muted else 1. if focus else self.atom_alpha.get(i,1.))
            self.draw_atom(p, center, r, base, styles[i], dark_background)
            p.setOpacity(1.)
            if muted:
                continue
            if motion and self.vib_weights[i] >= RELATIVE_HIGHLIGHT:
                if self.show_vib_paths:
                    start, end = (QPointF(*self.project((x - cx, y - cy, z - cz), W, H, scale)[:2])
                                  for x, y, z in motion[i])
                    draw_motion_path(p, start, end, dark_background)
                if self.show_vib_atoms:
                    draw_vibrating_atom(p, center, r, self.vib_weights[i], dark_background)
            if i in selected_set or i in central:
                p.setBrush(Qt.BrushStyle.NoBrush)
                ring = r + 4
                p.setPen(QPen(selection_outline, 6.0))
                p.drawEllipse(center, ring, ring)
                p.setPen(QPen(selection_ink, 3.4))
                p.drawEllipse(center, ring, ring)
            if labels[i]:
                self.draw_atom_label(p, center, r, base, labels[i], styles[i])
        if self.ligand_hits and screen:
            self.draw_ligand_marks(p, centers, radii, visible_set, W, H, dark_background)
        if paths:
            p.setPen(QPen(QColor("#ffb864" if dark_background else "#b35722"),
                          max(1.1, min(3.5, scale * .035))))
            for path in paths:
                p.drawPolyline([QPointF(*self.project((x - cx, y - cy, z - cz), W, H, scale)[:2])
                                for x, y, z in path])
        if topology:
            _, points, active_point = topology
            for point in points:
                x, y, z = point["xyz"]
                px, py, _ = self.project((x - cx, y - cy, z - cz), W, H, scale)
                center = QPointF(px, py)
                color = {-3: "#314f8c", -1: "#de871f", 1: "#a23d9e", 3: "#248268"}[point["signature"]]
                p.setPen(QPen(QColor("#ffffff"), 1.4))
                p.setBrush(QColor(color))
                r = 7 if point is active_point else 4
                p.drawEllipse(center, r, r)
                if self.show_cp_labels or (point is active_point and show_info):
                    p.setFont(ce.ui_font_rel(-1, True))
                    p.setPen(foreground)
                    p.drawText(center + QPointF(8, -5), f"CP {point['index']}")
        if self.show_axes:
            self.draw_axes(p, W, H, dark_background)
        if show_measurements and self.measurements:
            self.draw_measurements(p, frame["atoms"], atoms, centers, visible_set, W, H, dark_background, screen)
        if show_info:
            self.draw_scene_info(p, frame, atoms, [] if focus else active, W, foreground)
        return pts, radii

    def draw_measurements(self, painter, original_atoms, atoms, centers, visible, width, height, dark, screen=False):
        ink = QColor("#f6ce76" if dark else "#774800")
        fill = QColor("#29271e" if dark else "#fff7dc")
        painter.setFont(ce.ui_font_rel(0, True))
        metrics = painter.fontMetrics()
        labels = []
        current_signature = atom_signature(original_atoms)
        for signature, indices in self.measurements:
            if signature != current_signature or not all(i in visible for i in indices):
                continue
            points = [centers[i] for i in indices]
            value = measurement_text(atoms, indices, reference=self.measurement_atom_labels(atoms, indices))
            painter.setPen(QPen(ink, 1.5, Qt.PenStyle.DashLine))
            painter.drawPolyline(points)
            center = sum(points[1:], points[0]) / len(points)
            dx,dy=self.pin_shift.get(tuple(indices),(0.,0.))
            center+=QPointF(dx*width,dy*height)
            w = metrics.horizontalAdvance(value) + 12
            h = metrics.height() + 6
            x = min(max(2, center.x() - w / 2), max(2, width - w - 2))
            y = min(max(2, center.y() - h - 10), max(2, height - h - 2))
            for offset in (0, -1, 1, -2, 2, -3, 3):
                box = QRectF(x, y + offset * (h + 3), w, h)
                if 0 <= box.y() and box.bottom() <= height and not any(
                        box.intersects(placed) for placed, _ in labels):
                    labels.append((box, value))
                    if screen:
                        self.pin_boxes[tuple(indices)]=box
                    break
        for box, value in labels:
            painter.setPen(QPen(ink, 1))
            painter.setBrush(fill)
            painter.drawRoundedRect(box, 4, 4)
            painter.drawText(box, Qt.AlignmentFlag.AlignCenter, value)

    def draw_cavity(self, p, cavity, origin, width, height, scale, dark_background):
        _, _, spheres, vertices, faces = cavity
        cx, cy, cz = origin

        def project(position):
            x, y, z = position
            px, py, _ = self.project((x - cx, y - cy, z - cz), width, height, scale)
            return QPointF(px, py)

        ink = QColor("#75c9e2" if dark_background else "#277993")
        p.setPen(QPen(ink, 0.7))
        fill = QColor(ink)
        fill.setAlpha(25)
        p.setBrush(fill)
        for x, y, z, radius in spheres:
            p.drawEllipse(project((x, y, z)), radius * scale, radius * scale)
        points = [project(vertex) for vertex in vertices]
        if faces:
            p.setBrush(Qt.BrushStyle.NoBrush)
            for face in faces:
                if len(face) >= 2:
                    p.drawPolygon([points[i] for i in face])
                else:
                    p.drawPoint(points[face[0]])
        elif points:
            p.drawPoints(points)

    def draw_bonds(self, p, bonds, centers, colors, styles, scale, dark_background,
                   selection_pairs, selection_ink, lit=None):
        ball_pen = QPen(QColor('#9cadc2' if dark_background else '#7a8ca5'),
                        max(1.0, min(5.0, scale * 0.055)))
        stick_width = max(4.0, min(10.0, scale * 0.11))
        if self.vesta_view:
            # VESTA colours each half of a bond by its own atom.
            pens = [QPen(lighten(color, 0.3) if dark_background else color.darker(125),
                         max(2.0, min(6.0, scale * 0.075)))
                    for color in colors]
        elif self.chemcraft_active:
            # ChemCraft also splits every bond at its midpoint, using saturated atom colours.
            pens = [QPen(lighten(color, 0.10), max(2.4, min(9.0, scale * 0.10)))
                    for color in colors]
        else:
            pens = [ball_pen if style == "ball" else
                    QPen(lighten(color, 0.3) if dark_background else color.darker(135),
                         stick_width if style == "stick" else 1.5)
                    for color, style in zip(colors, styles)]
        for i, j, order in bonds:
            a, b = centers[i], centers[j]
            start_pen, end_pen = pens[i], pens[j]
            ink=self.bond_ink.get(tuple(sorted((i,j))))
            p.setOpacity((1. if i in lit and j in lit else .15) if lit else
                         min(self.atom_alpha.get(i,1.),self.atom_alpha.get(j,1.)))
            if ink:
                start_pen,end_pen=QPen(start_pen),QPen(end_pen)
                start_pen.setColor(QColor(ink))
                end_pen.setColor(QColor(ink))
            strokes = BOND_STROKES[order]
            rails = [(a, b)]
            if len(strokes) > 1:
                dx, dy = b.x() - a.x(), b.y() - a.y()
                length = math.hypot(dx, dy)
                if length >= 1.0:
                    start_pen, end_pen = QPen(start_pen), QPen(end_pen)
                    width = max(start_pen.widthF(), end_pen.widthF())
                    spacing = max(3.5, width * 0.62 + 2.5)
                    perpendicular = QPointF(-dy, dx) * (spacing / length)
                    offsets = [perpendicular * (rail - (len(strokes) - 1) / 2) for rail in range(len(strokes))]
                    rails = [(a + offset, b + offset) for offset in offsets]
                    for pen in (start_pen, end_pen):
                        pen.setWidthF(max(1.0, pen.widthF() * 0.62))
            if (min(i, j), max(i, j)) in selection_pairs:
                start_pen, end_pen = QPen(start_pen), QPen(end_pen)
                for pen in (start_pen, end_pen):
                    pen.setColor(selection_ink)
                    pen.setWidthF(pen.widthF() + (1.5 if len(rails) > 1 else 2.6))
            for (start, end), dashed in zip(rails, strokes):
                first, second = start_pen, end_pen
                if dashed:
                    first, second = QPen(first), QPen(second)
                    width = max(first.widthF(), second.widthF())
                    for pen in (first, second):
                        pen.setCapStyle(Qt.PenCapStyle.FlatCap)
                        pen.setDashPattern([max(5.0, width * 2) / pen.widthF(),
                                            max(3.5, width * 1.1) / pen.widthF()])
                p.setPen(first)
                if styles[i] == styles[j] == "ball" and not self.vesta_view and not self.chemcraft_active:
                    p.drawLine(start, end)
                else:
                    midpoint = (start + end) / 2
                    p.drawLine(start, midpoint)
                    if dashed:
                        half_length = math.hypot(end.x() - start.x(), end.y() - start.y()) / 2
                        second.setDashOffset(half_length / second.widthF())
                    p.setPen(second)
                    p.drawLine(midpoint, end)

    def draw_atom(self, p, center, radius, base, style, dark_background):
        if style == "ball":
            if self.chemcraft_active:
                # Small off-centre highlight and a deep rim give ChemCraft's glossy spheres.
                focal = center - QPointF(radius * 0.38, radius * 0.42)
                fill = QRadialGradient(center, radius * 1.02, focal)
                fill.setColorAt(0, lighten(base, 0.80))
                fill.setColorAt(0.28, lighten(base, 0.30))
                fill.setColorAt(0.62, base)
                fill.setColorAt(1, base.darker(195))
            else:
                focal = center - QPointF(radius * 0.35, radius * 0.4)
                fill = QRadialGradient(center, radius, focal)
                fill.setColorAt(0, lighten(base, 0.55))
                fill.setColorAt(0.65, base)
                fill.setColorAt(1, base.darker(145))
        else:
            fill = base
        p.setBrush(fill)
        if self.chemcraft_active and style == "ball":
            p.setPen(QPen(base.darker(210), 0.6))
        else:
            p.setPen(QPen(lighten(base, .25) if dark_background else base.darker(160), 0.8))
        p.drawEllipse(center, radius, radius)

    def draw_ligand_marks(self, p, centers, radii, visible, width, height, dark):
        """Outline each recognised ligand and put its name above the fragment."""
        font = ce.ui_font_rel(0, True)
        p.setFont(font)
        metrics = QFontMetricsF(font)
        for slot, hit in enumerate(self.ligand_hits):
            if self.ligand_focus and self.ligand_focus is not hit:
                continue
            if (self.ligand_mark_keys is not None
                    and hit.indices not in self.ligand_mark_keys):
                continue
            color = QColor(LIGAND_MARK_COLORS[slot % len(LIGAND_MARK_COLORS)])
            indices = [i for i in hit.heavy_indices if i in visible]
            if not indices:
                continue
            p.setBrush(Qt.BrushStyle.NoBrush)
            p.setPen(QPen(color, 2.0))
            if not self.ligand_focus:
                for i in indices:
                    ring = radii[i] + 3
                    p.drawEllipse(centers[i], ring, ring)
            text = hit.label
            if len(text) > 30:
                text = text[:29] + "…"
            cx = sum(centers[i].x() for i in indices) / len(indices)
            cy = sum(centers[i].y() for i in indices) / len(indices)
            occupied = [i for i in hit.indices + hit.metals if i in visible]
            top = min(centers[i].y() - radii[i] for i in occupied if i not in hit.metals or self.ligand_focus) - 12
            cy = min(cy, top)
            rect = metrics.boundingRect(text).adjusted(-8, -4, 8, 4)
            rect.moveCenter(QPointF(max(rect.width() / 2 + 4,
                                        min(width - rect.width() / 2 - 4, cx)),
                                    max(rect.height() / 2 + 4, cy - rect.height() / 2)))
            # Keep the metal halo, the active fragment and prior labels unobscured.
            if self.ligand_focus or slot < 40:
                obstacles = [QRectF(centers[i].x()-radii[i]-7, centers[i].y()-radii[i]-7,
                                    2*radii[i]+14, 2*radii[i]+14) for i in occupied]
                obstacles.extend(box.adjusted(-2,-2,2,2) for box,_ in self.ligand_boxes)
                candidates = [rect,rect.translated(0,max(centers[i].y()+radii[i] for i in occupied)+12-rect.top())]
                for mult in range(1,5):
                    for sign in (-1,1):
                        candidates.append(rect.translated(0,sign*mult*(rect.height()+4)))
                        candidates.append(rect.translated(sign*mult*(rect.width()+5),0))
                region = QRectF(4,46,width-8,height-50)
                rect = next((box for box in candidates if region.contains(box)
                             and not any(box.intersects(other) for other in obstacles)),None)
                if rect is None:
                    continue
            p.setBrush(QColor(12, 14, 20, 205) if dark else QColor(255, 255, 255, 225))
            p.setPen(QPen(color, 1.2))
            p.drawRoundedRect(rect, 6, 6)
            p.setPen(color if dark else color.darker(150))
            p.drawText(rect, Qt.AlignmentFlag.AlignCenter, text)
            self.ligand_boxes.append((rect, hit))

    def atom_label(self, index, atomic_number, *, number_prefix=""):
        element = Z_SYMBOL.get(atomic_number, str(atomic_number)) if self.show_element_labels else ""
        number = f"{'' if element else number_prefix}{index + 1}" if self.show_atom_numbers else ""
        return element + number

    def measurement_atom_labels(self, atoms, indices, separator="–"):
        if not (self.show_element_labels or self.show_atom_numbers):
            return ""
        return separator.join(self.atom_label(i, atoms[i][0], number_prefix="#") for i in indices)

    def draw_atom_label(self, p, center, radius, base, symbol, style):
        # Fit the glyphs in a square inscribed in the atom.
        diameter = 2 * radius
        if diameter < 10:
            return
        font = ce.ui_font_rel(1, True)
        font.setPixelSize(min(32, max(6, int(radius * 1.02))))
        metrics = QFontMetricsF(font)
        glyphs = metrics.tightBoundingRect(symbol)
        ratio = min(1.0, diameter * 0.69 / max(1, glyphs.width(), glyphs.height()))
        if ratio < 1:
            font.setPixelSize(max(1, int(font.pixelSize() * ratio)))
            glyphs = QFontMetricsF(font).tightBoundingRect(symbol)
        surface = lighten(base, 0.18) if style == "ball" else base
        brightness = 0.2126 * surface.redF() + 0.7152 * surface.greenF() + 0.0722 * surface.blueF()
        p.setFont(font)
        p.setPen(QColor('#172b45' if brightness > 0.58 else '#ffffff'))
        p.drawText(center - glyphs.center(), symbol)

    def draw_axes(self, p, W, H, dark_background):
        if self.vesta_view:
            self.draw_crystal_axes(p, W, H, dark_background)
            return
        origin = QPointF(W - 49, H - 49)
        axes = (("X", (1, 0, 0), '#a02031', '#ff8793'),
                ("Y", (0, 1, 0), '#086647', '#70d7ad'),
                ("Z", (0, 0, 1), '#244e95', '#aacbff'))
        p.setFont(ce.ui_font_rel(-1, True))
        for label, unit, dark_ink, light_ink in axes:
            x, y, _ = self.rotate(unit)
            if math.hypot(x, y) < 0.15:
                continue
            ink = QColor(light_ink if dark_background else dark_ink)
            end = origin + QPointF(24 * x, -24 * y)
            p.setPen(QPen(ink, 2))
            p.drawLine(origin, end)
            rect = QRectF(end.x() + 5 * x - 8, end.y() - 6 * y - 8, 16, 16)
            p.drawText(rect, Qt.AlignmentFlag.AlignCenter, label)

    def draw_crystal_axes(self, p, W, H, dark_background):
        """VESTA-style a/b/c triad in the lower-left corner.

        Directions come from the rotated cell vectors, so they stay correct
        after any manual rotation. The anchor is relative to viewport size,
        so resizing keeps it in place. A small translucent plate keeps the
        labels legible without hiding the structure.
        """
        frame = self.current()
        cell = frame.get("cell") if frame else None
        if not cell or len(cell) != 3:
            return
        origin = QPointF(40, H - 40)
        plate = QRectF(10, H - 78, 82, 70)
        p.setPen(Qt.PenStyle.NoPen)
        panel = QColor("#ffffff" if not dark_background else "#0d1624")
        panel.setAlpha(150)
        p.setBrush(panel)
        p.drawRoundedRect(plate, 6, 6)
        axes = (("a", '#d62728', '#ff8b8b'),
                ("b", '#2ca02c', '#79d679'),
                ("c", '#1f77d4', '#8dc0ff'))
        p.setFont(ce.ui_font_rel(-1, True))
        for (label, ink, light_ink), vector in zip(axes, cell):
            x, y, _ = self.rotate(vector)
            norm = math.hypot(x, y)
            if norm < 1e-6:
                continue
            dx, dy = x / norm, -y / norm
            color = QColor(light_ink if dark_background else ink)
            end = origin + QPointF(25 * dx, 25 * dy)
            p.setPen(QPen(color, 1.9, Qt.PenStyle.SolidLine, Qt.PenCapStyle.RoundCap))
            p.drawLine(origin, end)
            # Arrowhead: two short strokes symmetric about the direction.
            back = end - QPointF(6 * dx, 6 * dy)
            side = QPointF(-dy, dx) * 2.6
            p.drawLine(end, back + side)
            p.drawLine(end, back - side)
            label_pos = end + QPointF(8 * dx, 8 * dy)
            p.drawText(QRectF(label_pos.x() - 9, label_pos.y() - 9, 18, 18),
                       Qt.AlignmentFlag.AlignCenter, label)

    def draw_scene_info(self, p, frame, atoms, sel, W, foreground):
        hud = [frame["label"]]
        if frame.get("comparison"):
            count, rmsd, max_delta = frame["comparison"]
            hud.append(Message("%d 对 · RMSD %.6g Å · 最大偏差 %.6g Å · 蓝色参考 / 橙红色对比",
                               "%d pairs · RMSD %.6g Å · Max deviation %.6g Å · Blue reference / Vermilion comparison")
                       % (count, rmsd, max_delta))
        e = frame.get("energy")
        if e is not None:
            hud.append("E = %.6f Eh" % e)
        if self.vib_timer.isActive() and self.vib_mode:
            hud.append(Message("振动动画中"))
        if self.cube and self.iso_jobs.pending is not None and (self.cube_frame is None or self.cube_frame is frame):
            hud.append(Message("正在更新等值面…", "Updating isosurface…"))
        if self.cube and self.iso_jobs.error:
            hud.append(Message("等值面更新失败 · %s", "Surface update failed · %s") % self.iso_jobs.error)
        if self.cube and self.iso_triangles and (self.cube_frame is None or self.cube_frame is frame):
            shown_level = self._iso_key[1] if self._iso_key else self.iso_value
            if self.esp_cube is not None:
                hud.append(Message("密度等值 %.4g e/bohr³ · ESP ±%.4g a.u. · 红负／蓝正 · 灰色超出网格",
                                   "Density %.4g e/bohr³ · ESP ±%.4g a.u. · Red − / Blue + · Gray outside grid")
                           % (shown_level, self.esp_range))
                hud.append(self.cube["name"] + " · " + self.esp_cube["name"])
            elif self.cube.get("field") == "esp":
                hud.append(Message("ESP 等值 ±%.4g a.u. · 红负／蓝正 · %s",
                                   "ESP isovalues ±%.4g a.u. · Red − / Blue + · %s")
                           % (shown_level, self.cube["name"]))
            elif self.cube.get("orbital"):
                hud.append(Message("%s · 等值 ±%.4g", "%s · Isovalue ±%.4g")
                           % (self.cube["orbital"]["label"], shown_level))
            else:
                hud.append(Message("等值面 · %d 个面片") % len(self.iso_triangles))
        if self.aim_overlay and self.aim_overlay[0] is frame:
            hud.append(Message("AIM · %d 个临界点", "AIM · %d critical points") % len(self.aim_overlay[1]))
        if frame.get("probes"):
            hud.append(Message("Bq 采样点 %d · 不计入原子", "Bq probes %d · excluded from atoms") % len(frame["probes"]))
        if self.charge_overlay and self.charge_overlay[0] == self.idx:
            _, method, _, bound = self.charge_overlay
            hud.append(Message("%s / e · 红色负电荷 · 蓝色正电荷 · 色标 ±%.4g") % (method, bound))
        if self.cavity_overlay and self.cavity_overlay[0] == self.idx:
            hud.append("PCM · " + self.cavity_overlay[1])
        if sel:
            sequence = self.measurement_atom_labels(atoms, sel[:8], " → ")
            if sequence:
                hud.append(Message("选择顺序 · ") + sequence + (" …" if len(sel) > 8 else ""))
            else:
                hud.append(Message("已选 %d 个原子", "%d atoms selected") % len(sel))
            if sel[0] < len(atoms):
                a = atoms[sel[0]]
                hud.append(Message("选中 #%d %s (%.4f, %.4f, %.4f) — 共 %d 个原子",
                                   "Selected #%d %s (%.4f, %.4f, %.4f) — %d atoms")
                           % (sel[0] + 1, Z_SYMBOL.get(a[0], str(a[0])),
                              a[1], a[2], a[3], len(sel)))
        names = (Message("距离", "Distance"), Message("键角", "Angle"), Message("二面角", "Dihedral"))
        for count, name in enumerate(names, 2):
            if len(sel) < count:
                break
            indices = sel[:count]
            value = measurement_value(atoms, indices)
            if value is None:
                continue
            reference = self.measurement_atom_labels(atoms, indices)
            reading = f"{value:.3f} Å" if count == 2 else f"{value:.1f}°"
            hud.append(name + (" " + reference if reference else "") + "  ·  " + reading)
        p.setPen(foreground)
        p.setFont(ce.ui_font_rel(0))
        line_height = p.fontMetrics().height() + 3
        for k, text in enumerate(hud):
            text = p.fontMetrics().elidedText(display(text), Qt.TextElideMode.ElideRight, max(0, W - 32))
            p.drawText(QPointF(16, 12 + (k + 1) * line_height), text)

    def render_image(self, size, *, background, show_info=False, show_selection=False, show_measurements=True):
        image = QImage(size, QImage.Format.Format_ARGB32_Premultiplied)
        if image.isNull():
            return image
        image.fill(Qt.GlobalColor.transparent)
        painter = QPainter(image)
        painter.scale(size.width() / self.width(), size.height() / self.height())
        self.draw_scene(painter, self.width(), self.height(), background=background,
                        show_info=show_info, show_selection=show_selection, show_measurements=show_measurements)
        painter.end()
        return image

    def mousePressEvent(self, e):
        if interact.pointer(self,e,"Press"):
            return
        self.drag_button = e.button()
        self.moved = False
        self.last = e.position()
        self.press_at = e.position()
        self.press_mods = e.modifiers()
        e.accept()

    def mouseMoveEvent(self, e):
        if interact.pointer(self,e,"Move"):
            return
        pos = e.position()
        if self.drag_button != Qt.MouseButton.NoButton:
            if not self.moved and max(abs(pos.x() - self.press_at.x()),
                                      abs(pos.y() - self.press_at.y())) <= 3:
                e.accept()
                return
            self.moved = True
            dx = pos.x() - self.last.x()
            dy = pos.y() - self.last.y()
            left = self.drag_button == Qt.MouseButton.LeftButton
            if (self.drag_button == Qt.MouseButton.MiddleButton
                    or (left and self.press_mods & Qt.KeyboardModifier.ShiftModifier)):
                self.pan += QPointF(dx, dy)
            elif (self.drag_button == Qt.MouseButton.RightButton
                    or (left and self.press_mods & Qt.KeyboardModifier.ControlModifier)):
                if dx:
                    around_z = QQuaternion.fromAxisAndAngle(0, 0, 1, math.degrees(-dx * 0.010))
                    self._set_rotation(around_z * self.rotation)
                if dy:
                    self._scale_zoom(-dy * 0.010)
            elif left:
                around_x = QQuaternion.fromAxisAndAngle(1, 0, 0, math.degrees(dy * 0.010))
                around_y = QQuaternion.fromAxisAndAngle(0, 1, 0, math.degrees(dx * 0.010))
                # Apply each drag in the view's coordinate system.
                self._set_rotation(around_x * around_y * self.rotation)
            self.last = pos
            self.update()
            self.cameraChanged.emit()
        else:
            hit = self.atom_at(pos, 4.0, 8.0)
            self.hoverChanged.emit(-1 if hit is None else hit)
        e.accept()

    def mouseReleaseEvent(self, e):
        if interact.pointer(self,e,"Release"):
            return
        self.drag_button = Qt.MouseButton.NoButton
        if self.pick_atoms and e.button() == Qt.MouseButton.LeftButton and not self.moved:
            self._pick_atom(e.position(), self.press_mods)
        elif self.moved and self.orbital_mesh is not None:
            self.update()
        e.accept()

    def _scale_zoom(self, exponent):
        self.zoom = max(0.25, min(6.0, self.zoom * math.exp(exponent)))

    def wheelEvent(self, e):
        self._scale_zoom(e.angleDelta().y() / 120.0 * 0.15)
        self.update()
        self.cameraChanged.emit()
        e.accept()

    def mouseDoubleClickEvent(self, e):
        if e.button() == Qt.MouseButton.LeftButton:
            self.reset_camera()
        e.accept()


class HydrogenVisibilityDialog(QDialog):
    """Pick hydrogen atoms that stay visible while the others are hidden."""

    def __init__(self, view, parent):
        super().__init__(parent)
        self.view = view
        bind_text(self, "setWindowTitle", Message("保留显示的氢原子", "Hydrogen Atoms Kept Visible"))
        self.setFont(ce.ui_font_rel(1))
        self.resize(340, 420)
        layout = QVBoxLayout(self)
        hint = text_widget(QLabel, Message(
            "勾选的氢原子在开启「隐藏氢原子」后仍会显示；未勾选的氢原子将被隐藏。",
            "Checked hydrogen atoms stay visible when Hide Hydrogen Atoms is on."))
        hint.setWordWrap(True)
        layout.addWidget(hint)

        self.table = QTableWidget()
        self.table.setColumnCount(3)
        bind_text(self.table, "setHorizontalHeaderLabels",
                  [Message("保留"), Message("序号"), Message("坐标 (Å)", "Coordinate (Å)")])
        self.table.horizontalHeader().setSectionResizeMode(0, QHeaderView.ResizeMode.ResizeToContents)
        self.table.horizontalHeader().setSectionResizeMode(1, QHeaderView.ResizeMode.ResizeToContents)
        self.table.horizontalHeader().setSectionResizeMode(2, QHeaderView.ResizeMode.Stretch)
        self.table.verticalHeader().hide()
        self.table.setEditTriggers(QAbstractItemView.EditTrigger.NoEditTriggers)
        self.table.setSelectionBehavior(QAbstractItemView.SelectionBehavior.SelectRows)
        layout.addWidget(self.table)

        buttons = QDialogButtonBox(QDialogButtonBox.StandardButton.Ok | QDialogButtonBox.StandardButton.Cancel)
        buttons.accepted.connect(self.accept)
        buttons.rejected.connect(self.reject)
        layout.addWidget(buttons)

        atoms = view.current()["atoms"] if view.current() else []
        self.indices = [i for i, atom in enumerate(atoms) if atom[0] == 1]
        self.table.setRowCount(len(self.indices))
        for row, i in enumerate(self.indices):
            keep = QTableWidgetItem()
            keep.setFlags(keep.flags() | Qt.ItemFlag.ItemIsUserCheckable)
            keep.setCheckState(Qt.CheckState.Checked if i in view.shown_hydrogens else Qt.CheckState.Unchecked)
            self.table.setItem(row, 0, keep)
            self.table.setItem(row, 1, QTableWidgetItem(str(i + 1)))
            xyz = atoms[i][1:4]
            self.table.setItem(row, 2, QTableWidgetItem("  ".join(f"{v:.4f}" for v in xyz)))

    def checked(self):
        return [self.indices[row] for row in range(self.table.rowCount())
                if self.table.item(row, 0).checkState() == Qt.CheckState.Checked]


class StructureExportDialog(QDialog):
    def __init__(self, parent, view):
        super().__init__(parent)
        bind_text(self, "setWindowTitle", Message("导出结构 PNG"))
        self.view = view
        self.custom_background = QColor(view.background)

        self.resolution = QComboBox()
        bind_text(self.resolution, "setAccessibleName", Message("图像分辨率"))
        add_item(self.resolution, Message("当前视窗"), 0)
        for long_edge in (1600, 2400, 3200, 4800, 6000, 8192, 12000):
            add_item(self.resolution, Message("长边 %d px") % long_edge, long_edge)
        self.resolution.setCurrentIndex(self.resolution.findData(6000))

        self.background = QComboBox()
        bind_text(self.background, "setAccessibleName", Message("图片背景"))
        for name, key in ((Message("跟随视窗"), "current"), (Message("白色"), "white"),
                          (Message("透明"), "transparent"), (Message("自定义"), "custom")):
            add_item(self.background, name, key)
        self.color_btn = text_widget(QPushButton, Message("选择颜色…"))
        self.color_btn.clicked.connect(self.choose_color)
        self.color_btn.setEnabled(False)
        self.show_info = text_widget(QCheckBox, Message("帧信息与测量值"))
        self.show_selection = text_widget(QCheckBox, Message("选中高亮"))
        self.show_measurements = text_widget(QCheckBox, Message("固定测量", "Pinned Measurements"))
        self.show_measurements.setChecked(bool(view.measurements))
        self.show_measurements.setEnabled(bool(view.measurements))

        self.preview = QLabel()
        self.preview.setObjectName("structureExportPreview")
        bind_text(self.preview, "setAccessibleName", Message("图片预览"))
        self.preview.setAlignment(Qt.AlignmentFlag.AlignCenter)
        self.preview.setFixedSize(460, 260)
        self.size_label = ui_label("", "muted")

        options = QHBoxLayout()
        options.addWidget(text_widget(QLabel, Message("分辨率")))
        options.addWidget(self.resolution)
        options.addStretch(1)
        options.addWidget(text_widget(QLabel, Message("背景")))
        options.addWidget(self.background)
        options.addWidget(self.color_btn)

        annotations = QHBoxLayout()
        annotations.addWidget(self.show_info)
        annotations.addWidget(self.show_selection)
        annotations.addWidget(self.show_measurements)
        annotations.addStretch(1)
        annotations.addWidget(self.size_label)

        buttons = QDialogButtonBox(QDialogButtonBox.StandardButton.Save |
                                   QDialogButtonBox.StandardButton.Cancel)
        bind_text(buttons.button(QDialogButtonBox.StandardButton.Save), "setText", Message("另存 PNG…"))
        bind_text(buttons.button(QDialogButtonBox.StandardButton.Cancel), "setText", Message("取消"))
        buttons.accepted.connect(self.accept)
        buttons.rejected.connect(self.reject)

        layout = QVBoxLayout(self)
        layout.setContentsMargins(14, 14, 14, 14)
        layout.addWidget(self.preview, alignment=Qt.AlignmentFlag.AlignHCenter)
        layout.addLayout(options)
        layout.addLayout(annotations)
        layout.addWidget(buttons)
        self.resolution.currentIndexChanged.connect(self.update_preview)
        self.background.currentIndexChanged.connect(self.update_preview)
        self.show_info.toggled.connect(self.update_preview)
        self.show_selection.toggled.connect(self.update_preview)
        self.show_measurements.toggled.connect(self.update_preview)
        self.update_preview()

    def output_size(self):
        size = self.view.size()
        long_edge = self.resolution.currentData()
        if long_edge:
            return size.scaled(long_edge, long_edge, Qt.AspectRatioMode.KeepAspectRatio)
        return size * self.view.devicePixelRatioF()

    def choose_color(self):
        color = QColorDialog.getColor(self.custom_background, self, display(Message("图片背景色")))
        if color.isValid():
            self.custom_background = color
            self.update_preview()

    def render(self, size):
        background = {
            "current": self.view.background,
            "white": QColor("#ffffff"),
            "transparent": None,
            "custom": self.custom_background,
        }[self.background.currentData()]
        return self.view.render_image(size, background=background,
                                      show_info=self.show_info.isChecked(),
                                      show_selection=self.show_selection.isChecked(),
                                      show_measurements=self.show_measurements.isChecked())

    def update_preview(self):
        self.color_btn.setEnabled(self.background.currentData() == "custom")
        size = self.output_size()
        self.size_label.setText("%d × %d px" % (size.width(), size.height()))
        preview_size = size.scaled(self.preview.contentsRect().size(),
                                   Qt.AspectRatioMode.KeepAspectRatio)
        self.preview.setPixmap(QPixmap.fromImage(self.render(preview_size)))


MINIMUM_ENERGY_ROLE = Qt.ItemDataRole.UserRole + 1
MINIMUM_STEP_SUFFIX = Message(" · 最低能量", " · Minimum")


class MinimumEnergyDelegate(QStyledItemDelegate):
    def paint(self, painter, option, index):
        if not index.data(MINIMUM_ENERGY_ROLE):
            super().paint(painter, option, index)
            return

        styled = QStyleOptionViewItem(option)
        self.initStyleOption(styled, index)
        dark = styled.palette.color(QPalette.ColorRole.Base).lightnessF() < 0.5
        normal, selected, text = ('#164532', '#216449', '#d5f8e3') if dark else (
            '#c8f2dc', '#a1dfbc', '#104c32')
        background = selected if styled.state & QStyle.StateFlag.State_Selected else normal
        styled.state &= ~QStyle.StateFlag.State_Selected
        styled.backgroundBrush = QBrush(QColor(background))
        palette = styled.palette
        palette.setColor(QPalette.ColorRole.Text, QColor(text))
        styled.palette = palette
        widget = styled.widget
        style = widget.style() if widget else QApplication.style()
        style.drawControl(QStyle.ControlElement.CE_ItemViewItem, styled, painter, widget)


class DataPanel(QWidget):
    def __init__(self):
        super().__init__()
        self.data = None
        self.font = ce.ui_font()

        self.energy_table = QTableWidget()
        self.energy_table.setItemDelegate(MinimumEnergyDelegate(self.energy_table))
        self.freq_table = QTableWidget()
        self.coord_table = QTableWidget()
        self.thermo_text = QTextEdit()
        self.level_view = ce.LevelWidget()
        self.ir_plot = ce.PlotWidget()
        self.uv_plot = ce.PlotWidget()
        self.scf_plot = ce.PlotWidget(integer_x=True)
        for table in (self.energy_table, self.freq_table, self.coord_table):
            table.setEditTriggers(QAbstractItemView.EditTrigger.NoEditTriggers)
            table.setSelectionBehavior(QAbstractItemView.SelectionBehavior.SelectRows)
            table.setAlternatingRowColors(True)
            table.verticalHeader().setVisible(False)
            table.setShowGrid(False)
            table.setWordWrap(False)
        self.energy_table.setFont(self.font)
        self.energy_table.horizontalHeader().setSectionResizeMode(
            QHeaderView.ResizeMode.ResizeToContents)
        self.energy_table.verticalHeader().setDefaultSectionSize(26)
        self.freq_table.setFont(self.font)
        self.freq_table.verticalHeader().setDefaultSectionSize(26)
        self.freq_table.horizontalHeader().setMinimumSectionSize(48)
        self.coord_table.setFont(self.font)
        self.coord_table.verticalHeader().setDefaultSectionSize(26)
        self.coord_table.horizontalHeader().setMinimumSectionSize(42)
        self.thermo_text.setReadOnly(True)
        self.thermo_text.setFont(self.font)

        self.coord_unit = QComboBox()
        self.coord_unit.addItems(["Å", "bohr"])
        add_item(self.coord_unit, Message("分数坐标", "Fractional"))
        bind_text(self.coord_unit, "setToolTip", Message("坐标单位：Å (10⁻¹⁰ m) / bohr (原子单位)"))
        self.coord_copy = text_widget(QPushButton, Message("复制坐标"))
        self.coord_save = text_widget(QPushButton, Message("导出坐标…"))
        coord_page = QWidget()
        cvl = QVBoxLayout(coord_page)
        cvl.setContentsMargins(8, 7, 8, 0)
        ctl = QHBoxLayout()
        ctl.addWidget(text_widget(QLabel, Message("单位")))
        ctl.addWidget(self.coord_unit)
        ctl.addStretch(1)
        ctl.addWidget(self.coord_copy)
        ctl.addWidget(self.coord_save)
        cvl.addLayout(ctl)
        self.coord_body = self.table_body(self.coord_table, Message("当前帧没有可显示的原子坐标。"))
        cvl.addWidget(self.coord_body, 1)

        self.tabs = QTabWidget()
        self.tabs.setObjectName("resultsTabs")
        self.tabs.tabBar().setObjectName("resultSections")
        self.tabs.tabBar().setDrawBase(False)
        self.tabs.setUsesScrollButtons(True)
        self.tabs.tabBar().setExpanding(False)
        self.energy_body = self.table_body(self.energy_table, Message("打开计算日志或结构文件后，可在此查看能量和帧。"))
        self.freq_body = self.table_body(self.freq_table, Message("当前文件没有振动频率数据。"))
        add_tab(self.tabs, self.energy_body, Message("能量"))
        add_tab(self.tabs, self.freq_body, Message("频率"))
        add_tab(self.tabs, self.thermo_text, Message("摘要"))
        add_tab(self.tabs, coord_page, Message("坐标"))
        add_tab(self.tabs, self.level_view, Message("轨道"))
        self.tabs.addTab(self.ir_plot, "IR")
        self.tabs.addTab(self.uv_plot, "UV-Vis")
        self.tabs.addTab(self.scf_plot, "SCF")
        self.tab_index = {"energy": 0, "freq": 1, "summary": 2,
                          "coords": 3, "levels": 4, "ir": 5, "uv": 6, "scf": 7}

        self.scf_combo = QComboBox()
        self.scf_combo.setMinimumWidth(120)
        self.iso_slider = QSlider(Qt.Orientation.Horizontal)
        self.iso_slider.setRange(0, 1000)
        self.iso_slider.setValue(767)
        self.iso_slider.setMaximumWidth(180)
        self.iso_pos = text_widget(QCheckBox, Message("正相位"))
        self.iso_pos.setChecked(True)
        self.iso_neg = text_widget(QCheckBox, Message("负相位"))
        self.iso_neg.setChecked(True)
        self.iso_label = QLabel("0.02")
        self.orbital_colors_btn = OrbitalColorButton(compact=True)
        self.orbital_colors_btn.hide()
        self.cube_combo = QComboBox()
        self.cube_combo.setMinimumWidth(90)
        self.ir_width = QSlider(Qt.Orientation.Horizontal)
        self.ir_width.setRange(5, 100)
        self.ir_width.setValue(20)
        self.ir_width.setMaximumWidth(120)
        self.ir_kind = QComboBox()
        self.ir_kind.addItems(["Gaussian", "Lorentzian"])
        bind_text(self.scf_combo, "setAccessibleName", Message("SCF 段"))
        bind_text(self.ir_width, "setAccessibleName", Message("光谱展宽"))
        bind_text(self.ir_kind, "setAccessibleName", Message("光谱展宽模型"))
        self.conv_btn = text_widget(QPushButton, Message("收敛曲线…"))
        self.scf_gjf_btn = text_widget(QPushButton, Message("导出 GJF…", "Export GJF…"))
        self.vib_btn = text_widget(QPushButton, Message("振动动画"))
        self.vib_btn.setCheckable(True)
        self.vib_paths = text_widget(QCheckBox, Message("运动路径", "Motion Paths"))
        bind_text(self.vib_paths, "setToolTip", Message(
            "双向箭头显示主要振动原子的往返范围。",
            "Double-ended arrows show the motion range of the main vibrating atoms."))
        self.vib_atoms = text_widget(QCheckBox, Message("高亮振动原子", "Highlight Vibrating Atoms"))
        bind_text(self.vib_atoms, "setToolTip", Message(
            "突出显示位移达到当前模式最大位移 25% 的原子。",
            "Highlight atoms with displacement at least 25% of the maximum for this mode."))
        self.vib_amplitude = QComboBox()
        bind_text(self.vib_amplitude, "setAccessibleName", Message("显示幅度", "Display Amplitude"))
        for scale in AMPLITUDE_OPTIONS:
            self.vib_amplitude.addItem(f"{scale:g}×", scale)
        self.locate_btn = text_widget(QPushButton, Message("定位频率原文"))
        self.orbital_btn = text_widget(QPushButton, Message("显示波函数轨道…", "Show Wavefunction Orbitals…"))
        self.quick_orbital_btn = text_widget(QPushButton, Message("一键出图…", "Batch Figures…"))
        self.tab_controls = (
            ({"freq"}, self.control_row(self.vib_btn, self.locate_btn)),
            ({"freq"}, self.control_row(self.vib_paths, self.vib_atoms,
                                        text_widget(QLabel, Message("显示幅度", "Amplitude")), self.vib_amplitude)),
            ({"levels"}, self.control_row(self.orbital_btn, self.quick_orbital_btn)),
            ({"ir", "uv"}, self.control_row(text_widget(QLabel, Message("展宽")), self.ir_width, self.ir_kind)),
            ({"scf"}, self.control_row(text_widget(QLabel, Message("SCF 段")), self.scf_combo,
                                       self.conv_btn, self.scf_gjf_btn)),
        )
        self.iso_row = self.control_row(
            text_widget(QLabel, Message("等值面")), self.cube_combo, self.iso_slider, self.iso_label,
            self.iso_pos, self.iso_neg, self.orbital_colors_btn,
        )
        bind_text(self.iso_slider, "setAccessibleName", Message("等值面阈值"))
        bind_text(self.cube_combo, "setAccessibleName", Message("Cube 数据集"))

        layout = QVBoxLayout(self)
        layout.setContentsMargins(0, 0, 0, 0)
        layout.setSpacing(7)
        layout.addWidget(self.tabs, 1)
        self.freq_source = QLabel()
        self.freq_source.setWordWrap(True)
        layout.addWidget(self.freq_source)
        for _, controls in self.tab_controls:
            layout.addWidget(controls)
        self.tabs.currentChanged.connect(self.update_tab_controls)
        self.update_tab_controls(0)
        self.set_data(None)

    @staticmethod
    def table_body(table, empty_text):
        body = QStackedWidget()
        body.addWidget(centered_message(empty_text))
        body.addWidget(table)
        return body

    @staticmethod
    def control_row(*widgets):
        row = QWidget()
        layout = QHBoxLayout(row)
        layout.setContentsMargins(0, 0, 0, 0)
        layout.setSpacing(7)
        for widget in widgets:
            layout.addWidget(widget)
        layout.addStretch()
        return row

    def update_tab_controls(self, index):
        self.freq_source.setVisible(bool(self.freq_source.text()) and
                                    index in (self.tab_index["freq"], self.tab_index["ir"]))
        for keys, controls in self.tab_controls:
            controls.setVisible(any(index == self.tab_index[key] for key in keys))

    def show_tab(self, key):
        self.tabs.setCurrentIndex(self.tab_index.get(key, 0))

    def apply_font(self):
        """全局字体变化后刷新表格与文本面板。"""
        self.font = ce.ui_font()
        for table in (self.energy_table, self.freq_table, self.coord_table):
            table.setFont(self.font)
            table.verticalHeader().setDefaultSectionSize(max(30, table.fontMetrics().height() + 10))
        self.thermo_text.setFont(self.font)
        self.update_summary()
        self.update_energy(self.energy_table.currentRow())
        self.update_freq()
        for widget in (self.level_view, self.ir_plot, self.uv_plot, self.scf_plot):
            widget.update()

    def set_data(self, data, frame_index=None, selected=()):
        self.data = data
        frames = data.get("frames", []) if data else []
        self.minimum_energy = min((e for frame in frames if (e := frame.get("energy")) is not None
                                   and math.isfinite(e)), default=None)
        self.update_energy(0 if frame_index is None else frame_index)
        self.update_freq()
        self.update_summary()
        index = (data or {}).get("defaultFrame", 0) if frame_index is None else frame_index
        frame = frames[index] if 0 <= index < len(frames) else (
            frames[0] if frames else None)
        self.update_coords(frame, selected)
        self.update_levels()
        self.update_spectra()
        segments = self.data.get("scfSegments", []) if self.data else []
        self.scf_combo.blockSignals(True)
        self.scf_combo.clear()
        for k, seg in enumerate(segments):
            add_item(self.scf_combo, Message("第 %d 段 (%d 轮)") % (k + 1, len(seg)), k)
        self.scf_combo.blockSignals(False)
        self.scf_combo.setEnabled(bool(segments))
        self.update_scf()

    def _set_item(self, table, row, col, text, color=None, align=None,
                  user_data=None, font=None):
        item = QTableWidgetItem(str(display(text)))
        if font is not None:
            item.setFont(font)
        if color:
            item.setForeground(QColor(color))
        if align is not None:
            item.setTextAlignment(align)
        if user_data is not None:
            item.setData(Qt.ItemDataRole.UserRole, user_data)
        table.setItem(row, col, item)
        return item

    def reference_energy(self):
        if not self.data or not self.data.get("frames"):
            return None
        for frame in self.data["frames"]:
            if "point 0" in frame["label"].lower() or "ts" in frame["label"].lower():
                if frame.get("energy") is not None:
                    return frame["energy"]
        for frame in self.data["frames"]:
            if frame.get("energy") is not None:
                return frame["energy"]
        return None

    def update_energy(self, current=0):
        frames = self.data.get("frames", []) if self.data else []
        self.energy_body.setCurrentIndex(int(bool(frames)))
        self.energy_table.clear()
        self.energy_table.setColumnCount(5)
        bind_text(self.energy_table, "setHorizontalHeaderLabels", [Message("序号"), Message("步骤标签", "Step"),
                  Message("能量 / Eh"), Message("相对能 / kcal/mol", "Rel. E / kcal/mol"), Message("原文行", "Line")])
        self.energy_table.horizontalHeader().setSectionResizeMode(1, QHeaderView.ResizeMode.Stretch)
        self.energy_table.setRowCount(len(frames))
        ref = self.reference_energy()
        center = Qt.AlignmentFlag.AlignHCenter | Qt.AlignmentFlag.AlignVCenter
        right = Qt.AlignmentFlag.AlignRight | Qt.AlignmentFlag.AlignVCenter
        left = Qt.AlignmentFlag.AlignLeft | Qt.AlignmentFlag.AlignVCenter
        for column, alignment in enumerate((center, left, right, right, center)):
            header_item = self.energy_table.horizontalHeaderItem(column)
            if header_item is not None:
                header_item.setTextAlignment(alignment)
        for i, frame in enumerate(frames):
            e = frame.get("energy")
            is_minimum = self.is_minimum_energy(e)
            rel = ""
            if e is not None and ref is not None:
                rel = "%.3f" % ce.energy_value(e, "kcal/mol", ref)
            self._set_item(self.energy_table, i, 0, i + 1, user_data=i, align=center)
            label_text = frame["label"] + MINIMUM_STEP_SUFFIX if is_minimum else frame["label"]
            label = self._set_item(self.energy_table, i, 1, label_text, align=left)
            label.setToolTip(display(label_text))
            self._set_item(self.energy_table, i, 2,
                           "%.8f" % e if e is not None else "—", align=right)
            self._set_item(self.energy_table, i, 3, rel, align=right)
            src = frame.get("scfLine") or frame.get("line")
            self._set_item(self.energy_table, i, 4, str(src or "—"), align=center)
            if is_minimum:
                for column in range(self.energy_table.columnCount()):
                    self.energy_table.item(i, column).setData(MINIMUM_ENERGY_ROLE, True)
        if 0 <= current < len(frames):
            self.energy_table.selectRow(current)

    def is_minimum_energy(self, energy):
        return self.minimum_energy is not None and energy == self.minimum_energy

    def frequency_note(self):
        rows = (self.data or {}).get("freqRows", [])
        if not rows:
            return Message("")
        step = self.data.get("freqFrame")
        label = (Message("Step %d") % (step + 1) if step is not None else
                 Message("未匹配结构", "No matching geometry"))
        note = Message("振动来源 · %s · 原文第 %d 行", "Vibrations · %s · line %d") % (label, rows[0]["line"])
        if not self.data.get("freqNormal", True):
            note += Message(" · 未正常结束，数据可能不全", " · Incomplete job, check modes")
        return note

    def update_freq(self):
        rows = self.data.get("freqRows", []) if self.data else []
        bind_text(self.freq_source, "setText", self.frequency_note())
        self.update_tab_controls(self.tabs.currentIndex())
        self.freq_body.setCurrentIndex(int(bool(rows)))
        self.vib_btn.setEnabled(bool(rows))
        self.locate_btn.setEnabled(bool(rows))
        self.freq_table.clear()
        self.freq_table.setColumnCount(5)
        bind_text(self.freq_table, "setHorizontalHeaderLabels", [Message("模式"), Message("频率 / cm⁻¹"), Message("IR 强度"), Message("类型"), Message("原文行")])
        header = self.freq_table.horizontalHeader()
        for column in range(4):
            header.setSectionResizeMode(column, QHeaderView.ResizeMode.Fixed)
        header.setSectionResizeMode(4, QHeaderView.ResizeMode.Stretch)
        for column, width in enumerate((58, 132, 104, 104)):
            header.resizeSection(column, width)
        self.freq_table.setRowCount(len(rows))
        align = Qt.AlignmentFlag.AlignRight | Qt.AlignmentFlag.AlignVCenter
        center = Qt.AlignmentFlag.AlignHCenter | Qt.AlignmentFlag.AlignVCenter
        left = Qt.AlignmentFlag.AlignLeft | Qt.AlignmentFlag.AlignVCenter
        for column, alignment in enumerate((center, align, align, left, center)):
            header_item = self.freq_table.horizontalHeaderItem(column)
            if header_item is not None:
                header_item.setTextAlignment(alignment)
        imaginary_marker = QPixmap(10, 10)
        imaginary_marker.fill(Qt.GlobalColor.transparent)
        painter = QPainter(imaginary_marker)
        painter.setRenderHint(QPainter.RenderHint.Antialiasing)
        painter.setPen(Qt.PenStyle.NoPen)
        imaginary_color = status_color(self.freq_table)
        painter.setBrush(QColor(imaginary_color))
        painter.drawEllipse(1, 1, 8, 8)
        painter.end()
        imaginary_icon = QIcon(imaginary_marker)
        blank_marker = QPixmap(10, 10)
        blank_marker.fill(Qt.GlobalColor.transparent)
        blank_icon = QIcon(blank_marker)
        for i, row in enumerate(rows):
            color = imaginary_color if row["imag"] else None
            value = -abs(row["freq"]) if row["imag"] else row["freq"]
            self._set_item(self.freq_table, i, 0, row["index"], color, center, i)
            self._set_item(self.freq_table, i, 1, "%.4f" % value, color, align, i)
            self._set_item(self.freq_table, i, 2,
                           "%.4f" % row["ir"] if row.get("ir") is not None else "—",
                           color, align, i)
            kind = self._set_item(self.freq_table, i, 3,
                                  Message("虚频") if row["imag"] else Message("实频"), color, left, i)
            kind.setIcon(imaginary_icon if row["imag"] else blank_icon)
            self._set_item(self.freq_table, i, 4, str(row["line"]), color, center, i)

    def update_summary(self):
        if not self.data:
            bind_text(self.thermo_text, "setPlainText", Message("未载入文件"))
            return

        font_css = "font-family: '%s'; font-size: %dpt;" % (
            self.font.family().replace("'", ""), max(8, self.font.pointSize()))
        blocks = []

        def add(message):
            zh = str(message)
            en = message.english if isinstance(message, Message) else zh
            if blocks and blocks[-1]["kind"] == "text":
                blocks[-1]["zh"].append(zh)
                blocks[-1]["en"].append(en)
            else:
                blocks.append({"kind": "text", "zh": [zh], "en": [en]})

        add(Message("文件: %s") % self.data["name"])
        add(Message("类型: %s") % self.data["type"])
        add(Message("方法: %s") % (self.data.get("method") or "—"))
        add(Message("电荷 / 多重度: %s / %s") % tuple(
            self.data[k] if self.data.get(k) is not None else "—" for k in ("charge", "mult")))
        add(Message("化学计量: %s") % (self.data.get("stoich") or "—"))
        add(Message("帧数: %d    频率数: %d") % (len(self.data.get("frames", [])),
                                      len(self.data.get("freqs", []))))
        if self.data.get("freqRows"):
            add(self.frequency_note())
        termination = self.data.get("termination")
        if self.data.get("parse_note"):
            add(self.data["parse_note"])
        if self.data.get("energy_kind"):
            add(Message("能量类型: %s", "Energy type: %s") % self.data["energy_kind"])
        if self.data.get("unfinished"):
            add(Message("最后任务未见正常终止，请复核。","No normal termination for final job. Review output."))
        if termination:
            add(Message("最后终止记录 · 第 %d 行 · %s") % (termination[1], termination[0]))
        energies = [frame for frame in self.data.get("frames", []) if frame.get("energy") is not None]
        if energies:
            frame = energies[-1]
            add(Message("末个结构帧记录能量 %.8f Eh · 第 %s 行") %
                (frame["energy"], frame.get("scfLine") or "—"))

        abstract = self.data.get("abstract") or {}
        add("")
        add(Message("SCF / 优化摘要", "SCF / Optimization Abstract"))
        add("------------------------------------------------------------")
        scf = abstract.get("scf")
        if scf:
            add(Message("SCF Done: E(%s) = %.9f A.U. after %s cycles · 第 %s 行",
                        "SCF Done: E(%s) = %.9f A.U. after %s cycles · line %s") %
                (scf["method"], scf["energy"],
                 scf.get("cycles") if scf.get("cycles") is not None else "—",
                 scf.get("line") or "—"))
        else:
            add(Message("（文件里没有找到 SCF Done 记录）",
                        "(No SCF Done record found)"))
        dipole = abstract.get("dipole") or self.data.get("dipole")
        if dipole:
            add(Message("偶极矩 / Debye: X=%.5f  Y=%.5f  Z=%.5f  Tot=%.5f",
                        "Dipole / Debye: X=%.5f  Y=%.5f  Z=%.5f  Tot=%.5f") %
                (dipole["x"], dipole["y"], dipole["z"], dipole["tot"]))
            add(Message("偶极矩 / a.u.: X=%.6f  Y=%.6f  Z=%.6f",
                        "Dipole / a.u.: X=%.6f  Y=%.6f  Z=%.6f") %
                (dipole["x"] / DEBYE_PER_AU, dipole["y"] / DEBYE_PER_AU,
                 dipole["z"] / DEBYE_PER_AU))
        cart = abstract.get("cartesian")
        if cart:
            add(Message("Cartesian Forces: Max %.9g  RMS %.9g · 第 %s 行",
                        "Cartesian Forces: Max %.9g  RMS %.9g · line %s") %
                (cart["max"], cart["rms"], cart.get("line") or "—"))
        internal = abstract.get("internal")
        if internal:
            add(Message("Internal Forces:  Max %.9g  RMS %.9g · 第 %s 行",
                        "Internal Forces:  Max %.9g  RMS %.9g · line %s") %
                (internal["max"], internal["rms"], internal.get("line") or "—"))
        convergence = abstract.get("convergence") or []
        if convergence:
            add("")
            add(Message("收敛判据（最后一次完整记录）", "Convergence criteria (last complete block)"))
            blocks.append({"kind": "convergence", "rows": convergence})
            add("")
        predicted = abstract.get("predicted")
        if predicted:
            add(Message("Predicted change in Energy = %.9g · 第 %d 行",
                        "Predicted change in Energy = %.9g · line %d") %
                (predicted["value"], predicted["line"]))

        add("")
        thermo = self.data.get("thermo", {})
        earlier = self.data.get("freqThermo", {})
        if not (thermo or earlier):
            add(Message("（文件里没有找到热化学数据）",
                        "(No thermochemistry data found)"))
        for values, heading in (
            (thermo, Message("热化学（末任务段）", "Thermochemistry (final job)")),
            (earlier, Message("热化学（前序频率任务）", "Thermochemistry (earlier frequency job)")),
        ):
            if values:
                add(heading)
                thermo_rows = [(THERMO_NAMES.get(key, key), "%.6f" % values[key]["value"], "Eh",
                                str(values[key]["line"])) for key, _ in THERMO_LABELS if key in values]
                blocks.append({"kind": "thermo", "rows": thermo_rows})

        def render_text(lines):
            return "<pre style=\"%s margin: 0;\">%s</pre>" % (
                font_css, html_escape("\n".join(lines)))

        def localized(value, english):
            if isinstance(value, Message) and english:
                return value.english
            return str(value)

        def render_convergence(rows, english):
            headers = (("Criteria", "Value", "Threshold", "Status", "Line") if english else
                       ("判据", "数值", "阈值", "判定", "行"))
            widths = (146, 86, 86, 48, 46)
            header_aligns = ("left", "right", "right", "center", "center")
            cells = []
            for header, width, alignment in zip(headers, widths, header_aligns):
                cells.append('<th width="%d" align="%s">%s</th>' %
                             (width, alignment, html_escape(header)))
            body = ["<tr>%s</tr>" % "".join(cells)]
            for row in rows:
                passed = bool(row["converged"])
                status = "YES" if passed else "NO"
                color = status_color(self.thermo_text, passed)
                body.append(
                    "<tr>"
                    '<td align="left">%s</td>'
                    '<td align="right">%.6f</td>'
                    '<td align="right">%.6f</td>'
                    '<td align="center"><span style="color: %s; font-weight: bold;">%s</span></td>'
                    '<td align="center">%d</td>'
                    "</tr>" % (html_escape(str(row["item"])), row["value"], row["threshold"],
                               color, status, row["line"]))
            return ('<table cellspacing="0" cellpadding="1" border="0" '
                    'style="%s border-collapse: collapse;">%s</table>' %
                    (font_css, "".join(body)))

        def render_thermo(rows, english):
            headers = (("Property", "Value", "Unit", "Line") if english else
                       ("项目", "数值", "单位", "行"))
            widths = (190, 88, 40, 54)
            header_aligns = ("left", "right", "center", "center")
            cells = []
            for header, width, alignment in zip(headers, widths, header_aligns):
                cells.append('<th width="%d" align="%s">%s</th>' %
                             (width, alignment, html_escape(header)))
            body = ["<tr>%s</tr>" % "".join(cells)]
            for name, value, unit, line in rows:
                body.append(
                    "<tr>"
                    '<td align="left">%s</td>'
                    '<td align="right">%s</td>'
                    '<td align="center">%s</td>'
                    '<td align="center">%s</td>'
                    "</tr>" % (html_escape(localized(name, english)), html_escape(value),
                               html_escape(unit), html_escape(line)))
            return ('<table cellspacing="0" cellpadding="1" border="0" '
                    'style="%s border-collapse: collapse;">%s</table>' %
                    (font_css, "".join(body)))

        fragments = []
        for english in (False, True):
            parts = []
            for block in blocks:
                if block["kind"] == "text":
                    parts.append(render_text(block["en"] if english else block["zh"]))
                elif block["kind"] == "thermo":
                    parts.append(render_thermo(block["rows"], english))
                else:
                    parts.append(render_convergence(block["rows"], english))
            fragments.append("".join(parts))
        bind_text(self.thermo_text, "setHtml", Message(fragments[0], fragments[1]))

    def update_levels(self):
        self.level_view.set_data(self.data.get("orbitals", {}) if self.data else {})

    def update_spectra(self):
        if not self.data:
            self.ir_plot.set_data(Message("IR 光谱"), Message("波数 / cm⁻¹"), Message("强度"), [], [])
            self.uv_plot.set_data(Message("UV-Vis 光谱"), Message("波长 / nm"), Message("振子强度"), [], [])
            return
        width = self.ir_width.value() / 4.0
        kind = self.ir_kind.currentText().lower()
        rows = [r for r in self.data.get("freqRows", [])
                if r["freq"] > 0 and r.get("ir") is not None]
        sticks = [(r["freq"], r["ir"], '#94a3b8') for r in rows]
        curve = []
        if rows:
            xs = np.linspace(max(0, min(r["freq"] for r in rows) - 200),
                             max(r["freq"] for r in rows) + 200, 600)
            ys = ce.broaden(xs, [r["freq"] for r in rows],
                            [r["ir"] for r in rows], width, kind)
            curve = [("ir", '#2563eb', list(zip(xs.tolist(), ys.tolist())))]
        self.ir_plot.set_data(Message("IR 光谱（%s 展宽 %.1f cm⁻¹）") %
                              (self.ir_kind.currentText(), width),
                              Message("波数 / cm⁻¹"), Message("相对强度"),
                              [{"color": c, "points": pts} for _, c, pts in curve],
                              sticks)
        excited = self.data.get("excited", [])
        uv_sticks = [(s["nm"], s["f"], '#94a3b8') for s in excited]
        uv_curve = []
        if excited:
            xs = np.linspace(max(150, min(s["nm"] for s in excited) - 100),
                             max(s["nm"] for s in excited) + 100, 600)
            ys = ce.broaden(xs, [s["nm"] for s in excited],
                            [s["f"] for s in excited], width * 8, kind)
            uv_curve = [{"color": '#7c3aed', "points": list(zip(xs.tolist(), ys.tolist()))}]
        self.uv_plot.set_data(Message("UV-Vis 光谱（TDDFT）"), Message("波长 / nm"), Message("f / 相对强度"),
                              uv_curve, uv_sticks)

    def update_scf(self):
        self.scf_gjf_btn.setEnabled(self.scf_frame() is not None)
        self.scf_plot.selected = None
        segments = self.data.get("scfSegments", []) if self.data else []
        if not segments:
            self.scf_plot.set_data(Message("SCF 收敛"), Message("循环"), "log₁₀(|ΔE| / Eh)", [], [])
            return
        idx = min(self.scf_combo.currentIndex(), len(segments) - 1)
        if idx < 0:
            idx = 0
        seg = segments[idx]
        final = seg[-1][1]
        pts = [(c, math.log10(abs(e - final) + 1e-16)) for c, e in seg]
        self.scf_plot.set_data(Message("SCF 收敛（第 %d 段，末能量 %.8f Eh）") % (idx + 1, final),
                               Message("SCF 循环"), "log₁₀(|ΔE| / Eh)",
                               [{"color": '#059669', "points": pts}], [],
                               markers=True)

    def scf_frame(self):
        frames = (self.data or {}).get("scfFrames", [])
        index = self.scf_combo.currentIndex()
        return frames[index] if 0 <= index < len(frames) else None

    def update_coords(self, frame, selected=None):
        """Prepare a display copy so fractional coordinates never alter the source."""
        atoms = frame.get("atoms", []) if frame else []
        with QSignalBlocker(self.coord_unit):
            periodic = bool(atoms and frame.get("cell"))
            self.coord_unit.model().item(2).setEnabled(periodic)
            if not periodic and self.coord_unit.currentIndex() == 2:
                self.coord_unit.setCurrentIndex(0)
        if self.coord_unit.currentIndex() == 2:
            xyz = np.asarray(atoms)[:, 1:4] @ np.linalg.inv(frame["cell"])
            atoms = [[a[0], *v] for a, v in zip(atoms, xyz.tolist())]
        self.coord_atoms = atoms
        self.coord_body.setCurrentIndex(int(bool(atoms)))
        self.coord_copy.setEnabled(bool(atoms))
        self.coord_save.setEnabled(bool(atoms))
        self.coord_table.clear()
        self.coord_table.setRowCount(len(atoms))
        self.coord_table.setColumnCount(5)
        bind_text(self.coord_table, "setHorizontalHeaderLabels", [Message("序号"), Message("元素"), "X", "Y", "Z"])
        header = self.coord_table.horizontalHeader()
        header.setSectionResizeMode(QHeaderView.ResizeMode.ResizeToContents)
        for col in (2, 3, 4):
            header.setSectionResizeMode(col, QHeaderView.ResizeMode.Stretch)
        center = Qt.AlignmentFlag.AlignHCenter | Qt.AlignmentFlag.AlignVCenter
        for col in range(self.coord_table.columnCount()):
            header_item = self.coord_table.horizontalHeaderItem(col)
            if header_item is not None:
                header_item.setTextAlignment(center)
        factor = 1.0 / ce.BOHR_TO_ANG if self.coord_unit.currentIndex() == 1 else 1.0
        for i, atom in enumerate(atoms):
            sym = Z_SYMBOL.get(atom[0], str(atom[0]))
            self._set_item(self.coord_table, i, 0, i + 1, align=center, user_data=i)
            self._set_item(self.coord_table, i, 1, sym, align=center)
            for col in range(3):
                self._set_item(self.coord_table, i, 2 + col,
                               "%.6f" % (atom[1 + col] * factor), align=center)
        self.highlight_coord_selection(selected or [])

    def highlight_coord_selection(self, selected):
        """同步 3D 视窗里的原子选择到坐标表高亮。"""
        sel = set(selected or [])
        palette = self.coord_table.palette()
        normal = palette.color(QPalette.ColorRole.Base)
        alt = palette.color(QPalette.ColorRole.AlternateBase)
        active = palette.color(QPalette.ColorRole.Highlight)
        for row in range(self.coord_table.rowCount()):
            item = self.coord_table.item(row, 0)
            idx = item.data(Qt.ItemDataRole.UserRole) if item else None
            bg = active if idx in sel else (alt if row % 2 else normal)
            for col in range(self.coord_table.columnCount()):
                cell = self.coord_table.item(row, col)
                if cell is not None:
                    cell.setBackground(bg)

    def coord_text(self):
        """当前坐标表内容，制表符分隔（便于复制或存成数据文件）。"""
        lines = [Message("序号\t元素\tX\tY\tZ")]
        unit = self.coord_unit.currentText()
        lines[0] += Message("\t单位:") + unit
        factor = 1.0 / ce.BOHR_TO_ANG if self.coord_unit.currentIndex() == 1 else 1.0
        for i, (number, *xyz) in enumerate(getattr(self, "coord_atoms", ()), 1):
            lines.append("\t".join([str(i), Z_SYMBOL.get(number, str(number)),
                                    *coordinate_fields(v * factor for v in xyz)]))
        return display(Message("\n").join(lines))


class ConvergenceDialog(QDialog):
    """收敛曲线、逐步能量和能量换算控件。"""

    def __init__(self, main):
        super().__init__(main)
        self.main = main
        bind_text(self, "setWindowTitle", Message("ChemView · 收敛曲线"))
        self.setFont(ce.ui_font_rel(1))  # 收敛窗口整体比主界面大一档
        self.resize(1240, 740)
        self.points = []
        self.frame_map = []
        self.selected = 0

        top = QHBoxLayout()
        self.source = QComboBox()
        add_items(self.source, [Message("优化步（帧）"), Message("SCF 迭代")])
        self.scf_combo = QComboBox()
        top.addWidget(text_widget(QLabel, Message("数据来源")))
        top.addWidget(self.source)
        top.addWidget(text_widget(QLabel, Message("SCF 段")))
        top.addWidget(self.scf_combo)
        top.addStretch(1)

        self.plot = ce.PlotWidget(integer_x=True, drag_zoom=True)
        bind_text(self.plot, "setToolTip", Message(
            "按住左键向右下框选放大，向左上拖动退回一级缩放。",
            "Drag down and right to zoom in. Drag up and left to go back one zoom level."))
        self.plot.monochrome = True
        self.plot.setMinimumWidth(480)
        self.plot.scale = 1.4  # 高分辨率模式：更大的标记、刻度、边距
        self.plot.font_delta = 1  # 图表字体与右侧表格保持同一档
        self.plot.point_clicked.connect(self.on_plot_click)
        self.table = QTableWidget()
        self.table.setHorizontalHeader(ce.ScientificHeader(Qt.Orientation.Horizontal, self.table))
        self.table.setColumnCount(2)
        bind_text(self.table, "setHorizontalHeaderLabels", [Message("步数"), Message("能量")])
        self.table.horizontalHeader().setSectionResizeMode(
            0, QHeaderView.ResizeMode.ResizeToContents)
        self.table.horizontalHeader().setSectionResizeMode(
            1, QHeaderView.ResizeMode.Stretch)
        self.table.setSelectionBehavior(QAbstractItemView.SelectionBehavior.SelectRows)
        self.table.setSelectionMode(QAbstractItemView.SelectionMode.SingleSelection)
        self.table.setEditTriggers(QAbstractItemView.EditTrigger.NoEditTriggers)
        self.table.setAlternatingRowColors(True)
        self.table.setShowGrid(False)
        self.table.verticalHeader().hide()
        self.table.setMinimumWidth(300)
        self.table.setFont(ce.ui_font_rel(1))
        self.table.verticalHeader().setDefaultSectionSize(30)
        self.table.currentCellChanged.connect(self.on_table_selected)

        self.copy_btn = text_widget(QPushButton, Message("复制表格"))
        self.recount = text_widget(QCheckBox, Message("换算"))
        self.recount.setChecked(True)
        self.unit = ce.energy_units()
        self.ref_edit = QLineEdit()
        self.ref_edit.setMinimumWidth(105)
        bind_text(self.ref_edit, "setToolTip", Message("参考能量（Eh），默认取末个数据点",
                                                     "Reference energy (Eh), defaulting to the last data point"))
        self.factor_edit = QLineEdit(str(ce.ENERGY_FACTORS[self.unit.currentData()]))
        self.factor_edit.setMinimumWidth(58)
        bind_text(self.factor_edit, "setToolTip", Message("能量换算因子"))
        self.ok_btn = text_widget(QPushButton, Message("应用"))
        # 控件分两行，字号放大时也不会互相挤压或截断
        ctrl = QHBoxLayout()
        ctrl.addStretch(1)
        ctrl.addWidget(self.copy_btn)
        ctrl.addWidget(self.recount)
        ctrl.addWidget(text_widget(QLabel, Message("单位")))
        ctrl.addWidget(self.unit)
        ctrl.addStretch(1)
        ctrl.addWidget(self.ok_btn)

        ctrl2 = QHBoxLayout()
        ctrl2.addStretch(1)
        ctrl2.addWidget(text_widget(QLabel, Message("参考能量 / Eh")))
        ctrl2.addWidget(self.ref_edit, 1)
        ctrl2.addWidget(QLabel("×"))
        ctrl2.addWidget(self.factor_edit)

        right = QWidget()
        right.setMaximumWidth(520)
        rl = QVBoxLayout(right)
        rl.setContentsMargins(0, 0, 0, 0)
        rl.addWidget(self.table, 1)
        rl.addLayout(ctrl)
        rl.addLayout(ctrl2)

        splitter = QSplitter(Qt.Orientation.Horizontal)
        splitter.addWidget(self.plot)
        splitter.addWidget(right)
        splitter.setStretchFactor(0, 3)
        splitter.setStretchFactor(1, 1)
        splitter.setSizes([760, 420])
        self.splitter = splitter

        self.set_frame_btn = text_widget(QPushButton, Message("跳到结构帧"))
        self.set_frame_btn.setProperty("primary", True)
        self.gjf_btn = text_widget(QPushButton, Message("导出 GJF…", "Export GJF…"))
        self.workbench_btn = text_widget(QPushButton, Message("查看工作台", "View Workbench"))
        self.picture_btn = text_widget(QPushButton, Message("复制图表"))
        self.close_btn = text_widget(QPushButton, Message("关闭"))
        bottom = QHBoxLayout()
        bottom.addWidget(self.set_frame_btn)
        bottom.addWidget(self.gjf_btn)
        bottom.addWidget(self.workbench_btn)
        bottom.addWidget(self.picture_btn)
        bottom.addStretch(1)
        bottom.addWidget(self.close_btn)

        layout = QVBoxLayout(self)
        layout.setContentsMargins(14, 13, 14, 13)
        layout.setSpacing(10)
        layout.addLayout(top)
        layout.addWidget(splitter, 1)
        layout.addLayout(bottom)

        self.source.currentIndexChanged.connect(self.reload_data)
        self.scf_combo.currentIndexChanged.connect(self.reload_data)
        self.unit.currentIndexChanged.connect(self.on_unit_changed)
        self.recount.toggled.connect(self.refresh)
        self.ref_edit.editingFinished.connect(self.refresh)
        self.factor_edit.editingFinished.connect(self.refresh)
        self.copy_btn.clicked.connect(self.copy_table)
        self.ok_btn.clicked.connect(self.refresh)
        self.set_frame_btn.clicked.connect(self.set_custom_frame)
        self.gjf_btn.clicked.connect(self.export_gjf)
        self.workbench_btn.clicked.connect(lambda: self.main.results.reveal_workbench(self))
        self.picture_btn.clicked.connect(self.copy_picture)
        self.close_btn.clicked.connect(self.close)
        self.reload_data()

    def apply_font(self):
        """主窗口字体菜单变化后同步收敛窗口。"""
        font = ce.ui_font_rel(1)
        self.setFont(font)
        self.table.setFont(font)
        self.table.verticalHeader().setDefaultSectionSize(30)
        self.plot.font_delta = 1
        self.plot.update()

    def showEvent(self, event):
        super().showEvent(event)
        QTimer.singleShot(0, self._apply_split)

    def _apply_split(self):
        width = max(700, self.width())
        self.splitter.setSizes([int(width * 0.64), int(width * 0.36)])

    def reload_data(self):
        data = self.main.data or {}
        segments = data.get("scfSegments", [])
        segment_index = max(0, min(self.scf_combo.currentIndex(), len(segments) - 1))
        self.scf_combo.blockSignals(True)
        self.scf_combo.clear()
        for k, seg in enumerate(segments):
            add_item(self.scf_combo, Message("第 %d 段 (%d 轮)") % (k + 1, len(seg)), k)
        self.scf_combo.setCurrentIndex(segment_index if segments else -1)
        self.scf_combo.blockSignals(False)
        is_scf = self.source.currentIndex() == 1
        self.scf_combo.setEnabled(is_scf and bool(segments))
        points, frame_map = [], []
        if is_scf:
            if segments:
                points = [(float(c), float(e)) for c, e in segments[segment_index] if math.isfinite(e)]
                mapped = data.get("scfFrames", [])
                frame = mapped[segment_index] if segment_index < len(mapped) else None
                frame_map = [frame] * len(points)
        else:
            for i, frame in enumerate(data.get("frames", [])):
                energy = frame.get("energy")
                if energy is not None and math.isfinite(energy):
                    points.append((float(i + 1), float(energy)))
                    frame_map.append(i)
        self.points = points
        self.frame_map = frame_map
        if points:
            self.ref_edit.setText(str(points[-1][1]))
        self.selected = 0 if points else -1
        self.refresh()

    def effective_unit(self):
        return self.unit.currentData() if self.recount.isChecked() else "original"

    def display_points(self):
        if not self.points:
            return []
        standard_factor = ce.ENERGY_FACTORS.get(self.effective_unit())
        if standard_factor is None:
            return list(self.points)
        try:
            ref = float(self.ref_edit.text())
        except ValueError:
            ref = self.points[-1][1]
        try:
            factor = float(self.factor_edit.text())
        except ValueError:
            factor = standard_factor
        if not math.isfinite(ref):
            ref = self.points[-1][1]
        if not math.isfinite(factor):
            factor = standard_factor
        return [(x, (energy - ref) * factor) for x, energy in self.points]

    def refresh(self):
        points = self.display_points()
        unit = self.effective_unit()
        relative = unit != "original"
        self.ref_edit.setEnabled(relative)
        self.factor_edit.setEnabled(relative)
        self.plot.include_zero = relative
        ylabel = ce.energy_label(unit)
        title = Message("SCF 收敛") if self.source.currentIndex() == 1 else Message("结构优化收敛")
        minimum = min(range(len(self.points)), key=lambda i: self.points[i][1], default=None)
        annotation = None
        if minimum is not None:
            step, value = points[minimum]
            annotation = (minimum, Message("最低能量 · 第 %d 步 · %s %s", "Minimum energy · Step %d · %s %s") %
                          (int(step), f"{value:.8g}", unit if relative else "Eh"))
        self.plot.set_data(title, Message("步数"), ylabel,
                           [{"color": '#244e95', "points": points}], markers=True, point_annotation=annotation)
        self.plot.selected = self.selected
        self.plot.update()
        self.table.blockSignals(True)
        bind_text(self.table, "setHorizontalHeaderLabels", [Message("步数"), ylabel])
        self.table.setRowCount(len(points))
        for i, (x, value) in enumerate(points):
            self._set_cell(i, 0, "%d" % int(x))
            self._set_cell(i, 1, "%.8f" % value)
        if annotation is not None:
            for column in range(2):
                item = self.table.item(minimum, column)
                item.setForeground(QColor(status_color(self.table, success=True)))
                item.setToolTip(display(annotation[1]))
        if 0 <= self.selected < len(points):
            self.table.setCurrentCell(self.selected, 0)
        self.table.blockSignals(False)
        self.update_frame_buttons()

    def _set_cell(self, row, col, text):
        item = QTableWidgetItem(text)
        if col == 1:
            item.setTextAlignment(Qt.AlignmentFlag.AlignRight)
        self.table.setItem(row, col, item)

    def on_table_selected(self, row, *_):
        self.selected = row
        self.plot.selected = row
        self.plot.update()
        self.update_frame_buttons()
        self.set_custom_frame()

    def on_plot_click(self, index):
        if self.table.currentRow() == index:
            self.set_custom_frame()
        else:
            self.table.setCurrentCell(index, 0)
        self.table.scrollToItem(self.table.item(index, 0))

    def on_unit_changed(self):
        factor = ce.ENERGY_FACTORS.get(self.unit.currentData())
        self.factor_edit.setText(str(factor) if factor is not None else "")
        self.refresh()

    def copy_table(self):
        lines = ["\t".join(self.table.horizontalHeaderItem(column).text() for column in range(2))]
        for x, value in self.display_points():
            lines.append("%d\t%.8f" % (int(x), value))
        QApplication.clipboard().setText("\n".join(lines))
        self.main.statusBar().showMessage(display(Message("收敛数据已复制到剪贴板")), 3000)

    def copy_picture(self):
        # 3 倍分辨率离屏渲染，粘贴到文档/幻灯片时仍然清晰
        size = self.plot.size()
        factor = 3
        img = QImage(size.width() * factor, size.height() * factor,
                     QImage.Format.Format_ARGB32)
        img.fill(Qt.white)
        painter = QPainter(img)
        painter.scale(factor, factor)
        self.plot.draw(painter, QRectF(0, 0, size.width(), size.height()))
        painter.end()
        QApplication.clipboard().setImage(img)
        self.main.statusBar().showMessage(
            display(Message("收敛曲线图片已复制到剪贴板（%d×%d）") % (img.width(), img.height())), 3000)

    def set_custom_frame(self):
        index = self.current_frame()
        if index is not None:
            self.main.results.locate_geometry(index)
            self.main.statusBar().showMessage(
                display(Message("已切换到第 %d 帧（Step %d）") % (index + 1, self.selected + 1)), 3000)
        elif 0 <= self.selected < len(self.points):
            self.main.statusBar().showMessage(
                display(Message("该数据点没有明确对应的坐标。", "No geometry is linked to this point.")), 3000)

    def current_frame(self):
        return self.frame_map[self.selected] if 0 <= self.selected < len(self.frame_map) else None

    def update_frame_buttons(self):
        enabled = self.current_frame() is not None
        for button in (self.set_frame_btn, self.gjf_btn, self.workbench_btn):
            button.setEnabled(enabled)

    def export_gjf(self):
        index = self.current_frame()
        if index is not None:
            self.main.results.export_frame_gjf(self, index)


@dataclass(eq=False)
class OpenDocument:
    path: str | None = None
    encoding: str = "utf-8"
    result_type: str | None = None
    data: dict | None = None
    data_revision: int | None = None
    editor: CodeEditor = field(default_factory=CodeEditor)
    view: MolView = field(default_factory=MolView)
    result_tab: int = 0
    frequency_row: int = -1
    scf_segment: int = 0

    @property
    def name(self):
        if self.path:
            return os.path.basename(self.path)
        if self.data:
            return self.data["name"]
        return Message("未命名", "Untitled")


def read_document(path, result_type=None, *, prepare=False, current=None):
    if Path(path).suffix.lower() in crystal_files.GRID_EXTENSIONS:
        cube = crystal_files.read_volume(path, current)
        surface = make_surface(cube, 0, cube["initial_level"], 32, True, True, None) if prepare else None
        return "grid", (current, cube, surface)
    if Path(path).suffix.lower() == view_file.EXTENSION:
        saved, grids = view_file.read_view(path)
        surface = None
        if prepare and "cube" in grids:
            index, level, detail, positive, negative = saved["isosurface"]
            surface = make_surface(grids["cube"], index, level, detail, positive, negative, grids.get("esp"))
        return "view", (saved, grids, surface)
    with open(path, "rb") as fh:
        prefix = fh.peek(3)[:3]
        encoding = "utf-16" if prefix.startswith((b"\xff\xfe", b"\xfe\xff")) else (
            "utf-8-sig" if prefix == b"\xef\xbb\xbf" else "utf-8")
        text = TextIOWrapper(fh, encoding=encoding, errors="replace").read()
    data = parse_ampac(text, path) if result_type == "AMPAC" else parse_content(text, path)
    cube = data.get("cube")
    surface = make_surface(cube, 0, cube.get("initial_level", .02), 32, True, True, None) if prepare and cube else None
    return "text", (data, text, encoding, surface)


class OpenFileWorker(QThread):
    def __init__(self, parent, path, result_type, on_ready):
        super().__init__(parent)
        self.path = path
        self.result_type = result_type
        self.on_ready = on_ready
        self.current = parent.view.current() if Path(path).suffix.lower() in crystal_files.GRID_EXTENSIONS else None
        self.result = None
        self.error = None

    def run(self):
        try:
            self.result = read_document(self.path, self.result_type, prepare=True, current=self.current)
        except Exception as exc:
            self.error = exc


class MainWindow(QMainWindow):
    def __init__(self):
        super().__init__()
        self.setObjectName("chemviewWindow")
        bind_text(self, "setWindowTitle", Message("ChemView · 计算化学工作台", "ChemView · Computational Chemistry Workbench"))
        self.resize(1380, 850)
        self.document = self.empty_document = self.make_document()
        self.conv_dialog = None
        self.periodic_table = None
        self.multiwfn_dialog = None
        self.structure_workspace = None
        self.rare_earth_dialog = None
        self.ligand_dialog = None
        self.open_queue = deque()
        self.open_worker = None
        self.closing_after_open = False
        self.exit_from_menu = False
        self.font_settings = QSettings("ChemView", "ChemView")
        self.font_file = ""
        self.custom_font_family = ""
        self.imported_families = []
        self.registered_font_files = {}

        self.results = ResultsController(self, parse_content, Z_SYMBOL, (distance, angle_deg, dihedral_deg))
        self._build_find_bar()
        self.panel = DataPanel()
        self.panel.energy_table.cellClicked.connect(self.on_energy_clicked)
        self.panel.freq_table.cellClicked.connect(self.on_freq_clicked)
        self.panel.freq_table.doubleClicked.connect(self.on_freq_double_clicked)
        self.panel.coord_table.cellClicked.connect(self.on_coord_clicked)
        self.panel.coord_unit.currentIndexChanged.connect(self.on_coord_unit_changed)
        self.panel.coord_copy.clicked.connect(self.copy_coords)
        self.panel.coord_save.clicked.connect(self.save_coords)
        self.panel.vib_btn.toggled.connect(self.set_vibration)
        self.panel.vib_paths.toggled.connect(self.update_vibration_display)
        self.panel.vib_atoms.toggled.connect(self.update_vibration_display)
        self.panel.vib_amplitude.currentIndexChanged.connect(self.update_vibration_display)
        self.panel.conv_btn.clicked.connect(self.open_convergence)
        self.panel.locate_btn.clicked.connect(self.locate_selected_freq)
        self.panel.orbital_btn.clicked.connect(self.show_orbitals)
        self.panel.quick_orbital_btn.clicked.connect(lambda: self.show_quick_analysis("mo"))
        self.panel.scf_combo.currentIndexChanged.connect(self.on_scf_segment)
        self.panel.scf_plot.point_clicked.connect(self.on_scf_marker)
        self.panel.scf_gjf_btn.clicked.connect(self.export_scf_gjf)
        self.panel.ir_width.valueChanged.connect(self.on_spectrum_settings)
        self.panel.ir_kind.currentTextChanged.connect(self.on_spectrum_settings)
        self.panel.iso_slider.valueChanged.connect(self.on_iso_settings)
        self.panel.iso_slider.sliderReleased.connect(lambda: self.view.iso_jobs.flush())
        self.panel.iso_pos.toggled.connect(self.on_iso_settings)
        self.panel.iso_neg.toggled.connect(self.on_iso_settings)
        self.panel.orbital_colors_btn.clicked.connect(self.edit_orbital_colors)
        self.panel.cube_combo.currentIndexChanged.connect(self.on_cube_dataset)
        self._build_workspace()
        self._build_menus()
        enable_button_feedback(self)
        self.setStatusBar(QStatusBar(self))
        self.open_indicator = ui_label("", "metadata")
        self.statusBar().addPermanentWidget(self.open_indicator)
        self.open_indicator.hide()
        self.timer = QTimer(self)
        self.timer.setInterval(FRAME_INTERVAL_MS)
        self.timer.timeout.connect(self.next_frame)
        self.playback_speed.currentIndexChanged.connect(self.update_playback_speed)
        self._structure_fullscreen = None
        esc_shortcut = QShortcut(QKeySequence(Qt.Key.Key_Escape), self)
        esc_shortcut.activated.connect(self.exit_expanded_view)
        self.sync_frame_label()
        self.update_document_tabs()
        self.update_status()

    @property
    def path(self):
        return self.document.path

    @property
    def data(self):
        return self.document.data

    @property
    def data_revision(self):
        return self.document.data_revision

    @property
    def editor(self):
        return self.document.editor

    @property
    def view(self):
        return self.document.view

    def make_document(self, **fields):
        document = OpenDocument(**fields)
        document.view.use_skin_image = True
        document.editor.setFont(ce.ui_font_rel(1))
        document.editor.textChanged.connect(self.register_untitled)
        document.view.selectionChanged.connect(self.on_selection_changed)
        document.view.ligandPicked.connect(self.select_ligand_atoms)
        document.view.hoverChanged.connect(self.on_atom_hover)
        return document

    def _build_workspace(self):
        root = QWidget()
        layout = QVBoxLayout(root)
        layout.setContentsMargins(12, 6, 12, 10)
        layout.setSpacing(7)

        document_bar = QFrame()
        self.document_bar = document_bar
        document_bar.setObjectName("documentBar")
        doc = QHBoxLayout(document_bar)
        doc.setContentsMargins(9, 3, 8, 3)
        doc.addWidget(ui_label(Message("当前文件"), "muted"))
        self.document_tabs = QTabBar()
        self.document_tabs.setObjectName("documentTabs")
        self.document_tabs.setDrawBase(False)
        self.document_tabs.setExpanding(False)
        self.document_tabs.setUsesScrollButtons(True)
        self.document_tabs.setElideMode(Qt.TextElideMode.ElideRight)
        self.document_tabs.setTabsClosable(True)
        bind_text(self.document_tabs, "setAccessibleName", Message("打开的文件", "Open Documents"))
        self.document_tabs.currentChanged.connect(self.activate_document)
        self.document_tabs.tabCloseRequested.connect(self.close_document)
        doc.addWidget(self.document_tabs, 1)
        self.document_meta = ui_label("", "metadata")
        self.document_meta.hide()
        doc.addWidget(self.document_meta)
        layout.addWidget(document_bar)

        self.results_card, results_layout = workspace_card()
        self.results_heading = ui_label(Message("计算结果"), "heading")
        self.results_heading.setMinimumHeight(30)
        results_layout.addWidget(self.results_heading)
        results_layout.addWidget(self.panel, 1)

        right = self._build_structure_card()
        splitter = QSplitter(Qt.Orientation.Horizontal)
        self.structure_splitter = splitter
        splitter.setChildrenCollapsible(False)
        splitter.addWidget(self.results_card)
        splitter.setHandleWidth(9)
        splitter.addWidget(right)
        splitter.setStretchFactor(0, 5)
        splitter.setStretchFactor(1, 7)
        splitter.setSizes([555, 795])

        self.normal_widget = QWidget()
        normal_layout = QVBoxLayout(self.normal_widget)
        normal_layout.setContentsMargins(0, 0, 0, 0)
        normal_layout.addWidget(splitter)

        self.editor_host, editor_layout = workspace_card()
        self.editor_host.setObjectName("editorCard")
        editor_title = QHBoxLayout()
        self.editor_heading = ui_label(Message("文本编辑器"), "heading")
        editor_title.addWidget(self.editor_heading)
        self.editor_forum_btn = text_widget(QPushButton, Message("科音论坛", "Keinsci Forum"))
        bind_text(self.editor_forum_btn, "setToolTip", Message("在默认浏览器中打开科音论坛首页",
                                                            "Open the Keinsci Forum home page in your browser"))
        self.editor_forum_btn.clicked.connect(lambda: QDesktopServices.openUrl(QUrl(KEINSCI_FORUM_URL)))
        editor_title.addWidget(self.editor_forum_btn)
        editor_title.addStretch(1)
        self.refresh_btn = text_widget(QPushButton, Message("刷新结构"))
        self.refresh_btn.setProperty("primary", True)
        bind_text(self.refresh_btn, "setToolTip", Message("按当前文本重新解析结构（Ctrl+Enter）"))
        self.refresh_btn.clicked.connect(self.parse_current)
        editor_title.addWidget(self.refresh_btn)
        editor_layout.addLayout(editor_title)
        self.editor_tools = EditorToolbar(self.editor, self.export_editor_html)
        editor_layout.addWidget(self.editor_tools)
        editor_layout.addWidget(self.find_bar)
        self.editor_stack = QStackedWidget()
        self.editor_stack.addWidget(self.editor)
        editor_layout.addWidget(self.editor_stack, 1)

        self.workspace = QStackedWidget()
        self.workspace.addWidget(self.normal_widget)
        self.workspace.addWidget(self.editor_host)
        layout.addWidget(self.workspace, 1)
        self.setCentralWidget(root)

    def _build_structure_card(self):
        card, layout = workspace_card(StructureDropCard)
        card.setObjectName("structureCard")
        card.sizeChanged.connect(self.layout_structure_header)
        card.filesDropped.connect(self.open_paths, Qt.ConnectionType.QueuedConnection)
        self.structure_header_bar = QWidget()
        self.structure_header = QHBoxLayout(self.structure_header_bar)
        self.structure_header.setContentsMargins(0, 0, 0, 0)
        self.structure_heading = ui_label(Message("分子结构"), "heading")
        self.structure_heading.setProperty("sceneCaption", True)
        self.structure_header.addWidget(self.structure_heading)
        controls = QHBoxLayout()
        controls.setSpacing(6)
        controls.addStretch(1)
        self.crystal_btn = text_widget(QPushButton, Message("晶体工作台", "Crystal Studio"))
        self.crystal_btn.setProperty("primary", True)
        self.crystal_btn.clicked.connect(self.show_crystal)
        controls.addWidget(self.crystal_btn)
        self.bond_analysis_btn = text_widget(QPushButton, Message("键分析", "Bonds"))
        bind_text(self.bond_analysis_btn, "setAccessibleName", Message("键分析", "Bond Analysis"))
        bind_text(self.bond_analysis_btn, "setToolTip", Message(
            "查看键属性。按住 Shift 或 Ctrl 选中两个原子，可手动设置键级。",
            "View bond properties. Shift-click or Ctrl-click to select two atoms and set their displayed bond order."))
        bond_analysis_menu = QMenu(self.bond_analysis_btn)
        add_action(bond_analysis_menu, Message("键属性…"), self.results.show_bonds)
        add_action(bond_analysis_menu, Message("重点键长与键角…", "Key Bond Lengths and Angles…"),
                   self.results.show_key_geometry)
        bond_analysis_menu.addSeparator()
        self.manual_bond_action = add_action(bond_analysis_menu, Message("手动设置键级…", "Set Displayed Bond Order…"),
                                             self.choose_bond_order)
        bond_analysis_menu.aboutToShow.connect(
            lambda: self.manual_bond_action.setEnabled(self.view.selected_bond_pair() is not None))
        bond_analysis_menu.addSeparator()
        add_action(bond_analysis_menu, Message("固定所选测量", "Pin Selected Measurement"), self.pin_measurement)
        add_action(bond_analysis_menu, Message("管理固定测量…", "Manage Pinned Measurements…"), self.manage_measurements)
        add_action(bond_analysis_menu, Message("测量随步骤变化…", "Measurements by Step…"), self.show_measurement_trend)
        self.bond_analysis_btn.setMenu(bond_analysis_menu)
        controls.addWidget(self.bond_analysis_btn)
        self.ligand_btn = text_widget(QPushButton, Message("识别配体", "Identify Ligands"))
        bind_text(self.ligand_btn, "setToolTip", Message(
            "按金属中心切分配体片段，对照可用配体库识别名称，并在视窗中标注。",
            "Split the structure at metal centres, match fragments against the bundled ligand "
            "catalogues and label them in the viewport."))
        self.ligand_btn.setCheckable(True)
        self.ligand_btn.clicked.connect(self.toggle_ligand_marks)
        controls.addWidget(self.ligand_btn)
        self.replace_atoms_btn = text_widget(QPushButton, Message("替换原子", "Replace Atoms"))
        bind_text(self.replace_atoms_btn, "setToolTip", Message(
            "点选原子或按 Ctrl / Shift 多选，再从周期表选择新元素。原结构保留在原标签页。",
            "Pick atoms here or in the preview, then choose an element. The original tab stays open."))
        self.replace_atoms_btn.clicked.connect(self.replace_atoms)
        controls.addWidget(self.replace_atoms_btn)
        self.label_buttons = []
        for attribute, _, name in ATOM_LABELS:
            button = QToolButton()
            button.setProperty("atomLabel", True)
            button.setToolButtonStyle(Qt.ToolButtonStyle.ToolButtonIconOnly)
            button.setIconSize(QSize(18, 18))
            button.setFixedSize(34, 34)
            button.setCheckable(True)
            bind_text(button, "setToolTip",
                      Message("%s（原子与测量标注）", "%s (atoms and measurements)") % name)
            bind_text(button, "setAccessibleName", name)
            button.toggled.connect(lambda checked, key=attribute: self.set_atom_label_visible(key, checked))
            self.label_buttons.append(button)
            controls.addWidget(button)
        self.recolor_atom_label_icons()
        self.display_btn = text_widget(QPushButton, Message("显示设置", "Display"))
        bind_text(self.display_btn, "setToolTip", Message("显示设置"))
        self.display_btn.setMenu(self.build_display_menu())
        controls.addWidget(self.display_btn)
        self.reset_btn = QPushButton()
        bind_text(self.reset_btn, "setAccessibleName", Message("复位视角"))
        bind_text(self.reset_btn, "setToolTip", Message("复位视角"))
        self.reset_btn.clicked.connect(self.reset_view)
        controls.addWidget(self.reset_btn)
        self.fullscreen_btn = QPushButton()
        bind_text(self.fullscreen_btn, "setAccessibleName", Message("全屏", "Full Screen"))
        for compact in (self.reset_btn, self.fullscreen_btn):
            compact.setFixedSize(34, 34)
            compact.setProperty("compact", True)
        bind_text(self.fullscreen_btn, "setToolTip", Message("全屏查看分子结构，按 Esc 退出",
                                                           "View the structure full screen. Press Esc to exit."))
        self.fullscreen_btn.clicked.connect(self.toggle_structure_fullscreen)
        controls.addWidget(self.fullscreen_btn)
        self.png_btn = text_widget(QPushButton, Message("导出 PNG"))
        self.png_btn.setProperty("primary", True)
        self.png_btn.clicked.connect(self.export_png)
        controls.addWidget(self.png_btn)
        self.structure_header.addLayout(controls)
        layout.addWidget(self.structure_header_bar)

        welcome = WelcomePane()
        intro = welcome.intro
        intro.addStretch(1)
        self.welcome_caption = ui_label("", "welcomeCaption")
        intro.addWidget(self.welcome_caption)
        self.welcome_title = ui_label(Message("拖入文件查看分子结构"), "heading")
        self.welcome_title.setWordWrap(True)
        intro.addWidget(self.welcome_title)
        formats = ui_label(Message("计算日志  ·  分子结构  ·  晶体与材料  ·  Cube 体数据",
                                   "Calculation logs  ·  Molecules  ·  Crystals  ·  Cube grids"), "muted")
        formats.setWordWrap(True)
        intro.addWidget(formats)
        intro.addSpacing(12)
        actions = QHBoxLayout()
        actions.setSpacing(12)
        open_btn = text_widget(QPushButton, Message("打开文件…"))
        open_btn.setProperty("primary", True)
        bind_text(open_btn, "setToolTip", Message("打开文件（Ctrl+O）"))
        open_btn.clicked.connect(self.open_file)
        actions.addWidget(open_btn)
        sample_btn = text_widget(QPushButton, Message("查看水分子示例"))
        bind_text(sample_btn, "setToolTip", Message("载入示例并打开坐标表"))
        sample_btn.clicked.connect(self.open_water_example)
        for button in (open_btn, sample_btn):
            button.setIconSize(QSize(21, 21))
            button.setMinimumWidth(145)
        actions.addWidget(sample_btn)
        actions.addStretch(1)
        intro.addLayout(actions)
        self.welcome_icons = [(open_btn, "open", True), (sample_btn, "sites", False)]
        intro.addStretch(1)

        self.viewport = QStackedWidget()
        self.viewport.setMinimumHeight(240)
        self.viewport.addWidget(welcome)
        self.viewport.addWidget(self.view)
        layout.addWidget(self.viewport, 1)
        layout.addWidget(self.panel.iso_row)

        self.structure_footer = QWidget()
        footer = QVBoxLayout(self.structure_footer)
        footer.setContentsMargins(0, 0, 0, 0)
        footer.setSpacing(9)
        controls = QHBoxLayout()
        self.frame_label = ui_label("Step — / —", "metadata")
        self.prev_btn = QPushButton("‹")
        bind_text(self.prev_btn, "setAccessibleName", Message("上一帧"))
        bind_text(self.prev_btn, "setToolTip", Message("上一帧"))
        self.next_btn = QPushButton("›")
        bind_text(self.next_btn, "setAccessibleName", Message("下一帧"))
        bind_text(self.next_btn, "setToolTip", Message("下一帧"))
        self.play_btn = text_widget(QPushButton, Message("播放"))
        bind_text(self.play_btn, "setToolTip", Message("播放或暂停结构帧"))
        self.playback_speed = QComboBox()
        bind_text(self.playback_speed, "setAccessibleName", Message("播放速度", "Playback Speed"))
        bind_text(self.playback_speed, "setToolTip", Message(
            "调整结构帧和振动动画的播放速度", "Adjust structure and vibration playback speed"))
        for rate in PLAYBACK_SPEEDS:
            self.playback_speed.addItem(f"{rate:g}×", rate)
        self.playback_speed.setCurrentIndex(self.playback_speed.findData(1.0))
        self.slider = QSlider(Qt.Orientation.Horizontal)
        bind_text(self.slider, "setAccessibleName", Message("结构帧"))
        self.prev_btn.clicked.connect(self.prev_frame)
        self.next_btn.clicked.connect(self.next_frame)
        self.play_btn.clicked.connect(self.toggle_play)
        self.slider.valueChanged.connect(self.on_slider)
        controls.addWidget(self.frame_label)
        controls.addWidget(self.prev_btn)
        controls.addWidget(self.slider, 1)
        controls.addWidget(self.next_btn)
        controls.addWidget(self.playback_speed)
        controls.addWidget(self.play_btn)
        footer.addLayout(controls)
        hint = ui_label(Message("拖入文件打开 · 左键旋转 · 右键横拖转动 / 竖拖缩放 · 中键平移"), "muted")
        hint.setProperty("sceneCaption", True)
        hint.setWordWrap(True)
        footer.addWidget(hint)
        layout.addWidget(self.structure_footer)
        return card

    def build_display_menu(self):
        menu = bind_text(QMenu(self), "setTitle", Message("显示设置"))
        styles = add_menu(menu, Message("分子样式"))
        style_group = QActionGroup(styles)
        for key, name in MOLECULE_STYLES:
            action = add_action(styles, name)
            style_group.addAction(action)
            action.setCheckable(True)
            action.setChecked(key == self.view.molecule_style)
            action.triggered.connect(lambda checked=False, s=key: self.view.set_molecule_style(s))

        selected_styles = add_menu(menu, Message("选中原子样式", "Selected Atom Style"))
        for key, name in (*MOLECULE_STYLES, (None, Message("跟随分子样式", "Use Molecule Style"))):
            action = add_action(selected_styles, name)
            action.triggered.connect(lambda checked=False, s=key: self.view.set_selected_style(s))
        menu.aboutToShow.connect(lambda: selected_styles.setEnabled(bool(self.view.selected)))

        orientation = add_menu(menu, Message("轴向视角"))
        for name, yaw, pitch in ((Message("XY 平面（沿 Z 轴）"), 0, 0),
                                 (Message("XZ 平面（沿 Y 轴）"), 0, -math.pi / 2),
                                 (Message("YZ 平面（沿 X 轴）"), math.pi / 2, 0)):
            action = add_action(orientation, name)
            action.triggered.connect(lambda checked=False, y=yaw, p=pitch:
                                     self.view.set_orientation(y, p))
        axes = add_action(menu, Message("显示 XYZ 轴"))
        axes.setCheckable(True)
        axes.triggered.connect(lambda checked: self.view.set_axes_visible(checked))
        cell = add_action(menu, Message("显示晶胞边框", "Show Unit Cell"))
        cell.setCheckable(True)
        cell.triggered.connect(lambda checked: self.view.set_cell_visible(checked))
        self.hide_hydrogens_action = add_action(menu, Message("隐藏氢原子", "Hide Hydrogen Atoms"))
        self.hide_hydrogens_action.setCheckable(True)
        self.hide_hydrogens_action.triggered.connect(lambda checked: self.view.set_hydrogens_hidden(checked))
        self.hydrogen_keep_action = add_action(
            menu, Message("保留显示的氢原子…", "Choose Hydrogen Atoms to Keep…"), self.choose_visible_hydrogens)

        menu.addSeparator()

        def sync_display_options():
            for (key, _), action in zip(MOLECULE_STYLES, style_group.actions()):
                action.setChecked(key == self.view.molecule_style)
            axes.setChecked(self.view.show_axes)
            cell.setChecked(self.view.show_cell)

        menu.aboutToShow.connect(sync_display_options)

        background = add_menu(menu, Message("视窗背景"))
        add_action(background, Message("跟随皮肤", "Follow Appearance"), lambda: self.view.set_background(None))
        background.addSeparator()
        for name, value in VIEW_BACKGROUNDS:
            action = add_action(background, name)
            action.triggered.connect(lambda checked=False, c=value: self.view.set_background(c))
        background.addSeparator()
        add_action(background, Message("自定义颜色…"), self.choose_view_background)
        return menu

    def choose_view_background(self):
        color = QColorDialog.getColor(self.view.background, self, display(Message("视窗背景色")))
        if color.isValid():
            self.view.set_background(color)

    def _build_menus(self):
        menubar = self.menuBar()

        # Keep the complete navigation order here, including the studio menus.
        menubar.setObjectName("workbenchMenus")
        file_menu = add_menu(menubar, Message("文件(&F)"))
        edit_menu = add_menu(menubar, Message("编辑(&E)"))
        view_menu = add_menu(menubar, Message("视图(&V)"))
        results = add_menu(menubar, Message("结果(&R)"))
        crystals = add_menu(menubar, Message("晶体(&C)", "&Crystal"))
        research = add_menu(menubar, Message("研究(&S)", "Re&search"))
        figures = add_menu(menubar, Message("绘图(&G)", "Fi&gures"))
        tools_menu = add_menu(menubar, Message("工具(&U)"))
        help_menu = add_menu(menubar, Message("帮助(&H)"))

        file_actions = {}
        for text, slot, shortcut in [
            (Message("打开…"), self.open_file, QKeySequence.StandardKey.Open),
            (Message("保存"), self.save_file, QKeySequence.StandardKey.Save),
            (Message("另存为…"), self.save_as, QKeySequence.StandardKey.SaveAs),
        ]:
            act = text_widget(QAction, text, self)
            act.triggered.connect(slot)
            if shortcut:
                act.setShortcut(shortcut)
            file_menu.addAction(act)
            file_actions[text] = act
        file_menu.addSeparator()
        add_action(file_menu, Message("当前帧另存为 XYZ…"), self.save_frame_xyz)
        add_action(file_menu, Message("复制当前帧 XYZ"), self.copy_frame_xyz)
        file_menu.addSeparator()
        add_action(file_menu, Message("保存当前视图…", "Save Current View…"), self.save_view_as)
        add_action(file_menu, Message("工作区…", "Workspace…"), self.show_workspace)
        file_menu.addSeparator()
        close_tab = add_action(file_menu, Message("关闭当前文件", "Close Current File"),
                               lambda: self.close_document(self.document_tabs.currentIndex()))
        close_tab.setShortcut(QKeySequence.StandardKey.Close)
        self.close_tab_action = close_tab
        file_menu.addSeparator()
        self.restore_exit_prompt_action = add_action(
            file_menu, Message("恢复退出提示", "Restore Exit Prompt"), lambda: self.save_close_behavior("ask"))
        self.restore_exit_prompt_action.setEnabled(self.close_behavior() != "ask")
        add_action(file_menu, Message("退出"), self.request_exit)

        for text, method, seq in [
            (Message("撤销"), "undo", QKeySequence.StandardKey.Undo),
            (Message("重做"), "redo", QKeySequence.StandardKey.Redo),
            (Message("剪切"), "cut", QKeySequence.StandardKey.Cut),
            (Message("复制"), "copy", QKeySequence.StandardKey.Copy),
            (Message("粘贴"), "paste", QKeySequence.StandardKey.Paste),
            (Message("全选"), "selectAll", QKeySequence.StandardKey.SelectAll),
        ]:
            if method == "cut":
                edit_menu.addSeparator()
            act = text_widget(QAction, text, self)
            act.triggered.connect(lambda checked=False, name=method: self.run_editor_command(name))
            act.setShortcut(seq)
            edit_menu.addAction(act)
        edit_menu.addSeparator()
        find_act = text_widget(QAction, Message("查找…"), self)
        find_act.setShortcut(QKeySequence.StandardKey.Find)
        find_act.triggered.connect(self.find_text)
        edit_menu.addAction(find_act)
        replace_act = text_widget(QAction, Message("查找替换…"), self)
        replace_act.setShortcut(QKeySequence("Ctrl+H"))
        replace_act.triggered.connect(self.show_replace)
        edit_menu.addAction(replace_act)
        edit_menu.addSeparator()
        refresh_act = text_widget(QAction, Message("刷新结构"), self)
        refresh_act.setShortcut(QKeySequence("Ctrl+Return"))
        refresh_act.triggered.connect(self.parse_current)
        edit_menu.addAction(refresh_act)
        atom_menu = add_menu(edit_menu, Message("选择原子", "Atom Selection"))
        add_action(atom_menu, Message("按元素选择…", "Select by Element…"), self.select_element)
        add_action(atom_menu, Message("选择相连片段", "Select Connected Fragment"), self.select_fragment)
        add_action(atom_menu, Message("反选原子", "Invert Atom Selection"), self.invert_atoms)
        add_action(atom_menu, Message("清空原子选择"), lambda: self.view.clear_selection())
        self.replace_atoms_action = add_action(edit_menu, Message("替换原子…", "Replace Atoms…"), self.replace_atoms)

        # High-frequency inspections stay one click away. All other result
        # commands are grouped by subject, with just one level of submenus.
        add_action(results, Message("任务摘要…", "Job Summary…"), self.results.show_abstract)
        energy_action = add_action(results, Message("能量图…"), self.results.show_energy)
        add_action(results, Message("结构优化…"), self.results.show_optimization)
        add_action(results, Message("IRC / 反应路径…"), self.results.show_irc)
        add_action(results, Message("显示波函数轨道…", "Show Wavefunction Orbitals…"), self.show_orbitals)
        results.addSeparator()

        paths = add_menu(results, Message("热力学与路径", "Thermochemistry and Paths"))
        add_action(paths, Message("热力学汇总表…", "Thermochemistry Summary…"), self.show_thermo_summary)
        add_action(paths, Message("反应能量剖面…", "Reaction Energy Profile…"), self.show_reaction_profile)
        add_action(paths, Message("势能面扫描…"), self.results.show_scan)
        paths.addSeparator()
        add_action(paths, Message("轨迹…"), self.results.show_trajectory)
        add_action(paths, Message("跳转到 TS"), self.goto_ts)

        atoms = add_menu(results, Message("原子与电荷", "Atoms and Charges"))
        add_action(atoms, Message("原子属性…"), self.results.show_atoms)
        add_action(atoms, Message("分子组表…"), self.results.show_group)
        add_action(atoms, Message("显示 Z 矩阵…", "Show Z Matrix…"), self.show_zmatrix)
        atoms.addSeparator()
        add_action(atoms, Message("电荷分布…"), self.results.show_charges)
        add_action(atoms, Message("导入原子电荷…", "Import Atomic Charges…"), self.results.show_imported_charges)

        potential = add_menu(results, Message("静电势与拓扑", "Potential and Topology"))
        add_action(potential, Message("静电势 Cube…", "Electrostatic Potential Cube…"), self.results.show_esp)
        add_action(potential, Message("分子表面静电势…", "Surface Electrostatic Potential…"), self.results.show_esp_surface)
        add_action(potential, Message("AIM / BCP 临界点…", "AIM / BCP Critical Points…"), self.results.show_aim)
        add_action(potential, Message("PCM 溶剂化空腔…"), self.results.show_pcm)

        surfaces = add_menu(results, Message("等值面与密度", "Surfaces and Density"))
        add_action(surfaces, Message("等值面与等值线…"), self.results.show_surfaces)
        add_action(surfaces, Message("NCI / RDG 与密度差…", "NCI / RDG and Density Difference…"), self.show_nci_dialog)
        surfaces.addSeparator()
        add_action(surfaces, Message("载入 Cube 等值面…"), self.load_cube)
        add_action(surfaces, Message("清除 Cube 等值面"), self.clear_cube)

        spectra = add_menu(results, Message("光谱", "Spectra"))
        add_action(spectra, "NMR…", self.results.show_nmr)
        add_action(spectra, Message("ORD 旋光色散…"), self.results.show_ord)
        add_action(spectra, Message("振电光谱…"), self.results.show_vibronic)
        results.addSeparator()
        ampac_menu = results.addMenu("AMPAC")
        add_action(ampac_menu, Message("打开输出或归档…"), self.results.ampac_file)
        add_action(ampac_menu, Message("查看 AMPAC 结果…"), self.results.show_ampac)
        add_action(results, Message("实时查看输出…"), self.results.stream)

        conv_act = text_widget(QAction, Message("收敛曲线…"), self)
        conv_act.triggered.connect(self.open_convergence)

        add_action(crystals, Message("打开晶体文件…", "Open Crystal File…"), self.open_crystal_file)
        self.crystal_action = add_action(crystals, Message("晶体工作台…", "Crystal Studio…"), self.show_crystal)
        crystals.addSeparator()
        add_action(crystals, Message("叠加晶体网格…", "Overlay Crystal Grid…"), self.open_crystal_grid)
        self.grid_action = add_action(crystals, Message("网格切片与等值面…", "Grid Slices and Isosurfaces…"),
                                      self.results.show_surfaces)

        self.show_results_action = add_action(view_menu, Message("显示计算结果", "Show Calculation Results"))
        self.show_results_action.setCheckable(True)
        self.show_results_action.setChecked(True)
        self.show_results_action.toggled.connect(self.sync_workspace_visibility)
        view_menu.addSeparator()
        add_action(view_menu, Message("居中所选原子", "Center Selected Atoms"), self.center_selected_atoms)
        add_action(view_menu, Message("结构对比与叠合…", "Compare and Overlay Structures…"), self.compare_structures)
        spatial_menu = add_menu(view_menu, Message("三维工具", "3D Tools"))
        view_menu.addSeparator()
        font_menu = add_menu(view_menu, Message("字体(&T)", "Font"))
        # The Chinese version previously used Alt+T for the top-level Font menu.
        # In English Alt+T belongs to Tools.
        self.font_menu_key = QShortcut(QKeySequence("Alt+T"), self)
        self.font_menu_key.setEnabled(not in_english())
        self.font_menu_key.activated.connect(
            lambda: font_menu.popup(menubar.mapToGlobal(menubar.actionGeometry(view_menu.menuAction()).bottomLeft())))
        theme_action = add_action(view_menu, Message("换肤…", "Appearance…"), self.show_themes)
        bind_text(theme_action, "setToolTip", Message("选择皮肤或自定义颜色", "Choose a theme or a custom color"))
        language_action = add_action(view_menu, Message("切换语言 · English", "Language · 中文"), self.toggle_language)
        bind_text(language_action, "setToolTip", Message("按一下切换界面语言"))

        # The editor toggle stays as a toolbar action and keeps its Ctrl+E
        # shortcut; only the duplicate menu entry is removed.
        self.action_editor = text_widget(QAction, Message("文本编辑器"), self)
        self.action_editor.setCheckable(True)
        self.action_editor.setShortcut(QKeySequence("Ctrl+E"))
        bind_text(self.action_editor, "setToolTip", Message("在工作台和文本编辑器之间切换（Ctrl+E）"))
        self.action_editor.toggled.connect(self.on_toggle_editor)

        add_action(tools_menu, Message("结构助手…", "Structure Assistant…"), self.show_structure_workspace)
        add_action(tools_menu, Message("3D 结构编辑器…", "3D Structure Editor…"), self.show_structure_editor)
        tools_menu.addSeparator()
        self.multiwfn_action = add_action(tools_menu, Message("Multiwfn 工作台…", "Multiwfn Workbench…"), self.show_multiwfn)
        bind_text(self.multiwfn_action, "setStatusTip", Message(
            "一键分析、手动选择 Multiwfn 功能或运行脚本", "Quick analyses, interactive Multiwfn menus and command scripts"))
        add_action(tools_menu, Message("CHK 转 FChK…", "CHK to FChK…"), self.convert_chk_to_fchk)
        tools_menu.addSeparator()
        periodic_action = add_action(tools_menu, Message("元素周期表…"), self.show_periodic_table)
        bind_text(periodic_action, "setStatusTip", Message("离线查询元素性质和比较周期趋势"))
        papers_action = add_action(tools_menu, Message("论文下载", "Paper Downloads"),
                                   lambda: QDesktopServices.openUrl(QUrl(SCI_HUB_URL)))
        bind_text(papers_action, "setStatusTip", Message("在浏览器中打开 Sci-Hub", "Open Sci-Hub in the browser"))

        tools_menu.addSeparator()
        add_action(tools_menu, Message("Python 控制台…", "Python Console…"), self.show_python_console)

        from chemview_studio import install
        install(self, spatial_menu, research, figures)
        figures.addSeparator()
        export_action = add_action(figures, Message("导出当前图表…", "Export Current Plot…"), self.export_plot)
        bind_text(export_action, "setStatusTip", Message(
            "将当前 IR、UV-Vis、SCF 或轨道能级图保存为 SVG、PDF 或 PNG",
            "Save the current IR, UV-Vis, SCF or orbital energy plot as SVG, PDF or PNG"))


        bigger = text_widget(QAction, Message("增大字号", "Increase Font Size"), self)
        bigger.setShortcut(QKeySequence("Ctrl+="))
        bigger.triggered.connect(self.font_bigger)
        font_menu.addAction(bigger)
        smaller = text_widget(QAction, Message("减小字号", "Decrease Font Size"), self)
        smaller.setShortcut(QKeySequence("Ctrl+-"))
        smaller.triggered.connect(self.font_smaller)
        font_menu.addAction(smaller)
        font_menu.addSeparator()
        choose = text_widget(QAction, Message("选择字体和字号…"), self)
        choose.triggered.connect(self.choose_font)
        font_menu.addAction(choose)
        add_action(font_menu, Message("导入字体文件…", "Import Font File…"), self.import_font)
        font_menu.addSeparator()
        default = text_widget(QAction, Message("恢复默认字体"), self)
        default.triggered.connect(self.reset_font)
        font_menu.addAction(default)

        manual_action = add_action(help_menu, Message("使用说明书", "User Manual"), self.show_manual)
        manual_action.setShortcut(QKeySequence.StandardKey.HelpContents)
        help_menu.addSeparator()
        add_action(help_menu, Message("Qt 和第三方许可…", "Qt and Third-Party Licenses…"),
                   self.show_third_party_licenses)

        tb = bind_text(QToolBar(), "setWindowTitle", Message("工作台"))
        tb.setObjectName("workbenchActions")
        tb.setMovable(False)
        tb.setFloatable(False)
        tb.setToolButtonStyle(Qt.ToolButtonStyle.ToolButtonTextBesideIcon)
        tb.setIconSize(QSize(20, 20))
        self.addToolBar(tb)
        self.workbench_toolbar = tb
        self.brand = QLabel()
        tb.addWidget(self.brand)
        self.wordmark = ui_label("ChemView", "heading")
        self.wordmark.setObjectName("wordmark")
        tb.addWidget(self.wordmark)
        self.file_separator = tb.addSeparator()
        open_btn = QToolButton()
        # The primary toolbar button needs a contrasting icon on its filled
        # background. A default action would replace it on every language switch.
        bind_text(open_btn, "setText", Message("打开", "Open"))
        open_btn.clicked.connect(file_actions["打开…"].trigger)
        open_btn.setIconSize(tb.iconSize())
        open_btn.setToolButtonStyle(Qt.ToolButtonStyle.ToolButtonTextBesideIcon)
        open_btn.setProperty("primary", True)
        bind_text(open_btn, "setToolTip", Message("打开文件（Ctrl+O）"))
        self.toolbar_open = tb.addWidget(open_btn)
        save_btn = QToolButton()
        save_btn.setDefaultAction(file_actions["保存"])
        self.toolbar_save = tb.addWidget(save_btn)
        self.convergence_action = conv_act
        spacer = QWidget()
        spacer.setSizePolicy(QSizePolicy.Policy.Expanding, QSizePolicy.Policy.Preferred)
        tb.addWidget(spacer)
        self.rare_btn = QToolButton()
        bind_text(self.rare_btn, "setText", Message("稀土数据库", "Rare Earth Database"))
        self.rare_btn.clicked.connect(lambda: self.show_rare_earth())
        self.rare_btn.setToolButtonStyle(Qt.ToolButtonStyle.ToolButtonTextBesideIcon)
        bind_text(self.rare_btn, "setToolTip", Message(
            "检索、预览和导入配体结构。",
            "Search, preview and import ligand structures."))
        tb.addWidget(self.rare_btn)
        tb.addSeparator()
        tb.addAction(self.calculations_action)
        bind_text(conv_act, "setToolTip", Message("打开优化 / SCF 收敛曲线与能量表"))
        tb.addAction(conv_act)
        tb.addAction(self.action_editor)
        # Collapse labels in this order, retaining the less obvious controls.
        self.toolbar_buttons = (save_btn, tb.widgetForAction(self.action_editor),
                                tb.widgetForAction(conv_act), tb.widgetForAction(self.calculations_action),
                                self.rare_btn, open_btn)

        self.toolbar_icons = [*self.welcome_icons, (theme_action, "appearance", False),
                              (energy_action, "curve", False), (self.crystal_action, "crystal", False),
                              (manual_action, "manual", False), (export_action, "export", False),
                              (file_actions["打开…"], "open", False), (open_btn, "open", True),
                              (file_actions["保存"], "save", False),
                              (self.calculations_action,"sites",False), (conv_act, "curve", False), (self.action_editor, "edit", False),
                              (self.reset_btn, "reset", False), (self.fullscreen_btn, "screen", False),
                              (self.png_btn, "export", True), (self.crystal_btn, "crystal", True)]
        self.refresh_icons()

    def resizeEvent(self, event):
        super().resizeEvent(event)
        self.fit_toolbar()

    def fit_toolbar(self):
        if not hasattr(self, "toolbar_buttons"):
            return
        # Measure Qt's real layout once per language/font change, including the
        # wordmark and the current editor label. Resizes then need no remeasure.
        toolbar = self.workbench_toolbar
        full = Qt.ToolButtonStyle.ToolButtonTextBesideIcon
        compact = Qt.ToolButtonStyle.ToolButtonIconOnly
        buttons = self.toolbar_buttons
        key = (toolbar.font().key(), self.wordmark.font().key(), self.logicalDpiX(),
               tuple(b.text() for b in buttons), self.toolbar_open.isVisible(), self.convergence_action.isVisible())
        if key != getattr(self, "_toolbar_metrics_key", None):
            for button in buttons:
                button.setToolButtonStyle(full)
            toolbar.layout().invalidate()
            width = toolbar.sizeHint().width() + 6
            self._toolbar_limits = []
            for button in buttons:
                self._toolbar_limits.append(width)
                before = button.sizeHint().width()
                button.setToolButtonStyle(compact)
                width -= before - button.sizeHint().width()
            self._toolbar_metrics_key = key
        changed = False
        for button, limit in zip(buttons, self._toolbar_limits):
            mode = compact if self.width() < limit else full
            if button.toolButtonStyle() != mode:
                button.setToolButtonStyle(mode)
                changed = True
        if changed:
            # Qt otherwise keeps the old width of an already overflowed button.
            toolbar.layout().invalidate()
            toolbar.updateGeometry()

    def refresh_icons(self):
        theme_key = QApplication.instance().property(THEME_KEY_PROPERTY) or "white"
        self.brand.setPixmap(toolbar_mark(theme_key))
        bind_text(self.welcome_caption, "setText", theme_caption(theme_key))
        for widget, name, primary in self.toolbar_icons:
            widget.setIcon(workbench_icon(name, primary))
        if hasattr(self, "rare_btn"):
            self.rare_btn.setIcon(workbench_icon("library"))

    def open_crystal_file(self):
        paths, _ = QFileDialog.getOpenFileNames(
            self, display(Message("打开晶体文件", "Open Crystal File")), "",
            "Crystal structures (*.cif *.vesta *.vst *.xsf *.axsf *.vasp POSCAR* CONTCAR* XDATCAR* OUTCAR* vasprun*.xml *.xsd *.xtd *.car *.arc *.xyz *.poscar *.contcar *.xdatcar *.outcar CHG CHGCAR ELFCAR LOCPOT PARCHG AECCAR*);;All (*)")
        self.open_paths(paths)

    def open_crystal_grid(self):
        path, _ = QFileDialog.getOpenFileName(
            self, display(Message("选择与当前晶胞匹配的网格", "Select a grid matching this cell")),
            str(Path(self.path).parent) if self.path else "", "GRD / PGRID / GGRID (*.grd *.pgrid *.ggrid)")
        if path:
            self.open_in_background(path)

    def open_supercell(self, text, name):
        data = parse_content(text, name)
        self.open_document(data, text, result_tab=self.panel.tab_index["coords"])

    def show_crystal(self):
        frame = self.view.current()
        if not frame or not frame.get("cell"):
            return
        if self.timer.isActive():
            self.toggle_play()
        try:
            dialog = CrystalDialog(self, frame)
            dialog.exec()
            dialog.deleteLater()
        except (ValueError, RuntimeError) as exc:
            QMessageBox.warning(self, display(Message("晶体工作台", "Crystal Studio")), error_text(exc))

    def show_themes(self):
        saved = ThemePreferences.load(self.font_settings)
        dialog = ThemeDialog(self, saved)
        dialog.preview_changed.connect(self.preview_theme)
        if dialog.exec() == QDialog.DialogCode.Accepted:
            try:
                dialog.preferences.save(self.font_settings, previous=saved)
            except OSError as exc:
                self.preview_theme(saved)
                QMessageBox.warning(self, display(Message("换肤", "Appearance")), display(Message(
                    "无法保存皮肤。\n%s", "The appearance settings could not be saved.\n%s")) % exc)
        elif dialog.preferences != saved:
            self.preview_theme(saved)
        dialog.deleteLater()

    def paintEvent(self, event):
        super().paintEvent(event)
        image = QApplication.instance().property(SKIN_IMAGE_PROPERTY)
        if image is not None:
            painter = QPainter(self)
            painter.setOpacity(.70)
            paint_cover(painter, QRectF(self.rect()), image)
            painter.end()

    def recolor_atom_label_icons(self):
        for (_, glyph, _), button in zip(ATOM_LABELS, self.label_buttons):
            icon = QPixmap(40, 40)
            icon.fill(Qt.GlobalColor.transparent)
            painter = QPainter(icon)
            painter.setRenderHint(QPainter.RenderHint.Antialiasing)
            painter.setPen(QPen(QApplication.palette().color(QPalette.ColorRole.ButtonText), 2))
            painter.drawRoundedRect(QRectF(4, 4, 32, 32), 8, 8)
            font = ce.ui_font(bold=True)
            font.setPixelSize(23)
            painter.setFont(font)
            painter.drawText(icon.rect(), Qt.AlignmentFlag.AlignCenter, glyph)
            painter.end()
            button.setIcon(QIcon(icon))

    def preview_theme(self, preferences):
        apply_theme(QApplication.instance(), preferences)
        self.apply_heading_fonts()
        self.refresh_icons()
        self.recolor_atom_label_icons()
        self.editor_tools.recolor_icons()
        self.editor.line_number_area.update()
        self.panel.highlight_coord_selection(self.view.selected)
        self.panel.update_summary()
        row = self.panel.freq_table.currentRow()
        self.panel.update_freq()
        if row >= 0:
            self.panel.freq_table.selectRow(row)
        if isinstance(self.results.dialog, ResultDialog):
            table = self.results.dialog.table
            column = table.property("statusColumn")
            if column is not None:
                color_status_column(table, column)
        self.update()
        self.viewport.widget(0).update()
        self.view.update()

    def open_file(self):
        directory = str(Path(self.path).parent) if self.path else ""
        paths, _ = QFileDialog.getOpenFileNames(
            self, display(Message("打开文件")), directory, display(OPEN_FILE_FILTER))
        self.open_paths(paths)

    def open_paths(self, paths):
        self.open_queue.extend((os.path.abspath(path), None, None) for path in paths)
        self.start_next_open()

    def open_in_background(self, path, *, result_type=None, on_ready=None):
        self.open_queue.append((os.path.abspath(path), result_type, on_ready))
        self.start_next_open()

    def start_next_open(self):
        if self.open_worker is not None or self.closing_after_open:
            return
        while self.open_queue:
            path, result_type, on_ready = self.open_queue.popleft()
            if self.activate_open_path(path, result_type):
                if on_ready is not None:
                    on_ready()
                continue
            bind_text(self.open_indicator, "setText", Message("正在打开 %s…", "Opening %s…") % Path(path).name)
            self.open_indicator.show()
            self.open_worker = OpenFileWorker(self, path, result_type, on_ready)
            self.open_worker.finished.connect(self.finish_open)
            self.open_worker.start()
            return
        self.open_indicator.hide()

    def finish_open(self):
        worker = self.open_worker
        if worker is None:
            return
        if self.closing_after_open:
            self.open_worker = None
            worker.deleteLater()
            QApplication.instance().quit()
            return
        modal = QApplication.activeModalWidget()
        if isinstance(modal, QDialog):
            modal.finished.connect(lambda _: QTimer.singleShot(0, self, self.finish_open))
            return
        self.open_indicator.hide()
        if worker.error is not None:
            QMessageBox.warning(self, display(Message("打开失败")), f"{worker.path}\n{error_text(worker.error)}")
        else:
            if not self.activate_open_path(worker.path, worker.result_type):
                self.attach_document(worker.path, worker.result_type, worker.result)
            if worker.on_ready is not None:
                worker.on_ready()
        self.open_worker = None
        worker.deleteLater()
        self.start_next_open()

    def run_editor_command(self, name):
        self.editor.prepare_text()
        getattr(self.editor, name)()

    def documents(self):
        return [self.document_tabs.tabData(i) for i in range(self.document_tabs.count())]

    def find_document(self, path):
        key = os.path.normcase(os.path.realpath(path))
        return next((i for i, document in enumerate(self.documents())
                     if document.path and os.path.normcase(os.path.realpath(document.path)) == key), -1)

    def register_untitled(self):
        document = self.empty_document
        if document is None or self.sender() is not document.editor or document.editor.document().isEmpty():
            return
        self.empty_document = None
        self.add_document_tab(document)

    def add_document_tab(self, document):
        if self.editor_stack.indexOf(document.editor) < 0:
            self.editor_stack.addWidget(document.editor)
            self.viewport.addWidget(document.view)
        with QSignalBlocker(self.document_tabs):
            index = self.document_tabs.addTab("")
            self.document_tabs.setTabData(index, document)
            self.document_tabs.setCurrentIndex(index)
        self.update_document_tabs()
        self.activate_document(index)

    def activate_document(self, index):
        document = self.document_tabs.tabData(index) if index >= 0 else self.empty_document
        if document is None:
            document = self.empty_document = self.make_document()
            self.editor_stack.addWidget(document.editor)
            self.viewport.addWidget(document.view)
        if self.document is document:
            self.update_document_bar()
            return
        self.document.result_tab = self.panel.tabs.currentIndex()
        self.document.frequency_row = self.panel.freq_table.currentRow()
        self.document.scf_segment = self.panel.scf_combo.currentIndex()
        self.close_find_bar()
        if self.timer.isActive():
            self.toggle_play()
        self.view.stop_vibration()
        if self.ligand_dialog:
            self.ligand_dialog.hide()
        self.results.invalidate()
        self.document = document
        if self.ligand_dialog and document.view.ligand_hits:
            self.ligand_dialog.update_hits(document.view.ligand_hits, document.view.ligand_mark_keys)
            self.ligand_dialog.focus_hit(document.view.ligand_focus)
        self.editor_stack.setCurrentWidget(self.editor)
        self.editor_tools.set_editor(self.editor)
        self.refresh_document()
        if document.view.cube:
            self.sync_cube_controls(document.view.cube)
        self.panel.tabs.setCurrentIndex(document.result_tab)
        if 0 <= document.frequency_row < self.panel.freq_table.rowCount():
            self.panel.freq_table.selectRow(document.frequency_row)
        if 0 <= document.scf_segment < self.panel.scf_combo.count():
            self.panel.scf_combo.setCurrentIndex(document.scf_segment)
        for (attribute, _, _), button in zip(ATOM_LABELS, self.label_buttons):
            with QSignalBlocker(button):
                button.setChecked(getattr(self.view, attribute))
        if self.action_editor.isChecked():
            self.editor.setFocus()

    def close_document(self, index):
        if not 0 <= index < self.document_tabs.count():
            return
        document = self.document_tabs.tabData(index)
        if not self.confirm_close_document(document):
            return
        active = document is self.document
        with QSignalBlocker(self.document_tabs):
            self.document_tabs.removeTab(index)
        self.update_document_tabs()
        if active:
            self.activate_document(self.document_tabs.currentIndex())
        for stack, widget in ((self.editor_stack, document.editor), (self.viewport, document.view)):
            stack.removeWidget(widget)
            widget.deleteLater()

    def confirm_close_document(self, document):
        if not document.editor.is_plain_modified():
            return True
        buttons = QMessageBox.StandardButton
        answer = QMessageBox.question(
            self, display(Message("未保存的修改", "Unsaved Changes")),
            display(Message("要保存「%s」中的文本修改吗？", "Save text changes to %s?") % document.name),
            buttons.Save | buttons.Discard | buttons.Cancel, buttons.Save)
        if answer == buttons.Save:
            return self.save_document(document, document.path) if document.path else self.save_as_document(document)
        return answer == buttons.Discard

    def show_multiwfn(self, checked=False, *, quick=None, manual=False):
        if self.multiwfn_dialog is None:
            self.multiwfn_dialog = MultiwfnDialog(self)
        self.multiwfn_dialog.prepare(self.path, quick=quick, manual=manual)
        self.multiwfn_dialog.show()
        self.multiwfn_dialog.raise_()
        self.multiwfn_dialog.activateWindow()

    def show_structure_workspace(self):
        if self.structure_workspace is None:
            self.structure_workspace = StructureWorkspace(self, z_from_symbol, Z_SYMBOL, make_bonds)
        self.structure_workspace.show()
        self.structure_workspace.raise_()
        self.structure_workspace.activateWindow()

    def make_ligand_panel(self, parent):
        db = None
        try:
            db = open_catalog()
            preview = MolView(pick_atoms=False)
            preview.chemcraft_view = False
            preview.set_background("#f4f8fc")
            panel = LigandLibraryPanel(parent, db, preview, parse_content, personal_library_path())
            panel.destroyed.connect(lambda *_: db.close())
            panel.structure_requested.connect(self.open_catalog_ligand)
            from chemview_studio import exchange,batch_exchange
            panel.screen_requested.connect(lambda:batch_exchange(self,panel))
            panel.exchange_requested.connect(lambda record,data: exchange(self,record,data))
            return panel
        except (OSError, ValueError, sqlite3.Error) as exc:
            if db is not None:
                db.close()
            QMessageBox.warning(parent, display(LIBRARY_TITLE), error_text(exc))
            return None

    def open_catalog_ligand(self, record, data, text):
        self.rare_earth_dialog.hide()
        self.exit_editor_full()
        ligand_id = data["ligand_id"]
        for index, document in enumerate(self.documents()):
            if (document.data or {}).get("ligand_id") == ligand_id:
                self.document_tabs.setCurrentIndex(index)
                return
        self.open_document(data, text, result_tab=self.panel.tab_index["coords"])
        if record['issue_count']:
            self.statusBar().showMessage(display(Message(
                "%s · %d 个原子对的距离需复核。",
                "%s · %d atom-pair distances flagged for review.") % (ligand_id, record['issue_count'])), 6000)

    def show_rare_earth(self, section="home"):
        try:
            if self.rare_earth_dialog is None:
                self.rare_earth_dialog = RareEarthDialog(self, self.open_rare_earth_xyz, self.make_ligand_panel)
            self.rare_earth_dialog.navigate(section)
        except OSError as exc:
            QMessageBox.warning(self, display(Message("稀土数据库", "Rare Earth Database")), error_text(exc))
            return
        self.rare_earth_dialog.show()
        self.rare_earth_dialog.raise_()
        self.rare_earth_dialog.activateWindow()

    def open_rare_earth_xyz(self, text, name):
        data = parse_content(text, name)
        self.rare_earth_dialog.hide()
        self.exit_editor_full()
        self.open_document(data, text, result_tab=self.panel.tab_index["coords"])

    def show_structure_editor(self):
        atoms = []
        frame = self.view.current() if hasattr(self, "view") else None
        if frame and frame.get("atoms"):
            atoms = [list(a) for a in frame["atoms"]]
        dialog = StructureEditorDialog(self, atoms)
        dialog.show()

    def show_quick_analysis(self, start="mo"):
        self.show_multiwfn(quick=start if isinstance(start, str) else "mo")

    def show_orbitals(self):
        title = Message("波函数轨道", "Wavefunction Orbitals")
        if not self.path or Path(self.path).suffix.lower() not in (".fch", ".fchk"):
            directory = str(Path(self.path).parent) if self.path else ""
            path, _ = QFileDialog.getOpenFileName(self, display(title), directory,
                display(Message("Gaussian 波函数 (*.fchk *.fch)", "Gaussian Wavefunction (*.fchk *.fch)")))
            if path:
                self.open_in_background(path, on_ready=self.show_orbitals)
            return
        try:
            if self.editor.is_plain_modified() or self.data_revision != self.editor.plain_revision():
                raise ValueError(Message("请保存波函数文件并刷新结构后再计算。",
                                         "Save the wavefunction and refresh the structure before calculating."))
            choices = wavefunction_orbitals(Path(self.path).read_text(encoding=self.document.encoding))
        except (OSError, ValueError) as exc:
            QMessageBox.warning(self, display(title), error_text(exc))
            return
        if self.multiwfn_dialog is None:
            self.multiwfn_dialog = MultiwfnDialog(self)
        workbench = self.multiwfn_dialog
        executable = workbench.saved_executable()
        if not executable:
            self.show_multiwfn(manual=True)
            workbench.notify(Message("请先配置 Multiwfn 程序，再打开轨道功能。",
                                     "Set the Multiwfn executable, then reopen Wavefunction Orbitals."))
            return
        dialog = OrbitalDialog(self, choices, self.document, executable,
                               workbench.output_root.text(), workbench.threads.value())
        if dialog.exec() == QDialog.DialogCode.Accepted:
            self.view.iso_positive = self.view.iso_negative = True
            self.view.orbital_colors = dialog.color_button.colors
            self.view.iso_value = dialog.result["orbital"]["isovalue"]
            self.apply_cube(dialog.result)
            self.exit_editor_full()
            self.statusBar().showMessage(display(Message("已显示 %s", "Showing %s") % dialog.result["name"]), 5000)
        dialog.deleteLater()

    def topology_geometry(self, path):
        text = path.read_text(encoding="utf-8-sig", errors="replace")
        if path.suffix.lower() in (".wfn", ".wfx", ".molden"):
            atoms = wavefunction_atoms(text, path.suffix.lower(), z_from_symbol)
            if not atoms or any(not 1 <= atom[0] <= 118 for atom in atoms):
                raise ValueError(Message("找不到源文件的有效原子坐标。", "No valid atom coordinates found in the source file."))
            return {"label": path.name, "atoms": atoms, "bonds": make_bonds(atoms), "energy": None}
        data = parse_content(text, str(path))
        if not data["frames"]:
            raise ValueError(Message("源文件没有可用结构。", "The source file has no usable structure."))
        return data["frames"][data["defaultFrame"]]

    def close_behavior(self):
        behavior = self.font_settings.value("ui/close_behavior", "ask", type=str)
        return behavior if behavior in ("minimize", "close") else "ask"

    def save_close_behavior(self, behavior):
        self.font_settings.setValue("ui/close_behavior", behavior)
        self.font_settings.sync()
        self.restore_exit_prompt_action.setEnabled(behavior != "ask")

    def request_exit(self):
        # Keep an explicit route to exit even when the window's close button minimizes it.
        self.exit_from_menu = True
        try:
            self.close()
        finally:
            self.exit_from_menu = False

    def ask_close_behavior(self):
        box = QMessageBox(self)
        box.setIcon(QMessageBox.Icon.Question)
        box.setWindowTitle(display(Message("关闭 ChemView", "Close ChemView")))
        box.setText(display(Message("要将 ChemView 最小化到任务栏，还是关闭程序？",
                                    "Minimize ChemView to the taskbar or close the application?")))
        minimize = box.addButton(display(Message("最小化到任务栏", "Minimize to Taskbar")),
                                 QMessageBox.ButtonRole.ActionRole)
        close = box.addButton(display(Message("关闭程序", "Close Application")),
                              QMessageBox.ButtonRole.AcceptRole)
        cancel = box.addButton(QMessageBox.StandardButton.Cancel)
        box.setDefaultButton(close if self.exit_from_menu else minimize)
        box.setEscapeButton(cancel)
        ask_next = text_widget(QCheckBox, Message("下次仍询问", "Ask Next Time"))
        ask_next.setChecked(True)
        box.setCheckBox(ask_next)
        box.exec()
        clicked = box.clickedButton()
        remember = not ask_next.isChecked()
        box.deleteLater()
        if clicked == minimize:
            return "minimize", remember
        if clicked == close:
            return "close", remember
        return None, False

    def closeEvent(self, event):
        behavior = self.close_behavior()
        remember = False
        if behavior == "ask":
            behavior, remember = self.ask_close_behavior()
        elif self.exit_from_menu:
            behavior = "close"
        if behavior != "close":
            event.ignore()
            if behavior == "minimize":
                if remember:
                    self.save_close_behavior(behavior)
                self.showMinimized()
            return
        from chemview_tasks import _pending
        if _pending:
            self.statusBar().showMessage(display(Message("正在完成后台任务，请稍后关闭。","Background tasks are finishing. Close when complete.")),5000)
            event.ignore()
            return
        if self.structure_workspace is not None and self.structure_workspace.extraction.worker is not None:
            self.structure_workspace.raise_()
            event.ignore()
            return
        if self.rare_earth_dialog is not None and not self.rare_earth_dialog.allow_app_close():
            event.ignore()
            return
        if self.multiwfn_dialog is not None and not self.multiwfn_dialog.allow_app_close():
            event.ignore()
            return
        if any(not self.confirm_close_document(document) for document in self.documents()):
            event.ignore()
            return
        if remember:
            self.save_close_behavior(behavior)
        self.open_queue.clear()
        if self.open_worker is not None:
            self.closing_after_open = True
            QApplication.instance().setQuitOnLastWindowClosed(False)
            # A completed worker may have been waiting for a modal dialog.
            if self.open_worker.isFinished():
                QTimer.singleShot(0, self, self.finish_open)
        super().closeEvent(event)

    def show_periodic_table(self, atomic_number=None):
        if self.periodic_table is None:
            try:
                self.periodic_table = PeriodicTableDialog(self)
            except (OSError, ValueError, KeyError) as exc:
                QMessageBox.warning(self, display(Message("元素周期表")), display(Message("无法读取元素数据。\n%s") % error_text(exc)))
                return
        self.periodic_table.show_element(atomic_number)

    def reopen_from_launcher(self, path):
        modal = QApplication.activeModalWidget()
        window = modal or self
        if window.isMinimized():
            window.setWindowState(window.windowState() & ~Qt.WindowState.WindowMinimized)
        window.show()
        window.raise_()
        window.activateWindow()
        if not path:
            return
        if isinstance(modal, QDialog):
            modal.finished.connect(lambda _: QTimer.singleShot(0, self, lambda: self.reopen_from_launcher(path)))
            return
        self.open_in_background(path)

    def activate_open_path(self, path, result_type):
        existing = self.find_document(path)
        if existing >= 0:
            self.document_tabs.setCurrentIndex(existing)
            if result_type == "AMPAC" and self.document.result_type != result_type:
                self.document.result_type = result_type
                self.parse_current()
            return True
        return False

    def open_path(self, path, *, result_type=None):
        path = os.path.abspath(path)
        if self.activate_open_path(path, result_type):
            return True
        try:
            opened = read_document(path, result_type, current=self.view.current())
        except (OSError, ValueError) as exc:
            QMessageBox.warning(self, display(Message("打开失败")), error_text(exc))
            return False
        self.attach_document(path, result_type, opened)
        return True

    def attach_document(self, path, result_type, opened):
        kind, payload = opened
        if kind == "grid":
            current, cube, surface = payload
            if current is self.view.current():
                self.apply_cube(cube, announce=True, surface=surface)
            else:
                self.statusBar().showMessage(display(Message("结构已切换，未叠加网格。",
                                                             "Structure changed. Grid overlay cancelled.")), 6000)
            return
        if kind == "view":
            self.open_saved_view(path, *payload)
            return
        data, text, encoding, surface = payload
        frames = data.get("frames", [])
        periodic = frames and frames[data.get("defaultFrame", 0)].get("cell")
        self.open_document(data, text, path=path, encoding=encoding, result_type=result_type,
                           result_tab=self.panel.tab_index["coords"] if periodic and len(frames) == 1 else 0)
        if data.get("cube"):
            cube = data["cube"]
            self.apply_cube(cube, surface=surface)
            self.statusBar().showMessage(
                display(Message("已载入网格：%d 个数据集，%s", "Grid loaded: %d datasets, %s") %
                (cube["data"].shape[0], "×".join(str(v) for v in cube["shape"]))), 6000)
        elif os.path.splitext(path)[1].lower() == ".gjf":
            self.statusBar().showMessage(
                display(Message("已载入 Gaussian 输入：Ctrl+E 编辑文本，Ctrl+Enter 刷新结构")), 8000)
    def open_saved_view(self, path, saved, grids, surface):
        frame = saved["frame"]
        data = {"name": path, "type": Message("ChemView 视图", "ChemView View"), "frames": [frame],
                "source": saved["source"], "source_step": saved["source_step"]}
        self.open_document(data, self.xyz_text(frame), path=path, result_type="view")
        self.editor.setReadOnly(True)
        view_file.restore_view(self.view, saved, grids, surface=surface)
        if self.view.cube:
            self.sync_cube_controls(self.view.cube)
        for (attribute, _, _), button in zip(ATOM_LABELS, self.label_buttons):
            with QSignalBlocker(button):
                button.setChecked(getattr(self.view, attribute))
        self.sync_frame_label()
        self.panel.highlight_coord_selection(self.view.selected)
        self.statusBar().showMessage(display(Message(
            "已恢复视图 · 来源 %s · 步骤 %d", "View restored · Source %s · Step %d")
            % (saved["source"], saved["source_step"])), 7000)
        return True

    def save_view_as(self):
        if not self.view.current() or not self.view.current()["atoms"]:
            QMessageBox.information(self, display(Message("保存视图", "Save View")),
                                    display(Message("请先载入分子结构。")))
            return
        name = str(Path(self.path).with_suffix(view_file.EXTENSION)) if self.path else "structure.cvview"
        self.save_scene_as(self.view, name)

    def save_scene_as(self, view, name, *, source=None):
        path, _ = QFileDialog.getSaveFileName(self, display(Message("保存视图", "Save View")),
                                              name, display(view_file.FILTER))
        if not path:
            return
        if Path(path).suffix.lower() != view_file.EXTENSION:
            path += view_file.EXTENSION
            if Path(path).exists():
                answer = QMessageBox.question(self, display(Message("保存视图", "Save View")),
                    display(Message("覆盖现有视图文件？", "Replace the existing view file?")),
                    QMessageBox.StandardButton.Yes | QMessageBox.StandardButton.Cancel, QMessageBox.StandardButton.Cancel)
                if answer != QMessageBox.StandardButton.Yes:
                    return
        self.save_view_to(path, view=view, source=source)

    def save_view_to(self, path, *, view=None, source=None):
        try:
            if view is None or view is self.view:
                view = self.view
                source = source or (self.data or {}).get("source") or self.path or self.document.name
                step = (self.data or {}).get("source_step")
            else:
                step = None
            view_file.write_view(path, view, source, step)
            self.statusBar().showMessage(display(Message("已保存视图 · %s", "View saved · %s") % path), 5000)
        except (OSError, ValueError) as exc:
            QMessageBox.warning(self, display(Message("保存视图", "Save View")), error_text(exc))

    def save_file(self):
        if self.document.result_type == "view":
            self.save_view_to(self.path)
        elif self.path:
            self.save_document(self.document, self.path)
        else:
            self.save_as_document(self.document)

    def save_document(self, document, path):
        try:
            from chemview_session import write_bytes
            write_bytes(path, document.editor.toPlainText().encode(document.encoding))
        except (OSError,UnicodeError) as exc:
            QMessageBox.warning(self, display(Message("保存失败")), error_text(exc))
            return False
        document.path = path
        document.editor.mark_plain_saved()
        if document is self.empty_document:
            self.empty_document = None
            self.add_document_tab(document)
        self.update_document_tabs()
        self.statusBar().showMessage(display(Message("已保存 ") + path), 4000)
        return True

    def save_as(self):
        if self.document.result_type == "view":
            self.save_view_as()
        else:
            self.save_as_document(self.document)

    def save_as_document(self, document):
        if (document.data or {}).get("ligand_id") or (document.data or {}).get("atom_replacement"):
            default_path = document.path or document.name
            extension = Path(str(default_path)).suffix
            format_filter = f"{extension[1:].upper()} (*{extension})"
            filters = Message("%s;;所有文件 (*.*)", "%s;;All Files (*.*)") % format_filter
        else:
            default_path = document.path or "molecule.xyz"
            filters = Message("XYZ (*.xyz);;Gaussian 输入 (*.gjf);;日志 (*.log *.out);;所有文件 (*.*)")
        path, _ = QFileDialog.getSaveFileName(
            self, display(Message("另存为")), default_path, display(filters))
        if not path:
            return False
        index = self.find_document(path)
        if index >= 0 and self.document_tabs.tabData(index) is not document:
            QMessageBox.warning(self, display(Message("保存失败")), display(Message(
                "该文件已在另一个标签页中打开。", "This file is already open in another tab.")))
            return False
        return self.save_document(document, path)

    def export_editor_html(self):
        default = Path(self.path).stem if self.path else "document"
        path, _ = QFileDialog.getSaveFileName(
            self, display(Message("导出带格式 HTML", "Export Formatted HTML")), default + ".html",
            "HTML (*.html *.htm)")
        if not path:
            return
        if Path(path).suffix.lower() not in (".html", ".htm"):
            QMessageBox.warning(self, display(Message("导出带格式 HTML", "Export Formatted HTML")),
                                display(Message("请使用 .html 或 .htm 扩展名。", "Use the .html or .htm extension.")))
            return
        try:
            Path(path).write_text(self.editor.formatted_html(), encoding="utf-8")
        except OSError as exc:
            QMessageBox.warning(self, display(Message("保存失败")), str(exc))
            return
        self.statusBar().showMessage(display(Message("已导出 ")) + path, 4000)

    def open_water_example(self):
        text = ("3\nwater\nO 0.000000 0.000000 0.000000\n"
                "H 0.757000 0.586000 0.000000\n"
                "H -0.757000 0.586000 0.000000\n")
        self.open_document(parse_xyz(text, Message("水分子示例.xyz")), text,
                           result_tab=self.panel.tab_index["coords"])

    def open_document(self, data, text, **fields):
        document = self.make_document(data=data, **fields)
        document.editor.set_gaussian_log(data.get("type") == "Gaussian log")
        if len(text) >= 256 * 1024 and not self.action_editor.isChecked():
            document.editor.defer_plain_text(text)
        else:
            document.editor.setPlainText(text)
        document.data_revision = document.editor.plain_revision()
        document.view.set_data(data)
        self.add_document_tab(document)
        self.report_document_parse(data)

    def parse_current(self):
        if self.document.result_type == "view":
            return
        text = self.editor.toPlainText()
        name = self.path or (self.data or {}).get("name", Message("未命名.xyz"))
        try:
            data = parse_ampac(text, name) if self.document.result_type == "AMPAC" else parse_content(text, name)
        except ValueError as exc:
            QMessageBox.warning(self, display(Message("解析失败")), error_text(exc))
            return
        self.apply_document(data)
        if data.get("cube"):
            self.apply_cube(data["cube"])

    def apply_cube(self, cube, *, announce=False, surface=None):
        if "initial_level" in cube:
            self.view.iso_value = cube["initial_level"]
        elif self.view.cube and "initial_level" in self.view.cube:
            self.view.iso_value = .02
        self.view.set_cube(cube, surface=surface)
        self.sync_cube_controls(cube)
        self.sync_frame_label()
        if cube.get("field"):
            self.view.cube_frame = self.view.current()
        if announce:
            self.panel.update_coords(self.view.current(), self.view.selected)
            self.panel.show_tab("summary" if self.data else "coords")
            self.update_document_bar()
            self.statusBar().showMessage(
                display(Message("已载入 %s：%s，%d 个数据集，%s grid") %
                (cube["name"], cube["comment"], cube["data"].shape[0],
                 "×".join(str(v) for v in cube["shape"]))), 6000)

    def sync_cube_controls(self, cube):
        with QSignalBlocker(self.panel.cube_combo), QSignalBlocker(self.panel.iso_slider), \
                QSignalBlocker(self.panel.iso_pos), QSignalBlocker(self.panel.iso_neg):
            self.panel.cube_combo.clear()
            ids = cube["dataset_ids"]
            for k in range(cube["data"].shape[0]):
                add_item(self.panel.cube_combo,
                         Message("轨道 %d") % ids[k] if ids else Message("数据集 %d") % (k + 1), k)
            self.panel.cube_combo.setCurrentIndex(self.view.cube_dataset)
            self.panel.iso_slider.setValue(self.level_position(self.view.iso_value))
            self.panel.iso_pos.setChecked(self.view.iso_positive)
            self.panel.iso_neg.setChecked(self.view.iso_negative)
        self.update_iso_label(self.view.iso_value)

    def apply_document(self, data):
        self.results.invalidate()
        self.document.data = data
        self.editor.set_gaussian_log(data.get("type") == "Gaussian log")
        self.document.data_revision = self.editor.plain_revision()
        self.view.set_data(data)
        self.refresh_document()
        if self.document is self.empty_document:
            self.empty_document = None
            self.add_document_tab(self.document)
        else:
            self.update_document_tabs()
        self.report_document_parse(data)

    def report_document_parse(self, data):
        imag = sum(1 for r in data.get("freqRows", []) if r["imag"])
        note = data.get("parse_note")
        self.statusBar().showMessage(display(note or (
            Message("解析完成：%d 帧，%d 个频率（虚频 %d 个）") %
            (len(data["frames"]), len(data.get("freqRows", [])), imag))), 8000 if note else 5000)

    def refresh_document(self):
        self.set_vibration(False)
        self.panel.set_data(self.data, self.view.idx, self.view.selected)
        if self.conv_dialog is not None:
            self.conv_dialog.reload_data()
        with QSignalBlocker(self.slider):
            self.slider.setMaximum(max(0, len(self.view.frames) - 1))
            self.slider.setValue(self.view.idx)
        self.sync_frame_label()
        self.update_status()

    def on_scf_segment(self):
        self.panel.update_scf()

    def on_scf_marker(self, index):
        self.panel.scf_plot.selected = index
        self.panel.scf_plot.update()
        frame = self.panel.scf_frame()
        if frame is not None:
            self.results.locate_geometry(frame)
        else:
            self.statusBar().showMessage(display(Message("该 SCF 段没有明确对应的坐标。",
                                                         "No geometry is linked to this SCF segment.")), 3500)

    def export_scf_gjf(self):
        frame = self.panel.scf_frame()
        if frame is not None:
            self.results.export_frame_gjf(self, frame)

    def on_spectrum_settings(self):
        self.panel.update_spectra()

    def level_range(self):
        cube = self.view.cube or {}
        if "initial_level" in cube:
            base = math.log10(cube["initial_level"])
            return base - 3, 4.1
        return -4, 3

    def level_position(self, iso):
        start, width = self.level_range()
        return round((math.log10(iso) - start) * 1000 / width)

    def update_iso_label(self, iso):
        units = (self.view.cube or {}).get("unit", "")
        self.panel.iso_label.setText(f"{iso:.5g} {units}".strip())

    def on_iso_settings(self):
        start, width = self.level_range()
        iso = 10 ** (start + self.panel.iso_slider.value() / 1000.0 * width)
        self.update_iso_label(iso)
        self.view.iso_positive = self.panel.iso_pos.isChecked()
        self.view.iso_negative = self.panel.iso_neg.isChecked()
        self.view.set_iso_level(iso)

    def set_cube_level(self, iso):
        self.panel.iso_slider.blockSignals(True)
        self.panel.iso_slider.setValue(self.level_position(iso))
        self.panel.iso_slider.blockSignals(False)
        self.update_iso_label(iso)
        self.view.set_iso_level(iso)

    def edit_orbital_colors(self):
        if self.view.has_orbital_surface():
            self.panel.orbital_colors_btn.edit(view=self.view)

    def on_cube_dataset(self):
        self.view.cube_dataset = max(0, self.panel.cube_combo.currentIndex())
        self.view.set_iso_level(self.view.iso_value)

    def load_cube(self):
        path, _ = QFileDialog.getOpenFileName(self, display(Message("载入 cube 文件")),
                                              os.path.expanduser("~"),
                                              display(Message("Gaussian cube (*.cube *.cub);;所有文件 (*.*)")))
        if path:
            self.open_cube_path(path)

    def open_cube_path(self, path, *, cube=None):
        if cube is None and not self.view.current():
            return self.open_path(path)
        try:
            if cube is None:
                cube = ce.parse_cube(path)
                identify_orbital_cube(cube)
        except Exception as exc:
            QMessageBox.warning(self, display(Message("cube 读取失败")), error_text(exc))
            return False
        if not self.view.current():
            if not self.open_path(path):
                return False
            if self.view.cube and not cube.get("field"):
                return True
        self.apply_cube(cube, announce=True)
        return True

    def clear_cube(self):
        self.view.clear_cube()
        self.grid_action.setEnabled(False)
        self.panel.iso_row.hide()
        self.statusBar().showMessage(display(Message("已清除 cube 等值面")), 3000)

    def open_convergence(self):
        if self.conv_dialog is None:
            self.conv_dialog = ConvergenceDialog(self)
        elif not self.conv_dialog.isVisible():
            self.conv_dialog.reload_data()
        self.conv_dialog.show()
        self.conv_dialog.raise_()
        self.conv_dialog.activateWindow()

    def show_zmatrix(self):
        frame = self.view.current()
        if not frame:
            QMessageBox.information(self, display(Message("Z 矩阵")), display(Message("请先载入结构。")))
            return
        dlg = QDialog(self)
        bind_text(dlg, "setWindowTitle", Message("Z 矩阵（当前帧）"))
        dlg.resize(700, 520)
        text = QPlainTextEdit()
        text.setFont(ce.ui_font())
        text.setReadOnly(True)
        text.setPlainText(ce.zmatrix_text(frame["atoms"]))
        buttons = QDialogButtonBox(QDialogButtonBox.StandardButton.Close)
        buttons.rejected.connect(dlg.reject)
        layout = QVBoxLayout(dlg)
        layout.addWidget(text)
        layout.addWidget(buttons)
        dlg.exec()

    def export_plot(self):
        key = self.panel.tabs.currentIndex()
        rev = {v: k for k, v in self.panel.tab_index.items()}
        name = rev.get(key, "plot")
        widget = {
            "ir": self.panel.ir_plot, "uv": self.panel.uv_plot,
            "scf": self.panel.scf_plot, "levels": self.panel.level_view,
        }.get(name)
        if not widget:
            QMessageBox.information(self, display(Message("导出图表")), display(Message("请切到 IR / UV-Vis / SCF / 轨道能级 标签。")))
            return
        path, selected = QFileDialog.getSaveFileName(
            self, display(Message("导出图表")), name + ".svg",
            "SVG (*.svg);;PDF (*.pdf);;PNG (*.png)")
        if not path:
            return
        if "PNG" in selected:
            ok = widget.export_png(path)
        else:
            kind = "pdf" if "PDF" in selected else "svg"
            exporter = getattr(widget, "export_vector", None)
            ok = exporter(path, kind) if exporter else False
        if ok:
            self.statusBar().showMessage(display(Message("已导出 ") + path), 4000)
        else:
            QMessageBox.warning(self, display(Message("导出失败")),
                                display(Message("无法保存该格式的图表；请选择其他格式或路径。")))

    def show_reaction_profile(self):
        paths = []
        if self.path and os.path.splitext(self.path)[1].lower() in (".log", ".out"):
            paths.append(self.path)
        dialog = ReactionProfileDialog(self, paths)
        dialog.show()

    def show_thermo_summary(self):
        paths = []
        if self.path and os.path.splitext(self.path)[1].lower() in (".log", ".out"):
            paths.append(self.path)
        dialog = ThermoSummaryDialog(self, paths)
        dialog.show()

    def show_nci_dialog(self):
        dialog = NciDialog(self, parse_cube=lambda path: ce.parse_cube(path))
        dialog.show()

    def show_workspace(self):
        dialog = WorkspaceDialog(self, main=self)
        dialog.show()

    def show_python_console(self):
        dialog = ScriptConsoleDialog(self, main=self)
        dialog.show()

    def sync_frame_label(self):
        frame = self.view.current()
        has_atoms = bool(frame and frame["atoms"])
        n = len(self.view.frames)
        self.viewport.setCurrentWidget(self.view if has_atoms else self.viewport.widget(0))
        self.panel.iso_row.setVisible(self.view.cube is not None)
        self.panel.orbital_colors_btn.setVisible(self.view.has_orbital_surface())
        if self.view.has_orbital_surface():
            self.panel.orbital_colors_btn.set_colors(self.view.orbital_colors)
        bind_text(self.welcome_title, "setText", Message("当前文件没有可显示的结构") if self.data
                                   else Message("拖入文件查看分子结构"))
        self.frame_label.setText(f"Step {self.view.idx + 1} / {n}" if frame else "Step — / —")
        self.frame_label.setToolTip(display(frame["label"]) if frame else "")
        self.slider.setEnabled(n > 1)
        self.prev_btn.setEnabled(self.view.idx > 0)
        self.next_btn.setEnabled(n > 1)
        self.play_btn.setEnabled(n > 1)
        if n <= 1 and self.timer.isActive():
            self.toggle_play()
        for widget in (self.reset_btn, self.png_btn, self.bond_analysis_btn,
                       self.ligand_btn, self.replace_atoms_btn, self.replace_atoms_action, *self.label_buttons):
            widget.setEnabled(has_atoms)
        if not self.view.ligand_hits and self.ligand_dialog:
            self.ligand_dialog.hide()
        self.ligand_btn.setChecked(bool(self.view.ligand_hits))
        self.fullscreen_btn.setEnabled(has_atoms or self._structure_fullscreen is not None)
        self.hide_hydrogens_action.setChecked(self.view.hide_hydrogens)
        self.hide_hydrogens_action.setEnabled(has_atoms)
        self.hydrogen_keep_action.setEnabled(has_atoms and bool(self.view.hydrogen_indices()))
        self.sync_vibration_controls()
        self.crystal_btn.setVisible(bool(has_atoms and frame.get("cell")))
        bind_text(self.structure_heading, "setText", Message("晶体结构", "Crystal Structure")
                  if has_atoms and frame.get("cell") else Message("分子结构"))
        self.layout_structure_header()
        self.crystal_action.setEnabled(bool(has_atoms and frame.get("cell")))
        self.grid_action.setEnabled(self.view.cube is not None)

    def sync_workspace_visibility(self):
        has_documents = bool(self.document_tabs.count())
        fullscreen = self._structure_fullscreen is not None
        self.document_bar.setVisible(has_documents and not fullscreen)
        self.show_results_action.setEnabled(has_documents and not fullscreen)
        self.results_card.setVisible(has_documents and not fullscreen and self.show_results_action.isChecked())
        self.structure_header_bar.setVisible(has_documents or fullscreen)
        self.structure_footer.setVisible(has_documents)
        # The empty welcome page already has an Open button.
        editing = self.action_editor.isChecked()
        for action in (self.file_separator, self.toolbar_open, self.toolbar_save):
            action.setVisible(has_documents or editing)
        self.convergence_action.setVisible(has_documents and not editing)
        self.fit_toolbar()

    def update_document_tabs(self):
        self.sync_workspace_visibility()
        self.close_tab_action.setEnabled(bool(self.document_tabs.count()))
        for index, document in enumerate(self.documents()):
            name = display(document.name)
            self.document_tabs.setTabText(index, name.replace("&", "&&"))
            self.document_tabs.setTabToolTip(index, document.path or name)

    def update_document_bar(self):
        if self.data:
            count = len(self.view.frames)
            info = (Message("%s  ·  %d 步", "%s  ·  %d Steps") % (self.data["type"], count)
                    if count != 1 else self.data["type"])
        elif self.view.cube:
            info = Message("Cube  ·  %d 个数据集") % self.view.cube["data"].shape[0]
        else:
            info = ""
        self.document_meta.setText(display(info))
        self.document_meta.setVisible(bool(info))

    def update_status(self):
        self.update_document_bar()
        if not self.data:
            self.statusBar().showMessage(display(Message(
                "就绪  ·  Ctrl+O 打开文件  ·  Ctrl+E 文本编辑器",
                "Ready  ·  Ctrl+O to open  ·  Ctrl+E for the text editor")))
            return
        frame = self.view.current()
        atoms = len(frame["atoms"]) if frame else 0
        bonds = (sum(1 for _ in self.view.displayed_bonds()) if self.view.current_bond_overrides()
                 else len(frame.get("bonds", ())) if frame else 0)
        energy = frame.get("energy") if frame else None
        msg = Message("%s | %s | 帧 %d | 原子 %d | 键 %d") % (
            self.data["name"], self.data["type"], len(self.data["frames"]),
            atoms, bonds)
        if energy is not None:
            msg += " | E = %.6f Eh" % energy
        thermo = self.data.get("thermo", {})
        if "G_thermal" in thermo:
            msg += " | G = %.6f Eh" % thermo["G_thermal"]["value"]
        rows = self.data.get("freqRows", [])
        if rows:
            imag = [r for r in rows if r["imag"]]
            msg += Message(" | 频率 %d 个, 虚频 %d 个") % (len(rows), len(imag))
        self.statusBar().showMessage(display(msg))

    def on_slider(self, value):
        self.view.set_index(value)
        self.sync_frame_label()
        self.panel.energy_table.selectRow(value)
        self.panel.update_coords(self.view.current(), list(self.view.selected))
        self.update_status()

    def jump_frame(self, index):
        if not (0 <= index < len(self.view.frames)):
            return
        self.view.set_index(index)
        self.slider.blockSignals(True)
        self.slider.setValue(index)
        self.slider.blockSignals(False)
        self.sync_frame_label()
        self.panel.energy_table.selectRow(index)
        self.panel.update_coords(self.view.current(), list(self.view.selected))
        self.update_status()

    def prev_frame(self):
        self.jump_frame(max(0, self.view.idx - 1))

    def next_frame(self):
        n = len(self.view.frames)
        if n:
            self.jump_frame((self.view.idx + 1) % n)

    def update_playback_speed(self):
        speed = self.playback_speed.currentData()
        self.timer.setInterval(round(FRAME_INTERVAL_MS / speed))
        self.view.vib_speed = speed

    def toggle_play(self):
        if self.timer.isActive():
            self.timer.stop()
            bind_text(self.play_btn, "setText", Message("播放"))
        elif len(self.view.frames) > 1:
            if self.view.vib_timer.isActive():
                self.set_vibration(False)
            self.timer.start()
            bind_text(self.play_btn, "setText", Message("暂停"))

    def set_atom_label_visible(self, attribute, visible):
        setattr(self.view, attribute, visible)
        self.view.update()

    def select_element(self):
        frame = self.view.current()
        if not frame:
            return
        atoms = frame["atoms"]
        symbols = [Z_SYMBOL.get(number, str(number)) for number in sorted({atom[0] for atom in atoms})]
        title = Message("按元素选择原子", "Select Atoms by Element")
        symbol, ok = QInputDialog.getItem(self, display(title), display(Message("元素", "Element")), symbols, 0, False)
        if ok:
            self.results.select_atoms(i for i, atom in enumerate(atoms)
                                      if Z_SYMBOL.get(atom[0], str(atom[0])) == symbol)

    def select_fragment(self):
        frame = self.view.current()
        if not frame or not self.view.selected:
            self.statusBar().showMessage(display(Message("请先选择片段中的一个原子。",
                                                         "Select an atom in the fragment first.")), 3500)
            return
        neighbors = [[] for _ in frame["atoms"]]
        for i, j, _ in self.view.displayed_bonds():
            neighbors[i].append(j)
            neighbors[j].append(i)
        selected = set(self.view.selected)
        pending = list(selected)
        while pending:
            new = set(neighbors[pending.pop()]) - selected
            selected.update(new)
            pending.extend(new)
        self.results.select_atoms(sorted(selected))

    def invert_atoms(self):
        frame = self.view.current()
        if frame:
            selected = set(self.view.selected)
            self.results.select_atoms(i for i in range(len(frame["atoms"])) if i not in selected)

    def _recognize_ligands(self):
        frame = self.view.current()
        if not frame or not frame.get("atoms"):
            return []
        QApplication.setOverrideCursor(Qt.CursorShape.WaitCursor)
        try:
            try:
                catalog_path = personal_library_path()
            except OSError:
                catalog_path = None
            return ligand_recognition.recognize(frame["atoms"], list(self.view.displayed_bonds()), personal_path=catalog_path)
        finally:
            QApplication.restoreOverrideCursor()

    def toggle_ligand_marks(self, checked=False):
        if self.view.ligand_hits:
            self.clear_ligand_marks()
            return
        if self.timer.isActive():
            self.toggle_play()
        hits = self._recognize_ligands()
        if not hits:
            self.ligand_btn.setChecked(False)
            self.statusBar().showMessage(display(Message(
                "当前结构没有可识别的配体片段。", "No ligand fragments found in this structure.")), 4000)
            return
        self.view.ligand_hits = hits
        self.view.ligand_mark_keys = None
        self.view.update()
        if self.ligand_dialog is None:
            self.ligand_dialog = LigandRecognitionDialog(
                self, hits, self.select_ligand_atoms, self.clear_ligand_marks,
                self.refresh_ligand_marks, self.set_ligand_visibility,
                LIGAND_MARK_COLORS, self.replace_recognized_ligand)
        else:
            self.ligand_dialog.update_hits(hits)
        self.ligand_dialog.show()
        self.ligand_dialog.ensure_view_visible()
        self.ligand_dialog.raise_()
        self.ligand_dialog.activateWindow()
        self.ligand_btn.setChecked(True)
        named, total = ligand_recognition.hit_summary(hits)
        self.statusBar().showMessage(display(Message(
            "识别到 %d 个片段，其中 %d 个匹配到配体库记录。",
            "Found %d fragments, %d matched a catalogue record.") % (total, named)), 4000)

    def set_ligand_visibility(self, keys):
        """Draw outlines and labels only for the fragments checked in the dialog."""
        self.view.ligand_mark_keys = set(keys)
        self.view.update()

    def refresh_ligand_marks(self):
        if self.view.ligand_focus:
            self.select_ligand_atoms(())
        hits = self._recognize_ligands()
        previous = self.view.ligand_mark_keys
        keys = {hit.indices for hit in hits}
        enabled = (previous & keys) if previous is not None else None
        self.view.ligand_hits = hits
        self.view.ligand_mark_keys = enabled
        self.view.update()
        if self.ligand_dialog:
            self.ligand_dialog.update_hits(hits, enabled)
        self.ligand_btn.setChecked(bool(hits))

    def clear_ligand_marks(self):
        if self.view.ligand_focus:
            self.select_ligand_atoms(())
        self.view.ligand_hits.clear()
        self.view.ligand_mark_keys = None
        self.view.update()
        self.ligand_btn.setChecked(False)
        if self.ligand_dialog:
            self.ligand_dialog.hide()

    def select_ligand_atoms(self, indices):
        hit = next((h for h in self.view.ligand_hits if h.indices == indices), None)
        if indices and not hit:
            return
        self.exit_editor_full()
        if hit and self.view.pre_focus_pan is None:
            self.view.pre_focus_pan = self.view.pan
        self.view.ligand_focus = hit
        if self.ligand_dialog:
            self.ligand_dialog.focus_hit(hit)
            if hit and not self.ligand_dialog.isVisible():
                self.ligand_dialog.show()
                self.ligand_dialog.ensure_view_visible()
        self.view.selected = list(indices)
        self.view.selectionChanged.emit(list(indices))
        if hit:
            self.view.repaint()
            target = [self.view._pts[i] for i in hit.indices + hit.metals if i < len(self.view._pts)]
            if target:
                self.view.pan += QPointF(self.view.width()/2 - sum(p[0] for p in target)/len(target),
                                         self.view.height()/2 - sum(p[1] for p in target)/len(target))
        elif self.view.pre_focus_pan is not None:
            self.view.pan = self.view.pre_focus_pan
            self.view.pre_focus_pan = None
        self.view.update()

    def replace_recognized_ligand(self, hit):
        from chemview_exchange_ui import launch
        from chemview_tasks import guarded
        guarded(self.ligand_dialog, lambda: launch(self, hit))

    def replace_atoms(self):
        from chemview_atom_replace import launch
        from chemview_tasks import guarded
        guarded(self, lambda: launch(self))

    def center_selected_atoms(self):
        if not self.view.selected:
            self.statusBar().showMessage(display(Message("请先选择要居中的原子。",
                                                         "Select the atoms to center first.")), 3500)
            return
        self.exit_editor_full()
        self.view.repaint()
        visible = set(self.view.visible_atom_indices(self.view.current()["atoms"]))
        points = [self.view._pts[index] for index in self.view.selected
                  if index in visible and index < len(self.view._pts)]
        if points:
            center_x, center_y = (sum(point[axis] for point in points) / len(points) for axis in (0, 1))
            self.view.pan += QPointF(self.view.width() / 2 - center_x, self.view.height() / 2 - center_y)
            self.view.update()

    def reset_view(self):
        self.view.reset_camera()

    def choose_visible_hydrogens(self):
        if not self.view.hydrogen_indices():
            self.statusBar().showMessage(
                display(Message("当前结构没有氢原子。", "This structure has no hydrogen atoms.")), 3500)
            return
        dialog = HydrogenVisibilityDialog(self.view, self)
        if dialog.exec():
            self.view.set_shown_hydrogens(dialog.checked())
            kept = len(self.view.shown_hydrogens)
            self.statusBar().showMessage(display(
                Message("已保留 %d 个氢原子的显示。", "Keeping %d hydrogen atoms visible.") % kept), 4000)

    def choose_bond_order(self):
        view = self.view
        pair = view.selected_bond_pair()
        if pair is None:
            return
        frame = view.current()
        atoms = frame["atoms"]
        labels = "–".join(f"{Z_SYMBOL.get(atoms[i][0], atoms[i][0])}{i + 1}" for i in pair)
        dialog = BondOrderDialog(self, labels, distance(*(atoms[i] for i in pair)),
                                 view.current_bond_overrides().get(pair))
        playing = self.timer.isActive()
        if playing:
            self.toggle_play()
        try:
            if dialog.exec() and self.view is view and view.current() is frame:
                self.set_bond_order(dialog.selected_order())
        finally:
            if playing and self.view is view:
                self.toggle_play()
            dialog.deleteLater()

    def set_bond_order(self, order):
        view = self.view
        pair = view.selected_bond_pair()
        if pair is None:
            return
        if order is None:
            overrides = view.current_bond_overrides()
            overrides.pop(pair, None)
            if not overrides:
                view.bond_overrides.pop(view.idx, None)
        else:
            view.bond_overrides.setdefault(view.idx, {})[pair] = order
        view.update()
        self.update_status()
        atoms = view.current()["atoms"]
        labels = "–".join(f"{Z_SYMBOL.get(atoms[i][0], atoms[i][0])}{i + 1}" for i in pair)
        self.statusBar().showMessage(display(Message("%s · %s · 当前步", "%s · %s · Current step")
                                             % (labels, BOND_ORDER_CHOICES[order])), 4500)

    def compare_structures(self):
        if not self.view.current():
            QMessageBox.information(self, display(Message("结构对比", "Compare Structures")),
                                    display(Message("请先载入分子结构。")))
            return
        ComparisonDialog(self, MolView).exec()

    def pin_measurement(self):
        indices = tuple(self.view.selected)
        frame = self.view.current()
        if not frame or not 2 <= len(indices) <= 4:
            QMessageBox.information(self, display(Message("固定测量", "Pin Measurement")), display(Message(
                "依次选择 2、3 或 4 个原子以标注距离、键角或二面角。",
                "Select 2, 3 or 4 atoms in order to pin a distance, angle or dihedral.")))
            return
        entry = atom_signature(frame["atoms"]), indices
        if entry not in self.view.measurements:
            self.view.measurements.append(entry)
        self.view.clear_selection()
        self.view.update()

    def manage_measurements(self):
        view = self.view
        dialog = QDialog(self)
        dialog.setWindowTitle(display(Message("固定测量", "Pinned Measurements")))
        dialog.resize(455, 330)
        layout = QVBoxLayout(dialog)
        table = QTableWidget(0, 1)
        table.setHorizontalHeaderLabels([display(Message("原子序号与测量值", "Atom Indices and Measurement"))])
        table.horizontalHeader().setStretchLastSection(True)
        table.setEditTriggers(QAbstractItemView.EditTrigger.NoEditTriggers)
        table.setSelectionBehavior(QAbstractItemView.SelectionBehavior.SelectRows)
        layout.addWidget(table)
        buttons = QDialogButtonBox(QDialogButtonBox.StandardButton.Close)
        buttons.rejected.connect(dialog.reject)
        remove = text_widget(QPushButton, Message("删除所选", "Remove Selected"))
        buttons.addButton(remove, QDialogButtonBox.ButtonRole.ActionRole)
        layout.addWidget(buttons)
        frame = view.current()
        signature = atom_signature(frame["atoms"])

        def refresh():
            table.setRowCount(len(view.measurements))
            for row, (atoms, indices) in enumerate(view.measurements):
                caption = measurement_text(frame["atoms"], indices) if atoms == signature else (
                    "–".join(str(i + 1) for i in indices) + display(Message(" · 当前帧不可用", " · unavailable for this frame")))
                table.setItem(row, 0, QTableWidgetItem(caption))

        def remove_selected():
            rows = sorted({item.row() for item in table.selectedItems()}, reverse=True)
            for row in rows:
                del view.measurements[row]
            refresh()
            view.update()

        remove.clicked.connect(remove_selected)
        refresh()
        dialog.exec()
        dialog.deleteLater()

    def show_measurement_trend(self):
        self.plot_measurement_trend(
            [(i + 1, i) for i in range(len(self.view.frames))], Message("步数"), integer_x=True)

    def plot_measurement_trend(self, samples, x_label, *, integer_x=False, parent=None):
        title = Message("固定测量变化", "Pinned Measurement Trend")
        entries = list(self.view.measurements)
        if not entries:
            QMessageBox.information(parent or self, display(title), display(Message(
                "请先固定一项测量。", "Pin a measurement first.")))
            return
        dialog = ResultDialog(parent or self, title)
        dialog.configure_plot_dialog()
        choice = QComboBox()
        for _, atoms in entries:
            choice.addItem("–".join(str(i + 1) for i in atoms))
        dialog.options.addWidget(text_widget(QLabel, Message("测量", "Measurement")))
        dialog.options.addWidget(choice, 1)
        frames = self.view.frames
        plotted_frames = []

        def update():
            signature, indices = entries[choice.currentIndex()]
            unit = "Å" if len(indices) == 2 else "°"
            plotted_frames.clear()
            rows = []
            for coordinate, index in samples:
                if index is None or atom_signature(frames[index]["atoms"]) != signature:
                    continue
                value = measurement_value(frames[index]["atoms"], indices)
                if value is not None:
                    plotted_frames.append(index)
                    rows.append((coordinate, value, index + 1))
            value_label = Message("测量 / %s", "Measurement / %s") % unit
            dialog.set_table([x_label, value_label, Message("结构步骤", "Structure Step")], rows,
                Message("%d / %d 个点有匹配的结构与有效测量。",
                        "%d / %d points have a matching structure and valid measurement.") % (len(rows), len(samples)))
            dialog.set_curve(title, x_label, value_label, [(x, value) for x, value, _ in rows],
                             include_zero=False, integer_x=integer_x)
            if len(indices) == 4 or len(rows) < len(samples):
                dialog.plot.series[0]["connect"] = False

        def select(row, *_):
            if 0 <= row < len(plotted_frames):
                self.jump_frame(plotted_frames[row])

        dialog.plot.point_clicked.connect(select)
        dialog.table.cellClicked.connect(select)
        choice.currentIndexChanged.connect(update)
        update()
        dialog.exec()

    def export_png(self):
        self.export_view_png(self.view)

    def export_view_png(self, view):
        frame = view.current()
        if not frame or not frame["atoms"]:
            QMessageBox.information(self, display(Message("导出结构 PNG")), display(Message("请先载入分子结构。")))
            return
        running_timers = [timer for timer in (self.timer, view.vib_timer)
                          if timer.isActive()]
        for timer in running_timers:
            timer.stop()
        settings = None
        try:
            settings = StructureExportDialog(self, view)
            if settings.exec() != QDialog.DialogCode.Accepted:
                return
            path, _ = QFileDialog.getSaveFileName(self, display(Message("导出 PNG")), "structure.png",
                                                  "PNG (*.png)")
            if not path:
                return
            if not path.lower().endswith(".png"):
                path += ".png"
            size = settings.output_size()
            from chemview_publication import save_png_async
            save_png_async(self,settings,size,path)
        except Exception as exc:
            QMessageBox.warning(self,"ChemView",str(exc))
        finally:
            if settings is not None:
                settings.deleteLater()
            for timer in running_timers:
                timer.start()

    def on_selection_changed(self, selected):
        if self.view.ligand_focus and tuple(selected) != self.view.ligand_focus.indices:
            self.view.ligand_focus = None
            self.view.pre_focus_pan = None
            if self.ligand_dialog:
                self.ligand_dialog.focus_hit(None)
        self.panel.highlight_coord_selection(selected)
        # Selection details are drawn in the structure viewport HUD instead.
        self.view.update()

    def on_atom_hover(self, index):
        if index < 0 or not self.view.current():
            return
        atoms = self.view.current()["atoms"]
        if index < len(atoms):
            a = atoms[index]
            self.statusBar().showMessage(
                display(Message("悬停 #%d %s (%.4f, %.4f, %.4f)") %
                (index + 1, Z_SYMBOL.get(a[0], str(a[0])), a[1], a[2], a[3])), 2000)

    def on_coord_clicked(self, row, col):
        """点击坐标表行 → 在 3D 视窗中高亮对应原子。"""
        item = self.panel.coord_table.item(row, 0)
        if item is None:
            return
        idx = item.data(Qt.ItemDataRole.UserRole)
        if not isinstance(idx, int):
            return
        multi = bool(QApplication.keyboardModifiers() &
                     (Qt.KeyboardModifier.ShiftModifier |
                      Qt.KeyboardModifier.ControlModifier))
        if multi:
            if idx in self.view.selected:
                self.view.selected.remove(idx)
            else:
                self.view.selected.append(idx)
        else:
            self.view.selected = [idx]
        self.view.selectionChanged.emit(list(self.view.selected))
        self.view.update()

    def on_coord_unit_changed(self):
        self.panel.update_coords(self.view.current(), list(self.view.selected))

    def copy_coords(self):
        if self.panel.coord_table.rowCount() == 0:
            QMessageBox.information(self, display(Message("复制坐标")), display(Message("请先载入结构。")))
            return
        QApplication.clipboard().setText(self.panel.coord_text())
        self.statusBar().showMessage(display(Message("分子坐标已复制到剪贴板")), 4000)

    def save_coords(self):
        if self.panel.coord_table.rowCount() == 0:
            QMessageBox.information(self, display(Message("导出坐标")), display(Message("请先载入结构。")))
            return
        path, _ = QFileDialog.getSaveFileName(
            self, display(Message("导出分子坐标")), "coords.tsv",
            display(Message("制表符文本 (*.tsv *.txt);;CSV (*.csv);;所有文件 (*.*)")))
        if not path:
            return
        try:
            with open(path, 'w', encoding='utf-8') as fh:
                fh.write(self.panel.coord_text())
            self.statusBar().showMessage(display(Message("已导出坐标 ") + path), 4000)
        except OSError as exc:
            QMessageBox.warning(self, display(Message("导出失败")), error_text(exc))

    def on_energy_clicked(self, row, col):
        item = self.panel.energy_table.item(row, 0)
        if item is None:
            return
        index = item.data(Qt.ItemDataRole.UserRole)
        if isinstance(index, int):
            self.jump_frame(index)

    def selected_freq_row(self):
        rows = self.panel.freq_table.selectionModel().selectedRows()
        if not rows:
            return None
        row = rows[0].row()
        item = self.panel.freq_table.item(row, 0)
        if item is None:
            return None
        index = item.data(Qt.ItemDataRole.UserRole)
        if not isinstance(index, int) or not self.data:
            return None
        return self.data.get("freqRows", [])[index]

    def on_freq_clicked(self, row, col):
        freq = self.selected_freq_row()
        if not freq:
            return
        disp = freq.get("disp", [])
        step = self.data.get("freqFrame") if self.data_revision == self.editor.plain_revision() else None
        if step is None:
            disp = []
        if step is not None and step != self.view.idx:
            self.results.locate_geometry(step)
        self.view.set_vibration(disp)
        self.sync_vibration_controls()
        self.statusBar().showMessage(
            display(Message("模式 %d：%.4f cm⁻¹，IR %.3f，%s，原文第 %d 行%s") %
            (freq["index"], freq["freq"],
             freq["ir"] if freq["ir"] is not None else 0.0,
             Message("虚频") if freq["imag"] else Message("实频"), freq["line"],
             Message("；位移向量已载入，可点振动动画") if self.view.has_vibration() else Message("；无位移向量"))), 6000)

    def on_freq_double_clicked(self, index):
        self.locate_selected_freq()

    def locate_selected_freq(self):
        freq = self.selected_freq_row()
        if not freq:
            QMessageBox.information(self, display(Message("定位频率")), display(Message("请先在频率表中选择一行。")))
            return
        self.goto_line(freq["line"])
        self.statusBar().showMessage(display(Message("已定位到频率原文第 %d 行") % freq["line"]), 4000)

    def goto_line(self, line):
        if not line or line < 1:
            return
        self.editor.prepare_text()
        cursor = QTextCursor(self.editor.document())
        block = self.editor.document().findBlockByNumber(
            min(line - 1, self.editor.document().blockCount() - 1))
        cursor.setPosition(block.position())
        self.action_editor.setChecked(True)
        self.editor.setTextCursor(cursor)
        self.editor.centerCursor()

    def sync_vibration_controls(self):
        view, panel = self.view, self.panel
        self.playback_speed.setEnabled(len(view.frames) > 1 or view.has_vibration())
        for box, value in ((panel.vib_paths, view.show_vib_paths), (panel.vib_atoms, view.show_vib_atoms)):
            with QSignalBlocker(box):
                box.setChecked(value)
            box.setEnabled(view.has_vibration())
        with QSignalBlocker(panel.vib_amplitude):
            panel.vib_amplitude.setCurrentIndex(panel.vib_amplitude.findData(view.vib_amplitude))
        panel.vib_amplitude.setEnabled(view.has_vibration())
        with QSignalBlocker(panel.vib_btn):
            panel.vib_btn.setChecked(view.vib_timer.isActive())

    def update_vibration_display(self, *_):
        self.view.show_vib_paths = self.panel.vib_paths.isChecked()
        self.view.show_vib_atoms = self.panel.vib_atoms.isChecked()
        self.view.vib_amplitude = self.panel.vib_amplitude.currentData()
        self.view.update()

    def set_vibration(self, checked):
        active = self.view.vib_timer.isActive()
        want = bool(checked) if checked is not None else not active
        if want and not self.view.has_vibration():
            QMessageBox.information(self, display(Message("振动动画")),
                                    display(Message("请先在「频率」表中点击一个模式载入位移向量。")))
            want = False
        if want and self.timer.isActive():
            self.toggle_play()
        if want != active:
            self.view.vib_speed = self.playback_speed.currentData()
            self.view.toggle_vibration()
        self.sync_vibration_controls()
        self.view.update()

    def goto_ts(self):
        if not self.data:
            return
        for i, frame in enumerate(self.data["frames"]):
            label = frame["label"].lower()
            if "point 0" in label or "ts" in label:
                self.jump_frame(i)
                self.statusBar().showMessage(display(Message("已跳转到 TS：%s") % frame["label"]), 4000)
                return
        self.statusBar().showMessage(display(Message("当前文件没有识别到 TS 帧")), 4000)

    def frame_xyz_text(self):
        frame = self.view.current()
        return self.xyz_text(frame) if frame else None

    @staticmethod
    def xyz_text(frame):
        atoms = frame["atoms"]
        e = frame.get("energy")
        title = frame.get("xyz_comment", frame["label"]).replace("\n", " ")
        if e is not None:
            title += "  E=%.8f" % e
        lines = [str(len(atoms)), title]
        for a in atoms:
            lines.append(" ".join([Z_SYMBOL.get(a[0], str(a[0])), *coordinate_fields(a[1:])]))
        return "\n".join(lines) + "\n"

    def save_frame_xyz(self):
        text = self.frame_xyz_text()
        if not text:
            QMessageBox.information(self, display(Message("导出结构")), display(Message("请先载入结构。")))
            return
        path, _ = QFileDialog.getSaveFileName(self, display(Message("当前帧另存为 XYZ")),
                                              "structure_frame.xyz", "XYZ (*.xyz)")
        if not path:
            return
        with open(path, 'w', encoding='utf-8') as fh:
            fh.write(text)
        self.statusBar().showMessage(display(Message("已导出 ") + path), 4000)

    def copy_frame_xyz(self):
        text = self.frame_xyz_text()
        if not text:
            QMessageBox.information(self, display(Message("复制结构")), display(Message("请先载入结构。")))
            return
        QApplication.clipboard().setText(text)
        self.statusBar().showMessage(display(Message("当前帧 XYZ 已复制到剪贴板")), 4000)

    # ---------- 查找 / 替换 ----------
    def _build_find_bar(self):
        self.find_bar = QWidget()
        self.find_bar.setVisible(False)
        rows = QVBoxLayout(self.find_bar)
        rows.setContentsMargins(2, 1, 2, 1)
        rows.setSpacing(2)
        find_row = QHBoxLayout()
        find_row.setSpacing(3)
        find_row.addWidget(text_widget(QLabel, Message("查找")))
        self.find_edit = QLineEdit()
        bind_text(self.find_edit, "setPlaceholderText", Message("输入文字，回车查找"))
        self.find_edit.returnPressed.connect(self.find_next)
        self.find_edit.textChanged.connect(self.highlight_matches)
        find_row.addWidget(self.find_edit, 1)
        self.prev_match_btn = QPushButton("◀")
        bind_text(self.prev_match_btn, "setToolTip", Message("上一个"))
        self.prev_match_btn.clicked.connect(self.find_prev)
        self.next_match_btn = QPushButton("▶")
        bind_text(self.next_match_btn, "setToolTip", Message("下一个"))
        self.next_match_btn.clicked.connect(self.find_next)
        find_row.addWidget(self.prev_match_btn)
        find_row.addWidget(self.next_match_btn)
        self.case_box = QCheckBox("Aa")
        bind_text(self.case_box, "setToolTip", Message("区分大小写"))
        self.case_box.toggled.connect(self.highlight_matches)
        find_row.addWidget(self.case_box)
        self.close_find_btn = QPushButton("✕")
        bind_text(self.close_find_btn, "setToolTip", Message("关闭"))
        self.close_find_btn.clicked.connect(self.close_find_bar)
        find_row.addWidget(self.close_find_btn)
        replace_row = QHBoxLayout()
        replace_row.setSpacing(3)
        replace_row.addWidget(text_widget(QLabel, Message("替换")))
        self.replace_edit = QLineEdit()
        bind_text(self.replace_edit, "setPlaceholderText", Message("替换为"))
        replace_row.addWidget(self.replace_edit, 1)
        self.replace_btn = text_widget(QPushButton, Message("替换"))
        self.replace_btn.clicked.connect(self.replace_one)
        self.replace_all_btn = text_widget(QPushButton, Message("全部替换"))
        self.replace_all_btn.clicked.connect(self.replace_all)
        replace_row.addWidget(self.replace_btn)
        replace_row.addWidget(self.replace_all_btn)
        rows.addLayout(find_row)
        rows.addLayout(replace_row)

    def close_find_bar(self):
        self.find_bar.setVisible(False)
        self.highlight_matches()

    def _needle(self):
        return self.find_edit.text() if hasattr(self, 'find_edit') else ''

    def _equal(self, a, b):
        if self.case_box.isChecked():
            return a == b
        return a.lower() == b.lower()

    def find_text(self):
        """查找：第一次打开工具条，之后等同查找下一个。"""
        if not self.editor_host.isVisible():
            self.action_editor.setChecked(True)
        if not self.find_bar.isVisible():
            self.find_bar.setVisible(True)
            self.find_edit.setFocus()
            self.find_edit.selectAll()
            return
        self.find_edit.setFocus()
        self.find_edit.selectAll()

    def show_replace(self):
        if not self.editor_host.isVisible():
            self.action_editor.setChecked(True)
        self.find_bar.setVisible(True)
        self.replace_edit.setFocus()
        self.replace_edit.selectAll()

    def highlight_matches(self):
        needle = self._needle()
        selections = []
        if needle:
            text = self.editor.toPlainText()
            case = self.case_box.isChecked()
            hay = text if case else text.lower()
            nd = needle if case else needle.lower()
            pos = 0
            while len(selections) < 2000:
                hit = hay.find(nd, pos)
                if hit < 0:
                    break
                cursor = QTextCursor(self.editor.document())
                cursor.setPosition(hit)
                cursor.setPosition(hit + len(needle), QTextCursor.MoveMode.KeepAnchor)
                sel = QTextEdit.ExtraSelection()
                sel.cursor = cursor
                sel.format.setBackground(QColor('#ffe08a'))
                sel.format.setForeground(QColor('#212d40'))
                selections.append(sel)
                pos = hit + max(1, len(needle))
        self.editor.setExtraSelections(selections)

    def _find_match(self, needle, start, forward):
        text = self.editor.toPlainText()
        case = self.case_box.isChecked()
        hay = text if case else text.lower()
        nd = needle if case else needle.lower()
        if forward:
            pos = hay.find(nd, start)
            if pos < 0:
                pos = hay.find(nd)
        else:
            pos = hay.rfind(nd, 0, max(0, start))
            if pos < 0:
                pos = hay.rfind(nd)
        return pos

    def do_find(self, forward=True):
        needle = self._needle()
        if not needle:
            self.find_edit.setFocus()
            return
        cursor = self.editor.textCursor()
        if forward:
            start = cursor.selectionEnd() if cursor.hasSelection() else cursor.position()
        else:
            start = cursor.selectionStart() if cursor.hasSelection() else cursor.position()
            start = max(0, start - 1)
        pos = self._find_match(needle, start, forward)
        if pos < 0:
            self.statusBar().showMessage(display(Message("未找到：%s") % needle), 3000)
            return
        cursor = QTextCursor(self.editor.document())
        cursor.setPosition(pos)
        cursor.setPosition(pos + len(needle), QTextCursor.MoveMode.KeepAnchor)
        self.editor.setTextCursor(cursor)
        self.editor.centerCursor()
        self.statusBar().showMessage(
            display(Message("找到：%s（第 %d 行）") %
            (needle, line_of(self.editor.toPlainText(), pos))), 3000)

    def find_next(self):
        self.do_find(True)

    def find_prev(self):
        self.do_find(False)

    def replace_one(self):
        needle = self._needle()
        if not needle:
            self.find_edit.setFocus()
            return
        replacement = self.replace_edit.text()
        cursor = self.editor.textCursor()
        if not cursor.hasSelection() or not self._equal(cursor.selectedText(), needle):
            self.do_find(True)
            cursor = self.editor.textCursor()
            if not cursor.hasSelection() or not self._equal(cursor.selectedText(), needle):
                return
        cursor.beginEditBlock()
        cursor.insertText(replacement)
        cursor.endEditBlock()
        self.editor.setTextCursor(cursor)
        self.highlight_matches()
        self.do_find(True)

    def replace_all(self):
        needle = self._needle()
        if not needle:
            self.find_edit.setFocus()
            return
        replacement = self.replace_edit.text()
        text = self.editor.toPlainText()
        case = self.case_box.isChecked()
        hay = text if case else text.lower()
        nd = needle if case else needle.lower()
        chunks, pos, count = [], 0, 0
        while True:
            hit = hay.find(nd, pos)
            if hit < 0:
                break
            chunks.append(text[pos:hit])
            chunks.append(replacement)
            pos = hit + len(needle)
            count += 1
        if not count:
            self.statusBar().showMessage(display(Message("未找到：%s") % needle), 3000)
            return
        chunks.append(text[pos:])
        cursor = QTextCursor(self.editor.document())
        cursor.beginEditBlock()
        cursor.movePosition(QTextCursor.MoveOperation.End,
                            QTextCursor.MoveMode.KeepAnchor)
        cursor.insertText(''.join(chunks))
        cursor.endEditBlock()
        self.highlight_matches()
        self.statusBar().showMessage(display(Message("已替换 %d 处") % count), 4000)

    # ---------- 字体 ----------
    def apply_heading_fonts(self):
        # Qt re-polishes labels when changing stylesheets, including their fonts.
        self.welcome_title.setFont(ce.ui_font_rel(14, True))
        self.welcome_caption.setFont(ce.ui_font_rel(2, True))
        for heading in (self.results_heading, self.structure_heading, self.editor_heading):
            heading.setFont(ce.ui_font_rel(2, True))
        self.fit_toolbar()
        self.layout_structure_header()

    def apply_font(self, family, size, announce=True):
        size = max(6, min(28, int(size)))
        ce.set_ui_font(family, size)
        app = QApplication.instance()
        app_font = ce.ui_font()
        editor_font = ce.ui_font_rel(1)
        if app.font() != app_font:
            app.setFont(app_font)
            # Restyle existing controls that cached the previous application font.
            app.setStyleSheet(app.styleSheet())
        self.setFont(app_font)
        for editor in self.editor_stack.findChildren(CodeEditor):
            with editor.suspend_layout():
                editor.setFont(editor_font)
                if editor.document().defaultFont() != editor_font:
                    editor.document().setDefaultFont(editor_font)
            editor.update_line_number_width()
        for dialog in self.findChildren(QDialog):
            dialog.setFont(app_font)
        self.wordmark.setFont(ce.ui_font_rel(6, True))
        self.wordmark.setStyleSheet(f"font-size: {ce.font_size(6)}pt; font-weight: bold")
        self.apply_heading_fonts()
        self.editor_tools.sync_format(self.editor.currentCharFormat())
        self.panel.apply_font()
        self.view.update()
        if self.conv_dialog is not None:
            self.conv_dialog.apply_font()
        if self.periodic_table is not None:
            self.periodic_table.apply_font()
        for plot in self.findChildren(ce.PlotWidget):
            plot.update()
        if announce:
            prefix = "ui/" if in_english() else "ui/zh_"
            self.font_settings.setValue(prefix + "font_family", self.custom_font_family)
            self.font_settings.setValue(prefix + "font_family_explicit", bool(self.custom_font_family))
            self.font_settings.setValue("ui/font_size", size)
            self.font_settings.setValue(prefix + "font_file", self.font_file)
            self.font_settings.sync()
            self.statusBar().showMessage(display(Message("字体已设为 %s  %d pt") % (family, size)), 4000)

    def toggle_language(self):
        language = "zh" if in_english() else "en"
        self.font_settings.setValue("ui/language", language)
        self.font_settings.sync()
        set_language(QApplication.instance(), language)
        retranslate(self)
        self.font_menu_key.setEnabled(not in_english())
        if hasattr(self,"screening"):
            self.screening.refresh_language()
        if self.multiwfn_dialog is not None:
            self.multiwfn_dialog.quick.refresh_language()
        if self.rare_earth_dialog is not None and self.rare_earth_dialog.catalog is not None:
            self.rare_earth_dialog.catalog.refresh_language()
        self.restore_font()
        self.layout_structure_header()
        self.panel.update_energy(self.view.idx)
        freq_row = self.panel.freq_table.currentRow()
        self.panel.update_freq()
        if freq_row >= 0:
            self.panel.freq_table.selectRow(freq_row)
        self.sync_frame_label()
        self.update_document_tabs()
        self.update_status()
        if self.conv_dialog is not None:
            self.conv_dialog.refresh()
        if self.periodic_table is not None:
            self.periodic_table.refresh_language()
        if isinstance(self.results.dialog, ResultDialog):
            self.results.dialog.refresh_language()
        for plot in self.findChildren(ce.PlotWidget):
            plot.update()
        self.view.update()

    def font_bigger(self):
        self.apply_font(ce.UI_FONT_FAMILY, ce.UI_FONT_SIZE + 1)

    def font_smaller(self):
        self.apply_font(ce.UI_FONT_FAMILY, ce.UI_FONT_SIZE - 1)

    def choose_font(self):
        ok, font = QFontDialog.getFont(
            ce.ui_font(), self, display(Message("选择界面字体")))
        if ok:
            if font.family() not in self.imported_families:
                self.font_file = ""
            self.custom_font_family = font.family()
            self.apply_font(self.custom_font_family, font.pointSize())

    def import_font(self):
        title = Message("导入字体文件", "Import Font File")
        path, _ = QFileDialog.getOpenFileName(
            self, display(title), self.font_file, display(Message(
                "字体文件 (*.ttf *.otf *.ttc *.otc)", "Font Files (*.ttf *.otf *.ttc *.otc)")))
        if not path:
            return
        families = self.register_font(path)
        if not families:
            QMessageBox.warning(self, display(title), display(Message("无法读取这个字体文件。",
                                                                       "The font file could not be loaded.")))
            return
        family = families[0]
        if len(families) > 1:
            family, ok = QInputDialog.getItem(self, display(title), display(Message("字体系列", "Font Family")),
                                             families, 0, False)
            if not ok:
                return
        self.font_file = path
        self.imported_families = families
        self.custom_font_family = family
        self.apply_font(family, ce.UI_FONT_SIZE)

    def register_font(self, path):
        if not path or not Path(path).is_file():
            return []
        if path in self.registered_font_files:
            return self.registered_font_files[path]
        identifier = QFontDatabase.addApplicationFont(path)
        if identifier < 0:
            return []
        families = QFontDatabase.applicationFontFamilies(identifier)
        self.registered_font_files[path] = families
        return families

    def restore_font(self):
        self.font_settings.sync()
        prefix = "ui/" if in_english() else "ui/zh_"
        path = self.font_settings.value(prefix + "font_file", "", type=str)
        family = self.font_settings.value(prefix + "font_family", "", type=str)
        size = self.font_settings.value("ui/font_size", ce.DEFAULT_UI_FONT_SIZE, type=int)
        self.font_file = ""
        self.imported_families = []
        if path:
            self.imported_families = self.register_font(path)
            if family in self.imported_families:
                self.font_file = path
            else:
                family = ""
        elif family == "Microsoft YaHei UI" and not self.font_settings.value(prefix + "font_family_explicit", False, type=bool):
            family = ""
        self.custom_font_family = family
        self.apply_font(family or ce.default_ui_font_family(), size, announce=False)

    def reset_font(self):
        self.font_file = ""
        self.custom_font_family = ""
        self.apply_font(ce.default_ui_font_family(), ce.DEFAULT_UI_FONT_SIZE)

    def exit_editor_full(self):
        """从全窗口编辑模式返回正常分栏布局。"""
        if self.action_editor.isChecked():
            self.action_editor.setChecked(False)

    def exit_expanded_view(self):
        if self._structure_fullscreen is not None:
            self.toggle_structure_fullscreen()
        else:
            self.exit_editor_full()

    def layout_structure_header(self):
        if not hasattr(self, "structure_header"):
            return
        controls = self.structure_header.itemAt(1)
        if controls:
            need = self.structure_heading.sizeHint().width() + controls.sizeHint().width() + 48
            width = self.structure_header.parentWidget().width()
            direction = QBoxLayout.Direction.TopToBottom if need > width else QBoxLayout.Direction.LeftToRight
            if self.structure_header.direction() != direction:
                self.structure_header.setDirection(direction)

    def toggle_structure_fullscreen(self):
        splitter = self.structure_splitter
        surrounding = (self.workbench_toolbar, self.menuBar(), self.statusBar())
        if self._structure_fullscreen is None:
            self._structure_fullscreen = (self.windowState(), splitter.sizes())
            self.sync_workspace_visibility()
            for widget in surrounding:
                widget.hide()
            self.showFullScreen()
            caption = Message("退出全屏 · Esc", "Exit Full Screen · Esc")
        else:
            previous_state, sizes = self._structure_fullscreen
            self._structure_fullscreen = None
            self.setWindowState(previous_state)
            self.show()
            for widget in surrounding:
                widget.show()
            self.sync_workspace_visibility()
            if sizes[0] > 0:
                splitter.setSizes(sizes)
            caption = Message("全屏", "Full Screen")
        bind_text(self.fullscreen_btn, "setAccessibleName", caption)
        bind_text(self.fullscreen_btn, "setToolTip", caption)
        self.sync_frame_label()

    def on_toggle_editor(self, visible):
        if visible and self._structure_fullscreen is not None:
            self.toggle_structure_fullscreen()
        self.workspace.setCurrentWidget(self.editor_host if visible else self.normal_widget)
        bind_text(self.action_editor, "setText", Message("返回工作台") if visible else Message("文本编辑器"))
        self.sync_workspace_visibility()
        if visible:
            self.editor.setFocus()

    def show_third_party_licenses(self):
        QMessageBox.information(
            self, display(Message("第三方许可", "Third-Party Licenses")),
            display(Message(
                "ChemView 使用按 LGPLv3 分发的 Qt、PySide6 和 Shiboken。"
                "请查看程序目录中的 THIRD_PARTY_NOTICES.md。晶体模块使用 Gemmi，"
                "详见 _internal/Crystal-Notices.txt。可直接读取 VESTA 结构，无需安装其他软件。",
                "ChemView uses Qt, PySide6, and Shiboken under LGPLv3. "
                "See THIRD_PARTY_NOTICES.md in the application folder for the license texts, "
                "corresponding source, and library replacement instructions. For Gemmi see "
                "_internal/Crystal-Notices.txt. VESTA structures are read directly in ChemView.")))

    def convert_chk_to_fchk(self):
        """Convert a Gaussian binary checkpoint with the built-in reader."""
        source_path, _ = QFileDialog.getOpenFileName(
            self, display(Message("选择 Gaussian CHK 文件", "Select a Gaussian CHK file")), "",
            display(Message("Gaussian 检查点 (*.chk);;所有文件 (*.*)",
                            "Gaussian checkpoint (*.chk);;All Files (*.*)")))
        if not source_path:
            return
        source = Path(source_path)
        target_path, _ = QFileDialog.getSaveFileName(
            self, display(Message("保存 FChK 文件", "Save the FChK file")),
            str(source.with_suffix(".fchk")),
            display(Message("格式化检查点 (*.fchk);;所有文件 (*.*)",
                            "Formatted checkpoint (*.fchk);;All Files (*.*)")))
        if not target_path:
            return
        target = Path(target_path)
        if target.suffix.lower() != ".fchk":
            target = target.with_suffix(".fchk")
        if target.exists() and QMessageBox.question(
                self, display(Message("覆盖文件", "Replace file")),
                display(Message("目标文件已存在，是否覆盖？", "Replace the existing destination file?")),
                defaultButton=QMessageBox.StandardButton.No) != QMessageBox.StandardButton.Yes:
            return

        try:
            info = chk_format.convert_chk(source, target)
        except (chk_format.ChkError, OSError, ValueError, struct.error) as exc:
            QMessageBox.warning(
                self, display(Message("转换失败", "Conversion failed")), error_text(exc))
            return
        answer = QMessageBox.question(
            self, display(Message("转换完成", "Conversion complete")),
            display(Message(
                "已生成 %s（%d 个原子、%d 个基函数）。是否现在打开？",
                "Created %s (%d atoms, %d basis functions). Open it now?")
                % (target.name, info["atoms"], info["basis"])),
            defaultButton=QMessageBox.StandardButton.Yes)
        if answer == QMessageBox.StandardButton.Yes:
            self.open_in_background(str(target))

    def manual_file(self):
        candidates = (
            Path(__file__).with_name(MANUAL_FILE_NAME),
            Path(__file__).resolve().parent / "output" / "manual" / MANUAL_FILE_NAME,
            Path(__file__).resolve().parent.parent / "output" / "manual" / MANUAL_FILE_NAME,
        )
        return next((path for path in candidates if path.is_file()), None)

    def show_manual(self):
        path = self.manual_file()
        if path is None:
            QMessageBox.warning(
                self, display(Message("使用说明书", "User Manual")),
                display(Message("未找到说明书文件 %s。", "Could not find the manual file %s.")
                        % MANUAL_FILE_NAME))
            return
        QDesktopServices.openUrl(QUrl.fromLocalFile(str(path)))

def main():
    if sys.argv[1:] == ["--self-test"]:
        from chemview_selftest import run
        return run()
    if len(sys.argv) == 3 and sys.argv[1] == "--quick-worker":
        from chemview_quick import main as run_analysis
        return run_analysis(sys.argv[2])
    # Qt WebEngine needs shared OpenGL contexts before QApplication is created.
    QApplication.setAttribute(Qt.ApplicationAttribute.AA_ShareOpenGLContexts, True)
    app = QApplication(sys.argv)
    app.setOrganizationName("ChemView")
    app.setApplicationName("ChemView")
    app.setApplicationVersion("2.0.0")
    app.setWindowIcon(QIcon(str(Path(__file__).with_name("chemview_1024.png"))))
    settings = QSettings("ChemView", "ChemView")
    set_language(app, "zh" if settings.value("ui/language", "en", type=str) == "zh" else "en")
    path = os.path.abspath(sys.argv[1]) if len(sys.argv) > 1 else ""
    instance = None
    try:
        directory = QStandardPaths.writableLocation(QStandardPaths.StandardLocation.AppLocalDataLocation)
        if not directory:
            raise OSError("Could not locate the user application data directory.")
        instance = ApplicationInstance(os.path.join(directory,"desktop-v2"))
        if not instance.start(path):
            return 0
    except OSError as exc:
        QMessageBox.warning(None, "ChemView", display(Message("无法启动 ChemView。\n%s",
                                                             "Could not start ChemView.\n%s")) % exc)
        return 1
    try:
        ce.load_bundled_chinese_font()
        ce.set_ui_font(ce.default_ui_font_family(), ce.DEFAULT_UI_FONT_SIZE)
        apply_theme(app, ThemePreferences.load(settings))
        win = MainWindow()
        win.restore_font()
        instance.open_requested.connect(win.reopen_from_launcher, Qt.ConnectionType.QueuedConnection)
        win.show()
        if path:
            win.open_in_background(path)
        return app.exec()
    finally:
        instance.close()


if __name__ == "__main__":
    sys.modules.setdefault("chemview_app", sys.modules[__name__])
    sys.exit(main())
