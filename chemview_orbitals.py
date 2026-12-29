"""Generate and display orbital isosurfaces from formatted checkpoints."""

from dataclasses import asdict, dataclass
import json
import math
from pathlib import Path
import re
import shutil
import tempfile

from PySide6.QtCore import QProcess, QProcessEnvironment, QTimer
from PySide6.QtWidgets import (
    QComboBox, QDialog, QDialogButtonBox, QFormLayout, QLabel, QPushButton, QVBoxLayout,
)

import chemview_extras as ce
from chemview_orbital_surface import OrbitalColorButton
from chemview_i18n import Message, add_item, bind_text, display, error_text, text_widget
from chemview_multiwfn import external_dll_search, multiwfn_environment
from chemview_results import fchk_records


@dataclass(frozen=True)
class Orbital:
    spin: str
    number: int
    engine_index: int
    energy: float
    occupation: int
    frontier: str

    @property
    def label(self):
        spin = {"Alpha": "α", "Beta": "β"}.get(self.spin)
        return f"{spin + ' ' if spin else ''}MO {self.number}" + (f" · {self.frontier}" if self.frontier else "")


def wavefunction_orbitals(text):
    records = fchk_records(text, ["Number of alpha electrons", "Number of beta electrons",
                                  "Alpha Orbital Energies", "Beta Orbital Energies",
                                  "Number of basis functions"])
    data = {k: value for k, (value, _) in records.items()}
    alpha, beta = data.get("Alpha Orbital Energies", []), data.get("Beta Orbital Energies", [])
    na = data.get("Number of alpha electrons", -1)
    nb = data.get("Number of beta electrons", -1)
    basis = data.get("Number of basis functions", 0)
    coefficient_counts = {name: int(n) for name, n in re.findall(
        r"^(Alpha|Beta) MO coefficients\s+R\s+N=\s*(\d+)\s*$", text, re.M)}
    has_shells = re.search(r"^Shell types\s+I\s+N=\s*\d+\s*$", text, re.M)
    if (not alpha or not has_shells or not basis or
            coefficient_counts.get("Alpha") != len(alpha) * basis or
            ((beta or "Beta" in coefficient_counts) and coefficient_counts.get("Beta") != len(beta) * basis)
            or not all(math.isfinite(e) for e in (*alpha, *beta))
            or not (0 <= na <= len(alpha) and 0 <= nb <= len(beta or alpha))):
        raise ValueError(Message("该 FCH/FCHK 缺少完整的基组、轨道系数或占据信息。请从原始检查点运行 formchk。",
                                 "This FCH/FCHK lacks complete basis, orbital coefficient or occupation records. Regenerate it with formchk."))
    spin_sets = [("Alpha", alpha, na), ("Beta", beta, nb)] if beta else [
        ("Shared", alpha, max(na, nb))]
    choices = {}
    for spin, energies, occupied in spin_sets:
        offset = len(alpha) if spin == "Beta" else 0
        choices[spin] = []
        for i, energy in enumerate(energies, 1):
            occ = int(i <= occupied) if beta else int(i <= na) + int(i <= nb)
            frontier = "HOMO" if i == occupied else "LUMO" if i == occupied + 1 else ""
            choices[spin].append(Orbital(spin, i, i + offset, energy, occ, frontier))
    return choices


class OrbitalDialog(QDialog):
    def __init__(self, main, choices, document, executable, output_directory, threads):
        super().__init__(main)
        self.document = document
        self.frame = document.view.current()
        self.executable = Path(executable).resolve()
        self.output_directory = Path(output_directory).expanduser()
        self.threads = threads
        self.choices = choices
        self.result = None
        self.cancelled = False
        bind_text(self, "setWindowTitle", Message("波函数轨道", "Wavefunction Orbitals"))
        self.resize(550, 235)

        layout = QVBoxLayout(self)
        form = QFormLayout()
        file_label = QLabel(Path(document.path).name)
        file_label.setToolTip(document.path)
        form.addRow(text_widget(QLabel, Message("波函数文件", "Wavefunction")), file_label)
        self.spin = QComboBox()
        for spin in choices:
            add_item(self.spin, {"Shared": Message("共用轨道", "Shared orbitals"),
                                 "Alpha": "α (Alpha)", "Beta": "β (Beta)"}[spin], spin)
        form.addRow(text_widget(QLabel, Message("自旋", "Spin")), self.spin)
        self.orbitals = QComboBox()
        form.addRow(text_widget(QLabel, Message("分子轨道", "Molecular orbital")), self.orbitals)
        self.resolution = QComboBox()
        for title, quality in ((Message("快速", "Quick"), 1), (Message("标准", "Standard"), 2),
                               (Message("精细", "Fine"), 3)):
            add_item(self.resolution, title, quality)
        self.resolution.setCurrentIndex(1)
        form.addRow(text_widget(QLabel, Message("计算网格", "Grid")), self.resolution)
        self.color_button = OrbitalColorButton(document.view.orbital_colors)
        self.color_button.clicked.connect(self.color_button.edit)
        form.addRow(text_widget(QLabel, Message("正 / 负相位", "Phase + / −")), self.color_button)
        layout.addLayout(form)
        self.status = QLabel()
        self.status.setWordWrap(True)
        layout.addWidget(self.status)
        buttons = QDialogButtonBox(QDialogButtonBox.StandardButton.Cancel)
        self.start_button = text_widget(QPushButton, Message("计算并显示", "Calculate and Show"))
        self.start_button.setProperty("primary", True)
        buttons.addButton(self.start_button, QDialogButtonBox.ButtonRole.ActionRole)
        buttons.rejected.connect(self.reject)
        layout.addWidget(buttons)

        self.process = QProcess(self)
        self.process.finished.connect(self.finish)
        self.process.errorOccurred.connect(self.process_error)
        self.timeout = QTimer(self)
        self.timeout.setSingleShot(True)
        self.timeout.timeout.connect(self.abort_timeout)
        self.start_button.clicked.connect(self.start)
        self.spin.currentIndexChanged.connect(self.update_choices)
        self.update_choices()

    def update_choices(self):
        self.orbitals.clear()
        for index, orbital in enumerate(self.choices[self.spin.currentData()]):
            caption = Message("%s · %.6f Eh · 占据数 %d", "%s · %.6f Eh · Occupation %d") % (
                orbital.label, orbital.energy, orbital.occupation)
            add_item(self.orbitals, caption, orbital.number)
            if orbital.frontier == "HOMO":
                self.orbitals.setCurrentIndex(index)

    def set_busy(self, busy):
        for widget in (self.spin, self.orbitals, self.resolution, self.color_button, self.start_button):
            widget.setEnabled(not busy)

    def start(self):
        self.cancelled = False
        orbital = self.choices[self.spin.currentData()][self.orbitals.currentIndex()]
        quality = self.resolution.currentData()
        commands = f"200\n3\n{orbital.engine_index}\n{quality}\n2\n0\nq\n"
        try:
            self.output_directory.mkdir(parents=True, exist_ok=True)
            self.run = Path(tempfile.mkdtemp(prefix="chemview-orbital-", dir=self.output_directory)).resolve()
            source = Path(self.document.path)
            # Relative ASCII names also work with older Windows Fortran builds.
            input_name = "wavefunction" + source.suffix.lower()
            shutil.copyfile(source, self.run / input_name)
            (self.run / "commands.txt").write_text(commands, encoding="ascii")
            self.record = {**asdict(orbital), "label": orbital.label, "wavefunction": str(source),
                           "engine": str(self.executable), "grid_quality": quality,
                           "colors": self.color_button.colors.phase_hex(),
                           "orbital_colors": self.color_button.colors.to_record(),
                           "isovalue": .03, "cube": "orbital.cub", "phase": "positive and negative wavefunction values"}
            (self.run / "session.json").write_text(json.dumps(self.record, ensure_ascii=False, indent=2), encoding="utf-8")
        except OSError as exc:
            self.status.setText(error_text(exc))
            return
        args = [input_name]
        if self.threads:
            args.extend(("-nt", str(self.threads)))
        env = QProcessEnvironment()
        for name, value in multiwfn_environment(self.executable).items():
            env.insert(name, value)
        self.process.setProcessEnvironment(env)
        self.process.setWorkingDirectory(str(self.run))
        self.process.setStandardInputFile(str(self.run / "commands.txt"))
        self.process.setProcessChannelMode(QProcess.ProcessChannelMode.MergedChannels)
        self.process.setStandardOutputFile(str(self.run / "multiwfn.log"))
        self.set_busy(True)
        self.status.setText(display(Message("Multiwfn 正在生成轨道网格…", "Multiwfn is calculating the orbital grid…")))
        self.timeout.start(600_000)
        with external_dll_search():
            self.process.start(str(self.executable), args)

    def process_error(self, error):
        if error == QProcess.ProcessError.FailedToStart:
            self.timeout.stop()
            self.set_busy(False)
            self.status.setText(self.process.errorString())

    def abort_timeout(self):
        self.cancelled = True
        self.process.kill()
        self.status.setText(display(Message("轨道计算已超时。", "The orbital calculation timed out.")))

    def reject(self):
        self.cancelled = True
        self.timeout.stop()
        if self.process.state() != QProcess.ProcessState.NotRunning:
            self.process.kill()
            self.process.waitForFinished(1000)
        super().reject()

    def finish(self, code, status):
        self.timeout.stop()
        self.set_busy(False)
        if self.cancelled:
            return
        try:
            if code or status != QProcess.ExitStatus.NormalExit:
                raise ValueError(Message("Multiwfn 未正常结束（退出码 %d）。", "Multiwfn did not finish normally (exit code %d).") % code)
            cube = ce.parse_cube(self.run / "orbital.cub")
            if cube["dataset_ids"] != [self.record["engine_index"]] or not ce.same_geometry(
                    self.frame["atoms"], cube["atoms"], tolerance=2e-6):
                raise ValueError(Message("Cube 的轨道编号或坐标与所选波函数不符。",
                                         "The cube orbital index or geometry does not match the selected wavefunction."))
            log = (self.run / "multiwfn.log").read_text(encoding="utf-8", errors="replace")
            match = re.search(r"^\s*Version\s+(.+)$", log, re.M)
            if match:
                self.record["version"] = match[1].strip()
            (self.run / "session.json").write_text(json.dumps(self.record, ensure_ascii=False, indent=2), encoding="utf-8")
        except (OSError, ValueError, IndexError) as exc:
            self.status.setText(f"{error_text(exc)}\n{self.run / 'multiwfn.log'}")
            return
        cube["field"] = "orbital"
        cube["name"] = self.record["label"]
        cube["orbital"] = self.record
        self.result = cube
        self.accept()
