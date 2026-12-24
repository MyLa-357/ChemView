"""Run an independently installed Multiwfn and open its exported results."""
import codecs
from contextlib import contextmanager
import ctypes
import json
import locale
import os
from pathlib import Path
import re
import shutil
import subprocess
import sys
import tempfile

from PySide6.QtCore import QProcess, QProcessEnvironment, QSettings, QStandardPaths, QTimer, QUrl, Qt
from PySide6.QtGui import QDesktopServices, QTextCursor
from PySide6.QtWidgets import (
    QDialog, QFileDialog, QFileSystemModel, QGridLayout, QHBoxLayout, QLineEdit, QListWidget, QListWidgetItem, QMessageBox,
    QPlainTextEdit, QPushButton, QSpinBox, QSplitter, QTabWidget, QTreeView,
    QVBoxLayout, QWidget,
)

from chemview_i18n import Message, add_tab, bind_text, display, text_widget
import chemview_extras as ce
from chemview_result_views import label
from chemview_topology import TOPOLOGY_COMMANDS, topology_file

# External analysis engine citation: Lu & Chen, J. Comput. Chem. 33 (2012), 580–592,
# https://doi.org/10.1002/jcc.22885; Lu, J. Chem. Phys. 161 (2024), 082503,
# https://doi.org/10.1063/5.0216272.
OFFICIAL_PAGE = "http://sobereva.com/multiwfn/"
WAVEFUNCTION_FILTER = Message(
    "波函数与网格 (*.fch *.fchk *.wfn *.wfx *.molden *.gfw *.mwfn *.cube *.cub *.xyz);;所有文件 (*.*)",
    "Wavefunctions and grids (*.fch *.fchk *.wfn *.wfx *.molden *.gfw *.mwfn *.cube *.cub *.xyz);;All files (*.*)",
)
DIALOG_OPTIONS = QFileDialog.Option(0)
EXECUTABLE_SETTING = "multiwfn/executable"
MENU_OPTION = re.compile(r"^\s*(-?\d+|[qr])\s+([A-Za-z(][^\r\n]+)$")
MENU_COLUMN = re.compile(r"\s{2,}(?=(?:-?\d+|[qr])\s+[A-Za-z(])")


def existing_executable(value):
    if not value:
        return None
    path = Path(value).expanduser()
    if path.is_file() and (sys.platform != "win32" or path.suffix.lower() == ".exe"):
        return path.absolute()
    return None


def multiwfn_environment(exe):
    env = os.environ.copy()
    if (exe.parent / "settings.ini").is_file() or not env.get("Multiwfnpath"):
        env["Multiwfnpath"] = str(exe.parent)
    env["FORT_BUFFERED"] = "FALSE"
    env["GFORTRAN_UNBUFFERED_ALL"] = "1"
    return env


def current_menu(text):
    """Identify the most recent block of text menu choices from the executable."""
    options = []
    recent = []
    for line in text.splitlines():
        if MENU_OPTION.match(line):
            # Multiwfn prints several independent choices on one console line.
            for column in MENU_COLUMN.split(line.strip()):
                match = MENU_OPTION.match(column)
                if match:
                    recent.append(match.groups())
        elif line.strip():
            if len(recent) >= 2:
                options = recent
            recent = []
    return recent if len(recent) >= 2 else options


@contextmanager
def external_dll_search():
    """Undo the Windows bootloader DLL override while spawning a child."""
    bundle = getattr(sys, "_MEIPASS", None)
    if sys.platform != "win32" or bundle is None:
        yield
        return
    set_directory = ctypes.windll.kernel32.SetDllDirectoryW
    set_directory(None)
    try:
        yield
    finally:
        set_directory(str(bundle))


class MultiwfnDialog(QDialog):
    def __init__(self, main):
        super().__init__(main)
        self.main = main
        self.settings = QSettings("ChemView", "ChemView")
        self.run_dir = None
        self.run_input = None
        self.run_mode = None
        self.native = None
        self.transcript = None
        self.commands = None
        self.decoder = None
        self.console_tail = ""
        self.listed_menu = []
        self.stop_requested = False
        self.process = QProcess(self)
        self.process.setProcessChannelMode(QProcess.ProcessChannelMode.MergedChannels)
        self.process.readyReadStandardOutput.connect(self.read_output)
        self.process.started.connect(self.process_started)
        self.process.finished.connect(self.process_finished)
        self.process.errorOccurred.connect(self.process_error)
        self.poll_native = QTimer(self)
        self.poll_native.setInterval(300)
        self.poll_native.timeout.connect(self.native_status)

        bind_text(self, "setWindowTitle", Message("Multiwfn 工作台", "Multiwfn Workbench"))
        self.setWindowFlag(Qt.WindowType.WindowMaximizeButtonHint, True)
        self.resize(1100, 742)
        self.auto_input = ""

        self.executable = QLineEdit()
        self.input_file = QLineEdit()
        self.output_root = QLineEdit()
        for edit in (self.executable, self.input_file, self.output_root):
            edit.setReadOnly(True)
        self.executable.setText(self.saved_executable())
        documents = QStandardPaths.writableLocation(QStandardPaths.StandardLocation.DocumentsLocation)
        default_root = str(Path(documents or Path.home()) / "ChemView" / "Multiwfn")
        self.output_root.setText(self.settings.value("multiwfn/output_root", default_root, type=str))
        settings_grid = QGridLayout()
        for row, (name, edit, action) in enumerate((
            (Message("Multiwfn 程序", "Multiwfn executable"), self.executable, self.choose_executable),
            (Message("波函数或输入文件", "Wavefunction or input file"), self.input_file, self.choose_input),
            (Message("输出根目录", "Output root"), self.output_root, self.choose_output_root),
        )):
            settings_grid.addWidget(label(name), row, 0)
            settings_grid.addWidget(edit, row, 1)
            button = text_widget(QPushButton, Message("浏览…", "Browse…"))
            if edit is self.executable:
                self.executable_button = button
                self.executable.textChanged.connect(self.update_executable_button)
                self.update_executable_button(self.executable.text())
            button.clicked.connect(action)
            settings_grid.addWidget(button, row, 2)
        settings_grid.setColumnStretch(1, 1)

        self.threads = QSpinBox()
        self.threads.setRange(0, max(1, os.cpu_count() or 1))
        thread_label = Message("线程数（0 使用 Multiwfn 设置）", "Threads (0 uses Multiwfn settings)")
        config_row = QHBoxLayout()
        config_row.addWidget(label(thread_label))
        config_row.addWidget(self.threads)
        config_row.addStretch(1)
        official = text_widget(QPushButton, Message("下载与引用", "Download and Citation"))
        official.clicked.connect(lambda: QDesktopServices.openUrl(QUrl(OFFICIAL_PAGE)))
        config_row.addWidget(official)

        self.console = QPlainTextEdit()
        self.console.setReadOnly(True)
        self.console.setMaximumBlockCount(5000)
        self.console.setLineWrapMode(QPlainTextEdit.LineWrapMode.NoWrap)
        self.command = QLineEdit()
        bind_text(self.command, "setPlaceholderText", Message(
            "输入 Multiwfn 菜单值或文件路径，回车发送。", "Enter a Multiwfn menu option or path and press Enter."))
        self.send_btn = text_widget(QPushButton, Message("发送", "Send"))
        self.send_btn.clicked.connect(self.send_command)
        self.command.returnPressed.connect(self.send_command)
        stdin_row = QHBoxLayout()
        stdin_row.addWidget(self.command, 1)
        stdin_row.addWidget(self.send_btn)
        self.menu_options = QListWidget()
        self.menu_options.setWordWrap(True)
        self.menu_options.setHorizontalScrollBarPolicy(Qt.ScrollBarPolicy.ScrollBarAlwaysOff)
        self.menu_search = QLineEdit()
        bind_text(self.menu_search, "setPlaceholderText", Message(
            "按编号或关键词筛选", "Filter by number or keyword"))
        self.menu_search.setClearButtonEnabled(True)
        self.menu_search.textChanged.connect(self.filter_menu)
        bind_text(self.menu_options, "setAccessibleName", Message("控制台菜单选项", "Console menu choices"))
        self.menu_options.itemClicked.connect(self.fill_option)
        current_menu_widget = QWidget()
        menu_layout = QVBoxLayout(current_menu_widget)
        menu_layout.setContentsMargins(6, 0, 0, 0)
        menu_layout.addWidget(label(Message("点击菜单项填入命令", "Click a menu choice to fill the command")))
        menu_layout.addWidget(self.menu_search)
        menu_layout.addWidget(self.menu_options)
        console_splitter = QSplitter(Qt.Orientation.Horizontal)
        console_splitter.addWidget(self.console)
        console_splitter.addWidget(current_menu_widget)
        console_splitter.setStretchFactor(0, 3)
        console_splitter.setStretchFactor(1, 1)
        console_splitter.setSizes([675, 360])
        console_page = QWidget()
        console_layout = QVBoxLayout(console_page)
        console_layout.addWidget(console_splitter, 1)
        console_layout.addLayout(stdin_row)

        self.files = QFileSystemModel(self)
        self.files.setReadOnly(True)
        self.files_view = QTreeView()
        self.files_view.setModel(self.files)
        self.files_view.setColumnWidth(0, 390)
        self.files_view.doubleClicked.connect(lambda index: self.open_selected())
        output_page = QWidget()
        output_layout = QVBoxLayout(output_page)
        output_layout.addWidget(self.files_view, 1)
        output_row = QHBoxLayout()
        browse = text_widget(QPushButton, Message("查看已有输出目录…", "Browse Existing Output Folder…"))
        browse.clicked.connect(self.choose_result_folder)
        self.open_btn = text_widget(QPushButton, Message("用 ChemView 打开", "Open in ChemView"))
        self.open_btn.clicked.connect(self.open_selected)
        folder = text_widget(QPushButton, Message("打开所在文件夹", "Open Folder"))
        folder.clicked.connect(self.open_folder)
        for button in (browse, self.open_btn, folder):
            output_row.addWidget(button)
        output_row.addStretch(1)
        output_layout.addLayout(output_row)
        self.tabs = QTabWidget()
        add_tab(self.tabs, console_page, Message("控制台", "Console"))
        add_tab(self.tabs, output_page, Message("输出文件", "Output Files"))
        self.result_folder = None
        self.open_btn.setEnabled(False)
        self.files_view.hide()

        self.live_btn = text_widget(QPushButton, Message("启动交互菜单", "Start Interactive Menu"))
        self.live_btn.setProperty("primary", True)
        self.live_btn.clicked.connect(lambda: self.start_run("interactive"))
        self.topology_btn = text_widget(QPushButton, Message("计算并查看 AIM", "Run and View AIM"))
        self.topology_btn.clicked.connect(lambda: self.start_run("topology"))
        topology_view = text_widget(QPushButton, Message("查看已有拓扑…", "View Existing Topology…"))
        topology_view.clicked.connect(self.open_topology)
        self.batch_btn = text_widget(QPushButton, Message("运行命令脚本…", "Run Command Script…"))
        self.batch_btn.clicked.connect(self.choose_script)
        self.native_btn = text_widget(QPushButton, Message("打开原生控制台", "Open Native Console"))
        self.native_btn.clicked.connect(lambda: self.start_run("native"))
        self.stop_btn = text_widget(QPushButton, Message("停止", "Stop"))
        self.stop_btn.clicked.connect(self.stop)
        self.status = label(Message("请选择已安装的 Multiwfn 程序和输入。", "Select an installed Multiwfn executable and an input."))
        self.status.setTextInteractionFlags(Qt.TextInteractionFlag.TextSelectableByMouse)
        run_row = QHBoxLayout()
        for button in (self.live_btn, self.topology_btn, topology_view, self.batch_btn, self.native_btn, self.stop_btn):
            run_row.addWidget(button)
        run_row.addStretch(1)
        from chemview_quick_ui import QuickAnalysis
        root = QVBoxLayout(self)
        root.setContentsMargins(12, 12, 12, 12)
        self.modes = QTabWidget()
        root.addWidget(self.modes)
        self.quick = QuickAnalysis(main, parent=self.modes)
        self.manual = QWidget()
        add_tab(self.modes, self.quick, Message("一键分析", "Quick Analysis"))
        add_tab(self.modes, self.manual, Message("手动分析", "Manual Analysis"))
        self.quick.busy_changed.connect(self.quick_running)
        self.quick.executable_changed.connect(self.executable.setText)
        self.executable.textChanged.connect(self.sync_executable)
        if self.executable.text():
            self.sync_executable(self.executable.text())
        else:
            self.executable.setText(self.quick.tools["mw"])
        self.modes.currentChanged.connect(self.mode_changed)
        layout = QVBoxLayout(self.manual)
        layout.setContentsMargins(14, 14, 14, 12)
        layout.setSpacing(10)
        layout.addLayout(settings_grid)
        layout.addLayout(config_row)
        layout.addLayout(run_row)
        layout.addWidget(self.tabs, 1)
        layout.addWidget(self.status)
        for button in self.manual.findChildren(QPushButton):
            button.setAutoDefault(False)
        self.set_running(False)

    def sync_executable(self, path):
        self.quick.tools["mw"] = path

    def quick_running(self, active):
        title = (Message("一键分析 · 运行中", "Quick Analysis · Running") if active
                 else Message("一键分析", "Quick Analysis"))
        bind_text(self.modes, "setTabText", title, 0)

    def mode_changed(self, index):
        if index == 1:
            files = self.quick.paths[self.quick.group]
            row = self.quick.list.currentRow()
            if not self.quick.roles and len(files) == 1 and row < 0:
                row = 0
            self.use_current_input(files[row] if 0 <= row < len(files) else self.main.path)
        elif self.quick.stack.currentIndex() == 1:
            QTimer.singleShot(0, self.quick.preview)

    def prepare(self, path, quick=None, manual=False):
        self.use_current_input(path)
        self.quick.follow_document(path, quick)
        if manual:
            self.modes.setCurrentWidget(self.manual)
        elif quick:
            self.modes.setCurrentWidget(self.quick)

    def saved_executable(self):
        self.settings.sync()
        saved = existing_executable(self.settings.value(EXECUTABLE_SETTING, "", type=str))
        if saved:
            return str(saved)
        on_path = existing_executable(shutil.which("Multiwfn") or shutil.which("Multiwfn_noGUI"))
        home = os.environ.get("Multiwfnpath")
        default_name = "Multiwfn.exe" if sys.platform == "win32" else "Multiwfn"
        candidate = on_path or existing_executable(Path(home) / default_name if home else None)
        return str(candidate) if candidate else ""

    def update_executable_button(self, path):
        caption = Message("更换…", "Change…") if path else Message("浏览…", "Browse…")
        bind_text(self.executable_button, "setText", caption)

    def use_current_input(self, path):
        if self.is_running() or self.input_file.text() not in ("", self.auto_input):
            return
        if path and Path(path).suffix.lower() in {
            ".fch", ".fchk", ".wfn", ".wfx", ".xyz", ".molden", ".mwfn", ".cub", ".cube",
        }:
            self.auto_input = str(path)
            self.input_file.setText(self.auto_input)

    def notify(self, message):
        bind_text(self.status, "setText", message)

    def choose_executable(self):
        patterns = "Multiwfn (*.exe)" if sys.platform == "win32" else "Multiwfn (*)"
        path, _ = QFileDialog.getOpenFileName(self, display(Message("选择 Multiwfn 程序", "Select Multiwfn Executable")),
                                              self.executable.text(), patterns, options=DIALOG_OPTIONS)
        if not path:
            return
        executable = existing_executable(path)
        if executable is None:
            self.notify(Message("请选择可用的 Multiwfn 程序。", "Select a valid Multiwfn executable."))
            return
        self.executable.setText(str(executable))
        self.settings.setValue(EXECUTABLE_SETTING, str(executable))
        self.settings.sync()
        if self.settings.status() == QSettings.Status.NoError:
            self.notify(Message("Multiwfn 路径已保存。", "Multiwfn path saved."))
        else:
            self.notify(Message("无法保存 Multiwfn 路径。", "Could not save the Multiwfn path."))

    def choose_input(self):
        path, _ = QFileDialog.getOpenFileName(self, display(Message("选择 Multiwfn 输入", "Select Multiwfn Input")),
                                              self.input_file.text(), display(WAVEFUNCTION_FILTER), options=DIALOG_OPTIONS)
        if path:
            self.auto_input = ""
            self.input_file.setText(path)

    def choose_output_root(self):
        path = QFileDialog.getExistingDirectory(self, display(Message("选择输出根目录", "Select Output Root")),
                                                self.output_root.text(), options=DIALOG_OPTIONS)
        if path:
            self.output_root.setText(path)
            self.settings.setValue("multiwfn/output_root", path)

    def choose_result_folder(self):
        path = QFileDialog.getExistingDirectory(self, display(Message("查看已有输出目录", "Browse Existing Output Folder")),
                                                self.output_root.text(), options=DIALOG_OPTIONS)
        if path:
            self.show_files(Path(path))

    def choose_script(self):
        path, _ = QFileDialog.getOpenFileName(
            self, display(Message("选择 Multiwfn 命令脚本", "Select Multiwfn Command Script")),
            "", display(Message("命令文本 (*.txt *.in);;所有文件 (*.*)", "Command text (*.txt *.in);;All files (*.*)")),
            options=DIALOG_OPTIONS)
        if path:
            self.start_run("batch", Path(path))

    def start_run(self, mode, script=None):
        if self.is_running():
            return
        exe = existing_executable(self.executable.text())
        source = Path(self.input_file.text()).expanduser()
        if exe is None:
            self.notify(Message("请选择可用的 Multiwfn 程序。", "Select a valid Multiwfn executable."))
            return
        if not source.is_file():
            self.notify(Message("请选择存在的输入文件。", "Select an existing input file."))
            return
        exe, source = exe.resolve(), source.resolve()
        if mode == "topology" and source.suffix.lower() not in (".fch", ".fchk", ".wfn", ".wfx", ".molden"):
            self.notify(Message("AIM 快捷计算需要 FCHK、WFN、WFX 或 Molden 波函数。",
                                "Quick AIM requires an FCHK, WFN, WFX or Molden wavefunction."))
            return
        args = [str(source)]
        if self.threads.value():
            args.extend(("-nt", str(self.threads.value())))
        env = multiwfn_environment(exe)
        self.console.clear()
        self.menu_search.clear()
        self.console_tail = ""
        self.listed_menu = []
        self.menu_options.clear()
        self.stop_requested = False
        try:
            root = Path(self.output_root.text()).expanduser().resolve()
            root.mkdir(parents=True, exist_ok=True)
            self.run_dir = Path(tempfile.mkdtemp(prefix="multiwfn-", dir=root))
            self.run_input, self.run_mode = source, mode
            self.show_files(self.run_dir)
            self.tabs.setCurrentIndex(0)
            self.write_session(mode, exe, source, args, env)
            if mode == "native":
                with external_dll_search():
                    self.native = subprocess.Popen([str(exe), *args], cwd=self.run_dir, env=env,
                                                   creationflags=subprocess.CREATE_NEW_CONSOLE)
                self.set_running(True)
                self.poll_native.start()
                self.notify(Message("Multiwfn 原生控制台已启动。", "The native Multiwfn console is running."))
                return
            if mode == "topology":
                commands = self.run_dir / "commands.txt"
                commands.write_text(TOPOLOGY_COMMANDS, encoding="ascii")
                self.process.setStandardInputFile(str(commands))
            elif script is not None:
                commands = self.run_dir / "commands.txt"
                shutil.copyfile(script, commands)
                self.process.setStandardInputFile(str(commands))
            else:
                self.process.setStandardInputFile("")
                self.commands = (self.run_dir / "commands.txt").open("wb")
            self.transcript = (self.run_dir / "multiwfn.log").open("wb")
            self.decoder = codecs.getincrementaldecoder(locale.getpreferredencoding(False))(errors="replace")
            process_env = QProcessEnvironment()
            for key, value in env.items():
                process_env.insert(key, value)
            self.process.setProcessEnvironment(process_env)
            self.process.setWorkingDirectory(str(self.run_dir))
            self.process.setProgram(str(exe))
            self.process.setArguments(args)
            self.set_running(True, interactive=False)
            with external_dll_search():
                self.process.start()
        except OSError as exc:
            self.close_streams()
            self.set_running(False)
            self.notify(str(exc))

    def write_session(self, mode, exe, source, args, env):
        descriptor = {
            "mode": mode, "program": str(exe), "input": str(source), "arguments": args,
            "output_directory": str(self.run_dir), "Multiwfnpath": env["Multiwfnpath"],
        }
        (self.run_dir / "session.json").write_text(
            json.dumps(descriptor, ensure_ascii=False, indent=2) + "\n", encoding="utf-8")

    def process_started(self):
        self.set_running(True, interactive=self.commands is not None)
        self.notify(Message("Multiwfn 正在运行。", "Multiwfn is running."))

    def is_running(self):
        return self.native is not None or self.process.state() != QProcess.ProcessState.NotRunning

    def set_running(self, active, *, interactive=False):
        title = (Message("手动分析 · 运行中", "Manual Analysis · Running") if active
                 else Message("手动分析", "Manual Analysis"))
        bind_text(self.modes, "setTabText", title, 1)
        for widget in (self.live_btn, self.topology_btn, self.batch_btn, self.threads):
            widget.setEnabled(not active)
        self.native_btn.setEnabled(not active and sys.platform == "win32")
        self.stop_btn.setEnabled(active)
        self.send_btn.setEnabled(interactive)
        self.command.setEnabled(interactive)

    def append_output(self, text):
        cursor = self.console.textCursor()
        cursor.movePosition(QTextCursor.MoveOperation.End)
        cursor.insertText(text.replace("\r\n", "\n").replace("\r", "\n"))
        self.console.setTextCursor(cursor)
        self.console.ensureCursorVisible()

    def read_output(self):
        raw = bytes(self.process.readAllStandardOutput())
        if raw and self.transcript is not None:
            try:
                self.transcript.write(raw)
                self.transcript.flush()
            except OSError as exc:
                self.notify(str(exc))
            text = self.decoder.decode(raw)
            self.append_output(text)
            if self.commands is not None:
                self.console_tail = (self.console_tail + text)[-18000:]
                options = current_menu(self.console_tail)
                if options != self.listed_menu:
                    self.listed_menu = options
                    self.menu_search.clear()
                    self.menu_options.clear()
                    for option, description in options:
                        item = QListWidgetItem(f"{option}  {description}")
                        item.setData(Qt.ItemDataRole.UserRole, option)
                        item.setToolTip(description)
                        self.menu_options.addItem(item)

    def filter_menu(self, text):
        query = text.strip().casefold()
        numeric = re.fullmatch(r"-?\d+", query)
        for row in range(self.menu_options.count()):
            item = self.menu_options.item(row)
            option = item.data(Qt.ItemDataRole.UserRole)
            item.setHidden(option != query if numeric else query not in item.text().casefold())

    def fill_option(self, item):
        if self.command.isEnabled():
            self.command.setText(item.data(Qt.ItemDataRole.UserRole))
            self.command.setFocus()

    def send_command(self):
        if not self.command.isEnabled() or self.commands is None:
            return
        text = self.command.text()
        try:
            command = (text + "\n").encode(locale.getpreferredencoding(False))
        except UnicodeEncodeError:
            self.notify(Message("当前终端编码无法表示这条命令，请尝试原生控制台。",
                                "The current console encoding cannot represent this command. Try the native console."))
            return
        if self.process.write(command) != len(command):
            self.notify(Message("无法向当前进程发送命令。", "Could not send a command to the current process."))
            return
        try:
            self.commands.write(command)
            self.commands.flush()
        except OSError as exc:
            self.notify(str(exc))
        self.append_output(f"\n› {text}\n")
        self.command.clear()

    def close_streams(self):
        for attribute in ("commands", "transcript"):
            stream = getattr(self, attribute)
            if stream is not None:
                stream.close()
                setattr(self, attribute, None)

    def process_finished(self, code, status):
        self.read_output()
        if self.decoder is not None:
            self.append_output(self.decoder.decode(b"", final=True))
            self.decoder = None
        self.close_streams()
        self.finish(code, status == QProcess.ExitStatus.CrashExit)

    def process_error(self, error):
        if error == QProcess.ProcessError.FailedToStart:
            self.close_streams()
            self.decoder = None
            self.set_running(False)
            self.notify(Message("Multiwfn 启动失败 · %s", "Multiwfn could not start · %s") % self.process.errorString())

    def native_status(self):
        code = self.native.poll()
        if code is not None:
            self.native = None
            self.poll_native.stop()
            self.finish(code, False)

    def finish(self, code, crashed):
        self.set_running(False)
        if self.stop_requested:
            message = Message("运行已停止。", "The run was stopped.")
        elif code or crashed:
            message = Message("Multiwfn 结束 · 退出码 %d，请查看输出。", "Multiwfn exited with code %d. Check the output.") % code
        else:
            message = Message("Multiwfn 已结束，可在「输出文件」查看结果。", "Multiwfn finished. Results are available under Output Files.")
        self.notify(message)
        if self.run_mode == "topology" and not (code or crashed or self.stop_requested):
            self.main.results.show_aim(path=self.run_dir, geometry=self.run_input, quick=True)

    def stop(self):
        self.stop_requested = True
        if self.native is not None:
            try:
                self.native.terminate()
            except OSError as exc:
                self.notify(str(exc))
        elif self.process.state() != QProcess.ProcessState.NotRunning:
            self.process.kill()

    def allow_app_close(self):
        if not self.is_running() and not self.quick.busy:
            return True
        answer = QMessageBox.question(
            self.main, display(Message("工作台正在分析", "Analysis in progress")),
            display(Message("停止工作台中正在运行的分析并关闭 ChemView？", "Stop all running workbench analyses and close ChemView?")),
            QMessageBox.StandardButton.Yes | QMessageBox.StandardButton.Cancel,
            QMessageBox.StandardButton.Cancel)
        if answer == QMessageBox.StandardButton.Yes:
            if self.quick.busy:
                self.quick.stop()
            if self.is_running():
                self.stop()
            if self.process.state() != QProcess.ProcessState.NotRunning:
                self.process.waitForFinished(1500)
            if self.quick.busy and not self.quick.job.waitForFinished(1500):
                self.modes.setCurrentWidget(self.quick)
                self.show()
                self.raise_()
                self.quick.status.setText(display(Message("正在停止分析，请在停止后关闭软件。",
                                                          "Stopping analysis. Close ChemView when it finishes.")))
                return False
            return self.process.state() == QProcess.ProcessState.NotRunning
        return False

    def show_files(self, directory):
        self.result_folder = directory
        root = self.files.setRootPath(str(directory))
        self.files_view.setRootIndex(root)
        self.files_view.show()
        self.open_btn.setEnabled(True)

    def open_folder(self):
        if self.result_folder is not None:
            QDesktopServices.openUrl(QUrl.fromLocalFile(str(self.result_folder)))

    def open_selected(self):
        index = self.files_view.currentIndex()
        if index.isValid():
            path = Path(self.files.filePath(index))
            if path.is_file():
                if topology_file(path):
                    source = self.run_input if path.parent == self.run_dir else None
                    self.main.results.show_aim(path=path, geometry=source)
                else:
                    self.main.results.open_multiwfn_output(path)

    def open_topology(self):
        title = Message("打开已有拓扑", "Open Existing Topology")
        path, _ = QFileDialog.getOpenFileName(self, display(title), str(self.result_folder or ""),
                                               "Multiwfn topology (*.txt *.out *.log)", options=DIALOG_OPTIONS)
        if path:
            source = self.run_input if Path(path).parent == self.run_dir else None
            self.main.results.show_aim(path=Path(path), geometry=source)

