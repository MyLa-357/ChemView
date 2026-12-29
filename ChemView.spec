# -*- mode: python ; coding: utf-8 -*-

from importlib.metadata import distribution
from pathlib import Path
import re
import sys

from PySide6.QtCore import QLibraryInfo, qVersion

project = Path(SPECPATH)
qt_version = "6.12.0"
if qVersion() != qt_version:
    raise SystemExit("Use the pinned official PySide6 Essentials and Shiboken wheels.")
for package in ("PySide6-Essentials", "shiboken6"):
    wheel = distribution(package)
    if wheel.version != qt_version or "LGPL-3.0" not in (
        wheel.metadata.get("License-Expression") or wheel.metadata.get("License") or ""
    ):
        raise SystemExit(f"Expected the open-source {package} {qt_version} wheel.")

qt_translations = Path(QLibraryInfo.path(QLibraryInfo.LibraryPath.TranslationsPath))
python_dlls = Path(sys.base_prefix) / "DLLs"
openssl = [(str(python_dlls / name), ".") for name in ("libcrypto-3-x64.dll", "libssl-3-x64.dll")]
pdf_package = distribution("pypdf")
gemmi_package = distribution("gemmi")
if gemmi_package.version != "0.7.5":
    raise SystemExit("Install gemmi==0.7.5 for crystal support.")
gemmi_license = next(str(gemmi_package.locate_file(f)) for f in gemmi_package.files
                     if str(f).endswith("licenses/LICENSE.txt"))
pdf_licenses = [(str(pdf_package.locate_file(file)), str(Path(file).parent))
                for file in pdf_package.files if Path(file).name == "LICENSE"]
a = Analysis(
    [str(project / "chemview_app.py")],
    pathex=[],
    binaries=openssl,
    datas=[(gemmi_license, "gemmi"), (str(project / "Crystal-Notices.txt"), ".")] + [(str(project / name), ".")
           for name in ("periodic-table-pubchem.json", "chemview_en.json", "chemview_1024.png",
                        "chemview_theme.qss", "chemview_ligands.sqlite3", "SourceHanSerifCN-Regular.otf",
                        "SourceHanSerif-OFL.txt", "QuickAnalysis.html", "chemview_chevron.svg",
                        "chemview_close.svg", "chemview_database.css", "chemview_database.qss")]
          + [(str(project / "output" / "manual" / "ChemView_使用说明书.html"), ".")]
          + [(str(qt_translations / "qtbase_zh_CN.qm"), ".")] + pdf_licenses,
    hiddenimports=["PySide6.QtSvg", "PySide6.QtOpenGL", "PySide6.QtOpenGLWidgets",
                   "PIL.TiffImagePlugin", "PIL.GifImagePlugin"],
    hookspath=[],
    hooksconfig={},
    runtime_hooks=[],
    excludes=[
        "PySide6.QtWebEngineWidgets", "PySide6.QtWebEngineCore", "PySide6.QtQuick",
        "PySide6.QtQml", "PySide6.QtCharts", "PySide6.QtDataVisualization",
        "psutil", "yaml", "cryptography", "Crypto", "Cryptodome", "fontTools",
    ],
    noarchive=False,
    optimize=0,
)

# PyInstaller's Qt hook can collect unrelated platform and image plugins.
# Keep only Qt Base runtime files used by this QWidget application.
qt_libraries = {"qt6core.dll", "qt6gui.dll", "qt6network.dll", "qt6widgets.dll", "qt6svg.dll", "qt6opengl.dll", "qt6openglwidgets.dll"}
qt_bindings = {"qtcore.pyd", "qtgui.pyd", "qtnetwork.pyd", "qtwidgets.pyd", "qtsvg.pyd", "qtopengl.pyd", "qtopenglwidgets.pyd", "pyside6.abi3.dll"}
qt_platforms = {"qwindows.dll", "qoffscreen.dll"}
qt_tls = {"qschannelbackend.dll"}
qt_images = {"qjpeg.dll", "qwebp.dll", "qsvg.dll"}
runtime_pattern = r"(?:msvcp|vcruntime)140(?:_[12])?\.dll"


def keep_binary(entry):
    destination = Path(entry[0])
    parts = tuple(part.lower() for part in destination.parts)
    name = parts[-1]
    if re.fullmatch(r"icu(?:uc|dt\d+)\.dll", name):
        # Qt uses the Windows ICU API. Avoid DLLs from unrelated programs on PATH.
        return False
    if name.startswith("qt6"):
        return name in qt_libraries
    if re.fullmatch(runtime_pattern, name):
        # Use the official Visual C++ Redistributable installed on the target PC.
        return False
    if name == "ucrtbase.dll" or name.startswith(("api-ms-win-core-", "api-ms-win-crt-")):
        # Windows 10/11 provide the Universal CRT and Windows API sets.
        return False
    if parts[0] == "pyside6":
        return name in qt_bindings | qt_platforms | qt_tls | qt_images
    if parts[0] == "shiboken6":
        return name in {"shiboken.pyd", "shiboken6.abi3.dll"}
    return True


def runtime_layout(entries):
    # A --target build can place Qt DLLs at the root and collect NumPy's
    # BLAS runtime twice. Use the same package layout as a venv build.
    from hashlib import sha256
    selected = {}
    for dest, src, kind in entries:
        path = Path(dest)
        name = path.name.lower()
        if len(path.parts) == 1 and name.endswith(".dll"):
            if name in qt_libraries or name == "pyside6.abi3.dll":
                path = Path("PySide6") / path
            elif name == "shiboken6.abi3.dll":
                path = Path("shiboken6") / path
            elif Path(src).parent.name.lower() == "numpy.libs":
                path = Path("numpy.libs") / path
        if path in selected:
            previous = selected[path][1]
            if sha256(Path(previous).read_bytes()).digest() != sha256(Path(src).read_bytes()).digest():
                raise SystemExit(f"Conflicting runtime libraries: {path}")
            continue
        selected[path] = (str(path), src, kind)
    return list(selected.values())


a.binaries = runtime_layout(entry for entry in a.binaries if keep_binary(entry))
a.datas = [entry for entry in a.datas if Path(entry[0]).parts[0].lower() != "pyside6"]

# Store the Qt Python modules beside their compiled extensions so that the
# recipient can replace the complete binding, including its Python files.
application_modules = []
for module_name, source, type_code in a.pure:
    if module_name.split(".")[0] in {"PySide6", "shiboken6"}:
        module_path = Path(*module_name.split("."))
        destination = (module_path / "__init__.py" if Path(source).name == "__init__.py"
                       else module_path.with_suffix(".py"))
        a.datas.append((str(destination), source, "DATA"))
    else:
        application_modules.append((module_name, source, type_code))

pyz = PYZ(application_modules)
exe = EXE(
    pyz,
    a.scripts,
    [],
    exclude_binaries=True,
    name="ChemView",
    icon=str(project / "ChemView.ico"),
    debug=False,
    strip=False,
    upx=False,
    console=False,
    disable_windowed_traceback=False,
)
coll = COLLECT(
    exe,
    a.binaries,
    a.datas,
    strip=False,
    upx=False,
    name="ChemView",
)
