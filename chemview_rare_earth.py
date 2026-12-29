"""Embedded Rare Earth database window for ChemView.

The web pages are shipped beside the application.  Qt WebEngine is imported
lazily so ChemView still starts on a runtime without that optional module.
"""
from pathlib import Path
import json

from PySide6.QtCore import QStandardPaths, Qt, QUrl
from PySide6.QtGui import QDesktopServices
from PySide6.QtWidgets import (
    QDialog, QFileDialog, QHBoxLayout, QMessageBox, QStackedWidget,
)

from chemview_i18n import Message, bind_text, display
from chemview_database_ui import navigation, install_web_style


PAGE_FRAGMENTS = {
    "home": "match",
    "match": "match",
    "pnp": "pnp",
    "library": "library",
    "learn": "learn",
    "xyz": "xyz",
    "refs": "refs",
    "v5": "v5",
}

def _reset_web_session(storage):
    """Discard navigation state restored by the named persistent profile.

    Qt WebEngine replays the previous session's link-click chain when a profile
    with persistent storage is opened again. That can bounce the window back to
    a previously visited section right after opening 稀土配体库. Only history
    and session state are removed; Local Storage (我的清单) is untouched.
    """
    try:
        storage.mkdir(parents=True, exist_ok=True)
        for name in ("History", "History-journal", "Visited Links"):
            try:
                (storage / name).unlink(missing_ok=True)
            except OSError:
                pass
        session = storage / "Session Storage"
        if session.is_dir():
            for item in session.iterdir():
                try:
                    if item.is_file():
                        item.unlink()
                except OSError:
                    pass
            try:
                session.rmdir()
            except OSError:
                pass
    except OSError:
        pass


class RareEarthDialog(QDialog):
    """Host the offline metal-substitution, active-learning and ligand pages."""

    @staticmethod
    def has_web_library():
        # The research library is optional and is not included in public downloads.
        if not Path(__file__).with_name("rare_earth").joinpath("index.html").is_file():
            return False
        try:
            from PySide6 import QtWebEngineCore, QtWebEngineWidgets
        except ImportError:
            return False
        return True

    def __init__(self, parent=None, open_structure=None, catalog_factory=None):
        super().__init__(parent)
        bind_text(self, "setWindowTitle", Message("稀土数据库", "Rare Earth Database"))
        self._catalog_factory = catalog_factory
        self.catalog = None
        self.setWindowFlags(self.windowFlags() | Qt.WindowMinimizeButtonHint | Qt.WindowMaximizeButtonHint)
        self.setObjectName("rareEarth")
        self.setStyleSheet(Path(__file__).with_name("chemview_database.qss").read_text(encoding="utf8"))
        space = self.screen().availableGeometry()
        self.resize(min(1500, int(space.width()*.95)), min(960, int(space.height()*.91)))
        self._open_structure = open_structure
        self._downloads = set()
        self._resource_root = Path(__file__).with_name("rare_earth")
        self.view = None
        if not self.has_web_library():
            # The public build opens the bundled native catalog directly.
            self.catalog = catalog_factory(self) if catalog_factory else None
            if self.catalog is None:
                raise OSError(display(Message("配体库不可用。", "Ligand library unavailable.")))
            layout = QHBoxLayout(self)
            layout.setContentsMargins(0, 0, 0, 0)
            layout.addWidget(self.catalog)
            return

        try:
            from PySide6.QtWebEngineCore import QWebEnginePage, QWebEngineProfile, QWebEngineSettings
            from PySide6.QtWebEngineWidgets import QWebEngineView
        except ImportError as exc:
            raise OSError(Message("当前运行库缺少 Qt WebEngine，无法打开稀土数据库。",
                                  "Qt WebEngine is unavailable in this runtime.")) from exc

        class DatabasePage(QWebEnginePage):
            def acceptNavigationRequest(self, url, navigation_type, is_main_frame):
                if url.scheme() in ("http", "https"):
                    QDesktopServices.openUrl(url)
                    return False
                return True

        class DatabaseView(QWebEngineView):
            def createWindow(self, window_type):
                # Target="_blank" links inside the offline database stay in ChemView.
                return self

        data_root = Path(QStandardPaths.writableLocation(QStandardPaths.StandardLocation.AppLocalDataLocation))
        profile_root = data_root / "RareEarthWebProfile"
        profile_root.mkdir(parents=True, exist_ok=True)
        _reset_web_session(profile_root / "storage")
        self.profile = QWebEngineProfile("ChemViewRareEarth", self)
        self.profile.setPersistentStoragePath(str(profile_root / "storage"))
        self.profile.setCachePath(str(profile_root / "cache"))
        self.profile.downloadRequested.connect(self._download_requested)
        settings = self.profile.settings()
        settings.setAttribute(QWebEngineSettings.WebAttribute.JavascriptEnabled, True)
        settings.setAttribute(QWebEngineSettings.WebAttribute.LocalContentCanAccessFileUrls, True)

        self.view = DatabaseView(self)
        self.view.setPage(DatabasePage(self.profile, self.view))
        # A named persistent profile restores its last navigation chain at start-up
        # and replays those link clicks. Without this the freshly requested page can
        # bounce back to the previously visited section (e.g. 主动学习 right after
        # opening 稀土配体库). Local Storage (我的清单) is not affected.
        self.view.page().history().clear()
        self.view.loadFinished.connect(self._load_finished)

        install_web_style(self.view.page())
        self.pages = QStackedWidget()
        self.pages.addWidget(self.view)
        self.rail = navigation(self)
        self.view.urlChanged.connect(self.sync_page)
        layout = QHBoxLayout(self)
        layout.setContentsMargins(0,0,0,0)
        layout.setSpacing(0)
        layout.addWidget(self.rail)
        layout.addWidget(self.pages,1)
        self._compact = None
        self._fit_navigation()
        self.view.setFocus()

    def resizeEvent(self, event):
        super().resizeEvent(event)
        if hasattr(self, "_compact"):
            self._fit_navigation()

    def _fit_navigation(self):
        compact = self.width() < 1210
        if compact == self._compact:
            return
        self._compact = compact
        self.rail.setFixedWidth(74 if compact else 216)
        for caption in self.nav_captions:
            caption.setVisible(not compact)
        for button in [*self.nav_buttons.values(), self.import_xyz]:
            button.setToolButtonStyle(Qt.ToolButtonIconOnly if compact else Qt.ToolButtonTextBesideIcon)
            button.setProperty("compactRail", compact)
            button.style().unpolish(button)
            button.style().polish(button)
        self.rail.updateGeometry()

    def _highlight(self, key):
        for name, button in self.nav_buttons.items():
            button.setChecked(name == key)
        self.import_xyz.setVisible(key in ("pnp", "v5", "xyz"))

    def sync_page(self, url):
        if self.pages.currentIndex() == 0:
            self._highlight(url.fragment() or "match")

    def navigate(self, section):
        if self.view is None:
            return
        if section == "catalog" and self._catalog_factory:
            if self.catalog is None:
                self.catalog = self._catalog_factory(self.pages)
                if self.catalog is None:
                    self.sync_page(self.view.url())
                    return
                self.pages.addWidget(self.catalog)
            self.pages.setCurrentWidget(self.catalog)
            self._highlight(section)
            return
        self.pages.setCurrentWidget(self.view)
        url = QUrl.fromLocalFile(str(self._resource_root / "index.html"))
        url.setFragment(PAGE_FRAGMENTS.get(section, "match"))
        self.sync_page(url)
        if self.view.url() != url:
            self.view.setUrl(url)

    def allow_app_close(self):
        if self.catalog is None or self.catalog.import_worker is None:
            return True
        self.show()
        self.raise_()
        QMessageBox.information(self, self.windowTitle(), display(Message(
            "配体正在导入，完成后即可关闭 ChemView。", "Wait for the ligand import to finish before closing ChemView.")))
        return False

    def _load_finished(self, ok):
        if not ok:
            QMessageBox.warning(self, display(Message("稀土数据库", "Rare Earth Database")),
                                display(Message("页面载入失败。", "Failed to load the page.")))

    def _download_requested(self, item):
        suggested = item.suggestedFileName() or "download"
        path, _ = QFileDialog.getSaveFileName(self, display(Message("保存文件", "Save File")), suggested)
        if not path:
            item.cancel()
            return
        destination = Path(path)
        item.setDownloadDirectory(str(destination.parent))
        item.setDownloadFileName(destination.name)
        self._downloads.add(item)
        item.finished.connect(lambda item=item: self._downloads.discard(item))
        item.accept()

    def open_current_xyz(self):
        script = r"""
        (function(){
          try {
            const v5 = document.getElementById('v5');
            if (v5 && !v5.hidden) {
              const frame = document.getElementById('v5frame');
              if (frame && frame.contentWindow && typeof frame.contentWindow.__cvGetCurrentXYZ === 'function') {
                const result = frame.contentWindow.__cvGetCurrentXYZ();
                if (result && result.text) {
                  return JSON.stringify({name: String(result.name), text: String(result.text)});
                }
              }
              return null;
            }
            if (location.hash === '#xyz' && typeof job !== 'undefined' && job && job.text) {
              return JSON.stringify({name: job.name, text: job.text});
            }
            if (location.hash === '#pnp' && typeof activeM !== 'undefined' && activeM && typeof byID === 'function') {
              const model = byID(activeM);
              if (model && model.xyz) return JSON.stringify({name: activeM + '.xyz', text: model.xyz});
            }
          } catch (e) {}
          return null;
        })()
        """
        self.view.page().runJavaScript(script, self._xyz_ready)

    def _xyz_ready(self, result):
        if isinstance(result, str) and result:
            try:
                result = json.loads(result)
            except (TypeError, ValueError):
                result = None
        if not isinstance(result, dict) or not result.get("text"):
            QMessageBox.information(self, display(Message("稀土数据库", "Rare Earth Database")),
                                    display(Message("当前页没有可直接导入的 XYZ。",
                                                    "No XYZ is available on the current page.")))
            return
        if self._open_structure is None:
            return
        try:
            self._open_structure(str(result["text"]), str(result["name"]))
        except Exception as exc:
            QMessageBox.warning(self, display(Message("导入结构失败", "Structure Import Failed")), str(exc))
