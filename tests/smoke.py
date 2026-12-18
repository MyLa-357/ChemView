"""Check repository resources and the workbench without using a desktop session."""
import os
from pathlib import Path
import sqlite3
import sys
import tempfile

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
os.environ["QT_QPA_PLATFORM"] = "offscreen"

from PySide6.QtCore import QSettings
from PySide6.QtWidgets import QApplication
import chemview_app as cv


def main():
    assert (ROOT / "output/manual/ChemView_使用说明书.html").is_file()
    db_uri = (ROOT / "chemview_ligands.sqlite3").as_uri() + "?mode=ro"
    db = sqlite3.connect(db_uri, uri=True)
    try:
        assert db.execute("PRAGMA integrity_check").fetchone() == ("ok",)
        assert db.execute("SELECT count(*) FROM ligands").fetchone() == (2086,)
    finally:
        db.close()

    app = QApplication([])
    with tempfile.TemporaryDirectory() as folder:
        settings_file = str(Path(folder) / "test.ini")
        cv.QSettings = lambda *_: QSettings(settings_file, QSettings.Format.IniFormat)
        cv.ce.load_bundled_chinese_font()
        cv.set_language(app, "zh")
        cv.apply_theme(app)
        window = cv.MainWindow()
        window.restore_font()
        window.show()
        app.processEvents()
        assert not window.results_card.isVisible()
        window.open_water_example()
        app.processEvents()
        assert window.results_card.isVisible()
        assert len(window.view.current()["atoms"]) == 3
        assert window.panel.coord_table.rowCount() == 3
        window.show_results_action.trigger()
        app.processEvents()
        assert not window.results_card.isVisible()
        window.toggle_language()
        app.processEvents()
        assert window.show_results_action.text() == "Show Calculation Results"
        window.close_document(0)
        app.processEvents()
        assert not window.document_tabs.count()
        assert not window.results_card.isVisible()
        window.hide()
    print("PASS: manual, library, water example, results, language, home")


if __name__ == "__main__":
    main()
