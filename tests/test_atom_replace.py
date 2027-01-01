"""Offline tests of the workbench action, XYZ round trips and unit-cell boundaries."""
from copy import deepcopy
import os
from pathlib import Path
import sys
import unittest
from unittest.mock import patch

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
os.environ.setdefault("QT_QPA_PLATFORM", "offscreen")

import chemview_app as cv
import chemview_atom_replace as ar
from PySide6.QtCore import QTimer, Qt, QPoint
from PySide6.QtTest import QTest
from PySide6.QtWidgets import QApplication, QMessageBox


def sample(name):
    path = ROOT / "model" / name
    text = path.read_text(encoding="utf8", errors="replace")
    return cv.parse_content(text, path.name), text


class AtomTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.app = QApplication.instance() or QApplication([])
        cv.apply_theme(cls.app, cv.ThemePreferences())

    def setUp(self):
        self.window = cv.MainWindow()
        self.window.setAttribute(Qt.WA_DontShowOnScreen)
        self.window.show()
        self.app.processEvents()

    def tearDown(self):
        self.window.hide()
        self.window.deleteLater()
        self.app.processEvents()

    def test_ranges_and_bad_entries(self):
        self.assertEqual(ar.read_ids("4,2-4， 1  6", 6), [0, 1, 2, 3, 5])
        self.assertEqual(ar.compact_ids([5, 1, 0, 2, 3, 1]), "1-4,6")
        for text in ["0", "5-3", "-1", "12", "2.4", "1-999999999", "1,"]:
            with self.subTest(text=text), self.assertRaises(ValueError):
                ar.read_ids(text, 10)
        atoms = sample("Fe(CN)6_3-.gjf")[0]["frames"][0]["atoms"]
        for ids, z in [([], 27), ([-1], 27), ([13], 27), ([0], 26), ([0], 0), ([1], 119)]:
            with self.assertRaises(ValueError):
                ar.substitute(atoms, ids, z)
        for z in range(1, 119):
            idx = 0 if z != 26 else 1
            new, changed = ar.substitute(atoms, [idx], z)
            data, text = ar.document(atoms, ar.geometry(new, None, []), changed, "test", 1)
            self.assertIn(cv.Z_SYMBOL[z], data["stoich"])
            self.assertEqual(cv.parse_content(text, data["name"])["frames"][0]["atoms"], new)

    def test_pick_compare_and_clear(self):
        w = self.window
        self.assertFalse(w.replace_atoms_action.isEnabled())
        w.open_water_example()
        d = ar.AtomDialog(w)
        d.setAttribute(Qt.WA_DontShowOnScreen)
        d.show()
        self.app.processEvents()
        d.preview.grab()
        self.assertFalse(d.confirm.isEnabled())
        for i in (1, 2):
            x, y = d.preview._pts[i][:2]
            QTest.mouseClick(d.preview, Qt.LeftButton, Qt.ControlModifier, QPoint(round(x), round(y)))
        self.assertEqual(d.ids.text(), "2-3")
        for query in ("F", "氟", "flUorine", "9"):
            d.search.setText(query)
            self.assertEqual(d.target, 9)
        self.assertEqual(d.summary.text(), "H2O  →  F2O")
        self.assertEqual(d.preview.current()["atoms"][1][0], 9)
        d.compare.click()
        self.assertEqual(d.preview.current()["atoms"][1][0], 1)
        d.compare.click()
        d.search.setText("Qqq")
        self.assertFalse(d.confirm.isEnabled())
        d.search.clear()
        d.tiles[1].click()
        self.assertFalse(d.confirm.isEnabled())
        d.ids.setText("1,3")
        self.assertEqual(d.output[1], [0])
        self.assertFalse(d.same.isEnabled())
        d.ids.setText("4")
        self.assertFalse(d.confirm.isEnabled())
        d.clear.click()
        self.assertFalse(d.confirm.isEnabled())
        d.reject()
        self.assertEqual(w.view.selected, [])
        self.assertEqual(w.document_tabs.count(), 1)

    def test_single_and_repeated_elements(self):
        w = self.window
        w.open_document(*sample("Fe(CN)6_3-.gjf"))
        w.view.bond_overrides[0] = {(0, 1): 0, (1, 2): 2}
        w.results.select_atoms([1])
        d = ar.AtomDialog(w)
        d.same.click()
        self.assertEqual(d.selected, list(range(1, 7)))
        d.tiles[14].click()
        self.assertTrue(d.confirm.isEnabled())
        self.assertEqual(d.output[1], list(range(1, 7)))
        self.assertIn([1, 2, 2], d.output[0]["bond_orders"])
        self.assertNotIn([0, 1], d.output[0]["bonds"])
        d.keep.click()
        self.assertEqual(d.output[0]["bonds"], cv.make_bonds(d.output[0]["atoms"]))
        d.commit()
        data, text = d.result_data
        self.assertNotIn("genecp", text.lower())
        self.assertEqual(data["stoich"], "FeN6Si6")
        self.assertIsNone(data["charge"])
        self.assertIsNone(data["mult"])
        self.assertEqual(w.data["charge"], -3)
        self.assertEqual(w.data["mult"], 2)

    def test_current_step_new_tab_cancel_and_source_change(self):
        w = self.window
        w.open_document(*sample("spectra/NH3BF3_freq.out"))
        w.jump_frame(1)
        w.results.select_atoms([0])
        original = w.document
        source = deepcopy(w.view.current())
        z = 39 if source["atoms"][0][0] != 39 else 21
        other = ar.AtomDialog(w)
        other.choose(z)
        w.jump_frame(2)
        other.commit()
        self.assertFalse(other.result())
        other.reject()
        w.jump_frame(1)
        w.results.select_atoms([0])
        with patch.object(QMessageBox, "warning") as warn:
            QTimer.singleShot(0, lambda: QApplication.activeModalWidget().reject())
            w.replace_atoms_action.trigger()
            self.assertIs(w.document, original)
            self.assertEqual(w.view.selected, [0])
            def apply():
                dialog = QApplication.activeModalWidget()
                dialog.tiles[z].click()
                dialog.confirm.click()
                if dialog.isVisible():
                    dialog.reject()
            QTimer.singleShot(0, apply)
            w.replace_atoms_btn.click()
            warn.assert_not_called()
        self.assertEqual(w.document_tabs.count(), 2)
        self.assertIsNone(w.path)
        self.assertTrue(w.editor.is_plain_modified())
        self.assertEqual(w.editor.toPlainText(), w.frame_xyz_text())
        self.assertIn("Step 2 ", w.editor.toPlainText())
        self.assertEqual(w.view.current()["atoms"][0], [z, *source["atoms"][0][1:]])
        self.assertEqual(w.view.current()["atoms"][1:], source["atoms"][1:])
        self.assertEqual(len(w.view.frames), 1)
        self.assertIsNone(w.view.current()["energy"])
        for field in ("charge", "mult", "freqs", "freqRows", "thermo", "orbitals", "scfSegments", "method"):
            self.assertFalse(w.data[field])
        w.document_tabs.setCurrentIndex(0)
        self.assertIs(w.document, original)
        self.assertEqual(w.view.current(), source)
        self.assertTrue(w.data["freqs"])
        self.assertFalse(w.editor.is_plain_modified())

    def test_periodic_copies_and_occupancy(self):
        w = self.window
        w.open_document(*sample("Urea.cif"))
        source = w.view.current()
        atoms, mapping = ar.source_sites(source)
        self.assertGreater(len(mapping), len(atoms))
        w.results.select_atoms([len(mapping)-1, mapping[-1]])
        d = ar.AtomDialog(w)
        self.assertEqual(d.selected, [mapping[-1]])
        d.choose(16)
        d.commit()
        data, text = d.result_data
        f = cv.parse_xyz(text, "test.xyz")["frames"][0]
        self.assertEqual(f["cell"], source["cell"])
        self.assertEqual(len(f["atoms"]), len(atoms))
        self.assertEqual(f["atoms"][mapping[-1]][0], 16)
        self.assertEqual(cv.MainWindow.xyz_text(data["frames"][0]), text)
        partial = deepcopy(source)
        partial["crystal_sites"][0][4] = 0.5
        with self.assertRaises(ValueError):
            ar.source_sites(partial)


if __name__ == "__main__":
    unittest.main()
