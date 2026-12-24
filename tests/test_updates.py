"""Offline regression checks for surface updates and the two analysis modes."""
import os
from pathlib import Path
import sys
import threading
import time
import unittest

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
os.environ.setdefault("QT_QPA_PLATFORM", "offscreen")

from PySide6.QtWidgets import QApplication
import chemview_app as cv
from chemview_iso_jobs import extract
from chemview_multiwfn import current_menu
from chemview_quick import TASKS


class Updates(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.app = QApplication.instance() or QApplication([])

    def test_analysis_menu(self):
        self.assertEqual(len(TASKS), 8)
        self.assertTrue((ROOT / "QuickAnalysis.html").is_file())
        menu = current_menu("  1 Evaluate property    2 Search points\n  3 Plot line")
        self.assertEqual([number for number, _ in menu], ["1", "2", "3"])

    def test_interpolation(self):
        grid = np.random.default_rng(2026).normal(size=(6, 8, 5))
        origin = np.array([.25, -.3, 1.2])
        axes = np.array([[1., .2, 0.], [.1, .9, .05], [0., .1, 2.]])
        expected = []
        for sign in (1, -1):
            expected.extend(cv.ce.marching_triangles(grid, origin, axes, .05, sign))
        result = extract(grid, origin, axes, .05, True, True)
        np.testing.assert_array_equal(result.phases, [s for _, s in expected])
        np.testing.assert_allclose(result.vertices, [v for v, _ in expected], rtol=0, atol=2e-12)

    def test_latest_level_wins(self):
        view = cv.MolView()
        cube = dict(data=np.linspace(-1, 1, 512).reshape(1, 8, 8, 8),
                    steps=np.eye(3), origin=np.zeros(3))
        view.set_cube(cube)
        jobs = view.iso_jobs
        calls = []

        def build(*args):
            calls.append((args[2], threading.current_thread() is threading.main_thread()))
            return cv.make_surface(*args)

        def settle():
            timeout = time.monotonic() + 5
            while jobs.active is not None or jobs.pending is not None:
                self.app.processEvents()
                self.assertLess(time.monotonic(), timeout)
                time.sleep(.002)
            self.assertIsNone(jobs.error)

        jobs.build = build
        for i in range(100):
            view.set_iso_level((i + 1) / 200.)
        jobs.flush()
        settle()
        self.assertEqual(calls, [(.5, False)])
        view.set_iso_level(.4)
        jobs.flush()
        view.set_iso_level(.3)
        jobs.flush()
        settle()
        self.assertEqual(view._iso_key[1], .3)
        view.set_iso_level(.2)
        jobs.flush()
        view.clear_cube()
        settle()
        self.assertIsNone(view._iso_key)
        self.assertFalse(view.iso_triangles)


if __name__ == "__main__":
    unittest.main()
