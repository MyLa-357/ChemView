"""Offline regression checks for local and public ligand imports."""
import json
from pathlib import Path
import sys
import tempfile
from threading import Event
import unittest
from unittest.mock import patch
from zipfile import ZipFile

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT))

import chemview_app as cv
import chemview_library_sources as sources
from chemview_library_import import read_personal
from chemview_personal import collections,import_library
from chemview_exchange_sources import page,load


class LibraryTest(unittest.TestCase):
    def setUp(self):
        temp = tempfile.TemporaryDirectory()
        self.addCleanup(temp.cleanup)
        self.folder = Path(temp.name)
        self.catalog = self.folder/"catalog.sqlite3"
        self.water = (ROOT/"model/templates/xyz/HOH.xyz").read_text(encoding="utf8")

    def test_subfolders_archive_and_duplicates(self):
        sub = self.folder/"set"
        sub.mkdir()
        (sub/"water.xyz").write_text(self.water,encoding="utf8")
        (sub/"broken.xyz").write_text("3\nmissing\nO 0 0 0\n",encoding="utf8")
        with ZipFile(self.folder/"more.zip","w") as z:
            z.writestr("library.xyz",(self.water.rstrip()+"\n")*2)
            z.writestr("../ignored.xyz",self.water)
            z.writestr("never.py","raise AssertionError")
        items = sources.local_files([self.folder],self.catalog)
        result = import_library(self.catalog,items,"user:Sample",cv.parse_content,split=True)
        self.assertEqual((result.imported,result.duplicates,result.failed),(2,1,1))
        self.assertEqual(collections(self.catalog),["user:Sample / more","user:Sample / set"])
        rows = page(self.catalog,"user:Sample / set","water",0)
        self.assertEqual(len(rows),1)
        record = load(self.catalog,"user:Sample / set",rows[0][0],1)
        self.assertEqual(record.formula,"H2O")
        matches = cv.ligand_recognition.recognize(record.atoms,record.bonds,personal_path=self.catalog)
        self.assertEqual(matches[0].confidence,"topology")
        self.assertEqual(import_library(self.catalog,items,"user:Sample",cv.parse_content,split=True).imported,0)
        other = self.folder/"other.sqlite3"
        src = sources.local_files([self.catalog],other)
        self.assertEqual(import_library(other,src,"user:Copy",cv.parse_content).duplicates,1)
        self.assertFalse(sources.local_files([self.catalog],self.catalog))

    def test_csv_and_encoded_records_do_not_become_3d(self):
        (self.folder/"ligands.csv").write_text('name,SMILES\nexample,CO\nencoded,[Li]<-N\n',encoding="utf8")
        items = sources.local_files([self.folder],self.catalog)
        result = import_library(self.catalog,items,"user:CSV",cv.parse_content)
        self.assertEqual((result.imported,result.encoded),(2,1))
        self.assertFalse(page(self.catalog,"user:CSV","",0))
        self.assertEqual(read_personal(self.catalog,"SELECT smiles FROM structures WHERE name='encoded'")[0][0],"[Li]<-N")

    def test_cancellation_rolls_back(self):
        stop = Event()
        (self.folder/"example.xyz").write_text(self.water,encoding="utf8")
        def cancel(text,name):
            stop.set()
            return cv.parse_content(text,name)
        items = sources.local_files([self.folder],self.catalog)
        with self.assertRaises(InterruptedError):
            import_library(self.catalog,items,"user:Cancelled",cancel,stop=stop)
        self.assertFalse(collections(self.catalog))

    def test_github_scope_and_revision(self):
        sha = "a"*40
        tree = {"sha":sha,"tree":[{"path":p,"type":"blob","mode":m} for p,m in (
            ("data/one.xyz","100644"),("data/link.xyz","120000"),("data/task.py","100755"),
            ("data2/other.xyz","100644"),("data/.hidden/test.xyz","100644"))]}
        with patch.object(sources,"download",return_value=json.dumps(tree).encode()) as get:
            for suffix in ("tree/main/data","blob/main/data/one.xyz"):
                _,items = sources.github_files("https://github.com/org/repo/"+suffix)
                self.assertEqual([c.name for c in items],["one.xyz"])
                self.assertEqual(items[0].location,f"https://raw.githubusercontent.com/org/repo/{sha}/data/one.xyz")
            self.assertEqual(get.call_count,2)
            for bad in ("file:///x/y","https://github.com.invalid/org/repo","https://github.com/org/repo/tree/main/%2e%2e"):
                with self.assertRaises(ValueError):
                    sources.github_files(bad)
            self.assertEqual(get.call_count,2)
        self.assertFalse(self.catalog.exists())


if __name__=="__main__":
    unittest.main()
