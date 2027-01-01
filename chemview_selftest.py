"""Run via ChemView.exe --self-test. Read only bundled fixtures, never execute chemistry engines."""
from pathlib import Path
import tempfile,sys,traceback,json,os
from time import strftime

def run():
    dst=Path(tempfile.gettempdir())/("ChemView-2.0.0-check-"+strftime("%Y%m%d-%H%M%S")+"-"+str(os.getpid())+".json")
    report={"version":"2.0.0","checks":[],"passed":False}
    def check(label,fact):
        if not fact:raise RuntimeError(label)
        report["checks"].append(label)
    try:
        import chemview_app as cv
        from PySide6.QtCore import QSettings,Qt,QSize
        from PySide6.QtWidgets import QApplication
        from PIL import Image
        import chemview_interact as interact
        from chemview_research import parse_job,qrrho_entropy_correction,standard_state_correction,HARTREE2KCAL
        from chemview_batch import Manager
        from chemview_publication import raster,picture
        from chemview_ligands import open_catalog
        QApplication.setAttribute(Qt.AA_ShareOpenGLContexts,True)
        app=QApplication([])
        app.setApplicationName("ChemView diagnostics")
        app.setApplicationVersion("2.0.0")
        cv.ce.load_bundled_chinese_font()
        cv.set_language(app,"en")
        cv.ce.set_ui_font(cv.ce.default_ui_font_family(),cv.ce.DEFAULT_UI_FONT_SIZE)
        settings=QSettings("ChemView","ChemView")
        cv.apply_theme(app,cv.ThemePreferences.load(settings))
        win=cv.MainWindow()
        win.setAttribute(Qt.WA_DontShowOnScreen,True)
        win.show()
        app.processEvents()
        check("Qt UI", win.wordmark.text()=="ChemView" and "2.0.0" not in win.windowTitle()
              and "Calculations" in win.calculations_action.text() and win.rare_btn.menu() is None)
        from chemview_database_ui import NAV
        check("Database navigation", {key for key, *_ in NAV} ==
              {"match","pnp","library","v5","catalog","learn","xyz","refs"}
              and all(Path(__file__).with_name(asset).is_file()
                      for asset in ("chemview_database.css", "chemview_database.qss")))
        root = Path(sys.executable).parent if getattr(sys, 'frozen', False) else Path(__file__).resolve().parent
        base = root / 'model'
        from PySide6 import QtOpenGL, QtOpenGLWidgets
        if not cv.RareEarthDialog.has_web_library():
            win.rare_btn.click()
            app.processEvents()
            library = win.rare_earth_dialog
            check("Public ligand browser", library.catalog is not None and len(library.catalog.records) >= 2086)
            library.hide()
        p=base/'spectra/NH3BF3_freq.out'
        text=p.read_text(encoding="utf-8",errors="replace")
        d=cv.parse_content(text,p.name)
        check("Gaussian frequencies",len(d["freqRows"])==18)
        # Reuse the fixture's geometry and SCF for a follow-up property job.
        freq_job=text[text.rindex("Link1:"):]
        geometry=freq_job[freq_job.index("Charge ="):freq_job.index("Harmonic frequencies")]
        tail="\n Entering Link 1 = l1.exe\n #p stable pop=nbo\n -----\n"+geometry
        linked=text+tail+" Normal termination of Gaussian\n"
        multi=cv.parse_content(linked,p.name)
        batch=parse_job(p,linked)
        check("Gaussian Freq before Stable/NBO",
              multi["freqRows"]==d["freqRows"] and multi["freqFrame"]==d["defaultFrame"]
              and multi["freqFrame"]!=multi["defaultFrame"] and multi["freqThermo"]==d["thermo"]
              and not multi["thermo"] and batch.freqs==d["freqs"] and not batch.thermo
              and batch.freq_line==d["freqRows"][0]["line"]<batch.segment_line<batch.energy_line)
        check("Separate Gaussian mode tables",
              cv.parse_content(linked+freq_job,p.name)["freqs"]==d["freqs"])
        failed=parse_job(p,text+tail+" Error termination\n")
        check("No inherited batch modes on failure",not failed.usable and not failed.freqs)
        r=parse_job(p)
        check("Last segment",r.usable and not parse_job("interrupted.log",p.read_text(errors="replace")+"\n--Link1--\nError termination\n").usable)
        check("Corrections",abs(standard_state_correction()*HARTREE2KCAL-1.894)<.003 and qrrho_entropy_correction([10])==qrrho_entropy_correction([-10,10])>0)
        win.open_document(d,"",path=str(p))
        app.processEvents()
        interact.best_view(win.view)
        im=raster(picture(win.view,480,320),480,320,QSize(720,480))
        check("Rendering",not im.isNull())
        mgr=Manager(win)
        mgr.refresh()
        check("Manager",mgr.table.columnCount()>15)
        p=base/'NICS_scan/C16_NICS_2D.out'
        f=cv.parse_content(p.read_text(errors='replace'),p.name)['frames'][0]
        check("NICS",len(f["atoms"])==16 and len(f["bonds"])==16 and len(f["probes"])==10000)
        p=base/"coal.pdb"
        check("PDB",len(cv.parse_content(p.read_text(errors="replace"),p.name)["frames"][0]["atoms"])==2113)
        db=open_catalog()
        try:check("tmcinvdes",db.execute("SELECT count(*) FROM ligands").fetchone()[0]>0)
        finally:db.close()
        # Exercise the packaged exchange modules offline, with public examples only.
        import chemview_exchange_ui as exchange
        p = base / "Fe(CN)6_3-.gjf"
        frame = cv.parse_content(p.read_text(encoding="utf-8"), p.name)["frames"][0]
        atoms, bonds = frame["atoms"], frame["bonds"]
        hits = cv.ligand_recognition.recognize(atoms, bonds)
        check("Ligand recognition", len(hits) == 6 and all(len(h.metals) == 1 for h in hits))
        water = next(x for x in exchange.sources.templates() if x.formula == "H2O")
        sites = exchange.geo.contacts(hits[0], bonds)
        donors, _ = exchange.geo.suggest(water.atoms, water.bonds, 1)
        fit = exchange.geo.search(atoms, hits[0].indices, sites, water.atoms, water.bonds, donors)
        result, _ = exchange.geo.assembled(atoms, bonds, water.atoms, water.bonds, fit, fit.poses[0], p.name)
        check("Ligand exchange", fit.poses[0].feasible and result["charge"] is None
              and result["mult"] is None and len(result["frames"][0]["atoms"]) == 14
              and result["frames"][0]["atoms"][:len(fit.keep)] == [atoms[i] for i in fit.keep])
        # Exercise the actual periodic-table picker and the packaged XYZ writer.
        from chemview_atom_replace import AtomDialog
        win.open_path(str(p))
        win.results.select_atoms([0])
        picker = AtomDialog(win)
        picker.tiles[27].click()
        picker.commit()
        replaced, xyz = picker.result_data
        reread = cv.parse_xyz(xyz, replaced["name"])["frames"][0]
        check("Atom replacement", len(picker.tiles) == 118 and win.view.current()["atoms"] == atoms
              and reread["atoms"] == [[27, *atoms[0][1:]], *atoms[1:]]
              and replaced["charge"] is None and replaced["mult"] is None)
        picker.deleteLater()
        from chemview_import_ui import ImportDialog
        from chemview_library_sources import local_files
        from chemview_personal import import_library
        with tempfile.TemporaryDirectory() as scratch:
            catalog = Path(scratch) / "test.sqlite3"
            items = local_files([base / "templates" / "xyz" / "HOH.xyz"],catalog)
            report1 = import_library(catalog,items,"user:Demo",cv.parse_content)
            report2 = import_library(catalog,items,"user:Demo",cv.parse_content)
            dialog = ImportDialog(win,catalog,cv.parse_content)
            dialog.preview(("Demo",items))
            check("Named library import",dialog.commit.isEnabled() and report1.imported==report2.duplicates==1)
            record = exchange.sources.load(catalog,"user:Demo",report1.first[1],1)
            hits = cv.ligand_recognition.recognize(record.atoms,record.bonds,personal_path=catalog)
            check("Personal ligand recognition",record.formula=="H2O" and hits[0].source=="Demo")
            dialog.reject()
        Image.init()
        check("Image codecs",all(fmt in Image.SAVE for fmt in ("TIFF","GIF")))
        guide=win.manual_file().read_text(encoding="utf-8") if win.manual_file() else ""
        check("Guide", all(tag in guide for tag in ('id="database"', 'id="catalog"', 'id="logs"', 'id="fig"'))
              and "替换并在新标签页打开" in guide and "文档结束" not in guide)
        report["passed"]=True
        win.hide()
    except Exception:
        report["error"]=traceback.format_exc()
    result=json.dumps(report,ensure_ascii=False,indent=2)
    with dst.open("x",encoding="utf8") as f:f.write(result)
    if sys.stdout:print(result)
    return int(not report["passed"])
