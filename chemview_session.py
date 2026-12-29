"""Portable session references, validated camera state and atomic writes."""
from pathlib import Path
from PySide6.QtCore import QSaveFile,QIODevice,QTimer
from PySide6.QtWidgets import QMessageBox
from PySide6.QtGui import QQuaternion
from chemview_i18n import display,Message
import chemview_interact as tools
import chemview_view_file as vf

def write_bytes(path,payload):
    f=QSaveFile(str(path))
    if not f.open(QIODevice.WriteOnly) or f.write(payload)!=len(payload) or not f.commit():
        raise OSError(f.errorString())

def collect_workspace(main):
    state={"format":2,"active":str(main.path) if main.path else None,"documents":[],"views":{}}
    for doc in main.documents():
        if not doc.path:
            continue
        path=str(doc.path)
        state["documents"].append(path)
        v=doc.view
        if v.current():
            settings,_=vf.capture(v,path)
            state["views"][path]={k:settings[k] for k in ("rotation","zoom","pan","style","selected","visibility","measurements","shown_hydrogens","atom_styles","background")}
            state["views"][path].update(step=v.idx,atoms=[a[0] for a in v.current()["atoms"]],extra=tools.appearance(v),
                                       overrides=settings.get("bond_overrides",[]))
    return state

def apply_workspace(main,state):
    if not isinstance(state,dict) or state.get('format',1) not in (1,2) or not isinstance(state.get('documents'),list):
        raise ValueError("Invalid ChemView workspace")
    paths=state['documents']
    if not all(isinstance(p,str) for p in paths):
        raise ValueError("Invalid file list")
    missing=[p for p in paths if not Path(p).is_file()]
    good=[p for p in paths if p not in missing]
    main.open_paths(good)
    def restore():
        if main.open_worker is not None or main.open_queue:
            QTimer.singleShot(60,main,restore)
            return
        active=state.get("active")
        for path in good:
            idx=main.find_document(path)
            if idx<0:
                missing.append(path)
                continue
            try:
                view=main.documents()[idx].view
                a=state.get("views",{}).get(path)
                if not a:
                    if path==active and state.get('format')==1:
                        view.set_index(int(state.get('frame_index',0)))
                        if state.get("molecule_style") in ('ball','stick','wire'):
                            view.set_molecule_style(state["molecule_style"])
                    continue
                step=int(a["step"])
                if not 0<=step<len(view.frames) or a["atoms"]!=[atom[0] for atom in view.frames[step]["atoms"]]:
                    raise ValueError("Changed structure")
                view.set_index(step)
                saved=dict(a,version=1,source=path,source_step=step+1,frame=dict(view.current(),label="Step"),surfaces={},vibration=[[],0],bond_overrides=a['overrides'])
                saved['frame'].setdefault('bond_orders',[])
                vf.validate_settings(saved,{})
                vf.restore_view(view,saved,{})
                tools.apply_appearance(view,a["extra"])
            except Exception as exc:
                missing.append(f"{path}  {exc}")
        if isinstance(active,str) and active in good and (i:=main.find_document(active))>=0:
            main.document_tabs.setCurrentIndex(i)
        if main.view.current():
            main.jump_frame(main.view.idx)
        if missing:
            QMessageBox.warning(main,"ChemView",display(Message("下列项目未能恢复","Could not restore"))+"\n"+"\n".join(missing[:12]))
        else:
            main.statusBar().showMessage(display(Message("工作区已恢复","Workspace restored")),4000)
    QTimer.singleShot(0,main,restore)
