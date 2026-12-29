"""Small common UI and background-task utilities."""
from PySide6.QtCore import Qt,QObject,Signal,Slot,QThreadPool,QRunnable
from PySide6.QtWidgets import (QApplication,QMessageBox,QPushButton,QTableWidget,QAbstractItemView,QTableWidgetItem)
from chemview_i18n import Message,display
import traceback

def tr(zh,en):
    return display(Message(zh,en))

def button(row,zh,en,slot,primary=False):
    b=QPushButton(tr(zh,en))
    b.setAutoDefault(False)
    if primary:
        b.setProperty("primary",True)
    b.clicked.connect(lambda checked=False: guarded(b,slot))
    row.addWidget(b)
    return b

def guarded(parent,func):
    try:
        return func()
    except Exception as exc:
        QMessageBox.warning(parent,"ChemView 2.0",str(exc) or repr(exc))

def table():
    t=QTableWidget()
    t.setEditTriggers(QAbstractItemView.NoEditTriggers)
    t.setSelectionBehavior(QAbstractItemView.SelectRows)
    t.setSelectionMode(QAbstractItemView.ExtendedSelection)
    t.setAlternatingRowColors(True)
    t.verticalHeader().setDefaultSectionSize(28)
    return t

def fill(t,header,rows):
    t.setUpdatesEnabled(False)
    t.setRowCount(0)
    t.setColumnCount(len(header))
    t.setHorizontalHeaderLabels(header)
    t.setRowCount(len(rows))
    for i,row in enumerate(rows):
        for j,x in enumerate(row):
            item=QTableWidgetItem("—" if x is None else f"{x:.9g}" if isinstance(x,float) else str(x))
            if isinstance(x,(int,float)):
                item.setTextAlignment(Qt.AlignRight|Qt.AlignVCenter)
            t.setItem(i,j,item)
    t.resizeColumnsToContents()
    for j in range(len(header)):
        t.setColumnWidth(j,min(370,max(72,t.columnWidth(j)+12)))
    t.setUpdatesEnabled(True)

_pending=set()
class Worker(QRunnable):
    def __init__(self,owner):
        super().__init__()
        self.owner=owner
    def run(self):
        try:
            value=self.owner.fn()
        except Exception as exc:
            self.owner.result.emit(None,str(exc) or traceback.format_exc()[-400:])
        else:
            self.owner.result.emit(value,None)

class Async(QObject):
    result=Signal(object,object)
    def __init__(self,parent,fn,done,fail):
        super().__init__()
        self.parent_widget=parent
        self.fn=fn
        self.done=done
        self.fail=fail
        self.result.connect(self.completed,Qt.QueuedConnection)
    @Slot(object,object)
    def completed(self,value,error):
        _pending.discard(self)
        from shiboken6 import isValid
        if isValid(self.parent_widget):
            if error and not self.fail:
                QMessageBox.warning(self.parent_widget,"ChemView",error)
            else:
                guarded(self.parent_widget,lambda:self.fail(error) if error else self.done(value))
        self.fn=self.done=self.fail=None
        self.deleteLater()

def background(parent,fn,done,fail=None):
    owner=Async(parent,fn,done,fail)
    _pending.add(owner)
    QThreadPool.globalInstance().start(Worker(owner))
