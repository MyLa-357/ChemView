"""English strings and live language switching for ChemView widgets."""

import json
from pathlib import Path

from PySide6.QtCore import QLibraryInfo, QObject, Qt, QTranslator
from PySide6.QtWidgets import QComboBox, QTabBar, QToolButton


_english = json.loads(Path(__file__).with_name("chemview_en.json").read_text(encoding="utf-8"))
_language = "zh"
_qt_translator = QTranslator()
_combo_text_role = Qt.ItemDataRole.UserRole + 1


class Message(str):
    """Keep both versions of a UI message, including any inserted values."""

    def __new__(cls, source, english=None):
        item = super().__new__(cls, source)
        item.english = _english.get(source, source) if english is None else english
        return item

    def __mod__(self, values):
        return Message(str(self) % values, self.english % _in_english(values))

    def __add__(self, other):
        if not isinstance(other, str):
            return NotImplemented
        return Message(str(self) + str(other), self.english + _in_english(other))

    def __radd__(self, other):
        if not isinstance(other, str):
            return NotImplemented
        return Message(str(other) + str(self), _in_english(other) + self.english)

    def join(self, items):
        items = tuple(items)
        return Message(str(self).join(items), self.english.join(map(_in_english, items)))


def _in_english(value):
    if isinstance(value, Message):
        return value.english
    if isinstance(value, tuple):
        return tuple(map(_in_english, value))
    return value


def display(value):
    if isinstance(value, list):
        return [display(item) for item in value]
    return _in_english(value) if _language == "en" else value


def error_text(error):
    if len(error.args) == 1 and isinstance(error.args[0], Message):
        return display(error.args[0])
    return str(error)


def in_english():
    return _language == "en"


def set_language(app, language):
    global _language
    _language = language
    if in_english():
        app.removeTranslator(_qt_translator)
        return
    bundled = Path(__file__).with_name("qtbase_zh_CN.qm")
    installed = Path(QLibraryInfo.path(QLibraryInfo.LibraryPath.TranslationsPath)) / bundled.name
    if _qt_translator.load(str(bundled if bundled.is_file() else installed)):
        app.installTranslator(_qt_translator)


def bind_text(obj, method, source, *args):
    if not hasattr(obj, "_language_fields"):
        obj._language_fields = {}
    obj._language_fields[method, args] = source
    getattr(obj, method)(*args, display(source))
    return obj


def text_widget(widget_type, source, *args):
    return bind_text(widget_type(*args), "setText", source)


def add_action(menu, source, *args):
    return bind_text(menu.addAction(display(source), *args), "setText", source)


def add_menu(parent, source):
    return bind_text(parent.addMenu(display(source)), "setTitle", source)


def add_item(combo, source, *args):
    combo.addItem(display(source), *args)
    if isinstance(source, Message):
        combo.setItemData(combo.count() - 1, [str(source), source.english], _combo_text_role)


def add_items(combo, sources):
    for source in sources:
        add_item(combo, source)


def combo_text(combo):
    sources = combo.currentData(_combo_text_role)
    return Message(*sources) if sources else combo.currentText()


def add_tab(tabs, widget, source):
    index = tabs.addTab(widget, display(source))
    bind_text(tabs, "setTabText", source, index)
    return index


def retranslate(root):
    for obj in [root, *root.findChildren(QObject)]:
        for (method, args), source in getattr(obj, "_language_fields", {}).items():
            getattr(obj, method)(*args, display(source))
        if isinstance(obj, QComboBox):
            blocked = obj.blockSignals(True)
            for index in range(obj.count()):
                sources = obj.itemData(index, _combo_text_role)
                if sources:
                    obj.setItemText(index, sources[in_english()])
            obj.blockSignals(blocked)
        elif isinstance(obj, QTabBar):
            for name, source in (("ScrollLeftButton", Message("向左滚动", "Scroll left")),
                                 ("ScrollRightButton", Message("向右滚动", "Scroll right"))):
                button = obj.findChild(QToolButton, name)
                if button is not None:
                    button.setAccessibleName(display(source))
