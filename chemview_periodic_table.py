"""Offline periodic table using PubChem's machine-readable element properties."""

from functools import lru_cache
import json
from pathlib import Path

from chemview_i18n import (
    Message, add_item, bind_text, display, in_english,
    text_widget,
)

from PySide6.QtCore import QEvent, QPoint, QRectF, QSize, Qt, QTimer, QUrl
from PySide6.QtGui import QColor, QDesktopServices, QFont, QImage, QPainter, QPen, QTransform
from PySide6.QtWidgets import (
    QAbstractButton, QComboBox, QDialog, QFileDialog, QFrame, QGridLayout, QHBoxLayout,
    QLabel, QLineEdit, QMessageBox, QPushButton, QScrollArea, QVBoxLayout, QWidget,
)

import chemview_extras as ce


PUBCHEM_PAGE = "https://pubchem.ncbi.nlm.nih.gov/ptable/"
PTABLE_PAGE = "https://ptable.com/?lang=zh-hans#%E6%80%A7%E8%B4%A8"

CHINESE_NAMES = (
    "氢 氦 "
    "锂 铍 硼 碳 氮 氧 氟 氖 "
    "钠 镁 铝 硅 磷 硫 氯 氩 "
    "钾 钙 钪 钛 钒 铬 锰 铁 钴 镍 铜 锌 镓 锗 砷 硒 溴 氪 "
    "铷 锶 钇 锆 铌 钼 锝 钌 铑 钯 银 镉 铟 锡 锑 碲 碘 氙 "
    "铯 钡 镧 铈 镨 钕 钷 钐 铕 钆 铽 镝 钬 铒 铥 镱 镥 "
    "铪 钽 钨 铼 锇 铱 铂 金 汞 铊 铅 铋 钋 砹 氡 "
    "钫 镭 锕 钍 镤 铀 镎 钚 镅 锔 锫 锎 锿 镄 钔 锘 铹 "
    "𬬻 𬭊 𬭳 𬭛 𬭶 鿏 𫟼 𬬭 鿔 鿭 𫓧 镆 𫟷 鿬 鿫"
).split()

# Rows include the full 7 periods and the two separated f-block rows.
# The two series placeholders in group 3 do not assign individual elements to that group.
PERIOD_ROWS = (
    (1, 1, (1,)), (1, 18, (2,)),
    (2, 1, range(3, 5)), (2, 13, range(5, 11)),
    (3, 1, range(11, 13)), (3, 13, range(13, 19)),
    (4, 1, range(19, 37)),
    (5, 1, range(37, 55)),
    (6, 1, range(55, 57)), (6, 4, range(72, 87)),
    (7, 1, range(87, 89)), (7, 4, range(104, 119)),
    (9, 3, range(57, 72)),
    (10, 3, range(89, 104)),
)
POSITIONS = {number: (row, first + offset) for row, first, numbers in PERIOD_ROWS
             for offset, number in enumerate(numbers)}

CATEGORIES = {
    "Alkali metal": (Message("碱金属"), "#f9e0c4"),
    "Alkaline earth metal": (Message("碱土金属"), "#f6e9b9"),
    "Transition metal": (Message("过渡金属"), "#d9e9fb"),
    "Post-transition metal": (Message("后过渡金属"), "#e0e0f3"),
    "Metalloid": (Message("类金属"), "#dcebd4"),
    "Nonmetal": (Message("非金属"), "#d5efea"),
    "Halogen": (Message("卤素"), "#f9dce4"),
    "Noble gas": (Message("稀有气体"), "#ebddf8"),
    "Lanthanide": (Message("镧系"), "#eddfcf"),
    "Actinide": (Message("锕系"), "#f2d9d2"),
}
STATES = {
    "Solid": (Message("固态"), "#dce7fa"),
    "Liquid": (Message("液态"), "#f9dfc8"),
    "Gas": (Message("气态"), "#c8e8e7"),
    "Expected to be a Solid": (Message("固态（预测）"), "#efe2f2"),
    "Expected to be a Gas": (Message("气态（预测）"), "#e1f0da"),
}

# Field units follow the PubChem property pages. AtomicWeight is relabeled
# as an isotope mass for elements without a CIAAW standard atomic weight.
NUMERIC_FIELDS = {
    "AtomicWeight": (Message("原子量或同位素质量"), ""),
    "Electronegativity": (Message("电负性（鲍林）"), ""),
    "AtomicRadius": (Message("范德华半径"), "pm"),
    "IonizationEnergy": (Message("第一电离能"), "eV"),
    "ElectronAffinity": (Message("电子亲和能"), "eV"),
    "MeltingPoint": (Message("熔点"), "K"),
    "BoilingPoint": (Message("沸点"), "K"),
    "Density": (Message("密度"), "g/cm³"),
}
NO_STANDARD_WEIGHT = {43, 61, *range(84, 90), *range(93, 119)}
MISSING_COLOR = "#edf0f4"
LOW_COLOR = "#edf4fe"
HIGH_COLOR = "#749ed5"
CELL_WIDTH, CELL_HEIGHT = 96, 76


@lru_cache(maxsize=1)
def load_elements():
    path = Path(__file__).with_name("periodic-table-pubchem.json")
    with path.open(encoding="utf-8-sig") as source:
        table = json.load(source)["Table"]
    columns = table["Columns"]["Column"]
    rows = [dict(zip(columns, entry["Cell"], strict=True)) for entry in table["Row"]]
    elements = {int(row["AtomicNumber"]): row for row in rows}
    if len(rows) != 118 or set(elements) != set(POSITIONS) or len(CHINESE_NAMES) != 118:
        raise ValueError(Message("元素数据不完整。"))
    return elements


def blend(start, end, progress):
    a, b = QColor(start), QColor(end)
    return QColor.fromRgbF(*(x + (y - x) * progress
                             for x, y in zip(a.getRgbF()[:3], b.getRgbF()[:3])))


def plain_label(text=""):
    label = text_widget(QLabel, text)
    label.setTextFormat(Qt.TextFormat.PlainText)
    return label


def table_font(pixels, bold=False, scientific=False):
    font = ce.ui_font(bold=bold)
    if scientific and ce.UI_FONT_FAMILY == ce.CHINESE_UI_FONT_FAMILY:
        font.setFamilies([ce.ENGLISH_UI_FONT_FAMILY, ce.CHINESE_UI_FONT_FAMILY])
    font.setPixelSize(pixels)
    font.setStyleStrategy(QFont.StyleStrategy.ForceOutline | QFont.StyleStrategy.PreferAntialias
                          | QFont.StyleStrategy.NoSubpixelAntialias)
    return font


class ElementButton(QAbstractButton):
    def __init__(self, number, element):
        super().__init__()
        self.number = number
        self.symbol = element["Symbol"]
        self.name = Message(CHINESE_NAMES[number - 1], element["Name"])
        self.mass = element["AtomicWeight"]
        if number in NO_STANDARD_WEIGHT and self.mass:
            self.mass = f"[{float(self.mass):.7g}]"
        self.value = ""
        self.color = QColor(MISSING_COLOR)
        self.faded = False
        bind_text(self, "setAccessibleName", Message("%d %s %s") % (number, self.symbol, self.name))
        self.setCheckable(True)
        self.setAutoExclusive(True)
        self.setCursor(Qt.CursorShape.PointingHandCursor)

    def paintEvent(self, event):
        painter = QPainter(self)
        painter.setRenderHint(QPainter.RenderHint.TextAntialiasing)
        width_scale = self.width() / CELL_WIDTH
        height_scale = self.height() / CELL_HEIGHT
        geometry = QTransform.fromScale(width_scale, height_scale)
        text_scale = min(height_scale, width_scale)
        exporting = self.parentWidget().property("exporting")
        faded = self.faded and not exporting
        selected = not exporting and (self.isChecked() or self.hasFocus())
        hovered = not exporting and self.underMouse() and not faded
        fill = blend(self.color, "#ffffff", .84) if faded else self.color
        border = "#285daa" if selected else "#7796b9" if hovered else "#bdcbd9"
        border_width = max(1, round(text_scale))
        painter.setPen(QPen(QColor(border), border_width * (2 if selected else 1)))
        painter.setBrush(fill)
        inset = border_width if selected else border_width / 2
        painter.drawRect(QRectF(self.rect()).adjusted(inset, inset, -inset, -inset))

        painter.setPen(QColor("#6d7888" if faded else "#192e46"))
        value = display(self.value)
        symbol_height = 28 if value else 32
        name_height = 17 if value else 22
        fields = (
            (QRectF(5, 3, 23, 15), str(self.number), 14, Qt.AlignmentFlag.AlignLeft, False, True),
            (QRectF(30, 3, 61, 15), self.mass, 12, Qt.AlignmentFlag.AlignRight, False, True),
            (QRectF(4, 18, 88, symbol_height), self.symbol, 31, Qt.AlignmentFlag.AlignHCenter, True, True),
            (QRectF(4, 18 + symbol_height, 88, name_height), display(self.name), 17,
             Qt.AlignmentFlag.AlignHCenter, in_english(), False),
            (QRectF(4, 63, 88, 13), value, 12, Qt.AlignmentFlag.AlignHCenter, False, False),
        )
        # Fit the geometry to the cell and rasterize the type at its final size.
        for rect, text, size, alignment, bold, scientific in fields:
            if text:
                self.draw_field(painter, geometry.mapRect(rect), text,
                                max(5, round(size * text_scale)), alignment, bold, scientific)

    @staticmethod
    def draw_field(painter, rect, text, size, alignment, bold, scientific):
        font = table_font(size, bold, scientific)
        painter.setFont(font)
        width = painter.fontMetrics().horizontalAdvance(text)
        if width > rect.width() and size > 5:
            font.setPixelSize(max(5, int(size * rect.width() / width)))
            painter.setFont(font)
        field = painter.fontMetrics().elidedText(text, Qt.TextElideMode.ElideRight, int(rect.width()))
        painter.drawText(rect, alignment | Qt.AlignmentFlag.AlignVCenter, field)


class PeriodicTableDialog(QDialog):
    def __init__(self, parent):
        super().__init__(parent)
        self.elements = load_elements()
        self.buttons = {}
        self.matches = set(self.elements)
        self.selected = 6
        self.setWindowFlags(Qt.WindowType.Window | Qt.WindowType.WindowMinMaxButtonsHint
                            | Qt.WindowType.WindowCloseButtonHint)
        bind_text(self, "setWindowTitle", Message("元素周期表"))
        available = self.screen().availableGeometry()
        self.resize(min(1680, available.width() - 36), min(940, available.height() - 60))
        self.setMinimumSize(660, 530)

        self.search = QLineEdit()
        self.search.setClearButtonEnabled(True)
        bind_text(self.search, "setPlaceholderText", Message("搜索中文名、英文名、符号或原子序数"))
        bind_text(self.search, "setAccessibleName", Message("搜索元素"))
        self.search.textChanged.connect(self.filter_elements)
        self.search.returnPressed.connect(self.select_search_result)
        self.search_status = plain_label()
        self.search_status.setProperty("role", "muted")
        self.properties = QComboBox()
        bind_text(self.properties, "setAccessibleName", Message("周期表着色性质"))
        add_item(self.properties, Message("元素类别"), "GroupBlock")
        add_item(self.properties, Message("标准状态"), "StandardState")
        for key, (title, unit) in NUMERIC_FIELDS.items():
            add_item(self.properties, title + f" / {unit}" if unit else title, key)
        self.properties.currentIndexChanged.connect(self.update_colors)

        controls = QHBoxLayout()
        controls.addWidget(self.search, 1)
        controls.addWidget(self.search_status)
        controls.addSpacing(12)
        controls.addWidget(plain_label(Message("按性质着色")))
        controls.addWidget(self.properties)

        self.legend = plain_label()
        self.legend.setWordWrap(True)
        self.legend.setProperty("role", "muted")
        self.swatches = QGridLayout()
        self.swatches.setSpacing(4)
        self.plot_scale = QLabel()
        self.plot_scale.setFixedSize(95, 11)
        self.plot_scale.setStyleSheet(
            "border-radius: 3px; background: qlineargradient(x1:0, y1:0, x2:1, y2:0, "
            f"stop:0 {LOW_COLOR}, stop:1 {HIGH_COLOR});")
        legend_row = QHBoxLayout()
        legend_row.addWidget(self.plot_scale)
        legend_row.addWidget(self.legend)
        legend_row.addLayout(self.swatches, 1)

        self.grid_widget = QWidget()
        self.grid_widget.setObjectName("periodicGrid")
        self.grid_widget.setStyleSheet("QWidget#periodicGrid { background: #fff; } "
                                       "QWidget#periodicGrid QLabel { color: #435674; }")
        self.grid = grid = QGridLayout(self.grid_widget)
        for group in range(1, 19):
            grid.addWidget(self.grid_label(str(group)), 0, group)
        for period in range(1, 8):
            grid.addWidget(self.grid_label(str(period)), period, 0)
        for number, (row, column) in POSITIONS.items():
            button = ElementButton(number, self.elements[number])
            button.clicked.connect(lambda checked=False, n=number: self.select_element(n))
            grid.addWidget(button, row, column)
            self.buttons[number] = button
        grid.addWidget(self.grid_label("57–71"), 6, 3)
        grid.addWidget(self.grid_label("89–103"), 7, 3)
        grid.addWidget(self.grid_label(Message("镧系")), 9, 1, 1, 2)
        grid.addWidget(self.grid_label(Message("锕系")), 10, 1, 1, 2)
        self.scroll = QScrollArea()
        self.scroll.setFrameShape(QFrame.Shape.NoFrame)
        self.scroll.setAlignment(Qt.AlignmentFlag.AlignHCenter | Qt.AlignmentFlag.AlignTop)
        self.scroll.setWidget(self.grid_widget)
        self.scroll.setMinimumHeight(240)
        self.scale = (1.0, 1.0)
        self.fit_timer = QTimer(self)
        self.fit_timer.setSingleShot(True)
        self.fit_timer.timeout.connect(self.update_zoom)
        self.scroll.installEventFilter(self)

        detail = QFrame()
        detail.setProperty("workspaceCard", True)
        detail_box = QVBoxLayout(detail)
        detail_box.setContentsMargins(12, 9, 12, 9)
        headings = QHBoxLayout()
        self.heading = plain_label()
        self.heading.setProperty("role", "heading")
        self.heading.setFont(ce.ui_font_rel(5, True))
        self.position = plain_label()
        self.position.setProperty("role", "muted")
        self.record_btn = text_widget(QPushButton, Message("查阅元素来源"))
        self.record_btn.clicked.connect(self.open_element_source)
        headings.addWidget(self.heading)
        headings.addWidget(self.position, 1)
        headings.addWidget(self.record_btn)
        detail_box.addLayout(headings)

        fields = (
            ("AtomicWeight", Message("相对原子质量")),
            ("Electronegativity", Message("电负性（鲍林）")),
            ("AtomicRadius", Message("范德华半径")),
            ("IonizationEnergy", Message("第一电离能")),
            ("ElectronAffinity", Message("电子亲和能")),
            ("StandardState", Message("标准状态")),
            ("ElectronConfiguration", Message("电子排布")),
            ("OxidationStates", Message("常见氧化态")),
            ("MeltingPoint", Message("熔点")),
            ("BoilingPoint", Message("沸点")),
            ("Density", Message("密度")),
            ("YearDiscovered", Message("发现年份")),
        )
        self.detail_properties = QGridLayout()
        self.detail_properties.setHorizontalSpacing(10)
        self.detail_properties.setVerticalSpacing(3)
        self.detail_columns = 0
        self.details = {}
        for key, text in fields:
            name, value = plain_label(text), plain_label()
            name.setProperty("role", "muted")
            value.setTextInteractionFlags(Qt.TextInteractionFlag.TextSelectableByMouse)
            self.details[key] = (name, value)
        detail_box.addLayout(self.detail_properties)
        self.reflow_details(2)

        sources = QHBoxLayout()
        attribution = plain_label(Message("性质数据来自 NCBI PubChem"))
        attribution.setProperty("role", "muted")
        attribution.setWordWrap(True)
        sources.addWidget(attribution, 1)
        self.zoom = QComboBox()
        self.zoom.setSizeAdjustPolicy(QComboBox.SizeAdjustPolicy.AdjustToContents)
        bind_text(self.zoom, "setAccessibleName", Message("周期表缩放", "Periodic Table Zoom"))
        add_item(self.zoom, Message("适应窗口", "Fit to Window"), 0.0)
        for percent in (50, 65, 80, 100, 125, 150, 200):
            self.zoom.addItem(f"{percent}%", percent / 100)
        self.zoom.currentIndexChanged.connect(self.update_zoom)
        sources.addWidget(self.zoom)
        export = text_widget(QPushButton, Message("导出 PNG"))
        export.clicked.connect(self.export_png)
        sources.addWidget(export)
        pubchem = text_widget(QPushButton, Message("PubChem 周期表"))
        pubchem.clicked.connect(lambda: QDesktopServices.openUrl(QUrl(PUBCHEM_PAGE)))
        sources.addWidget(pubchem)
        ptable = text_widget(QPushButton, Message("打开 Ptable 原网页"))
        ptable.clicked.connect(lambda: QDesktopServices.openUrl(
            QUrl("https://ptable.com/?lang=en" if in_english() else PTABLE_PAGE)))
        sources.addWidget(ptable)

        layout = QVBoxLayout(self)
        layout.setContentsMargins(14, 12, 14, 12)
        layout.addLayout(controls)
        layout.addLayout(legend_row)
        layout.addWidget(self.scroll, 1)
        layout.addWidget(detail)
        layout.addLayout(sources)
        self.update_colors()
        self.select_element(6)
        self.set_grid_scale(1.0, 1.0)
        self.natural_grid_size = self.grid_widget.size()

    @staticmethod
    def grid_label(text):
        label = plain_label(text)
        label.setAlignment(Qt.AlignmentFlag.AlignCenter)
        label.setProperty("role", "muted")
        return label

    def eventFilter(self, source, event):
        if source is self.scroll and event.type() == QEvent.Type.Resize:
            self.fit_timer.start(0)
        return super().eventFilter(source, event)

    def reflow_details(self, columns):
        layout = self.detail_properties
        while layout.count():
            layout.takeAt(0)
        for column in range(self.detail_columns):
            layout.setColumnStretch(column * 2 + 1, 0)
        self.detail_columns = columns
        rows = len(self.details) // columns
        for index, (name, value) in enumerate(self.details.values()):
            column, row = divmod(index, rows)
            layout.addWidget(name, row, column * 2)
            layout.addWidget(value, row, column * 2 + 1)
        for column in range(columns):
            layout.setColumnStretch(column * 2 + 1, 1)

    def set_grid_scale(self, width_scale, height_scale):
        self.scale = (width_scale, height_scale)
        horizontal_margin = max(2, round(6 * width_scale))
        vertical_margin = max(2, round(6 * height_scale))
        self.grid.setContentsMargins(horizontal_margin, vertical_margin, horizontal_margin, vertical_margin)
        self.grid.setHorizontalSpacing(max(2, round(4 * width_scale)))
        self.grid.setVerticalSpacing(max(2, round(4 * height_scale)))
        self.grid.setColumnMinimumWidth(0, round(24 * width_scale))
        self.grid.setRowMinimumHeight(0, round(20 * height_scale))
        self.grid.setRowMinimumHeight(8, round(9 * height_scale))
        for button in self.buttons.values():
            button.setFixedSize(round(CELL_WIDTH * width_scale), round(CELL_HEIGHT * height_scale))
        label_font = table_font(max(7, round(14 * min(width_scale, height_scale))), scientific=True)
        for label in self.grid_widget.findChildren(QLabel):
            label.setFont(label_font)
        self.grid.invalidate()
        self.grid_widget.setFixedSize(self.grid.sizeHint())
        self.grid.activate()

    def update_zoom(self):
        viewport = self.scroll.maximumViewportSize()
        columns = 4 if viewport.width() >= 1450 else 3 if viewport.width() >= 1000 else 2
        if columns != self.detail_columns:
            self.reflow_details(columns)
        preset = self.zoom.currentData()
        if preset:
            width_scale = height_scale = preset
        else:
            natural = self.natural_grid_size
            width_scale = max(.28, min((viewport.width() - 18) / natural.width(), 2.0))
            height_scale = max(.28, min((viewport.height() - 14) / natural.height(), 2.0))
            width_scale = min(width_scale, height_scale * 1.45)
            height_scale = min(height_scale, width_scale * 1.15)
        if max(abs(width_scale - self.scale[0]), abs(height_scale - self.scale[1])) > .004:
            self.set_grid_scale(width_scale, height_scale)

    def png_image(self):
        scale = self.scale
        bars = (self.scroll.horizontalScrollBar(), self.scroll.verticalScrollBar())
        positions = [bar.value() for bar in bars]
        export_scale = 3
        self.set_grid_scale(export_scale, export_scale)
        self.grid_widget.setProperty("exporting", True)
        size = self.grid_widget.size() + QSize(40, 100) * export_scale
        image = QImage(size, QImage.Format.Format_RGB32)
        dots_per_meter = round(300 / .0254)
        image.setDotsPerMeterX(dots_per_meter)
        image.setDotsPerMeterY(dots_per_meter)
        image.fill(QColor("white"))
        painter = QPainter(image)
        try:
            painter.setRenderHint(QPainter.RenderHint.TextAntialiasing)
            painter.setPen(QColor("#192e46"))
            painter.setFont(table_font(28 * export_scale, True))
            painter.drawText(QPoint(24, 32) * export_scale, self.windowTitle())
            painter.setFont(table_font(15 * export_scale))
            painter.drawText(QPoint(24, 53) * export_scale, self.properties.currentText())
            self.grid_widget.render(painter, QPoint(20, 62) * export_scale)
            note = Message("数据来源：NCBI PubChem · 方括号表示代表性同位素质量（Da）",
                           "Source: NCBI PubChem · Brackets indicate representative isotope masses (Da)")
            painter.drawText(QPoint(24 * export_scale, size.height() - 16 * export_scale), display(note))
        finally:
            painter.end()
            self.grid_widget.setProperty("exporting", False)
            self.set_grid_scale(*scale)
            for bar, position in zip(bars, positions):
                bar.setValue(position)
        return image

    def export_png(self):
        title = display(Message("导出周期表 PNG", "Export Periodic Table PNG"))
        path, _ = QFileDialog.getSaveFileName(self, title, "periodic-table.png", "PNG (*.png)")
        if not path:
            return
        if not path.lower().endswith(".png"):
            path += ".png"
        if not self.png_image().save(path, "PNG"):
            QMessageBox.warning(self, title, display(Message("无法保存 PNG。", "Could not save PNG.")))

    def apply_font(self):
        self.heading.setFont(ce.ui_font_rel(5, True))
        self.set_grid_scale(*self.scale)
        for button in self.buttons.values():
            button.update()

    def update_colors(self):
        key = self.properties.currentData()
        categories = CATEGORIES if key == "GroupBlock" else STATES if key == "StandardState" else {}
        self.plot_scale.setVisible(not categories)
        while self.swatches.count():
            widget = self.swatches.takeAt(0).widget()
            widget.hide()
            widget.deleteLater()
        if categories:
            bind_text(self.legend, "setText", "")
            for index, (name, color) in enumerate(categories.values()):
                swatch = plain_label(name)
                swatch.setWordWrap(True)
                swatch.setStyleSheet(f"background: {color}; color: #192e46; border-radius: 3px; padding: 2px 4px;")
                self.swatches.addWidget(swatch, index // 5, index % 5)
        else:
            known = [float(element[key]) for element in self.elements.values() if element[key]]
            low, high = min(known), max(known)
            unit = NUMERIC_FIELDS[key][1]
            suffix = f" {unit}" if unit else ""
            bind_text(self.legend, "setText", f"{low:g}–{high:g}{suffix}" + Message(" · 灰色表示未收录"))
        for number, button in self.buttons.items():
            raw = self.elements[number][key]
            if categories:
                name, color = categories.get(raw, (Message("未收录"), MISSING_COLOR))
                button.color = QColor(color)
                button.value = "" if key == "GroupBlock" else name
                tooltip = name
            elif raw:
                value = float(raw)
                button.color = blend(LOW_COLOR, HIGH_COLOR, (value - low) / (high - low) if high > low else .5)
                button.value = f"{value:.4g}"
                tooltip = raw + suffix
                if key == "AtomicWeight" and number in NO_STANDARD_WEIGHT:
                    tooltip += Message(" Da（代表性同位素质量）")
            else:
                button.color = QColor(MISSING_COLOR)
                button.value = "—"
                tooltip = Message("未收录")
            button.setToolTip(f"{button.accessibleName()}\n{self.properties.currentText()} · {display(tooltip)}")
            button.update()

    def filter_elements(self, text):
        query = text.strip().casefold()
        matches = set()
        exact = set()
        for number, element in self.elements.items():
            terms = (str(number), element["Name"].casefold(), element["Symbol"].casefold(),
                     CHINESE_NAMES[number - 1])
            if not query or (terms[0] == query if query.isdecimal() else any(query in term for term in terms[1:])):
                matches.add(number)
            if query and query in terms:
                exact.add(number)
            button = self.buttons[number]
            button.faded = number not in matches
            button.setEnabled(not button.faded)
            button.update()
        self.matches = matches
        bind_text(self.search_status, "setText", (Message("%d 个匹配") % len(matches) if matches else Message("无匹配元素")) if query else "")
        if exact or len(matches) == 1:
            self.select_element(min(exact or matches))

    def select_search_result(self):
        if self.matches and self.selected not in self.matches:
            self.select_element(min(self.matches))

    def select_element(self, number):
        if number not in self.elements:
            return
        self.selected = number
        button = self.buttons[number]
        button.setChecked(True)
        element = self.elements[number]
        row, group = POSITIONS[number]
        period = row if row <= 7 else row - 3
        raw_category = element["GroupBlock"]
        category = CATEGORIES.get(raw_category, (raw_category, ""))[0]
        group_label = Message(" · 第 %d 族") % group if row <= 7 else ""
        self.heading.setText(f"{number}  {button.symbol}  {display(button.name)}")
        bind_text(self.position, "setText", Message("%s · %s%s · %s") % (element["Name"], Message("第 %d 周期") % period, group_label, category))
        for key, (title, value) in self.details.items():
            raw = element[key]
            unit = NUMERIC_FIELDS.get(key, ("", ""))[1]
            if key == "AtomicWeight":
                isotope = number in NO_STANDARD_WEIGHT
                bind_text(title, "setText", Message("代表同位素质量") if isotope else Message("相对原子质量"))
                unit = "Da" if isotope else ""
            elif key == "StandardState":
                raw = STATES.get(raw, (raw, ""))[0]
            elif key == "YearDiscovered" and raw == "Ancient":
                raw = Message("古代已知")
            value.setText(f"{display(raw)} {unit}".strip() if raw else "—")
            value.setToolTip(value.text())

    def refresh_language(self):
        self.update_colors()
        self.select_element(self.selected)

    def show_element(self, number=None):
        if number in self.elements:
            self.search.clear()
            self.select_element(number)
        if self.isMinimized():
            self.setWindowState(self.windowState() & ~Qt.WindowState.WindowMinimized)
        self.show()
        self.raise_()
        self.activateWindow()

    def open_element_source(self):
        QDesktopServices.openUrl(QUrl(f"https://pubchem.ncbi.nlm.nih.gov/element/{self.selected}"))
