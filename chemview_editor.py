"""Plain calculation-file I/O with optional rich-text presentation."""

from contextlib import contextmanager
import re

from PySide6.QtCore import QEvent, QPoint, QPointF, QRectF, QSignalBlocker, QSize, Qt, QTimer
from PySide6.QtGui import (
    QColor, QFont, QIcon, QPainter, QPalette, QPen, QPixmap, QPolygonF, QSyntaxHighlighter, QTextBlockFormat, QTextCharFormat, QTextCursor,
    QTextDocumentFragment, QTextFormat, QTextLength, QTextListFormat, QTextOption,
)
from PySide6.QtWidgets import (
    QApplication, QColorDialog, QFontComboBox, QHBoxLayout, QMenu, QSpinBox,
    QTextEdit, QToolButton, QVBoxLayout, QWidget,
)

from chemview_i18n import Message, add_action, bind_text, display
from chemview_gaussian_errors import is_gaussian_error


PARAGRAPH_RULE = QTextFormat.Property.UserProperty.value + 1


def editor_icon(name):
    pixmap = QPixmap(36, 36)
    pixmap.fill(Qt.GlobalColor.transparent)
    p = QPainter(pixmap)
    p.scale(2, 2)
    p.setRenderHint(QPainter.RenderHint.Antialiasing)
    palette = QApplication.palette()
    ink = palette.color(QPalette.ColorRole.ButtonText)
    p.setPen(QPen(ink, 1.25, Qt.PenStyle.SolidLine, Qt.PenCapStyle.RoundCap, Qt.PenJoinStyle.RoundJoin))

    def line(*points):
        p.drawPolyline(QPolygonF([QPointF(x, y) for x, y in points]))

    glyphs = {"bold": "B", "italic": "I", "underline": "U", "strike": "S",
              "script": "x²", "bigger": "A+", "smaller": "A−", "type": "Aa", "color": "A"}
    if name in glyphs:
        font = QFont("Arial")
        font.setPixelSize(12 if name in {"bold", "italic", "underline", "strike", "color"} else 10)
        font.setBold(name in {"bold", "color"})
        font.setItalic(name == "italic")
        p.setFont(font)
        p.drawText(QRectF(0, 0, 18, 16), Qt.AlignmentFlag.AlignCenter, glyphs[name])
        if name in {"underline", "strike", "color"}:
            y = 8 if name == "strike" else 15
            if name == "color":
                p.setPen(QPen(palette.color(QPalette.ColorRole.Accent), 2))
            line((4, y), (14, y))
    elif name in {"undo", "redo"}:
        if name == "redo":
            p.translate(18, 0)
            p.scale(-1, 1)
        line((6, 4), (2, 8), (6, 12))
        line((2, 8), (11, 8), (14, 9), (16, 12), (16, 14))
    elif name == "clipboard":
        p.drawRoundedRect(QRectF(4, 4, 11, 12), 1, 1)
        p.setBrush(palette.color(QPalette.ColorRole.Button))
        p.drawRoundedRect(QRectF(6, 2, 7, 4), 1, 1)
        line((7, 9), (12, 9))
        line((7, 12), (12, 12))
    elif name == "brush":
        p.drawRoundedRect(QRectF(2, 3, 11, 5), 1, 1)
        line((13, 5), (16, 5), (16, 10), (8, 10), (8, 15))
        line((7, 15), (9, 15))
    elif name in {"list", "align", "indent-in", "indent-out", "spacing"}:
        starts = {"list": [6] * 3, "align": [2, 2, 2], "spacing": [8] * 3,
                  "indent-in": [2, 6, 2], "indent-out": [2, 6, 2]}
        stops = [16, 13, 16] if name == "align" else [16] * 3
        for y, start, end in zip((4, 9, 14), starts[name], stops):
            line((start, y), (end, y))
        if name == "list":
            for y in (4, 9, 14):
                p.drawEllipse(QPointF(2.7, y), .6, .6)
        elif name in {"indent-in", "indent-out"}:
            if name == "indent-in":
                line((2, 7), (4.2, 9), (2, 11))
            else:
                line((4.2, 7), (2, 9), (4.2, 11))
        elif name == "spacing":
            line((4, 3), (4, 15))
            line((2, 5), (4, 3), (6, 5))
            line((2, 13), (4, 15), (6, 13))
    elif name == "paragraph":
        font = QFont("Arial")
        font.setPixelSize(14)
        p.setFont(font)
        p.drawText(QRectF(0, 0, 18, 18), Qt.AlignmentFlag.AlignCenter, "¶")
    elif name == "export":
        line((10, 2), (4, 2), (4, 16), (14, 16), (14, 10))
        line((8, 8), (16, 8))
        line((13, 5), (16, 8), (13, 11))
    p.end()
    pixmap.setDevicePixelRatio(2)
    return QIcon(pixmap)


class LineNumberArea(QWidget):
    def __init__(self, editor):
        super().__init__(editor)
        self.editor = editor

    def sizeHint(self):
        return QSize(self.editor.line_number_width(), 0)

    def paintEvent(self, event):
        self.editor.paint_line_numbers(event)


class GaussianErrorHighlighter(QSyntaxHighlighter):
    def __init__(self, document):
        super().__init__(document)
        self.error_format = QTextCharFormat()
        self.error_format.setForeground(QColor("#9c1425"))
        self.error_format.setBackground(QColor("#fff0f1"))

    def highlightBlock(self, text):
        if is_gaussian_error(text):
            self.setFormat(0, self.currentBlock().length() - 1, self.error_format)


class CodeEditor(QTextEdit):
    def __init__(self):
        super().__init__()
        self._revision = 0
        self._document_revision = None
        self._plain = self._saved_plain = ""
        self._pending_plain = None
        self._highlight_gaussian = False
        self._error_highlighter = None
        self.setAcceptRichText(False)
        self.setLineWrapMode(QTextEdit.LineWrapMode.NoWrap)
        self.line_number_area = LineNumberArea(self)
        self.document().blockCountChanged.connect(self.update_line_number_width)
        self.document().documentLayout().documentSizeChanged.connect(lambda _: self.line_number_area.update())
        self.verticalScrollBar().valueChanged.connect(lambda _: self.line_number_area.update())
        self.cursorPositionChanged.connect(self.line_number_area.update)
        self.update_line_number_width()

    def plain_revision(self):
        revision = self.document().revision()
        if revision != self._document_revision:
            plain = self.toPlainText()
            if plain != self._plain:
                self._plain = plain
                self._revision += 1
            self._document_revision = revision
        return self._revision

    def is_plain_modified(self):
        self.plain_revision()
        return self._plain != self._saved_plain

    def mark_plain_saved(self):
        self.plain_revision()
        self._saved_plain = self._plain
        self.document().setModified(False)

    def setPlainText(self, text):
        self._pending_plain = None
        super().setPlainText(text)
        self._document_revision = None
        self.mark_plain_saved()

    def defer_plain_text(self, text):
        self._pending_plain = text
        if text != self._saved_plain:
            self._revision += 1
        self._plain = self._saved_plain = text
        self._document_revision = self.document().revision()

    def toPlainText(self):
        return self._pending_plain if self._pending_plain is not None else super().toPlainText()

    def prepare_text(self):
        if self._pending_plain is not None:
            self.setPlainText(self._pending_plain)

    def set_gaussian_log(self, enabled):
        self._highlight_gaussian = enabled
        if self.isVisible():
            self._update_error_highlighter()

    def _update_error_highlighter(self):
        if self._highlight_gaussian and self._error_highlighter is None:
            self._error_highlighter = GaussianErrorHighlighter(self.document())
        elif not self._highlight_gaussian and self._error_highlighter is not None:
            self._error_highlighter.setDocument(None)
            self._error_highlighter.deleteLater()
            self._error_highlighter = None

    def showEvent(self, event):
        if self.isVisible():
            self._update_error_highlighter()
            self.prepare_text()
        super().showEvent(event)

    @contextmanager
    def suspend_layout(self):
        document = self.document()
        enabled = document.isLayoutEnabled()
        if enabled:
            document.setLayoutEnabled(False)
        try:
            yield
        finally:
            if enabled:
                document.setLayoutEnabled(True)

    def line_number_width(self):
        digits = len(str(max(1, self.document().blockCount())))
        return 14 + self.fontMetrics().horizontalAdvance("9") * digits

    def update_line_number_width(self, *_):
        width = self.line_number_width()
        self.setViewportMargins(width, 0, 0, 0)
        rect = self.viewport().geometry()
        self.line_number_area.setGeometry(rect.left() - width, rect.top(), width, rect.height())
        self.line_number_area.update()

    def resizeEvent(self, event):
        super().resizeEvent(event)
        self.update_line_number_width()

    def paint_line_numbers(self, event):
        painter = QPainter(self.line_number_area)
        palette = self.palette()
        painter.fillRect(event.rect(), palette.color(QPalette.ColorRole.AlternateBase))
        painter.setPen(palette.color(QPalette.ColorRole.PlaceholderText))
        painter.setFont(self.font())
        layout = self.document().documentLayout()
        scroll = self.verticalScrollBar().value()
        block = self.cursorForPosition(QPoint(0, max(0, event.rect().top()))).block()
        while block.isValid():
            bounds = layout.blockBoundingRect(block)
            y = int(bounds.top() - scroll)
            if y > event.rect().bottom():
                break
            if block.isVisible() and bounds.bottom() - scroll >= event.rect().top():
                painter.drawText(0, y, self.line_number_area.width() - 5,
                                 self.fontMetrics().height(), Qt.AlignmentFlag.AlignRight,
                                 str(block.blockNumber() + 1))
            block = block.next()

    def paintEvent(self, event):
        super().paintEvent(event)
        painter = QPainter(self.viewport())
        painter.setPen(self.palette().color(QPalette.ColorRole.Mid))
        layout = self.document().documentLayout()
        scroll = self.verticalScrollBar().value()
        block = self.cursorForPosition(QPoint(0, max(0, event.rect().top() - 8))).block()
        while block.isValid():
            bounds = layout.blockBoundingRect(block)
            if bounds.top() - scroll > event.rect().bottom():
                break
            if block.blockFormat().boolProperty(PARAGRAPH_RULE):
                y = round(bounds.bottom() - scroll + 2)
                painter.drawLine(5, y, self.viewport().width() - 6, y)
            block = block.next()

    def formatted_html(self):
        document = self.document()
        rules = []
        block = document.begin()
        while block.isValid():
            if block.blockFormat().boolProperty(PARAGRAPH_RULE):
                rules.append(block.blockNumber())
            block = block.next()
        if not rules:
            return document.toHtml()
        snapshot = document.clone()
        rule = QTextBlockFormat()
        rule.setProperty(QTextFormat.Property.BlockTrailingHorizontalRulerWidth,
                         QTextLength(QTextLength.Type.PercentageLength, 100))
        for number in reversed(rules):
            cursor = QTextCursor(snapshot.findBlockByNumber(number))
            cursor.movePosition(QTextCursor.MoveOperation.EndOfBlock)
            cursor.insertBlock(rule, QTextCharFormat())
        return snapshot.toHtml()

    def centerCursor(self):
        self.ensureCursorVisible()
        bar = self.verticalScrollBar()
        bar.setValue(bar.value() + self.cursorRect().center().y() - self.viewport().height() // 2)


class EditorToolbar(QWidget):
    def __init__(self, editor, export_html):
        super().__init__()
        self.editor = None
        self.sample_format = None
        self.icon_buttons = []
        self.setObjectName("editorTools")
        root = QVBoxLayout(self)
        root.setContentsMargins(0, 0, 0, 0)
        root.setSpacing(5)
        characters = QHBoxLayout()
        paragraphs = QHBoxLayout()
        characters.setSpacing(5)
        paragraphs.setSpacing(5)
        root.addLayout(characters)
        root.addLayout(paragraphs)

        self.button(characters, "undo", Message("撤销"), lambda: self.editor.undo())
        self.button(characters, "redo", Message("重做"), lambda: self.editor.redo())
        edit = self.menu(characters, "clipboard", Message("剪贴板", "Clipboard"))
        for name, slot in ((Message("剪切"), lambda: self.editor.cut()),
                           (Message("复制"), lambda: self.editor.copy()),
                           (Message("粘贴纯文本", "Paste Plain Text"), lambda: self.editor.paste()),
                           (Message("粘贴带格式文本", "Paste Formatted Text"), self.paste_formatted)):
            add_action(edit, name, slot)
        self.painter = self.button(characters, "brush", Message("格式刷", "Format Painter"), self.format_painter)
        self.painter.setCheckable(True)

        self.family = QFontComboBox()
        self.family.setInsertPolicy(QFontComboBox.InsertPolicy.NoInsert)
        self.family.setMinimumContentsLength(11)
        self.family.setSizeAdjustPolicy(QFontComboBox.SizeAdjustPolicy.AdjustToMinimumContentsLengthWithIcon)
        self.family.setMaximumWidth(190)
        bind_text(self.family, "setAccessibleName", Message("文本字体", "Text Font"))
        self.family.activated.connect(
            lambda index: self.character("setFontFamilies", [self.family.itemText(index)]))
        self.family.lineEdit().editingFinished.connect(
            lambda: self.sync_format(self.editor.currentCharFormat()))
        characters.addWidget(self.family)
        self.size = QSpinBox()
        self.size.setRange(6, 96)
        self.size.setSuffix(" pt")
        self.size.setKeyboardTracking(False)
        bind_text(self.size, "setAccessibleName", Message("文本字号", "Text Size"))
        self.size.valueChanged.connect(lambda size: self.character("setFontPointSize", size))
        characters.addWidget(self.size)
        self.button(characters, "smaller", Message("缩小文本字号", "Decrease Text Size"), lambda: self.size.stepDown())
        self.button(characters, "bigger", Message("增大文本字号", "Increase Text Size"), lambda: self.size.stepUp())

        self.toggles = []
        styles = (
            ("bold", Message("加粗", "Bold"), "setFontWeight", QFont.Weight.Bold.value, QFont.Weight.Normal.value),
            ("italic", Message("斜体", "Italic"), "setFontItalic", True, False),
            ("underline", Message("下划线", "Underline"), "setFontUnderline", True, False),
            ("strike", Message("删除线", "Strikethrough"), "setFontStrikeOut", True, False),
        )
        for caption, name, setter, enabled, disabled in styles:
            button = self.button(characters, caption, name,
                                 lambda checked, key=setter, on=enabled, off=disabled:
                                 self.character(key, on if checked else off))
            button.setCheckable(True)
            self.toggles.append(button)
        script = self.menu(characters, "script", Message("上标／下标", "Script"))
        for name, position in (
            (Message("上标", "Superscript"), QTextCharFormat.VerticalAlignment.AlignSuperScript),
            (Message("下标", "Subscript"), QTextCharFormat.VerticalAlignment.AlignSubScript),
            (Message("正常位置", "Normal Position"), QTextCharFormat.VerticalAlignment.AlignNormal),
        ):
            add_action(script, name, lambda checked=False, value=position: self.character("setVerticalAlignment", value))
        colors = self.menu(characters, "color", Message("颜色与格式", "Color and Format"))
        add_action(colors, Message("文字颜色…", "Text Color…"), lambda: self.pick_color("setForeground", QColor("#234c87")))
        add_action(colors, Message("文本高亮…", "Text Highlight…"), lambda: self.pick_color("setBackground", QColor("#fff3a6")))
        add_action(colors, Message("文字轮廓…", "Text Outline…"), self.outline)
        typography = self.menu(characters, "type", Message("字符", "Characters"))
        for name, mode in ((Message("显示为大写", "Uppercase Display"), QFont.Capitalization.AllUppercase),
                           (Message("显示为小写", "Lowercase Display"), QFont.Capitalization.AllLowercase),
                           (Message("原始大小写", "Original Capitalization"), QFont.Capitalization.MixedCase)):
            add_action(typography, name, lambda checked=False, value=mode: self.character("setFontCapitalization", value))
        typography.addSeparator()
        for name, spacing_value in ((Message("紧密字距", "Tight Spacing"), 92),
                                    (Message("正常字距", "Normal Spacing"), 100),
                                    (Message("宽松字距", "Loose Spacing"), 112)):
            add_action(typography, name, lambda checked=False, value=spacing_value: self.letter_spacing(value))
        add_action(colors, Message("清除格式", "Clear Formatting"), self.clear_formatting)
        characters.addStretch(1)

        lists = self.menu(paragraphs, "list", Message("列表", "List"))
        add_action(lists, Message("项目符号", "Bullets"), lambda: self.toggle_list(QTextListFormat.Style.ListDisc))
        add_action(lists, Message("编号", "Numbering"), lambda: self.toggle_list(QTextListFormat.Style.ListDecimal))
        add_action(lists, Message("取消列表", "Remove List"), lambda: self.toggle_list(None))
        self.button(paragraphs, "indent-out", Message("减少缩进", "Decrease Indent"), lambda: self.indent(-1))
        self.button(paragraphs, "indent-in", Message("增加缩进", "Increase Indent"), lambda: self.indent(1))
        align = self.menu(paragraphs, "align", Message("段落对齐", "Alignment"))
        for name, flag in ((Message("左对齐", "Align Left"), Qt.AlignmentFlag.AlignLeft),
                           (Message("居中", "Center"), Qt.AlignmentFlag.AlignHCenter),
                           (Message("右对齐", "Align Right"), Qt.AlignmentFlag.AlignRight),
                           (Message("两端对齐", "Justify"), Qt.AlignmentFlag.AlignJustify)):
            add_action(align, name, lambda checked=False, value=flag: self.block_format("setAlignment", value))
        spacing = self.menu(paragraphs, "spacing", Message("行距", "Line Spacing"))
        for scale in (100, 115, 150, 200):
            add_action(spacing, f"{scale / 100:g}×", lambda checked=False, value=scale:
                       self.block_format("setLineHeight", value, QTextBlockFormat.LineHeightTypes.ProportionalHeight.value))
        more = self.menu(paragraphs, "paragraph", Message("段落工具", "Paragraph Tools"))
        add_action(more, Message("段落底色…", "Paragraph Shading…"),
                   lambda: self.pick_color("setBackground", QColor("#e9f0fb"), paragraph=True))
        add_action(more, Message("从左向右", "Left to Right"),
                   lambda: self.block_format("setLayoutDirection", Qt.LayoutDirection.LeftToRight))
        add_action(more, Message("从右向左", "Right to Left"),
                   lambda: self.block_format("setLayoutDirection", Qt.LayoutDirection.RightToLeft))
        add_action(more, Message("段落下边线", "Paragraph Rule"), self.toggle_rule)
        self.marks = add_action(more, Message("显示格式标记", "Show Formatting Marks"))
        self.marks.setCheckable(True)
        self.marks.toggled.connect(self.show_marks)
        self.wrap = add_action(more, Message("自动换行", "Wrap Lines"))
        self.wrap.setCheckable(True)
        self.wrap.toggled.connect(lambda checked: self.editor.setLineWrapMode(
            QTextEdit.LineWrapMode.WidgetWidth if checked else QTextEdit.LineWrapMode.NoWrap))
        self.button(paragraphs, "export", Message("导出带格式 HTML…", "Export Formatted HTML…"), export_html)
        paragraphs.addStretch(1)

        self.set_editor(editor)

    def set_editor(self, editor):
        if self.editor is editor:
            return
        if self.editor is not None:
            self.painter.setChecked(False)
            self.editor.currentCharFormatChanged.disconnect(self.sync_format)
            self.editor.removeEventFilter(self)
            self.editor.viewport().removeEventFilter(self)
        self.editor = editor
        editor.currentCharFormatChanged.connect(self.sync_format)
        editor.installEventFilter(self)
        editor.viewport().installEventFilter(self)
        with QSignalBlocker(self.wrap), QSignalBlocker(self.marks):
            self.wrap.setChecked(editor.lineWrapMode() == QTextEdit.LineWrapMode.WidgetWidth)
            self.marks.setChecked(bool(editor.document().defaultTextOption().flags() &
                                       QTextOption.Flag.ShowTabsAndSpaces))
        self.sync_format(editor.currentCharFormat())

    def button(self, layout, icon, name, callback=None):
        button = QToolButton()
        button.setToolButtonStyle(Qt.ToolButtonStyle.ToolButtonIconOnly)
        button.setIcon(editor_icon(icon))
        self.icon_buttons.append((button, icon))
        button.setIconSize(QSize(18, 18))
        bind_text(button, "setToolTip", name)
        bind_text(button, "setAccessibleName", name)
        if callback is not None:
            button.clicked.connect(callback)
        layout.addWidget(button)
        return button

    def recolor_icons(self):
        for button, icon in self.icon_buttons:
            button.setIcon(editor_icon(icon))

    def menu(self, layout, icon, name):
        button = self.button(layout, icon, name)
        button.setProperty("menuControl", True)
        button.setPopupMode(QToolButton.ToolButtonPopupMode.InstantPopup)
        menu = QMenu(button)
        button.setMenu(menu)
        return menu

    def sync_format(self, fmt):
        font = fmt.font().resolve(self.editor.font())
        controls = (self.family, self.size, *self.toggles)
        states = [widget.blockSignals(True) for widget in controls]
        self.family.setCurrentFont(font)
        self.size.setValue(font.pointSize() if font.pointSize() > 0 else self.editor.font().pointSize())
        for button, value in zip(self.toggles, (font.bold(), font.italic(), font.underline(), font.strikeOut())):
            button.setChecked(value)
        for widget, before in zip(controls, states):
            widget.blockSignals(before)

    def character(self, setter, value):
        fmt = QTextCharFormat()
        getattr(fmt, setter)(value)
        if not self.editor.textCursor().hasSelection():
            self.editor.mergeCurrentCharFormat(fmt)
            return
        # Let Qt coalesce layout and scrollbar updates for a large selection.
        with self.editor.suspend_layout():
            self.editor.mergeCurrentCharFormat(fmt)

    def letter_spacing(self, value):
        fmt = QTextCharFormat()
        fmt.setFontLetterSpacingType(QFont.SpacingType.PercentageSpacing)
        fmt.setFontLetterSpacing(value)
        self.editor.mergeCurrentCharFormat(fmt)

    def block_format(self, setter, *values):
        fmt = QTextBlockFormat()
        getattr(fmt, setter)(*values)
        self.editor.textCursor().mergeBlockFormat(fmt)

    def selected_blocks(self, cursor):
        block = cursor.document().findBlock(cursor.selectionStart())
        end = max(cursor.selectionStart(), cursor.selectionEnd() - 1)
        while block.isValid() and block.position() <= end:
            yield block
            block = block.next()

    def indent(self, step):
        cursor = self.editor.textCursor()
        cursor.beginEditBlock()
        for block in self.selected_blocks(cursor):
            fmt = QTextBlockFormat()
            fmt.setIndent(max(0, block.blockFormat().indent() + step))
            QTextCursor(block).mergeBlockFormat(fmt)
        cursor.endEditBlock()

    def toggle_list(self, style):
        cursor = self.editor.textCursor()
        current = cursor.currentList()
        if style is not None and (current is None or current.format().style() != style):
            cursor.createList(style)
            return
        cursor.beginEditBlock()
        for block in self.selected_blocks(cursor):
            listing = QTextCursor(block).currentList()
            if listing is not None:
                listing.remove(block)
        cursor.endEditBlock()

    def toggle_rule(self):
        cursor = self.editor.textCursor()
        enabled = not cursor.blockFormat().boolProperty(PARAGRAPH_RULE)
        cursor.beginEditBlock()
        for block in self.selected_blocks(cursor):
            fmt = block.blockFormat()
            fmt.setProperty(PARAGRAPH_RULE, enabled)
            if enabled:
                fmt.setBottomMargin(max(6.0, fmt.bottomMargin()))
            QTextCursor(block).setBlockFormat(fmt)
        cursor.endEditBlock()

    def clear_formatting(self):
        cursor = self.editor.textCursor()
        cursor.beginEditBlock()
        self.toggle_list(None)
        cursor.setBlockFormat(QTextBlockFormat())
        self.editor.setCurrentCharFormat(QTextCharFormat())
        cursor.endEditBlock()

    def format_painter(self, checked):
        cursor = self.editor.textCursor()
        self.sample_format = (cursor.charFormat(), cursor.blockFormat()) if checked else None

    def eventFilter(self, source, event):
        if self.sample_format is not None and (
                event.type() == QEvent.Type.MouseButtonRelease or
                (event.type() == QEvent.Type.KeyRelease and event.key() == Qt.Key.Key_Shift)):
            QTimer.singleShot(0, self.apply_format_brush)
        return super().eventFilter(source, event)

    def apply_format_brush(self):
        cursor = self.editor.textCursor()
        if self.sample_format is None or not cursor.hasSelection():
            return
        char, block = self.sample_format
        self.sample_format = None
        self.painter.setChecked(False)
        cursor.beginEditBlock()
        cursor.setCharFormat(char)
        block.clearProperty(QTextBlockFormat.Property.ObjectIndex)
        cursor.mergeBlockFormat(block)
        cursor.endEditBlock()

    def pick_color(self, setter, initial, *, paragraph=False):
        color = QColorDialog.getColor(initial, self, display(Message("选择颜色", "Choose Color")))
        if color.isValid():
            apply = self.block_format if paragraph else self.character
            apply(setter, color)

    def outline(self):
        color = QColorDialog.getColor(QColor("#223c65"), self, display(Message("轮廓颜色", "Outline Color")))
        if color.isValid():
            self.character("setTextOutline", QPen(color, 0.7))

    def show_marks(self, checked):
        doc = self.editor.document()
        option = doc.defaultTextOption()
        flags = QTextOption.Flag.ShowTabsAndSpaces | QTextOption.Flag.ShowLineAndParagraphSeparators
        option.setFlags(option.flags() | flags if checked else option.flags() & ~flags)
        doc.setDefaultTextOption(option)

    def paste_formatted(self):
        data = QApplication.clipboard().mimeData()
        if data is None or not data.hasHtml() or not data.hasText() or re.search(
                r"<\s*(?:img|object|iframe|svg|embed|table)\b", data.html(), re.I):
            self.editor.paste()
            return
        self.editor.textCursor().insertFragment(QTextDocumentFragment.fromHtml(data.html()))

