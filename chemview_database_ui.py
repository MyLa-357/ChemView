"""Desktop-only presentation for the embedded database and its native catalog."""
from pathlib import Path
import json

from PySide6.QtCore import Qt, QSize, QRect
from PySide6.QtGui import QIcon, QPainter, QPixmap
from PySide6.QtSvg import QSvgRenderer
from PySide6.QtWidgets import (QFrame, QHBoxLayout, QLabel, QToolButton, QVBoxLayout,
                               QSizePolicy, QStyle, QStyleOptionToolButton, QStylePainter)
from chemview_i18n import Message, bind_text, text_widget


NAV = (
    ("match", Message("金属模板", "Metal templates"), "M3 5h18v14H3z M3 10h18M9 5v14M15 10v9M3 14.5h18"),
    ("pnp", Message("PNP 氢化", "PNP hydrides"), "M9 11 5 6m10 5 4-5m-7 9v3 M5 3a2 2 0 1 1-4 0a2 2 0 1 1 4 0 M23 3a2 2 0 1 1-4 0a2 2 0 1 1 4 0 M15 12a3 3 0 1 1-6 0a3 3 0 1 1 6 0 M14 20a2 2 0 1 1-4 0a2 2 0 1 1 4 0"),
    ("library", Message("配体检索", "Ligand evidence"), "M17 10a7 7 0 1 1-14 0a7 7 0 1 1 14 0 M15 15l6 6M7 10h6"),
    ("v5", Message("稀土配体库", "Ligand library"), "M3 6a9 3.5 0 1 1 18 0a9 3.5 0 1 1-18 0 M3 6v12a9 3.5 0 0 0 18 0V6 M3 12a9 3.5 0 0 0 18 0"),
    ("catalog", Message("结构与导入", "Structures & import"), "M3 7h7l2 2h9v11H3zM3 7V4h7l2 3M12 11v6m-3-3 3 3 3-3"),
    ("learn", Message("主动学习", "Active learning"), "M3 3v17h18 M6 15l5-6 4 3 6-8M16 4h5v5"),
    ("xyz", Message("结构换金属", "Replace metal"), "M3 8h17l-4-4M21 16H4l4 4"),
    ("refs", Message("文献与说明", "References"), "M12 6Q7 3 2 5v14q5-2 10 1Q17 17 22 19V5Q17 3 12 6v14"),
)


def icon(path, color):
    svg = f'<svg xmlns="http://www.w3.org/2000/svg" width="24" height="24" viewBox="0 0 24 24"><path d="{path}" fill="none" stroke="{color}" stroke-width="1.65" stroke-linecap="round" stroke-linejoin="round"/></svg>'
    pix = QPixmap(60,60)
    pix.fill(Qt.transparent)
    painter = QPainter(pix)
    QSvgRenderer(svg.encode()).render(painter)
    painter.end()
    pix.setDevicePixelRatio(3)
    return QIcon(pix)


class NavigationButton(QToolButton):
    """Give icons a fixed column, independent of translation length."""
    def __init__(self):
        super().__init__()
        self.setSizePolicy(QSizePolicy.Ignored, QSizePolicy.Fixed)
        self.setFocusPolicy(Qt.StrongFocus)

    def paintEvent(self, event):
        opt = QStyleOptionToolButton()
        self.initStyleOption(opt)
        opt.text, opt.icon = "", QIcon()
        painter = QStylePainter(self)
        painter.drawComplexControl(QStyle.CC_ToolButton, opt)
        compact = self.toolButtonStyle() == Qt.ToolButtonIconOnly
        x = (self.width()-20)//2 if compact else 14
        self.icon().paint(painter, QRect(x,(self.height()-20)//2,20,20),Qt.AlignCenter,
                          QIcon.Normal,QIcon.On if self.isChecked() else QIcon.Off)
        if not compact:
            painter.setPen(opt.palette.buttonText().color())
            painter.drawText(self.rect().adjusted(45,0,-4,0),Qt.AlignVCenter | Qt.AlignLeft,self.text())
        painter.end()


def navigation(host):
    rail = QFrame()
    rail.setObjectName("dbNavigation")
    layout = QVBoxLayout(rail)
    layout.setContentsMargins(10,20,10,14)
    layout.setSpacing(4)
    brand = QHBoxLayout()
    brand.setContentsMargins(10,0,4,14)
    mark = QLabel()
    mark.setPixmap(QIcon(str(Path(__file__).with_name("chemview_1024.png"))).pixmap(32,32))
    brand.addWidget(mark)
    logo = QLabel("ChemView")
    logo.setObjectName("dbBrand")
    brand.addWidget(logo,1)
    layout.addLayout(brand)
    host.nav_buttons = {}
    host.nav_captions = [logo]
    for key, caption, path in NAV:
        if key == "catalog" and not host._catalog_factory:
            continue
        if key in ("match","learn"):
            group = (Message("数据库", "Database") if key=="match" else Message("工具与参考", "Tools and reference"))
            group_label = text_widget(QLabel,group)
            group_label.setObjectName("dbGroup")
            layout.addWidget(group_label)
            host.nav_captions.append(group_label)
        button = text_widget(NavigationButton,caption)
        bind_text(button,"setToolTip",caption)
        bind_text(button,"setAccessibleName",caption)
        button.setToolButtonStyle(Qt.ToolButtonTextBesideIcon)
        button.setObjectName("dbNavItem")
        button.setCheckable(True)
        button.setIconSize(QSize(20,20))
        artwork = icon(path, "#324356")
        artwork.addPixmap(icon(path,"#0067b8").pixmap(20,20),QIcon.Normal,QIcon.On)
        button.setIcon(artwork)
        button.clicked.connect(lambda checked=False, target=key:host.navigate(target))
        layout.addWidget(button)
        host.nav_buttons[key] = button
    layout.addStretch()
    host.import_xyz = text_widget(NavigationButton,Message("打开当前 XYZ","Open current XYZ"))
    host.import_xyz.setObjectName("dbOpen")
    host.import_xyz.setToolButtonStyle(Qt.ToolButtonTextBesideIcon)
    host.import_xyz.setIcon(icon("M5 5h6M5 5v14h14v-6M13 3h8v8M21 3 10 14","white"))
    bind_text(host.import_xyz,"setToolTip",Message("在工作台打开当前 XYZ", "Open the current XYZ in ChemView"))
    host.import_xyz.clicked.connect(host.open_current_xyz)
    layout.addWidget(host.import_xyz)
    host.import_xyz.hide()
    return rail


def install_web_style(page):
    """Apply styles to both offline pages without modifying the source databases."""
    from PySide6.QtWebEngineCore import QWebEngineScript, QWebEngineSettings
    fonts = QWebEngineSettings.FontFamily
    for family in (fonts.StandardFont,fonts.SansSerifFont):
        page.settings().setFontFamily(family,"Microsoft YaHei UI")
    script = QWebEngineScript()
    script.setName("ChemView database presentation")
    script.setInjectionPoint(QWebEngineScript.InjectionPoint.DocumentReady)
    script.setWorldId(QWebEngineScript.ScriptWorldId.ApplicationWorld)
    script.setRunsOnSubFrames(True)
    css = Path(__file__).with_name("chemview_database.css").read_text(encoding="utf8")
    script.setSourceCode("""
    (() => {
        const root = document.documentElement;
        const frame = root.classList.contains('embed');
        if (!frame && !document.getElementById('v5frame')) return;
        root.classList.add(frame ? 'ligands' : 'research');
        const style = document.createElement('style');
        style.textContent = %s;
        document.head.appendChild(style);
        if (!frame) {
            const saved = document.getElementById('starred');
            document.querySelector('#library .exports').prepend(saved);
            document.querySelector('#match h1').textContent = '金属模板匹配';
            document.querySelector('#match .head p').textContent = '选择目标稀土，按配体先例或离子半径筛选过渡金属模板。';
        } else {
            document.querySelector('.title h1').textContent = '稀土配体库';
        }
        window.dispatchEvent(new Event('resize'));
    })();
    """ % json.dumps(css))
    page.scripts().insert(script)
