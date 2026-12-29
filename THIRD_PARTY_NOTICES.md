# ChemView 第三方许可 / Third-Party Notices

## 运行与适用范围

这是 Windows x64 目录测试包。完整解压后，从 ChemView 目录运行 ChemView.exe。保留同目录的 _internal 和 third-party 文件夹。当前包的公开发布核查见 [发布前核查](发布前核查.md)。

系统需安装 Microsoft Visual C++ v14 x64 Redistributable。若系统提示找不到 MSVCP140.dll 或 VCRUNTIME140.dll，可从 Microsoft 获取运行库。[Microsoft 官方下载说明](https://learn.microsoft.com/cpp/windows/latest-supported-vc-redist/)

## Qt 和 Qt for Python

ChemView 使用 Qt Base、PySide6 Essentials 和 Shiboken 6.12.0。Qt 和绑定库按 LGPLv3 条款使用，著作权归 The Qt Company Ltd. 及相关贡献者。Qt 的中文标准对话框翻译按 BSD 3-Clause 使用。Qt 内含组件的许可和版权归属见上游源码及其中的 LICENSES、版权和归属文件。[Qt 6 许可](https://doc.qt.io/qt-6/licensing.html) · [Qt 翻译文件许可规则](https://contribute.qt-project.org/quips/18/) · [PySide6 Essentials 6.12.0](https://pypi.org/project/PySide6-Essentials/6.12.0/)

This application uses Qt Base, PySide6 Essentials, and Shiboken 6.12.0 under the GNU LGPL version 3. Qt is copyright The Qt Company Ltd. and its contributors. The Qt translation catalog is distributed under the BSD 3-Clause license. License texts are included with links to upstream source. You may replace the LGPL libraries, run the application with compatible modified versions, and reverse engineer the application for debugging modifications to those libraries.

- 许可文本见 [third-party/licenses](third-party/licenses)。对应版本的上游源码见 [Qt Base](https://github.com/qt/qtbase/tree/v6.12.0)、[Qt SVG](https://github.com/qt/qtsvg/tree/v6.12.0)、[Qt 翻译](https://github.com/qt/qttranslations/tree/v6.12.0) 和 [PySide6 与 Shiboken](https://github.com/qt/pyside-setup/tree/v6.12.0)。本仓库未附带这些项目的源码归档。
- 替换库时先退出程序。使用 Windows x64、Python 稳定 ABI 和 Qt 6.12 兼容的构建。Qt DLL、PySide6 绑定和平台插件位于 `_internal/PySide6`，Shiboken 绑定位于 `_internal/shiboken6`。按包中的相对路径替换对应文件，然后重新运行 ChemView.exe。
- Qt 内置中文翻译在 _internal/qtbase_zh_CN.qm。对应源文件位于 qttranslations 源码归档的 translations/qtbase_zh_CN.ts，可用兼容的 Qt Linguist lrelease 生成该翻译文件。[Qt 本地化文档](https://doc.qt.io/qt-6/localization.html)

To use ABI-compatible Windows x64 library replacements, close ChemView and replace the relevant DLLs, extension modules or platform plugins under `_internal/PySide6` and `_internal/shiboken6`. Keep their relative paths and restart ChemView. No signing or hash check by ChemView is required for library replacements.

## Python、NumPy 和生成工具

- CPython 3.13.14 的许可与 Windows 二进制分发条件随包附在 third-party/licenses/Python-LICENSE.txt。NumPy 2.5.5 及其捆绑组件的许可文本保留在 _internal/numpy-2.5.5.dist-info/licenses，包含 OpenBLAS、LAPACK 及 GCC Runtime Library Exception 等公告。[Python 许可](https://docs.python.org/3.13/license.html) · [NumPy 许可](https://numpy.org/doc/stable/license.html)
- PyInstaller 6.22.3 用于构建程序。PyInstaller 的打包例外允许按应用和依赖适用的条款分发生成的程序。[PyInstaller 许可](https://pyinstaller.org/en/stable/license.html)
- NumPy wheel 内的改名 MSVC DLL 随其原组件保留，公开发布前的授权核查见 [发布前核查](发布前核查.md)。[Microsoft 再分发条款说明](https://learn.microsoft.com/cpp/windows/redistributing-visual-cpp-files)

## 晶体解析与配体库

晶体解析使用 [Gemmi 0.7.5](https://github.com/project-gemmi/gemmi/tree/v0.7.5)，采用 MPL 2.0。许可见 [Gemmi-LICENSE.txt](third-party/licenses/Gemmi-LICENSE.txt)。

程序随附的 tmcinvdes·配体初筛库包含 2,086 条筛选记录，相关论文见 [JACS Au, DOI 10.1021/jacsau.5c00242](https://doi.org/10.1021/jacsau.5c00242)。对外分发前需另行核对原始数据的使用条件。

## 数据与外部品牌

中文界面使用 Adobe 思源宋体（Source Han Serif CN），采用 SIL Open Font License 1.1。许可全文随包附在 `_internal/SourceHanSerif-OFL.txt`。[Adobe 官方字体发布页](https://github.com/adobe-fonts/source-han-serif/releases/tag/2.003R)

AI 结构助手从文本型 SI PDF 提取文本使用 pypdf，采用 BSD 3-Clause 许可。许可文件随包附在 _internal/pypdf 的版本元数据目录中。[pypdf 项目](https://github.com/py-pdf/pypdf)

晶体视图的默认元素配色取自 VESTA 3.5.8 的 elements.ini 色表，数据经 matterviz 的 ELEMENT_COLOR_SCHEMES.Vesta（MIT）转写。VESTA 为 K. Momma 与 F. Izumi 的晶体结构可视化程序，颜色数据用于说明默认显示样式，归其权利人所有。[VESTA 官方页](https://jp-minerals.org/vesta/en/) · [matterviz 色表来源](https://github.com/janosh/matterviz/blob/main/src/lib/colors/vesta-colors.json)

离线元素属性来自 NCBI PubChem 元素周期表。使用及再分发需按相应贡献者的数据许可核查。Ptable 按钮指向外部网站。Gaussian、GaussView、ORCA、Ptable 与 Qt 等名称用于说明文件兼容性或来源，各自归其权利人所有。[PubChem 元素周期表](https://pubchem.ncbi.nlm.nih.gov/ptable/) · [PubChem 下载条款](https://pubchem.ncbi.nlm.nih.gov/docs/downloads) · [Ptable 使用说明](https://ptable.com/about/)

## 图像导出

Pillow 13.0.0 用于 GIF 动画与 TIFF 图片导出。[Pillow 许可文本](third-party/licenses/Pillow-LICENSE.txt) · [Pillow 源码](https://github.com/python-pillow/Pillow/tree/13.0.0)

## Multiwfn 工作台

计算由用户自行安装的 Multiwfn 执行。ChemView 启动该程序、转发用户输入，并查看它导出的数据。运行记录和输出放在所选输出根目录的独立子文件夹。

使用 Multiwfn 生成科研结果时，按作者要求引用两篇程序论文。 [Lu 与 Chen，2012](https://doi.org/10.1002/jcc.22885) · [Lu，2024](https://doi.org/10.1063/5.0216272) · [Multiwfn 下载与引用](http://sobereva.com/multiwfn/)


## model 示例与小分子模板

- `model/` 下除 `templates/` 外的 1,104 个文件来自 Multiwfn 2026.12.8 Win64 发行包的 `examples` 目录，保留了原文件名和内容。参阅[随包许可与引用说明](third-party/licenses/Multiwfn-LICENSE.txt)。所附 `IRC/IRCsplit.exe` 是示例辅助程序，同目录有其 Fortran 源文件。ChemView 本身无需运行该程序即可查看结构。
- `model/templates/` 中的 13 个小分子来自 RCSB PDB Chemical Component Dictionary。原始理想坐标的下载链接及各格式的转换说明见[模板清单](model/templates/README.txt)。请注意区分理想坐标、导入测试用晶胞与实际测定的晶体结构。
