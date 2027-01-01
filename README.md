# ChemView

**计算化学工作台 · 2.0.0 · Windows x64**

[下载 Windows 版 ZIP](https://github.com/MyLa-357/ChemView/archive/refs/heads/windows-2.0.0.zip)　·　[使用说明书](output/manual/ChemView_使用说明书.md)　·　[SI 提取命令行](SI-CLI.md)　·　[第三方组件说明](THIRD_PARTY_NOTICES.md)

ChemView 可以在同一窗口查看分子与晶体结构，对照计算日志、能量曲线和振动模式，并导出结构文件和高清图片。

![ChemView 欢迎页与工具栏](docs/workbench.png)

## 2.0.0 更新内容

- **替换原子**　在结构图中选择一个或多个原子，点击「替换原子」，从周期表选新元素。预览后在新标签页打开，保留原子顺序和坐标。新结构尚未优化，需重新确认总电荷与自旋多重度。[图解步骤](output/manual/ChemView_使用说明书.md#lig)
- **识别与替换配体**　单击配体可淡化其他片段并突出金属中心。双击识别结果行，选择新配体，核对供体和配位位点，比较候选后在新标签页打开。详见[说明书第 5 章](output/manual/ChemView_使用说明书.md#lig)。
- **稀土数据库**　公开版直接打开「结构与导入」，在同一窗口检索、预览或批量导入结构。小窗口下，配体来源保留在右侧参数区。
- **多步日志**　对 Gaussian 的 Freq 后接 Stable 或 NBO 的任务，频率页保留前序振动表和原文位置。热化学数据按任务段区分。
- **批量计算管理**　按 Ctrl+Shift+M 筛选日志、查看虚频、记录几何参数、导出 Excel，或重置当前批次。
- **结构和绘图**　支持配位环境分析、配体替换初筛、轨道配色、结构拼版、反应路径和振动动画导出。
- **个人配体库**　从本地文件、文件夹或公开 GitHub 仓库选择数据，命名后导入。可直接在「替换配体」窗口选用有三维坐标的记录。[导入指南与示例](output/manual/ChemView_使用说明书.md#catalog)
- **帮助**　按 F1 打开新版离线说明书。也可以在 GitHub 阅读[完整的 14 章使用说明](output/manual/ChemView_使用说明书.md)。

## 快速开始

1. 下载上方的 **Windows 版 ZIP**。默认分支 `main` 下的 **Code → Download ZIP** 提供源码，可运行版本在 [Windows 2.0.0](https://github.com/MyLa-357/ChemView/tree/windows-2.0.0)。
2. 将压缩包完整解压到本地文件夹，保留 `ChemView.exe` 旁的 `_internal`、`third-party` 和 `model` 目录。双击 `ChemView.exe` 即可启动，无需另装 Python。
3. 点击水分子示例，或直接把文件拖到工作台。可在 **View → Language** 切换界面语言。

如果 Windows 提示缺少 MSVCP140.dll 或 VCRUNTIME140.dll，请安装 [Microsoft Visual C++ v14 x64 运行库](https://learn.microsoft.com/cpp/windows/latest-supported-vc-redist/)。

> 关键几何参数和轨道结论，务必回到原始输出文件交叉核对，别只信渲染图。

## 示例与模板

[model 目录](model/) 随源码和 Windows 版一同提供。可以将下面的示例拖到工作台中打开。

| 想查看的内容 | 示例文件 |
|---|---|
| 水分子的三维结构 | [HOH.xyz](model/templates/xyz/HOH.xyz) |
| 配体识别与替换 | [Fe(CN)₆ 示例](model/Fe%28CN%296_3-.gjf) |
| 苯的波函数 | [benzene.fch](model/benzene.fch) |
| IRC 反应路径 | [DA_IRC.out](model/IRC/DA_IRC.out) |

[模板清单](model/templates/README.txt)列出了 13 个小分子的来源、分子式和电荷。模板中的 CIF、POSCAR 与 XSF 使用人为设置的 25 Å 立方晶胞，仅供导入测试。GJF 是未运行的示例输入。

Multiwfn 示例中的脚本和辅助工具供手动使用。浏览结构无需运行这些文件。来源及引用要求见[第三方组件说明](THIRD_PARTY_NOTICES.md)。

## 工作台功能

- **结构查看**　多文件切换、原子标签、氢原子显隐、固定测量、结构叠合与视图保存。
- **结果分析**　能量和收敛曲线、振动动画、IRC 路径、轨道与体数据可视化。连续拖动等值面滑块时，程序保留最新设置，在后台更新网格。导出使用最后选定的数值。
- **Multiwfn 工作台**　在「工具 → Multiwfn 工作台」中切换「一键分析」与「手动分析」。手动模式可以按编号或关键词筛选菜单，切换时保留任务和输入文件。
- **晶体与材料**　读取 CIF、VASP、XSF 和含内嵌结构数据的 VESTA 文件。
- **结构助手**　可从文本型 SI 中本地提取坐标。经校验和人工确认后导出 XYZ、Gaussian 输入文件或 Slurm 脚本。
- **配体检索**　点击主界面的「稀土数据库」进入。附带 tmcinvdes·配体初筛库的 2,086 条记录，支持搜索、三维预览和批量导入。

## 一键分析

![Multiwfn 工作台中的八项分析和手动分析入口](docs/analysis.png)

| 任务 | 所需输入 |
|---|---|
| 重组能 | 两个电荷态在两种几何构型下的四份单点能结果 |
| UV-Vis、IR / Raman | 包含对应激发态或振动信息的计算输出 |
| 分子平面性 | 带有原子坐标的结构文件 |
| 静电势定量、反应位点预测、轨道图与能级、静电势着色图 | 按任务选择波函数文件或多电荷态结果 |

每个任务生成独立的结果目录。打开「完整报告」查看数据、图片和警告。输入要求、外部工具和示例见工作台中的「使用说明」与[说明书第 9 章](output/manual/ChemView_使用说明书.md)。

<details>
<summary>查看配体库的检索、三维预览和导入界面</summary>

![按编号查询配体与查看结构参数](docs/library.png)

</details>

## 从源码运行

在 Windows x64 上安装 Python 3.13，在 `main` 分支项目根目录运行以下 PowerShell 命令。

```powershell
py -3.13 -m venv .venv
.\.venv\Scripts\python.exe -m pip install -r requirements-build.txt
.\.venv\Scripts\python.exe tests\smoke.py
.\.venv\Scripts\python.exe tests\test_updates.py
.\.venv\Scripts\python.exe chemview_app.py
```

调试时可在源码目录运行 `python chemview_app.py --self-test`，打包后可用 `ChemView.exe --self-test`，测试报告保存到系统临时目录。

仅运行主程序可安装 `requirements.txt` 中的依赖。仓库已包含离线说明书和程序数据库，无需重新生成。重建配体库的辅助脚本另需 RDKit 和原始筛选数据。

## 构建 Windows 目录版

```powershell
.\.venv\Scripts\python.exe output\manual\build_html.py
.\.venv\Scripts\python.exe -m PyInstaller ChemView.spec
Copy-Item -LiteralPath 'model','third-party','THIRD_PARTY_NOTICES.md','发布前核查.md' -Destination 'dist\ChemView' -Recurse -Force
```

构建产物位于 `dist\ChemView`。请保留完整目录。已打包的 2.0.0 版本及其校验信息见 [Windows 分支](https://github.com/MyLa-357/ChemView/tree/windows-2.0.0)。

说明书源文件为 [template.html](output/manual/template.html)。更新说明或截图后，运行上述第一条命令同时生成 GitHub 阅读版和离线 HTML。

## 可选功能和数据范围

- 需要外部分析时单独安装 [Multiwfn](http://sobereva.com/multiwfn/)，首次使用时在程序内选择可执行文件。转换 CHK 时需要 Gaussian 的 formchk，使用外部光线追踪时还需要 VMD 与 Tachyon。下载包不附带这些程序。
- SI 本地提取可离线使用。启用 AI 提取前，将 `SI_API_KEY`、`SI_API_BASE` 和 `SI_MODEL` 配置为环境变量。调用接口会向所选服务发送选中页面的文本。
- 配体替换支持离线库、已打开结构、模板、文件和粘贴坐标。使用 PubChem 时，点击查询或按回车会把检索词发给 PubChem。候选按配位几何和空间拥挤程度排序，尚未进行能量优化。
- 公开下载包不包含 V5 研究库、第三方角色主题、tmQMg-L 优化结构、个人计算文件、另行导入的配体、本地 AI 模型、用户设置或访问密钥。再分发前请查阅[第三方组件说明](THIRD_PARTY_NOTICES.md)和[发布前核查](发布前核查.md)。

源码保留可选研究页面的接入逻辑，需要另行提供完整的本地研究库资源（入口为项目根目录下的 `rare_earth/index.html`）和匹配版本的 Qt WebEngine。公开 Windows 包仅使用本机结构与导入页面。

[上一版 Windows 1.0.01](https://github.com/MyLa-357/ChemView/tree/windows-1.0.01)
