# ChemView

**计算化学工作台 · 1.0.01 · Windows x64**

[下载 Windows 版 ZIP](https://github.com/MyLa-357/ChemView/archive/refs/heads/windows-1.0.01.zip)　·　[使用说明书](output/manual/ChemView_使用说明书.md)　·　[SI 提取命令行](SI-CLI.md)　·　[第三方组件说明](THIRD_PARTY_NOTICES.md)

ChemView 可以在同一窗口查看分子与晶体结构，对照计算日志、能量曲线和振动模式，并导出结构文件和高清图片。

![使用内置水分子示例查看坐标与三维结构](docs/workbench.png)

## 快速开始

1. 下载上方的 **Windows 版 ZIP**。默认分支 `main` 下的 **Code → Download ZIP** 提供源码，可运行版本在 [Windows 1.0.01](https://github.com/MyLa-357/ChemView/tree/windows-1.0.01)。
2. 将压缩包完整解压到本地文件夹，保留 `ChemView.exe` 旁的 `_internal` 和 `third-party` 目录。双击 `ChemView.exe` 即可启动，无需另装 Python。
3. 点击水分子示例，或直接把文件拖到工作台。可在 **View → Language** 切换界面语言。

如果 Windows 提示缺少 MSVCP140.dll 或 VCRUNTIME140.dll，请安装 [Microsoft Visual C++ v14 x64 运行库](https://learn.microsoft.com/cpp/windows/latest-supported-vc-redist/)。

> 关键几何参数和轨道结论，务必回到原始输出文件交叉核对，别只信渲染图。

## 工作台功能

- **结构查看**　多文件切换、原子标签、氢原子显隐、固定测量、结构叠合与视图保存。
- **结果分析**　能量和收敛曲线、振动动画、IRC 路径、轨道与体数据可视化。
- **晶体与材料**　读取 CIF、VASP、XSF 和含内嵌结构数据的 VESTA 文件。
- **结构助手**　可从文本型 SI 中本地提取坐标。经校验和人工确认后导出 XYZ、Gaussian 输入文件或 Slurm 脚本。
- **配体检索**　附带 tmcinvdes·配体初筛库，包含 2,086 条记录。

## 从源码运行

在 Windows x64 上安装 Python 3.13，在 `main` 分支项目根目录运行以下 PowerShell 命令。

```powershell
py -3.13 -m venv .venv
.\.venv\Scripts\python.exe -m pip install -r requirements-build.txt
.\.venv\Scripts\python.exe tests\smoke.py
.\.venv\Scripts\python.exe chemview_app.py
```

仅运行主程序可安装 `requirements.txt` 中的依赖。仓库已包含离线说明书和程序数据库，无需重新生成。重建配体库的辅助脚本另需 RDKit 和原始筛选数据。

## 构建 Windows 目录版

```powershell
.\.venv\Scripts\python.exe output\manual\build_html.py
.\.venv\Scripts\python.exe -m PyInstaller ChemView.spec
Copy-Item -LiteralPath 'third-party','THIRD_PARTY_NOTICES.md','发布前核查.md' -Destination 'dist\ChemView' -Recurse -Force
```

构建产物位于 `dist\ChemView`。请保留完整目录。已打包的 1.0.01 版本及其校验信息见 [Windows 分支](https://github.com/MyLa-357/ChemView/tree/windows-1.0.01)。

## 可选功能和数据范围

- Multiwfn 分析需单独安装 [Multiwfn](http://sobereva.com/multiwfn/)，首次使用时在程序内选择可执行文件。
- SI 本地提取可离线使用。启用 AI 提取前，将 `SI_API_KEY`、`SI_API_BASE` 和 `SI_MODEL` 配置为环境变量。调用接口会向所选服务发送选中页面的文本。
- 仓库不包含个人计算文件、另行导入的配体库、本地模型、用户设置或访问密钥。再分发前请查阅[第三方组件说明](THIRD_PARTY_NOTICES.md)和[发布前核查](发布前核查.md)。
