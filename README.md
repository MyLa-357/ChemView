# ChemView · Windows x64

**2.0.0**　·　[下载完整 ZIP](https://github.com/MyLa-357/ChemView/archive/refs/heads/windows-2.0.0.zip)　·　[使用说明书](https://github.com/MyLa-357/ChemView/blob/main/output/manual/ChemView_使用说明书.md)　·　[程序源码](https://github.com/MyLa-357/ChemView/tree/main)

1. 完整解压到本机。保留同一目录下的 `ChemView.exe`、`_internal`、`third-party` 和 `model`。
2. 双击 `ChemView.exe`，或为它创建桌面快捷方式。不要单独移动 EXE。
3. 在首页打开水分子示例，或把计算文件拖到窗口。按 F1 打开随包提供的[离线说明书](_internal/ChemView_使用说明书.html)。

如缺少运行库，请安装 [Microsoft Visual C++ v14 x64 运行库](https://learn.microsoft.com/cpp/windows/latest-supported-vc-redist/)。桌面程序无需安装 Python。可选的 [SI 命令行工具](SI-CLI/SI-CLI.md) 需要单独的 Python 环境。

> 关键几何参数和轨道结论，务必回到原始输出文件交叉核对，别只信渲染图。

## 示例与模板

打开 [model 文件夹](model/)，将 [HOH.xyz](model/templates/xyz/HOH.xyz)、[benzene.fch](model/benzene.fch) 或 [DA_IRC.out](model/IRC/DA_IRC.out) 拖入工作台，可分别试用结构查看、波函数读取和反应路径分析。

[小分子模板说明](model/templates/README.txt)列出 13 个分子的来源和坐标格式。CIF、POSCAR 和 XSF 中的 25 Å 立方晶胞仅供导入测试。GJF 是未运行的示例输入。

打开结构无需运行示例目录内的脚本或辅助程序。Multiwfn 主程序仍需单独安装，详见[第三方组件说明](THIRD_PARTY_NOTICES.md)。

## 本次更新

- **替换原子**　选中原子，点击「识别配体」旁的「替换原子」，从周期表选择目标元素。支持多选、按序号或同种元素批量替换。请在预览中核对位置，点击「替换并在新标签页打开」。坐标不变，计算前请复核键长、总电荷和自旋多重度。按 F1 查阅第 5 章的图解。
- 在「稀土数据库 → 批量导入配体库」或「替换配体 → 导入库」选择本地数据，或识别公开 GitHub 仓库、子目录和单文件链接。确认后存入本机个人库。二维和配位编码记录不能直接参与三维替换。
- 选中配体后，工作台淡化其余原子并突出金属中心。双击识别结果行即可替换配体，比较不同朝向后在新标签页打开。单齿替换时在「原配位位点」中选择一条连接。详见[说明书第 5 章](https://github.com/MyLa-357/ChemView/blob/main/output/manual/ChemView_使用说明书.md#lig)。
- 新配体可以从库、文件、模板、已打开的结构或粘贴坐标中选择。使用 PubChem 时点击查询或按回车会将检索词发送至 PubChem。自动摆放得到未优化的候选结构，请复核供体、电荷和多重度。
- 在计算管理中批量筛选和重置日志。Gaussian 多段日志可以查看前序频率的对应结构与原文。
- 新增配位环境分析、轨道配色、结构拼版和工作区恢复。帮助菜单提供重新编排的 14 章说明书。

- 「工具 → Multiwfn 工作台」集成八项一键分析和手动交互。计算所需的 Multiwfn、Gaussian 工具或 VMD 等需单独安装。可在工作台内查看「使用说明」。
- 主界面「稀土数据库」直接打开「结构与导入」，提供 2,086 条 tmcinvdes 初筛记录及本机导入功能。公开包不附带 V5 研究库、tmQMg-L 优化库、第三方角色主题或个人数据。说明书第 2 章的扩展研究页面需另行配置。
- 调节三维等值面时在后台更新网格，连续输入时合并计算。导出使用最终设置。

更新旧版本时，请将完整 ZIP 解压到新文件夹，避免将不同版本的程序和运行库混在一起。

## 程序自检

在解压目录的 PowerShell 中运行以下命令。等待程序退出后，在系统临时目录查看最新的 ChemView 自检 JSON 报告。

~~~powershell
Start-Process -FilePath .\ChemView.exe -ArgumentList '--self-test' -Wait
Get-ChildItem "$env:TEMP\ChemView-2.0.0-check-*.json" | Sort-Object LastWriteTime -Descending | Select-Object -First 1 | Get-Content
~~~

## 文件核对

在解压后的文件夹里用 PowerShell 运行 `Get-FileHash .\ChemView.exe -Algorithm SHA256`。ChemView 2.0.0 主程序的 SHA-256 为

```text
3e1ea5d37ba4955ae4642540b9e1f304679d1a6d34d0a2258a78fe21a238e2ff
```

[程序文件校验清单](SHA256SUMS.txt)　·　[第三方组件说明](THIRD_PARTY_NOTICES.md)　·　[发布前核查](发布前核查.md)
