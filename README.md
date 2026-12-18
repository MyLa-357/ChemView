# ChemView · Windows x64

**1.0.01**　·　[下载完整 ZIP](https://github.com/MyLa-357/ChemView/archive/refs/heads/windows-1.0.01.zip)　·　[使用说明书](https://github.com/MyLa-357/ChemView/blob/main/output/manual/ChemView_使用说明书.md)　·　[程序源码](https://github.com/MyLa-357/ChemView/tree/main)

1. 完整解压到本机。保留同一目录下的 `ChemView.exe`、`_internal` 和 `third-party`。
2. 双击 `ChemView.exe`，或为它创建桌面快捷方式。不要单独移动 EXE。
3. 在首页打开水分子示例，或把计算文件拖到窗口。程序内置离线说明书。

如缺少运行库，请安装 [Microsoft Visual C++ v14 x64 运行库](https://learn.microsoft.com/cpp/windows/latest-supported-vc-redist/)。桌面程序无需安装 Python。可选的 [SI 命令行工具](SI-CLI/SI-CLI.md) 需要单独的 Python 环境。

> 关键几何参数和轨道结论，务必回到原始输出文件交叉核对，别只信渲染图。

## 文件核对

在解压后的文件夹里用 PowerShell 运行 `Get-FileHash .\ChemView.exe -Algorithm SHA256`。ChemView 1.0.01 主程序的 SHA-256 为

```text
4c34a5ae9c595008a39a5c38e56ce4003221b726589ef5f6a17c5844736ad461
```

[程序文件校验清单](SHA256SUMS.txt)　·　[第三方组件说明](THIRD_PARTY_NOTICES.md)　·　[发布前核查](发布前核查.md)
