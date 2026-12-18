"""Build a print-ready HTML manual from the Markdown source."""

from pathlib import Path
import base64
import html
import re

import markdown

HERE = Path(__file__).resolve().parent
SOURCE = HERE / "ChemView_使用说明书.md"
TARGET = HERE / "ChemView_使用说明书.html"
ICON = HERE.parent.parent / "chemview_1024.png"
ICON_URI = "data:image/png;base64," + base64.b64encode(ICON.read_bytes()).decode("ascii")

CSS = r"""
:root {
  --ink: #1a1a1a;
  --muted: #4d4d4d;
  --accent: #1f3a5f;
  --line: #b9c1c9;
  --paper: #ffffff;
}
* { box-sizing: border-box; }
html { scroll-behavior: smooth; }
body {
  margin: 0;
  font-family: "SimSun", "Songti SC", "Times New Roman", serif;
  color: var(--ink);
  background: #ececec;
  font-size: 15px;
  line-height: 1.8;
}
.page {
  max-width: 900px;
  margin: 24px auto;
  padding: 42px 56px 54px;
  background: var(--paper);
}
.cover {
  min-height: 880px;
  display: flex;
  flex-direction: column;
  justify-content: center;
  text-align: center;
  page-break-after: always;
  border-bottom: 1px solid var(--line);
}
.cover .logo { width: 88px; height: 88px; display: block; margin: 0 auto 22px; }
.cover .kicker {
  letter-spacing: .22em;
  color: var(--accent);
  font-size: 12px;
  font-weight: 700;
  margin-bottom: 22px;
}
.cover h1 {
  font-family: "SimHei", "Microsoft YaHei", sans-serif;
  font-size: 38px;
  line-height: 1.3;
  margin: 0 0 14px;
  color: var(--accent);
}
.cover .subtitle { font-size: 17px; color: var(--muted); margin-bottom: 20px; }
.cover .verification-note {
  max-width: 620px;
  margin: 0 auto 28px;
  padding: 10px 16px;
  border-left: 4px solid #a36313;
  background: #fff4df;
  color: #432a0c;
  font-family: "Microsoft YaHei", sans-serif;
  font-size: 15px;
  font-weight: 700;
  text-align: left;
}
.cover .meta {
  max-width: 500px;
  margin: 0 auto;
  text-align: left;
  border-top: 1px solid var(--line);
  border-bottom: 1px solid var(--line);
  padding: 18px 26px;
  font-size: 14px;
}
.cover .meta div { padding: 4px 0; }
.cover .footnote { margin-top: 48px; font-size: 12px; color: var(--muted); }
.toc {
  border-bottom: 1px solid var(--line);
  padding: 0 0 30px;
  margin: 0 0 40px;
  page-break-after: always;
}
.toc h2 { margin-top: 0; border-top: none; page-break-before: auto; break-before: auto; }
.toc ol { list-style: none; padding-left: 0; margin: 0; }
.toc li { margin: 4px 0; }
.toc li.level-3 { padding-left: 24px; font-size: 14px; color: var(--muted); }
.toc a { color: inherit; text-decoration: none; }
.toc a::after {
  content: "";
  display: inline-block;
  border-bottom: 1px dotted #9aa3ac;
  width: 100%;
  margin: 0 6px 4px 8px;
}
h1, h2, h3, h4 {
  color: var(--accent);
  font-family: "SimHei", "Microsoft YaHei", sans-serif;
  font-weight: 700;
  line-height: 1.45;
}
h1 { font-size: 28px; border-bottom: 2px solid var(--accent); padding-bottom: 10px; }
h2 {
  font-size: 21px;
  margin-top: 42px;
  border-bottom: 1px solid var(--line);
  padding-bottom: 7px;
  break-before: page;
  page-break-before: always;
}
.toc h2 { break-before: auto; page-break-before: auto; }
h3 { font-size: 16px; margin-top: 26px; color: var(--accent); }
h4 { font-size: 15px; margin-top: 20px; }
p { margin: 9px 0; }
a { color: var(--accent); }
strong { color: inherit; }
table {
  width: 100%;
  border-collapse: collapse;
  margin: 14px 0 20px;
  font-size: 13.5px;
  break-inside: avoid;
}
th, td {
  border: none;
  border-top: 1px solid var(--line);
  border-bottom: 1px solid var(--line);
  padding: 7px 10px;
  vertical-align: top;
  text-align: left;
}
th { background: #f0f2f4; color: var(--ink); font-weight: 700; }
pre {
  background: #f5f5f5;
  border: 1px solid var(--line);
  padding: 12px 14px;
  overflow-x: auto;
  font-size: 13px;
  line-height: 1.55;
}
code { font-family: Consolas, "Courier New", monospace; font-size: .93em; color: var(--accent); }
blockquote {
  margin: 14px 0;
  padding: 10px 14px;
  background: #f5f5f5;
  border-left: 3px solid var(--accent);
  color: #333;
}
blockquote p { margin: 0; }
hr { border: none; border-top: 1px solid var(--line); margin: 30px 0; }
ul, ol { padding-left: 24px; }
li { margin: 3px 0; }
.page-header .mark { width: 13px; height: 13px; vertical-align: -3px; margin-right: 7px; }
.page-header {
  position: fixed; top: 0; left: 0; right: 0; height: 24px;
  padding: 4px 56px; font-size: 11px; color: var(--muted);
  background: #fff; border-bottom: 1px solid var(--line);
}
.page-footer {
  position: fixed; bottom: 0; left: 0; right: 0; height: 24px;
  padding: 4px 56px; font-size: 11px; color: var(--muted);
  background: #fff; border-top: 1px solid var(--line);
}
@page { size: A4; margin: 20mm 18mm 18mm 18mm; }
@media print {
  body { background: #fff; font-size: 11.5pt; }
  .page { margin: 0; padding: 0; max-width: none; }
  .page-header, .page-footer { position: fixed; }
  h2 { break-before: page; page-break-before: always; }
  a { text-decoration: none; }
  pre, table, blockquote { break-inside: avoid; }
}
"""


def split_source(text):
    lines = text.splitlines()
    title = lines[0].lstrip("# ").strip()
    idx = next(i for i, line in enumerate(lines) if line.strip() == "---")
    meta_lines = lines[1:idx]
    meta = []
    cover_note = []
    for line in meta_lines:
        line = line.strip()
        if not line:
            continue
        if line.startswith("> "):
            cover_note.append(line[2:])
            continue
        meta.append(line.lstrip("**").rstrip("**"))
    body = "\n".join(lines[idx + 1:])
    return title, " ".join(cover_note), meta, body


def build_toc(body_html):
    headings = re.findall(r'<h([23]) id="([^"]+)">(.*?)</h\1>', body_html, re.S)
    items = []
    for level, anchor, raw in headings:
        text = re.sub(r"<[^>]+>", "", raw)
        text = html.unescape(text).strip()
        items.append((level, anchor, text))
    if not items:
        return ""
    out = ['<nav class="toc"><h2>目录</h2><ol>']
    for level, anchor, text in items:
        cls = "level-3" if level == "3" else "level-2"
        out.append(f'<li class="{cls}"><a href="#{anchor}">{text}</a></li>')
    out.append("</ol></nav>")
    return "\n".join(out)


def main():
    raw = SOURCE.read_text(encoding="utf-8")
    title, cover_note, meta, body = split_source(raw)
    body_html = markdown.markdown(
        body,
        extensions=["tables", "fenced_code", "toc", "attr_list", "sane_lists"],
        extension_configs={"toc": {"permalink": False}},
    )
    # Mark chapter headings for print styling.
    body_html = re.sub(r'<h2 id="', '<h2 class="chapter" id="', body_html)
    toc = build_toc(body_html)
    meta_html = "\n".join(f"<div>{line}</div>" for line in meta)
    cover_note_html = (
        f'<p class="verification-note">{html.escape(cover_note)}</p>' if cover_note else ""
    )
    document = f"""<!DOCTYPE html>
<html lang="zh-CN">
<head>
<meta charset="utf-8">
<meta name="viewport" content="width=device-width, initial-scale=1">
<title>{title}</title>
<style>{CSS}</style>
</head>
<body>
<div class="page-header"><img class="mark" src="{ICON_URI}" alt="ChemView">ChemView 使用说明书 · 1.0.01 · 2026-12-02</div>
<div class="page-footer">ChemView 使用说明书 · 分子结构与量子化学计算结果可视化</div>
<main class="page">
<section class="cover">
  <img class="logo" src="{ICON_URI}" alt="ChemView 图标">
  <div class="kicker">CHEMVIEW · TECHNICAL MANUAL</div>
  <h1>{title}</h1>
  <div class="subtitle">分子结构与量子化学计算结果的可视化分析</div>
  {cover_note_html}
  <div class="meta">{meta_html}</div>
  <div class="footnote">依据 Gaussian Help、Chemcraft Help 与 ChemView 源码编写<br>在浏览器中打开后，使用“打印 → 另存为 PDF”生成 PDF 文件</div>
</section>
{toc}
<article>
{body_html}
</article>
</main>
</body>
</html>
"""
    TARGET.write_text(document, encoding="utf-8")
    print(TARGET)


if __name__ == "__main__":
    main()
