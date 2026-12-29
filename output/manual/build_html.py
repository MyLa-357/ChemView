"""Build the self-contained F1 manual and the GitHub reading copy from the same page."""
from pathlib import Path
import base64
import re

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
DOC = HERE / "ChemView_使用说明书.html"


def embed(match):
    path = (HERE / match[1]).resolve()
    if not path.is_relative_to(ROOT) or path.suffix != ".png":
        raise ValueError(path)
    return 'src="data:image/png;base64,' + base64.b64encode(path.read_bytes()).decode() + '"'


def build():
    page = (HERE / "template.html").read_text(encoding="utf8")
    DOC.write_text(re.sub(r'src="([^"]+\.png)"', embed, page), encoding="utf8", newline="\n")
    chapters = re.findall(
        r'<section id="([^"]+)"><span class="label">(.+?)</span><h2>(.+?)</h2>(.*?)</section>',
        page, flags=re.S)
    if len(chapters) != page.count("<section "):
        raise ValueError("Unexpected chapter layout")
    intro = re.search(r"<main><header.*?</h1>(.*?)</header>", page, re.S)[1]
    intro = intro.replace('<div class="warning">', '> **').replace('</div>', '**')
    md = ["# ChemView 使用说明书", intro.strip().replace("</p>", "</p>\n"), "## 目录"]
    md.append("\n".join(f"- [{name}](#{key})" for key, name, _, _ in chapters))
    for key, name, title, body in chapters:
        body = re.sub(r'<figure><img [^>]*src="([^"]+)"[^>]*><figcaption>(.*?)</figcaption></figure>',
                      r'\n\n![\2](\1)\n\n', body)
        body = re.sub(r'<h3>(.*?)</h3>', r'\n\n### \1\n\n', body)
        body = re.sub(r'(</(?:p|ol|ul|table|pre|blockquote)>)', r'\1\n\n', body)
        body = body.replace('href="QuickAnalysis.html"', 'href="../../QuickAnalysis.html"')
        body = body.replace('<small>', '<p>').replace('</small>', '</p>')
        md.extend([f'<a name="{key}"></a>', f'## {name} · {title}', re.sub(r"\n{3,}", "\n\n", body.strip())])
    DOC.with_suffix(".md").write_text("\n\n".join(md)+"\n",encoding="utf8",newline="\n")


if __name__ == "__main__":
    build()
