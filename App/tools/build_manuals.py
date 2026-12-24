"""Rebuild the pages in Manuals from the Markdown documents (needs pandoc). Run after gen_cli_docs.py for a release."""
import html
import re
import subprocess
import sys
from pathlib import Path
from urllib.parse import unquote

APP = Path(__file__).resolve().parents[1]
ROOT = APP.parent
OUT = ROOT / "Manuals"
PAGES = {  # page: (language, title, source)
    "02_Manual_CN": ("zh", "说明书", "docs/USER_MANUAL_zh.md"), "03_Changes_CN": ("zh", "更新记录", "CHANGELOG_zh.md"),
    "04_Manual_EN": ("en", "User manual", "docs/USER_MANUAL.md"), "05_Changes_EN": ("en", "Release notes", "CHANGELOG.md"),
    "06_Reliability": ("zh", "薄膜可靠性案例", "docs/RELIABILITY_221.md"),
    "07_Commands_CN": ("zh", "常用命令与参数", "docs/COMMANDS_zh.md"),
    "08_Commands_EN": ("en", "Command reference", "docs/COMMANDS.md"),
    "10_Tutorials_CN": ("zh", "教程", "docs/tutorials"), "11_Tutorials_EN": ("en", "Tutorials", "docs/tutorials_en")}
NAV = {"zh": (("01_Start", "使用导航"), ("02_Manual_CN", "说明书"), ("10_Tutorials_CN", "教程"), ("03_Changes_CN", "更新记录"),
              ("07_Commands_CN", "命令"), ("09_Start_EN", "English")),
       "en": (("09_Start_EN", "Start"), ("04_Manual_EN", "Manual"), ("11_Tutorials_EN", "Tutorials"),
              ("05_Changes_EN", "Release notes"), ("08_Commands_EN", "Commands"), ("01_Start", "中文"))}


def version():
    return re.search(r'__version__ = "([^"]+)"', (APP / "mobility_tool/__init__.py").read_text(encoding="utf-8"))[1]


def pandoc(text, prefix=""):
    cmd = ["pandoc", "-f", "gfm+gfm_auto_identifiers", "-t", "html", "--wrap=none"] + (["--id-prefix", prefix] if prefix else [])
    return subprocess.run(cmd, input=text, encoding="utf-8", capture_output=True, check=True).stdout


def frame(lang, title, body):
    """Page with the style of the start page and the navigation of its language."""
    style = re.search(r"<style>.*?</style>", (OUT / "01_Start.html").read_text(encoding="utf-8"), re.S)[0]
    v = version()
    nav = "".join(f'<a href="{p}.html">{t}</a>' for p, t in NAV[lang])
    return (f'<!doctype html><html lang="{"zh-CN" if lang == "zh" else "en"}"><head><meta charset="utf-8"><meta name="viewport" '
            f'content="width=device-width,initial-scale=1"><title>{title} · Mobilis {v}</title>{style}</head><body id="top"><nav>'
            f'<b>MOBILIS　{v}</b>{nav}</nav><main>{body}</main><a class="up" href="#top">↑</a></body></html>')


def relink(text, base, lang, inside=None):
    """Links between the documents → pages, other files → their place in the package, missing files → plain text."""
    page = {(APP / src).resolve(): name for name, (_, _, src) in PAGES.items() if src.endswith(".md")}

    def one(m):
        attr, u = m[1], m[2]
        if u.startswith(("#", "http", "mailto:")):
            return m[0]
        f = (base / unquote(u.split("#")[0])).resolve()
        if f in (inside or {}):
            return f'{attr}="#{inside[f]}"'
        for name, (lg, _, src) in PAGES.items():
            if not src.endswith(".md") and f.parent == (APP / src).resolve() and f.suffix == ".md":
                return f'{attr}="{name}.html#{section(f)}"'
        if f in page:
            return f'{attr}="{page[f]}.html"'
        if not f.exists():
            return f'data-missing="{html.escape(u)}"'
        if f.parent == OUT.resolve():
            return f'{attr}="{f.name}"'
        return f'{attr}="../{f.relative_to(ROOT.resolve()).as_posix()}"'
    return re.sub(r'(?<![\w-])(href|src)="([^"]+)"', one, text)


def section(f):
    n = re.match(r"\d\d", f.stem)
    return "t" + n[0] if n else {"README": "overview", "基准与验证": "benchmarks", "命令依赖等级": "command_requirements"}.get(f.stem, f.stem)


def contents(items):
    return ("<details open><summary>目录 / Contents</summary><ol>"
            + "".join(f'<li><a href="#{i}">{t}</a></li>' for i, t in items) + "</ol></details>")


def document(name):
    lang, title, src = PAGES[name]
    p = APP / src
    if p.is_file():
        body = relink(pandoc(p.read_text(encoding="utf-8")), p.parent, lang)
        toc = [(i, re.sub("<[^>]+>", "", t)) for i, t in re.findall(r'<h2 id="([^"]*)">(.*?)</h2>', body, re.S)]
        return frame(lang, title, "<article>" + contents(toc).replace("<details open>", "<details>") + body + "</article>")
    files = sorted(p.glob("*.md"), key=lambda f: (f.stem != "README", not f.stem[0].isdigit(), f.stem))
    inside, toc, out = {f.resolve(): section(f) for f in files}, [], []
    for f in files:
        text = re.sub(r"```mermaid\n.*?```\n", "", f.read_text(encoding="utf-8"), flags=re.S)       # the table repeats it
        text = re.sub(r"\n(An arrow means|箭头表示)[^\n]*(\n[^\n]+)*\n", "\n", text)
        toc.append((section(f), html.escape(re.search(r"^# (.*)$", text, re.M)[1])))
        out.append(f'<article id="{section(f)}" style="margin-bottom:24px">'
                   + relink(pandoc(text, section(f) + "-"), p, lang, inside) + "</article>")
    return frame(lang, title, "<article style='margin-bottom:24px'>" + contents(toc) + "</article>" + "".join(out))


def start(name, lang):
    """Start pages: text kept, version and navigation renewed."""
    p = OUT / (name + ".html")
    s = p.read_text(encoding="utf-8")
    body = re.search(r"<main>(.*)</main>", s, re.S)[1]
    body = re.sub(r"Mobilis \d+\.\d+\.\d+", "Mobilis " + version(), body)
    return frame(lang, "使用导航" if lang == "zh" else "Start", body)


def main():
    if not (OUT / "01_Start.html").is_file():
        raise SystemExit("Run this from the unpacked package")
    pages = {"01_Start": start("01_Start", "zh"), "09_Start_EN": start("09_Start_EN", "en")}
    pages.update({n: document(n) for n in PAGES})
    for n, s in pages.items():
        (OUT / (n + ".html")).write_text(s, encoding="utf-8")
        print(n, len(s), "links to missing files:", s.count("data-missing"))


if __name__ == "__main__":
    sys.exit(main())
