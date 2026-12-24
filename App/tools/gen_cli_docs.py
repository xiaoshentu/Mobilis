# -*- coding: utf-8 -*-
"""Generate the command reference from the command-line parser, so that the documentation can never fall behind the
code:  python tools/gen_cli_docs.py            (writes docs/COMMANDS.md and docs/COMMANDS_zh.md)
       python tools/gen_cli_docs.py --check    (exit 1 if the files differ from what the parser gives)

Every command gets: its one-line purpose, the usage line and a table of the options with defaults and allowed
values. The order follows the parser, the language follows MOBILIS_LANG (both files are written)."""
import argparse
import os
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
OUT = {"en": ROOT / "docs" / "COMMANDS.md", "zh": ROOT / "docs" / "COMMANDS_zh.md"}

HEAD = {
    "en": ("# Command reference\n\n"
           "Generated from the command-line parser by `tools/gen_cli_docs.py` — do not edit by hand. "
           "`python -m mobility_tool <command> -h` prints the same information. Chinese: [COMMANDS_zh.md](COMMANDS_zh.md).\n"),
    "zh": ("# 命令参考\n\n"
           "本文件由 `tools/gen_cli_docs.py` 从命令行解析器自动生成，请勿手工修改。"
           "`python -m mobility_tool --lang zh <命令> -h` 显示相同内容。English: [COMMANDS.md](COMMANDS.md)。\n"),
}
LABEL = {"en": ("Commands", "Option", "Default", "Allowed values", "Description", "Usage", "required"),
         "zh": ("命令一览", "选项", "默认值", "可选值", "说明", "用法", "必填")}


def _parser(lang):
    sys.path.insert(0, str(ROOT))
    os.environ["MOBILIS_LANG"] = lang
    from mobility_tool import i18n
    i18n.CLI_LANG = lang
    i18n.set_lang(lang)
    from mobility_tool import cli
    return cli.build_parser()


def _md(text):
    return " ".join(str(text or "").replace("%%", "%").split()).replace("|", "\\|")


def _anchor(name):
    return "cmd-" + name


def _usage(p):
    u = p.format_usage().strip()
    for pre in ("usage: ", "用法: ", "用法："):
        if u.startswith(pre):
            u = u[len(pre):]
    return " ".join(u.split())


def _rows(p):
    rows = []
    for a in p._actions:
        if isinstance(a, (argparse._HelpAction, argparse._VersionAction)):
            continue
        flags = ", ".join(f"`{s}`" for s in a.option_strings) or f"`{a.dest}`"
        default = "" if a.default in (None, argparse.SUPPRESS) or a.option_strings == [] else a.default
        if isinstance(a, argparse._StoreTrueAction):
            default = ""
        choices = ", ".join(str(c) for c in a.choices) if a.choices else ""
        rows.append((flags, _md(default), _md(choices), _md(a.help if a.help != argparse.SUPPRESS else ""),
                     bool(a.required or not a.option_strings)))
    return rows


def generate(lang):
    ap = _parser(lang)
    sub = next(a for a in ap._actions if isinstance(a, argparse._SubParsersAction))
    helps = {c.dest: c.help for c in sub._choices_actions}
    from mobility_tool.public_text import HIDDEN, caption, OTHER, neutral
    from mobility_tool.gui_domains import LABELS
    for n in HIDDEN:
        sub.choices.pop(n,None)
    helps={n:caption(h,LABELS.get(n,n) if lang=="zh" else n.replace("-"," ").capitalize()) for n,h in helps.items()}
    HEAD[lang] = ("# 常用命令参考\n\n在发行包根目录运行 Tools\\MobilisCLI.bat，输入与输出建议使用绝对路径。选项按公开版使用范围列出。\n" if lang=="zh" else "# Command reference\n\nRun Tools\\MobilisCLI.bat from the distribution root. Prefer absolute paths. Options cover the public workflows.\n")
    L = LABEL[lang]
    out = [HEAD[lang], f"## {L[0]}\n"]
    out.append("| | |\n|---|---|")
    for name in sub.choices:
        out.append(f"| [`{name}`](#{_anchor(name)}) | {_md(helps.get(name, ''))} |")
    out.append("")
    for name, p in sub.choices.items():
        out.append(f'<a id="{_anchor(name)}"></a>\n\n### `{name}`\n')
        if helps.get(name):
            out.append(_md(helps[name]) + "\n")
        usage=neutral(_usage(p))
        if not OTHER.search(usage):
            out.append(f"{L[5]}: `{usage}`\n")
        rows = _rows(p)
        if rows:
            out.append(f"| {L[1]} | {L[2]} | {L[3]} | {L[4]} |\n|---|---|---|---|")
            for flags, d, c, h, req in rows:
                if OTHER.search(f"{flags} {d} {c}"):
                    continue
                h=caption(h,"—")
                out.append(f"| {flags}{' (' + L[6] + ')' if req else ''} | {d} | {c} | {h} |")
            out.append("")
    return "\n".join(out).rstrip() + "\n"


def main(argv):
    check = "--check" in argv
    stale = []
    for lang, path in OUT.items():
        # each language in a fresh interpreter: the parser translates its help texts once, at build time
        import subprocess
        r = subprocess.run([sys.executable, "-c", f"import sys; sys.path.insert(0, {str(ROOT / 'tools')!r}); "
                            f"import gen_cli_docs as g; sys.stdout.reconfigure(encoding='utf-8'); "
                            f"sys.stdout.write(g.generate({lang!r}))"],
                           capture_output=True, text=True, encoding="utf-8", cwd=ROOT,
                           env=dict(os.environ, MOBILIS_LANG=lang, PYTHONIOENCODING="utf-8"))
        if r.returncode != 0:
            print(r.stderr)
            return 2
        text = r.stdout
        old = path.read_text(encoding="utf-8") if path.exists() else ""
        if check:
            if old != text:
                stale.append(path.name)
        elif old != text:
            path.write_text(text, encoding="utf-8")
            print(f"wrote {path.relative_to(ROOT)} ({text.count(chr(10))} lines)")
    if check and stale:
        print("out of date (run python tools/gen_cli_docs.py): " + ", ".join(stale))
        return 1
    return 0


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
