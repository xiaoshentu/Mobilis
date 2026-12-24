# -*- coding: utf-8 -*-
"""Command reference generated from the parser (tools/gen_cli_docs.py): complete, in both languages, up to date."""
import os
import subprocess
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT / "tools"))
env = dict(os.environ, PYTHONIOENCODING="utf-8", MPLBACKEND="Agg")


def gen(lang):
    r = subprocess.run([sys.executable, "-c", "import sys; sys.path.insert(0, 'tools'); import gen_cli_docs as g; "
                        f"sys.stdout.reconfigure(encoding='utf-8'); sys.stdout.write(g.generate({lang!r}))"],
                       capture_output=True, text=True, encoding="utf-8", cwd=ROOT, env=dict(env, MOBILIS_LANG=lang))
    assert r.returncode == 0, r.stderr
    return r.stdout


en, zh = gen("en"), gen("zh")
r = subprocess.run([sys.executable, "-c", "import sys; sys.path.insert(0, '.'); from mobility_tool import cli; "
                    "import argparse; ap = cli.build_parser(); "
                    "s = next(a for a in ap._actions if isinstance(a, argparse._SubParsersAction)); "
                    "from mobility_tool.public_text import HIDDEN, OTHER; "      # the public reference leaves these out
                    "pub = lambda a: not OTHER.search(' '.join([*a.option_strings, str(a.default), *map(str, a.choices or [])])); "
                    "print('\\n'.join(n + ' ' + ' '.join(o for a in p._actions if pub(a) for o in a.option_strings "
                    "if o not in ('-h', '--help')) for n, p in s.choices.items() if n not in HIDDEN))"],
                   capture_output=True, text=True, encoding="utf-8", cwd=ROOT, env=dict(env, MOBILIS_LANG="en"))
assert r.returncode == 0, r.stderr
lines = [ln.split() for ln in r.stdout.splitlines() if ln.strip()]
assert len(lines) > 100
for doc in (en, zh):
    for ln in lines:
        name, opts = ln[0], ln[1:]
        assert f'<a id="cmd-{name}"></a>' in doc, name
        block = doc.split(f'<a id="cmd-{name}"></a>', 1)[1].split('<a id="cmd-', 1)[0]
        for o in opts:
            assert f"`{o}`" in block, (name, o)
# every option row has a description in both languages
for doc, lang in ((en, "en"), (zh, "zh")):
    empty = [ln for ln in doc.splitlines() if ln.startswith("| `") and ln.rstrip().endswith("|  |")]
    assert not empty, (lang, empty[:5])
assert "常用命令参考" in zh and "Command reference" in en
assert "| [`reorg-gen`]" in en
# the committed files are what the parser gives
r = subprocess.run([sys.executable, str(ROOT / "tools" / "gen_cli_docs.py"), "--check"], capture_output=True,
                   text=True, encoding="utf-8", cwd=ROOT, env=env)
assert r.returncode == 0, "docs/COMMANDS*.md out of date: run python tools/gen_cli_docs.py\n" + r.stdout + r.stderr
print("ok")
