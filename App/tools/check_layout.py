"""Validate the portable directory layout without launching desktop windows."""
import re
import sys
from pathlib import Path
from urllib.parse import unquote

app=Path(__file__).resolve().parents[1]
root=app.parent
sys.path.insert(0,str(app))
from mobility_tool import gui_domains as G, i18n
from mobility_tool.public_text import OTHER
from mobility_tool.gui import CommandTab

assert [p.name for p in root.iterdir() if p.is_file()]==['Mobilis.bat']
assert len(list((root/'Check').glob('Check_*.bat')))==13
for f in list(root.glob('*.bat'))+list(root.glob('*/*.bat')):
    s=f.read_text()
    if f.parent==root:
        assert '%~dp0App' in s and 'run_gui.py' in s
    else:
        assert r'%~dp0..\App' in s, f
    for target in re.findall(r'(?im)^ *(?:python|"%MOBILIS_RUNTIME%") ([^\s]+\.py)\b',s):
        assert (app/target.replace(chr(92),'/')).is_file(),target
    for tests in re.findall(r'--only ([\w.,]+)',s):
        for t in tests.split(','):
            assert (app/'tests'/t).exists(),t
for f in [*app.glob('*.md'),*(app/'docs').rglob('*.md'),*(root/'Manuals').glob('*.html')]:
    s=f.read_text(encoding='utf8')
    assert not OTHER.search(s),f
    for link in re.findall('(?:href|src)="([^"]+)"',s) if f.suffix=='.html' else []:
        if not link.startswith(('#','http','mailto:')):
            assert (f.parent/unquote(link.split('#')[0])).is_file(),(f,link)
for lang in ('en','zh'):
    i18n.set_lang(lang)
    menu={c for d in G.DOMAINS for c in d.commands}
    subs=CommandTab._subparsers()
    assert set(subs)-{'gui'}==menu
    for text in list(G.LABELS.values())+[s for v,c,s in G.NEWS]+[x.desc for x in G.DOMAINS]+list(G.FIELD_HINTS.values()):
        assert not OTHER.search(i18n.tr(text)),text
    for name,(p,desc) in subs.items():
        assert not OTHER.search(desc or ''),name
        for a in p._actions:
            if a.help!='==SUPPRESS==':
                assert not OTHER.search(str(a.default)+' '+str(a.choices)+' '+str(a.help)), (name,a.dest)
print('Layout, script paths, public text, local HTML links and bilingual menu checks passed')
