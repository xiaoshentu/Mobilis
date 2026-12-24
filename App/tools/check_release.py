"""Reject a public release if its manuals, logs or interface are behind the code."""
import json
import sys
from pathlib import Path
ROOT=Path(__file__).resolve().parents[1]

def check():
    sys.path.insert(0,str(ROOT))
    from tools.check_private import check as check_private
    check_private(ROOT.parent)
    from mobility_tool import __version__ as version
    from mobility_tool.gui_domains import DOMAINS, LABELS, NEWS
    from mobility_tool.cli import build_parser
    import argparse
    if (json.loads((ROOT/'.zenodo.json').read_text(encoding='utf8'))['version']!=version
        or 'version: '+version not in (ROOT/'CITATION.cff').read_text(encoding='utf8').splitlines()):
        raise ValueError('Citation metadata has a different version')
    parser=build_parser()
    commands=set(next(a for a in parser._actions if isinstance(a,argparse._SubParsersAction)).choices)-{'gui'}
    from mobility_tool.public_text import HIDDEN
    commands -= HIDDEN
    menu=[cmd for d in DOMAINS for cmd in d.commands]
    if set(menu)!=commands or len(menu)!=len(set(menu)):
        raise ValueError('GUI coverage or duplication: '+str(commands.symmetric_difference(menu)))
    current={cmd for v,cmd,desc in NEWS if v==version and desc.strip()}
    if not current or not current<=commands.intersection(LABELS):
        raise ValueError('Update GUI titles and Help > New features for '+version)
    for name in ['docs/USER_MANUAL.md','docs/USER_MANUAL_zh.md','CHANGELOG.md','CHANGELOG_zh.md','README.md','README_zh.md']:
        s=(ROOT/name).read_text(encoding='utf8')[:5000]
        if version not in s or any(cmd not in s for cmd in current):
            raise ValueError('Update '+name+' for '+version)
    print('Release',version,'verified',len(commands),'menu commands and bilingual version entries')

if __name__=='__main__':
    check()
