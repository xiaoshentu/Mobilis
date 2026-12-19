"""Self-contained offline review, JSON and tidy CSV export."""
import csv
import json
from pathlib import Path
from . import __version__


def from_diagnosis(d):
    rows = [dict(name=Path(d['cif']).stem, carrier=car,lambda_eV=d['lambda'][car],
                 eht=c['collective'],warnings=c.get('warnings',[]))
            for car,c in d['carriers'].items() if c.get('collective',{}).get('sites')]
    if not rows:
        raise ValueError('请先运行新版诊断')
    return dict(version=__version__,T_K=d['T'],cutoff_A=d['cutoff_A'],rows=rows)


def page(result):
    template=(Path(__file__).parent/'assets'/'network.html').read_text(encoding='utf-8')
    safe=json.dumps(result,ensure_ascii=False,allow_nan=False).replace('<','\\u003c')
    return template.replace('@@DATA@@', safe)


def export(result,prefix):
    content=page(result)
    path=Path(str(prefix)+'.network')
    path.parent.mkdir(parents=True, exist_ok=True)
    Path(str(path)+'.html').write_text(content,encoding='utf-8')
    Path(str(path)+'.json').write_text(json.dumps(result,indent=2,ensure_ascii=False,allow_nan=False),encoding='utf-8')
    with Path(str(path)+'.csv').open('w',newline='',encoding='utf-8-sig') as f:
        w=csv.writer(f)
        w.writerow('name carrier lambda_eV scenario site peak_meV J_rss_meV effective_neighbors rank35 rank50 rank70 second_axis status flag_k network_review'.split())
        for r in result['rows']:
            for source,net in [('EHT',r['eht']),('substituted',r.get('mixed',{}).get('network'))]:
                if net is None:
                    continue
                name=r['name']
                if name.startswith(('=','+','-','@')):
                    name="'"+name
                for s in net['sites']:
                    w.writerow([name,r['carrier'],r['lambda_eV'],source,s['site'],net['peak_meV'],s['J_rss_meV'],
                                s['effective_neighbors'],*s['periodic_ranks'],s['axis_fractions'][1],
                                net['status'],net['flag_k'],net['review']])
