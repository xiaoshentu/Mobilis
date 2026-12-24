"""Public synthetic end-to-end checks, including headless GUI result adapters."""
import copy
import csv
import json
import math
import sys
import tempfile
from pathlib import Path
from types import SimpleNamespace
from unittest.mock import patch

import numpy as np
ROOT = Path(__file__).resolve().parents[1]
sys.path[:0] = [str(ROOT),str(ROOT/'examples/reliability')]
from run_demo import demo
from mobility_tool import film_reliability as R
from mobility_tool import gui_domains as G, gui_extras as X


def fails(fn,*args):
    try:
        fn(*args)
    except ValueError:
        return
    raise AssertionError('Expected input rejection')


def test_film_reliability():
    with tempfile.TemporaryDirectory() as tmp:
        root=Path(tmp)
        demo(root)
        first=root/'seed_01'
        result=R.load(root/'synthetic_ensemble.json')
        assert result['summary']['count']==3
        assert len(result['by_field'])==2 and result['by_field'][0]['observable']=='single'
        assert result['summary']['grade']=='A'
        vals=[r['mu'] for r in result['runs']]
        assert math.isclose(result['summary']['mu'],np.prod(vals)**(1/3))
        assert result['history'][0]['ci95'] is None
        uq=R.load(root/'first_uq.json')
        assert uq['grade']=='B' and uq['gdm_scenario'][0]<uq['mu']<uq['gdm_scenario'][1]
        assert uq['audit']['outer_source']=='auto_contact'
        d=R.load(first/'film_network.json')['carriers']['hole']
        d['species']['SYN']['sigma']=.15
        assert R.assess(d)['grade']=='C'
        d['sizes'][-1]['mu']=0
        fails(R.assess,d)
        s,p=first/'sites.csv',first/'pairs.csv'
        v=R.load(first/'check_lambda.json')['outer']['hole']
        assert v['n_pairs']==128 and math.isclose(v['median_eV'],uq['audit']['lambda_out_eV'])
        pair=v['pairs'][0]
        with s.open() as f:
            energy={(int(x['frame']),int(x['mol'])):float(x['E_cation_eV']) for x in csv.DictReader(f)}
        gaps=[energy[k,pair['j']]-energy[k,pair['i']] for k in range(20)]
        assert math.isclose(pair['lambda_eV'],np.var(gaps,ddof=1)/(600*R.KB_EV))
        assert R.outer_result(s,p,'electron',300,5,'qm')['outer']['electron']==v
        fails(R.outer_result,s,p,'hole',0,5,'qm')
        fails(R.outer_result,s,p,'hole',300,21,'qm')
        fails(R.auto_outer,SimpleNamespace(outer_auto=True,lam_out=.1),None)
        for name,path in [('film-uq',root/'first_uq.json'),('film-outer',first/'check_lambda.json'),
                          ('film-ensemble',root/'synthetic_ensemble.json')]:
            assert G.domain_of_command(name) and name in G.MAIN
            with patch.object(X,'_table') as table, patch.object(X,'_banner'):
                X.RESULT_VIEWS[name](SimpleNamespace(cmd=SimpleNamespace(get=lambda:name)),[path])
                assert table.called
        params=SimpleNamespace(plan=root/'seeds.json',filename='film_network.json',out=str(root/'test'),
                               tolerance=.25,carrier='hole')
        q=root/'seed_02/film_network.json'
        prev=R.load(q)
        bad=copy.deepcopy(prev)
        bad['carriers']['hole']['T']=280
        q.write_text(json.dumps(bad))
        fails(R.ensemble,params)
        q.write_bytes((first/'film_network.json').read_bytes())
        fails(R.ensemble,params)
        q.write_text(json.dumps(prev))
        r=R.load(params.plan)
        r['seeds'][1]=r['seeds'][0]
        params.plan.write_text(json.dumps(r))
        fails(R.ensemble,params)
        with s.open('a') as stream:
            stream.write('0,SYN,0,1,1,1,0,0\n')
        fails(R.outer_result,s,p,'hole',300,5,'qm')
        print('film reliability end-to-end, rejection tests and headless GUI adapters OK')


if __name__=='__main__':
    test_film_reliability()
