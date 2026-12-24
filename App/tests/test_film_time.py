"""Deterministic temporal controls and GUI-to-solver integration without a display."""
import sys,unittest,os,tempfile,json,io,contextlib,itertools
from pathlib import Path
from types import SimpleNamespace as NS
from unittest.mock import patch,MagicMock
import numpy as np
root=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(root))
from mobility_tool import film_time as f

def measure(x,**kw):
    return f.analyze(np.asarray(x),list(range(len(x))),list(range(len(x[0]))),draws=99,**kw)

class Controls(unittest.TestCase):
    def setUp(self):
        self.x=np.array([[0.,1,2,3],[1.,0,2,3],[0.,1,2,3],[0.,1,2,3]])
    def test_returns(self):
        s,d=measure(self.x,dt=.5)
        r=d['lags'][2]
        self.assertEqual((r['endpoint'],r['uninterrupted'],r['returned'],r['lag_ps']),(.5,0,.5,1.))
        self.assertEqual(s['distinct_tail'],2)
        self.assertEqual(s['longest_samples'],2)
        self.assertEqual([e['samples'] for e in d['episodes']],[1,2,1])
        self.assertEqual(s['left_censored'],1)
        self.assertEqual(s['right_censored'],1)
    def test_exact_null(self):
        s,d=measure(self.x)
        a=self.x.argmin(1)
        vals=[(a[list(p[:-1])]==a[list(p[1:])]).mean() for p in itertools.permutations(range(4))]
        self.assertAlmostEqual(s['time_shuffle_expected'],np.mean(vals))
        self.assertEqual((s,d),measure(self.x))
    def test_constant(self):
        s,d=measure(np.tile(self.x[0],(4,1)))
        self.assertIsNone(s['lag1_acf'])
        self.assertEqual(s['p_upper'],1)
        self.assertEqual(s['adjacent'],1)
        self.assertEqual(s['dynamic_meV'],0)
        self.assertIsNone(d['lags'][1]['lag_ps'])
    def test_invariance(self):
        s,d=measure(self.x)
        y=self.x+np.arange(4)[:,None]*20
        self.assertEqual(s,measure(y)[0])
        self.assertAlmostEqual(s['total_meV']**2,s['dynamic_meV']**2+s['static_meV']**2)
        self.assertAlmostEqual(d['lags'][0]['fluctuation_acf'],1)
        self.assertAlmostEqual(measure(self.x[[0,1,0,1]])[0]['lag1_acf'],-1)
    def test_invalid(self):
        for key,v in [('dt',-1),('dt',np.nan),('limit',0),('limit',4),('q',0),('q',.51)]:
            with self.assertRaises(ValueError):measure(self.x,**{key:v})
        with self.assertRaises(ValueError):measure(np.zeros((4,4)))
    def test_grid(self):
        with tempfile.TemporaryDirectory() as d:
            p=Path(d)/'in.csv'
            head='frame,res,mol,E_anion_eV\n'
            rows=[f'{i},M,{j},{j}.0\n' for i in range(3) for j in range(4)]
            p.write_text(head+''.join(rows[::-1]))
            self.assertEqual(f.grid(p,'electron')[1],[0,1,2,3])
            with self.assertRaises(ValueError):f.grid(p,'hole')
            for rr in (rows[:-1],rows+rows[:1],[r.replace('2,M','3,M') for r in rows],[r.replace('1,M','1,B') for r in rows]):
                p.write_text(head+''.join(rr))
                with self.assertRaises(ValueError):f.grid(p,'electron')
    def test_gui(self):
        from mobility_tool import gui as g,gui_extras as gx,gui_domains as gd
        from test_gui_menus import check_tables
        check_tables()
        self.assertIn('film-time',gd.DOMAINS[3].commands)
        self.assertIn('film-tail',gd.DOMAINS[3].commands)
        self.assertIn(('2.20.6','film-time'),[(v,c) for v,c,_ in gd.NEWS])
        class Value:
            def __init__(self,v):self.var=self;self.v=v
            def get(self):return self.v
            def set(self,v):self.v=v
        parsers=g.CommandTab._subparsers()
        with tempfile.TemporaryDirectory() as tmp,patch.dict(os.environ,MOBILIS_RESULTS=tmp),contextlib.redirect_stdout(io.StringIO()):
            for name in ('film-time','film-tail'):
                parser=parsers[name][0]
                dlg=NS(cmd=Value(name),widgets=[],text=MagicMock(),reset_defaults=lambda:None)
                for a in parser._actions:
                    if a.dest=='help':continue
                    dlg.widgets.append((a,g.CommandTab._kind(a),Value(g._default_text(a)),max(a.option_strings,key=len,default='')))
                gx.tail_demo(dlg)
                dlg.argv=lambda:g.CommandTab.argv(dlg)
                dlg.app=NS(config_data={},run_bg=lambda label,work,done:done(work()))
                dlg.show_new_image=lambda time:gx.RESULT_VIEWS[name](dlg,list(dlg.rundir.iterdir()))
                with patch.object(g,'run_dir_for',lambda argv,cfg:(Path(tmp),argv)):
                    g.CommandTab.run(dlg)
                self.assertTrue((dlg.rundir/'manifest.json').exists())
                self.assertEqual(len(list(dlg.rundir.glob('*.png'))),1)
                self.assertTrue(dlg.text.tag_configure.called)
                if name=='film-time':
                    self.assertEqual(json.loads((dlg.rundir/'summary.json').read_text())['distinct_tail'],23)

if __name__=='__main__':unittest.main()
