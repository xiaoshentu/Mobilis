"""Literature imports, non-overlap, matched protocols and headless UI integration."""
import sys,tempfile,os,io,contextlib,json,unittest
from pathlib import Path
from unittest.mock import MagicMock,patch
from types import SimpleNamespace as NS
import numpy as np
root=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(root))
from mobility_tool import experiment as e
from mobility_tool.reference204 import write,read

base=root/'mobility_tool/cases/experiment'
class Checks(unittest.TestCase):
    def setUp(self):
        tmp=tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.root=Path(tmp.name)
        env=patch.dict(os.environ,MOBILIS_RESULTS=tmp.name)
        env.start();self.addCleanup(env.stop)
        self.reg=read(base/'registry.csv')
        self.pred=read(base/'predictions.csv')
        self.obs=read(base/'measurements.csv')
    def test_units(self):
        x=e.normalize(dict(self.obs[0],unit='m²/Vs',mobility='1e-7',uncertainty='1e-8'))
        self.assertAlmostEqual(x['mobility'],.001)
        self.assertAlmostEqual(x['uncertainty'],.0001)
        for k,v in [('temperature_K','nan'),('unit','foo'),('mobility','-1'),('doi',''),('location','')]:
            with self.assertRaises(ValueError):e.normalize(dict(self.obs[0],**{k:v}))
    def test_leakage(self):
        for field in ['name','structure_id','material_id','scaffold']:
            a=self.reg[0].copy();a[field]=' '+self.reg[1][field].upper()
            with self.assertRaises(ValueError):e.plan([a]+self.reg[1:],self.pred)
        with self.assertRaises(ValueError):e.plan(self.reg,self.pred[:6])
        with self.assertRaises(ValueError):e.plan(self.reg,self.pred+[dict(self.pred[0],material_id='a',point_id='a0')])
        with self.assertRaises(ValueError):e.plan(self.reg,self.pred*2)
    def test_conditions(self):
        x=e.normalize(self.pred[0],True)
        for k,v in [('method','SCLC'),('thickness_nm','50'),('temperature_K','271'),('field_V_cm','99999'),
                    ('carrier','electron'),('material_id','a'),('preparation','solution')]:
            m=e.normalize(dict(self.obs[0],**{k:v}))
            a,b=e.evaluate([x],[m],[0,0,0])
            self.assertFalse(a);self.assertIn(k,b[0]['reason'])
        m=e.normalize(dict(self.obs[0],temperature_K='271'))
        self.assertEqual(len(e.evaluate([x],[m],[1,0,0])[0]),1)
        y=dict(x,field_V_cm=0.)
        self.assertFalse(e.evaluate([y],[m],[10,1e6,1e6])[0])
    def test_qc(self):
        x=e.normalize(dict(self.obs[0],temperature_K='',preparation='unknown',uncertainty='',
                           extraction='digitized',doi='10.1234/example'))
        self.assertIn('digitization',x['qc'])
        self.assertIn('temperature',x['qc'])
        self.assertFalse(e.evaluate([e.normalize(self.pred[0],True)],[x],[0,0,0])[0])
        with self.assertRaises(ValueError):e.check_obs([x,dict(x,point_id='b')])
        with self.assertRaises(ValueError):e.check_obs([x,e.normalize(self.obs[1])])
    def test_metrics(self):
        data=[dict(material_id='a',log_error=1,covered='')]*20+[dict(material_id='b',log_error=0,covered=1)]
        s,_=e.metrics(data,100,42)
        self.assertAlmostEqual(s['macro_MAE_dex'],.5)
        self.assertAlmostEqual(s['macro_RMSE_dex'],np.sqrt(.5))
        self.assertIsNone(s['bootstrap95_MAE'])
        data.append(dict(material_id='c',log_error=-1,covered=0))
        self.assertEqual(e.metrics(data,100,42),e.metrics(data,100,42))
    def test_snapshots(self):
        p=self.root/'excerpt.csv'
        with contextlib.redirect_stdout(io.StringIO()):
            write(p,self.obs[:3]);d=e.database(NS(measurements=p,base=None))/'mobility.sqlite'
            tmpl=read(d.parent/'prediction_template.csv')
            self.assertEqual(len(tmpl),3)
            self.assertTrue(all(not r['mobility'] and 'doi' not in r for r in tmpl))
            sha=e.digest(d)
            write(p,self.obs[3:]);d2=e.database(NS(measurements=p,base=d))/'mobility.sqlite'
            self.assertEqual(e.digest(d),sha)
            self.assertEqual(len(e.read_db(d2)),9)
            with self.assertRaises(ValueError):e.database(NS(measurements=p,base=d2))
    def test_freeze(self):
        with contextlib.redirect_stdout(io.StringIO()):
            f=e.freeze(NS(registry=base/'registry.csv',predictions=base/'predictions.csv',model_id='test',
                          temp_tol=0,thickness_tol=0,field_tol=0,model_file=None))/'frozen.json'
            p=self.root/'subset.csv';write(p,[dict(self.obs[0],temperature_K='')])
            d=e.database(NS(measurements=p,base=None))/'mobility.sqlite'
            a=NS(frozen=f,database=d,draws=100,seed=42)
            v=e.validate(a)
            self.assertEqual(len(read(v/'excluded.csv')),9)
            self.assertFalse((v/'validation.png').exists())
            self.assertEqual(json.loads((v/'manifest.json').read_text())['status'],'partial')
            f.write_bytes(f.read_bytes()+b' ')
            with self.assertRaises(ValueError):e.validate(a)
    def test_gui(self):
        from mobility_tool import gui as g,gui_extras as gx
        from test_gui_menus import check_tables
        check_tables()
        class Value:
            def __init__(self,v):self.var=self;self.v=v
            def set(self,v):self.v=v
            def get(self):return self.v
        parsers=g.CommandTab._subparsers()
        app=NS(config_data={},run_bg=lambda label,work,done:done(work()))
        with contextlib.redirect_stdout(io.StringIO()):
            for name in ['exp-freeze','exp-db','exp-validate']:
                dlg=NS(cmd=Value(name),widgets=[],text=MagicMock(),reset_defaults=lambda:None,app=app)
                for a in parsers[name][0]._actions:
                    if a.dest=='help':continue
                    dlg.widgets.append((a,g.CommandTab._kind(a),Value(g._default_text(a)),max(a.option_strings,key=len,default='')))
                gx.experiment_inputs(dlg)
                dlg.argv=lambda:g.CommandTab.argv(dlg)
                dlg.show_new_image=lambda time:gx.RESULT_VIEWS[name](dlg,list(dlg.rundir.iterdir()))
                with patch.object(g,'run_dir_for',lambda argv,cfg:(self.root,argv)):
                    g.CommandTab.run(dlg)
                self.assertTrue(dlg.text.tag_configure.called)
            s=json.loads((dlg.rundir/'summary.json').read_text())
            self.assertEqual(s['matched'],9)
            self.assertAlmostEqual(s['macro_MAE_dex'],.10479798574)
            self.assertTrue((dlg.rundir/'validation.pdf').exists())
            self.assertEqual(len(read(dlg.rundir/'by_protocol.csv')),2)
if __name__=='__main__':unittest.main()
