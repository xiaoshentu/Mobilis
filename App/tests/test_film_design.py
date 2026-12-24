"""Matched transport, finite-sampling correction and Gaussian-pair controls."""
from pathlib import Path
import json,tempfile,unittest,os,sys,csv
from unittest.mock import patch
import numpy as np
root=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(root))
from mobility_tool import film_design as fd,film_ip,design_report as dr
from mobility_tool.cli import build_parser
from tools.film_design_demo import make


class TestDesign(unittest.TestCase):
    def setUp(self):
        from contextlib import redirect_stdout
        import io
        capture=redirect_stdout(io.StringIO())
        capture.__enter__()
        self.addCleanup(capture.__exit__,None,None,None)
        d=tempfile.TemporaryDirectory()
        self.addCleanup(d.cleanup)
        self.tmp=Path(d.name)
        env=patch.dict(os.environ,MOBILIS_RESULTS=str(self.tmp/'records'))
        env.start()
        self.addCleanup(env.stop)

    def test_log(self):
        f=fd.factorial(dict(A=1,B=.1,C=.01,D=.001))
        self.assertAlmostEqual(f['interaction'],0)
        self.assertAlmostEqual(f['eta'],1/3)
        self.assertEqual(f['dominant'],'electrostatic')
        self.assertEqual(fd.factorial(dict(A=1))['dominant'],'incomplete')
        self.assertIsNone(fd.factorial(dict.fromkeys('ABCD',1))['eta'])
        with self.assertRaises(ValueError):
            fd.factorial(dict(A=0))

    def test_summary(self):
        d=root/'examples/teaching'
        _,r=dr.run(d/'contrast.csv',self.tmp,True,d/'statistics.csv')
        self.assertFalse(r['errors'])
        self.assertAlmostEqual(r['rows'][0]['factors']['interaction'],0.)
        self.assertAlmostEqual(r['rows'][0]['factors']['eta'],1/3)
        self.assertEqual(r['rows'][1]['factors']['missing'],['C'])
        self.assertAlmostEqual(r['ip']['gas']['corrected_meV'],np.sqrt(350),6)
        self.assertAlmostEqual(r['ip']['embedded']['corrected_meV'],np.sqrt(50),6)
        self.assertEqual(r['ip']['gas']['observations'],6)

    def test_matched(self):
        f=make(self.tmp)
        _,r=dr.run(f,self.tmp)
        self.assertEqual(r['errors'],[])
        self.assertEqual(len(r['rows']),9)
        self.assertEqual(len(r['sizes'][0]['points']),3)
        x=r['rows'][0]
        self.assertEqual(x['descriptors']['heavy'],6)
        self.assertTrue(x['stats']['D']['spatial'])
        self.assertAlmostEqual(x['factors']['conf_effect']+x['factors']['electro_effect'],np.log10(x['mu']['D']/x['mu']['A']))
        with self.assertRaises(ValueError):
            fd.convergence([x,x])
        for key in ['levels','multipole','pairs']:
            p=self.tmp/x['inputs'][key]
            text=p.read_text()
            p.write_text(text+text.splitlines()[-1]+'\n')
            with self.assertRaises(ValueError):
                fd.network(x['inputs'],self.tmp)
            p.write_text(text)

    def test_static(self):
        self.assertTrue(fd.widths([0,0],[50,50],[2,2])['unresolved'])
        self.assertAlmostEqual(fd.widths([0,4],[2,2],[2,2])['corrected_meV'],6**.5)

    def test_ip(self):
        from mobility_tool.gaussian_io import read_xyz
        from mobility_tool.morphology import write_gro
        import shutil
        ref=root/'examples/benzene.xyz'
        xyz=read_xyz(ref)
        target=self.tmp/'BEN'
        target.mkdir()
        shutil.copy(ref,target/'BEN_01_S0_optfreq.xyz')
        (target/'BEN_17_S0_chelpg.chg').write_text(''.join(' '.join(map(str,a))+(' -0.1\n' if a[0]=='C' else ' 0.1\n') for a in xyz))
        x=np.array([a[1:] for a in xyz])
        frame=dict(names=[a[0] for a in xyz]*3,resid=np.repeat([1,2,3],len(x)),resname=['BEN']*(3*len(x)),
                   X=np.vstack([x+[10,10,z] for z in (5,10,15)]),box=np.eye(3)*30)
        gro=self.tmp/'t.gro'
        write_gro(gro,[frame,frame])
        out=self.tmp/'jobs'
        p=build_parser()
        args=p.parse_args(['film-ip-export','--gro',str(gro),'--species','BEN='+str(target),'--frames','2','--molecules','3','--export',str(out),'--radius','8'])
        film_ip.generate(args)
        self.assertEqual(len(list(out.glob('*/*.gjf'))),24)
        for inp in out.glob('*/*.gjf'):
            e=-1.0 if 'neutral' in inp.name else -.8
            inp.with_suffix('.log').write_text(f'SCF Done: E(UB3LYP) = {e} A.U.\nNormal termination of Gaussian 16\n')
        cmd=p.parse_args(['film-ip',str(out)])
        film_ip.collect(cmd)
        data=json.loads(next((self.tmp/'records').glob('*/paired.json')).read_text())
        self.assertEqual(data['complete'],6)
        self.assertAlmostEqual(data['rows'][0]['gas'],.2*27.211386245988)
        bad=next(out.glob('*/cation.log'))
        bad.write_text(bad.read_text()+'Error termination')
        self.assertIsNone(film_ip.energy(bad))
        with self.assertRaises(ValueError):
            film_ip.collect(cmd)

if __name__=='__main__':
    unittest.main()
