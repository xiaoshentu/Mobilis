"""Synthetic sampling controls and round trip of the bundled glass."""
import json,sys,unittest,tempfile,os
from pathlib import Path
from unittest.mock import patch
import numpy as np
root=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(root))
from mobility_tool import conf_sampling as cs,filmconf as fc,film_design as fd
from mobility_tool.cli import main

class Controls(unittest.TestCase):
    def setUp(self):
        self.rows=[dict(res='M',mol=i,frame=j,eH=(i-20)**3/100000,eL=0)
                   for i in range(41) for j in range(5)]
    def test_random(self):
        a=cs.plan(self.rows,10,3,17,'random',1,[2,10])
        b=cs.plan(self.rows[::-1],10,3,17,'random',1,[2,10])
        self.assertEqual(a,b)
        self.assertFalse({2,10}&{r['mol'] for r in a[0]})
        self.assertEqual({r['frame'] for r in a[0]},{0,2,4})
        self.assertEqual(len(a[0]),30)
    def test_strata(self):
        p,s=cs.plan(self.rows,11,4,1,'stratified',4)
        self.assertAlmostEqual(sum(x['selected']*x['weight'] for x in s),41)
        self.assertEqual(len(p),44)
        with self.assertRaises(ValueError):cs.plan(self.rows,7,4,1,'stratified',4)
    def test_unbiased(self):
        from itertools import combinations,product
        x=np.arange(7.)**2
        v=[]
        for a,b in product(combinations(x[:3],2),combinations(x[3:],2)):
            arr=np.repeat(np.array(a+b)[:,None],2,axis=1)
            v.append(cs.combined_stats(arr,[(0,3)]*2+[(1,4)]*2)['variance'])
        self.assertAlmostEqual(np.mean(v),x.var(ddof=1))
    def test_boundary(self):
        x=cs.combined_stats([[1,3],[2,2]])
        self.assertLess(x['variance'],0)
        self.assertTrue(x['unresolved'])
    def test_bias(self):
        subset=[r for r in self.rows if r['mol']<4 or r['mol']>36]
        report=cs.audit(self.rows,subset,'eH',500)
        self.assertIn('wide_proxy',report['flags'])
        self.assertEqual(cs.audit(self.rows,self.rows,'eH',100)['percentile'],50)
    def test_invalid(self):
        for rows in (self.rows[:-1],self.rows+self.rows[:1]):
            with self.assertRaises(ValueError):cs.grid(rows)
        with self.assertRaises(ValueError):cs.plan(self.rows,5,4,0,'random',1,[99])
        self.rows[0]['eH']=float('inf')
        with self.assertRaises(ValueError):cs.audit(self.rows,self.rows,'eH',100)
    def test_unbalanced(self):
        a=[[0.,2.],[4.,4.,4.,4.],[7.,7.]]
        r=[dict(res="M",mol=i,frame=j,IP=v) for i,g in enumerate(a) for j,v in enumerate(g)]
        expected=9-2/5*(.5+.25+.5)/3
        self.assertAlmostEqual(fc.dft_static(r,'IP')['variance_corrected_eV2'],expected)
        self.assertAlmostEqual(fc.split_static(r,'IP')['variance_corrected_eV2'],expected)
        self.assertAlmostEqual(fd.widths([1,4,7],[2**.5,0,0],[2,4,2])['corrected_meV']**2,expected)
    def test_holdout(self):
        with tempfile.TemporaryDirectory() as d,patch.dict(os.environ,MOBILIS_RESULTS=d):
            folder=Path(d)/'val'
            case=root/'mobility_tool/cases/mcp'
            hist=Path(d)/'old.csv'
            hist.write_text('res,mol,frame\nmCP,0,0\n')
            args=['site-conf','--gro',str(case/'md/mCP_bulk_frames.gro'),'--species','mCP='+str(case/'mCP'),'--frames','2','--quiet','--out',str(Path(d)/'test')]
            main(args+['--export',str(folder),'--n-conf','4','--repeat-frames','2','--sampling','stratified','--strata','2','--sample-holes','--exclude',str(hist)])
            self.assertEqual(len(list(folder.glob('conf_*/*.gjf'))),16)
            self.assertNotIn('0',[x['mol'] for x in cs.read(folder/'conformers.csv')])
            with self.assertRaises(ValueError):main(args+['--calibrate',str(folder)])
            with self.assertRaises(ValueError):cs.estimate(folder,'IP',100)
            for j,sub in enumerate(sorted(folder.glob('conf_*'))):
                for state,e in [('neutral',-5.),('cation',-4.+j*.001)]:
                    (sub/(state+'.log')).write_text(f'SCF Done: E(X) = {e:.6f}\nNormal termination of Gaussian\n')
            report=cs.estimate(folder,'IP',100)
            self.assertEqual(report['design']['role'],'holdout')
            self.assertFalse(report['estimate']['unresolved'])
            (sub/'cation.log').write_text((sub/'cation.log').read_text()+'Error termination')
            with self.assertRaises(ValueError):cs.estimate(folder,'IP',100)
            (folder/'selection.csv').write_bytes(b'bad')
            with self.assertRaises(ValueError):cs.estimate(folder,'IP',100)
if __name__=='__main__':unittest.main()
