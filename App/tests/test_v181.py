"""Periodic network regression and analytical limits."""
import sys
import json
import unittest
import tempfile
from pathlib import Path
import numpy as np
root=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(root))
from mobility_tool.collective import analyze
from mobility_tool.network_html import from_diagnosis, page, export
from mobility_tool.diagnose import diagnose, format_report

def pair(i,j,t,v,g):
    return [(i,j,v,t,g),(j,i,np.negative(v),np.negative(t),g)]

x,y,z=np.eye(3,dtype=int)
chain=pair(0,0,x,x,1)
plane=chain+pair(0,0,y,y,2)

class Tests(unittest.TestCase):
    def run_case(self,e=plane,a=40,b=40,n=1,**kwargs):
        return analyze(e,{1:a,2:b,3:40},n,.24,300,**kwargs)

    def test_dimensions(self):
        for i,edges in enumerate((chain,plane,plane+pair(0,0,z,z,3)),1):
            r=self.run_case(edges)
            s=r['sites'][0]
            self.assertEqual(s['periodic_ranks'],[i]*3)
            self.assertAlmostEqual(s['effective_neighbors'],2*i)
            self.assertAlmostEqual(s['J_rss_meV'],40*(2*i)**.5)
            self.assertEqual(r['review'],i>=2)

    def test_cluster(self):
        edges=pair(0,1,x,x,1)+pair(1,2,y,y,2)+pair(2,0,-x-y,-x-y,3)
        r=self.run_case(edges,n=3)
        self.assertFalse(r['review'])
        self.assertEqual(r['sites'][0]['periodic_ranks'],[0,0,0])

    def test_no_cross_component_mix(self):
        edges=chain+pair(1,1,x,x,2)+pair(1,1,y,y,2)
        self.assertFalse(self.run_case(edges,b=21,n=2)['review'])

    def test_rotation_and_sign(self):
        q=np.linalg.qr(np.random.default_rng(1).normal(size=(3,3)))[0]
        moved=[(i,j,q@v,t,g) for i,j,v,t,g in reversed(plane)]
        a=self.run_case()['sites'][0]
        b=self.run_case(moved,a=-40)['sites'][0]
        np.testing.assert_allclose(a['axis_fractions'],b['axis_fractions'],atol=1e-12)

    def test_sensitivity(self):
        self.assertEqual(self.run_case(b=24)['sites'][0]['periodic_ranks'],[2,2,1])
        self.assertEqual(self.run_case(a=55)['status'],'check_dimer')
        self.assertEqual(self.run_case(a=72)['status'],'intermediate')
        self.assertEqual(self.run_case(a=180)['status'],'upper_window')
        self.assertFalse(self.run_case(b=10)['review'])

    def test_uq(self):
        u=(0,0,0,300,12)
        self.assertEqual(self.run_case(uq=u)['sensitivity']['p_network_only'],1)
        u=(.142,.323,.1,300,12)
        a=self.run_case(uq=u)['sensitivity']
        self.assertEqual(a,self.run_case(uq=u)['sensitivity'])
        self.assertLessEqual(a['p_network_only']+a['p_flag_k'],1)

    def test_invalid(self):
        for edges in [[],chain[:1],chain*2,chain+[(0,0,x,x,4)]]:
            with self.assertRaises(ValueError):self.run_case(edges)
        with self.assertRaises(ValueError):self.run_case(a=float('nan'))
        self.assertEqual(self.run_case(a=0,b=0)['status'],'no_signal')

    def test_integration(self):
        d=diagnose(root/'tests/data/naphthalene_benchmark.cif',.185,.259,phonons=False,uq=True,n_samples=100)
        self.assertIn('[network]',format_report(d))
        r=from_diagnosis(d)
        r['rows'][0]['name']='</script><img>'
        self.assertNotIn('</script><img>',page(r))
        with tempfile.TemporaryDirectory() as tmp:
            export(r,Path(tmp)/'out')
            self.assertEqual(json.loads((Path(tmp)/'out.network.json').read_text()),r)
        for c in d['carriers'].values(): c.pop('collective')
        self.assertNotIn('[network]',format_report(d))

if __name__=='__main__': unittest.main()
