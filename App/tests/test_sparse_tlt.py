"""Dense comparison, stochastic diagnostics, and periodic-cell safety checks."""
import sys
from pathlib import Path
import unittest
import numpy as np
sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
from mobility_tool.sparse_tlt import sparse_L2, operators, _quadrature
from mobility_tool.frametlt import tlt_L2
from mobility_tool.periodic_tlt import calculate
from scipy.sparse import issparse


class TestSparse(unittest.TestCase):
    def setUp(self):
        self.g=dict(n_sites=1,edges=[(0,0,5*t,.01,1,tuple(t)) for row in np.eye(3,dtype=int) for t in (row,-row)])

    def test_basis(self):
        for seed in [15,82]:
            rng=np.random.default_rng(seed)
            n=9
            a,b=np.triu_indices(n,1)
            j=rng.normal(size=len(a))*.02
            v=rng.normal(size=(len(a),3))*5
            site=rng.normal(size=n)*.015
            H,V=operators(n,a,b,j,v,site)
            self.assertTrue(all(issparse(x) for x in [H]+V))
            D=np.zeros((n,n,3))
            D[a,b]=v
            D[b,a]=-v
            ref=tlt_L2(H.toarray(),D,300.,.005)
            est,diag=sparse_L2(H,V,300.,.005,tail=24,basis=True)
            err=np.linalg.norm(ref-est)/np.linalg.norm(ref)
            print('full basis, seed',seed,'relative error',err)
            self.assertLess(err,1e-7)
            self.assertEqual(diag['trace_se_A2'],0)
    def test_paired(self):
        f=lambda:calculate(self.g,'hole',sigma=.1,size=3,n_real=2,probes=3,engine='sparse',energy=18.,site_meV=3)
        a=f()
        self.assertEqual(a,f())
        self.assertEqual(len(a['diagnostics']),4)
        self.assertGreater(a['trace_se_mu'],0)
        self.assertEqual(a['layer']['principal'][2],0.)
        self.assertGreater(a['full']['principal'][2],0.)
    def test_guards(self):
        for args in [dict(probes=1),dict(tail=9),dict(tail=33),dict(size=50)]:
            with self.assertRaises(ValueError):
                calculate(self.g,'electron',engine='sparse',**args)
        with self.assertRaises(ValueError):
            _quadrature(1.,1e-7,16,1000)
    def test_auto(self):
        for size,engine in [(3,'dense'),(12,'sparse')]:
            a=calculate(self.g,'electron',size=size,engine='auto',n_real=1,probes=2,energy=40,mode='full')
            self.assertEqual(a['engine'],engine)
            self.assertEqual(a['n_sites'],size**3)
    def test_isotropic(self):
        a=calculate(self.g,'hole',sigma=0.,size=4,engine='sparse',probes=48,n_real=1,energy=30.,mode='full')
        b=calculate(self.g,'hole',sigma=0.,size=4,n_real=1,energy=30.,mode='full')
        ref=np.asarray(b['full']['tensor'])
        err=np.linalg.norm(ref-a['full']['tensor'])/np.linalg.norm(ref)
        print('stochastic cubic relative error',err)
        self.assertLess(err,.12)

if __name__=='__main__':
    unittest.main()
