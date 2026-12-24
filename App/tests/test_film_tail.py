"""Exact bulk reference, controls and rejection paths."""
import unittest,sys,os,json,tempfile,contextlib,io
from pathlib import Path
from unittest.mock import patch
from itertools import product
import numpy as np
root=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(root))
from mobility_tool import film_tail as t
from mobility_tool.cli import main

def cubic():
    sites=[];pairs=[]
    for m,xyz in enumerate(product(range(3),repeat=3)):
        x=np.array(xyz)
        sites.append(dict(frame=0,mol=m,pos=x*10,res='M',cation=m*.003,anion=-m*.003))
        for v in np.eye(3,dtype=int):
            j=int(((x+v)%3)@[9,3,1])
            pairs.append(dict(i=m,j=j,frame=0,image=tuple((x+v)//3),key=(m,j),
                              res_i='M',res_j='M',J_hole=.01,J_electron=.02,
                              dx=v[0]*10,dy=v[1]*10,dz=v[2]*10))
    return sites,pairs

class TestTail(unittest.TestCase):
    def setUp(self):
        self.s,self.p=cubic()
        self.n,self.b,_,_=t.snapshot(self.s,self.p,'hole',0,'mean')
    def check(self,n):
        return t.analyze(n,self.b,300,.15,.05,2,20,42)
    def test_uniform(self):
        mu,xyz,pi,w=t.solve(self.n,np.zeros(27),300,.15)
        k=t.K.rate(.01**2,0.,.15,0,300,'marcus')
        np.testing.assert_allclose(xyz,k*1e-14/(300*t.K.KB_EV),rtol=1e-10)
        np.testing.assert_allclose(pi,1/27)
        np.testing.assert_allclose(w,6*k)
    def test_offset(self):
        s,u=self.check(self.n)
        r,v=self.check(dict(self.n,eps=self.n['eps']+12))
        for k in ['mu','tail_occupation','depth_meV','clip_ratio','clip_vs_scaled','shuffle_median']:
            self.assertAlmostEqual(s[k],r[k],places=9)
        self.assertEqual(s['tail_n'],2)
        self.assertAlmostEqual(sum(x['equilibrium'] for x in u['sites']),1)
        self.assertEqual(u,self.check(self.n)[1])
    def test_radial(self):
        bins=self.check(self.n)[1]['radial']
        self.assertEqual(bins[0]['pairs'],81)
        self.assertEqual(bins[1]['pairs'],162)
        x=self.n['eps'];z=(x-x.mean())/x.std()
        self.assertAlmostEqual(bins[0]['C'],(z[self.n['i']]*z[self.n['j']]).mean())
    def test_length(self):
        rows=[dict(left_A=i,right_A=i+1,mean_A=i+.5,pairs=60,C=np.exp(-i),shuffle975=.2) for i in range(3)]
        self.assertAlmostEqual(t.length(rows),1)
        self.assertIsNone(t.length(rows[::2]))
        self.assertIsNone(t.length([dict(rows[0],C=.1)]+rows[1:]))
    def test_carrier(self):
        n,*_=t.snapshot(self.s,self.p,'electron',0,'snapshot')
        np.testing.assert_allclose(n['eps'],-self.n['eps'])
        np.testing.assert_allclose(n['J2'],4*self.n['J2'])
    def test_geometry(self):
        for s,p in [(self.s*2,self.p),(self.s,self.p*2),(self.s[:-1],self.p),
                    (self.s,[dict(self.p[0],dx=12)]+self.p[1:]),
                    (self.s,[dict(v,J_hole=0) if v['dz'] else v for v in self.p])]:
            with self.assertRaises(ValueError): t.snapshot(s,p,'hole',0,'mean')
    def test_invalid(self):
        with self.assertRaises(ValueError):self.check(dict(self.n,eps=np.ones(27)))
        with self.assertRaises(ValueError):t.analyze(self.n,self.b,0,.1,.05,2,20,42)
        with self.assertRaises(ValueError):t.snapshot([dict(self.s[0],cation=np.nan)]+self.s[1:],self.p,'hole',0,'mean')
    def test_frames(self):
        rows=self.s+[dict(v,frame=1,cation=v['cation']+.1) for v in self.s]
        n,*_=t.snapshot(rows,self.p,'hole',0,'mean')
        np.testing.assert_allclose(n['eps'],self.n['eps']+.05)
        with self.assertRaises(ValueError):t.snapshot(rows[:-1],self.p,'hole',0,'mean')
    def test_cli(self):
        d=root/'mobility_tool/cases/mcp/reference'
        with tempfile.TemporaryDirectory() as out,patch.dict(os.environ,MOBILIS_RESULTS=out),contextlib.redirect_stdout(io.StringIO()):
            main(['film-tail',str(d/'mcp_sd_sites.csv'),str(d/'mcp_cpl_pairs.csv'),'--lam','.15','--draws','20'])
            r=next(Path(out).iterdir())
            data=json.loads((r/'summary.json').read_text())
            self.assertGreater((r/'diagnosis.png').stat().st_size,5000)
            self.assertEqual(data['tail_n'],13)
            self.assertAlmostEqual(data['clip_vs_scaled'],9.48139134,places=4)
            self.assertEqual(json.loads((r/'manifest.json').read_text())['status'],'complete')

if __name__=='__main__':unittest.main()
