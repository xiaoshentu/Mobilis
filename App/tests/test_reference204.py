"""Analytic checks, file controls and synthetic full-neighbour FCHK round trip."""
import os,sys,json,sqlite3,tempfile,unittest,itertools,contextlib,io
from types import SimpleNamespace as NS
from pathlib import Path
from unittest.mock import patch
import numpy as np
root=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(root))
from mobility_tool import reference204 as m, embedding203 as e, gaussian_io as g
from mobility_tool.transfer_integral import generate_ti_inputs
from fake_fchk import write_fake_fchk


class Checks(unittest.TestCase):
    def setUp(self):
        t=tempfile.TemporaryDirectory()
        self.addCleanup(t.cleanup)
        self.p=Path(t.name)
        env=patch.dict(os.environ,MOBILIS_RESULTS=t.name)
        env.start();self.addCleanup(env.stop)
        stream=contextlib.redirect_stdout(io.StringIO())
        stream.__enter__();self.addCleanup(stream.__exit__,None,None,None)
        self.d=json.loads((root/'examples/reference204/embedding.json').read_text())
    def test_match(self):
        a=[dict(id="a",e=2),dict(id="b",e=4)]
        out,bad,s=m.compare(a,a[:1],["id"],["e"])
        self.assertEqual((s["e"]["RMSE"],len(bad)),(0.,1))
        with self.assertRaises(ValueError):m.compare(a+a,a,["id"],["e"])
    def test_sqlite(self):
        db=self.p/'state.sql';csv=self.p/'pairs.csv'
        con=sqlite3.connect(db)
        con.execute("create table pairs(frame,seg1,seg2,drx,dry,drz,Jeff2h,has_h)")
        con.execute("insert into pairs values(1,2,1,-0.4,0,0,0.0004,1)")
        con.commit();con.close()
        csv.write_text("frame,i,j,dx_A,dy_A,dz_A,J_hole_meV\n0,0,1,4,0,0,-20\n")
        a=NS(database=db,model=csv,id_offset=1,frame_offset=1,carrier="hole",distance="nm",squared="eV2",tol=.01)
        folder=m.pair_rows(a)
        self.assertEqual(float(m.read(folder/'pairs.csv')[0]['delta_meV']),0.)
        a.id_offset=0
        with self.assertRaises(ValueError):m.pair_rows(a)
    def test_ewald_madelung(self):
        # Simple cubic alternating unit charges, nearest separation 1 Angstrom.
        x=np.array(list(itertools.product([0,1],repeat=3)))
        q=(-1.)**x.sum(1)
        v,f=e.permanent(np.eye(3)*2,x,np.arange(8),q,x*0,np.zeros((8,3,3)),1.1)
        self.assertAlmostEqual(v[0],-1.747564594633,8)
        self.assertLess(abs(f).max(),1e-8)
    def test_ewald_multipoles(self):
        d=self.d
        a=[d[k] for k in ('cell_A','xyz_A','mol','q_e','mu_eA','theta_eA2')]
        p,F=e.permanent(*a,eta=.29)
        u,G=e.permanent(*a,eta=.45)
        np.testing.assert_allclose(p,u,atol=1e-8)
        np.testing.assert_allclose(F,G,atol=1e-8)
        # independent uncharged probe avoids derivatives of periodic source positions
        a[3][0]=a[3][1]=0
        p,F=e.permanent(*a)
        a[1][0][0]+=.00001
        u,_=e.permanent(*a)
        self.assertAlmostEqual((p[0]-u[0])/.00001,F[0,0],5)
    def test_thole(self):
        r=e.scan(self.d,[5,9,13])
        self.assertTrue(all(v["residual"]<=1e-6 and v["induction_eV"]<=0 for v in r))
        with self.assertRaises(ValueError):e.scan(self.d,[9],maxiter=1)
        self.d["q_e"][0]=1
        with self.assertRaises(ValueError):e.scan(self.d,[9])
    def test_lowdin(self):
        for s in [-.9,-.05,0.,.15,.8]:
            l,c=np.linalg.eigh([[1,s],[s,1]])
            b=(c*l**-.5)@c.T
            h=np.array([[-5,.02],[.02,-4.]])
            self.assertAlmostEqual(m.lowdin(-5,-4,.02,s),(b@h@b)[0,1])
            self.assertAlmostEqual(m.lowdin(2,3,.02+7*s,s),(b@h@b)[0,1])
        with self.assertRaises(ValueError):m.lowdin(1,1,.2,1)
    def test_g405(self):
        p=self.p/'x.json'
        r=dict(folder='A',xyz_sha256='t',engine='gaussian',expected_method='a',expected_basis='b',state='incomplete')
        p.write_text(json.dumps(dict(format='G405-v1',units='meV',rows=[r,r])))
        s,_,_=m.check_reports([p])
        self.assertEqual((s['duplicates'],s['incomplete']),(1,1))
    def test_full(self):
        sub=self.p/'pair_00000';sub.mkdir()
        xyz=sub/'dimer.xyz'
        atoms=[('H',x,0,z) for z in (0,4) for x in (0,.74)]
        g.write_xyz(xyz,atoms)
        generate_ti_inputs(sub,dimer=xyz,n_a=2,method="HF",basis="STO-6G")
        row=dict(frame=0,i=0,j=1,res_i='H2',res_j='H2',image=(0,0,0),key=(0,1,0,0,0),
                 dx=0,dy=0,dz=4,r=4,d_min=4,J_hole=0,J_electron=0)
        m.seal(self.p,[row],"HF","STO-6G",1)
        for tag,X in zip(('A','B','AB'),[atoms[:2],atoms[2:],atoms]):
            write_fake_fchk(sub/('dimer_'+tag+'.fchk'),X)
            (sub/('dimer_'+tag+'.out')).write_text('Normal termination of Gaussian')
        folder=m.collect(NS(folder=self.p))
        self.assertTrue((folder/'dft_pairs.csv').exists())
        self.assertEqual(len(m.read(folder/'orbitals.csv')),2)
        with self.assertRaisesRegex(ValueError,"differs from plan"):
            m.triple(sub,1,"B3LYP","STO-6G")
        (sub/'dimer_AB.fchk').unlink()
        with self.assertRaises(ValueError):m.collect(NS(folder=self.p))
        self.assertEqual(len(list(self.p.glob('*/dft_pairs.csv'))),1)

if __name__=='__main__':unittest.main()
