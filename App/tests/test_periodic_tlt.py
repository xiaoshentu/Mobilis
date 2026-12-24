import sys,unittest
from pathlib import Path
import numpy as np
sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
from mobility_tool.periodic_tlt import calculate, analyze_graph, run_record
from mobility_tool.transport import tlt_mobility

X,Y,Z=np.eye(3,dtype=int)
def crystal(*steps):
    edges=[]
    for t,w in steps:
        for d in (t,-t):
            edges.append((0,0,d*5.,w,1,tuple(d)))
    return dict(n_sites=1,edges=edges)

cube=crystal((X,.04),(Y,.04),(Z,.04))

class Periodic(unittest.TestCase):
    def test_reference(self):
        r=calculate(cube,'hole',sigma=0,size=5,n_real=1)
        ref=tlt_mobility(cube,sigma=0,sizes=(5,)*3,keep_axes=(0,1,2),n_real=1)
        M=np.array(r['full']['tensor'])
        np.testing.assert_allclose(M,ref['mu_tensor_cm2_Vs'],atol=1e-11)
        np.testing.assert_allclose(M,np.eye(3)*M[0,0],atol=1e-11)
        self.assertGreater(M[0,0],0)
        self.assertEqual(r['selected'],'full')
        self.assertGreater(r['tensor_pct'],50)
    def test_dimensions(self):
        for n in range(1,4):
            self.assertEqual(analyze_graph(dict(cube,edges=cube['edges'][:2*n]))[0]['rank'],n)
        d=dict(n_sites=2,edges=[(i,1-i,(1-2*i)*X,.03,1,(0,0,0)) for i in range(2)])
        self.assertEqual(calculate(d,'electron')['rule'],'finite')
        r=analyze_graph(crystal((X+Y,.04),(Z,.05)))[0]
        self.assertEqual((r['rank'],r['rule']),(2,'full'))
    def test_layer(self):
        g=crystal((X,.04),(Y,.02))
        r=calculate(g,'electron',size=3,n_real=3,site_meV=8,mode='adaptive')
        self.assertEqual(r['selected'],'layer')
        self.assertEqual(r['full'],r['layer'])
        self.assertEqual(r['paired_se'],0)
    def test_weak(self):
        g=crystal((X,.04),(Y,.03),(Z,.000001))
        for count,expected in [(3,'full'),(4,'layer')]:
            r=calculate(g,'hole',size=4,n_real=count,mode='adaptive')
            self.assertEqual(r['rule'],'verify_layer')
            self.assertEqual(r['selected'],expected)
            self.assertEqual(r['full'],calculate(g,'hole',size=4,n_real=count,mode='full')['full'])
    def test_guard(self):
        for size in (2,4,12):
            with self.assertRaises(ValueError):
                calculate(crystal((2*X,.03)),'electron',size=size)
    def test_record(self):
        import json
        from mobility_tool.cli_periodic import run
        from mobility_tool.periodic_report import render
        root=Path(__file__).resolve().parents[1]
        d=json.loads((root/'examples/teaching/network.json').read_text(encoding='utf-8'))[0]
        d['name']='</script><script>malicious()'
        d['source'].pop('phase')
        with self.assertRaisesRegex(ValueError,'phase'):
            run_record(d,'electron')
        r=run_record(d,'electron',mode='classify')
        html=render(dict(version="2.18.0",rows=[r],errors=[]))
        self.assertNotIn(d['name'],html)
        self.assertNotIn('full',r)
    def test_history(self):
        import json
        root=Path(__file__).resolve().parents[1]
        d=json.loads((root/'examples/teaching/network.json').read_text(encoding='utf-8'))[-1]
        d['source'].update(model='CEDS_MD',T_K=300.)
        for item in d['stats'].values():
            item['electron']['std']=1.0  # synthetic test of the MD schema, meV
        with self.assertRaisesRegex(ValueError,'temperature'):
            run_record(d,'hole',T=d['source']['T_K']+1)
        self.assertEqual(run_record(d,'electron',mode='classify')['relative_sigma'],'MD')
    def test_origin(self):
        def graph(offset):
            e=[]
            for t in (0,1):
                for i in (0,1):
                    s=1-2*i
                    e.append((i,1-i,s*(2+5*t)*X,.03,1,tuple(s*(t+offset)*X)))
            return dict(n_sites=2,edges=e)
        def solve(o):
            return calculate(graph(o),'electron',sigma=0,n_real=1,size=4)['full']['tensor']
        np.testing.assert_allclose(solve(0),solve(2),atol=1e-10)

if __name__=='__main__':
    unittest.main()
