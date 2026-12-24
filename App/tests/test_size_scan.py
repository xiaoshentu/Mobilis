import sys, unittest, tempfile, json
from pathlib import Path
import numpy as np
root=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(root))
from mobility_tool.size_scan import assess,point,scan

def series(vals,n=4):
    return [point(i,[np.diag([v,1,.1])]*n) for i,v in enumerate(vals,4)]

class Sizes(unittest.TestCase):
    def test_constant(self):
        x=assess(series([2.]*4))
        self.assertTrue(x['plateau'])
        self.assertAlmostEqual(x['estimate']['mu1'],2)
    def test_inverse(self):
        x=assess(series([3-2/L for L in range(4,9)]))
        self.assertAlmostEqual(x['models'][0]['limit'],3)
    def test_holdout(self):
        r=assess(series([2,2,2,4]))
        self.assertIsNone(r['estimate'])
        self.assertIn('holdout',r['reasons'])
    def test_insufficient(self):
        for a in [series([2,2]),series([2]*5,2)]:
            self.assertEqual(assess(a)['reasons'],['insufficient'])
    def test_noisy(self):
        r=assess([point(i,[np.eye(3)*v for v in [1,4,3,2]]) for i in range(4,8)])
        self.assertIn('sampling',r['reasons'])
        self.assertFalse(r['plateau'])
    def test_rotation(self):
        pts=series([2.]*4)
        pts[-1]=point(7,[np.diag([1,2,.1])]*4)
        self.assertFalse(assess(pts)['plateau'])
    def test_guard(self):
        for k in [dict(seeds=[1,1]),dict(sizes=[5,4]),dict(tol=0)]:
            with self.assertRaises(ValueError):
                scan('dummy','dummy',**k)
    def test_recovery(self):
        with tempfile.TemporaryDirectory() as tmp:
            f=Path(tmp)/'one.json'
            f.write_text(json.dumps(json.loads((root/'examples/teaching/network.json').read_text(encoding='utf8'))[0]))
            def run(w):
                return scan(f,tmp,'hole',[4],[1,2],workers=w,n_real=1)[1]
            a=run(2)
            self.assertEqual(len(a['rows']),1,a['errors'])
            p=next((Path(tmp)/'cache').glob('*.json'))
            p.write_text('corrupt')
            self.assertEqual(a,run(1))
            self.assertIn('checksum',json.loads(p.read_text()))
    def test_benchmark(self):
        d=json.loads((root/'examples/teaching/size_reference/results.json').read_text(encoding='utf8'))
        for row in d['rows']:
            result=assess([point(p['L'],p['blocks']) for p in row['points']])
            self.assertEqual(result['plateau'],row['plateau'])
            self.assertEqual(result['reasons'],row['reasons'])

if __name__=='__main__':
    unittest.main()
