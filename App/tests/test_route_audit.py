import csv
import unittest
from pathlib import Path
from mobility_tool.route_audit import audit

class TestAudit(unittest.TestCase):
    def setUp(self):
        with (Path(__file__).resolve().parents[1]/'examples/teaching/route.csv').open() as f:
            self.data=list(csv.DictReader(f))

    def test_reference(self):
        report=audit(self.data)
        self.assertEqual((report['n'],len(report['excluded'])),(3,1))
        for name,value,count in [('mu_hop',2.289428485,2),('mu_tlt',1.81712059,3),('window',1.,3),('override',1.25992105,3)]:
            self.assertAlmostEqual(report['metrics'][name]['factor'],value,5)
            self.assertEqual(report['metrics'][name]['within3'],count)
        self.assertAlmostEqual(report['metrics']['override']['rho'],1.,6)

    def test_boundaries(self):
        for ratio,expected in [('0',1),('0.6',2),('1.5',4)]:
            report=audit([dict(self.data[0],ratio=ratio,mu_hop='1',mu_tlt='4')])
            self.assertAlmostEqual(report['rows'][0]['window'],expected)
            self.assertIsNone(report['metrics']['window']['rho'])

    def test_bad_data(self):
        for changes in [dict(mu_exp='0'),dict(ratio='nan'),dict(flag_k='1'),dict(mu_tlt='inf')]:
            with self.assertRaises(ValueError):audit([dict(self.data[0],**changes)])
        with self.assertRaises(ValueError):audit(self.data*2)

if __name__=='__main__': unittest.main()
