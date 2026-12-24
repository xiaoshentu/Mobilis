"""Offline audit tests, including bad records and read-only CEDS replay."""
import copy
import json
from pathlib import Path
import sys
import tempfile
import unittest
import numpy as np

HERE=Path(__file__).resolve().parent
sys.path.insert(0,str(HERE.parent))
from mobility_tool.audit_batch import batch, save
from mobility_tool.audit_inputs import from_cif, _history
from mobility_tool.network_audit import audit_record, graph_from_record, ranks
from mobility_tool.periodic_layer import physical_edges


def fixture(dims):
    edges=[]
    for axis in range(dims):
        for sign in (1,-1):
            t=[0,0,0]
            t[axis]=sign
            edges.append([0,0,t,t,axis])
    return dict(name="sample",geometry="g",sha256="s",schema="mobilis-layer-input-1",
                source={"model":"CIF_EHT","unit":"meV"},n_sites=1,edges=edges,
                layer_reference=[np.eye(3).tolist(),[[0,0,0]]],
                stats={str(i):{c:dict(mean=10/(i+1)) for c in ('hole','electron')} for i in range(dims)})


class Audit(unittest.TestCase):
    def test_dimensions(self):
        for n in [1,2,3]:
            d=fixture(n)
            r=audit_record(d,'hole')
            self.assertEqual((r['rank'],r['new_rank']),(n,min(n,2)))
            self.assertEqual(r['rank50'],min(2,n))
        d=fixture(1)
        d['stats']['0']['electron']['mean']=0
        self.assertIn('no_signal',audit_record(d,'electron')['flags'])

    def test_finite(self):
        d=fixture(1)
        d.update(n_sites=2,edges=[[0,1,[0,0,1.5],[0,0,1],0],[1,0,[0,0,-1.5],[0,0,-1],0]])
        d['layer_reference'][1].append([0,0,.5])
        self.assertEqual(audit_record(d,'hole')['rank'],0)

    def test_validation(self):
        for failure in ['reverse','duplicate','fractional','cycle','value','unit']:
            d=fixture(2)
            if failure=='reverse':d['edges'].pop()
            if failure=='duplicate':d['edges']+=d['edges']
            if failure=='fractional':d['edges'][0][3]=[0,0,.5]
            if failure=='cycle':
                d['edges'][0][3]=[2,0,0]
                d['edges'][1][3]=[-2,0,0]
            if failure=='value':d['stats']['1']['hole']['mean']=float('nan')
            if failure=='unit':d['source']['unit']='eV'
            with self.assertRaises(ValueError):graph_from_record(d,'hole')

    def test_roundtrip(self):
        with tempfile.TemporaryDirectory() as tmp:
            p=Path(tmp)
            d=fixture(3)
            d['name']='=1+2<script>alert(1)</script>'
            (p/'input.json').write_text(json.dumps([d,{},d]))
            b=batch(p/'input.json')
            self.assertEqual((len(b['errors']),len(b['rows']),b['unique_geometry']),(1,4,1))
            self.assertEqual(b['rows'][-1]['duplicate_of'],1)
            html=save(b,p/'report').read_text()
            self.assertNotIn('<script>alert(1)',html)
            self.assertIn("'=1+2",(p/'report/audit.csv').read_text())
            self.assertEqual(batch(p/'report/networks.json')['rows'][0]['bonds_detail'],b['rows'][0]['bonds_detail'])
            with self.assertRaises(ValueError):save(b,p/'report')

    def test_cif_and_history(self):
        path=HERE/'data/pentacene_RT.cif'
        net=from_cif(path)
        self.assertEqual(len(batch(path)['rows']),2)
        with tempfile.TemporaryDirectory() as tmp:
            p=Path(tmp)
            f=p/'history.csv'
            dist=np.linalg.norm(net['edges'][0][2])
            gid=net['edges'][0][-1]
            s='T_K,group,r_centroid_A,carrier,V_mean_meV,sigma_meV\n'
            for c in ['hole','electron']:
                s+=f'300,{gid},{dist:.3f},{c},20,5\n'
            s+='\nT_K,mu_hole,mu2_hole,mu_electron,mu2_electron\n300,1,0,2,0\n'
            f.write_text(s)
            with self.assertRaises(ValueError):from_cif(path,history=f,temperature=250)
            with self.assertRaises(ValueError):_history(f,300,[dict(gid=gid,r_centroid=dist+1)])
            (p/'sample.cif').write_bytes(path.read_bytes())
            (p/'manifest.csv').write_text('cif,md_csv,T_K\nsample.cif,history.csv,300\n')
            h=batch(p/'manifest.csv')
            self.assertEqual(h['networks'][0]['source']['model'],'CEDS_MD')
            self.assertEqual(f.read_text(),s)


if __name__=='__main__':
    unittest.main()
