from pathlib import Path
import sys,tempfile
import numpy as np
root=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(root))
from mobility_tool import flow as F,cell_edit as C,model_edit as M,workbench as W

def reject(fn):
    try:fn()
    except ValueError:return
    raise AssertionError('expected rejection')
def main(tmp):
    d=C.build(['C','H'],[[.96,.2,.3],[.06,.2,.3]],[10,9,8,80,100,54])
    lat=np.asarray(d['lat'])
    assert M.measure(C.unwrap(d['x'],lat))=='1.0000 Å'
    a=C.modify(d,[0],'move',.14*lat[0])
    assert np.allclose(a['x'][0]@np.linalg.inv(lat),[.1,.2,.3])
    reject(lambda:C.modify(d,[0],'frac','0.06 .2 .3'))
    reject(lambda:C.modify(d,[],'cell','2 2 2 5 175 10'))
    b=C.modify(a,[],'cell','12 9 8 80 100 54')
    assert np.allclose(b['x'][0]@np.linalg.inv(b['lat']),[.1,.2,.3])
    sup=C.modify(b,[],'repeat','2 3 1')
    C.export(sup,tmp/'super.cif')
    t,_=C.load(tmp/'super.cif')
    assert len(t['symbols'])==12 and np.allclose(t['x'],sup['x'])
    vec=np.array([.49,.49,0])@lat
    assert np.linalg.norm(C.minimum(vec,lat))<np.linalg.norm(vec)
    print('PASS triclinic nearest image, boundary moves, duplicates, angles, strain, 2x3x1 CIF round trip')
    src=tmp/'start'
    W.save(src,'crystal',dict(cif=root/'examples/pentacene.cif'),dict(lh='.10',le='.15',steps='50',walkers='10'),source='example')
    original=W.digest(src/'work.json')
    g=dict(format='Mobilis-flow-1',nodes=dict(N1=F.project(src),N2=dict(kind='diagnose'),
          N3=dict(kind='kmc',args={'seed':'2'}),N4=dict(kind='kmc',args={'seed':'3'}),N5=dict(kind='summary')),
          edges=[['N1','N2'],['N2','N3'],['N2','N4'],['N3','N5'],['N4','N5']])
    for extra in [[['N5','N5']],[['N1','N3']],[['N3','N4']]]:
        reject(lambda:F.plan(dict(g,edges=g['edges']+extra)))
    reject(lambda:F.plan(dict(g,edges=g['edges'][1:])))
    reject(lambda:F.plan(dict(g,nodes=dict(g['nodes'],N6=dict(kind='summary')),edges=g['edges']+[['N5','N6'],['N6','N5']])))
    out=tmp/'output'
    r=F.run(g,out)
    assert r['N3']['key']!=r['N4']['key']
    for k in ['N3','N4']:
        state=W.read(out/'N2'/'Runs'/r[k]['run']/'run.json')
        assert state['stages']['diagnose']['status']=='reused'
        assert state['stages']['diagnose']['products']==r['N2']['products']
    assert (out/'N5.csv').read_text(encoding='utf-8-sig').count('μ_avg,')==2
    assert W.digest(src/'work.json')==original and not list(W.history(src))
    print('PASS typed branches, cycle rejection, two seeded KMCs, reuse, summary, source intact')
if __name__=='__main__':
    with tempfile.TemporaryDirectory() as tmp:main(Path(tmp))
