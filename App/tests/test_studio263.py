"""Native resolution, screen fit and fragment edit checks on general examples."""
from pathlib import Path
import sys
import numpy as np
root=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(root))
from mobility_tool import scene3d as S,model_edit as M
from mobility_tool.crystal import read_cif,find_molecules
from mobility_tool.viewer import bonds_for
from mobility_tool.studio import COLORS
def main():
    assert M.measure([[0,0,0],[1,0,0]])=='1.0000 Å'
    assert M.measure([[0,0,0],[1,0,0],[1,1,0]])=='90.00°'
    assert M.measure([[0,0,0],[1,0,0],[1,1,0],[1,1,1]])=='90.00°'
    d=S.example('orbitals')
    original=np.array(d['x'])
    a=M.changed(d,[0,1],'length',1.6)
    assert 'meshes' not in a and np.array_equal(original,d['x'])
    assert np.isclose(np.linalg.norm(np.subtract(*a['x'][:2])),1.6)
    a=M.changed(a,[],'add','C 9 0 0')
    a=M.changed(a,[len(original)],'edit','N 9 0 0')
    assert a['symbols'][-1]=='N'
    assert len(M.changed(a,[len(original)],'delete')['x'])==len(original)
    print('PASS geometry and Cartesian edits')
    mols=find_molecules(read_cif(str(root/'tests/data/Rubrene.cif')))
    x=np.vstack([m['cart'] for m in mols])
    syms=sum([list(m['symbols']) for m in mols],[])
    full=dict(x=x,symbols=syms,bonds=bonds_for(syms,x),colors=COLORS)
    scene=S.geometry(full,'structure')
    rot=S.front(scene)
    for size in [(1700,960),(960,1220),(2560,1440)]:
        for r in [rot,S.rotation(51,89),S.rotation(0,0)]:
            k,mid=S.fit(scene,r,size)
            pos=(x@r[:2].T-mid)*k
            assert np.all(abs(pos)<.45*np.array(size))
    size=(1700,960)
    im=S.software(scene,rot,size,1)
    assert im.size==size
    yy,xx=np.where(np.asarray(im).min(2)<180)
    assert max(np.ptp(xx)/size[0],np.ptp(yy)/size[1])>.82
    print('PASS',len(syms),'atoms, 9 fits, native software render',im.size)
    if len(sys.argv)>1:
        im.save(sys.argv[1])
        r=S.Renderer()
        pic=r.render(scene,rot,(3840,2160),1)
        pic.save(sys.argv[2])
        r.close()
if __name__=='__main__':main()
