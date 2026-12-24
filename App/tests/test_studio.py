"""Offscreen regression for model rotation, late events and paired frontier plates."""
from pathlib import Path
from types import SimpleNamespace as NS
import sys
import tempfile
import numpy as np
from PIL import Image
from matplotlib.figure import Figure
from matplotlib.backends.backend_agg import FigureCanvasAgg
ROOT=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT))
from mobility_tool.render import MolRenderer
from mobility_tool.studio import crystal,frontier
from mobility_tool.crystal import read_cif,find_molecules
from mobility_tool.wavefunction import Wavefunction
from mobility_tool.gui import StructureTab

def main(out):
    fig=Figure(figsize=(7,4),dpi=100)
    canvas=FigureCanvasAgg(fig)
    r=MolRenderer(fig.add_axes([0,0,1,1]))
    r.empty_hint="Open structure   (Ctrl+O)\ncif · xyz · gjf · log · fchk"
    r.draw()
    canvas.draw()
    assert len(r.ax.lines)==2
    c=read_cif(ROOT/'examples/pentacene.cif')
    ms=find_molecules(c)
    r.set_scene(sum([list(m['symbols']) for m in ms],[]),np.vstack([m['cart'] for m in ms]),lattice=c['lattice'])
    for bg in ['深蓝渐变','白色']:
        r.background=bg
        r.draw()
        count=len(r.ax.collections)
        assert not r.ax.lines
        for i in range(36):
            r.rotate(17.45,3)
            r.draw(fast=True)
            canvas.draw()
            a=np.asarray(canvas.buffer_rgba())[100:300,175:525,:3]
            assert a.max()>140 and not (a.max(axis=2)<6).any()
            assert len(r.ax.collections)==4 and len(r._preview['wire'].get_segments())==12
            if i%6==5:
                r.draw()
                canvas.draw()
                assert r._preview is None and len(r.ax.collections)==count
    canceled=[]
    fake=NS(_preview_job='test',after_cancel=canceled.append,_drag={'moved':True},rend=r,plot=NS(canvas=canvas),scene=True)
    StructureTab.on_release(fake,None)
    StructureTab._redraw_view(fake,fast=True)
    assert canceled==['test'] and r._preview is None and not fake._drag_pending
    print('PASS rotation 72 preview frames, 12 full redraws, late callback rejected',flush=True)
    r.view_along([0,1,.25],c['lattice'][0])
    crystal(r,out/'model.png',620,True)
    im=Image.open(out/'model.png')
    assert im.width==620 and im.getextrema()[3]==(0,255)
    w=Wavefunction(ROOT/'tests/data/gdma_examples/B3LYP_cc-pVTZ.fchk')
    info=frontier(w,out/'pair.png',.045,420,True,spacing=.22)
    assert [o['index'] for o in info['orbitals']]==[12,13]
    pair=np.array(Image.open(out/'pair.png'))
    assert pair.shape[1:]==(840,4) and (out/'pair.json').exists()
    for i,label in enumerate(('HOMO','LUMO')):
        x=np.array(Image.open(out/('pair_'+label+'.png')))
        assert np.array_equal(pair[:,420*i:420*(i+1)],x)
        assert x[:,:,3].min()==0 and x[:,:,3].max()==255
        assert ((x[:,:,0]>175)&(x[:,:,2]<65)).sum()>100
        assert ((x[:,:,2]>175)&(x[:,:,0]<65)).sum()>100
    print('PASS crystal, alpha channel, FCHK indices, phases, paired panel identity')
if __name__=='__main__':
    with tempfile.TemporaryDirectory() as d:
        main(Path(d))
