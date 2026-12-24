"""Main viewport and module list without a desktop session."""
import sys
from pathlib import Path
import numpy as np
from matplotlib.figure import Figure
from matplotlib.backends.backend_agg import FigureCanvasAgg
sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
from mobility_tool import gui, gui_domains as gd, i18n
from mobility_tool.render import MolRenderer

for language in ("zh","en"):
    i18n.set_lang(language)
    rows=list(gui.module_rows(True))
    cmds=[x[3] for x in rows if x[2]=="command"]
    assert sorted(cmds)==sorted(c for d in gd.DOMAINS for c in d.commands)
    assert len(set(cmds))>=178
    assert not any(x[3]=="morph" for x in gui.module_rows(False))
fig=Figure(figsize=(6,4),dpi=100)
canvas=FigureCanvasAgg(fig)
r=MolRenderer(fig.add_axes((0,0,1,1)))
r.smooth_view=True
r.set_scene(["C","Cl","N"],[[-1,0,0],[.6,0,0],[1.8,.7,.1]],bonds=[(0,1),(1,2)])
r.fit()
for projection in (True,False):
    r.perspective=projection
    for j in range(4):
        r.rotate(4,6)
        r.pan[1]+=.025
        r.draw(fast=True)
        assert not len(r.ax.images)
        r.draw()
        canvas.draw()
        assert len(r.ax.images)==1
        pts=r.project(r.xyz)[0]
        for i,xy in enumerate(pts):
            assert r.pick(*xy)==i
        color=np.asarray(canvas.buffer_rgba())
        x,y=np.round(r.ax.transData.transform(pts[1])).astype(int)
        patch=color[400-y-12:400-y+12,x-12:x+12,:3]
        assert patch[:,:,1].mean()>patch[:,:,0].mean()
        assert np.unique(patch.reshape(-1,3),axis=0).shape[0]>50
r.smooth_view=False
r.draw()
assert not len(r.ax.images)
print("PASS both languages, 178 command IDs, perspective and orthographic picking, highlights and cleanup")
