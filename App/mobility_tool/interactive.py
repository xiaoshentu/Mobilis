"""Self-contained local 3D views for structures, signed orbital meshes and periodic jumps."""
from pathlib import Path
import json
import numpy as np
from .viewer import bonds_for
from .studio import COLORS,VDW,crystal,PHASE
from .gaussian_io import BOHR2ANG
from .workbench import write

def viewer(path,symbols,coords,lattice=None,**options):
    folder=Path(__file__).parent/'assets'
    x=np.asarray(coords,float)
    data=dict(symbols=list(symbols),x=x.tolist(),bonds=np.asarray(bonds_for(symbols,x),int).tolist(),
              colors=dict(COLORS,C='#7395ab'),radii=VDW,
              lat=np.asarray(lattice).tolist() if lattice is not None else None,**options)
    payload=json.dumps(data,allow_nan=False,separators=(',',':')).replace('<','\\u003c')
    page=(folder/'studio3d.html').read_text(encoding='utf8')
    lib='/*\n'+(folder/'three.LICENSE').read_text()+'\n*/\n'+(folder/'three.min.js').read_text()
    Path(path).write_text(page.replace('/*RENDERER*/',lib).replace('/*MODEL*/',payload),encoding='utf8')

def network(cif,p,folder):
    from .crystal import read_cif,find_molecules
    from .kmc import graph_from_crystal,rate_marcus
    from .workflow import eht_couplings_for_crystal
    from .render import MolRenderer
    from matplotlib.figure import Figure
    c=read_cif(cif)
    m=find_molecules(c)
    _,cp=eht_couplings_for_crystal(c,m,float(p['cutoff']),all_refs=True)
    from . import ehtscale
    factors=ehtscale.parse(p.get('scale','1'))
    ehtscale.apply(cp,factors)
    g=graph_from_crystal(c,m,cp,float(p['cutoff']),carrier=p['carrier'])
    if g['missing_groups'] or g['unmatched_dimers'] or not g['edges']:
        raise ValueError('Incomplete network / 输运网络不完整')
    lam=float(p['lh' if p['carrier']=='hole' else 'le'])
    temp=float(p['T'])
    edges=[]
    for i,j,v,J,_,tr in g['edges']:
        edges.append(dict(i=int(i),j=int(j),vector_A=v.tolist(),shift=np.asarray(tr,int).tolist(),
            J_meV=1000*J,rate_s=float(rate_marcus(J,lam,0.,temp))))
    centers=np.array([a['centroid'] for a in m])
    rng=np.random.default_rng(int(p['seed']))
    k=0
    track=[centers[0].tolist()]
    events=[]
    t=0.
    for _ in range(80):
        ids=[a for a,e in enumerate(edges) if e['i']==k and e['rate_s']>0]
        if not ids:
            break
        rates=np.array([edges[a]['rate_s'] for a in ids])
        index=int(rng.choice(ids,p=rates/rates.sum()))
        e=edges[index]
        t+=float(rng.exponential(1/rates.sum()))
        track.append((np.array(track[-1])+e['vector_A']).tolist())
        events.append(dict(edge=index,time_s=t))
        k=e['j']
    net=dict(edges=edges,centers=centers.tolist(),track=track,events=events,seed=int(p['seed']),
             temperature_K=temp,lambda_eV=lam,carrier=p['carrier'],couplings=ehtscale.label(factors),model='EHT / Marcus, zero field, equal site energies, independent illustrative walk')
    write(folder/'network.json',net)
    sym=sum([list(a['symbols']) for a in m],[])
    xyz=np.vstack([a['cart'] for a in m])
    viewer(folder/'network.html',sym,xyz,c['lattice'],network=net)
    r=MolRenderer(Figure().add_subplot())
    r.set_scene(sym,xyz,lattice=c['lattice'])
    r.rotate(44,33)
    crystal(r,folder/'crystal.png',1500)

def orbitals(fchk,p,folder):
    from .wavefunction import Wavefunction
    from .orbplot import smooth_isosurface
    w=Wavefunction(fchk)
    spin=p['spin']
    if spin=='beta' and not w.open_shell:
        raise ValueError('No beta channel / 无独立 beta 轨道')
    n=w.nalpha if spin=='alpha' else w.nbeta
    meshes=[]
    for j in range(max(0,n-2),min(n+2,w.nmo)):
        cube=w.mo_cube(j,spin,spacing_A=float(p['spacing']))
        phases=[]
        for sign,color in zip((1,-1),PHASE):
            v,f,norm=smooth_isosurface(cube,sign*float(p['iso']),refine_factor=1,smooth=0)
            if len(f):
                phases.append(dict(v=v.ravel().round(5).tolist(),f=f.ravel().tolist(),n=norm.ravel().round(5).tolist(),color=color))
        if phases:
            label={-2:'HOMO−1',-1:'HOMO',0:'LUMO',1:'LUMO+1'}[j-n]
            meshes.append(dict(name=label,energy=w.orbitals(spin)[j]['energy_eV'],phases=phases))
    if not meshes:
        raise ValueError('No orbital at this level / 请减小等值')
    viewer(folder/'orbitals.html',w.symbols,w.coords*BOHR2ANG,meshes=meshes,iso=p['iso'],spin=spin)
