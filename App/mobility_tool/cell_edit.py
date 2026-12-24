"""Explicit expanded P1 cells. Lattice vectors are rows, distances in Å."""
from itertools import product
from pathlib import Path
import numpy as np
from scipy.spatial import cKDTree
from .crystal import cell_matrix,read_cif
from .viewer import bonds_for
from .studio import COLORS
from .gaussian_io import ELEMENTS

def matrix(cell):
    a=np.asarray(cell,float)
    if a.shape!=(6,) or not np.isfinite(a).all() or min(a[:3])<=.3 or min(a[3:])<=0 or max(a[3:])>=180:
        raise ValueError('晶胞参数无效 / Invalid cell')
    angles=np.cos(np.radians(a[3:]))
    if 1+2*np.prod(angles)-angles@angles<1e-7:
        raise ValueError('晶胞退化 / Degenerate cell')
    lat=cell_matrix(*a)
    if np.linalg.cond(lat)>150:raise ValueError('晶胞过于倾斜 / Ill-conditioned lattice')
    return lat

def minimum(vector,lat):
    """Nearest image for arbitrary non-orthogonal lattices, with finite search bounds."""
    inv=np.linalg.inv(lat)
    f=vector@inv
    f-=np.rint(f)
    trial=f@lat
    bound=np.linalg.norm(trial)*np.linalg.norm(inv,axis=0)+1e-9
    ranges=[range(int(np.ceil(x-b)),int(np.floor(x+b))+1) for x,b in zip(f,bound)]
    if np.prod([len(x) for x in ranges])>250000:raise ValueError('Image search too large')
    return min(((f-n)@lat for n in product(*ranges)),key=lambda v:v@v)

def unwrap(x,lat):
    x=np.array(x,float)
    for j in range(1,len(x)):
        x[j]=x[j-1]+minimum(x[j]-x[j-1],lat)
    return x

def build(symbols,frac,cell):
    lat=matrix(cell)
    f=np.asarray(frac,float)%1.
    if not len(symbols) or f.shape!=(len(symbols),3) or not np.isfinite(f).all() or any(s not in ELEMENTS[1:] for s in symbols):
        raise ValueError('Invalid P1 atoms')
    f[f>1-1e-10]=0
    # Check across all boundaries. Fractional-space tree is a conservative filter.
    for i,j in cKDTree(f,boxsize=1).query_pairs(.301*np.linalg.norm(np.linalg.inv(lat),2)):
        if np.linalg.norm(minimum((f[i]-f[j])@lat,lat))<.301:
            raise ValueError(f'周期原子重叠 / Periodic collision {i+1}, {j+1}')
    x=f@lat
    return dict(symbols=list(symbols),x=x.tolist(),colors=COLORS,bonds=bonds_for(symbols,x),
                cell=list(map(float,cell)),lat=lat.tolist(),periodic=True)

def load(path):
    c=read_cif(str(path))
    return build(c['symbols'],c['frac'],c['cell']),c.get('warnings',[])

def modify(d,ids,mode,value):
    cell=d['cell']
    sym=list(d['symbols'])
    lat=np.array(d['lat'])
    x=np.array(d['x'])
    f=x@np.linalg.inv(lat)
    if mode=='cell':
        cell=list(map(float,value.split()))
    elif mode=='repeat':
        n=list(map(int,value.split()))
        if len(n)!=3 or min(n)<1 or max(n)>12 or len(sym)*int(np.prod(n))>4000:
            raise ValueError('每轴 1–12，最多 4000 个原子 / Supercell limit')
        f=np.vstack([(f+s)/n for s in product(*(range(i) for i in n))])
        sym*=int(np.prod(n))
        cell=list(np.array(cell[:3])*n)+cell[3:]
    elif mode=='frac':
        if len(ids)!=1:raise ValueError('选择一个原子 / Pick one atom')
        nums=list(map(float,value.split()))
        if len(nums)!=3:raise ValueError('x y z')
        f[ids[0]]=nums
    elif mode=='length':
        a,b=ids
        diff=minimum(x[b]-x[a],lat)
        if float(value)<=0:raise ValueError('Distance must be positive')
        new=diff*float(value)/np.linalg.norm(diff)
        if abs(np.linalg.norm(minimum(new,lat))-float(value))>1e-7:
            raise ValueError('距离超过最近镜像范围 / Outside nearest-image range')
        f[b]=(x[a]+new)@np.linalg.inv(lat)
    else:
        from .model_edit import changed
        if mode=='move':
            x[ids]+=value
        else:
            out=changed(d,ids,mode,value)
            sym=out['symbols']
            x=np.array(out['x'])
        f=x@np.linalg.inv(lat)
    return build(sym,f,cell)

def edges(lat):
    for axis in range(3):
        for shift in product((0,1),repeat=3):
            if not shift[axis]:
                start=shift@lat
                yield start,start+lat[axis],.028,('#b7594e','#20836b','#367baf')[axis]

def export(d,path):
    import tempfile
    lat=np.array(d['lat'])
    f=np.array(d['x'])@np.linalg.inv(lat)%1
    text=['data_Mobilis',"_symmetry_space_group_name_H-M 'P 1'",'_symmetry_Int_Tables_number 1']
    for k,v in zip(('length_a','length_b','length_c','angle_alpha','angle_beta','angle_gamma'),d['cell']):
        text.append(f'_cell_{k} {v:.12f}')
    text+=['loop_','_symmetry_equiv_pos_as_xyz',"'x,y,z'",'loop_','_atom_site_label','_atom_site_type_symbol',
           '_atom_site_fract_x','_atom_site_fract_y','_atom_site_fract_z','_atom_site_occupancy']
    for i,(s,row) in enumerate(zip(d['symbols'],f),1):
        text.append(f'{s}{i} {s} '+' '.join(f'{v:.12f}' for v in row)+' 1')
    raw=('\n'.join(text)+'\n').encode('ascii')
    with tempfile.TemporaryDirectory() as tmp:
        ref=Path(tmp)/'check.cif'
        ref.write_bytes(raw)
        c=read_cif(str(ref))
        df=c['frac']-f if len(c['frac'])==len(f) else None
        if df is None or c['symbols']!=d['symbols'] or not np.allclose(c['lattice'],lat,atol=1e-8,rtol=0) or np.max(abs(df-np.rint(df)))>1e-8:
            raise ValueError('CIF 回读不一致 / Round-trip mismatch')
    with Path(path).open('xb') as out:out.write(raw)

def segments(a,b,lat):
    """Split a minimum-image vector at every crossed cell plane."""
    inv=np.linalg.inv(lat)
    start=a@inv
    delta=minimum(b-a,lat)@inv
    cuts={0.,1.}
    for v,u in zip(start,delta):
        if abs(u)<1e-10:continue
        for n in range(int(np.floor(min(v,v+u))),int(np.ceil(max(v,v+u)))+1):
            t=(n-v)/u
            if 1e-10<t<1-1e-10:cuts.add(t)
    ordered=sorted(cuts)
    for lo,hi in zip(ordered,ordered[1:]):
        shift=np.floor(start+delta*(lo+hi)/2)
        yield (start+lo*delta-shift)@lat,(start+hi*delta-shift)@lat

def boundary_bonds(data):
    from .viewer import COVALENT_RADII
    lat=np.array(data['lat'])
    x=np.array(data['x'])
    frac=(x@np.linalg.inv(lat))%1.
    frac[frac>=1]=0.
    radii=np.array([COVALENT_RADII.get(s,1.5) for s in data['symbols']])
    # An atom can reach an image only if it is within the cutoff of a face.
    inv=np.linalg.inv(lat)
    bound=2.4*radii.max()*np.linalg.norm(inv,axis=0)
    ids=np.flatnonzero(np.any(np.minimum(frac,1-frac)<=bound,axis=1))
    if not len(ids):return
    if np.any(bound>=.5):return
    pairs=cKDTree(frac[ids],boxsize=1.).query_pairs(np.linalg.norm(bound),output_type='ndarray')
    for i,j in ids[pairs]:
        diff=frac[j]-frac[i]
        if not np.any(abs(diff)>.5):continue
        if np.linalg.norm((diff-np.rint(diff))@lat)<1.2*(radii[i]+radii[j]):
            for a,b in segments(x[i],x[j],lat):
                yield a,b,.062,'#718a99'
