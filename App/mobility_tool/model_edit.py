"""Cartesian fragment edits, independent of periodic images and archived outputs."""
import numpy as np
from .gaussian_io import ELEMENTS
from .viewer import bonds_for

def measure(x):
    x=np.asarray(x,float)
    if len(x)==2:return f'{np.linalg.norm(x[1]-x[0]):.4f} Å'
    if len(x)<3:return ''
    def unit(v):
        length=np.linalg.norm(v)
        if length<1e-10:raise ValueError('Undefined geometry')
        return v/length
    u=unit(x[0]-x[1])
    v=unit(x[2]-x[1])
    if len(x)==3:
        angle=np.arccos(np.clip(u@v,-1,1))
    else:
        w=unit(x[3]-x[2])
        a=unit(u-(u@v)*v)
        b=unit(w-(w@v)*v)
        angle=np.arctan2(np.cross(v,a)@b,a@b)
    return f'{np.degrees(angle):.2f}°'

def changed(data,indices,mode,value=''):
    symbols=list(data['symbols'])
    x=np.array(data['x'],float,copy=True)
    if mode=='move':
        x[indices]+=value
    elif mode=='delete':
        if not indices or len(indices)>=len(x):raise ValueError('请选中部分原子 / Select a subset')
        symbols=[s for i,s in enumerate(symbols) if i not in indices]
        x=np.delete(x,indices,axis=0)
    elif mode=='length':
        if len(indices)!=2:raise ValueError('请选择两个原子 / Pick two atoms')
        a,b=indices
        length=float(value)
        if length<=0 or np.linalg.norm(x[b]-x[a])<1e-9:raise ValueError('Invalid distance')
        x[b]=x[a]+length*(x[b]-x[a])/np.linalg.norm(x[b]-x[a])
    elif mode in ('add','edit'):
        el,*coords=value.split()
        el=el.capitalize()
        if el not in ELEMENTS[1:] or len(coords)!=3:raise ValueError('元素 X Y Z / Element X Y Z')
        pos=np.array(coords,float)
        if mode=='edit':
            if len(indices)!=1:raise ValueError('请选择一个原子 / Pick one atom')
            x[indices[0]]=pos
            symbols[indices[0]]=el
        else:
            symbols.append(el)
            x=np.vstack((x,pos))
    else:raise ValueError(mode)
    if not np.isfinite(x).all():raise ValueError('Invalid coordinates')
    from scipy.spatial import cKDTree
    if cKDTree(x).query_pairs(.15):raise ValueError('原子重叠 / Atoms overlap')
    return dict(symbols=symbols,x=x.tolist(),bonds=bonds_for(symbols,x),colors=data['colors'])
