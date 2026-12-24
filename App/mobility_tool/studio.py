"""Orthographic print renderer. All surfaces and primitives share the same depth buffer."""
from pathlib import Path
import json
import math

import numpy as np
from PIL import Image
from matplotlib.colors import to_rgb
from .render import JMOL, VDW, AXIS_COLORS
from .viewer import bonds_for
from .gaussian_io import BOHR2ANG

COLORS = dict(JMOL, C='#47B8BC', H='#FAFBFF', N='#273BC5', O='#E32932',
              S='#E5B338', Cl='#3DAC6D', F='#82C557')
PHASE = ('#E80719','#1021E2')


class Plate:
    def __init__(self, bounds, width):
        if not 320 <= width <= 5000:
            raise ValueError('Width 320–5000 px')
        lo, hi = bounds
        span = hi-lo
        self.s = (2 if width<=2300 else 1)
        self.w = int(width)*self.s
        self.k = .90*self.w/span[0]
        self.h = int(math.ceil(self.w*span[1]/span[0]/self.s))*self.s
        if self.h*self.w > 26000000:
            raise ValueError('Rotate to landscape or reduce export width')
        self.center = (lo+hi)/2
        self.z = np.full((self.h,self.w),-np.inf,np.float32)
        self.rgb = np.full((self.h,self.w,3),255,np.uint8)

    def xy(self, p):
        q = np.asarray(p,float).copy()
        q[...,:2] = (q[...,:2]-self.center)*[self.k,-self.k]+[self.w/2,self.h/2]
        q[...,2] *= self.k
        return q

    def paint(self,x,y,z,n,color,gloss=1.):
        z=np.asarray(z,dtype=np.float32)
        keep=z>self.z[y,x]
        if not np.any(keep):
            return
        x,y,z,n=x[keep],y[keep],z[keep],n[keep]
        n=n/np.maximum(1e-10,np.linalg.norm(n,axis=1)[:,None])
        n[n[:,2]<0]*=-1
        a,b,c=n.T
        diffuse=np.maximum(0,-.44*a-.55*b+.71*c)
        light=.31+.69*diffuse+.085*np.maximum(0,.87*a+.49*b)
        shine=np.maximum(0,-.238*a-.298*b+.924*c)
        spec=gloss*(.18*shine**12+.58*shine**86+.09*(1-c)**3)
        rgb=light[:,None]*np.asarray(to_rgb(color))+spec[:,None]
        self.z[y,x]=z
        self.rgb[y,x]=np.clip(255*rgb+.5,0,255).astype('uint8')

    def solid(self,start,end,radius,color,gloss=1.):
        # Solve the front intersection with a sphere or a finite circular cylinder.
        p,q=self.xy([start,end])
        r=self.k*radius
        d=q-p
        length=np.linalg.norm(d)
        if length:
            d/=length
        den=d[0]**2+d[1]**2
        if length and den<1e-10:
            return
        x0,y0=np.maximum(0,np.floor(np.minimum(p,q)[:2]-r)).astype(int)
        x1,y1=np.minimum([self.w,self.h],np.ceil(np.maximum(p,q)[:2]+r+1)).astype(int)
        if x1<=x0 or y1<=y0:
            return
        for j in range(y0,y1,max(1,180000//(x1-x0))):
            y,x=np.mgrid[j:min(j+max(1,180000//(x1-x0)),y1),x0:x1]
            u,v=x-p[0],y-p[1]
            if length:
                a=u*d[0]+v*d[1]
                det=den*r*r-(u*d[1]-v*d[0])**2
                z=(a*d[2]+np.sqrt(np.maximum(0.,det)))/den
                t=a+z*d[2]
                ok=(det>=0)&(t>=0)&(t<=length)
            else:
                det=r*r-u*u-v*v
                ok=det>=0
                z=np.sqrt(np.maximum(0.,det))
            n=np.stack([u[ok],v[ok],z[ok]],1)
            if length:
                n-=t[ok,None]*d
            self.paint(x[ok],y[ok],p[2]+z[ok],n,color,gloss)

    def mesh(self,vertices,faces,normals,color):
        if not len(faces):
            return
        points=self.xy(vertices)
        norm=normals*[1,-1,1]
        tri=points[faces]
        low=np.floor(tri[:,:,:2].min(1)).astype(int)
        size=np.ceil(tri[:,:,:2].max(1)).astype(int)-low+1
        count=size.prod(1)
        stops=count.cumsum()
        first=0
        while first<len(faces):
            end=max(first+1,int(np.searchsorted(stops,stops[first]+160000)))
            ids=np.repeat(np.arange(first,end),count[first:end])
            k=np.arange(len(ids))-(stops[ids]-count[ids]-(stops[first]-count[first]))
            x=low[ids,0]+k%size[ids,0]
            y=low[ids,1]+k//size[ids,0]
            p=tri[:,0]
            a=tri[first:end,1]-p[first:end]
            b=tri[first:end,2]-p[first:end]
            det=a[:,0]*b[:,1]-a[:,1]*b[:,0]
            det[abs(det)<1e-13]=np.nan
            u=x-p[ids,0]
            v=y-p[ids,1]
            l=ids-first
            s=(u*b[l,1]-v*b[l,0])/det[l]
            t=(v*a[l,0]-u*a[l,1])/det[l]
            ok=(s>=-1e-8)&(t>=-1e-8)&(s+t<=1.00000001)
            x,y,ids,s,t=x[ok],y[ok],ids[ok],s[ok],t[ok]
            z=(p[ids,2]+s*a[ids-first,2]+t*b[ids-first,2]).astype(np.float32)
            # Resolve coincident fragments before assigning colours, including back faces.
            old=self.z[y,x].copy()
            np.maximum.at(self.z,(y,x),z)
            hit=(z==self.z[y,x])&(z>old)
            self.z[y,x]=old
            weights=np.stack([1-s[hit]-t[hit],s[hit],t[hit]],1)
            n=np.einsum('ij,ijk->ik',weights,norm[faces[ids[hit]]])
            self.paint(x[hit],y[hit],z[hit],n,color)
            first=end

    def image(self,transparent):
        im=Image.fromarray(self.rgb)
        if transparent:
            im.putalpha(Image.fromarray((np.isfinite(self.z)*255).astype('uint8')))
        if self.s>1:
            im=im.resize((self.w//self.s,self.h//self.s),getattr(Image,"Resampling",Image).LANCZOS)
        return im


def bounds(x,r,extras):
    if not len(x):
        raise ValueError('No visible atoms')
    lo=(x[:,:2]-r[:,None]).min(0)
    hi=(x[:,:2]+r[:,None]).max(0)
    for p in extras:
        if len(p):
            lo=np.minimum(lo,p[:,:2].min(0)-.025)
            hi=np.maximum(hi,p[:,:2].max(0)+.025)
    return lo,hi


def molecule(plate,x,r,colors,bonds,radius,visible):
    if radius:
        for i,j in bonds:
            if visible[i] and visible[j]:
                # The sphere at each end masks the cut cylinder. Split by colour at the midpoint.
                mid=(x[i]+x[j])*.5
                for k in (i,j):
                    plate.solid(x[k],mid,radius,colors[k],.68)
    for i in np.flatnonzero(visible):
        plate.solid(x[i],x[i],r[i],colors[i])


def crystal(renderer,path,width=2600,transparent=False):
    """Clean model plate. Deliberately omit annotations, measurements and auxiliary surfaces."""
    if Path(path).suffix.lower()!=".png": raise ValueError("PNG only")
    x=renderer.xyz@renderer.R.T
    visible=np.array([s!='H' or renderer.show_h for s in renderer.symbols],bool)
    r=renderer._radii()
    colors=renderer.colors if renderer.colors is not None else [
        '#5A7188' if s=='C' else COLORS.get(s,'#B178AC') for s in renderer.symbols]
    lines=[(p@renderer.R.T,q@renderer.R.T,tag) for p,q,tag in renderer._cell_segments()]
    plate=Plate(bounds(x[visible],r[visible],[np.asarray([p,q]) for p,q,_ in lines]),width)
    for p,q,tag in lines:
        axis=tag.startswith('axis')
        plate.solid(p,q,(1.35 if axis else .78)*plate.s/plate.k,
                    AXIS_COLORS[int(tag[-1])] if axis else '#AAB9C8',.15)
    molecule(plate,x,r,colors,renderer.bonds,renderer._bond_radius(),visible)
    plate.image(transparent).save(path,dpi=(600,600))


def frontier(wfn,path,iso=.035,width=2200,transparent=False,spin='alpha',R=None,spacing=.16):
    """Matched frontier plates. Positive orbital amplitude red, negative blue."""
    from .orbplot import smooth_isosurface, _orient
    from types import SimpleNamespace
    if Path(path).suffix.lower()!=".png": raise ValueError("PNG only")
    if spin not in ('alpha','beta') or (spin=='beta' and not wfn.open_shell):
        raise ValueError('Unavailable spin channel')
    if not math.isfinite(iso) or iso<=0 or not .08<=spacing<=.35:
        raise ValueError('Check orbital isovalue and grid spacing')
    n=wfn.nalpha if spin=='alpha' else wfn.nbeta
    if not 0<n<wfn.nmo:
        raise ValueError('Occupied and vacant orbitals required')
    x=wfn.coords*BOHR2ANG
    if R is None:
        view=SimpleNamespace()
        _orient(view,x)
        R=view.R
    rot=np.asarray(R,float)
    xyz=x@rot.T
    radii=np.array([.18*VDW.get(s,1.7) for s in wfn.symbols])
    bonds=bonds_for(wfn.symbols,x)
    colors=[COLORS.get(s,'#AD7AAA') for s in wfn.symbols]
    panels=[]
    for idx in [n-1,n]:
        cube=wfn.mo_cube(idx,spin,spacing_A=spacing)
        meshes=[]
        for sign,color in zip((1,-1),PHASE):
            v,f,norm=smooth_isosurface(cube,sign*iso,refine_factor=2,smooth=0)
            if len(f):
                meshes.append((v@rot.T,f,norm@rot.T,color))
        if not meshes:
            raise ValueError('Isovalue exceeds orbital amplitude. Try a smaller value.')
        panels.append(meshes)
    frame=bounds(xyz,radii,[m[0] for panel in panels for m in panel])
    path=Path(path)
    info=dict(spin=spin,iso_au=iso,spacing_A=spacing,positive='red',negative='blue',
              rotation=rot.tolist(),projection='orthographic',transparent=transparent,orbitals=[])
    imgs=[]
    for k,(label,meshes) in enumerate(zip(('HOMO','LUMO'),panels)):
        plate=Plate(frame,width)
        molecule(plate,xyz,radii,colors,bonds,.085,np.ones(len(x),bool))
        for mesh in meshes:
            plate.mesh(*mesh)
        im=plate.image(transparent)
        imgs.append(im)
        file=path.with_name(path.stem+'_'+label+'.png')
        im.save(file,dpi=(600,600))
        info['orbitals'].append(dict(label=label,index=n+k,energy_eV=wfn.orbitals(spin)[n-1+k]['energy_eV'],
                                     file=file.name,colors=[m[-1] for m in meshes]))
        del plate
    joined=Image.new(im.mode,(2*im.width,im.height),(255,255,255,0) if transparent else 'white')
    for j,im in enumerate(imgs):
        joined.paste(im,(j*im.width,0))
    joined.save(path,format='PNG',dpi=(600,600))
    path.with_suffix('.json').write_text(json.dumps(info,indent=2,allow_nan=False),encoding='utf8')
    return info


def viewport(renderer, scr, depth, scale, radii, rgb, visible, aspect):
    """Depth-tested screen plate in the same projected coordinates used by picking."""
    ax = renderer.ax
    half = renderer.radius / renderer.zoom
    delta = np.array([aspect, 1.]) * half
    width = int(np.clip(round(ax.bbox.width), 320, min(2200, max(320, 2100*aspect))))
    plate = Plate((renderer.pan-delta, renderer.pan+delta), width)
    plate.k = plate.w / (2*delta[0])
    # Perspective scales the depth coordinate of each projected center too.
    projected = np.column_stack([scr, depth * scale])
    if renderer.colors is None:
        for i,s in enumerate(renderer.symbols):
            if s=='C':
                rgb[i] = .28*rgb[i] + .72*np.array([.49,.61,.71])
            if s=='Cl':
                rgb[i] = .20*rgb[i] + .80*np.array([.25,.76,.46])
    bond = renderer._bond_radius()
    if bond:
        for i,j in renderer.bonds:
            if not (visible[i] and visible[j]):
                continue
            middle = .5*(projected[i]+projected[j])
            for k in (i,j):
                plate.solid(projected[k],middle,bond*(scale[i]+scale[j])*.5,tuple(rgb[k]),.62)
    for i in np.flatnonzero(visible):
        plate.solid(projected[i],projected[i],radii[i],tuple(rgb[i]))
    lo,hi = renderer.pan-delta, renderer.pan+delta
    return ax.imshow(plate.image(True), extent=(lo[0],hi[0],lo[1],hi[1]), origin='upper',
                     aspect='auto', interpolation='bilinear',zorder=2.1)
