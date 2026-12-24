"""In-process 3D rendering. Read only serialized numeric data from local scenes."""
import json,sys
from pathlib import Path
import numpy as np
from PIL import Image
from matplotlib.colors import to_rgb
from .studio import Plate

def load(path):
    path=Path(path)
    text=path.read_text(encoding='utf8')
    if path.suffix.lower()=='.html':
        marker='const D='
        if marker not in text:raise ValueError('Not a Mobilis scene')
        d=json.JSONDecoder().raw_decode(text.rsplit(marker,1)[1])[0]
    else:
        d=json.loads(text)
    x=np.asarray(d['x'],float)
    if not len(x) or x.shape!=(len(d['symbols']),3) or not np.isfinite(x).all():
        raise ValueError('Invalid coordinates')
    return d

def example(key):
    return load(Path(__file__).parent/'assets'/('demo_'+key+'.json'))

def geometry(d,layer,step=0,atoms=True):
    x=np.array(d['x'],float)
    solids=[]
    surfaces=[]
    bounds=[x]
    if d.get('periodic'):
        from .cell_edit import edges,boundary_bonds
        lines=list(edges(np.array(d['lat'])))
        solids.extend(lines)
        solids.extend(boundary_bonds(d))
        bounds.append(np.vstack([p for a,b,_,_ in lines for p in (a,b)]))
    if atoms or layer=='structure':
        colors=[d['colors'].get(s,'#91a6be') for s in d['symbols']]
        for p,s,c in zip(x,d['symbols'],colors):
            solids.append((p,p,.17 if s=='H' else .29,c))
        for i,j in d['bonds']:
            mid=(x[i]+x[j])/2
            for k in (i,j):solids.append((x[k],mid,.078,colors[k]))
    if layer=='network':
        net=d['network']
        centers=np.asarray(net['centers'],float)
        peak=max([abs(e['J_meV']) for e in net['edges']]+[1e-8])
        for e in net['edges']:
            start=centers[e['i']]
            end=start+e['vector_A']
            solids.append((start,end,.042+.16*abs(e['J_meV'])/peak,'#099575'))
            bounds.append(end[None,:])
        track=np.array(net['track'],float)
        step=max(0,min(int(step),len(track)-1))
        bounds.append(track[:step+1])
        for a,b in zip(track[:step],track[1:step+1]):
            solids.append((a,b,.23,'#f28a17'))
        for p in centers:solids.append((p,p,.38,'#14607d'))
        p=track[step]
        solids.append((p,p,.56,'#e64916'))
    elif layer!='structure':
        mesh=next(m for m in d['meshes'] if m['name']==layer)
        for phase in mesh['phases']:
            pos,faces,norm=[np.asarray(phase[k],dtype).reshape(-1,3) for k,dtype in [('v',float),('f',int),('n',float)]]
            if pos.shape!=norm.shape or faces.min()<0 or faces.max()>=len(pos) or not np.isfinite(pos).all():
                raise ValueError('Invalid surface')
            surfaces.append((pos,faces,norm,phase['color']))
            bounds.append(pos)
    points=np.vstack(bounds)
    center=(points.max(0)+points.min(0))/2
    radius=np.linalg.norm(points-center,axis=1).max()+.75
    return solids,surfaces,center,radius

def rotation(yaw,pitch):
    y,p=np.radians([yaw,pitch])
    c,s=np.cos,np.sin
    return np.array([[1,0,0],[0,c(p),-s(p)],[0,s(p),c(p)]])@np.array([[c(y),0,s(y)],[0,1,0],[-s(y),0,c(y)]])

def fit(scene,R,size,zoom=1.,pan=(0.,0.)):
    """Projected bounds of actual geometry. Pan is a fraction of the viewport."""
    solids,meshes,center,r=scene
    limits=[]
    if solids:
        ends=np.asarray([(a,b) for a,b,t,c in solids])@R[:2].T
        widths=np.asarray([t for a,b,t,c in solids])[:,None]
        limits.append((np.min(ends.min(1)-widths,0),np.max(ends.max(1)+widths,0)))
    for pos,_,_,_ in meshes:
        points=pos@R[:2].T
        limits.append((points.min(0),points.max(0)))
    lo=np.min([q[0] for q in limits],0)
    hi=np.max([q[1] for q in limits],0)
    k=.88*zoom*min(np.asarray(size)/np.maximum(hi-lo,.05))
    middle=(lo+hi)/2-np.asarray(pan)*size*[1,-1]/k
    return k,middle

def front(scene):
    """Rotate the two largest principal axes into the viewing plane."""
    items,meshes,_,_=scene
    pts=[a for a,b,t,c in items if np.array_equal(a,b)]
    if len(pts)<3:return np.eye(3)
    _,_,axes=np.linalg.svd(pts-np.mean(pts,0),full_matrices=False)
    axes[2]=np.cross(axes[0],axes[1])
    return axes

def software(scene,R,size,zoom,pan=(0,0),preview=False,background=None):
    items,meshes,center,r=scene
    w,h=size
    k,mid=fit(scene,R,size,zoom,pan)
    # Native output even on wide displays. Only temporary interaction frames
    # use a smaller grid. No intermediate resized screenshot for exports.
    plate=Plate.__new__(Plate)
    plate.s=2 if not preview and w*h<=3600000 else 1
    plate.k=k*plate.s
    plate.center=mid-R[:2]@center
    plate.w,plate.h=w*plate.s,h*plate.s
    plate.z=np.full((plate.h,plate.w),-np.inf,np.float32)
    plate.rgb=np.full((plate.h,plate.w,3),255,np.uint8)
    if background:plate.rgb[:]=np.round(255*np.array(to_rgb(background)))
    for a,b,t,color in items:
        plate.solid(R@(a-center),R@(b-center),t,color)
    for pos,faces,norm,color in meshes:
        plate.mesh((pos-center)@R.T,faces,norm@R.T,color)
    return plate.image(False)

def primitive(sphere):
    m,n=(16,24) if sphere else (1,16)
    i,j=np.mgrid[0:m+1,0:n+1].reshape(2,-1)
    a=j*2*np.pi/n
    b=i*np.pi/m
    radial=np.c_[np.cos(a),np.sin(a),a*0]
    if sphere:
        points=radial*np.sin(b[:,None])
        points[:,2]=np.cos(b)
        norm=points
    else:
        points=radial.copy()
        points[:,2]=i
        norm=radial
    ids=np.arange((m+1)*(n+1)).reshape(m+1,n+1)[:-1,:-1].ravel()
    faces=(ids[:,None]+np.array([0,1,n+1,1,n+2,n+1])).reshape(-1,3)
    return points,faces,norm

def triangles(scene):
    solids,surfaces,center,r=scene
    sphere,tube=primitive(True),primitive(False)
    parts=[]
    def add(v,f,n,c):
        parts.append(np.column_stack(((v-center)/r,n,np.broadcast_to(to_rgb(c),v.shape)))[f.ravel()].astype('f4'))
    for a,b,width,color in solids:
        axis=b-a
        length=np.linalg.norm(axis)
        if length<1e-9:
            v,f,n=sphere
            add(a+width*v,f,n,color)
        else:
            v,f,n=tube
            z=axis/length
            u=np.cross(z,np.eye(3)[np.argmin(abs(z))])
            u/=np.linalg.norm(u)
            basis=np.array([u,np.cross(z,u),z])
            add(a+(v*[width,width,length])@basis,f,n@basis,color)
    for data in surfaces:add(*data)
    return np.vstack(parts)

class Renderer:
    def __init__(self):
        import moderngl as gl
        self.ctx=c=gl.create_standalone_context(require=330,**({'backend':'egl'} if sys.platform.startswith('linux') else {}))
        self.label=c.info['GL_RENDERER']
        self.shader=c.program(vertex_shader="""#version 330
        uniform mat3 turn;
        uniform vec2 scale,offset;
        in vec3 pos,normal,pigment;
        out vec3 N,C;
        void main(){vec3 q=turn*pos; gl_Position=vec4(q.xy*scale+offset,-0.6*q.z,1.0);
          N=turn*normal;C=pigment;}""",fragment_shader="""#version 330
        in vec3 N,C; out vec4 frag;
        void main(){vec3 n=normalize(N);if(n.z<0.0)n=-n;
          vec3 l=normalize(vec3(-0.44,0.55,0.71));
          float light=0.34+0.66*max(0.0,dot(n,l));
          float spec=pow(max(0.0,dot(n,normalize(l+vec3(0,0,1)))),42.0);
          frag=vec4(C*light+vec3(0.45*spec),1.0);}""")
        self.last=None
        self.target=None
        c.enable(gl.DEPTH_TEST)
    def render(self,scene,R,size,zoom,pan=(0,0),preview=False,background=None):
        c=self.ctx
        if scene is not self.last:
            data=triangles(scene)
            if self.last is not None:
                self.array.release()
                self.buffer.release()
            self.buffer=c.buffer(data)
            self.array=c.simple_vertex_array(self.shader,self.buffer,'pos','normal','pigment')
            self.last=scene
        w,h=size
        factor=2 if not preview and w*h<=4200000 else 1
        full=(w*factor,h*factor)
        if not self.target or self.target.size!=full:
            if self.target:self.target.release()
            self.target=c.simple_framebuffer(full)
        self.target.use()
        self.target.clear(*(to_rgb(background) if background else (.965,.978,.985)),1)
        self.shader['turn'].write(R.T.astype('f4').tobytes())
        k,mid=fit(scene,R,size,zoom,pan)
        self.shader['scale'].value=tuple(2*k*scene[3]/np.asarray(size))
        self.shader['offset'].value=tuple(2*k*(R[:2]@scene[2]-mid)/np.asarray(size))
        self.array.render()
        im=Image.frombytes('RGB',full,self.target.read(), 'raw','RGB',0,-1)
        return im.resize(size,1) if factor==2 else im
    def close(self):
        self.ctx.release()
