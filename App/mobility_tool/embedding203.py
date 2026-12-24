"""Small-cell reference. 3D conducting Ewald permanent field, finite Thole response."""
import itertools
import json
from pathlib import Path
import numpy as np
from scipy.special import erfc
from .polar import Thole,COUL
from .reference204 import save


def shifts(box,radius):
    bounds=np.ceil(radius*np.linalg.norm(np.linalg.inv(box),axis=0)).astype(int)
    if np.prod(2*bounds.astype(float)+1)>2000000:
        raise ValueError("too many lattice images for reference solver")
    for k in itertools.product(*(range(-i,i+1) for i in bounds)):
        shift=np.asarray(k)@box
        if np.linalg.norm(shift)<=radius+1e-9:
            yield shift


def permanent(box,x,mol,q,mu,Q,eta=.3,accuracy=1e-9):
    """Intermolecular potential and electric field. Q follows r.Q.r / r^5."""
    box,x,mol,q,mu,Q=[np.asarray(a,float) for a in (box,x,mol,q,mu,Q)]
    n=len(x)
    for a,shape in zip((box,x,mol,q,mu,Q),[(3,3),(n,3),(n,),(n,),(n,3),(n,3,3)]):
        if a.shape!=shape or not np.isfinite(a).all():
            raise ValueError("invalid shape or nonfinite embedding data")
    vol=abs(np.linalg.det(box))
    if not n or vol<1e-6 or not np.isfinite(eta) or eta<=0 or not 0<accuracy<.01:
        raise ValueError("invalid box or Ewald settings")
    if abs(q.sum())>1e-6:
        raise ValueError("permanent cell must be neutral to 1e-6 e")
    if not np.allclose(Q,Q.transpose(0,2,1),atol=1e-9,rtol=0) or np.max(abs(np.trace(Q,axis1=1,axis2=2)))>1e-7:
        raise ValueError("quadrupoles must be symmetric and traceless")
    scale=np.sqrt(-np.log(accuracy))+1
    rc=scale/eta
    span=np.linalg.norm(np.ptp(x,axis=0))
    c=2*eta/np.sqrt(np.pi)
    phi=-c*q
    E=2*c*eta**2/3*mu
    for shift in shifts(box,rc+span):
        home=not np.any(shift)
        for i in range(n):
            r=x[i]-x-shift
            dist=np.linalg.norm(r,axis=1)
            if home:
                dist[i]=np.inf
            if dist.min()<1e-6:
                raise ValueError("periodic atom collision")
            keep=dist<=rc
            # Subtract bare intramolecular terms at the home image only.
            for bare in ([False,True] if home else [False]):
                hit=(mol==mol[i]) & np.isfinite(dist) if bare else keep
                if not hit.any():
                    continue
                d=dist[hit]; v=r[hit]; h=mu[hit]; z=q[hit]
                t=np.einsum('nij,nj->ni',Q[hit],v)
                u=(v*h).sum(1); w=(t*v).sum(1)/3
                G=-1/d if bare else erfc(eta*d)/d
                exp=0 if bare else c*np.exp(-(eta*d)**2)
                B=(G+exp)/d**2
                C=(3*B+2*eta**2*exp)/d**2
                D=(5*C+4*eta**4*exp)/d**2
                phi[i]+=np.sum(z*G+B*u+C*w)
                E[i]+=((z*B+C*u+D*w)@v-B@h-2/3*C@t)
    reciprocal=2*np.pi*np.linalg.inv(box).T
    for k in shifts(reciprocal,2*eta*scale):
        k2=k@k
        if k2==0:
            continue
        a=np.exp(1j*(x@k))
        rho=a.conj()@(q-1j*(mu@k)-np.einsum('i,nij,j->n',k,Q,k)/3)
        term=4*np.pi/vol*np.exp(-k2/(4*eta**2))/k2*rho*a
        phi+=term.real
        E+=term.imag[:,None]*k
    return phi,E


def scan(data,radii,eta=.3,tol=1e-6,maxiter=300):
    box=np.array(data["cell_A"],float)
    x=np.array(data["xyz_A"],float)
    n=len(x)
    mol=np.asarray(data["mol"],int)
    q=np.array(data["q_e"],float);dq=np.array(data["delta_q_e"],float)
    alpha=np.array(data["alpha_A3"],float)
    mu=np.array(data.get("mu_eA",np.zeros((n,3))),float)
    Q=np.array(data.get("theta_eA2",np.zeros((n,3,3))),float)
    center=int(data["center"])
    radii=list(map(float,radii))
    if not radii or not np.isfinite(radii+[tol]).all() or min(radii)<=0 or tol<=0 or maxiter<1 or radii!=sorted(set(radii)):
        raise ValueError("use increasing positive radii, iteration count and tolerance")
    if alpha.shape!=(n,) or dq.shape!=(n,) or not np.isfinite([alpha,dq]).all() or np.any(alpha<=0):
        raise ValueError("invalid alpha or delta_q")
    if center not in mol or np.any(dq[mol!=center]!=0) or abs(abs(dq.sum())-1)>1e-5:
        raise ValueError("one central molecule must carry a unit charge change")
    phi,E=permanent(box,x,mol,q,mu,Q,eta)
    origin=x[mol==center].mean(0)
    extent=max(np.linalg.norm(x-origin,axis=1))
    clusters=[]
    for v in shifts(box,max(radii)+extent):
        for m in np.unique(mol):
            ids=np.flatnonzero(mol==m)
            distance=np.linalg.norm(x[ids].mean(0)+v-origin)
            if distance<=max(radii):
                clusters.append((distance,ids,v,m==center and not v.any()))
    results=[]
    for R in radii:
        active=[t for t in clusters if t[0]<=R]
        if sum(len(t[1]) for t in active)>5000:
            raise ValueError("reference limit 5000 polarizable atoms")
        xyz=np.vstack([x[i]+v for _,i,v,_ in active])
        ids=np.concatenate([t[1] for t in active])
        group=np.repeat(np.arange(len(active)),[len(t[1]) for t in active])
        delta=np.concatenate([dq[i]*home for _,i,v,home in active])
        solver=Thole(xyz,alpha[ids],group)
        dE=solver.charge_field(delta)[:,:,0]
        fields=np.stack([E[ids],dE],axis=2)
        induced=solver.solve(fields,tol=tol/10,maxiter=maxiter)
        residual=induced/alpha[ids,None,None]-solver.dipole_field(induced)-fields
        rel=np.linalg.norm(residual,axis=(0,1))/np.maximum(np.linalg.norm(fields,axis=(0,1)),1e-15)
        if not np.isfinite(rel).all() or max(rel)>tol:
            raise ValueError("unconverged Thole response")
        static=COUL*float(dq@phi)
        cross=-COUL*float((induced[:,:,0]*dE).sum())
        pol=-.5*COUL*float((induced[:,:,1]*dE).sum())
        if pol>1e-9:
            raise ValueError("unstable response")
        total=static+cross+pol
        results.append(dict(radius_A=R,atoms=len(ids),iterations=solver.iterations,
            residual=float(max(rel)),static_eV=static,cross_eV=cross,induction_eV=pol,
            total_eV=total,change_meV=1000*abs(total-results[-1]["total_eV"]) if results else None))
    return results


def run(a):
    d=json.loads(Path(a.input).read_text(encoding="utf-8-sig"))
    r=scan(d,a.radii,a.eta,a.tol,a.iterations)
    if not np.isfinite(a.threshold) or a.threshold<=0:
        raise ValueError("positive threshold required")
    converged=len({x["atoms"] for x in r[-3:]})==3 and all(row["change_meV"]<=a.threshold for row in r[-2:])
    return save("embedding",[a.input],dict(shells=r),dict(last=r[-1],eta=a.eta,
        response="finite Thole shell",boundary="3D conducting Ewald",threshold_meV=a.threshold,
        last_two_within_tolerance=converged),not converged)
