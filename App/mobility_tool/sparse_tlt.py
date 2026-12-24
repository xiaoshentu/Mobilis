"""CSR Chebyshev propagation of the displacement operator, eV and Angstrom."""
import math
import numpy as np
from scipy.sparse import csr_matrix,diags,eye
from scipy.special import ive,jv,roots_legendre
from .mobility import KB_EV

MAX_SPARSE=100000


def operators(n,a,b,J,v,site):
    """Velocity factors H_ij d_ij, including the unwrapped boundary displacement."""
    def make(x,sign):
        return csr_matrix((np.r_[x,sign*x],(np.r_[a,b],np.r_[b,a])),shape=(n,n))
    H=make(J,1)
    if site is not None:
        H=H+diags(site)
    V=[make(J*w,-1) for w in v.T]
    for op in [H]+V:
        op.eliminate_zeros()
    return H,V


def _filter(A,z,r):
    # exp[-z(A+I)] with scaled Bessel coefficients, spectrum of A in [-1,1].
    degree=math.ceil(10*math.sqrt(z)+24)
    if degree>4096:
        raise ValueError('thermal polynomial too large')
    c=ive(np.arange(degree+1),z)
    u=r
    w=A@u
    f=c[0]*u-2*c[1]*w
    for k in range(2,len(c)):
        u,w=w,2*(A@w)-u
        f+=(-2 if k%2 else 2)*c[k]*w
    return f


def _quadrature(radius,gamma,tail,n):
    # Dimensionless time s = gamma*t. Integrate exp(-s) ||[X,U]f||^2.
    span=radius*tail/gamma
    m=math.ceil(span+12*(1+span)**(1/3)+16)
    q=math.ceil(.58*span+8*(1+span)**(1/3)+20+tail)
    budget=(3*m*n+5*q*n+4*q*m+24*n)*8
    if m>5000 or budget>768*1024**2:
        raise ValueError(f'sparse workspace estimate {budget/2**20:.0f} MiB, order {m}; reduce L or split problem')
    t,w=roots_legendre(q)
    s=(t+1)*(tail/2)
    wt=np.sqrt(w*tail/2*np.exp(-s))
    k=np.arange(1,m+1)
    B=jv(k[None,:],s[:,None]*(radius/gamma))
    B*=2*wt[:,None]*(1-2*((k//2)%2))
    return [np.ascontiguousarray(B[:,i::2]) for i in (0,1)],m,budget


def _propagate(A,V,B,m,f):
    # Differentiate the Chebyshev recurrence via the lattice displacement derivation.
    n=len(f)
    u=f
    w=A@f
    d=np.empty((m,n,3))
    d[0]=np.column_stack([v@f for v in V])
    for k in range(1,m):
        d[k]=A@d[k-1]
        for j,v in enumerate(V):
            d[k,:,j]+=v@w
        d[k]*=2
        if k>1:
            d[k]-=d[k-2]
        u,w=w,2*(A@w)-u
    G=np.zeros((3,3))
    for i,b in enumerate(B):
        y=(b@d[i::2].reshape(b.shape[1],3*n)).reshape(-1,3)
        G+=y.T@y
        del y
    return G


def sparse_L2(H,V,T,gamma,probes=12,seed=1,tail=16.,basis=False):
    """Return L2 and diagnostic metadata. Full basis only for small reference tests."""
    n=H.shape[0]
    if (not np.isfinite([T,gamma,tail]).all() or min(T,gamma)<=0 or not 10<=tail<=32
            or type(probes)!=int or probes<2 or (basis and n>128)):
        raise ValueError('require positive thermal scales, >=2 probes, 10<=tail<=32, basis N<=128')
    diagonal=H.diagonal()
    off=np.asarray(abs(H).sum(axis=1)).ravel()-np.abs(diagonal)
    low=float(np.min(diagonal-off))
    high=float(np.max(diagonal+off))
    radius=(high-low)*.50000001
    if radius<=0 or not math.isfinite(radius):
        raise ValueError('invalid spectral width')
    A=(H-eye(n,format='csr')*((high+low)/2))/radius
    V=[v/radius for v in V]
    B,m,mem=_quadrature(radius,gamma,tail,n)
    rng=np.random.default_rng(seed)
    grams=[]; norms=[]
    for i in range(n if basis else probes):
        r=np.zeros(n) if basis else 2.*rng.integers(0,2,n)-1.
        if basis:
            r[i]=1
        f=_filter(A,radius/(2*KB_EV*T),r)
        norms.append(f@f)
        grams.append(_propagate(A,V,B,m,f))
    g=np.array(grams)
    z=np.array(norms)
    if not np.isfinite(g).all() or not np.isfinite(z).all() or min(z)<=1e-18:
        raise ValueError('unstable thermal filter')
    mean=g.sum(0)/z.sum()
    err=0.
    if not basis:
        if np.min(z.sum()-z)<=0:
            raise ValueError('insufficient effective thermal samples')
        jack=(g.sum(0)-g)/(z.sum()-z)[:,None,None]
        err=float(np.linalg.norm(jack.std(0))*np.sqrt(len(z)-1))
    return mean,dict(order=m,quadrature=len(B[0]),nnz=int(H.nnz),radius_eV=radius,
                     workspace_MiB=mem/2**20,trace_se_A2=err,tail=tail,probes=len(z))


def options(p):
    p.add_argument('--engine',choices=['dense','sparse','auto'],default='dense',
                   help='auto selects sparse above 1500 sites, dense otherwise')
    p.add_argument('--probes',type=int,default=12,help='random trace probes per realization')
    p.add_argument('--tail',type=float,default=16.,help='dimensionless propagation cutoff, 10 to 32')
