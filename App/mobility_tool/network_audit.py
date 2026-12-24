"""Audit periodic connectivity without changing the production selector or input files."""
from itertools import permutations
from collections import defaultdict
import math
import numpy as np
from .periodic_layer import physical_edges, select_axes, layer_edges, _translation
from .collective import _ranks
from .audit_inputs import CARRIERS


def graph_from_record(d, carrier):
    if d["schema"] != "mobilis-layer-input-1" or d["source"]["unit"] != "meV":
        raise ValueError("unsupported schema or coupling unit")
    n = d["n_sites"]
    if type(n) is not int or not 1 <= n <= 100000:
        raise ValueError("invalid site count")
    edges, groups, seen = [], [], {}
    inv, frac = map(lambda x: np.asarray(x,float),d["layer_reference"])
    if inv.shape!=(3,3) or frac.shape!=(n,3) or not np.isfinite(inv).all() or not np.isfinite(frac).all() or abs(np.linalg.det(inv))<1e-15:
        raise ValueError("invalid reference cell")
    for i,j,v,raw,g in d["edges"]:
        if any(type(k) is not int or not 0<=k<n for k in (i,j)):
            raise ValueError("invalid site")
        t = _translation(raw)
        v = np.asarray(v,float)
        w = float(d["stats"][str(g)][carrier]["mean"])/1000.
        if v.shape!=(3,) or not np.isfinite(v).all() or not np.linalg.norm(v) or not math.isfinite(w):
            raise ValueError("invalid Cartesian vector or J")
        key = i,j,t
        if key in seen or (i==j and not any(t)):
            raise ValueError("duplicate edge or on-site term")
        seen[key] = g,v
        edges.append((i,j,v,w,1,t))
        groups.append(g)
    if not edges:
        raise ValueError("empty graph")
    # A physical vector must agree with the labels up to one fixed integer
    # image per site. Propagate the offsets, including on disconnected graphs.
    adj = defaultdict(list)
    for (i,j,t),(g,v) in seen.items():
        back = seen.get((j,i,tuple(-x for x in t)))
        if back is None or back[0]!=g or not np.allclose(back[1],-v,atol=1e-6,rtol=0):
            raise ValueError("missing or mismatched reverse bond")
        shift = v@inv - frac[j] + frac[i] - t
        if not np.allclose(shift,np.rint(shift),atol=1e-5,rtol=0):
            raise ValueError("bond vector does not match cell")
        adj[i].append((j,np.rint(shift).astype(int)))
    offset = {}
    for root in range(n):
        if root in offset:
            continue
        offset[root] = np.zeros(3,int)
        stack = [root]
        while stack:
            i = stack.pop()
            for j,delta in adj[i]:
                want = offset[i]+delta
                if j not in offset:
                    offset[j] = want
                    stack.append(j)
                elif not np.array_equal(offset[j],want):
                    raise ValueError("inconsistent image shifts around a cycle")
    return dict(n_sites=n,edges=edges,edge_group=groups,layer_reference=d["layer_reference"])


def ranks(graph, entries, fraction=0.):
    adj = [[] for _ in range(graph["n_sites"])]
    peak = max((abs(e[3]) for e in graph["edges"]),default=0.)
    for k,t in entries:
        i,j,v,w,_,_ = graph["edges"][k]
        for a,b,sign in ((i,j,1),(j,i,-1)):
            adj[a].append((b,sign*np.asarray(t,int),sign*v,k,abs(w)))
    return _ranks(adj,peak*fraction)


def legacy(graph, entries):
    weights = np.zeros(3)
    for e in graph["edges"]:
        weights += (np.array(e[5])!=0)*e[3]**2
    axes = tuple(sorted(map(int,np.argsort(weights)[::-1][:2])))
    return axes, [(k,graph["edges"][k][5]) for k,t in entries
                  if all(a in axes or not x for a,x in enumerate(graph["edges"][k][5]))]


def _plane(axes):
    return ''.join("abc"[i] for i in axes)


def invariance(graph, entries, axes, trials):
    rng = np.random.default_rng(2172)
    old_axes,old = legacy(graph,entries)
    old_set = {k for k,t in old}
    old_changes = 0
    for _ in range(trials):
        shifts = rng.integers(-5,6,(graph["n_sites"],3))
        moved = dict(graph,edges=[(i,j,v,w,m,tuple(t+shifts[i]-shifts[j]))
                                 for i,j,v,w,m,t in graph["edges"]])
        reduced = physical_edges(moved)
        if reduced!=entries or select_axes(moved,reduced)!=axes:
            raise ValueError("periodic image invariance failure")
        a,b = legacy(moved,reduced)
        old_changes += int(a!=old_axes or {k for k,t in b}!=old_set)
    # Relabelling the three coordinates must preserve cycle ranks. Exact
    # plane ties are reported separately, never asserted to be unique.
    reference = ranks(graph, entries)
    for order in permutations(range(3)):
        mapped = [(k,tuple(t[i] for i in order)) for k,t in entries]
        if ranks(graph,mapped)!=reference:
            raise ValueError("axis permutation changed rank")
    return old_changes


def audit_record(d, carrier, trials=5, loss_limit=.05):
    if not 1<=trials<=1000 or not 0<=loss_limit<=1:
        raise ValueError("invalid audit settings")
    graph = graph_from_record(d,carrier)
    entries = physical_edges(graph)
    axes = select_axes(graph,entries)
    kept = layer_edges(graph,axes,entries)
    oldaxes,old = legacy(graph,entries)
    oldset, newset = ({k for k,t in pairs} for pairs in (old,kept))
    weights = {k:graph['edges'][k][3]**2 for k,t in entries}
    total = math.fsum(weights.values())
    def loss(indices):
        return math.fsum(w for k,w in weights.items() if k not in indices)/total if total else None
    oldloss, newloss = loss(oldset),loss(newset)
    full = ranks(graph,entries)
    strong = {str(f):ranks(graph,entries,f/100.) for f in (35,50,70)}
    plane = ranks(graph,kept)
    legacy_rank = ranks(graph,old)
    changes = invariance(graph,entries,axes,trials)
    reasons = []
    if not total:
        reasons.append("no_signal")
    if newloss is not None and newloss>oldloss+1e-10:
        reasons.append("increased_loss")
    if oldset!=newset:
        reasons.append("bonds_changed")
    if axes!=oldaxes:
        reasons.append("plane_changed")
    if newloss is not None and newloss>=loss_limit and newloss>0:
        reasons.append("layer_loss")
    if any(x<min(2,y) for x,y in zip(plane,full)):
        reasons.append("rank_drop")
    if min(full)==0:
        reasons.append("finite_component")
    if d.get('omitted_sites'):
        reasons.append("omitted_sites")
    if d.get("warnings"):
        reasons.append("source_notes")
    def describe(k,t):
        i,j,v,w,_,raw=graph["edges"][k]
        return dict(edge=k,group=graph["edge_group"][k],i=i,j=j,raw=list(raw),
                    reduced=list(map(int,t)),vector_A=v.tolist(),abs_J_meV=abs(w)*1000,
                    old=k in oldset,new=k in newset)
    return dict(name=d["name"],carrier=carrier,model=d["source"]["model"],geometry=d['geometry'],
                sha256=d['sha256'],sites=graph['n_sites'],bonds=len(entries),old_plane=_plane(oldaxes),
                new_plane=_plane(axes),old_count=len(old),new_count=len(kept),
                added=len(newset-oldset),removed=len(oldset-newset),old_loss=oldloss,new_loss=newloss,
                rank=max(full),rank50=max(strong["50"]),old_rank=max(legacy_rank),new_rank=max(plane),
                rank_per_site=full,strong_ranks=strong,layer_ranks=plane,legacy_ranks=legacy_rank,
                legacy_changes=changes,image_tests=trials,rank_permutations=6,
                flags=reasons,notes=d.get('warnings',[]),bonds_detail=[describe(k,t) for k,t in entries])


def replay(d, carrier, energy=5., realizations=16, seed=1):
    """Repeat only transport, using the original thermal means and fluctuations."""
    from .transport import tlt_mobility, bond_index
    src = d['source']
    if src['model']!='CEDS_MD' or not math.isfinite(energy) or energy<=0 or realizations<1:
        raise ValueError("require CEDS_MD statistics, positive energy and sample count")
    graph = graph_from_record(d,carrier)
    axes = select_axes(graph)
    L = max(8,round(math.sqrt(900/graph["n_sites"])))
    sizes = tuple(L if i in axes else 1 for i in range(3))
    if L*L*graph["n_sites"]>2500:
        raise ValueError("supercell too large for automatic dense replay")
    sig = {k:d['stats'][str(graph["edge_group"][e])][carrier]['std']/1000.
           for k,e in enumerate(bond_index(graph,axes))}
    if not sig or any(not math.isfinite(x) or x<0 for x in sig.values()):
        raise ValueError("invalid or absent bond disorder")
    out = tlt_mobility(graph,src['T_K'],carrier,sig,energy/1000.,sizes,axes,realizations,seed)
    new = out['mu_principal'][:2].tolist()
    old = src['archived'][carrier]
    return dict(T_K=src['T_K'],energy_meV=energy,realizations=realizations,seed=seed,sizes=sizes,
                archived=old,recomputed=new,delta_pct=[100*(a/b-1) if b else None for a,b in zip(new,old)])
