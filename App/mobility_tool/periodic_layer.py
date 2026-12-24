"""Translation-gauge independent selection of axis-aligned transport layers.

Changing the representative of site i by s_i changes t_ij to t_ij+s_i-s_j.
The integer labels below absorb this change, without touching Cartesian vectors.
"""
from collections import Counter, defaultdict
from math import fsum, isfinite


def _translation(raw):
    if raw is None:
        raise ValueError("Non-periodic edge: a lattice translation is required")
    try:
        t = tuple(int(x) for x in raw)
        if len(t) != 3 or any(x != y for x, y in zip(t, raw)):
            raise ValueError
    except (ValueError, TypeError, OverflowError) as exc:
        raise ValueError("Expected three integer lattice coordinates") from exc
    return t


def crystal_reference(crys, mols):
    """Wrapped fractional site centres, for reproducible tie breaking."""
    if crys is None or not mols or any('centroid' not in m for m in mols):
        return {}
    import numpy as np
    inv = np.linalg.inv(crys['lattice'])
    frac = np.asarray([m['centroid'] for m in mols]) @ inv
    frac -= np.floor(frac + 1e-6)  # same boundary convention as find_molecules
    return {'layer_reference': (inv.tolist(), frac.tolist())}


def _offsets(pairs, axis, preferred):
    # Build a deterministic maximum-support forest. No J dependence here:
    # the ADP code also passes a graph whose couplings encode group IDs.
    links = []
    for (i, j), labels in pairs.items():
        counts = Counter(t[axis] for t in labels)
        # Ties are common for half-cell offsets. Preserve the wrapped CIF
        # convention when available. Both x and ref shift by s_i-s_j.
        ref = preferred.get((i, j))
        step = max(counts, key=lambda x: (counts[x], -abs(x-ref[axis]) if ref else 0, x))
        links.append((-counts[step], len(labels)-counts[step], i, j, step))
    parent = {}
    def root(i):
        parent.setdefault(i, i)
        while parent[i] != i:
            parent[i] = parent[parent[i]]
            i = parent[i]
        return i

    adj = defaultdict(list)
    for _, _, i, j, step in sorted(links):
        a, b = root(i), root(j)
        if a != b:
            parent[b] = a
            adj[i].append((j, step))
            adj[j].append((i, -step))
    offsets = {}
    for i in sorted(adj):
        if i in offsets:
            continue
        offsets[i] = 0
        stack = [i]
        while stack:
            a = stack.pop()
            for b, step in adj[a]:
                if b not in offsets:
                    offsets[b] = offsets[a] + step
                    stack.append(b)
    return offsets


def physical_edges(graph):
    """One entry per physical bond in input order: (edge index, reduced t).

    Graph convention is the same as transport._bonds: both directions or
    the forward representative. The stored edge index always refers to input.
    """
    pairs = defaultdict(list)
    entries = []
    preferred = {}
    reference = graph.get('layer_reference')
    for k, (i, j, v, value, mult, raw) in enumerate(graph['edges']):
        t = _translation(raw)
        if i < j:
            pairs[i, j].append(t)
            if reference is not None and (i, j) not in preferred:
                inv, frac = reference
                preferred[i, j] = tuple(t[a] - round(sum(v[b]*inv[b][a] for b in range(3))
                                                     + frac[i][a] - frac[j][a])
                                        for a in range(3))
        elif i != j or t <= (0, 0, 0):
            continue
        entries.append((k, i, j, t))
    shifts = [_offsets(pairs, a, preferred) for a in range(3)]
    return [(k, tuple(t[a] + s.get(i, 0) - s.get(j, 0)
                      for a, s in enumerate(shifts))) for k, i, j, t in entries]


def select_axes(graph, entries=None):
    """Prefer an exact layer, else minimize discarded J², then bond count."""
    if entries is None:
        entries = physical_edges(graph)
    costs = []
    for axis in range(3):
        lost = [float(graph['edges'][k][3])**2 for k, t in entries if t[axis]]
        cost = fsum(lost)
        if not isfinite(cost):
            raise ValueError("Non-finite transfer integral")
        costs.append((cost, len(lost), -axis))
    drop = -min(costs)[2]
    return tuple(a for a in range(3) if a != drop)


def layer_edges(graph, axes, entries=None):
    axes = tuple(axes)
    if not axes or len(set(axes)) != len(axes) or not set(axes) <= {0, 1, 2}:
        raise ValueError("Expected distinct lattice axes from 0, 1, 2")
    excluded = set(range(3)).difference(axes)
    if entries is None:
        entries = physical_edges(graph)
    return [(k, t) for k, t in entries if all(t[a] == 0 for a in excluded)]


def layer_audit(graph, axes=None):
    """JSON-compatible counts and indices, including excluded physical bonds."""
    all_edges = physical_edges(graph)
    axes = select_axes(graph, all_edges) if axes is None else tuple(axes)
    kept = dict(layer_edges(graph, axes, all_edges))
    excluded = [k for k, t in all_edges if k not in kept]
    total = fsum(float(graph['edges'][k][3])**2 for k, t in all_edges)
    loss = fsum(float(graph['edges'][k][3])**2 for k in excluded)
    return dict(plane=''.join('abc'[i] for i in axes), total=len(all_edges),
                retained=len(kept), excluded_indices=excluded,
                excluded_J2_fraction=loss / total if total else None,
                reindexed=sum(t != tuple(graph['edges'][k][5]) for k, t in all_edges))


def audit_lines(rows):
    """Human-readable audit alongside existing tables without changing CSV fields."""
    for row in rows:
        for carrier, audit in row.get("layer_audit", {}).items():
            loss = audit["excluded_J2_fraction"]
            fraction = f"{loss:.3%}" if loss is not None else "n/a"
            yield (f"TLT {row['T']:g} K {carrier} {audit['plane']}: "
                   f"bonds {audit['retained']}/{audit['total']}, "
                   f"reindexed {audit['reindexed']}, excluded J² {fraction}")
