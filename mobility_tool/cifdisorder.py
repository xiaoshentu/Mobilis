# -*- coding: utf-8 -*-
"""Static disorder of a crystal structure as an ensemble of dimers (v2.14, cif-audit and crystal-bench --disorder).

Disordered CIFs (thiophene flips of TES-ADT, cyano positions of PDIF-CN2, partially occupied ring N of Cy6-BQQDI,
two conformations of the TIPS groups …) list two or more alternative positions per disorder assembly, each with an
occupancy. Reading only the main component (as before v2.14) drops the minor one completely. Here every molecule is
assumed to take variant v of its assembly with probability p_v (the normalized occupancy), independently of its
neighbours, and each dimer group is computed for every pair of variants (v, w):

    ⟨J⟩   = Σ_vw p_v p_w J_vw                  (mean coupling: band / transient-localization picture)
    ⟨J²⟩  = Σ_vw p_v p_w J_vw²                 (what hopping rates average: k ∝ J²)
    σ_st  = √(⟨J²⟩ − ⟨J⟩²)                      (static off-diagonal disorder of the bond)

Hopping uses √⟨J²⟩; the transient-localization model uses ⟨J⟩ and adds σ_st in quadrature to the thermal
(dynamic) spread of each bond — a Gaussian stand-in for the discrete variants, without site correlations.
Assemblies whose minor occupancy is below min_minor (default 0.10) are left at the main component.
"""
import itertools
import math

import numpy as np

MIN_MINOR = 0.10
MAX_VARIANTS = 8


def significant(info, min_minor=MIN_MINOR):
    """Assemblies with at least two groups and a minor group of occupancy ≥ min_minor:
    [{'assembly', 'groups': [(group, p)], 'n_atoms'}], p normalized, main group first."""
    out = []
    for d in info or []:
        g = d["groups"]
        if len(g) < 2:
            continue
        tot = sum(g.values()) or 1.0
        ps = sorted(((k, v / tot) for k, v in g.items()), key=lambda kv: -kv[1])
        keep = [ps[0]] + [kv for kv in ps[1:] if kv[1] >= min_minor]
        if len(keep) < 2:
            continue
        t2 = sum(p for _, p in keep)
        out.append({"assembly": d["assembly"], "groups": [(k, p / t2) for k, p in keep], "n_atoms": d["n_atoms"]})
    return out


def variants(info, min_minor=MIN_MINOR):
    """Molecular variants: [{'label', 'choice': {assembly: group}, 'p'}], main variant first. Assemblies vary
    independently (product), at most MAX_VARIANTS variants (least likely dropped, probabilities renormalized)."""
    sig = significant(info, min_minor)
    if not sig:
        return []
    combos = []
    for pick in itertools.product(*[a["groups"] for a in sig]):
        choice = {a["assembly"]: g for a, (g, _) in zip(sig, pick)}
        p = float(np.prod([q for _, q in pick]))
        combos.append((p, choice))
    combos.sort(key=lambda t: -t[0])
    combos = combos[:MAX_VARIANTS]
    tot = sum(p for p, _ in combos)
    return [{"label": "+".join(f"{a}{g}" for a, g in c.items()), "choice": c, "p": p / tot} for p, c in combos]


def _match(mols, lattice, centroid):
    """Atoms of the molecule of mols nearest (with a lattice translation) to centroid."""
    L = np.asarray(lattice, float)
    inv = np.linalg.inv(L)
    best = None
    for m in mols:
        d = np.asarray(centroid) - np.asarray(m["centroid"])
        n = np.round(d @ inv)
        r = d - n @ L
        dist = float(np.linalg.norm(r))
        if best is None or dist < best[0]:
            best = (dist, m, n @ L)
    dist, m, t = best
    return [(s, *(np.asarray(x) + t)) for s, x in zip(m["symbols"], m["cart"])], dist


def ensemble_couplings(cif, cutoff=4.0, min_minor=MIN_MINOR, frontier="auto", crys=None, mols=None, on_progress=None):
    """Dimer groups of the main structure, each computed for every pair of molecular variants.
    Returns None for an ordered structure, else {'variants', 'groups': {gid: {...}}, 'warnings'}."""
    from .crystal import find_dimers, find_molecules, read_cif
    from .eht import auto_couplings
    from .workflow import _dmin
    crys = crys or read_cif(cif)
    var = variants(crys.get("disorder_info"), min_minor)
    if len(var) < 2:
        return None
    mols = mols or find_molecules(crys)
    res = find_dimers(crys, mols, ref=0, cutoff=cutoff)
    per = []
    warn = []
    for v in var:
        cv = read_cif(cif, disorder=v["choice"])
        try:
            per.append((cv, find_molecules(cv)))
        except ValueError as e:
            raise ValueError(f"variant {v['label']}: {e}")
    ca = np.mean([x for _, x in res["atoms_a"]], axis=0)
    out = {}
    worst = 0.0
    for n, g in enumerate(res["groups"]):
        d = g["members"][0]
        cb = np.mean([x for _, x in d["atoms_b"]], axis=0)
        A = []
        B = []
        for cv, mv in per:
            a_, da = _match(mv, cv["lattice"], ca)
            b_, db = _match(mv, cv["lattice"], cb)
            worst = max(worst, da, db)
            A.append(a_)
            B.append(b_)
        J = {"hole": np.zeros((len(var), len(var))), "electron": np.zeros((len(var), len(var)))}
        first = None
        for i in range(len(var)):
            for j in range(len(var)):
                r = auto_couplings(A[i], B[j], mode=frontier or "plain", ref_a=A[0] if i else None,
                                   ref_b=B[0] if j else None)
                if first is None:
                    first = r
                for c in J:
                    J[c][i, j] = r[c]
        p = np.array([v["p"] for v in var])
        P = np.outer(p, p)
        row = {"r_centroid": d["r_centroid"], "multiplicity": len(g["members"]), "d_min": _dmin(A[0], B[0]),
               "weights": {c: first["check"][c]["weights"] for c in ("hole", "electron")},
               "J_variants": {c: J[c].tolist() for c in J}}
        for c, M in J.items():
            mean = float((P * M).sum())
            ms = float((P * M ** 2).sum())
            row[c] = mean
            row[c + "_rms"] = math.sqrt(ms)
            row[c + "_sd"] = math.sqrt(max(ms - mean ** 2, 0.0))
            row[c + "_main"] = float(M[0, 0])
        out[g["id"]] = row
        if on_progress:
            on_progress(n + 1, len(res["groups"]))
    if worst > 1.0:
        warn.append(f"variants matched with a centroid shift up to {worst:.2f} Å: check the disorder groups")
    return {"variants": var, "groups": out, "warnings": warn,
            "assemblies": significant(crys.get("disorder_info"), min_minor)}


def summary(ens):
    """Per carrier: ⟨J²⟩/J_main² of the strongest group, Σ⟨J²⟩/ΣJ_main² over all groups (≈ change of the hopping
    mobility), largest relative static spread σ_st/√⟨J²⟩."""
    out = {}
    for c in ("hole", "electron"):
        g = ens["groups"].values()
        num = sum(r["multiplicity"] * r[c + "_rms"] ** 2 for r in g)
        den = sum(r["multiplicity"] * r[c + "_main"] ** 2 for r in g)
        top = max((r[c + "_rms"] for r in g), default=0.0)
        rel = max((r[c + "_sd"] / r[c + "_rms"] for r in g if r[c + "_rms"] > max(1e-6, 0.1 * top)), default=0.0)
        out[c] = {"hop_ratio": num / den if den > 0 else None, "max_rel_sd": rel}
    return out
