"""Orientation of the emitting transition dipole: horizontal dipole ratio Θ of a film or a crystal facet.

    Θ = ⟨sin²θ⟩ = ⟨(p_x² + p_y²)/|p|²⟩,  θ: angle between the S1→S0 transition dipole p and the film normal
    Θ = 2/3 isotropic, 1 fully horizontal;  order parameter S = ⟨(3cos²θ − 1)/2⟩ = 1 − 3Θ/2

Transition dipole in the molecular frame: Gaussian TD output (the last "Ground to excited state transition electric
dipole moments" block and the geometry it refers to: S1 optimization → emission geometry), or given explicitly.
Orientations: (1) a film structure / trajectory (.gro, .pdb; the emitter residues mapped onto the reference by
Kabsch on the heavy atoms, film normal = z), e.g. from film-setup / film-run (vapour-deposition MD); (2) a crystal
with a contact plane (hkl) as the substrate (textured polycrystalline or epitaxial films); (3) a distribution
model, Θ(S).
"""
import re

import numpy as np

from .gaussian_io import COVALENT_RADII  # noqa: F401  (element table shared with the readers)

Z2EL = {1: "H", 5: "B", 6: "C", 7: "N", 8: "O", 9: "F", 14: "Si", 15: "P", 16: "S", 17: "Cl", 35: "Br", 53: "I"}


def read_tdm_log(path, state=1):
    """(symbols, coords Å, μ (au) of state `state`, f) from a Gaussian TD log: the last TDM block and the last
    orientation printed before it (Standard orientation unless the job used nosymm)."""
    txt = open(path, encoding="utf-8", errors="ignore").read()
    blocks = [m.start() for m in re.finditer(r"Ground to excited state transition electric dipole moments", txt)]
    if not blocks:
        raise ValueError(f"{path}: no 'Ground to excited state transition electric dipole moments' block")
    pos = blocks[-1]
    tail = txt[pos:].splitlines()[2:]
    mu, f = None, None
    for ln in tail:
        p = ln.split()
        if len(p) < 6 or not p[0].isdigit():
            break
        if int(p[0]) == state:
            mu = np.array([float(x) for x in p[1:4]])
            f = float(p[5])
    if mu is None:
        raise ValueError(f"{path}: state {state} not in the last TDM block")
    head = txt[:pos]
    geo = None
    for tag in ("Standard orientation:", "Input orientation:"):
        k = head.rfind(tag)
        if k >= 0 and (geo is None or k > geo[0]):
            geo = (k, tag)
    if geo is None:
        raise ValueError(f"{path}: no geometry before the TDM block")
    L = head[geo[0]:].splitlines()[5:]
    sym, X = [], []
    for ln in L:
        if ln.strip().startswith("---"):
            break
        p = ln.split()
        sym.append(Z2EL.get(int(p[1]), p[1]))
        X.append([float(x) for x in p[3:6]])
    return sym, np.array(X), mu, f


def theta_from_vectors(P, normal=(0, 0, 1)):
    P = np.asarray(P, float).reshape(-1, 3)
    n = np.asarray(normal, float)
    n = n / np.linalg.norm(n)
    c2 = (P @ n) ** 2 / (P ** 2).sum(1)
    th = 1 - c2
    return {"theta": float(th.mean()), "S": float((1.5 * c2 - 0.5).mean()), "n": len(P),
            "theta_sem": float(th.std(ddof=1) / np.sqrt(len(P))) if len(P) > 1 else 0.0,
            "cos2": c2}


def theta_from_S(S):
    return (2 - 2 * S) / 3


def _heavy(sym):
    return np.array([s != "H" for s in sym])


def film_theta(path, ref_sym, ref_X, mu, resname=None, normal=(0, 0, 1), frames=None, z_window=None, fit_atoms=None,
               max_rmsd=1.5):
    """Θ of the emitter residues of a film (.gro / .pdb; all frames unless `frames`). The residue atom order must be
    that of the reference (the itp order = the Gaussian input order). z_window: (z_min, z_max) Å of the centroids
    (e.g. leave out the substrate interface and the free surface). fit_atoms (0-based) / max_rmsd: as in
    refractive.film_tensor (flexible molecules). Returns dict with Θ, S, per-molecule cos²θ."""
    from .morphology import kabsch_batch, read_trajectory, split_residues, unwrap
    fr = read_trajectory(path, None, frames)
    ref_X = np.asarray(ref_X, float)
    hv = _heavy(ref_sym) if fit_atoms is None else np.asarray(fit_atoms, int)
    vecs, zs = [], []
    nres = None
    for f in fr:
        res = [(rn, idx) for rn, idx in split_residues(f) if len(idx) == len(ref_sym) and (resname is None or rn == resname)]
        if not res:
            raise ValueError(f"{path}: no residue with {len(ref_sym)} atoms" + (f" named {resname}" if resname else ""))
        nres = len(res)
        P = np.array([unwrap(f["X"][idx], f["box"]) for _, idx in res])
        R, t, rmsd = kabsch_batch(P[:, hv], ref_X[hv])
        if rmsd.max() > max_rmsd:
            raise ValueError(f"{path}: mapping RMSD up to {rmsd.max():.2f} Å — atom order differs from the reference, "
                             "or the molecule is flexible: fit on its rigid core (--fit-atoms) or raise --max-rmsd")
        vecs.append(np.einsum("mab,b->ma", R, mu))
        zs.append(P.mean(1) @ (np.asarray(normal, float) / np.linalg.norm(normal)))
    V, Z = np.concatenate(vecs), np.concatenate(zs)
    if z_window:
        keep = (Z >= z_window[0]) & (Z <= z_window[1])
        V, Z = V[keep], Z[keep]
    out = theta_from_vectors(V, normal)
    out.update(n_frames=len(fr), n_molecules=nres, z=Z)
    # depth profile (5 slabs)
    if len(Z) >= 10:
        edges = np.quantile(Z, np.linspace(0, 1, 6))
        prof = []
        for a, b in zip(edges[:-1], edges[1:]):
            m = (Z >= a) & (Z <= b)
            prof.append((float((a + b) / 2), float(1 - out["cos2"][m].mean()), int(m.sum())))
        out["profile"] = prof
    return out


def crystal_theta(cif, ref_sym, ref_X, mu, hkl=(0, 0, 1)):
    """Θ of the molecules of a crystal lying on the (hkl) plane (normal = reciprocal vector)."""
    from .crystal import find_molecules, read_cif
    from .mdsetup import match_order
    from .morphology import kabsch_batch
    crys = read_cif(cif)
    lat = np.asarray(crys["lattice"], float)
    rec = np.linalg.inv(lat).T                        # rows: reciprocal vectors (no 2π)
    nrm = np.asarray(hkl, float) @ rec
    mols = [m for m in find_molecules(crys) if len(m["symbols"]) == len(ref_sym)]
    if not mols:
        raise ValueError(f"{cif}: no molecule with {len(ref_sym)} atoms (add the missing H / remove solvent?)")
    itp = {"name": "ref", "elements": list(ref_sym), "bonds": _bonds(ref_sym, ref_X)}
    hv = _heavy(ref_sym)
    P = []
    for m in mols:
        perm = match_order(itp, m["symbols"], m["cart"])
        P.append(np.asarray(m["cart"], float)[perm])
    R, _, rmsd = kabsch_batch(np.array(P)[:, hv], np.asarray(ref_X, float)[hv])
    V = np.einsum("mab,b->ma", R, mu)
    out = theta_from_vectors(V, nrm)
    out.update(hkl=tuple(hkl), normal=(nrm / np.linalg.norm(nrm)).tolist(), rmsd_max=float(rmsd.max()),
               n_molecules=len(mols))
    return out


def scan_facets(cif, ref_sym, ref_X, mu, hmax=1):
    """Θ for all low-index facets (h, k, l ∈ −hmax…hmax, first non-zero positive)."""
    import itertools
    rows = []
    for h, k, l in itertools.product(range(-hmax, hmax + 1), repeat=3):
        v = (h, k, l)
        if v == (0, 0, 0) or next(x for x in v if x != 0) < 0 or np.gcd.reduce([abs(x) for x in v if x]) != 1:
            continue
        r = crystal_theta(cif, ref_sym, ref_X, mu, v)
        rows.append((v, r["theta"]))
    return sorted(rows, key=lambda x: -x[1])


def _bonds(sym, X):
    from .mdsetup import crystal_bonds
    return crystal_bonds(list(sym), np.asarray(X, float))


def shape(sym, X, mu=None):
    """Shape descriptors of a molecule (heavy atoms): extents L1 ≥ L2 ≥ L3 (Å, 2·√(5 λ) of the gyration tensor —
    the axes of the equivalent ellipsoid), aspect ratio L1/L2, planarity (rms distance from the best plane, Å, and
    L3/L1). With the transition dipole μ: its angles to the long axis and to the molecular plane, and Θ_flat —
    the horizontal dipole ratio if the molecular plane lies flat on the substrate (the upper bound a face-on film
    can reach); Θ_long — if only the long axis lies in the film plane with free rotation about it."""
    X = np.asarray(X, float)
    hv = _heavy(sym)
    Y = X[hv] - X[hv].mean(0)
    w, v = np.linalg.eigh(Y.T @ Y / len(Y))
    w, v = w[::-1], v[:, ::-1]
    L = 2 * np.sqrt(5 * np.clip(w, 0, None))
    out = {"L1": float(L[0]), "L2": float(L[1]), "L3": float(L[2]), "aspect": float(L[0] / max(L[1], 1e-9)),
           "flatness": float(L[2] / max(L[0], 1e-9)), "rms_plane": float(np.sqrt(w[2])), "n_heavy": int(hv.sum()),
           "disc": float(L[1] / max(L[0], 1e-9))}
    if mu is not None:
        m = np.asarray(mu, float) / np.linalg.norm(mu)
        c = m @ v                                        # components along long, short, normal
        out.update(mu_long=float(abs(c[0])), mu_short=float(abs(c[1])), mu_normal=float(abs(c[2])),
                   angle_long_deg=float(np.degrees(np.arccos(min(1.0, abs(c[0]))))),
                   angle_plane_deg=float(np.degrees(np.arcsin(min(1.0, abs(c[2]))))),
                   theta_flat=float(1 - c[2] ** 2), theta_long=float(c[0] ** 2 + 0.5 * (c[1] ** 2 + c[2] ** 2)))
    return out
