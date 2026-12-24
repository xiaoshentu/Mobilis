# -*- coding: utf-8 -*-
"""Coarse-grained (CG) models of organic semiconductor molecules: mapping of the atoms onto beads, mapping of
all-atom MD frames onto CG frames, and bonded CG parameters from the mapped distributions (Boltzmann inversion).

Mapping (automatic): each ring becomes ring_beads beads (fused-ring atoms go to the first ring), the remaining heavy
atoms are grouped along the bond graph into beads of at most `size` heavy atoms (single leftovers join the smallest
neighbouring bead), hydrogens follow their heavy atom. A mapping file can be given instead: one bead per line,
"NAME: 1-6,13,14" (atom numbers from 1). Bead positions are centres of mass.
Bead types: beads with the same composition and ring character share a type (T1, T2, …).

Bonded parameters by Boltzmann inversion of the mapped all-atom distributions at temperature T:
    bonds   U(r) = −kT ln[P(r)/r²],      harmonic: r0 = ⟨r⟩, k_b = kT / var(r)
    angles  U(θ) = −kT ln[P(θ)/sin θ],   harmonic: θ0 = ⟨θ⟩, k_θ = kT / var(θ)
The Gaussian estimates equal the minimum and curvature of U for unimodal distributions; bimodal distributions are
flagged (use the written tables instead of the harmonic form). Non-bonded parameters of the beads are an initial
guess (σ from the bead volume, ε = 2 kJ/mol) to be refined against the all-atom density / RDF."""
import json

from pathlib import Path

import numpy as np

KB = 0.0083144626           # kJ mol⁻¹ K⁻¹
VDW = {"H": 1.10, "C": 1.70, "N": 1.55, "O": 1.52, "F": 1.47, "S": 1.80, "Si": 2.10, "P": 1.80, "Cl": 1.75,
       "Br": 1.85, "B": 1.92, "Se": 1.90, "Ir": 2.00, "Pt": 1.75, "Cu": 1.40, "Zn": 1.39}


def _bonds(symbols, X):
    from .viewer import bonds_for
    return [tuple(map(int, p)) for p in bonds_for(list(symbols), np.asarray(X, float))]


def auto_mapping(symbols, X, ring_beads=1, size=4):
    """[[atom indices of bead 0], …] (0-based, hydrogens included)."""
    from .topology import _rings
    sym = list(symbols)
    n = len(sym)
    bonds = _bonds(sym, X)
    adj = [[] for _ in range(n)]
    for i, j in bonds:
        adj[i].append(j); adj[j].append(i)
    heavy = [i for i in range(n) if sym[i] != "H"]
    owner = -np.ones(n, int)
    beads = []
    rings = sorted((r for r in _rings(sym, np.asarray(X, float)) if all(sym[a] != "H" for a in r)),
                   key=lambda r: (len(r), min(r)))
    for r in rings:
        free = [a for a in _ring_order(r, adj) if owner[a] < 0]
        if not free:
            continue
        parts = np.array_split(np.array(free), min(ring_beads, len(free)))
        for p in parts:
            if len(p):
                owner[p] = len(beads)
                beads.append([int(a) for a in p])
    # remaining heavy atoms: BFS chunks of ≤ size
    for s in heavy:
        if owner[s] >= 0:
            continue
        chunk, queue = [], [s]
        seen = {s}
        while queue and len(chunk) < size:
            a = queue.pop(0)
            if owner[a] >= 0:
                continue
            chunk.append(a)
            for b in adj[a]:
                if b not in seen and sym[b] != "H" and owner[b] < 0:
                    seen.add(b); queue.append(b)
        owner[chunk] = len(beads)
        beads.append(chunk)
    # single-atom beads join the smallest bonded neighbour bead
    for k, b in enumerate(beads):
        if len(b) == 1 and len(beads) > 1:
            nbr = {int(owner[x]) for x in adj[b[0]] if sym[x] != "H" and owner[x] != k and owner[x] >= 0}
            if nbr:
                tgt = min(nbr, key=lambda q: len(beads[q]))
                beads[tgt].append(b[0]); owner[b[0]] = tgt; beads[k] = []
    keep = [b for b in beads if b]
    owner = -np.ones(n, int)
    for k, b in enumerate(keep):
        owner[b] = k
    for i in range(n):
        if sym[i] == "H":
            hv = [j for j in adj[i] if sym[j] != "H"]
            if hv:
                keep[owner[hv[0]]].append(i); owner[i] = owner[hv[0]]
    lost = [i for i in range(n) if owner[i] < 0]
    if lost:
        raise ValueError(f"atoms not assigned to a bead: {[i + 1 for i in lost]} (isolated atoms?)")
    return [sorted(b) for b in keep]


def _ring_order(r, adj):
    """Atoms of a ring in cyclic order (so that split beads are contiguous)."""
    rs = set(r)
    order = [min(r)]
    while len(order) < len(r):
        nxt = [b for b in adj[order[-1]] if b in rs and b not in order]
        if not nxt:
            return sorted(r)
        order.append(min(nxt))
    return order


def read_mapping_file(path, n_atoms):
    beads, names = [], []
    for ln in Path(path).read_text(encoding="utf-8").splitlines():
        ln = ln.split("#")[0].strip()
        if not ln:
            continue
        name, _, rest = ln.partition(":")
        idx = []
        for part in rest.replace(",", " ").split():
            if "-" in part:
                a, b = part.split("-")
                idx += list(range(int(a), int(b) + 1))
            else:
                idx.append(int(part))
        beads.append([i - 1 for i in idx]); names.append(name.strip())
    flat = sorted(i for b in beads for i in b)
    if flat != list(range(n_atoms)):
        miss = sorted(set(range(n_atoms)) - set(flat))
        dup = sorted({i for i in flat if flat.count(i) > 1})
        raise ValueError(f"{Path(path).name}: every atom must be in exactly one bead (missing {[i + 1 for i in miss]}, "
                         f"repeated {[i + 1 for i in dup]})")
    return beads, names


def describe(symbols, X, beads, names=None):
    """Mapping dictionary: bead names, atoms, masses, types, bead bonds, reference CG coordinates."""
    from .mdsetup import MASS
    sym = list(symbols)
    X = np.asarray(X, float)
    m = np.array([MASS.get(s, 12.0) for s in sym])
    owner = np.empty(len(sym), int)
    for k, b in enumerate(beads):
        owner[b] = k
    bb = sorted({tuple(sorted((int(owner[i]), int(owner[j])))) for i, j in _bonds(sym, X) if owner[i] != owner[j]})
    sig, types, tname = {}, [], {}
    for b in beads:
        comp = {}
        for i in b:
            comp[sym[i]] = comp.get(sym[i], 0) + 1
        key = ",".join(f"{e}{comp[e]}" for e in sorted(comp))
        if key not in tname:
            tname[key] = f"T{len(tname) + 1}"
        types.append(tname[key])
        sig[tname[key]] = key
    vol = [sum(4 / 3 * np.pi * VDW.get(sym[i], 1.7) ** 3 for i in b) * 0.62 for b in beads]   # overlap factor
    return {"n_atoms": len(sym), "symbols": sym,
            "beads": [{"name": (names[k] if names else f"B{k + 1}"), "atoms": [int(i) for i in b],
                       "mass": float(m[b].sum()), "type": types[k],
                       "sigma_nm": float(2 * (3 * vol[k] / (4 * np.pi)) ** (1 / 3) / 10 * 0.89)}
                      for k, b in enumerate(beads)],
            "bonds": [list(p) for p in bb], "types": sig,
            "ref_cg_A": cg_positions(X[None], beads, m)[0].tolist()}


def cg_positions(P, beads, masses):
    """Centres of mass of the beads for molecules P (M, nat, 3)."""
    out = np.empty((P.shape[0], len(beads), 3))
    for k, b in enumerate(beads):
        w = masses[b] / masses[b].sum()
        out[:, k] = np.einsum("a,mac->mc", w, P[:, b])
    return out


def map_frames(frames, mapping, resname=None):
    """CG frames (gro dictionaries, bead names, one residue per molecule) of all-atom frames."""
    from .mdsetup import MASS
    from .morphology import split_residues, unwrap
    beads = [b["atoms"] for b in mapping["beads"]]
    m = np.array([MASS.get(s, 12.0) for s in mapping["symbols"]])
    nat = mapping["n_atoms"]
    out = []
    for f in frames:
        res = [(rn, idx) for rn, idx in split_residues(f) if len(idx) == nat and (resname is None or rn == resname)]
        if not res:
            raise ValueError(f"no residue with {nat} atoms" + (f" named {resname}" if resname else ""))
        P = np.array([unwrap(f["X"][idx], f["box"]) for _, idx in res])
        C = cg_positions(P, beads, m)
        names, resid, resn = [], [], []
        for r, (rn, _) in enumerate(res):
            names += [b["name"] for b in mapping["beads"]]
            resid += [r + 1] * len(beads)
            resn += [rn] * len(beads)
        out.append({"names": names, "resid": np.array(resid), "resname": resn, "X": C.reshape(-1, 3),
                    "box": f["box"], "title": "CG " + f.get("title", "")})
    return out


def angles_from_bonds(bonds, n):
    adj = [[] for _ in range(n)]
    for i, j in bonds:
        adj[i].append(j); adj[j].append(i)
    out = set()
    for j in range(n):
        for a in range(len(adj[j])):
            for b in range(a + 1, len(adj[j])):
                i, k = sorted((adj[j][a], adj[j][b]))
                out.add((i, j, k))
    return sorted(out)


def bonded_distributions(cg_frames, mapping):
    """Bond lengths (Å) and angles (deg) of every CG molecule in every frame."""
    from .morphology import split_residues, unwrap
    nb = len(mapping["beads"])
    bonds = [tuple(b) for b in mapping["bonds"]]
    angs = angles_from_bonds(bonds, nb)
    R = {b: [] for b in bonds}
    A = {a: [] for a in angs}
    for f in cg_frames:
        for _, idx in split_residues(f):
            if len(idx) != nb:
                continue
            Y = unwrap(f["X"][idx], f["box"])
            for i, j in bonds:
                R[(i, j)].append(np.linalg.norm(Y[i] - Y[j]))
            for i, j, k in angs:
                u, v = Y[i] - Y[j], Y[k] - Y[j]
                c = u @ v / np.linalg.norm(u) / np.linalg.norm(v)
                A[(i, j, k)].append(np.degrees(np.arccos(np.clip(c, -1, 1))))
    return {k: np.array(v) for k, v in R.items()}, {k: np.array(v) for k, v in A.items()}


def _bimodal(x):
    """Rough flag: Sarle's bimodality coefficient > 0.555 (uniform) suggests two modes."""
    if len(x) < 20 or np.std(x) == 0:
        return False
    s = ((x - x.mean()) ** 3).mean() / x.std() ** 3
    k = ((x - x.mean()) ** 4).mean() / x.std() ** 4 - 3
    n = len(x)
    bc = (s ** 2 + 1) / (k + 3 * (n - 1) ** 2 / ((n - 2) * (n - 3)))
    return bool(bc > 0.555)


def boltzmann_inversion(R, A, T=300.0):
    """Harmonic parameters (GROMACS units) and the BI tables."""
    kT = KB * T
    bonds, angles = [], []
    for (i, j), r in R.items():
        if len(r) < 5:
            continue
        rn = r / 10.0                                   # nm
        k = kT / max(rn.var(), 1e-10)
        h, e = np.histogram(rn, bins=40)
        c = 0.5 * (e[1:] + e[:-1])
        with np.errstate(divide="ignore"):
            U = -kT * np.log(np.where(h > 0, h / c ** 2, np.nan))
        bonds.append({"i": i, "j": j, "r0_nm": float(rn.mean()), "k_kJ_nm2": float(k), "n": int(len(r)),
                      "sd_nm": float(rn.std()), "bimodal": _bimodal(rn),
                      "table": {"r_nm": c.tolist(), "U_kJ": (U - np.nanmin(U)).tolist()}})
    for (i, j, k_), a in A.items():
        if len(a) < 5:
            continue
        th = np.radians(a)
        k = kT / max(th.var(), 1e-10)
        h, e = np.histogram(a, bins=36, range=(0, 180))
        c = 0.5 * (e[1:] + e[:-1])
        with np.errstate(divide="ignore", invalid="ignore"):
            U = -kT * np.log(np.where(h > 0, h / np.sin(np.radians(c)), np.nan))
        angles.append({"i": i, "j": j, "k": k_, "theta0_deg": float(a.mean()), "k_kJ_rad2": float(k),
                       "sd_deg": float(a.std()), "bimodal": _bimodal(a), "n": int(len(a)),
                       "table": {"theta_deg": c.tolist(), "U_kJ": (U - np.nanmin(U)).tolist()}})
    return bonds, angles


def write_cg_itp(path, mapping, bonds, angles, molname="CGMOL", eps=2.0, stiff_cap=None):
    """CG topology: [ atomtypes ] (initial LJ guess), [ moleculetype ], [ atoms ], [ bonds ], [ angles ]."""
    L = ["; CG model from Mobilis cg-map / cg-bonded (bonded terms by Boltzmann inversion)",
         "; non-bonded σ, ε are initial guesses: refine against the all-atom density / RDF", "",
         "[ atomtypes ]", "; name  mass  charge  ptype  sigma(nm)  epsilon(kJ/mol)"]
    seen = {}
    for b in mapping["beads"]:
        seen.setdefault(b["type"], b)
    for t, b in seen.items():
        L.append(f"{t:>6s} {b['mass']:10.4f}  0.000  A  {b['sigma_nm']:.4f}  {eps:.4f}")
    # nrexcl 3: the IBI potentials are intermolecular, so close intramolecular bead pairs must not feel them
    L += ["", "[ moleculetype ]", f"{molname}  3", "", "[ atoms ]", ";  nr  type  resnr  res  name  cgnr  charge  mass"]
    for k, b in enumerate(mapping["beads"]):
        L.append(f"{k + 1:5d} {b['type']:>5s} 1 {molname[:5]:>5s} {b['name']:>5s} {k + 1:5d}  0.000 {b['mass']:10.4f}")
    L += ["", "[ bonds ]", ";  i  j  funct  r0(nm)  k(kJ/mol/nm²)"]
    for b in bonds:
        k = min(b["k_kJ_nm2"], stiff_cap) if stiff_cap else b["k_kJ_nm2"]
        L.append(f"{b['i'] + 1:5d}{b['j'] + 1:5d}  1  {b['r0_nm']:.4f}  {k:.1f}" + ("  ; bimodal" if b["bimodal"] else ""))
    L += ["", "[ angles ]", ";  i  j  k  funct  theta0(deg)  k(kJ/mol/rad²)"]
    for a in angles:
        L.append(f"{a['i'] + 1:5d}{a['j'] + 1:5d}{a['k'] + 1:5d}  1  {a['theta0_deg']:.2f}  {a['k_kJ_rad2']:.2f}"
                 + ("  ; bimodal" if a["bimodal"] else ""))
    Path(path).write_text("\n".join(L) + "\n", encoding="utf-8")


def save_mapping(path, mapping):
    Path(path).write_text(json.dumps(mapping, indent=1), encoding="utf-8")


def load_mapping(path):
    return json.loads(Path(path).read_text(encoding="utf-8"))


# ---------------------------------------------------------------------------------------------- non-bonded (IBI)
def bead_rdf(cg_frames, mapping, r_max=15.0, dr=0.2):
    """Intermolecular bead–bead RDFs per pair of bead types (Å; minimum image in an orthorhombic or triclinic box).
    Returns (r centres, {"T1-T2": g(r)}, number densities per type / Å⁻³)."""
    from .morphology import split_residues
    types = [b["type"] for b in mapping["beads"]]
    nb = len(types)
    edges = np.arange(0.0, r_max + dr, dr)
    r = 0.5 * (edges[1:] + edges[:-1])
    names = sorted(set(types))
    H = {}
    rho = {t: 0.0 for t in names}
    nfr = 0
    for f in cg_frames:
        mols = [idx for _, idx in split_residues(f) if len(idx) == nb]
        if not mols:
            continue
        nfr += 1
        X = np.concatenate([f["X"][idx] for idx in mols])
        T = np.array(types * len(mols))
        M = np.repeat(np.arange(len(mols)), nb)
        box = np.asarray(f["box"], float)
        vol = abs(np.linalg.det(box))
        inv = np.linalg.inv(box)
        for t in names:
            rho[t] += (T == t).sum() / vol
        for a, ta in enumerate(names):
            for tb in names[a:]:
                ia, ib = np.where(T == ta)[0], np.where(T == tb)[0]
                h = np.zeros(len(r))
                for s in range(0, len(ia), 256):
                    d = X[ia[s:s + 256], None, :] - X[None, ib, :]
                    fr = d @ inv
                    fr -= np.round(fr)
                    dd = np.linalg.norm(fr @ box, axis=-1)
                    same = M[ia[s:s + 256], None] == M[None, ib]
                    h += np.histogram(dd[~same], bins=edges)[0]
                key = f"{ta}-{tb}"
                norm = len(ia) * (len(ib) / vol) * 4 * np.pi * r ** 2 * dr
                H[key] = H.get(key, 0) + h / norm
    if not nfr:
        raise ValueError("no CG molecules with the bead count of the mapping")
    return r, {k: v / nfr for k, v in H.items()}, {t: v / nfr for t, v in rho.items()}


def pmf(g, T, floor=1e-4):
    """−kT ln g, with the empty core extrapolated linearly (repulsive) from the first populated points."""
    kT = KB * T
    g = np.asarray(g, float)
    U = -kT * np.log(np.maximum(g, floor))
    ok = np.where(g > 1e-3)[0]
    if len(ok) >= 2:
        i0 = ok[0]
        slope = (U[i0 + 1] - U[i0]) if i0 + 1 < len(U) else -10 * kT
        slope = min(slope, -0.5 * kT)
        for i in range(i0 - 1, -1, -1):
            U[i] = U[i + 1] - slope
    return U - U[-1]


def ibi_update(U, g_cur, g_tgt, T, alpha=0.2, smooth=3):
    """One iterative Boltzmann inversion step: U + α kT ln(g_cur / g_tgt) where both are populated; the core keeps
    its old values; the result is smoothed (running mean of `smooth` points) and shifted to zero at the cut-off."""
    kT = KB * T
    U = np.asarray(U, float).copy()
    ok = (np.asarray(g_cur) > 1e-3) & (np.asarray(g_tgt) > 1e-3)
    U[ok] += alpha * kT * np.log(np.asarray(g_cur)[ok] / np.asarray(g_tgt)[ok])
    if smooth > 1:
        k = np.ones(smooth) / smooth
        Us = np.convolve(np.pad(U, smooth // 2, mode="edge"), k, mode="valid")[:len(U)]
        U[ok] = Us[ok]
    return U - U[-1]


def pressure_ramp(r, p_cur, p_tgt, T, scale=0.1, p_ref=1000.0):
    """Linear correction A(1 − r/r_c), A = −scale·kT·sign(ΔP)·min(1, |ΔP|/p_ref) (bar): lowers a too high pressure."""
    dp = p_cur - p_tgt
    A = -scale * KB * T * np.sign(dp) * min(1.0, abs(dp) / p_ref)
    r = np.asarray(r, float)
    return A * (1 - r / r[-1])


def rdf_error(r, g_cur, g_tgt):
    d2 = (np.asarray(g_cur) - np.asarray(g_tgt)) ** 2
    return float(np.sqrt(np.mean(d2)))


def write_table(path, r_A, U_kJ, r_ext_nm=None):
    """GROMACS user table (r / nm, f, −f′, g, −g′, h, −h′): Coulomb 1/r in f, the CG potential in h (use C6 = 0,
    C12 = 1 for the pair), g = 0. Extended to r_ext with zeros (table-extension)."""
    r = np.asarray(r_A, float) / 10.0
    U = np.asarray(U_kJ, float)
    dr = 0.002
    rmax = max(r[-1], r_ext_nm or 0) + 0.5
    rg = np.arange(0.0, rmax + dr / 2, dr)
    h = np.interp(rg, r, U, left=U[0] + (U[0] - U[1]) / (r[1] - r[0]) * (r[0] - 0), right=0.0)
    for i in range(len(rg)):
        if rg[i] < r[0]:
            h[i] = U[0] + (U[0] - U[1]) / (r[1] - r[0]) * (r[0] - rg[i])
    fh = -np.gradient(h, dr)
    with np.errstate(divide="ignore"):
        f = np.where(rg > 0, 1.0 / rg, 0.0)
        df = np.where(rg > 0, 1.0 / rg ** 2, 0.0)
    with open(path, "w", encoding="utf-8") as out:
        out.write("# Mobilis CG table: r(nm) f -f' g -g' h -h'  (potential in h, kJ/mol)\n")
        for x, a, b, c, d in zip(rg, f, df, h, fh):
            out.write(f"{x:10.4f} {a:14.6e} {b:14.6e} {0.0:14.6e} {0.0:14.6e} {c:14.6e} {d:14.6e}\n")


def fit_lj(r_A, U, T, cap=5.0):
    """12-6 Lennard-Jones (σ / nm, ε / kJ mol⁻¹) fitted to U(r) where U < cap·kT (analytic pair term for MD engines
    without tabulated pair potentials). Returns (σ, ε, rms / kJ mol⁻¹)."""
    from scipy.optimize import least_squares
    r = np.asarray(r_A, float) / 10.0
    U = np.asarray(U, float)
    ok = U < cap * KB * T
    if ok.sum() < 4:
        raise ValueError("too few points below the cap for the LJ fit")
    i_min = int(np.argmin(np.where(ok, U, np.inf)))
    s0 = r[i_min] / 2 ** (1 / 6)
    e0 = max(-U[i_min], 0.1)

    def res(p):
        s, e = p
        x = (s / r[ok]) ** 6
        return 4 * e * (x * x - x) - U[ok]
    fit = least_squares(res, [s0, e0], bounds=([0.1, 1e-3], [2.0, 50.0]))
    return float(fit.x[0]), float(fit.x[1]), float(np.sqrt(np.mean(fit.fun ** 2)))
