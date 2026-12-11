# -*- coding: utf-8 -*-
"""Distributed multipole analysis (DMA) of a Gaussian formatted checkpoint file.

Python implementation of the algorithm of A. J. Stone's GDMA 2.3 (J. Chem. Theory Comput. 1, 1128, 2005; GPL-3.0),
on which this module is based; cite that paper when the multipoles are used. Atom-centred sites. The overlap density
of every pair of primitives is either expanded analytically about its centre and moved to the nearest site (original
DMA, exponent sum above the switch value, default 4) or put on Becke-partitioned atomic grids (Euler–Maclaurin radial,
Lebedev 590-point angular) and integrated about each site. A site whose rank limit is below the global limit (H, rank
1 by default) passes the higher ranks on to the nearest site with a higher limit, as in GDMA. Multipoles are the real
spherical components Q_lm (Q00, Q10, Q11c, Q11s, Q20, …) in atomic units, regular solid harmonics in Racah
normalization, written as a GDMA punch file (read by site-disorder / film-sites / polar --multipoles).

Basis functions: s, p, sp, Cartesian d (6D) and spherical d, f (5D, 7F). Cartesian f and higher are not supported."""
import re
import time
from math import comb, factorial

import numpy as np

BOHR = 0.52917721092
SLATER = (0.65, 0.50, 0.50, 1.45, 1.05, 0.85, 0.70, 0.65, 0.60, 0.50, 0.50, 1.80, 1.50, 1.25, 1.10, 1.00, 1.00, 1.00,
          1.00, 2.20, 1.80, 1.60, 1.40, 1.35, 1.40, 1.40, 1.40, 1.35, 1.35, 1.35, 1.35, 1.30, 1.25, 1.15, 1.15, 1.15,
          1.15, 2.35, 2.00, 1.80, 1.55, 1.45, 1.45, 1.35, 1.30, 1.35, 1.40, 1.60, 1.55, 1.55, 1.45, 1.45, 1.40, 1.40,
          1.40)
ELEMENTS = ("X H He Li Be B C N O F Ne Na Mg Al Si P S Cl Ar K Ca Sc Ti V Cr Mn Fe Co Ni Cu Zn Ga Ge As Se Br Kr "
            "Rb Sr Y Zr Nb Mo Tc Ru Rh Pd Ag Cd In Sn Sb Te I Xe").split()


# --------------------------------------------------------------------------------------------- formatted checkpoint
def read_fchk(path):
    """Sections of a Gaussian formatted checkpoint file: {label: int | float | ndarray}."""
    out = {}
    lines = open(path, encoding="utf-8", errors="replace").read().splitlines()
    i = 2
    while i < len(lines):
        ln = lines[i]
        i += 1
        if len(ln) < 44 or ln[0] == " ":
            continue
        label, typ = ln[:40].strip(), ln[43:44]
        rest = ln[44:].split()
        if rest and rest[0] == "N=":
            n = int(rest[1])
            vals = []
            while len(vals) < n and i < len(lines):
                vals += lines[i].split()
                i += 1
            if typ == "I":
                out[label] = np.array([int(v) for v in vals[:n]])
            elif typ == "R":
                out[label] = np.array([float(v.replace("D", "E")) for v in vals[:n]])
        elif rest:
            try:
                out[label] = int(rest[-1]) if typ == "I" else float(rest[-1].replace("D", "E"))
            except ValueError:
                pass
    return out


def _dfact(n):
    return 1 if n <= 0 else n * _dfact(n - 2)


CART = {0: [(0, 0, 0)], 1: [(1, 0, 0), (0, 1, 0), (0, 0, 1)],
        2: [(2, 0, 0), (0, 2, 0), (0, 0, 2), (1, 1, 0), (1, 0, 1), (0, 1, 1)],
        # GDMA order of Cartesian f: xxx yyy zzz xxy xxz xyy yyz xzz yzz xyz
        3: [(3, 0, 0), (0, 3, 0), (0, 0, 3), (2, 1, 0), (2, 0, 1), (1, 2, 0), (0, 2, 1), (1, 0, 2), (0, 1, 2),
            (1, 1, 1)]}


def _pure_to_cart():
    """Rows: Gaussian spherical functions (d: D0 D+1 D-1 D+2 D-2; f: F0 F+1 F-1 F+2 F-2 F+3 F-3); columns: normalized
    Cartesian functions in the order of CART (Schlegel and Frisch, Int. J. Quantum Chem. 54, 83, 1995; as GDMA)."""
    r3 = np.sqrt(3.0)
    td = np.array([[-0.5, -0.5, 1, 0, 0, 0], [0, 0, 0, 0, 1, 0], [0, 0, 0, 0, 0, 1], [r3 / 2, -r3 / 2, 0, 0, 0, 0],
                   [0, 0, 0, 1, 0, 0]], float)
    tf = np.zeros((7, 10))
    tf[0, 2] = 1.0
    tf[0, 4] = tf[0, 6] = -1.5 / np.sqrt(5.0)
    tf[1, 0] = -np.sqrt(3 / 8)
    tf[1, 5] = -np.sqrt(1.2) / 4
    tf[1, 7] = np.sqrt(1.2)
    tf[2, 1] = -np.sqrt(3 / 8)
    tf[2, 3] = -np.sqrt(1.2) / 4
    tf[2, 8] = np.sqrt(1.2)
    tf[3, 4] = np.sqrt(0.75)
    tf[3, 6] = -np.sqrt(0.75)
    tf[4, 9] = 1.0
    tf[5, 0] = np.sqrt(10.0) / 4
    tf[5, 5] = -0.75 * np.sqrt(2.0)
    tf[6, 1] = -np.sqrt(10.0) / 4
    tf[6, 3] = 0.75 * np.sqrt(2.0)
    return {-2: td, -3: tf}


def basis_from_fchk(fc, density="SCF"):
    """Shells, primitives and the density matrix over normalized Cartesian functions (spherical shells converted).
    Returns a dict with atoms (Z, X in bohr), shells [{atom, l, comps, exps, coef[comp, prim]}], D (n_cart²)."""
    Z = np.asarray(fc["Atomic numbers"], int)
    zn = np.asarray(fc.get("Nuclear charges", Z), float)
    X = np.asarray(fc["Current cartesian coordinates"], float).reshape(-1, 3)
    types = np.asarray(fc["Shell types"], int)
    npr = np.asarray(fc["Number of primitives per shell"], int)
    amap = np.asarray(fc["Shell to atom map"], int) - 1
    ex = np.asarray(fc["Primitive exponents"], float)
    cc = np.asarray(fc["Contraction coefficients"], float)
    cp = np.asarray(fc.get("P(S=P) Contraction coefficients", np.zeros_like(cc)), float)
    key = f"Total {density} Density"
    if key not in fc:
        have = [k for k in fc if k.startswith("Total ") and k.endswith(" Density")]
        raise ValueError(f"no '{key}' in the fchk (available: {', '.join(have) or 'none'}); run Gaussian with the "
                         "density written to the checkpoint (formchk of an SCF job)")
    tri = np.asarray(fc[key], float)
    nb = int(round((np.sqrt(8 * len(tri) + 1) - 1) / 2))
    Dp = np.zeros((nb, nb))
    Dp[np.tril_indices(nb)] = tri
    Dp = Dp + Dp.T - np.diag(np.diag(Dp))
    pc = _pure_to_cart()
    shells, blocks = [], []
    k = 0
    for s, t in enumerate(types):
        p0 = int(npr[:s].sum())
        e = ex[p0:p0 + npr[s]]
        if t == 0:
            comps, coef, nf, T = CART[0], cc[p0:p0 + npr[s]][None, :], 1, np.eye(1)
        elif t == 1:
            comps, coef, nf, T = CART[1], np.tile(cc[p0:p0 + npr[s]], (3, 1)), 3, np.eye(3)
        elif t == -1:
            comps = CART[0] + CART[1]
            coef = np.vstack([cc[p0:p0 + npr[s]][None, :], np.tile(cp[p0:p0 + npr[s]], (3, 1))])
            nf, T = 4, np.eye(4)
        elif t == 2:
            comps, coef, nf, T = CART[2], np.tile(cc[p0:p0 + npr[s]], (6, 1)), 6, np.eye(6)
        elif t in (-2, -3):
            L = -t
            comps, coef, nf, T = CART[L], np.tile(cc[p0:p0 + npr[s]], (len(CART[L]), 1)), 2 * L + 1, pc[t]
        else:
            raise ValueError(f"shell type {t} (Cartesian f or g and higher) is not supported; use GDMA for this "
                             "basis set")
        # normalized primitives: (2α/π)^{3/4} (4α)^{L/2} / sqrt((2lx−1)!!(2ly−1)!!(2lz−1)!!)
        norm = np.array([[(2 * a / np.pi) ** 0.75 * (4 * a) ** (sum(c) / 2)
                          / np.sqrt(_dfact(2 * c[0] - 1) * _dfact(2 * c[1] - 1) * _dfact(2 * c[2] - 1)) for a in e]
                         for c in comps])
        shells.append({"atom": int(amap[s]), "comps": comps, "exps": e, "coef": coef * norm})
        blocks.append((k, nf, T))
        k += nf
    if k != nb:
        raise ValueError(f"basis functions in the shells ({k}) differ from the density matrix ({nb})")
    nc = sum(len(sh["comps"]) for sh in shells)
    U = np.zeros((nb, nc))
    c0 = 0
    for (k0, nf, T), sh in zip(blocks, shells):
        U[k0:k0 + nf, c0:c0 + T.shape[1]] = T
        sh["c0"] = c0
        c0 += T.shape[1]
    D = U.T @ Dp @ U
    return {"Z": Z, "zn": zn, "X": X, "shells": shells, "D": D,
            "dipole_au": np.asarray(fc["Dipole Moment"], float) if "Dipole Moment" in fc else None}


# --------------------------------------------------------------------------------------------- solid harmonics
def solid_harmonics(x, y, z, L):
    """Regular solid harmonics R_lm (Racah normalization, real cos/sin combinations) up to rank L at the points;
    columns 00, 10, 11c, 11s, 20, 21c, 21s, 22c, 22s, … (GDMA solidh)."""
    x, y, z = (np.asarray(v, float) for v in (x, y, z))
    rr = x * x + y * y + z * z
    R = np.zeros(x.shape + ((L + 1) ** 2,))
    R[..., 0] = 1.0
    if L == 0:
        return R
    R[..., 1], R[..., 2], R[..., 3] = z, x, y
    rt = np.sqrt
    for k in range(1, L):
        n = k + 1
        ln, lk, lp = n * n, k * k, (k - 1) ** 2
        a = 2 * k + 1
        R[..., ln] = (a * R[..., lk] * z - k * rr * R[..., lp]) / (k + 1)
        ln, lk, lp = ln + 1, lk + 1, lp + 1
        for m in range(1, k):
            f = rt(k + m) * rt(k - m)
            g = rt(n + m) * rt(n - m)
            R[..., ln] = (a * R[..., lk] * z - f * rr * R[..., lp]) / g
            R[..., ln + 1] = (a * R[..., lk + 1] * z - f * rr * R[..., lp + 1]) / g
            ln, lk, lp = ln + 2, lk + 2, lp + 2
        R[..., ln] = rt(n + k) * R[..., lk] * z
        R[..., ln + 1] = rt(n + k) * R[..., lk + 1] * z
        ln += 2
        s = rt(n + k) / rt(n + n)
        R[..., ln] = s * (x * R[..., lk] - y * R[..., lk + 1])
        R[..., ln + 1] = s * (x * R[..., lk + 1] + y * R[..., lk])
    return R


class Moments:
    """Cartesian monomials up to degree L and the maps to spherical multipoles."""

    def __init__(self, L):
        self.L = L
        self.mono = [(i, j, n - i - j) for n in range(L + 1) for i in range(n, -1, -1) for j in range(n - i, -1, -1)]
        self.idx = {m: k for k, m in enumerate(self.mono)}
        self.deg = np.array([sum(m) for m in self.mono])
        rng = np.random.default_rng(7)
        P = rng.standard_normal((4 * len(self.mono), 3))
        Rs = solid_harmonics(P[:, 0], P[:, 1], P[:, 2], L)
        Mo = np.stack([P[:, 0] ** a * P[:, 1] ** b * P[:, 2] ** c for a, b, c in self.mono], 1)
        A = np.linalg.lstsq(Mo, Rs, rcond=None)[0].T          # spherical = A · monomials
        A[np.abs(A) < 1e-10] = 0.0
        self.A = A
        self.rank = np.array([int(np.sqrt(k)) for k in range((L + 1) ** 2)])
        self.Ainv = np.zeros((len(self.mono), (L + 1) ** 2))   # min-norm Cartesian representation per rank
        for l in range(L + 1):
            rs, cs = self.rank == l, self.deg == l
            self.Ainv[np.ix_(cs, rs)] = np.linalg.pinv(A[np.ix_(rs, cs)])
        terms = []
        for t, (i, j, k) in enumerate(self.mono):
            for s_, (a, b, c) in enumerate(self.mono):
                if a <= i and b <= j and c <= k:
                    terms.append((t, s_, i - a, j - b, k - c, comb(i, a) * comb(j, b) * comb(k, c)))
        self.terms = terms

    def to_sph(self, M):
        return M @ self.A.T

    def shift(self, Q, d, lo, hi):
        """Spherical multipoles Q (n, (L+1)²) about A, ranks lo..hi only, re-expanded about B = A − d (d: (n, 3) =
        A − B); result up to rank L."""
        Qs = np.where((self.rank >= lo) & (self.rank <= hi), Q, 0.0)
        M = Qs @ self.Ainv.T
        pw = [np.stack([d[:, c] ** p for p in range(self.L + 1)], 1) for c in range(3)]
        out = np.zeros_like(M)
        for t, s_, ex, ey, ez, cf in self.terms:
            out[:, t] += cf * pw[0][:, ex] * pw[1][:, ey] * pw[2][:, ez] * M[:, s_]
        return self.to_sph(out)


# --------------------------------------------------------------------------------------------- grids
def _gen_oh(code, a=0.0, b=0.0):
    if code == 1:
        p = [(1, 0, 0)]
    elif code == 2:
        a = 1 / np.sqrt(2)
        p = [(0, a, a)]
    elif code == 3:
        a = 1 / np.sqrt(3)
        p = [(a, a, a)]
    elif code == 4:
        p = [(a, a, np.sqrt(1 - 2 * a * a))]
    elif code == 5:
        p = [(a, np.sqrt(1 - a * a), 0.0)]
    else:
        p = [(a, b, np.sqrt(1 - a * a - b * b))]
    pts = set()
    import itertools
    for v in p:
        for perm in itertools.permutations(v):
            for sg in itertools.product((1, -1), repeat=3):
                pts.add(tuple(round(sg[i] * perm[i], 15) for i in range(3)))
    return np.array(sorted(pts))


def lebedev590():
    """Lebedev–Laikov 590-point angular grid (weights sum to 1)."""
    spec = [(1, 0, 0, 0.3095121295306187e-3), (3, 0, 0, 0.1852379698597489e-2),
            (4, 0.7040954938227469, 0, 0.1871790639277744e-2), (4, 0.6807744066455243, 0, 0.1858812585438317e-2),
            (4, 0.6372546939258752, 0, 0.1852028828296213e-2), (4, 0.5044419707800358, 0, 0.1846715956151242e-2),
            (4, 0.4215761784010967, 0, 0.1818471778162769e-2), (4, 0.3317920736472123, 0, 0.1749564657281154e-2),
            (4, 0.2384736701421887, 0, 0.1617210647254411e-2), (4, 0.1459036449157763, 0, 0.1384737234851692e-2),
            (4, 0.6095034115507196e-1, 0, 0.9764331165051050e-3), (5, 0.6116843442009876, 0, 0.1857161196774078e-2),
            (5, 0.3964755348199858, 0, 0.1705153996395864e-2), (5, 0.1724782009907724, 0, 0.1300321685886048e-2),
            (6, 0.5610263808622060, 0.3518280927733519, 0.1842866472905286e-2),
            (6, 0.4742392842551980, 0.2634716655937950, 0.1802658934377451e-2),
            (6, 0.5984126497885380, 0.1816640840360209, 0.1849830560443660e-2),
            (6, 0.3791035407695563, 0.1720795225656878, 0.1713904507106709e-2),
            (6, 0.2778673190586244, 0.8213021581932511e-1, 0.1555213603396808e-2),
            (6, 0.5033564271075117, 0.8999205842074875e-1, 0.1802239128008525e-2)]
    P, W = [], []
    for code, a, b, v in spec:
        p = _gen_oh(code, a, b)
        P.append(p)
        W.append(np.full(len(p), v))
    P, W = np.vstack(P), np.concatenate(W)
    if len(P) != 590:
        raise RuntimeError("Lebedev grid construction failed")
    return P, W


def atom_grid(a, X, Z, radius, ang, wa, n_r=80, k_mu=3, m_r=2, rscale=2.0):
    """Becke-partitioned grid of site a as GDMA (make_grid): Euler–Maclaurin radial grid with the scale
    rscale · Bragg–Slater radius, angular grid (ang, wa), Becke weights (k_mu smoothing steps) with the site radii.
    Returns (points (n, 3), weights (n,)) in bohr."""
    ns = len(X)
    i = np.arange(1, n_r)
    al = rscale * SLATER[min(int(Z[a]), len(SLATER) - 1)]
    r = al * (i / (n_r - i)) ** m_r
    wr = m_r * n_r * al ** 3 * i ** (3 * m_r - 1) / (n_r - i) ** (3 * m_r + 1)
    pts = (r[:, None, None] * ang[None]).reshape(-1, 3) + X[a]
    w = (4 * np.pi * wr[:, None] * wa[None]).reshape(-1)
    if ns > 1:
        rab = np.linalg.norm(X[:, None] - X[None], axis=-1)
        chi = radius[:, None] / radius[None, :]
        u = (chi - 1) / (chi + 1)
        with np.errstate(divide="ignore", invalid="ignore"):
            aa = np.where(np.eye(ns, dtype=bool), 0.0, u / (u * u - 1))
        g = np.linalg.norm(pts[:, None, :] - X[None], axis=-1)
        P = np.ones((len(pts), ns))
        for m in range(ns):
            mu = (g[:, m:m + 1] - g) / np.where(rab[m] > 0, rab[m], 1.0)[None, :]
            nu = mu + aa[m][None, :] * (1 - mu * mu)
            f = nu
            for _ in range(k_mu):
                f = f * (1.5 - 0.5 * f * f)
            sm = 0.5 * (1 - f)
            sm[:, m] = 1.0
            P[:, m] = np.prod(sm, axis=1)
        w = w * P[:, a] / P.sum(1)
    return pts, w


_G = {}


def _grid_init(state):
    _G.clear()
    _G.update(state)


def _grid_site(a):
    """Multipoles (spherical, about site a, up to rank L) of the grid part of the density on the grid of site a."""
    g = _G
    pts, w = atom_grid(a, g["X"], g["Z"], g["rad"], g["ang"], g["wa"], g["n_r"])
    pa, pe, pl, Dm = g["pa"], g["pe"], g["pl"], g["Dm"]
    rho = np.zeros(len(pts))
    for c0 in range(0, len(pts), 4096):
        P_ = pts[c0:c0 + 4096]
        dx = P_[:, None, :] - g["X"][pa][None]
        r2 = np.einsum("npc,npc->np", dx, dx)
        phi = np.exp(-np.minimum(pe[None, :] * r2, 700.0))
        phi = phi * dx[..., 0] ** pl[:, 0] * dx[..., 1] ** pl[:, 1] * dx[..., 2] ** pl[:, 2]
        rho[c0:c0 + 4096] = np.einsum("np,np->n", phi @ Dm, phi)
    d = pts - g["X"][a]
    mono = g["mono"]
    Mo = np.stack([d[:, 0] ** i * d[:, 1] ** j * d[:, 2] ** k for i, j, k in mono], 1)
    return a, (w * rho) @ Mo, len(pts)


# --------------------------------------------------------------------------------------------- DMA
def _gh(n):
    h, w = np.polynomial.hermite.hermgauss(n)
    return h, w


def dma(path, limit=4, limit_h=1, radius=0.65, radius_h=0.325, switch=4.0, density="SCF", n_radial=80,
        jobs=1, log=None):
    """Distributed multipoles at the atoms. Radii in Å. Returns {"symbols", "X" (Å), "limits", "Q" (ns, (L+1)²) a.u.,
    "total_charge", "dipole_au", "dipole_fchk_au", "seconds"}."""
    t0 = time.time()
    say = log or (lambda s: None)
    bs = basis_from_fchk(read_fchk(path), density)
    X, Z = bs["X"], bs["Z"]
    ns = len(X)
    L = int(limit)
    lim = np.array([min(int(limit_h), L) if z == 1 else L for z in Z])
    rad = np.array([(radius_h if z == 1 else radius) / BOHR for z in Z])
    MM = Moments(L)
    nsph = (L + 1) ** 2
    Qsite = np.zeros((ns, nsph))
    pieces_X, pieces_Q = [], []
    # nuclei
    for a in range(ns):
        q = np.zeros(nsph)
        q[0] = bs["zn"][a]
        pieces_X.append(X[a])
        pieces_Q.append(q)
    D = bs["D"]
    sh = bs["shells"]
    lmaxb = max(max(sum(c) for c in s["comps"]) for s in sh)
    hq, wq = _gh((2 * lmaxb + L) // 2 + 1)
    tol = 2.30258 * 18
    grid_prims = []                               # (centre, exponent, comps, coef row, cart index) for the grid part
    # analytic part: pairs with exponent sum above the switch
    pX, pQ = [], []
    for I, si in enumerate(sh):
        A = X[si["atom"]]
        for J in range(I + 1):
            sj = sh[J]
            B = X[sj["atom"]]
            AB = A - B
            r2 = float(AB @ AB)
            ai, aj = si["exps"][:, None], sj["exps"][None, :]
            zeta = ai + aj
            dum = ai * aj * r2 / zeta
            use = (dum <= tol) & (zeta > switch)
            if I == J:
                use &= np.tril(np.ones_like(use, dtype=bool))
            if not use.any():
                continue
            ii, jj = np.nonzero(use)
            za = zeta[ii, jj]
            fac = np.exp(-dum[ii, jj]) * np.where((ii != jj) | (I != J), 2.0, 1.0)
            P = (si["exps"][ii, None] * A + sj["exps"][jj, None] * B) / za[:, None]
            Ar, Br = A - P, B - P                                   # A, B relative to P
            t = 1 / np.sqrt(za)
            s = hq[None, :] * t[:, None]                            # (np, nq) relative to P
            g = wq[None, :] * t[:, None]
            Dsub = D[si["c0"]:si["c0"] + len(si["comps"]), sj["c0"]:sj["c0"] + len(sj["comps"])]
            W = -fac[:, None, None] * si["coef"][:, ii].T[:, :, None] * sj["coef"][:, jj].T[:, None, :] * Dsub[None]
            # 1D integrals G[c][p, la, lb, n] = Σ_k g (s−a)^la (s−b)^lb s^n
            la_max = max(sum(c) for c in si["comps"])
            lb_max = max(sum(c) for c in sj["comps"])
            G = []
            for c in range(3):
                sa = s - Ar[:, c:c + 1]
                sb = s - Br[:, c:c + 1]
                pa = np.stack([sa ** k for k in range(la_max + 1)], 1)
                pb = np.stack([sb ** k for k in range(lb_max + 1)], 1)
                pn = np.stack([s ** k for k in range(L + 1)], 1)
                G.append(np.einsum("pak,pbk,pnk,pk->pabn", pa, pb, pn, g))
            Mc = np.zeros((len(za), len(MM.mono)))
            for ca, (xa, ya, za_) in enumerate(si["comps"]):
                for cb, (xb, yb, zb) in enumerate(sj["comps"]):
                    w_ = W[:, ca, cb]
                    if not np.any(np.abs(w_) > 1e-14):
                        continue
                    for t_, (mx, my, mz) in enumerate(MM.mono):
                        Mc[:, t_] += w_ * G[0][:, xa, xb, mx] * G[1][:, ya, yb, my] * G[2][:, za_, zb, mz]
            pX.append(P)
            pQ.append(MM.to_sph(Mc))
    if pX:
        pieces_X = np.vstack([np.array(pieces_X)] + pX)
        pieces_Q = np.vstack([np.array(pieces_Q)] + pQ)
    else:
        pieces_X, pieces_Q = np.array(pieces_X), np.array(pieces_Q)
    say(f"DMA: {len(pieces_X) - ns} analytic overlap densities (exponent sum > {switch:g})")
    _move(pieces_X, pieces_Q, X, lim, rad, MM, Qsite)
    # grid part: pairs with exponent sum ≤ switch
    if switch > 0:
        prim = []
        for s_ in sh:
            for p_, e in enumerate(s_["exps"]):
                if e <= switch:
                    for c, comp in enumerate(s_["comps"]):
                        prim.append((s_["atom"], e, comp, s_["coef"][c, p_], s_["c0"] + c))
        if prim:
            pa = np.array([p[0] for p in prim])
            pe = np.array([p[1] for p in prim])
            pl = np.array([p[2] for p in prim])
            pc = np.array([p[3] for p in prim])
            pi_ = np.array([p[4] for p in prim])
            mask = (pe[:, None] + pe[None, :]) <= switch
            Dm = -D[np.ix_(pi_, pi_)] * pc[:, None] * pc[None, :] * mask
            state = {"X": X, "Z": Z, "rad": rad, "ang": None, "wa": None, "n_r": n_radial, "pa": pa, "pe": pe,
                     "pl": pl, "Dm": Dm, "mono": MM.mono}
            state["ang"], state["wa"] = lebedev590()
            out = {}
            ng = 0
            if jobs > 1 and ns > 1:
                from .sitedisorder import _pool
                from concurrent.futures import as_completed
                with _pool(min(jobs, ns), _grid_init, (state,)) as ex_:
                    fut = [ex_.submit(_grid_site, a) for a in range(ns)]
                    for fu in as_completed(fut):
                        a, mc, n_ = fu.result()
                        out[a] = mc
                        ng += n_
            else:
                _grid_init(state)
                for a in range(ns):
                    _, mc, n_ = _grid_site(a)
                    out[a] = mc
                    ng += n_
            gx = [X[a] for a in range(ns)]
            gq = [MM.to_sph(out[a]) for a in range(ns)]
            say(f"DMA: {len(prim)} primitive functions on {ng} grid points (exponent sum ≤ {switch:g})")
            _move(np.array(gx), np.array(gq), X, lim, rad, MM, Qsite)
    dip = Qsite[:, 0:1] * 0
    tot = float(Qsite[:, 0].sum())
    mu = np.zeros(3)
    if L >= 1:
        mu = (Qsite[:, 0:1] * X).sum(0) + Qsite[:, [2, 3, 1]].sum(0)
    del dip
    sym = [ELEMENTS[int(z)] if int(z) < len(ELEMENTS) else "X" for z in Z]
    return {"symbols": sym, "X": X * BOHR, "limits": lim, "Q": Qsite, "total_charge": tot, "dipole_au": mu,
            "dipole_fchk_au": bs["dipole_au"], "seconds": time.time() - t0, "L": L}


def _move(PX, PQ, S, lim, rad, MM, Qsite, eps=1e-6):
    """GDMA moveq for many multipole sets at once: ranks up to the limit of the nearest site (distance / site
    radius; near-equidistant sites with the same limit share), the remaining ranks to the nearest site with a
    higher limit."""
    L = MM.L
    PQ = PQ.copy()
    rr = ((PX[:, None, :] - S[None]) ** 2).sum(-1) / rad[None, :] ** 2
    low = np.zeros(len(PX), int)
    active = np.ones(len(PX), bool)
    rank = MM.rank
    jmax = int(np.argmax(lim))
    while active.any():
        idx = np.nonzero(active)[0]
        groups = {}
        for p in idx:
            ok = lim >= low[p]
            r = np.where(ok, rr[p], np.inf)
            k = jmax if r[jmax] <= r.min() else int(np.argmin(r))
            if r[k] <= 1e-6:
                key = (k,)
                groups.setdefault(("here",) + key, []).append(p)
                continue
            tie = tuple(sorted(int(i) for i in np.nonzero((r <= r[k] + eps) & (lim == lim[k]) & ok)[0]))
            groups.setdefault(("shift",) + tie, []).append(p)
        for key, ps in groups.items():
            ps = np.array(ps)
            k = key[1]
            Lk = int(lim[k])
            lo = low[ps]
            if key[0] == "here":
                for p in ps:
                    sel = (rank >= low[p]) & (rank <= Lk)
                    Qsite[k, sel] += PQ[p, sel]
                    PQ[p, sel] = 0.0
            else:
                tie = key[1:]
                n = len(tie)
                for lo_ in np.unique(lo):
                    pp = ps[lo == lo_]
                    back = np.zeros((len(pp), (L + 1) ** 2))
                    for kk in tie:
                        q = MM.shift(PQ[pp] / n, PX[pp] - S[kk], lo_, Lk)
                        sel = (rank >= lo_) & (rank <= Lk)
                        Qsite[kk, sel] += q[:, sel].sum(0)
                        if Lk < L:
                            hi = np.where(rank > Lk, q, 0.0)
                            back += MM.shift(hi, S[kk] - PX[pp], Lk + 1, L)
                    sel = (rank >= lo_) & (rank <= Lk)
                    PQ[np.ix_(pp, np.nonzero(sel)[0])] = 0.0
                    PQ[pp] += back
            done = Lk >= L
            low[ps] = Lk + 1
            if done:
                active[ps] = False
        active &= low <= L


def write_punch(res, path, title=""):
    """GDMA punch file (positions in Å, multipoles in a.u.)."""
    L = res["L"]
    with open(path, "w", encoding="utf-8") as fh:
        fh.write(f"! {title}\n! distributed multipoles (Mobilis dma; algorithm of GDMA 2.3, A. J. Stone)\n")
        fh.write("Units angstrom\n\n")
        for s, x, l, q in zip(res["symbols"], res["X"], res["limits"], res["Q"]):
            fh.write(f"{s:<8}{x[0]:16.10f}{x[1]:16.10f}{x[2]:16.10f}    Rank {int(l):2d}\n")
            for r in range(int(l) + 1):
                v = q[r * r:(r + 1) ** 2]
                for i in range(0, len(v), 5):
                    fh.write("".join(f"{t:15.10f}" for t in v[i:i + 5]) + "\n")
            fh.write("\n")
