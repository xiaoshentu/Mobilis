# -*- coding: utf-8 -*-
"""Matching excited states between calculations at different geometries (S0 / S1 / T1 minima, displaced
geometries, other programs) by the overlap of their wavefunctions, with signs.

Every calculation provides
    * molecular orbitals and their basis: Gaussian fchk, or a Molden file (ORCA: orca_2mkl name -molden);
    * the configurations i → a of every excited state with signed amplitudes: Gaussian TD output (print more of them
      with IOp(9/40=3)), ORCA TDA / CIS output ("(c= …)"; set TPrint 1e-4 to print more).

AO overlap between the two geometries. The basis functions are expanded in Cartesian Gaussians and the cross overlap
S_AB = ⟨χ^A_μ|χ^B_ν⟩ is computed analytically (Obara–Saika). Program conventions (normalization, sign of individual
spherical components) are calibrated from the MO coefficients of each calculation itself: with all MOs, the true AO
overlap at its own geometry is (C Cᵀ)⁻¹; comparing it with the analytic one gives a scale and a sign for every
function. Geometry B is rotated onto A (Kabsch, same atom order); its functions rotate with it.

State overlaps (closed-shell references, TDA / CIS-type states built from the printed configurations):
    wf    determinant overlaps of the singly excited configurations (Löwdin rules with the matrix determinant lemma):
          ⟨Φ^S_ia|Φ^S_jb⟩ / ⟨Φ0|Φ0⟩ = r(ia; jb) ± r(ia; 0) r(0; jb)   (+ singlets, − triplets, M_s = 0)
          where r are ratios of determinants of the occupied–occupied MO overlap with orbital i replaced by a (bra) and
          j by b (ket). Signed; the default.
    tden  one-particle transition-density overlap Σ c^I_ia c^J_jb S_ij S_ab (signed, cheaper, less exact when the
          occupied orbitals change).
    nto   overlap of the leading natural transition orbital pairs |⟨h_I|h_J⟩⟨p_I|p_J⟩| (unsigned similarity).
All are normalized on the printed part of each state.

Assignment: states of A and B are paired by the largest |O| (Hungarian algorithm, per multiplicity). Each pair gets
the sign of O (relative phase of the two calculations), a warning when the best |O| < min_overlap or a second state
of B overlaps strongly (mixed states: MR-TADF triplets often spread over two adiabatic states), and the decomposition
of A's state into B's states.
"""
import json
import math
import re

import numpy as np

from .wavefunction import _CART, _DF, _NFUNC, _pure

BOHR_PER_ANG = 1 / 0.529177210903
_L = {"s": 0, "p": 1, "d": 2, "f": 3, "g": 4}
_Z = ["X", "H", "He", "Li", "Be", "B", "C", "N", "O", "F", "Ne", "Na", "Mg", "Al", "Si", "P", "S", "Cl", "Ar", "K",
      "Ca", "Sc", "Ti", "V", "Cr", "Mn", "Fe", "Co", "Ni", "Cu", "Zn", "Ga", "Ge", "As", "Se", "Br", "Kr", "Rb", "Sr",
      "Y", "Zr", "Nb", "Mo", "Tc", "Ru", "Rh", "Pd", "Ag", "Cd", "In", "Sn", "Sb", "Te", "I", "Xe", "Cs", "Ba", "La",
      "Ce", "Pr", "Nd", "Pm", "Sm", "Eu", "Gd", "Tb", "Dy", "Ho", "Er", "Tm", "Yb", "Lu", "Hf", "Ta", "W", "Re", "Os",
      "Ir", "Pt", "Au", "Hg", "Tl", "Pb", "Bi"]
_MASS = {"H": 1.008, "B": 10.81, "C": 12.011, "N": 14.007, "O": 15.999, "F": 18.998, "Si": 28.085, "P": 30.974,
         "S": 32.06, "Cl": 35.45, "Se": 78.97, "Br": 79.904, "I": 126.90, "Ir": 192.22, "Pt": 195.08}


# ---------------------------------------------------------------------------------------------- polynomials
def _monos(L):
    return [(lx, ly, L - lx - ly) for lx in range(L, -1, -1) for ly in range(L - lx, -1, -1)]


_RNG = np.random.default_rng(12345)
_PTS = _RNG.normal(size=(60, 3))


def _mono_vals(L, pts):
    return np.stack([pts[:, 0] ** a * pts[:, 1] ** b * pts[:, 2] ** c for a, b, c in _monos(L)], 1)


def _fit(L, f):
    """Monomial coefficients (nf × nmono) of polynomials f(x, y, z) → list of arrays (exact for degree-L forms)."""
    V = _mono_vals(L, _PTS)
    Y = np.stack(f(_PTS[:, 0], _PTS[:, 1], _PTS[:, 2]), 1)
    coef, *_ = np.linalg.lstsq(V, Y, rcond=None)
    coef[np.abs(coef) < 1e-12] = 0.0
    return coef.T


def _shell_poly(L, pure):
    """Polynomial part of the functions of one shell in the Gaussian / Molden component order (nf × nmono)."""
    if L == 0:
        return np.ones((1, 1))
    if L == 1:
        return _fit(1, lambda x, y, z: [x, y, z])
    if pure:
        return _fit(L, lambda x, y, z: _pure(L, x, y, z))
    return _fit(L, lambda x, y, z: [x ** a * y ** b * z ** c for a, b, c in _CART[L]])


def _rot_mono(L, R):
    """M with P(Rᵀu) = Σ (coef @ M) u^m: monomial coefficients after the rotation u = R x."""
    if L == 0:
        return np.ones((1, 1))
    V = _mono_vals(L, _PTS)
    X = _PTS @ R                         # rows: Rᵀu
    Y = _mono_vals(L, X)
    M, *_ = np.linalg.lstsq(V, Y, rcond=None)
    return M.T


# ---------------------------------------------------------------------------------------------- basis
class Basis:
    """Shells [{"L", "center" (bohr), "a", "d" (primitive weights incl. normalization), "T" (nf × nmono), "off"}]."""

    def __init__(self, shells, nbf, symbols, coords_bohr):
        self.shells, self.nbf = shells, nbf
        self.symbols, self.coords = list(symbols), np.asarray(coords_bohr, float)

    def rotated(self, R, t):
        """Copy with every center x → R x + t and the polynomials rotated."""
        sh = []
        cache = {}
        for s in self.shells:
            if s["L"] not in cache:
                cache[s["L"]] = _rot_mono(s["L"], R)
            sh.append(dict(s, center=R @ s["center"] + t, T=s["T"] @ cache[s["L"]]))
        return Basis(sh, self.nbf, self.symbols, self.coords @ R.T + t)


def _prim_norm(a, L):
    return (2 * a / np.pi) ** 0.75 * (4 * a) ** (L / 2) / math.sqrt(_DF[L])


def basis_from_fchk(path):
    from .wavefunction import Wavefunction
    w = Wavefunction(path)
    shells = []
    for s in w.shells:
        t = s["type"]
        if t == -1:                                          # SP shell: s then p
            shells.append({"L": 0, "center": s["center"], "a": s["a"], "d": s["c"] * _prim_norm(s["a"], 0),
                           "T": np.ones((1, 1)), "off": s["offset"]})
            shells.append({"L": 1, "center": s["center"], "a": s["a"], "d": s["cp"] * _prim_norm(s["a"], 1),
                           "T": _shell_poly(1, False), "off": s["offset"] + 1})
            continue
        L = abs(t)
        if L > 3:
            raise ValueError(f"{path}: g functions are not supported")
        shells.append({"L": L, "center": s["center"], "a": s["a"], "d": s["c"] * _prim_norm(s["a"], L),
                       "T": _shell_poly(L, t < -1), "off": s["offset"]})
    occ = w.nalpha
    if w.open_shell and w.nbeta != w.nalpha:
        raise ValueError(f"{path}: open-shell reference; state overlaps need a closed-shell ground state")
    return {"basis": Basis(shells, w.nbf, w.symbols, w.coords), "C": w.Ca, "nocc": occ, "e": w.ea, "path": str(path)}


def basis_from_molden(path, raw_coefficients=False):
    """Molden file with primitives (ORCA via orca_2mkl -molden, others). raw_coefficients: contraction coefficients
    multiply unnormalized primitives (some writers) instead of normalized ones."""
    text = open(path, encoding="utf-8", errors="ignore").read()
    sec = {}
    parts = re.split(r"^\s*\[([^\]]+)\]([^\n]*)\n", text, flags=re.M)
    for k in range(1, len(parts) - 1, 3):
        sec[parts[k].strip().upper()] = (parts[k + 1].strip(), parts[k + 2])
    if "MO" not in sec or "GTO" not in sec or "ATOMS" not in sec:
        raise ValueError(f"{path}: not a Molden file with [Atoms], [GTO] and [MO]")
    pure_d = any(k in sec for k in ("5D", "5D7F", "5D10F"))
    pure_f = any(k in sec for k in ("7F", "5D7F"))
    unit, body = sec["ATOMS"]
    f = 1.0 if "AU" in unit.upper() else BOHR_PER_ANG
    syms, X = [], []
    for ln in body.splitlines():
        t = ln.split()
        if len(t) >= 6:
            z = int(t[2])
            syms.append(_Z[z] if z < len(_Z) else re.sub(r"\d", "", t[0]).capitalize())
            X.append([float(v) * f for v in t[3:6]])
    X = np.array(X)
    shells, atom, off = [], None, 0
    lines = sec["GTO"][1].splitlines()
    i = 0
    while i < len(lines):
        t = lines[i].split()
        i += 1
        if not t:
            atom = None
            continue
        if atom is None and t[0].isdigit():
            atom = int(t[0]) - 1
            continue
        lab = t[0].lower()
        if lab in _L or lab == "sp":
            npr = int(float(t[1]))
            prim = [[float(v.replace("D", "E")) for v in lines[i + k].split()] for k in range(npr)]
            i += npr
            a = np.array([p[0] for p in prim])
            if lab == "sp":
                for L, col in ((0, 1), (1, 2)):
                    c = np.array([p[col] for p in prim])
                    shells.append({"L": L, "center": X[atom], "a": a,
                                   "d": c * (1.0 if raw_coefficients else _prim_norm(a, L)),
                                   "T": _shell_poly(L, False), "off": off})
                    off += 1 if L == 0 else 3
                continue
            L = _L[lab]
            if L > 3:
                raise ValueError(f"{path}: g functions are not supported")
            c = np.array([p[1] for p in prim])
            pure = (L == 2 and pure_d) or (L == 3 and pure_f)
            T = _shell_poly(L, pure)
            shells.append({"L": L, "center": X[atom], "a": a, "d": c * (1.0 if raw_coefficients else _prim_norm(a, L)),
                           "T": T, "off": off})
            off += T.shape[0]
    nbf = off
    mos, cur = [], None
    for ln in sec["MO"][1].splitlines():
        s = ln.strip()
        if not s:
            continue
        m = re.match(r"(\w+)\s*=\s*(\S+)", s)
        if m and not s[0].isdigit():
            key, val = m.group(1).lower(), m.group(2)
            if cur is None or cur["c"]:
                cur = {"e": 0.0, "occ": 0.0, "spin": "alpha", "c": {}}
                mos.append(cur)
            if key == "ene":
                cur["e"] = float(val.replace("D", "E"))
            elif key == "occup":
                cur["occ"] = float(val.replace("D", "E"))
            elif key == "spin":
                cur["spin"] = val.lower()
            continue
        t = s.split()
        if cur is not None and len(t) >= 2:
            cur["c"][int(t[0]) - 1] = float(t[1].replace("D", "E"))
    alpha = [m for m in mos if m["spin"].startswith("a")]
    if len(alpha) != len(mos):
        raise ValueError(f"{path}: open-shell orbitals; state overlaps need a closed-shell ground state")
    C = np.zeros((nbf, len(alpha)))
    for j, m in enumerate(alpha):
        for k, v in m["c"].items():
            if k < nbf:
                C[k, j] = v
    e = np.array([m["e"] for m in alpha])
    occ = np.array([m["occ"] for m in alpha])
    order = np.argsort(e, kind="stable")
    return {"basis": Basis(shells, nbf, syms, X), "C": C[:, order], "nocc": int((occ[order] > 1.0).sum()),
            "e": e[order], "path": str(path)}


# ---------------------------------------------------------------------------------------------- overlap integrals
def _os1d(pa, pb, inv2p, la, lb):
    s = [[None] * (lb + 1) for _ in range(la + 1)]
    s[0][0] = np.ones_like(pa)
    for j in range(1, lb + 1):
        s[0][j] = pb * s[0][j - 1] + ((j - 1) * s[0][j - 2] * inv2p if j > 1 else 0.0)
    for i in range(1, la + 1):
        for j in range(lb + 1):
            v = pa * s[i - 1][j]
            if i > 1:
                v = v + (i - 1) * s[i - 2][j] * inv2p
            if j > 0:
                v = v + j * s[i - 1][j - 1] * inv2p
            s[i][j] = v
    return s


def _groups(bas):
    g = {}
    for sh in bas.shells:
        key = (sh["L"], sh["T"].shape, sh["T"].tobytes(), sh["a"].tobytes(), sh["d"].tobytes())
        g.setdefault(key, []).append(sh)
    return list(g.values())


def overlap(bas_a, bas_b, cutoff=1e-12):
    """Analytic overlap ⟨χ^A_μ|χ^B_ν⟩ of two Basis objects (nbf_A × nbf_B); shells with the same primitives are
    treated together for all pairs of centres."""
    S = np.zeros((bas_a.nbf, bas_b.nbf))
    monos = {L: _monos(L) for L in range(4)}
    ga, gb = _groups(bas_a), _groups(bas_b)
    for GA in ga:
        sa0 = GA[0]
        a, da, La, TA = sa0["a"], sa0["d"], sa0["L"], sa0["T"]
        CA = np.array([x["center"] for x in GA])
        offA = np.array([x["off"] for x in GA])
        for GB in gb:
            sb0 = GB[0]
            b, db, Lb, TB = sb0["a"], sb0["d"], sb0["L"], sb0["T"]
            CB = np.array([x["center"] for x in GB])
            offB = np.array([x["off"] for x in GB])
            ii, jj = np.meshgrid(np.arange(len(GA)), np.arange(len(GB)), indexing="ij")
            ii, jj = ii.ravel(), jj.ravel()
            AB2 = ((CA[ii] - CB[jj]) ** 2).sum(1)
            p = a[:, None] + b[None, :]
            mu = a[:, None] * b[None, :] / p
            keep = np.exp(-mu.min() * AB2) * np.abs(da).max() * np.abs(db).max() * (np.pi / p.min()) ** 1.5 > cutoff
            ii, jj, AB2 = ii[keep], jj[keep], AB2[keep]
            if not len(ii):
                continue
            A = CA[ii][:, None, None, :]
            B = CB[jj][:, None, None, :]
            pref = (np.pi / p) ** 1.5 * da[:, None] * db[None, :] * np.exp(-mu[None] * AB2[:, None, None])
            P = (a[None, :, None, None] * A + b[None, None, :, None] * B) / p[None, :, :, None]
            inv2p = (0.5 / p)[None]
            tabs = [_os1d(P[..., k] - A[..., k], P[..., k] - B[..., k], inv2p, La, Lb) for k in range(3)]
            M = np.empty((len(ii), len(monos[La]), len(monos[Lb])))
            for x, (ax, ay, az) in enumerate(monos[La]):
                for y, (bx, by, bz) in enumerate(monos[Lb]):
                    M[:, x, y] = (pref * tabs[0][ax][bx] * tabs[1][ay][by] * tabs[2][az][bz]).sum((1, 2))
            blk = np.einsum("fm,kmn,gn->kfg", TA, M, TB)
            nfa, nfb = TA.shape[0], TB.shape[0]
            ra = offA[ii][:, None] + np.arange(nfa)[None]
            rb = offB[jj][:, None] + np.arange(nfb)[None]
            S[ra[:, :, None], rb[:, None, :]] = blk
    return S


def calibrate(wf):
    """Scale and sign of every basis function so that the analytic overlap reproduces (C Cᵀ)⁻¹ at the calculation's own
    geometry. Returns the diagonal d and the largest remaining deviation."""
    C = wf["C"]
    if C.shape[0] != C.shape[1]:
        raise ValueError(f"{wf['path']}: {C.shape[1]} MOs for {C.shape[0]} basis functions (linearly dependent "
                         "functions removed): use a basis without diffuse functions or tighter thresholds")
    S_true = np.linalg.inv(C @ C.T)
    S = overlap(wf["basis"], wf["basis"])
    dg = np.diag(S)
    if (dg <= 0).any():
        raise ValueError(f"{wf['path']}: basis not understood")
    s = np.sqrt(np.clip(np.diag(S_true), 1e-30, None) / dg)
    # signs: spanning tree over the largest analytic overlaps
    n = len(s)
    sign = np.zeros(n)
    sign[0] = 1.0
    A = np.abs(S) / np.sqrt(np.outer(dg, dg))
    np.fill_diagonal(A, 0.0)
    done = [0]
    todo = set(range(1, n))
    best = A[0].copy()
    src = np.zeros(n, int)
    while todo:
        cand = max(todo, key=lambda k: best[k])
        j = src[cand]
        if best[cand] < 1e-8:                                 # isolated: take +
            sign[cand] = 1.0
        else:
            sign[cand] = np.sign(S_true[cand, j] / (S[cand, j] * s[cand] * s[j] * sign[j]))
        todo.discard(cand)
        done.append(cand)
        upd = A[cand] > best
        best = np.where(upd, A[cand], best)
        src = np.where(upd, cand, src)
    d = s * sign
    dev = float(np.abs(d[:, None] * S * d[None, :] - S_true).max())
    return d, dev


def load(path, calib=None):
    """A calculation: wavefunction (fchk or molden) + calibration. Molden contraction conventions are tried both
    ways. calib: a loaded calculation with the same program and basis whose calibration is reused (displaced
    geometries)."""
    low = str(path).lower()
    if calib is not None:
        wf = basis_from_fchk(path) if low.endswith((".fchk", ".fch")) else \
            basis_from_molden(path, raw_coefficients=calib.get("raw", False))
        if wf["basis"].nbf != calib["basis"].nbf:
            raise ValueError(f"{path}: basis differs from the reference calculation")
        wf["d"], wf["calib_dev"], wf["raw"] = calib["d"], calib["calib_dev"], calib.get("raw", False)
        return wf
    if low.endswith((".fchk", ".fch")):
        wf = basis_from_fchk(path)
        d, dev = calibrate(wf)
    else:
        wf = basis_from_molden(path)
        d, dev = calibrate(wf)
        if dev > 1e-4:
            wf2 = basis_from_molden(path, raw_coefficients=True)
            d2, dev2 = calibrate(wf2)
            if dev2 < dev:
                wf, d, dev = wf2, d2, dev2
                wf["raw"] = True
    if dev > 1e-3:
        raise ValueError(f"{path}: the analytic overlap does not reproduce the program's AO overlap (max deviation "
                         f"{dev:.1e}); basis conventions not understood")
    wf["d"], wf["calib_dev"] = d, dev
    return wf


# ---------------------------------------------------------------------------------------------- excited states
def read_states(path, nocc=None):
    """{"S": [state], "T": [state]} with state = {"n", "E_eV", "conf": {(i, a): c}} (0-based MO indices)."""
    text = open(path, encoding="utf-8", errors="ignore").read()
    out = {"S": [], "T": []}
    if "O   R   C   A" in text[:20000] or re.search(r"STATE\s+\d+:\s+E=", text):
        from .orcaio import read_excited
        r = read_excited(path)
        for m in ("S", "T"):
            for s in r[m]:
                out[m].append({"n": s["n"], "E_eV": s["E_eV"], "conf": dict(s["conf"]), "signed": s["signed"]})
        out["program"] = "orca"
        return out
    from .statetrack import _parse_sets
    sets = _parse_sets(text)
    if not sets:
        raise ValueError(f"{path}: no excited states (Gaussian TD or ORCA output)")
    # last set of each multiplicity (a 50-50 run prints singlets and triplets in one set)
    last = sets[-1][0]
    if all(s["mult"].lower().startswith("trip") for s in last) or all(s["mult"].lower().startswith("sing")
                                                                        for s in last):
        for st, _, _ in reversed(sets[:-1]):
            if st and st[0]["mult"] != last[0]["mult"]:
                last = st + last
                break
    nS = nT = 0
    for s in last:
        m = "T" if s["mult"].lower().startswith("trip") else "S"
        conf = {}
        for (i, a), c in s["conf"].items():
            if i.endswith(("A", "B")) or a.endswith(("A", "B")):
                raise ValueError(f"{path}: unrestricted TD output; state overlaps need a closed-shell reference")
            conf[(int(i) - 1, int(a) - 1)] = conf.get((int(i) - 1, int(a) - 1), 0.0) + c
        if m == "S":
            nS += 1
            k = nS
        else:
            nT += 1
            k = nT
        out[m].append({"n": k, "E_eV": s["E_eV"], "conf": conf, "signed": True, "root": s["n"]})
    out["program"] = "gaussian"
    return out


# ---------------------------------------------------------------------------------------------- state overlaps
def mo_overlap(wa, wb, R=None, t=None):
    """S_MO = C_Aᵀ D_A S_AB D_B C_B (B rotated onto A by R, t)."""
    bb = wb["basis"] if R is None else wb["basis"].rotated(R, t)
    S = overlap(wa["basis"], bb)
    S = wa["d"][:, None] * S * wb["d"][None, :]
    return wa["C"].T @ S @ wb["C"]


def _ratios(Smo, nocc, pairs_a, pairs_b):
    """Determinant ratios r(ia;jb), r(ia;0), r(0;jb) for all combinations (matrix determinant lemma)."""
    occ = np.arange(nocc)
    M = Smo[np.ix_(occ, occ)]
    W = np.linalg.inv(M)
    ia = np.array(pairs_a, int).reshape(-1, 2)
    jb = np.array(pairs_b, int).reshape(-1, 2)
    i, a = ia[:, 0], ia[:, 1]
    j, b = jb[:, 0], jb[:, 1]
    U0 = Smo[a][:, occ]                                       # (na, nocc): row of the virtual a of A vs occ of B
    V0 = Smo[occ][:, b]                                       # (nocc, nb)
    UW = U0 @ W                                               # (na, nocc)
    WV = W @ V0                                               # (nocc, nb)
    r_a0 = UW[np.arange(len(i)), i]                           # u·W[:, i]
    r_0b = WV[j, np.arange(len(j))]                           # W[j, :]·v
    # both replaced: 2×2 determinant  [[uᵀW e_i, uᵀW q'], [W[j, i], (W v)_j − …]] built explicitly
    Sab = Smo[np.ix_(a, b)]                                   # (na, nb)
    u0j = U0[:, j]                                            # (na, nb): u0[j]
    v0i = V0[i, :]                                            # (na, nb): v0[i]
    Mij = M[np.ix_(i, j)]
    du = Sab - u0j                                            # u = u0 + du e_j
    dv = Sab - v0i                                            # v = v0 + dv e_i
    Wji = W[np.ix_(j, i)].T                                   # (na, nb): W[j, i]
    a11 = r_a0[:, None] + du * Wji                            # (uᵀW)_i
    pj = Sab - Mij
    a21 = Wji                                                 # e_jᵀ W e_i
    a22 = r_0b[None, :] + dv * Wji - Wji * pj                 # 1 + e_jᵀ W q
    # a12 = pᵀWq = uᵀWv − u_j − (uᵀW)_i p_j − v_i + M_ij + p_j  with u_j = v_i = S_ab
    uWv = (U0 @ WV) + du * r_0b[None, :] + dv * r_a0[:, None] + du * dv * Wji
    a12 = uWv - Sab - a11 * pj - Sab + Mij + pj
    r_ab = a11 * a22 - a12 * a21
    return r_ab, r_a0, r_0b


def state_overlaps(wa, sa, wb, sb, method="wf", R=None, t=None, mult="S"):
    """Overlap matrix O (n_A × n_B) of the states of one multiplicity."""
    Smo = mo_overlap(wa, wb, R, t)
    nocc = wa["nocc"]
    if wb["nocc"] != nocc:
        raise ValueError("the two calculations have different numbers of occupied orbitals")
    A, B = sa[mult], sb[mult]
    keys_a = sorted({k for s in A for k in s["conf"]})
    keys_b = sorted({k for s in B for k in s["conf"]})
    if not keys_a or not keys_b:
        return np.zeros((len(A), len(B)))
    ca = np.array([[s["conf"].get(k, 0.0) for k in keys_a] for s in A])
    cb = np.array([[s["conf"].get(k, 0.0) for k in keys_b] for s in B])
    na = np.linalg.norm(ca, axis=1)
    nb = np.linalg.norm(cb, axis=1)
    if method == "wf":
        r_ab, r_a0, r_0b = _ratios(Smo, nocc, keys_a, keys_b)
        G = r_ab + (1 if mult == "S" else -1) * np.outer(r_a0, r_0b)
        O = ca @ G @ cb.T
    elif method == "tden":
        ia = np.array(keys_a)
        jb = np.array(keys_b)
        G = Smo[np.ix_(ia[:, 0], jb[:, 0])] * Smo[np.ix_(ia[:, 1], jb[:, 1])]
        O = ca @ G @ cb.T
    elif method == "nto":
        O = np.zeros((len(A), len(B)))
        nva = Smo.shape[0] - nocc
        hp = []
        for states, keys, coef in ((A, keys_a, ca), (B, keys_b, cb)):
            lst = []
            for row in coef:
                Tm = np.zeros((nocc, nva))
                for (i, a), c in zip(keys, row):
                    Tm[i, a - nocc] += c
                U, sv, Vt = np.linalg.svd(Tm, full_matrices=False)
                lst.append((U[:, 0], Vt[0]))
            hp.append(lst)
        So, Sv = Smo[:nocc, :nocc], Smo[nocc:, nocc:]
        for x, (ha, pa) in enumerate(hp[0]):
            for y, (hb, pb) in enumerate(hp[1]):
                O[x, y] = abs(ha @ So @ hb) * abs(pa @ Sv @ pb)
        return O
    else:
        raise ValueError("method: wf, tden or nto")
    return O / np.outer(na, nb)


def kabsch(XA, XB, masses=None):
    """R, t with XA ≈ XB Rᵀ + t (proper rotation)."""
    w = np.ones(len(XA)) if masses is None else np.asarray(masses, float)
    ca = (w[:, None] * XA).sum(0) / w.sum()
    cb = (w[:, None] * XB).sum(0) / w.sum()
    H = ((XB - cb) * w[:, None]).T @ (XA - ca)
    U, _, Vt = np.linalg.svd(H)
    dsign = np.sign(np.linalg.det(Vt.T @ U.T))
    D = np.diag([1, 1, dsign])
    R = Vt.T @ D @ U.T
    return R, ca - R @ cb


def match(fa, ea, fb, eb, method="wf", align=True, min_overlap=0.5, mults=("S", "T")):
    """Full comparison of calculation A (wavefunction fa + excited states ea) with B. Returns a dict with overlap
    matrices, the assignment and the relabelling map of B's states onto A's labels."""
    from scipy.optimize import linear_sum_assignment
    wa, wb = load(fa), load(fb)
    sa, sb = read_states(ea), read_states(eb)
    if wa["basis"].symbols != wb["basis"].symbols:
        raise ValueError("the two calculations have different atoms or atom order")
    R = t = None
    rmsd = 0.0
    if align:
        m = np.array([_MASS.get(s, 12.0) for s in wa["basis"].symbols])
        R, t = kabsch(wa["basis"].coords, wb["basis"].coords, m)
        XB = wb["basis"].coords @ R.T + t
        rmsd = float(np.sqrt(((XB - wa["basis"].coords) ** 2).sum(1).mean()) / BOHR_PER_ANG)
    out = {"A": {"wavefunction": str(fa), "states": str(ea)}, "B": {"wavefunction": str(fb), "states": str(eb)},
           "method": method, "rmsd_A": rmsd, "calibration": [wa["calib_dev"], wb["calib_dev"]], "pairs": {},
           "map_B_to_A": {}, "sign_B": {}, "warnings": []}
    unsigned = [x for x in (sa, sb) for m in mults for s in x[m] if not s.get("signed", True)]
    if unsigned and method != "nto":
        out["warnings"].append("some amplitudes are printed without sign (RPA); overlaps are only indicative — use TDA")
    for mult in mults:
        if not sa[mult] or not sb[mult]:
            continue
        O = state_overlaps(wa, sa, wb, sb, method, R, t, mult)
        rows, cols = linear_sum_assignment(-np.abs(O))
        lst = []
        for r, c in zip(rows, cols):
            a_lab, b_lab = f"{mult}{sa[mult][r]['n']}", f"{mult}{sb[mult][c]['n']}"
            o = float(O[r, c])
            others = sorted(((abs(float(O[r, k])), f"{mult}{sb[mult][k]['n']}", float(O[r, k]))
                             for k in range(O.shape[1]) if k != c), reverse=True)
            flags = []
            if abs(o) < min_overlap:
                flags.append("weak")
            if others and others[0][0] > 0.3:
                flags.append("mixed")
            comp = [(b_lab, o)] + [(lab, v) for a_, lab, v in others if a_ > 0.2]
            lst.append({"A": a_lab, "B": b_lab, "overlap": o, "abs": abs(o), "sign": 1 if o >= 0 else -1,
                        "E_A_eV": sa[mult][r]["E_eV"], "E_B_eV": sb[mult][c]["E_eV"], "flags": flags,
                        "composition": comp})
            out["map_B_to_A"][b_lab] = a_lab
            out["sign_B"][b_lab] = 1 if o >= 0 else -1
        out["pairs"][mult] = sorted(lst, key=lambda x: int(x["A"][1:]))
        out[f"O_{mult}"] = O.tolist()
        out[f"labels_{mult}"] = [[f"{mult}{s['n']}" for s in sa[mult]], [f"{mult}{s['n']}" for s in sb[mult]]]
        swapped = [p for p in lst if p["A"] != p["B"]]
        if swapped:
            out["warnings"].append("state order differs: " + ", ".join(f"{p['A']}(A) = {p['B']}(B)" for p in swapped))
    return out


def write_json(path, obj):
    with open(path, "w", encoding="utf-8") as fh:
        json.dump(obj, fh, indent=1, ensure_ascii=False)


def read_map(path):
    """{label of B: label of A} from a state-match JSON."""
    d = json.load(open(path, encoding="utf-8"))
    return dict(d.get("map_B_to_A", {}))


# ---------------------------------------------------------------------------------------------- spin-vibronic phases
def lambda_from_overlaps(ref, plus, minus, h, gap, method="wf", lower="T1", upper="T2"):
    """Signed linear vibronic coupling between two states of one multiplicity along a displacement ±h (√amu·a0):
    the lower state at ±h, phased to the reference (⟨L0|L±⟩ > 0), mixes in the reference upper state by
    c± = ⟨U0|L±⟩ ≈ −λ (±h) / Δ  (Δ = E_U − E_L > 0) → λ = −Δ (c₊ − c₋) / 2h, in the phases of the reference."""
    mult = lower[0]
    wr, sr = ref
    vals = []
    for wd, sd in (plus, minus):
        O = state_overlaps(wr, sr, wd, sd, method, mult=mult)
        il = [s["n"] for s in sr[mult]].index(int(lower[1:]))
        iu = [s["n"] for s in sr[mult]].index(int(upper[1:]))
        # the displaced state that continues the lower reference state
        k = int(np.argmax(np.abs(O[il])))
        sgn = 1.0 if O[il, k] >= 0 else -1.0
        vals.append(sgn * O[iu, k])
    return -gap * (vals[0] - vals[1]) / (2 * h), vals


def sv_signed_table(v_s1t1, v_s1t2, lam, gap):
    """Second-order S1–T1 coupling via T2 per mode, split into the part parallel to ⟨S1|H_SO|T1⟩ (interferes with the
    direct coupling) and the perpendicular part. v_*: complex 3-vectors (Z, X, Y) or None (magnitudes only).
    Returns (parallel, perpendicular, coherence) with ΔV_k = −V(S1,T2) λ_k / Δ."""
    lam = np.asarray(lam, float)
    if v_s1t1 is None or v_s1t2 is None or np.linalg.norm(v_s1t1) == 0:
        return None, None, None
    u = v_s1t1 / np.linalg.norm(v_s1t1)
    v2 = np.linalg.norm(v_s1t2)
    coh = float(np.real(np.vdot(u, v_s1t2)) / v2) if v2 > 0 else 0.0
    par = -v2 * coh * lam / gap
    perp = -v2 * math.sqrt(max(1 - coh * coh, 0.0)) * lam / gap
    return par, perp, coh


