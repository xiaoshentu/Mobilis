# -*- coding: utf-8 -*-
"""Hopping rate between two different molecules with separate neutral and charged vibrational frequencies (mlj2).

The four-point method gives two halves of the reorganization energy of a molecule:
    λ1 = E_N(geometry of the ion) − E_N(own geometry)       relaxation after losing the charge
    λ2 = E_C(neutral geometry) − E_C(own geometry)          relaxation after gaining the charge
λ1 ≠ λ2 means that the effective mode has a different frequency in the two charge states. In one effective mode per
molecule with the geometric-mean energy ħω (--hw):  ħω_N = ħω (λ1/λ2)^¼,  ħω_C = ħω (λ2/λ1)^¼,  and the displacement
x0 = (2λ1/ħω_N)^½ (dimensionless neutral coordinate), so that ½ħω_N x0² = λ1 and ½ħω_C (ω_C/ω_N) x0² = λ2.

A hop i → j discharges i (charged → neutral surface) and charges j (neutral → charged). With thermal initial
vibrational states m and final states n of each molecule (exact Franck–Condon overlaps of the displaced–distorted
oscillators on a grid) and the classical part (λ_out plus the classical intramolecular part) as a Gaussian,

    k_ij = (2π/ħ) J² Σ p_m^i |⟨m|n⟩_i|² p_m'^j |⟨m'|n'⟩_j|² (4πλ_c k_BT)^−½ exp[−(ΔG + ΔE_vib + λ_c)²/(4λ_c k_BT)]

with ΔE_vib the change of vibrational energy of both molecules (zero-point energies included). For λ1 = λ2 this is the
finite-temperature MLJ rate of film-kmc (same quantum mode on both molecules). Different molecules get different
forward and backward reorganization (λ1_i + λ2_j against λ1_j + λ2_i), unlike the mean λ of the other models.

Detailed balance: the exact thermal Franck–Condon sum satisfies k_ij / k_ji = e^(−ΔG/kT) · R_ij, where R_ij is the
ratio of vibrational partition functions (frequency change and zero-point energy, a few meV in free energy). The
site energies of the films are electronic energies, so R_ij is divided out symmetrically,
k_ij → k_ij R_ij^−½, k_ji → k_ji R_ij^½, which makes the rates obey detailed balance with the site energies exactly
(the network solution and the KMC then see the same equilibrium as with the other models).
"""
import numpy as np

from .mobility import HBAR_EVS, KB_EV


def _hermite_functions(n_max, x):
    """φ_n(x), n = 0 … n_max, normalized harmonic-oscillator eigenfunctions (stable recursion)."""
    out = np.zeros((n_max + 1, len(x)))
    out[0] = np.pi ** -0.25 * np.exp(-0.5 * x * x)
    if n_max >= 1:
        out[1] = np.sqrt(2.0) * x * out[0]
    for n in range(2, n_max + 1):
        out[n] = np.sqrt(2.0 / n) * x * out[n - 1] - np.sqrt((n - 1) / n) * out[n - 2]
    return out


def fc_matrix(ratio, x0, n_i, n_f, initial="C"):
    """|⟨m_initial|n_final⟩|² for one molecule. ratio = ω_C/ω_N, x0 = displacement of the neutral minimum from the
    charged minimum in neutral units. initial "C": charged → neutral (discharge); "N": neutral → charged."""
    L = max(12.0, 3 * abs(x0) + 12.0 / min(ratio, 1.0) ** 0.5)
    x = np.linspace(-L, L + x0, 4001)
    dx = x[1] - x[0]
    phiN = _hermite_functions(max(n_i, n_f), x - x0)                     # neutral, centred at x0
    s = np.sqrt(ratio)
    phiC = (ratio ** 0.25) * _hermite_functions(max(n_i, n_f), s * x)    # charged, centred at 0
    A, B = (phiC[:n_i + 1], phiN[:n_f + 1]) if initial == "C" else (phiN[:n_i + 1], phiC[:n_f + 1])
    return (A @ B.T * dx) ** 2


def stick_spectrum(lam1, lam2, hw, T, direction, n_init=None, n_final=40, w_min=1e-12):
    """(energies ΔE_vib / eV, weights) of one molecule: direction "discharge" (C → N) or "charge" (N → C)."""
    lam1, lam2 = max(float(lam1), 1e-6), max(float(lam2), 1e-6)
    r2 = lam2 / lam1
    wN = hw * r2 ** -0.25
    wC = hw * r2 ** 0.25
    ratio = wC / wN
    x0 = np.sqrt(2 * lam1 / wN)
    kt = KB_EV * T
    if direction == "discharge":
        wi, wf, init = wC, wN, "C"
    else:
        wi, wf, init = wN, wC, "N"
    n_init = n_init or max(3, int(np.ceil(12 * kt / wi)) + 2)
    n_final = max(n_final, int(np.ceil(6 * (lam1 + lam2) / min(wN, wC))) + 10)
    F = fc_matrix(ratio, x0, n_init, n_final, init)
    m = np.arange(n_init + 1)
    p = np.exp(-wi * m / kt)
    p /= p.sum()
    n = np.arange(n_final + 1)
    E = (wf * (n[None, :] + 0.5) - wi * (m[:, None] + 0.5)).ravel()
    W = (p[:, None] * F).ravel()
    keep = W > w_min
    return E[keep], W[keep]


def pair_spectrum(sp_i, sp_j, de=5e-4):
    """Convolution of two stick spectra, merged on a grid of de eV."""
    E = (sp_i[0][:, None] + sp_j[0][None, :]).ravel()
    W = (sp_i[1][:, None] * sp_j[1][None, :]).ravel()
    keep = W > 1e-14
    E, W = E[keep], W[keep]
    b = np.rint(E / de).astype(np.int64)
    u, inv = np.unique(b, return_inverse=True)
    Wm = np.bincount(inv, weights=W)
    Em = np.bincount(inv, weights=W * E) / Wm
    return Em, Wm


def lineshape(dG, spec, lam_c, T):
    """Σ_s w_s G(ΔG + E_s) with the classical Gaussian of reorganization lam_c (vectorized over dG)."""
    kt = KB_EV * T
    lc = max(lam_c, 1e-4)
    E, W = spec
    x = np.asarray(dG, float)[:, None] + E[None, :] + lc
    return (W[None, :] * np.exp(-x * x / (4 * lc * kt))).sum(1) / np.sqrt(4 * np.pi * lc * kt)


def species_params(lam, res, hw):
    """Per species: (λ1_q, λ2_q, λ_cl, ħω). lam values: number (all quantum, λ1 = λ2 = λ/2), or a dict with q / cl /
    hw and optionally ratio = λ2/λ1 (from --lam-split)."""
    out = {}
    for r in sorted(set(res)):
        v = lam[r] if isinstance(lam, dict) else lam
        if isinstance(v, dict):
            q, cl, w, ratio = v["q"], v.get("cl", 0.0), v.get("hw", hw), v.get("ratio", 1.0)
        else:
            q, cl, w, ratio = float(v), 0.0, hw, 1.0
        l1 = q / (1.0 + ratio)
        out[r] = (l1, q - l1, cl, w)
    return out


def edge_rates(net, lam, lam_out, T, hw=0.2, field=(0, 0, 0), return_raw=False):
    """Directed edges (both directions) with mlj2 rates; same return as filmkmc.edge_rates."""
    q = 1.0 if net["carrier"] == "hole" else -1.0
    F = np.asarray(field, float) * 1e-8
    res = np.array(net["res"])
    par = species_params(lam, net["res"], hw)
    ne = len(net["i"])
    i = np.concatenate([net["i"], net["j"]])
    j = np.concatenate([net["j"], net["i"]])
    r = np.concatenate([net["r"], -net["r"]])
    J2 = np.concatenate([net["J2"], net["J2"]])
    dG = net["eps"][j] - net["eps"][i] - q * (r @ F)
    pre = 2 * np.pi / HBAR_EVS * J2
    spec_cache = {}

    def sticks(s, direction):
        key = (s, direction)
        if key not in spec_cache:
            l1, l2, _, w = par[s]
            spec_cache[key] = stick_spectrum(l1, l2, w, T, direction)
        return spec_cache[key]

    k = np.zeros(len(i))
    ri, rj = res[i], res[j]
    for a in par:
        for b in par:
            m = (ri == a) & (rj == b)
            if not m.any():
                continue
            spec = pair_spectrum(sticks(a, "discharge"), sticks(b, "charge"))
            lc = 0.5 * (par[a][2] + par[b][2]) + lam_out
            k[m] = pre[m] * lineshape(dG[m], spec, lc, T)
    raw = k.copy()
    # divide out the vibrational partition-function ratio symmetrically: k_f k_b⁻¹ = e^(−ΔG/kT) exactly
    kt = KB_EV * T
    kf, kb = k[:ne], k[ne:]
    g = dG[:ne]
    ok = (kf > 0) & (kb > 0)
    kf_new = np.where(ok, np.sqrt(np.where(ok, kf * kb, 1.0)) * np.exp(-g / (2 * kt)), 0.0)
    kb_new = np.where(ok, kf_new * np.exp(g / kt), 0.0)
    k = np.concatenate([kf_new, kb_new])
    keep = k > 0
    if return_raw:
        return i[keep], j[keep], r[keep], k[keep], raw[keep]
    return i[keep], j[keep], r[keep], k[keep]


def parse_split(items):
    """['TAPC=0.13,0.15', ...] → {res: λ2/λ1}."""
    out = {}
    for it in items or []:
        name, _, v = it.partition("=")
        vals = [float(x) for x in v.replace(":", ",").split(",") if x.strip()]
        if not name or len(vals) != 2 or min(vals) <= 0:
            raise ValueError(f"--lam-split {it}: expected RES=λ1,λ2 (eV, both > 0)")
        out[name.strip()] = vals[1] / vals[0]
    return out


def merge_split(lam, split, res_all, hw):
    """Attach the λ2/λ1 ratios to the λ specification (number or dict) for mlj2."""
    if not split:
        return lam
    out = {}
    for r in res_all:
        v = lam[r] if isinstance(lam, dict) else lam
        d = dict(v) if isinstance(v, dict) else {"q": float(v), "cl": 0.0, "hw": hw}
        if r in split:
            d["ratio"] = split[r]
        out[r] = d
    return out
