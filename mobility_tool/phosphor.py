# -*- coding: utf-8 -*-
"""Phosphorescence of heavy-metal (Ir, Pt) and other emitters from the three T1 spin sublevels: zero-field
splitting (ZFS), sublevel radiative rates, and the Boltzmann-averaged k_r(T), τ_p(T), Φ_p(T) (Yersin's model);
fit of ZFS and sublevel rates to measured τ(T).

Radiative rate of sublevel i (n: refractive index of the medium):
    k_i = n² · 4 ΔE_i³ |μ_i|² / (3 ħ⁴ c³)   = n² · 2.1420×10¹⁰ s⁻¹ · (ΔE/E_h)³ |μ/ea0|²
        = n² · 0.66702 s⁻¹ · ν̃² f       (ν̃ in cm⁻¹)
Sublevel energies and f from an ORCA SOC-TDDFT output (the three lowest SOC states of the SOC-corrected absorption
spectrum; ORCA 4/5 'state  cm⁻¹ …' rows and ORCA 6 '0-1A -> 1-3A  eV  cm⁻¹ …' rows), or given directly.
Perturbative sum over states (singlet admixture only): μ_i = Σ_m ⟨S_m|H_SO|T1,i⟩ / (E_T1 − E_Sm) μ(S_m → S0);
the S0–T_n admixture of the ground state is not included.
Thermal average (fast spin–lattice relaxation): k(T) = Σ k_i e^{−ΔE_i/kT} / Σ e^{−ΔE_i/kT}.
"""
import math
import re

import numpy as np

KB_CM = 0.6950348004             # cm⁻¹ K⁻¹
CM_EV = 1 / 8065.543937
AU_CM = 219474.6313632
K_AU = 2.1420028e10
K_OSC = 0.66702506


def rates_from_f(e_cm, f, n=1.0):
    return n ** 2 * K_OSC * np.asarray(e_cm, float) ** 2 * np.asarray(f, float)


def rates_from_dipoles(e_cm, mu_au, n=1.0):
    mu = np.asarray(mu_au)
    return n ** 2 * K_AU * (np.asarray(e_cm, float) / AU_CM) ** 3 * (np.abs(mu) ** 2).sum(-1)


def sos_dipoles(e_t1_cm, e_s_cm, mu_s_au, soc_cm):
    """Transition dipoles (3 sublevels × 3) from singlets: soc_cm (3, n_singlets) complex ⟨S_m|H_SO|T1,i⟩."""
    de = float(e_t1_cm) - np.asarray(e_s_cm, float)
    if np.any(np.abs(de) < 1.0):
        raise ValueError("a singlet is degenerate with T1 (energy denominator < 1 cm⁻¹)")
    return np.einsum("im,mc->ic", np.asarray(soc_cm, complex) / de[None, :], np.asarray(mu_s_au, float))


def read_orca_soc(path, nstates=3):
    """(E cm⁻¹, f) of the lowest SOC states of the last SOC-corrected absorption spectrum of an ORCA output."""
    text = open(path, encoding="utf-8", errors="ignore").read()
    hits = [m.end() for m in re.finditer(r"SOC CORRECTED ABSORPTION SPECTRUM VIA TRANSITION ELECTRIC DIPOLE MOMENTS",
                                         text)]
    if not hits:
        raise ValueError(f"{path}: no SOC-corrected absorption spectrum (ORCA TDDFT with dosoc true)")
    E, f = [], []
    for ln in text[hits[-1]:].splitlines()[1:]:
        p = ln.split()
        if not p:
            if E:
                break
            continue
        if "->" in p:
            k = p.index("->")
            try:
                vals = [float(x) for x in p[k + 2:k + 6]]
            except ValueError:
                continue
            E.append(vals[1])
            f.append(vals[3])
        elif p[0].isdigit() and len(p) >= 4:
            try:
                E.append(float(p[1]))
                f.append(float(p[3]))
            except ValueError:
                continue
        elif E and p[0].startswith("-"):
            break
        if len(E) == nstates:
            break
    if len(E) < nstates:
        raise ValueError(f"{path}: fewer than {nstates} SOC states in the table")
    return np.array(E), np.array(f)


def thermal(e_cm, k_r, k_nr=(0.0, 0.0, 0.0), temps=(4, 10, 20, 50, 77, 150, 200, 250, 300)):
    """Sublevels sorted by energy; ZFS; k_r(T), k_nr(T), τ(T) μs, Φ(T)."""
    e = np.asarray(e_cm, float)
    o = np.argsort(e)
    e, kr, knr = e[o], np.asarray(k_r, float)[o], np.asarray(k_nr, float)[o]
    rel = e - e[0]
    rows = []
    for T in temps:
        if T <= 0:
            raise ValueError("temperatures must be > 0 K")
        b = np.exp(-rel / (KB_CM * T))
        z = b.sum()
        r, nr = float((kr * b).sum() / z), float((knr * b).sum() / z)
        tot = r + nr
        rows.append({"T_K": float(T), "k_r_s": r, "k_nr_s": nr, "tau_us": 1e6 / tot if tot > 0 else float("inf"),
                     "PLQY": r / tot if tot > 0 else 0.0})
    return {"E_cm": e.tolist(), "ZFS_12_cm": float(rel[1]), "ZFS_13_cm": float(rel[2]),
            "ZFS_meV": float(rel[2] * CM_EV * 1000), "k_r_sub_s": kr.tolist(), "k_nr_sub_s": knr.tolist(),
            "tau_sub_us": [1e6 / x if x > 0 else float("inf") for x in kr + knr], "series": rows}


def model_k(T, k1, k2, k3, d12, d13):
    T = np.asarray(T, float)
    b2, b3 = np.exp(-d12 / (KB_CM * T)), np.exp(-d13 / (KB_CM * T))
    return (k1 + k2 * b2 + k3 * b3) / (1 + b2 + b3)


def fit_tau(T, tau_us, starts=None):
    """Least-squares fit (log τ) of k1, k2, k3 (s⁻¹, total decay of each sublevel) and ΔE12 ≤ ΔE13 (cm⁻¹) to τ(T);
    several starting points, the best kept. With fewer than 6 temperatures the five parameters are not determined."""
    from scipy.optimize import least_squares
    T, tau = np.asarray(T, float), np.asarray(tau_us, float)
    k = 1e6 / tau
    lo, hi = float(k.min()), float(k.max())

    def unpack(p):
        return math.exp(p[0]), math.exp(p[1]), math.exp(p[2]), math.exp(p[3]), math.exp(p[3]) + math.exp(p[4])

    def res(p):
        return np.log(model_k(T, *unpack(p))) - np.log(k)
    best = None
    starts = starts or [(lo, lo * 3, hi * 3, 5.0, 50.0), (lo, lo * 10, hi * 2, 15.0, 100.0),
                        (lo, lo * 2, hi * 5, 2.0, 20.0), (lo, hi, hi * 2, 30.0, 150.0)]
    for s in starts:
        p0 = [math.log(s[0]), math.log(s[1]), math.log(s[2]), math.log(s[3]), math.log(max(s[4] - s[3], 0.5))]
        r = least_squares(res, p0, method="lm", max_nfev=5000)
        if best is None or r.cost < best.cost:
            best = r
    k1, k2, k3, d12, d13 = unpack(best.x)
    fit = 1e6 / model_k(T, k1, k2, k3, d12, d13)
    return {"k1_s": k1, "k2_s": k2, "k3_s": k3, "ZFS_12_cm": d12, "ZFS_13_cm": d13,
            "tau_fit_us": fit.tolist(), "rms_rel": float(np.sqrt(np.mean(((fit - tau) / tau) ** 2))),
            "underdetermined": len(T) < 6}


def plot(th, path, exp=None, fit=None, title=""):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    s = th["series"]
    fig, ax = plt.subplots(figsize=(4.6, 3.3))
    ax.plot([r["T_K"] for r in s], [r["tau_us"] for r in s], "o-", ms=3, color="#3b6fb6", label="model")
    if exp is not None:
        ax.plot(exp[0], exp[1], "s", ms=4, color="#d1495b", label="measured")
    if fit is not None:
        TT = np.linspace(min(exp[0]), max(exp[0]), 200)
        ax.plot(TT, 1e6 / model_k(TT, fit["k1_s"], fit["k2_s"], fit["k3_s"], fit["ZFS_12_cm"], fit["ZFS_13_cm"]), "-",
                color="#d1495b", lw=1, label="fit")
    ax.set_xlabel("T / K")
    ax.set_ylabel("τ / μs")
    ax.set_yscale("log")
    ax.legend(fontsize=7, frameon=False)
    if title:
        ax.set_title(title, fontsize=9)
    fig.tight_layout()
    fig.savefig(path, dpi=300)
    plt.close(fig)
