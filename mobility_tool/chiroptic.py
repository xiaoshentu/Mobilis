# -*- coding: utf-8 -*-
"""Chiroptical spectra: electronic circular dichroism (ECD) and circularly polarized luminescence (CPL), electronic
(broadened vertical transitions) and vibronic (TVCF, Duschinsky, optional Herzberg–Teller of both moments).

Rotatory strength and dissymmetry factor of a transition 0 → n
    R = Im(μ_0n · m_n0)  (length gauge; 10⁻⁴⁰ erg·esu·cm/G),   D = |μ_0n|²  (10⁻⁴⁰ esu²cm²; 1 (e·a0)² = 64604.7)
    g = 4R / D  (g_abs at the ground-state geometry, g_lum for the emitting state at its own minimum)
Gaussian TD outputs print μ ("transition electric dipole moments"), the magnetic moment m ("transition magnetic
dipole moments", a.u.) and R in both gauges. The factor between μ·m (a.u.) and the printed R(length) (≈ ±235.72; sign
by Gaussian's convention for m) is taken from the output itself, state by state, so that the vibronic R(E) has the
sign and size of the printed rotatory strengths.

Line shapes (photon energy E; σ_X: TVCF spectral density of the operator X, Correlator.lineshape)
    ε(E)  = (f-sum normalization) · E · σ_{|μ|²}(E)             Δε(E) = ε-normalization · E · 4 c σ_{μ·m}(E) / 64604.7
    I(E) ∝ E³ σ_{|μ|²}(E)                                       ΔI(E) = I_L − I_R ∝ E³ · 4 c σ_{μ·m}(E) / 64604.7
    g(E) = Δε/ε or ΔI/I;   band g = ∫Δ / ∫ (what a single-number measurement of g_lum reports)
with ∫ε dν̃ = f / 4.319×10⁻⁹ M⁻¹cm⁻² and f = (2/3)(E/E_h)|μ|². With Franck–Condon moments g(E) is constant over the
band; Herzberg–Teller terms of μ and m (ht-read: ht_dipole.csv and ht_magnetic.csv) make it vary.
The cross correlation ⟨(μ0 + G_μ q)·(m0 + G_m q)⟩ is computed from two TVCF runs by the polarization identity
a·b = ¼[(a + b)² − (a − b)²], with m scaled to the size of μ before the subtraction.
"""
import math
import re

import numpy as np

from .fret import F_TO_EPS, EV_CM, HC

EH_EV = 27.211386245988
D_AU_CGS = 64604.7                 # (e·a0)² in 10⁻⁴⁰ esu²cm²
R_AU_CGS = 235.7217                # e·a0 · (eħ/2m_e) in 10⁻⁴⁰ erg·esu·cm/G (magnitude)
_INT = re.compile(r"^\s*(\d+)\s")


def _block_rows(text, start, ncol):
    rows = {}
    for line in text[start:].splitlines()[1:]:
        p = line.split()
        if not p:
            continue
        if not p[0].isdigit():
            if rows:
                break
            continue
        try:
            rows[int(p[0])] = [float(v.replace("D", "E")) for v in p[1:1 + ncol]]
        except ValueError:
            break
    return rows


def _last_block(text, pattern, ncol):
    hits = list(re.finditer(pattern, text))
    if not hits:
        return {}
    h = hits[-1]
    nl = text.find("\n", h.end())
    return _block_rows(text, nl if nl >= 0 else h.end(), ncol)


def read_td_chiral(path):
    """States of the last TD block of a Gaussian output: [{n, mult, E_eV, f, mu, m, R_len, R_vel, g_len}] and the
    factor c with R(length) = c μ·m (median over the states with |μ·m| > 1e-6)."""
    from .photophys import parse_excitations
    text = open(path, encoding="utf-8", errors="ignore").read()
    st = parse_excitations(text)
    if not st:
        raise ValueError(f"{path}: no excited states")
    mu = _last_block(text, r"Ground to excited state transition electric dipole moments \(Au\):[^\n]*\n", 3)
    mag = _last_block(text, r"Ground to excited state transition magnetic dipole moments \(Au\):[^\n]*\n", 3)
    rlen = _last_block(text, r"state\s+X+\s+Y+\s+Z+\s+R\(length\)", 4)
    rvel = _last_block(text, r"state\s+X+\s+Y+\s+Z+\s+R\(velocity\)", 4)
    if not mu or not mag:
        raise ValueError(f"{path}: no transition electric / magnetic dipole blocks (TD output of Gaussian 09/16)")
    out, facs = [], []
    for s in st:
        n = s["n"]
        if n not in mu or n not in mag:
            continue
        m_ = np.array(mag[n][:3])
        u = np.array(mu[n][:3])
        rl = rlen[n][3] if n in rlen else None
        rv = rvel[n][3] if n in rvel else None
        dot = float(u @ m_)
        if rl is not None and abs(dot) > 1e-6 and abs(rl) > 1e-3:
            facs.append(rl / dot)
        out.append({"n": n, "mult": s["mult"], "E_eV": s["E_eV"], "f": s["f"], "mu": u, "m": m_, "R_len": rl,
                    "R_vel": rv})
    if not out:
        raise ValueError(f"{path}: excited states and dipole blocks do not match")
    if facs:
        c = float(np.median(facs))
        spread = float(np.max(np.abs(np.array(facs) / c - 1))) if len(facs) > 1 else 0.0
    else:
        c, spread = None, None
    for s in out:
        if s["R_len"] is None and c is not None:
            s["R_len"] = c * float(s["mu"] @ s["m"])
        D = float(s["mu"] @ s["mu"]) * D_AU_CGS
        s["D_cgs"] = D
        s["g_len"] = 4 * s["R_len"] / D if s["R_len"] is not None and D > 1e-12 else float("nan")
        s["g_vel"] = 4 * s["R_vel"] / D if s["R_vel"] is not None and D > 1e-12 else float("nan")
    return out, {"factor": c, "factor_spread": spread, "n_calibrated": len(facs)}


def electronic(states, E, fwhm_ev=0.25, gauge="length", singlets_only=True):
    """ε(E) and Δε(E) (M⁻¹cm⁻¹) from vertical transitions with Gaussian bands (FWHM in eV)."""
    E = np.asarray(E, float)
    s = fwhm_ev / (2 * math.sqrt(2 * math.log(2))) * EV_CM
    eps, deps = np.zeros_like(E), np.zeros_like(E)
    key = "R_len" if gauge == "length" else "R_vel"
    for st in states:
        if singlets_only and str(st["mult"]).lower().startswith("trip"):
            continue
        g = np.exp(-0.5 * ((E - st["E_eV"]) * EV_CM / s) ** 2) / (s * math.sqrt(2 * math.pi))
        eps += F_TO_EPS * st["f"] * g
        R = st.get(key)
        if R is not None:
            # R = 22.96 ∫ Δε/ν̃ dν̃ (R in 10⁻⁴⁰ cgs)  →  Δε = ν̃ R g / 22.96; for a bright state Δε/ε = 4R/D
            deps += (E * EV_CM) * R * g / 22.96
    return eps, deps


def vibronic(pair, T, dE, mu0, m0, factor, ht_mu=None, ht_m=None, kind="emission", damping_fs=500.0, e_grid=None,
             fwhm_mev=0.0):
    """Vibronic band of one transition with its chiroptical counterpart. pair: initial → final (emission: S1 → S0,
    HT along the S1 modes; absorption: pass S0 → S1, i.e. the swapped emission pair, HT along the S0 modes);
    dE = E_i − E_f. mu0, m0: moments (a.u.) at the geometry of the initial state's modes; factor: R(cgs)/μ·m.
    Returns E, I (ε in M⁻¹cm⁻¹ for absorption, normalized emission otherwise), ΔI on the same scale, g(E), g_band."""
    from .spectra import broaden
    from .tvcf import Correlator
    mu0 = np.asarray(mu0, float).reshape(3)
    m0 = np.asarray(m0, float).reshape(3)
    n = pair.n
    Gm = np.zeros((n, 3)) if ht_mu is None else np.asarray(ht_mu, float).reshape(n, 3)
    Gg = np.zeros((n, 3)) if ht_m is None else np.asarray(ht_m, float).reshape(n, 3)
    nm = max(np.linalg.norm(m0), np.abs(Gg).max() if ht_m is not None else 0.0, 1e-30)
    sc = max(np.linalg.norm(mu0), 1e-12) / nm                  # m scaled to the size of μ before the subtraction
    corr = Correlator(pair, T, damping_fs, emax=abs(dE) + 1.0)
    C = corr.run({"fc": "fc", "mu": ("coord", mu0, Gm), "p": ("coord", mu0 + sc * m0, Gm + sc * Gg),
                  "q": ("coord", mu0 - sc * m0, Gm - sc * Gg)})
    lam = max(pair.lambda_f(), pair.lambda_i(), 0.02)
    e0 = abs(dE)
    if e_grid is None:
        lo, hi = (e0 - 6 * lam - 0.6, e0 + 0.4) if kind != "absorption" else (e0 - 0.4, e0 + 6 * lam + 0.6)
        e_grid = np.linspace(max(lo, 0.05), hi, 2400)
    sgn = -1.0 if kind == "absorption" else 1.0
    s_mu = corr.lineshape(C["mu"], dE, sgn * e_grid)
    s_r = (corr.lineshape(C["p"], dE, sgn * e_grid) - corr.lineshape(C["q"], dE, sgn * e_grid)) / (4 * sc)
    if kind == "absorption":
        pref = F_TO_EPS * (2 / 3) * (e_grid / EH_EV) / EV_CM
    else:
        pref = e_grid ** 3
    I = pref * s_mu
    dI = pref * 4 * factor * s_r / D_AU_CGS
    if fwhm_mev:
        I = broaden(e_grid, I, fwhm_mev)
        dI = broaden(e_grid, dI, fwhm_mev)
    I = np.where(I > 0, I, 0.0)
    if kind != "absorption":
        norm = max(I.max(), 1e-300)
        I, dI = I / norm, dI / norm
    with np.errstate(divide="ignore", invalid="ignore"):
        g = np.where(I > 1e-3 * I.max(), dI / np.where(I > 0, I, 1.0), np.nan)
    g_band = float(_trapz(dI, e_grid) / max(_trapz(I, e_grid), 1e-300))
    return {"E_eV": e_grid, "I": I, "dI": dI, "g": g, "g_band": g_band,
            "g_FC": 4 * factor * float(mu0 @ m0) / (D_AU_CGS * float(mu0 @ mu0))}


def _trapz(y, x):
    y, x = np.asarray(y, float), np.asarray(x, float)
    return float(((y[1:] + y[:-1]) * np.diff(x)).sum() / 2)


def peak_g(res):
    """g at the band maximum and the range of g over the part of the band above 10 % of the maximum."""
    I, g, E = res["I"], res["g"], res["E_eV"]
    k = int(np.argmax(I))
    sel = I > 0.1 * I.max()
    gs = g[sel & np.isfinite(g)]
    return {"g_peak": float(g[k]), "peak_eV": float(E[k]), "peak_nm": HC / float(E[k]),
            "g_min": float(gs.min()) if gs.size else float("nan"), "g_max": float(gs.max()) if gs.size else float("nan")}


def figure(panels, path, title=""):
    """panels: [(label, E, I, dI, kind)] → absorption (ε, Δε) in the left column, emission (I, ΔI) in the right one."""
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    kinds = [k for k in ("absorption", "emission") if any(p[4] == k for p in panels)]
    fig, axs = plt.subplots(2, len(kinds), figsize=(4.6 * len(kinds), 5.0), sharex="col", squeeze=False)
    cols = ("#3b6fb6", "#d1495b", "#2a9d8f", "#6a4c93")
    for c, kind in enumerate(kinds):
        sel = [p for p in panels if p[4] == kind]
        for (lab, E, I, dI, _), col in zip(sel, cols):
            lam = HC / np.asarray(E)
            axs[0, c].plot(lam, I, color=col, lw=1.2, label=lab)
            axs[1, c].plot(lam, dI, color=col, lw=1.2, label=lab)
        axs[0, c].set_ylabel("ε / M⁻¹cm⁻¹" if kind == "absorption" else "I (norm.)")
        axs[1, c].set_ylabel("Δε / M⁻¹cm⁻¹" if kind == "absorption" else "I_L − I_R (same scale)")
        axs[1, c].axhline(0, color="0.6", lw=0.6)
        axs[1, c].set_xlabel("wavelength / nm")
        axs[0, c].legend(fontsize=7, frameon=False)
        axs[0, c].set_title(("ECD" if kind == "absorption" else "CPL") + (f"  {title}" if title else ""), fontsize=9)
    fig.tight_layout()
    fig.savefig(path, dpi=300)
    plt.close(fig)
