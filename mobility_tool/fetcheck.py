# -*- coding: utf-8 -*-
"""Reliability of measured field-effect mobilities (command fet-check).

Before a calculated mobility is compared with a transistor measurement, the measured value is checked:

* μ(V_G) along the transfer curve: saturation μ_sat = (2L / W C_i) (∂√|I_D|/∂V_G)², linear
  μ_lin = (L / W C_i |V_D|) ∂|I_D|/∂V_G. A maximum inside the V_G range followed by a drop (the "kink" of
  √|I_D|) is the typical signature of gate-dependent contact resistance; the maximum then overestimates μ.
* Reliability factor (H. H. Choi, K. Cho, C. D. Frisbie, H. Sirringhaus, V. Podzorov, Nat. Mater. 17, 2 (2018)):
  the mobility an ideal transistor would need to give the same maximum current,
      r_sat = [(√|I_D|max − √|I_D0|) / |V_G|max]² / (∂√|I_D|/∂V_G)²_claimed,
      r_lin = [(|I_D|max − |I_D0|) / |V_G|max] / (∂|I_D|/∂V_G)_claimed,
  with I_D0 the current at V_G = 0; μ_eff = r · μ_claimed is the value to compare with.
* Transfer-length method (several channel lengths): R_on W = R_c W + L / (μ_i C_i |V_G − V_th|) gives the width-
  normalized contact resistance and the intrinsic (contact-free) mobility.

Units in the input: V, A, μm, nF/cm² (or ε_r and thickness in nm); Ω for resistances."""
import csv
import math

import numpy as np

EPS0_NF_PER_CM = 8.8541878128e-14 * 1e9                # F/cm → nF/cm


def read_table(path):
    """First two (three) numeric columns: V_G, I_D [, V_D]. Header optional; '#' comments skipped."""
    rows = []
    with open(path, encoding="utf-8-sig") as fh:
        for line in fh:
            if not line.strip() or line.lstrip().startswith("#"):
                continue
            parts = [p for p in line.replace(";", ",").replace("\t", ",").replace(" ", ",").split(",") if p]
            try:
                rows.append([float(p) for p in parts])
            except ValueError:
                continue
    if len(rows) < 5:
        raise ValueError(f"{path}: fewer than 5 numeric rows (V_G, I_D)")
    a = np.array([r[:2] for r in rows])
    return a[:, 0], a[:, 1]


def capacitance(ci=None, eps=None, thickness_nm=None):
    """C_i in nF/cm² from the value or from ε_r and thickness."""
    if ci:
        return float(ci)
    if eps and thickness_nm:
        return EPS0_NF_PER_CM * eps / (thickness_nm * 1e-7)
    raise ValueError("gate capacitance needed: --ci (nF/cm²) or --eps with --thickness (nm)")


def _deriv(x, y, w=2):
    """Smoothed derivative (local linear fit over 2w+1 points)."""
    d = np.empty_like(y)
    for i in range(len(x)):
        lo, hi = max(0, i - w), min(len(x), i + w + 1)
        d[i] = np.polyfit(x[lo:hi], y[lo:hi], 1)[0]
    return d


def analyse(VG, ID, L_um, W_um, ci_nF, mode="sat", VD=None, window=2):
    """μ(V_G), claimed (maximum) mobility, threshold, reliability factor and warnings."""
    VG, ID = np.asarray(VG, float), np.asarray(ID, float)
    order = np.argsort(np.abs(VG))
    VG, ID = VG[order], ID[order]
    sign = np.sign(VG[np.argmax(np.abs(VG))]) or 1.0
    x = np.abs(VG)
    I = np.abs(ID)
    Ci = ci_nF * 1e-9                                                   # F/cm²
    LW = L_um / W_um
    if mode == "sat":
        y = np.sqrt(I)
        dy = _deriv(x, y, window)
        mu = 2 * LW / Ci * dy ** 2
    else:
        if not VD:
            raise ValueError("linear regime needs --vd (drain voltage)")
        y = I
        dy = _deriv(x, y, window)
        mu = LW / (Ci * abs(VD)) * dy
    mu = np.where(dy > 0, mu, 0.0)
    k = int(np.argmax(mu))
    mu_claim = float(mu[k])
    # threshold voltage: tangent at the steepest point
    vth = float(x[k] - y[k] / dy[k]) if dy[k] > 0 else float("nan")
    i0 = float(np.interp(0.0, x, I)) if x.min() <= 1e-9 else float(I[0])
    vmax = float(x.max())
    if mode == "sat":
        r = ((math.sqrt(I.max()) - math.sqrt(i0)) / vmax) ** 2 / dy[k] ** 2 if dy[k] > 0 else float("nan")
    else:
        r = ((I.max() - i0) / vmax) / dy[k] if dy[k] > 0 else float("nan")
    warn = []
    mu_hi = float(np.median(mu[x >= 0.8 * vmax])) if np.any(x >= 0.8 * vmax) else float("nan")
    if k < len(mu) - 2 and mu_hi < 0.8 * mu_claim:
        warn.append(f"μ(V_G) peaks at |V_G| = {x[k]:.1f} V and falls to {mu_hi / mu_claim:.0%} of the peak at the "
                    "highest gate voltages: a kink typical of gate-dependent contact resistance; the peak value "
                    "overestimates the mobility")
    if r < 0.5:
        warn.append(f"reliability factor r = {r:.2f}: the claimed mobility is more than twice what an ideal device "
                    "with the same maximum current would need; compare calculations with μ_eff")
    if vth == vth and abs(vth) > 0.5 * vmax:
        warn.append(f"|V_th| = {abs(vth):.1f} V is large compared with the gate range: traps or a large turn-on "
                    "voltage; the mobility depends on how far above threshold it is taken")
    return {"mode": mode, "mu_VG": {"VG": (sign * x).tolist(), "mu": mu.tolist()}, "mu_claimed": mu_claim,
            "VG_claimed": float(sign * x[k]), "Vth": float(sign * vth), "r": float(r), "mu_eff": float(r * mu_claim),
            "mu_high_VG": mu_hi, "I0": i0, "VG_max": float(sign * vmax), "Ci_nF_cm2": ci_nF, "L_um": L_um,
            "W_um": W_um, "warnings": warn}


def tlm(path, W_um, ci_nF, VG, Vth=0.0):
    """Transfer-length method from a table L_um, R_on_ohm (one gate voltage). Returns R_c W (Ω cm), μ_i."""
    Ls, Rs = [], []
    with open(path, encoding="utf-8-sig") as fh:
        for row in csv.reader(fh):
            try:
                Ls.append(float(row[0]))
                Rs.append(float(row[1]))
            except (ValueError, IndexError):
                continue
    if len(Ls) < 2:
        raise ValueError(f"{path}: at least two channel lengths (L_um, R_on_ohm) needed")
    L = np.array(Ls) * 1e-4                                             # cm
    RW = np.array(Rs) * W_um * 1e-4                                     # Ω cm
    p = np.polyfit(L, RW, 1)
    slope, icpt = p
    Ci = ci_nF * 1e-9
    mu_i = 1.0 / (slope * Ci * abs(VG - Vth)) if slope > 0 else float("nan")
    fit = np.polyval(p, L)
    r2 = 1 - ((RW - fit) ** 2).sum() / max(((RW - RW.mean()) ** 2).sum(), 1e-30)
    out = {"Rc_W_ohm_cm": float(icpt), "mu_intrinsic": float(mu_i), "R2": float(r2), "VG": VG, "Vth": Vth,
           "L_um": Ls, "R_ohm": Rs, "slope_ohm": float(slope)}
    # channel length at which the contact takes half of the total resistance
    out["L_half_um"] = float(icpt / slope * 1e4) if slope > 0 else float("nan")
    return out


def figure(res, path, tl=None):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    n = 2 if tl else 1
    fig, axs = plt.subplots(1, n, figsize=(5.2 * n, 4))
    ax = axs if n == 1 else axs[0]
    ax.plot(res["mu_VG"]["VG"], res["mu_VG"]["mu"], "o-", ms=3, label="μ(V_G)")
    ax.axhline(res["mu_claimed"], color="C3", ls="--", label=f"peak {res['mu_claimed']:.3g}")
    ax.axhline(res["mu_eff"], color="C2", ls=":", label=f"μ_eff = r·μ {res['mu_eff']:.3g}")
    ax.set_xlabel("V_G (V)")
    ax.set_ylabel("μ (cm² V⁻¹ s⁻¹)")
    ax.set_title(f"{res['mode']}  r = {res['r']:.2f}")
    ax.legend(fontsize=8)
    if tl:
        b = axs[1]
        L = np.array(tl["L_um"])
        RW = np.array(tl["R_ohm"]) * res["W_um"] * 1e-4
        b.plot(L, RW, "o")
        xx = np.linspace(0, L.max() * 1.05, 50)
        b.plot(xx, tl["Rc_W_ohm_cm"] + tl["slope_ohm"] * xx * 1e-4, "-")
        b.set_xlabel("L (μm)")
        b.set_ylabel("R_on W (Ω cm)")
        b.set_title(f"R_c W = {tl['Rc_W_ohm_cm']:.3g} Ω cm, μ_i = {tl['mu_intrinsic']:.3g}")
    fig.tight_layout()
    fig.savefig(path, dpi=150)
    plt.close(fig)
    return path
