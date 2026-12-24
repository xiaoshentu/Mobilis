# -*- coding: utf-8 -*-
"""Inverted singlet–triplet gaps (S1 below T1): what delayed fluorescence looks like and what to measure.

With ΔE_ST = E(S1) − E(T1) < 0 reverse intersystem crossing T1 → S1 is exothermic and intersystem crossing S1 → T1
is endothermic. tadf then takes RISC from the correlation function and ISC from detailed balance
(k_ISC · P_S1 = k_RISC · P_T1, P_T1/P_S1 = 3 Z_T1/Z_S1 e^{ΔE_ST/k_BT}). The diagnostics below follow from the rates:

    regime                 ΔE_ST / k_BT: inverted, near-degenerate (|ΔE_ST| < 2 k_BT) or normal
    K_eq                   equilibrium P_T1 / P_S1 (with spin degeneracy and vibrational partition functions)
    optical excitation     share of delayed emission Φ_d / Φ: small for an inverted gap, because ISC is uphill
    electrical excitation  25 % singlets + 75 % triplets: emission yield, triplet harvesting
                           η_T = k_RISC / (k_RISC + k_p + k_nr(T1)) and the time the triplets need (1 / k_T,out)
    pre-equilibrium        if RISC is much faster than the S1 decay, S1 and T1 equilibrate and the decay is single
                           exponential with τ ≈ (1 + K) / (k_S + K k_T) (no separate delayed component in TRPL)
    activation energies    Marcus estimates with λ(S1↔T1): E_a(RISC) = (λ + ΔE_ST)² / 4λ, E_a(ISC) = E_a(RISC) − ΔE_ST;
                           RISC is in the inverted Marcus region when −ΔE_ST > λ
    level of theory        a negative ΔE_ST needs double excitations (double hybrid with (D), ADC(2), SCS-CC2, …);
                           TDA / TD-DFT with hybrids almost never gives it, and a negative value from them is suspect
"""
import numpy as np

from .mobility import KB_EV


def _yield_from(names, rates, k_r, start):
    """Fluorescence yield k_r ∫ P_S1 dt after population of `start` (first-order kinetics, S0 is the sink)."""
    n = len(names)
    ix = {s: i for i, s in enumerate(names)}
    K = np.zeros((n, n))
    for (a, b), k in rates.items():
        if k <= 0 or a not in ix:
            continue
        K[ix[a], ix[a]] -= k
        if b in ix:
            K[ix[b], ix[a]] += k
    p0 = np.zeros(n)
    p0[ix[start]] = 1.0
    try:
        integ = np.linalg.solve(-K, p0)
    except np.linalg.LinAlgError:
        integ = np.linalg.lstsq(-K, p0, rcond=None)[0]
    return float(min(k_r * integ[ix["S1"]], 1.0))


def diagnose(em, r, T, energy_source=None):
    """Diagnostics of one tadf result r (Emitter.rates at T)."""
    gap = em.e_s1 - em.e_t1
    kT = KB_EV * T
    x = gap / kT if T > 0 else float("inf") * np.sign(gap)
    regime = "inverted" if x < -2 else ("near-degenerate" if abs(x) <= 2 else "normal")
    k_r, k_ic = r["k_r_S1"], r["k_IC_S1"]
    k_isc, k_risc = r["k_ISC"], r["k_RISC"]
    k_t = r["k_p_T1"] + r["k_nr_T1"]
    kS = k_r + k_ic + k_isc
    K = r.get("balance", {}).get("K_eq_T1_S1")
    names = ["S1", "T1"]
    rates = {("S1", "S0"): k_r + k_ic, ("S1", "T1"): k_isc, ("T1", "S1"): k_risc, ("T1", "S0"): k_t}
    phi_s = _yield_from(names, rates, k_r, "S1")
    phi_t = _yield_from(names, rates, k_r, "T1")
    ms = r.get("multistate") or {}
    plqy = ms.get("PLQY_total", r.get("PLQY_total"))
    pd = ms.get("PLQY_delayed", r.get("PLQY_delayed")) or 0.0
    lam = em.s1t1.lambda_f()
    ea_risc = (lam + gap) ** 2 / (4 * lam) if lam > 0 else None
    ea_isc = ea_risc - gap if ea_risc is not None else None
    out = {"dE_ST_eV": gap, "dE_ST_over_kT": float(x), "regime": regime, "K_eq_T1_S1": K,
           "Phi_fl_from_S1": phi_s, "Phi_fl_from_T1": phi_t, "Phi_EL_internal": 0.25 * phi_s + 0.75 * phi_t,
           "eta_triplet_harvest": k_risc / (k_risc + k_t) if k_risc + k_t > 0 else 0.0,
           "tau_triplet_s": 1.0 / (k_risc + k_t) if k_risc + k_t > 0 else float("inf"),
           "delayed_share_optical": pd / plqy if plqy else 0.0, "k_RISC_over_k_S": k_risc / kS if kS > 0 else None,
           "lambda_S1T1_eV": lam, "Ea_RISC_marcus_eV": ea_risc, "Ea_ISC_marcus_eV": ea_isc,
           "marcus_inverted_RISC": bool(-gap > lam), "notes": []}
    if K is not None and k_risc > 10 * kS:
        out["pre_equilibrium"] = True
        out["tau_equilibrium_s"] = (1 + K) / (kS - k_isc + K * k_t) if (kS - k_isc + K * k_t) > 0 else float("inf")
        out["notes"].append("pre_equilibrium")
    else:
        out["pre_equilibrium"] = False
    if regime == "inverted":
        out["notes"].append("inverted")
        if out["delayed_share_optical"] < 0.05:
            out["notes"].append("weak_delayed_optical")
        if energy_source not in ("double-hybrid", "high-level"):
            out["notes"].append("check_level")
    elif regime == "near-degenerate":
        out["notes"].append("near_degenerate")
    return out


NOTES_ZH = {
    "inverted": "倒置能隙：RISC (T1→S1) 放热，ISC (S1→T1) 吸热；RISC 取自关联函数，ISC 按细致平衡",
    "weak_delayed_optical": "光激发时延迟荧光份额很小 (ISC 吸热)，瞬态 PL 几乎看不到延迟分量；三重态收集要在电致发光或"
                            "三重态敏化实验中检验",
    "pre_equilibrium": "RISC 远快于 S1 衰减：S1/T1 预平衡，衰减近似单指数，τ ≈ (1+K)/(k_S + K·k_T)，不能用两段指数提取 k_RISC",
    "check_level": "负 ΔE_ST 需要包含双激发的方法 (双杂化 + (D)、ADC(2)、SCS-CC2 等)；杂化泛函 TDA/TD-DFT 给出的负值不可靠，"
                   "建议用 dh-energies 组合绝热能量",
    "near_degenerate": "|ΔE_ST| < 2 k_BT：S1、T1 近简并，ISC 与 RISC 都接近无势垒，结果对 ΔE_ST 的误差很敏感 (建议给 --unc-gap)",
}
