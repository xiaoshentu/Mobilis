"""Ablation of a TADF rate calculation: which ingredient decides the rates (and the agreement with experiment).

From the full model each ingredient is switched off in turn (leave-one-out), then all together (minimal model):
    Duschinsky   every pair of states → displaced harmonic oscillators with the initial-state modes and frequencies
                 (no mode mixing, no frequency change); HT and NAC vectors stay valid (initial-state modes)
    HT           Herzberg–Teller derivatives of the dipole and of the SOC → Franck–Condon
    spin-vib     second-order coupling via T2 (ht_sv)
    Tn           higher triplets (T2, T3) removed: S1/T1 two-state kinetics
    energies     adiabatic energies of the fchk files (TD-DFT) instead of the corrected ones given to the Emitter
"""
import copy

import numpy as np

from .tvcf import Pair

KEYS = ("k_r_S1", "k_IC_S1", "k_ISC", "k_RISC", "tau_prompt_s", "tau_delayed_s", "PLQY_total")


def displaced(pair):
    """Displaced-oscillator version of a Pair on the initial-state modes: w_f := w_i, J = 1, D → Jᵀ D."""
    dQ = pair.D / np.sqrt(pair.w_f)
    Di = (pair.J.T @ dQ) * np.sqrt(pair.w_i)
    p = Pair(pair.w_i, pair.w_i, None, Di, pair.label_i, pair.label_f, pair.warnings)
    for k, v in pair.__dict__.items():                      # masses, dE_fchk, modes … (used for projections)
        if k not in p.__dict__:
            p.__dict__[k] = v
    return p


def _no_duschinsky(em):
    for name in ("s1s0", "s1t1", "t1s0"):
        setattr(em, name, displaced(getattr(em, name)))
    for t in em.triplets:
        if t["pair"] is not None:
            t["pair"] = displaced(t["pair"])


def _no_ht(em):
    em.ht_mu = None
    em.ht_soc = None


def _no_sv(em):
    em.ht_sv = None


def _no_tn(em):
    em.triplets = []
    em.ht_sv = None


def _dft_energies(em):
    e1, et = em.s1s0.dE_fchk, em.t1s0.dE_fchk
    shift = et - em.e_t1
    for t in em.triplets:
        t["e"] = t["e"] + shift
    em.e_s1, em.e_t1 = e1, et


def available(em):
    out = [("duschinsky", "无 Duschinsky (位移谐振子)", _no_duschinsky)]
    if em.ht_mu is not None or em.ht_soc is not None:
        out.append(("ht", "无 Herzberg–Teller", _no_ht))
    if em.ht_sv is not None:
        out.append(("spin_vib", "无自旋–振动耦合", _no_sv))
    if em.triplets:
        out.append(("tn", "无 T2/T3 (S1/T1 两态)", _no_tn))
    e1, et = em.s1s0.dE_fchk, em.t1s0.dE_fchk
    if e1 is not None and et is not None and (abs(e1 - em.e_s1) > 1e-4 or abs(et - em.e_t1) > 1e-4):
        out.append(("energies", "TD-DFT 能量 (无高精度校正)", _dft_energies))
    return out


def _pick(r):
    o = {k: r.get(k) for k in KEYS}
    ms = r.get("multistate")
    if ms:
        o.update(tau_prompt_s=ms["tau_prompt_s"], tau_delayed_s=ms["tau_delayed_s"], PLQY_total=ms["PLQY_total"])
        o["k_RISC_app"] = ms.get("k_RISC_app")
    return o


def run(em, T=300.0, exp=None):
    """rows: [{name, label, rates…, ratio_k_RISC (to the full model), log_err (log10 calc/exp of the observables in
    exp = {"k_RISC": …, "k_r_S1": …, "tau_delayed_s": …})}]."""
    var = available(em)
    rows = []

    def one(key, label, fns):
        e2 = copy.deepcopy(em)
        for f in fns:
            f(e2)
        r = _pick(e2.rates(T))
        r.update(name=key, label=label, dE_ST_eV=e2.e_s1 - e2.e_t1)
        rows.append(r)
    one("full", "完整模型", [])
    for key, label, f in var:
        one(key, label, [f])
    if len(var) > 1:
        one("minimal", "最简模型 (全部关闭)", [f for _, _, f in var])
    full = rows[0]
    for r in rows:
        kr = r.get("k_RISC_app") or r["k_RISC"]
        k0 = full.get("k_RISC_app") or full["k_RISC"]
        r["k_RISC_obs"] = kr
        r["ratio_k_RISC"] = kr / k0 if k0 else float("nan")
        if exp:
            errs = {}
            for k, v in exp.items():
                c = r["k_RISC_obs"] if k == "k_RISC" else r.get(k)
                if c and v:
                    errs[k] = float(np.log10(c / v))
            r["log_err"] = errs
            r["rms_log_err"] = float(np.sqrt(np.mean([x * x for x in errs.values()]))) if errs else None
    return rows
