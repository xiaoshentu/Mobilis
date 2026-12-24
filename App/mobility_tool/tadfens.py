# -*- coding: utf-8 -*-
"""Rates of an emitter in a disordered film, averaged over the distribution of ΔE_ST and SOC (v2.12, tadf-ens).

k_RISC depends exponentially on ΔE_ST, so the rate computed with the mean gap is not the mean of the rates of the
molecules. Input: one row per configuration (molecule i of the film, MD frame f) with S1, T1 (eV) and the S1–T1
spin–orbit coupling V (cm⁻¹), optionally T2, ⟨S1|H_SO|T2⟩ and the S1 oscillator strength — e.g. embedded (QM/MM)
TDA single points on MD snapshots (tadf-snap), film-sites site energies, or a Gaussian model.

Rates of one configuration (semiclassical Marcus, λ = S1↔T1 reorganization energy, spin average 1/3 for T→S):
    k_ISC  = 2π/ħ · V²   · FC(−ΔE)              FC(ΔG) = (4πλk_BT)^−½ exp[−(ΔG + λ)² / 4λk_BT]
    k_RISC = 2π/ħ · V²/3 · FC(+ΔE)              (detailed balance k_ISC / k_RISC = 3 e^{ΔE/k_BT} holds exactly)
    via T2 (if given): T1 ⇌ T2 pre-equilibrium,  k_RISC += e^{−(E_T2 − E_T1)/k_BT} · 2π/ħ · V₂²/3 · FC(E_S1 − E_T2)
or, with --nominal (a tadf JSON of the same emitter), the computed reference rates scaled per configuration by
(V/V_ref)² · FC(ΔE)/FC(ΔE_ref), which keeps the vibronic structure of the full calculation.

Time scales. MD frames are ps–ns apart, RISC takes μs: the frame-to-frame fluctuations of one molecule are sampled
many times during one RISC event, so its rate is the frame average ⟨k⟩_f (fast exchange); the molecules do not
exchange their environment on the μs scale, so the film is a static ensemble of molecules with different rates.
The transient PL is therefore a sum of bi-exponentials — non-exponential in the delayed part. It is analysed as in
experiments: prompt / delayed lifetimes and the apparent k_RISC (two-state formulas), and a stretched exponential
(Kohlrausch–Williams–Watts) I_d(t) = A exp[−(t/τ_K)^β] for the delayed part, ⟨τ⟩ = τ_K/β · Γ(1/β).
For a Gaussian gap distribution (σ) the Marcus average is analytic:
    ⟨FC⟩ = (4πλk_BT + 2πσ²)^−½ exp[−(ΔĒ + λ)² / (4λk_BT + 2σ²)]
so the disorder acts like an extra broadening 2σ² next to 4λk_BT and always raises the mean rate of an uphill step.
"""
import csv
import math

import numpy as np

KB = 8.617333262e-5          # eV/K
HBAR = 6.582119569e-16       # eV s
CM = 1.239841984e-4          # eV per cm⁻¹


def fc_marcus(dG, lam, T):
    kt = KB * T
    return np.exp(-(np.asarray(dG, float) + lam) ** 2 / (4 * lam * kt)) / np.sqrt(4 * np.pi * lam * kt)


def fc_gauss_avg(dG_mean, sigma, lam, T):
    """⟨FC⟩ over a Gaussian distribution of ΔG (σ): analytic."""
    kt = KB * T
    w = 4 * lam * kt + 2 * sigma ** 2
    return math.exp(-(dG_mean + lam) ** 2 / w) / math.sqrt(math.pi * w)


def rates_marcus(gap, V, lam, T, gap2=None, V2=None, gap_t2t1=None):
    """k_ISC, k_RISC (s⁻¹) per configuration. gap = E_S1 − E_T1 (eV), V = ⟨S1|H_SO|T1⟩ (cm⁻¹)."""
    gap = np.asarray(gap, float)
    v2 = (np.asarray(V, float) * CM) ** 2
    pref = 2 * np.pi / HBAR
    k_isc = pref * v2 * fc_marcus(-gap, lam, T)
    k_risc = pref * v2 / 3 * fc_marcus(gap, lam, T)
    k_risc_t2 = np.zeros_like(gap)
    if gap2 is not None and V2 is not None and gap_t2t1 is not None:
        w2 = (np.asarray(V2, float) * CM) ** 2
        boltz = np.exp(-np.clip(np.asarray(gap_t2t1, float), 0, None) / (KB * T))
        k_risc_t2 = boltz * pref * w2 / 3 * fc_marcus(np.asarray(gap2, float), lam, T)
        # ISC into T2 when S1 lies above T2 (downhill), reverse by detailed balance through the T1 ⇌ T2 equilibrium
        k_isc = k_isc + pref * w2 * fc_marcus(-np.asarray(gap2, float), lam, T)
    return k_isc, k_risc + k_risc_t2, k_risc_t2


# ----------------------------------------------------------------------------------------------- input
ALIASES = {"site": ("site", "mol", "molecule", "id"), "frame": ("frame", "snapshot", "snap"),
           "S1": ("s1", "e_s1", "es1"), "T1": ("t1", "e_t1", "et1"), "T2": ("t2", "e_t2", "et2"),
           "gap": ("dest", "de_st", "gap", "dst"), "V": ("soc", "soc_s1t1", "v", "soc_t1"),
           "V2": ("soc_s1t2", "soc_t2", "v2"), "fosc": ("fosc", "f", "f_s1")}


def read_table(path):
    with open(path, encoding="utf-8-sig") as fh:
        rows = list(csv.reader(l for l in fh if l.strip() and not l.lstrip().startswith("#")))
    head = [h.strip().lower().replace("δ", "d").replace("Δ", "d") for h in rows[0]]
    data = {}
    for key, al in ALIASES.items():
        for a in al:
            if a in head:
                j = head.index(a)
                vals = []
                for r in rows[1:]:
                    try:
                        vals.append(float(r[j]))
                    except (ValueError, IndexError):
                        vals.append(float("nan"))
                data[key] = np.array(vals)
                break
    n = len(rows) - 1
    if "gap" not in data:
        if "S1" not in data or "T1" not in data:
            raise ValueError(f"{path}: 需要 S1、T1 列 (eV) 或 dEST 列")
        data["gap"] = data["S1"] - data["T1"]
    if "site" not in data:
        data["site"] = np.arange(n, dtype=float)
    return data


def from_sigma(spec, n=2000, seed=5):
    """sigma:gap=0.03,mean=0.12,soc=0.4,soc_rel=0.3 → Gaussian gap, lognormal SOC (one frame per molecule)."""
    v = {k.strip().lower(): float(x) for k, x in (it.split("=") for it in spec.replace(";", ",").split(",") if "=" in it)}
    rng = np.random.default_rng(seed)
    gap = rng.normal(v.get("mean", 0.1), v.get("gap", 0.03), n)
    soc = v.get("soc", 0.5) * np.exp(rng.normal(0, v.get("soc_rel", 0.0), n) - v.get("soc_rel", 0.0) ** 2 / 2)
    return {"site": np.arange(n, dtype=float), "gap": gap, "V": soc}


def components(kr, k_ic, k_isc, k_risc, k_t, start="S1"):
    """S1 population of the two-level S1 ⇌ T1 model: [(rate, amplitude·k_r)] (two exponentials). start: S1
    (optical) or (0.25, 0.75) electrical."""
    kS = kr + k_ic + k_isc
    a, b, c, d = -kS, k_risc, k_isc, -(k_risc + k_t)
    tr, det = a + d, a * d - b * c
    disc = math.sqrt(max(tr * tr / 4 - det, 0.0))
    l1, l2 = -(tr / 2 + disc), -(tr / 2 - disc)            # decay rates (positive), l1 ≥ l2
    p0 = (1.0, 0.0) if start == "S1" else start
    # P_S1(t) = A1 e^{−l1 t} + A2 e^{−l2 t}; A1 + A2 = p_S(0), −l1 A1 − l2 A2 = a p_S + b p_T
    s0, t0 = p0
    dp = a * s0 + b * t0
    if abs(l1 - l2) < 1e-30:
        return [(l1, kr * s0)]
    A1 = (dp + l2 * s0) / (l2 - l1)
    A2 = s0 - A1
    return [(l1, kr * A1), (l2, kr * A2)]


def kww_fit(t, y, t0=None, floor=1e-4):
    """Stretched exponential y = A exp[−((t − t0)/τ)^β] fitted in log space from t0 down to floor · y(t0)."""
    from scipy.optimize import least_squares
    t, y = np.asarray(t, float), np.asarray(y, float)
    if t0 is None:
        t0 = t[int(np.argmax(y))]
    m = (t >= t0) & (y > 0)
    t, y = t[m], y[m]
    if len(t) < 5:
        return None
    m = y >= floor * y[0]
    t, y = t[m] - t0, y[m]
    if len(t) < 5:
        return None
    ly = np.log(y)
    tau0 = max(np.trapezoid(y, t) / y[0], 1e-30) if hasattr(np, "trapezoid") else max(np.trapz(y, t) / y[0], 1e-30)

    def res(p):
        A, lt, b = p
        return A - (t / math.exp(lt)) ** b - ly

    r = least_squares(res, [ly[0], math.log(tau0), 0.8], bounds=([-np.inf, -80, 0.05], [np.inf, 80, 1.5]))
    A, lt, b = r.x
    tau = math.exp(lt)
    return {"A": float(math.exp(A)), "tau_K_s": tau, "beta": float(b),
            "tau_mean_s": float(tau / b * math.gamma(1 / b)),
            "rms_log": float(np.sqrt(np.mean(r.fun ** 2))), "t0_s": float(t0), "t_end_s": float(t[-1] + t0)}


def curve(comps, t):
    r = np.array([x[0] for c in comps for x in c])
    A = np.array([x[1] for c in comps for x in c]) / len(comps)
    out = np.zeros_like(t)
    for k in range(0, len(r), 4096):
        out += (A[None, k:k + 4096] * np.exp(-np.outer(t, r[k:k + 4096]))).sum(1)
    return out


def ensemble(data, T=300.0, lam=0.15, kr=1e8, k_ic=0.0, k_t=0.0, nominal=None, frames="auto", start="S1",
             kr_scale=True):
    """Site rates, ensemble transient and its analysis. data: read_table / from_sigma dict."""
    from .tvcf import apparent_rates, fit_transient
    gap, V = data["gap"], data.get("V")
    n = len(gap)
    notes = []
    if V is None:
        V = np.full(n, nominal["soc"] if nominal and nominal.get("soc") else 0.5)
        notes.append("no_soc")
    V = np.abs(V)
    gap2 = gap_t2t1 = None
    if "T2" in data and "S1" in data and "V2" in data:
        gap2 = data["S1"] - data["T2"]
        gap_t2t1 = data["T2"] - data["T1"]
    k_isc, k_risc, k_t2 = rates_marcus(gap, V, lam, T, gap2, data.get("V2"), gap_t2t1)
    model = "marcus"
    if nominal:
        g0, v0 = nominal["gap"], nominal["soc"] or float(np.sqrt(np.mean(V ** 2)))
        s_r = (V / v0) ** 2 * fc_marcus(gap, lam, T) / fc_marcus(g0, lam, T)
        s_i = (V / v0) ** 2 * fc_marcus(-gap, lam, T) / fc_marcus(-g0, lam, T)
        k_risc, k_isc = nominal["k_RISC"] * s_r, nominal["k_ISC"] * s_i
        kr, k_ic, k_t = nominal.get("k_r", kr), nominal.get("k_IC", k_ic), nominal.get("k_T", k_t)
        model = "nominal"
    krc = np.full(n, kr)
    if kr_scale and "fosc" in data and "S1" in data and np.all(np.isfinite(data["fosc"])):
        f, e = data["fosc"], data["S1"]
        ref = np.mean(f * e ** 2)
        if ref > 0:
            krc = kr * f * e ** 2 / ref
    # group configurations of the same molecule (frames): fast exchange inside a molecule
    site = data["site"]
    uniq, inv = np.unique(site, return_inverse=True)
    per = np.bincount(inv)
    if frames == "static" or (frames == "auto" and per.max() == 1):
        groups = [np.array([i]) for i in range(n)]
        if per.max() == 1:
            notes.append("one_frame")
    elif frames == "dynamic":
        groups = [np.arange(n)]
    else:
        groups = [np.where(inv == j)[0] for j in range(len(uniq))]
    K = {k: np.array([v[g].mean() for g in groups]) for k, v in
         (("k_ISC", k_isc), ("k_RISC", k_risc), ("k_r", krc), ("k_RISC_T2", k_t2))}
    gsite = np.array([gap[g].mean() for g in groups])
    comps = [components(K["k_r"][i], k_ic, K["k_ISC"][i], K["k_RISC"][i], k_t, start) for i in range(len(groups))]
    fit = fit_transient(comps)
    ap = apparent_rates(fit["tau_p_s"], fit["tau_d_s"], fit["Phi_p"], fit["Phi_d"]) if fit["Phi_d"] > 0 else {}
    # the reference: one molecule with the mean gap and the mean V²
    gm, v2m = float(gap.mean()), float(np.mean(V ** 2))
    i0, r0, _ = rates_marcus(np.array([gm]), np.array([math.sqrt(v2m)]), lam, T)
    if nominal:
        r0 = nominal["k_RISC"] * (v2m / nominal["soc"] ** 2 if nominal["soc"] else 1) * \
            fc_marcus(gm, lam, T) / fc_marcus(nominal["gap"], lam, T)
        i0 = nominal["k_ISC"] * (v2m / nominal["soc"] ** 2 if nominal["soc"] else 1) * \
            fc_marcus(-gm, lam, T) / fc_marcus(-nominal["gap"], lam, T)
    r0, i0 = float(np.ravel(r0)[0]), float(np.ravel(i0)[0])
    one = components(kr, k_ic, i0, r0, k_t, start)
    fit1 = fit_transient([one])
    sg = float(gap.std())
    gauss = 2 * np.pi / HBAR * v2m * CM ** 2 / 3 * fc_gauss_avg(gm, sg, lam, T) if model == "marcus" else None
    # transient curve and KWW of the delayed part
    td = fit["tau_d_s"] if math.isfinite(fit["tau_d_s"]) else 1e-3
    t = np.concatenate([np.linspace(0, fit.get("t_split_s", 10 * fit["tau_p_s"]), 200)[:-1],
                        np.geomspace(max(fit.get("t_split_s", 10 * fit["tau_p_s"]), 1e-12), 40 * td, 400)])
    I = curve(comps, t)
    I1 = curve([one], t)
    kww = kww_fit(t, I, t0=fit.get("t_split_s")) if fit["Phi_d"] > 0 else None
    q = (2.5, 16, 50, 84, 97.5)
    sd = static_dynamic(gap, inv) if len(groups) < n else None
    out = {"model": model, "T": T, "lambda_eV": lam, "n_config": int(n), "n_molecules": len(groups),
           "frames_per_molecule": float(per.mean()) if len(groups) < n else 1.0,
           "gap_mean_eV": gm, "gap_sigma_eV": sg, "gap_sigma_static_eV": sd[0] if sd else sg,
           "gap_sigma_dynamic_eV": sd[1] if sd else None,
           "soc_rms_cm": math.sqrt(v2m), "soc_cv": float(V.std() / V.mean()) if V.mean() > 0 else None,
           "corr_gap_soc": float(np.corrcoef(gap, V)[0, 1]) if n > 2 and V.std() > 0 and gap.std() > 0 else None,
           "k_RISC_at_mean": r0, "k_ISC_at_mean": i0,
           "k_RISC_mean": float(K["k_RISC"].mean()), "k_RISC_median": float(np.median(K["k_RISC"])),
           "k_RISC_geomean": float(np.exp(np.mean(np.log(np.clip(K["k_RISC"], 1e-300, None))))),
           "k_RISC_percentiles": [float(x) for x in np.percentile(K["k_RISC"], q)],
           "k_RISC_T2_share": float(K["k_RISC_T2"].sum() / K["k_RISC"].sum()) if K["k_RISC"].sum() > 0 else 0.0,
           "k_ISC_mean": float(K["k_ISC"].mean()), "k_r_mean": float(K["k_r"].mean()),
           "jensen_ratio": float(K["k_RISC"].mean() / r0) if r0 > 0 else None,
           "k_RISC_gauss_analytic": gauss,
           "tau_prompt_s": fit["tau_p_s"], "tau_delayed_s": fit["tau_d_s"], "PLQY_prompt": fit["Phi_p"],
           "PLQY_delayed": fit["Phi_d"], "PLQY_total": fit["Phi_p"] + fit["Phi_d"],
           "tau_delayed_single_s": fit1["tau_d_s"], "fit_rms_log_delayed": fit.get("rms_log_delayed"),
           "k_RISC_app": ap.get("k_RISC_app"), "k_ISC_app": ap.get("k_ISC_app"), "k_r_app": ap.get("k_r_app"),
           "kww": kww, "percentiles": q, "notes": notes, "excitation": "optical" if start == "S1" else "electrical",
           "site_gap_eV": gsite.tolist(), "site_k_RISC": K["k_RISC"].tolist()}
    return out, {"t_s": t, "I": I, "I_single": I1}


def static_dynamic(gap, inv):
    """σ of the molecule means (static) and σ inside the molecules (dynamic)."""
    m = np.bincount(inv, weights=gap) / np.bincount(inv)
    dyn = gap - m[inv]
    cnt = np.bincount(inv)
    dof = max(len(gap) - len(m), 1)
    return float(m.std()), float(np.sqrt((dyn ** 2).sum() / dof)) if cnt.max() > 1 else None


def load_nominal(path, T=300.0):
    """Reference rates from a tadf JSON (results at the closest temperature)."""
    import json
    d = json.load(open(path, encoding="utf-8"))
    res = d.get("results") or [d]
    r = min(res, key=lambda x: abs(x.get("T", T) - T))
    gap = d.get("dE_ST_eV", r.get("dE_ST_eV"))
    if gap is None and "E_S1" in d and "E_T1" in d:
        gap = d["E_S1"] - d["E_T1"]
    if gap is None or "k_RISC" not in r:
        raise ValueError(f"{path}: 不是 tadf 的结果 JSON (需要 dE_ST_eV 与 k_RISC)")
    soc = d.get("SOC_cm-1", d.get("soc_cm", 0.0))
    return {"gap": float(gap), "soc": float(soc or 0.0), "lambda": d.get("lambda_S1T1_eV"),
            "k_RISC": float(r["k_RISC"]), "k_ISC": float(r["k_ISC"]), "k_r": float(r.get("k_r_S1", 1e8)),
            "k_IC": float(r.get("k_IC_S1", 0.0)), "k_T": float(r.get("k_p_T1", 0.0) + r.get("k_nr_T1", 0.0))}


def compare_trpl(t_s, I, exp, t0=None):
    """Measured decay (expspec.load_decay dict, t in ns) against the computed transient: both normalised at the start
    of the delayed window, KWW of both, rms of log10 I on the common window."""
    te = np.asarray(exp["t"], float) * 1e-9
    ye = np.asarray(exp["y"], float)
    k0 = int(np.argmax(ye))
    bg = float(np.median(ye[-max(len(ye) // 20, 3):])) if len(ye) > 60 else 0.0
    bg = min(bg, 0.5 * ye[k0])
    ye = ye - bg
    te = te - te[k0]
    if t0 is None:
        t0 = t_s[int(np.argmax(I > 0))]
    ke = kww_fit(te, ye, t0=t0)
    kc = kww_fit(t_s, I, t0=t0)
    m = (te >= t0) & (te <= t_s.max()) & (ye > 0)
    if m.sum() < 5:
        return {"kww_exp": ke, "kww_calc": kc, "n_points": int(m.sum())}
    ic = np.interp(te[m], t_s, I)
    ie0 = np.interp(t0, te[ye > 0], ye[ye > 0])
    ic0 = np.interp(t0, t_s, I)
    ok = ic > 0
    d = np.log10(ye[m][ok] / ie0) - np.log10(ic[ok] / ic0)
    return {"kww_exp": ke, "kww_calc": kc, "n_points": int(ok.sum()), "rms_log10": float(np.sqrt(np.mean(d ** 2))),
            "bias_log10": float(np.mean(d)), "t0_s": float(t0), "background": bg,
            "t_exp_s": te[m][ok].tolist(), "I_exp_norm": (ye[m][ok] / ie0).tolist()}


def write_curve(path, t, I, I1):
    with open(path, "w", newline="", encoding="utf-8") as fh:
        w = csv.writer(fh)
        w.writerow(["t_ns", "I_ensemble", "I_mean_parameters"])
        for a, b, c in zip(t, I, I1):
            w.writerow([f"{a * 1e9:.6g}", f"{b:.6g}", f"{c:.6g}"])


def plot(path, rep, cur, cmp_=None):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    fig, ax = plt.subplots(1, 2, figsize=(10, 4))
    t, I, I1 = cur["t_s"] * 1e6, cur["I"], cur["I_single"]
    pos = (I > 0) & (t > 0)
    n0 = I[pos][0]
    ax[0].semilogy(t[pos], I[pos] / n0, label="ensemble")
    ax[0].semilogy(t[pos], np.clip(I1[pos], 1e-300, None) / n0, "--", label="mean ΔE_ST")
    if rep.get("kww"):
        k = rep["kww"]
        tt = t[t * 1e-6 >= k["t0_s"]] * 1e-6
        ax[0].semilogy(tt * 1e6, k["A"] * np.exp(-((tt - k["t0_s"]) / k["tau_K_s"]) ** k["beta"]) / n0, ":",
                       label=f"KWW β={k['beta']:.2f}")
    if cmp_ and cmp_.get("t_exp_s"):
        ic0 = np.interp(cmp_["t0_s"], cur["t_s"], I)
        ax[0].semilogy(np.array(cmp_["t_exp_s"]) * 1e6, np.array(cmp_["I_exp_norm"]) * ic0 / n0, ".", ms=3,
                       label="TRPL")
    ax[0].set_xlabel("t / μs")
    ax[0].set_ylabel("I (norm.)")
    ax[0].set_ylim(1e-6, 2)
    ax[0].legend(fontsize=8)
    g = np.array(rep["site_gap_eV"]) * 1000
    k = np.array(rep["site_k_RISC"])
    ax[1].semilogy(g, k, ".", ms=3)
    ax[1].axhline(rep["k_RISC_mean"], color="C1", label="⟨k_RISC⟩")
    ax[1].axhline(rep["k_RISC_at_mean"], color="C2", ls="--", label="k_RISC(⟨ΔE_ST⟩)")
    ax[1].set_xlabel("ΔE_ST / meV")
    ax[1].set_ylabel("k_RISC / s⁻¹")
    ax[1].legend(fontsize=8)
    fig.tight_layout()
    fig.savefig(path, dpi=150)
    plt.close(fig)
