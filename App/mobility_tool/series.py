"""Multi-crystal summary (series): one row per crystal from the optoel JSON files, optional measured values, a table
(csv + markdown) and a four-panel figure — the emission / transport trade-off across a family of emitters.

Columns: λ_h, λ_e, J_max, 2|J|/λ and μ_max of holes and electrons, ΔE_ST, k_r, k_ISC, k_RISC, τ_delayed, PLQY,
fluorescence peak and FWHM, Davydov splitting, crystal I00/I01, coherence number. Measured values (csv: name, and any
of PLQY_exp, kRISC_exp, peak_exp_nm, fwhm_exp_nm, mu_h_exp, mu_e_exp) are merged by name and set against the
calculated ones (Spearman rank correlation, the meaningful test for a series computed at one level of theory).
"""
import csv
import json
import os

import numpy as np

COLS = [("name", "name", "{}"), ("lambda_h_meV", "λ_h / meV", "{:.0f}"), ("lambda_e_meV", "λ_e / meV", "{:.0f}"),
        ("J_h_meV", "J_max,h / meV", "{:.1f}"), ("J_e_meV", "J_max,e / meV", "{:.1f}"),
        ("mu_h", "μ_h / cm² V⁻¹ s⁻¹", "{:.3g}"), ("mu_e", "μ_e / cm² V⁻¹ s⁻¹", "{:.3g}"),
        ("dEST_meV", "ΔE_ST / meV", "{:.0f}"), ("k_r", "k_r / s⁻¹", "{:.2e}"), ("k_ISC", "k_ISC / s⁻¹", "{:.2e}"),
        ("k_RISC", "k_RISC / s⁻¹", "{:.2e}"), ("tau_d_us", "τ_d / μs", "{:.3g}"), ("PLQY", "PLQY", "{:.2f}"),
        ("peak_nm", "λ_em / nm", "{:.1f}"), ("fwhm_nm", "FWHM / nm", "{:.1f}"), ("davydov_meV", "Davydov / meV", "{:.1f}"),
        ("I00_I01", "I00/I01 (crystal)", "{:.2f}"), ("N_coh", "N_coh", "{:.2f}")]


def row_from_optoel(path, name=None):
    js = json.load(open(path, encoding="utf-8"))
    tr, ph, ex = js["transport"], js["photophysics"], js.get("exciton", {})
    m = tr["mobility"]
    nm = name or os.path.splitext(os.path.basename(js.get("cif") or path))[0].replace("_optoel", "")
    r = {"name": nm, "lambda_h_meV": 1000 * js["lambda_h_eV"], "lambda_e_meV": 1000 * js["lambda_e_eV"],
         "J_h_meV": tr["J_max_meV"]["hole"], "J_e_meV": tr["J_max_meV"]["electron"],
         "mu_h": m["hole"]["mu_max"], "mu_e": m["electron"]["mu_max"],
         "regime_h": m["hole"]["regime"], "regime_e": m["electron"]["regime"],
         "dEST_meV": 1000 * ph["dE_ST_eV"], "k_r": ph["k_r_S1"], "k_ISC": ph["k_ISC"], "k_RISC": ph["k_RISC"],
         "tau_d_us": ph["tau_delayed_s"] * 1e6, "PLQY": ph["PLQY_total"],
         "peak_nm": ph["fluorescence"]["peak_nm"], "fwhm_nm": ph["fluorescence"]["fwhm_nm"], "source": path}
    if ex and "skipped" not in ex:
        r.update(davydov_meV=ex["split_meV"], I00_I01=ex["I00_I01"], N_coh=ex["N_coh"])
    return r


def read_exp(path):
    out = {}
    with open(path, encoding="utf-8-sig") as fh:
        for r in csv.DictReader(fh):
            nm = (r.get("name") or "").strip()
            if not nm:
                continue
            out[nm] = {k: float(v) for k, v in r.items() if k != "name" and v not in (None, "")
                       and _isnum(v)}
    return out


def _isnum(v):
    try:
        float(v)
        return True
    except ValueError:
        return False


def spearman(x, y):
    x, y = np.asarray(x, float), np.asarray(y, float)
    ok = np.isfinite(x) & np.isfinite(y)
    if ok.sum() < 3:
        return float("nan")
    rx = np.argsort(np.argsort(x[ok])).astype(float)
    ry = np.argsort(np.argsort(y[ok])).astype(float)
    return float(np.corrcoef(rx, ry)[0, 1])


PAIRS = [("PLQY", "PLQY_exp"), ("k_RISC", "kRISC_exp"), ("peak_nm", "peak_exp_nm"), ("fwhm_nm", "fwhm_exp_nm"),
         ("mu_h", "mu_h_exp"), ("mu_e", "mu_e_exp")]


def build(paths, exp=None):
    rows = [row_from_optoel(p) for p in paths]
    corr = {}
    if exp:
        for r in rows:
            r.update(exp.get(r["name"], {}))
        for c, e in PAIRS:
            xs = [r.get(c, np.nan) for r in rows]
            ys = [r.get(e, np.nan) for r in rows]
            n = int(np.sum(np.isfinite(xs) & np.isfinite(ys)))
            if n >= 3:
                corr[c] = {"n": n, "spearman": spearman(xs, ys)}
    return rows, corr


def write(rows, corr, prefix):
    keys = [k for k, _, _ in COLS] + ["regime_h", "regime_e"] + sorted({k for r in rows for k in r if k.endswith(
        ("_exp", "_exp_nm"))})
    with open(prefix + ".csv", "w", newline="", encoding="utf-8-sig") as fh:
        w = csv.writer(fh)
        w.writerow(keys)
        for r in rows:
            w.writerow([r.get(k, "") for k in keys])
    L = ["| " + " | ".join(h for _, h, _ in COLS) + " |", "|" + "---|" * len(COLS)]
    for r in rows:
        L.append("| " + " | ".join(f.format(r[k]) if r.get(k) is not None and (k == "name" or np.isfinite(r[k]))
                                   else "–" for k, _, f in COLS) + " |")
    if corr:
        L += ["", "Spearman rank correlation, calculated vs measured:", ""]
        L += [f"- {c}: ρ = {v['spearman']:.2f} (n = {v['n']})" for c, v in corr.items()]
    with open(prefix + ".md", "w", encoding="utf-8") as fh:
        fh.write("\n".join(L) + "\n")
    return prefix + ".csv", prefix + ".md"


def plot(rows, path):
    from matplotlib.figure import Figure
    names = [r["name"] for r in rows]
    x = np.arange(len(rows))
    fig = Figure(figsize=(10, 7.5))
    ax = fig.subplots(2, 2)
    a = ax[0, 0]
    a.bar(x - 0.2, [r["mu_h"] for r in rows], 0.4, label="hole", color="#d1495b")
    a.bar(x + 0.2, [r["mu_e"] for r in rows], 0.4, label="electron", color="#3b6fb6")
    a.set_yscale("log")
    a.set_xticks(x, names, rotation=40, ha="right", fontsize=8)
    a.set_ylabel("μ_max / cm² V⁻¹ s⁻¹")
    a.legend(frameon=False, fontsize=8)
    a = ax[0, 1]
    a.scatter([r["dEST_meV"] for r in rows], [r["k_RISC"] for r in rows], color="#2a9d8f", label="calc.")
    if any("kRISC_exp" in r for r in rows):
        a.scatter([r["dEST_meV"] for r in rows if "kRISC_exp" in r], [r["kRISC_exp"] for r in rows if "kRISC_exp" in r],
                  marker="s", facecolors="none", edgecolors="k", label="exp.")
    for r in rows:
        a.annotate(r["name"], (r["dEST_meV"], r["k_RISC"]), fontsize=7, xytext=(3, 3), textcoords="offset points")
    a.set_yscale("log")
    a.set_xlabel("ΔE_ST / meV")
    a.set_ylabel("k_RISC / s⁻¹")
    a.legend(frameon=False, fontsize=8)
    a = ax[1, 0]
    mu = [max(r["mu_h"], r["mu_e"]) for r in rows]
    a.scatter(mu, [r["PLQY"] for r in rows], color="#e9c46a", edgecolors="k")
    for r, m in zip(rows, mu):
        a.annotate(r["name"], (m, r["PLQY"]), fontsize=7, xytext=(3, 3), textcoords="offset points")
    a.set_xscale("log")
    a.set_xlabel("max(μ_h, μ_e) / cm² V⁻¹ s⁻¹")
    a.set_ylabel("PLQY (calc.)")
    a.set_title("emission–transport trade-off", fontsize=9)
    a = ax[1, 1]
    a.bar(x, [r["fwhm_nm"] for r in rows], 0.5, color="#8d99ae", label="calc. (monomer)")
    if any("fwhm_exp_nm" in r for r in rows):
        a.scatter(x, [r.get("fwhm_exp_nm", np.nan) for r in rows], color="k", marker="D", label="exp.", zorder=3)
    a.set_xticks(x, names, rotation=40, ha="right", fontsize=8)
    a.set_ylabel("FWHM / nm")
    a.legend(frameon=False, fontsize=8)
    fig.tight_layout()
    fig.savefig(path, dpi=200)
    return path


# ------------------------------------------------------------------------------------------ EQE decomposition


def eqe_rows(paths, exp=None, singlet_fraction=None):
    """One row per outcouple --out JSON: Θ, F, η_out, η_exc (or q_eff), EQE, measured EQE and the implied γ·χ =
    EQE_exp / (η_out · η_exc). exp: {name: EQE_max %} overrides / supplies the measured values.
    singlet_fraction: recompute η_exc with this fraction of singlet excitons where the JSON allows it (TADF rates
    stored, or a fluorescent emitter with χ = singlet fraction); other rows keep their values."""
    from .outcoupling import eta_exc
    rows = []
    for p in paths:
        js = json.load(open(p, encoding="utf-8"))
        e, o = dict(js["eqe"]), js["optics"]
        name = js.get("name") or os.path.splitext(os.path.basename(p))[0].replace("_outcouple", "").replace("_oc", "")
        sf_used = e.get("singlet_fraction")
        if singlet_fraction is not None:
            g = e.get("gamma", 1.0)
            if e.get("rates"):
                rt = e["rates"]
                ex_new = eta_exc(rt["k_r"], rt["k_nrS"], rt["k_isc"], rt["k_risc"], rt["k_nrT"], o["F"],
                                 singlet_fraction)[0]
                e.update(eta_exc=ex_new, EQE=g * ex_new * o["eta_out"])
                sf_used = singlet_fraction
            elif js.get("emitter") == "fluorescent" and "q_eff" in e:
                e.update(chi=singlet_fraction, EQE=g * singlet_fraction * e["q_eff"] * o["eta_out"])
                sf_used = singlet_fraction
        ex = e.get("eta_exc", e.get("q_eff"))
        if "eta_exc" not in e and js.get("emitter") == "fluorescent":
            ex = e.get("chi", 1.0) * e["q_eff"]
        r = {"name": name, "theta": js["theta"], "F": o["F"], "eta_out": o["eta_out"], "eta_exc": ex,
             "EQE": e["EQE"], "air": o["air"], "substrate": o["substrate"],
             "waveguide": o["waveguide_absorption"], "spp": o["evanescent_spp"], "source": p}
        if sf_used is not None:
            r["singlet_fraction"] = sf_used
        x = (exp or {}).get(name, js.get("exp_eqe"))
        if x is not None:
            r["EQE_exp"] = x / 100.0
            r["gamma_chi"] = r["EQE_exp"] / (r["eta_out"] * ex) if ex else float("nan")
        rows.append(r)
    corr = None
    xs = [r["EQE"] for r in rows if "EQE_exp" in r]
    ys = [r["EQE_exp"] for r in rows if "EQE_exp" in r]
    if len(xs) >= 3:
        corr = {"n": len(xs), "spearman": spearman(xs, ys),
                "mae": float(np.mean(np.abs(np.array(xs) - np.array(ys))))}
    return rows, corr


def eqe_write(rows, corr, prefix):
    keys = ["name", "theta", "F", "eta_out", "eta_exc", "EQE", "EQE_exp", "gamma_chi", "air", "substrate",
            "waveguide", "spp"] + (["singlet_fraction"] if any("singlet_fraction" in r for r in rows) else [])
    with open(prefix + ".csv", "w", newline="", encoding="utf-8-sig") as fh:
        w = csv.writer(fh)
        w.writerow(keys)
        for r in rows:
            w.writerow([r.get(k, "") if not isinstance(r.get(k), float) else f"{r[k]:.4g}" for k in keys])
    L = ["| name | Θ | F | η_out / % | η_exc / % | EQE calc. / % | EQE exp. / % | γ·χ implied |", "|---|---|---|---|---|---|---|---|"]
    for r in rows:
        L.append(f"| {r['name']} | {r['theta']:.2f} | {r['F']:.2f} | {100 * r['eta_out']:.1f} | {100 * r['eta_exc']:.1f} | "
                 f"{100 * r['EQE']:.1f} | " + (f"{100 * r['EQE_exp']:.1f} | {r['gamma_chi']:.2f} |" if "EQE_exp" in r
                                               else "– | – |"))
    if corr:
        L += ["", f"calculated vs measured EQE: Spearman ρ = {corr['spearman']:.2f}, mean absolute error "
                  f"{100 * corr['mae']:.1f} points (n = {corr['n']})"]
    with open(prefix + ".md", "w", encoding="utf-8") as fh:
        fh.write("\n".join(L) + "\n")
    return prefix + ".csv", prefix + ".md"


def eqe_plot(rows, path):
    from matplotlib.figure import Figure
    fig = Figure(figsize=(10, 3.8))
    ax = fig.subplots(1, 2)
    x = np.arange(len(rows))
    names = [r["name"] for r in rows]
    a = ax[0]
    bot = np.zeros(len(rows))
    for key, lab, col in (("air", "air (η_out)", "#2a9d8f"), ("substrate", "substrate", "#e9c46a"),
                          ("waveguide", "waveguide + absorption", "#f4a261"), ("spp", "SPP / evanescent", "#d1495b")):
        v = np.array([100 * r[key] for r in rows])
        a.bar(x, v, 0.6, bottom=bot, label=lab, color=col)
        bot += v
    a.set_xticks(x, names, rotation=40, ha="right", fontsize=8)
    a.set_ylabel("% of emitted power")
    a.legend(fontsize=7, frameon=False, ncol=2, loc="lower center", bbox_to_anchor=(0.5, 1.0))
    a = ax[1]
    a.bar(x - 0.2, [100 * r["EQE"] for r in rows], 0.4, color="#3b6fb6", label="calc. (γ = 1)")
    if any("EQE_exp" in r for r in rows):
        a.bar(x + 0.2, [100 * r.get("EQE_exp", np.nan) for r in rows], 0.4, color="0.35", label="exp. EQE_max")
    a.set_xticks(x, names, rotation=40, ha="right", fontsize=8)
    a.set_ylabel("EQE / %")
    a.legend(fontsize=8, frameon=False)
    fig.tight_layout()
    fig.savefig(path, dpi=200)
    return path


def waterfall_steps(js):
    """EQE of one outcouple JSON as a product, step by step from 100 %: γ (charge balance), χ (excitons that can emit),
    Φ_PL (in the cavity), η_out. With TADF rates η_exc holds spin statistics and RISC together: Φ_PL is the yield for
    singlets only (photoexcitation) and χ = η_exc / Φ_PL the harvested exciton fraction."""
    from .outcoupling import eta_exc
    e, o = js["eqe"], js["optics"]
    g = float(e.get("gamma", 1.0))
    if e.get("rates"):
        rt = e["rates"]
        ex, phi, _ = eta_exc(rt["k_r"], rt["k_nrS"], rt["k_isc"], rt["k_risc"], rt["k_nrT"], o["F"],
                             e.get("singlet_fraction", 0.25))
        chi = ex / phi if phi else 0.0
    else:
        phi, chi = float(e["q_eff"]), float(e.get("chi", 1.0))
    f = [("γ", g), ("χ", chi), ("Φ$_{PL}$", phi), ("η$_{out}$", float(o["eta_out"]))]
    left, steps = 1.0, []
    for name, v in f:
        steps.append({"factor": name, "value": v, "before": left, "after": left * v})
        left *= v
    return steps


def waterfall_plot(paths, path):
    """Loss waterfall 100 % → EQE, one panel per emitter."""
    import json as _json
    import matplotlib
    from matplotlib.figure import Figure
    from .dhmethods import COLORS, INK, SOFT, rc, save
    data = []
    for p in paths:
        js = _json.load(open(p, encoding="utf-8"))
        nm = js.get("name") or os.path.splitext(os.path.basename(p))[0].replace("_outcouple", "").replace("_oc", "")
        data.append((nm, waterfall_steps(js), js.get("exp_eqe")))
    nc = min(3, len(data))
    nr = -(-len(data) // nc)
    with matplotlib.rc_context(rc()):
        fig = Figure(figsize=(2.9 * nc, 2.6 * nr))
        axs = np.atleast_1d(fig.subplots(nr, nc, squeeze=False)).ravel()
        for ax, (nm, st, ex) in zip(axs, data):
            for k, s in enumerate(st):
                ax.bar(k, 100 * (s["before"] - s["after"]), 0.62, bottom=100 * s["after"], color=COLORS[1])
                ax.plot([k - 0.31, k + 1.31], [100 * s["after"]] * 2, color=SOFT, lw=0.7)
                ax.text(k, 100 * s["before"] + 1.5, f"{s['value']:.2f}", ha="center", va="bottom", fontsize=7)
            q = 100 * st[-1]["after"]
            ax.bar(len(st), q, 0.62, color=COLORS[0])
            ax.text(len(st), q + 1.5, f"{q:.1f}%", ha="center", va="bottom", fontsize=7, color=INK)
            if ex is not None:
                ax.plot([len(st) - 0.4, len(st) + 0.4], [ex, ex], color=INK, lw=1.4, ls="--")
                ax.text(len(st) + 0.42, ex, f"exp. {ex:g}%", fontsize=6, va="center", ha="left")
            ax.set_xticks(range(len(st) + 1), [s["factor"] for s in st] + ["EQE"])
            ax.set_xlim(-0.5, len(st) + (1.75 if ex is not None else 0.5))
            ax.set_ylim(0, 110)
            ax.set_title(nm, fontsize=9, loc="left")
            ax.tick_params(axis="x", length=0)
        for ax in axs[len(data):]:
            ax.set_visible(False)
        for ax in axs[::nc]:
            ax.set_ylabel("Remaining excitations / %")
        fig.tight_layout()
        return save(fig, path)
