"""Calculated rates against variable-temperature measurements (Arrhenius analysis).

Measured file: CSV / whitespace table with a header; first column the temperature (K), then any of
    k_RISC, k_ISC, k_r, k_IC (s⁻¹), tau_d (μs), tau_p (ns), PLQY  (column names are case-insensitive;
    'kRISC', 'tau_delayed', 'τd' etc. are recognised).
Each rate gives an activation energy from ln k = ln A − E_a / (k_B T); for the delayed lifetime 1/τ_d is used.
"""
import re

import numpy as np

KB_EV = 8.617333262e-5
ALIASES = {
    "k_risc": ("k_risc", "krisc", "k_risc_app", "risc"),
    "k_isc": ("k_isc", "kisc", "isc"),
    "k_r": ("k_r", "kr", "k_rad"),
    "k_ic": ("k_ic", "kic"),
    "tau_d": ("tau_d", "taud", "tau_delayed", "τd", "τ_d", "tau_df", "taudf"),
    "tau_p": ("tau_p", "taup", "tau_prompt", "τp", "τ_p", "tau_pf", "taupf"),
    "plqy": ("plqy", "phi", "qy"),
}
UNITS = {"tau_d": 1e-6, "tau_p": 1e-9}      # file units → s
LABEL = {"k_risc": "k_RISC", "k_isc": "k_ISC", "k_r": "k_r", "k_ic": "k_IC", "tau_d": "1/τ_d", "tau_p": "1/τ_p",
         "plqy": "PLQY"}


def _key(name):
    n = name.strip().lower().replace(" ", "").replace("(s-1)", "").replace("/s-1", "")
    n = re.sub(r"[/(].*$", "", n)
    for k, al in ALIASES.items():
        if n in al:
            return k
    return None


def read_exp_temp(path):
    rows = [l.strip() for l in open(path, encoding="utf-8-sig", errors="ignore") if l.strip() and not l.startswith("#")]
    sep = r"\s*[,\t;]\s*" if re.search(r"[,\t;]", rows[0]) else r"\s+"
    head = re.split(sep, rows[0])
    keys = [None] + [_key(h) for h in head[1:]]
    data = {"T": []}
    for k in keys[1:]:
        if k:
            data[k] = []
    for l in rows[1:]:
        v = re.split(sep, l)
        try:
            T = float(v[0])
        except ValueError:
            continue
        data["T"].append(T)
        for k, x in zip(keys[1:], v[1:]):
            if k:
                try:
                    val = float(x)
                    data[k].append(val * UNITS.get(k, 1.0))
                except ValueError:
                    data[k].append(np.nan)
    if not any(k != "T" for k in data):
        raise ValueError(f"{path}: no known columns (k_RISC, k_ISC, k_r, k_IC, tau_d, tau_p, PLQY)")
    return {k: np.array(v, float) for k, v in data.items()}


def calc_value(r, key):
    """Calculated counterpart of a measured quantity from one tadf result (multistate aware)."""
    ms = r.get("multistate")
    if key == "k_risc":
        return (ms or {}).get("k_RISC_app") or (ms or {}).get("k_RISC_eq") or r.get("k_RISC")
    if key == "k_isc":
        return (ms or {}).get("k_ISC_app") or r.get("k_ISC")
    if key == "k_r":
        return (ms or {}).get("k_r_app") or r.get("k_r_S1")
    if key == "k_ic":
        return r.get("k_IC_S1")
    if key == "tau_d":
        return (ms or r).get("tau_delayed_s")
    if key == "tau_p":
        return (ms or r).get("tau_prompt_s")
    if key == "plqy":
        return (ms or r).get("PLQY_total")
    return None


def arrhenius(T, k):
    """E_a (meV) and the prefactor from a straight line of ln k against 1/(k_B T)."""
    T, k = np.asarray(T, float), np.asarray(k, float)
    m = np.isfinite(k) & (k > 0)
    if m.sum() < 2:
        return None
    x = 1.0 / (KB_EV * T[m])
    y = np.log(k[m])
    b, a = np.polyfit(x, y, 1)
    yhat = a + b * x
    r2 = 1 - ((y - yhat) ** 2).sum() / max(((y - y.mean()) ** 2).sum(), 1e-300)
    return {"Ea_meV": float(-1000 * b), "A": float(np.exp(a)), "r2": float(r2), "n": int(m.sum())}


def as_rate(key, v):
    return 1.0 / v if key in ("tau_d", "tau_p") else v


def compare(results, exp):
    """results: tadf results (one per temperature); exp: read_exp_temp. Rows per quantity with E_a calc / exp."""
    calcT = np.array([r["T_K"] if "T_K" in r else r["T"] for r in results], float)
    out = {}
    for key, vals in exp.items():
        if key == "T":
            continue
        calc = []
        for T in exp["T"]:
            j = int(np.argmin(abs(calcT - T)))
            calc.append(calc_value(results[j], key) if abs(calcT[j] - T) < 0.6 else np.nan)
        calc = np.array([np.nan if c is None else c for c in calc], float)
        row = {"T": exp["T"].tolist(), "exp": vals.tolist(), "calc": calc.tolist()}
        if key != "plqy":
            row["arrhenius_exp"] = arrhenius(exp["T"], as_rate(key, vals))
            row["arrhenius_calc"] = arrhenius(exp["T"], as_rate(key, calc))
        ok = np.isfinite(calc) & np.isfinite(vals) & (vals > 0) & (calc > 0)
        if ok.any() and key != "plqy":
            row["rms_log10"] = float(np.sqrt(np.mean(np.log10(calc[ok] / vals[ok]) ** 2)))
        out[key] = row
    return out


def figure(cmp_, out, title=""):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    keys = [k for k in cmp_ if k != "plqy"]
    if not keys:
        return None
    fig, axs = plt.subplots(1, len(keys), figsize=(3.3 * len(keys), 3.0), squeeze=False)
    for ax, k in zip(axs[0], keys):
        r = cmp_[k]
        T = np.array(r["T"])
        x = 1000.0 / T
        ye, yc = as_rate(k, np.array(r["exp"])), as_rate(k, np.array(r["calc"]))
        ax.semilogy(x, ye, "o", color="black", mfc="white", label="exp.")
        ax.semilogy(x, yc, "s", color="#C8423B", label="calc.")
        for key2, col, ls in (("arrhenius_exp", "black", "--"), ("arrhenius_calc", "#C8423B", "-")):
            fit = r.get(key2)
            if fit:
                xx = np.linspace(x.min(), x.max(), 50)
                ax.semilogy(xx, fit["A"] * np.exp(-fit["Ea_meV"] / 1000 / (KB_EV * 1000 / xx)), ls, color=col, lw=1)
        ea = [f"{lab} {r[k2]['Ea_meV']:.0f} meV" for k2, lab in (("arrhenius_exp", "exp"), ("arrhenius_calc", "calc"))
              if r.get(k2)]
        ax.set_title(f"{LABEL[k]}   E$_a$: " + ", ".join(ea), fontsize=8)
        ax.set_xlabel("1000 / T (K$^{-1}$)")
        ax.set_ylabel(f"{LABEL[k]} (s$^{{-1}}$)")
        ax.legend(frameon=False, fontsize=7)
        for s in ("top", "right"):
            ax.spines[s].set_visible(False)
    if title:
        fig.suptitle(title, fontsize=9)
    fig.tight_layout()
    fig.savefig(out, dpi=300, facecolor="white")
    plt.close(fig)
    return out
