# -*- coding: utf-8 -*-
"""Temperature dependence of the mobility: calculated against measured (command mu-t).

Each series (calculated or measured) is fitted with
    power law   μ = μ₃₀₀ (T / 300 K)^(−n)        n > 0: "band-like" (μ rises on cooling), typical 0.5–3
    Arrhenius   μ = μ₀ exp(−E_a / k_BT)          E_a > 0: thermally activated (hopping, traps)
The better description (R² of log μ) and the sign give the transport signature. The calculated and measured
exponents and activation energies are compared on the common temperature range: a calculation that predicts
band-like behaviour while the device is activated points to traps or grain boundaries not in the model.

Input tables: first column T (K), second μ (cm² V⁻¹ s⁻¹); JSON from ceds / hopping with rows {"T": …, "mu…": …} are
accepted as well (the first key starting with "mu" is used)."""
import json
import math

import numpy as np

KB_EV = 8.617333262e-5


def read_series(path):
    """(T, μ) arrays from a table or a JSON list of rows."""
    if path.lower().endswith(".json"):
        d = json.load(open(path, encoding="utf-8"))
        rows = d if isinstance(d, list) else d.get("rows") or d.get("results") or d.get("temperatures") or []
        T, mu = [], []
        for r in rows:
            if not isinstance(r, dict) or "T" not in r:
                continue
            k = next((k for k in r if k.lower().startswith("mu") and isinstance(r[k], (int, float))), None)
            if k is not None:
                T.append(float(r["T"]))
                mu.append(float(r[k]))
    else:
        T, mu = [], []
        with open(path, encoding="utf-8-sig") as fh:
            for line in fh:
                if not line.strip() or line.lstrip().startswith("#"):
                    continue
                parts = [p for p in line.replace(";", ",").replace("\t", ",").replace(" ", ",").split(",") if p]
                try:
                    T.append(float(parts[0]))
                    mu.append(float(parts[1]))
                except (ValueError, IndexError):
                    continue
    T, mu = np.array(T), np.array(mu)
    ok = (T > 0) & (mu > 0)
    if ok.sum() < 3:
        raise ValueError(f"{path}: fewer than 3 points with T > 0 and μ > 0")
    o = np.argsort(T[ok])
    return T[ok][o], mu[ok][o]


def _r2(y, f):
    return float(1 - ((y - f) ** 2).sum() / max(((y - y.mean()) ** 2).sum(), 1e-30))


def fit(T, mu, tmin=0.0, tmax=1e9):
    sel = (T >= tmin) & (T <= tmax)
    T, mu = T[sel], mu[sel]
    if len(T) < 3:
        raise ValueError("fewer than 3 points in the temperature window")
    y = np.log(mu)
    p = np.polyfit(np.log(T / 300.0), y, 1)
    q = np.polyfit(1.0 / (KB_EV * T), y, 1)
    r2p = _r2(y, np.polyval(p, np.log(T / 300.0)))
    r2a = _r2(y, np.polyval(q, 1.0 / (KB_EV * T)))
    n = -float(p[0])
    Ea = -float(q[0])
    if r2p >= r2a:
        sig = "band-like" if n > 0.2 else ("activated" if n < -0.2 else "flat")
    else:
        sig = "activated" if Ea > 0.01 else ("band-like" if Ea < -0.01 else "flat")
    return {"n": n, "mu300_power": float(math.exp(p[1])), "R2_power": r2p, "Ea_eV": Ea,
            "mu0_arrhenius": float(math.exp(q[1])), "R2_arrhenius": r2a, "signature": sig,
            "T_range": [float(T.min()), float(T.max())], "n_points": int(len(T)),
            "mu_at_300": float(np.exp(np.interp(300.0, T, y))) if T.min() <= 300 <= T.max() else None}


def compare(calc, exp):
    """Common-range comparison of two fits (dicts from fit plus the raw arrays)."""
    lo = max(calc["T_range"][0], exp["T_range"][0])
    hi = min(calc["T_range"][1], exp["T_range"][1])
    out = {"common_range": [lo, hi] if lo < hi else None, "delta_n": calc["n"] - exp["n"],
           "delta_Ea_meV": 1000 * (calc["Ea_eV"] - exp["Ea_eV"]),
           "same_signature": calc["signature"] == exp["signature"]}
    if calc.get("mu_at_300") and exp.get("mu_at_300"):
        out["ratio_300"] = calc["mu_at_300"] / exp["mu_at_300"]
    return out


def figure(series, path):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    fig, axs = plt.subplots(1, 2, figsize=(10, 4))
    for k, s in enumerate(series):
        c = f"C{k}"
        m = "o" if s["kind"] == "exp" else "s"
        axs[0].loglog(s["T"], s["mu"], m, color=c, label=f"{s['name']}  n = {s['fit']['n']:.2f}")
        tt = np.linspace(min(s["T"]), max(s["T"]), 50)
        axs[0].loglog(tt, s["fit"]["mu300_power"] * (tt / 300) ** (-s["fit"]["n"]), "-", color=c, lw=1)
        axs[1].semilogy(1000 / np.asarray(s["T"]), s["mu"], m, color=c,
                        label=f"{s['name']}  E_a = {1000 * s['fit']['Ea_eV']:.0f} meV")
        axs[1].semilogy(1000 / tt, s["fit"]["mu0_arrhenius"] * np.exp(-s["fit"]["Ea_eV"] / (KB_EV * tt)), "-",
                        color=c, lw=1)
    axs[0].set_xlabel("T (K)")
    axs[1].set_xlabel("1000 / T (K⁻¹)")
    for a in axs:
        a.set_ylabel("μ (cm² V⁻¹ s⁻¹)")
        a.legend(fontsize=8)
    fig.tight_layout()
    fig.savefig(path, dpi=150)
    plt.close(fig)
    return path
