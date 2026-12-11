"""Glass transition temperature from a density–temperature curve recorded on cooling (tg-fit) and the linear
calibration of computed Tg on measured ones (tg-calib).

Three fits of the same ρ(T) data:

    two-line   continuous two-line least squares, break point scanned in 1 K steps (the fit of bulk-run;
               bulk.fit_tg)
    R²–T       Lin, Paterson, May & Andrienko, npj Comput. Mater. 7, 179 (2021): linear regressions over every
               window [T, T + a]; R² against the window centre shows a valley (the transition region) between two
               hills; the windows at the two hill tops (largest R² on either side of the valley) give the glass and
               melt lines, Tg is their intersection. The window a (default 200 K, the value of the paper) is a
               parameter of the method; scanning it shows how much Tg depends on it.
    hyperbola  Patrone et al., Polymer 87, 246 (2016): ρ(T) = ρ0 − a (T − T0) − b h(T − T0),
               h(x) = x/2 + sqrt(x²/4 + e^c); the asymptotes for T → ±∞ are the glass and melt lines and
               cross at T0 = Tg. Uses the whole curve, no fitting range to choose.

Uncertainty: bootstrap of the residuals of the best fit of each method (the curve is re-sampled around the fit and
fitted again), giving a standard deviation of Tg per method.

MD cooling rates (10¹⁰–10¹² K/s) are 10⁹–10¹¹ times faster than DSC, so computed Tg are systematically too high
(Lin 2021: MAE 20 °C only after the force field was improved; Mondal et al., Chem. Phys. Rev. 2, 031304 (2021):
R² = 0.53 with OPLS/CHELPG). tg-calib fits Tg_exp = a + b·Tg_sim on reference compounds and gives the
leave-one-out error of the prediction for a new compound."""
import csv
import json
import os

import numpy as np


# ------------------------------------------------------------------------------------------------ input
RAW_XVG = "anneal_rho_T.xvg"     # written by bulk-run next to bulk.json (Temperature, Density of the cooling run)
RAW_BIN_K = 5.0


def read_rho_T(path, bin_K=0.0):
    """ρ(T) from bulk.json (the unbinned anneal_rho_T.xvg next to it in 5 K bins when present, else the 25 K table
    rho_T_cooling), a GROMACS xvg (gmx energy with Temperature and Density) or a table
    (two columns T / K, ρ in any unit; header and comments allowed). Returns (T, ρ) sorted by T; with bin_K > 0 the
    points are averaged in bins of that width."""
    ext = os.path.splitext(path)[1].lower()
    if ext == ".json":
        raw = os.path.join(os.path.dirname(os.path.abspath(path)), RAW_XVG)
        if os.path.exists(raw):                 # bulk-run keeps the unbinned cooling curve: 5 K bins by default
            T, r = _read_columns(raw)
            if not bin_K:
                bin_K = RAW_BIN_K
        else:
            d = json.load(open(path, encoding="utf-8"))
            tab = d.get("rho_T_cooling") or d.get("rho_T")
            if not tab:
                raise ValueError(f"{path}: no rho_T_cooling table (run bulk-run first)")
            a = np.asarray(tab, float)
            T, r = a[:, 0], a[:, 1]
    else:
        T, r = _read_columns(path)
    o = np.argsort(T)
    T, r = T[o], r[o]
    if bin_K and bin_K > 0:
        edges = np.arange(np.floor(T.min()), T.max() + bin_K, bin_K)
        Tb, rb = [], []
        for lo, hi in zip(edges[:-1], edges[1:]):
            s = (T >= lo) & (T < hi)
            if s.any():
                Tb.append(T[s].mean())
                rb.append(r[s].mean())
        T, r = np.array(Tb), np.array(rb)
    if len(T) < 8:
        raise ValueError(f"{path}: only {len(T)} points in ρ(T); at least 8 are needed")
    return T, r


def _read_columns(path):
    legends, rows = [], []
    for ln in open(path, encoding="utf-8", errors="ignore"):
        s = ln.strip()
        if not s:
            continue
        if s.startswith("@"):
            if " legend " in s and s.split()[1].startswith("s"):
                legends.append(s.split('"')[1].lower() if '"' in s else "")
            continue
        if s[0] in "#;":
            continue
        try:
            rows.append([float(x) for x in s.replace(",", " ").split()])
        except ValueError:
            continue
    if not rows:
        raise ValueError(f"{path}: no numeric data")
    n = min(len(x) for x in rows)
    a = np.array([x[:n] for x in rows])
    if legends and n >= 3:                              # xvg: time + legend columns
        low = [x.lower() for x in legends]
        it = next((k for k, x in enumerate(low) if x.startswith("temp")), None)
        ir = next((k for k, x in enumerate(low) if x.startswith("dens")), None)
        if it is not None and ir is not None:
            return a[:, 1 + it], a[:, 1 + ir]
    if n < 2:
        raise ValueError(f"{path}: need two columns T, ρ")
    return a[:, 0], a[:, 1]


# ------------------------------------------------------------------------------------------------ fits
def _line(T, r):
    A = np.c_[np.ones_like(T), T]
    c, *_ = np.linalg.lstsq(A, r, rcond=None)
    res = r - A @ c
    ss_tot = float(((r - r.mean()) ** 2).sum())
    r2 = 1.0 - float((res ** 2).sum()) / ss_tot if ss_tot > 0 else 1.0
    return c, r2


def _cross(c1, c2):
    if abs(c1[1] - c2[1]) < 1e-15:
        return None
    return float((c2[0] - c1[0]) / (c1[1] - c2[1]))


def fit_two_line(T, r):
    from .bulk import fit_tg
    out = fit_tg(np.c_[T, r])
    if out is None:
        return None
    return {"Tg_K": out["Tg_K"], "slope_glass": out["slope_glass"], "slope_melt": out["slope_melt"],
            "rms": out["rms_g_cm3"]}


def r2_profile(T, r, window):
    """R² of the linear fit over [T_i, T_i + window] for every data point T_i that leaves a full window.
    Returns arrays (window centre, R², start index, end index)."""
    cen, r2, i0, i1 = [], [], [], []
    for i in range(len(T)):
        j = np.searchsorted(T, T[i] + window, side="right")
        if T[j - 1] - T[i] < 0.95 * window or j - i < 3:
            continue
        _, q = _line(T[i:j], r[i:j])
        cen.append(0.5 * (T[i] + T[j - 1]))
        r2.append(q)
        i0.append(i)
        i1.append(j)
    return np.array(cen), np.array(r2), np.array(i0, int), np.array(i1, int)


def fit_r2(T, r, window=200.0):
    """R²–T hill-top fit (Lin 2021). Returns dict with Tg, the two windows and slopes, or None when the data do
    not show a valley with a hill on both sides."""
    cen, r2, i0, i1 = r2_profile(T, r, window)
    if len(cen) < 5:
        return None
    # the valley: lowest R² away from the ends; hills: highest R² on each side of it
    inner = slice(1, len(cen) - 1)
    kv = 1 + int(np.argmin(r2[inner]))
    left = np.arange(0, kv)
    right = np.arange(kv + 1, len(cen))
    if not len(left) or not len(right):
        return None
    kl = int(left[np.argmax(r2[left])])
    kr = int(right[np.argmax(r2[right])])
    cg, _ = _line(T[i0[kl]:i1[kl]], r[i0[kl]:i1[kl]])
    cm, _ = _line(T[i0[kr]:i1[kr]], r[i0[kr]:i1[kr]])
    tg = _cross(cg, cm)
    if tg is None:
        return None
    return {"Tg_K": tg, "window_K": float(window), "glass_range_K": [float(T[i0[kl]]), float(T[i1[kl] - 1])],
            "melt_range_K": [float(T[i0[kr]]), float(T[i1[kr] - 1])], "valley_K": float(cen[kv]),
            "R2_glass": float(r2[kl]), "R2_melt": float(r2[kr]), "R2_valley": float(r2[kv]),
            "slope_glass": float(cg[1]), "slope_melt": float(cm[1]), "c_glass": cg.tolist(), "c_melt": cm.tolist(),
            "profile": {"centre_K": cen.tolist(), "R2": r2.tolist()}}


def _hyp(T, rho0, a, b, T0, c):
    x = T - T0
    return rho0 - a * x - b * (0.5 * x + np.sqrt(0.25 * x * x + np.exp(c)))


def fit_hyperbola(T, r, p0=None, why=None):
    """Patrone hyperbola. Returns dict with Tg = T0, slopes of the asymptotes and the width parameter, or None
    (why: optional dict that receives the reason)."""
    from scipy.optimize import curve_fit
    if p0 is None:
        two = fit_two_line(T, r)
        tg0 = two["Tg_K"] if two else float(np.median(T))
        sg = -(two["slope_glass"] if two else np.polyfit(T, r, 1)[0])
        sm = -(two["slope_melt"] if two else np.polyfit(T, r, 1)[0])
        rho0 = float(np.interp(tg0, T, r))
        p0 = [rho0, sg, max(sm - sg, 1e-6), tg0, np.log(max((0.05 * (T.max() - T.min())) ** 2, 1.0))]
    span = float(T.max() - T.min())
    lo = [-np.inf, -np.inf, 0.0, float(T.min()), -10.0]
    hi = [np.inf, np.inf, np.inf, float(T.max()), float(np.log(max(span * span, 1.0)))]
    p0 = [min(max(x, l_ + 1e-9), h_ - 1e-9) if np.isfinite(l_) or np.isfinite(h_) else x
          for x, l_, h_ in zip(p0, lo, hi)]
    try:                       # bounded: T0 inside the data, melt steeper than glass, width below the range
        p, cov = curve_fit(_hyp, T, r, p0=p0, bounds=(lo, hi), maxfev=20000)
    except Exception as e:  # noqa: BLE001
        if why is not None:
            why["reason"] = f"fit did not converge ({e})"
        return None
    rho0, a, b, T0, c = (float(x) for x in p)
    edge = 0.02 * span                         # T0 pinned at a bound: no transition inside the data
    if not (T.min() + edge < T0 < T.max() - edge):
        if why is not None:
            why["reason"] = (f"T0 at the {'upper' if T0 > 0.5 * (T.min() + T.max()) else 'lower'} end of the data "
                             f"({T0:.0f} K, width {np.exp(0.5 * c):.0f} K): the "
                             f"{'melt' if T0 > 0.5 * (T.min() + T.max()) else 'glass'} branch is still curved, so "
                             "its asymptote is not reached; extend the temperature range (bulk-setup --T-melt) or "
                             "use the two-line / R²–T result")
        return None
    res = r - _hyp(T, *p)
    return {"Tg_K": T0, "slope_glass": -a, "slope_melt": -(a + b), "width_K": float(np.exp(0.5 * c)),
            "params": [rho0, a, b, T0, c], "rms": float(np.sqrt((res ** 2).mean()))}


def _model(method, T, fit):
    if method == "hyperbola":
        return _hyp(T, *fit["params"])
    if method == "r2":
        cg, cm = np.array(fit["c_glass"]), np.array(fit["c_melt"])
        return np.where(T < fit["Tg_K"], cg[0] + cg[1] * T, cm[0] + cm[1] * T)
    tg, sg, sm = fit["Tg_K"], fit["slope_glass"], fit["slope_melt"]
    return np.where(T < tg, sg * (T - tg), sm * (T - tg))     # shape only (offset fitted below)


def _fit(method, T, r, window):
    if method == "two-line":
        return fit_two_line(T, r)
    if method == "r2":
        return fit_r2(T, r, window)
    return fit_hyperbola(T, r)


def bootstrap(method, T, r, fit, window=200.0, n=200, seed=1):
    """Standard deviation of Tg from residual bootstrap around the fitted curve."""
    if fit is None or n <= 0:
        return None
    m = _model(method, T, fit)
    if method == "two-line":
        m = m + (r - m).mean()
    res = r - m
    rng = np.random.default_rng(seed)
    vals = []
    for _ in range(n):
        rb = m + rng.choice(res, size=len(res), replace=True)
        f = _fit(method, T, rb, window)
        if f is not None:
            vals.append(f["Tg_K"])
    if len(vals) < max(10, n // 4):
        return None
    return float(np.std(vals, ddof=1))


R2_SPAN_PER_WINDOW = 2.5      # a window larger than (T range)/2.5 leaves too few windows for a valley and two hills


def analyse(T, r, windows=(200.0,), n_boot=200, seed=1):
    """All three methods; the R²–T method for each window. A window that leaves too few windows in the temperature
    range (no fit) is reduced to range/2.5 (rounded to 5 K) and the reduction recorded. Returns dict."""
    out = {"n_points": int(len(T)), "T_range_K": [float(T.min()), float(T.max())], "methods": {}}
    two = fit_two_line(T, r)
    if two:
        two["Tg_sd_K"] = bootstrap("two-line", T, r, two, n=n_boot, seed=seed)
    out["methods"]["two-line"] = two
    scan = []
    span = float(T.max() - T.min())
    for w in windows:
        f = fit_r2(T, r, w)
        w_used = w
        if f is None and w > span / R2_SPAN_PER_WINDOW:   # too few windows in a short range (bulk-run: 300–600 K)
            dT = float(np.median(np.diff(T))) if len(T) > 1 else 5.0
            w_used = max(np.floor(span / R2_SPAN_PER_WINDOW / dT), 3.0) * dT   # a whole number of point spacings
            f = fit_r2(T, r, w_used)
            if f:
                f["window_requested_K"] = float(w)
        if f:
            f["Tg_sd_K"] = bootstrap("r2", T, r, f, w_used, n=n_boot, seed=seed)
        scan.append({"window_K": float(w_used), "fit": f})
    out["r2_scan"] = scan
    main = next((s["fit"] for s in scan if s["fit"]), None)
    out["methods"]["r2"] = main
    why = {}
    hyp = fit_hyperbola(T, r, why=why)
    if why:
        out["notes"] = {"hyperbola": why["reason"]}
    if hyp:
        hyp["Tg_sd_K"] = bootstrap("hyperbola", T, r, hyp, n=n_boot, seed=seed)
    out["methods"]["hyperbola"] = hyp
    return out


def figure(T, r, res, out):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    fig, axs = plt.subplots(1, 2, figsize=(8.4, 3.4))
    ax = axs[0]
    ax.plot(T, r, "o", ms=3, color="0.35", label="MD")
    TT = np.linspace(T.min(), T.max(), 400)
    col = {"two-line": "#3C5DA8", "r2": "#C8423B", "hyperbola": "#4E9F6E"}
    for k, f in res["methods"].items():
        if not f:
            continue
        if k == "hyperbola":
            ax.plot(TT, _hyp(TT, *f["params"]), color=col[k], lw=1.2, label=f"hyperbola {f['Tg_K']:.0f} K")
        elif k == "r2":
            cg, cm = np.array(f["c_glass"]), np.array(f["c_melt"])
            ax.plot(TT, cg[0] + cg[1] * TT, "--", color=col[k], lw=1)
            ax.plot(TT, cm[0] + cm[1] * TT, "--", color=col[k], lw=1, label=f"R²–T {f['Tg_K']:.0f} K")
        ax.axvline(f["Tg_K"], color=col[k], ls=":", lw=0.8)
        if k == "two-line":
            ax.plot([], [], ":", color=col[k], label=f"two-line {f['Tg_K']:.0f} K")
    lo, hi = r.min(), r.max()
    ax.set_ylim(lo - 0.05 * (hi - lo), hi + 0.05 * (hi - lo))
    ax.set_xlabel("T / K")
    ax.set_ylabel("ρ")
    if ax.get_legend_handles_labels()[0]:
        ax.legend(frameon=False, fontsize=7)
    ax = axs[1]
    for s in res["r2_scan"]:
        if s["fit"]:
            p = s["fit"]["profile"]
            ax.plot(p["centre_K"], p["R2"], "-", lw=1, label=f"a = {s['window_K']:.0f} K")
    ax.set_xlabel("window centre / K")
    ax.set_ylabel("R²")
    if ax.get_legend_handles_labels()[0]:
        ax.legend(frameon=False, fontsize=7)
    for a in axs:
        for sp in ("top", "right"):
            a.spines[sp].set_visible(False)
    fig.tight_layout()
    fig.savefig(out, dpi=300, facecolor="white")
    plt.close(fig)
    return out


# ------------------------------------------------------------------------------------------------ calibration
def read_pairs(items=(), table=""):
    """Pairs (name, Tg_sim, Tg_exp) in K: items 'name=sim:exp' or 'sim=exp' (°C allowed with suffix C, e.g.
    '140C=66C'), a tg-fit JSON as 'file.json=exp', or a csv with columns name, Tg_sim, Tg_exp (K, or *_C in °C)."""
    out = []

    def val(s):
        s = s.strip()
        if s.upper().endswith("C"):
            return float(s[:-1]) + 273.15
        if s.upper().endswith("K"):
            s = s[:-1]
        return float(s)

    for it in items:
        if "=" not in it:
            raise ValueError(f"{it}: expected sim=exp, name=sim:exp or file.json=exp")
        left, right = it.rsplit("=", 1)
        name = left
        if left.lower().endswith(".json"):
            d = json.load(open(left, encoding="utf-8"))
            m = d.get("methods", {})
            f = m.get(d.get("preferred", "r2")) or m.get("r2") or m.get("two-line") or m.get("hyperbola")
            if not f:
                raise ValueError(f"{left}: no Tg in this file")
            sim = float(f["Tg_K"])
            name = os.path.splitext(os.path.basename(left))[0]
        elif ":" in right:
            sim_s, right = right.split(":", 1)
            sim = val(sim_s)
        else:
            sim = val(left)
            name = f"#{len(out) + 1}"
        out.append((name, sim, val(right)))
    if table:
        with open(table, encoding="utf-8-sig") as fh:
            for row in csv.DictReader(fh):
                low = {k.strip().lower(): v for k, v in row.items() if k}
                nm = low.get("name") or low.get("system") or f"#{len(out) + 1}"
                if low.get("tg_sim_c") not in (None, ""):
                    sim = float(low["tg_sim_c"]) + 273.15
                else:
                    sim = float(low["tg_sim"])
                if low.get("tg_exp_c") not in (None, ""):
                    exp = float(low["tg_exp_c"]) + 273.15
                elif low.get("tg_exp") not in (None, ""):
                    exp = float(low["tg_exp"])
                else:
                    continue
                out.append((nm, sim, exp))
    return out


def _spearman(x, y):
    from scipy.stats import spearmanr
    if len(x) < 3:
        return None
    return float(spearmanr(x, y).correlation)


def calibrate(pairs):
    """Tg_exp = a + b Tg_sim (least squares; b = 1 shift only with two points). Returns the coefficients, the
    MAE before and after, leave-one-out errors and Spearman ρ."""
    if len(pairs) < 2:
        raise ValueError("at least two reference compounds are needed")
    names = [p[0] for p in pairs]
    x = np.array([p[1] for p in pairs], float)
    y = np.array([p[2] for p in pairs], float)

    def fit(xx, yy):
        if len(xx) < 3:
            return float((yy - xx).mean()), 1.0
        b, a = np.polyfit(xx, yy, 1)
        return float(a), float(b)

    a, b = fit(x, y)
    loo = []
    for k in range(len(x)):
        m = np.arange(len(x)) != k
        aa, bb = fit(x[m], y[m])
        loo.append(float(aa + bb * x[k] - y[k]))
    pred = a + b * x
    ss = float(((y - y.mean()) ** 2).sum())
    return {"a": a, "b": b, "n": len(x), "MAE_raw_K": float(np.abs(x - y).mean()),
            "mean_offset_K": float((x - y).mean()), "MAE_fit_K": float(np.abs(pred - y).mean()),
            "LOO_MAE_K": float(np.abs(loo).mean()), "R2": (1 - float(((pred - y) ** 2).sum()) / ss) if ss > 0 else None,
            "spearman": _spearman(x, y),
            "rows": [{"name": n, "Tg_sim_K": float(xi), "Tg_exp_K": float(yi), "Tg_cal_K": float(a + b * xi),
                      "LOO_error_K": e} for n, xi, yi, e in zip(names, x, y, loo)]}


def calib_figure(cal, out):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    x = [r["Tg_sim_K"] for r in cal["rows"]]
    y = [r["Tg_exp_K"] for r in cal["rows"]]
    fig, ax = plt.subplots(figsize=(3.8, 3.5))
    ax.plot(x, y, "o", color="#3C5DA8")
    for r in cal["rows"]:
        ax.annotate(r["name"], (r["Tg_sim_K"], r["Tg_exp_K"]), fontsize=6, xytext=(2, 2), textcoords="offset points")
    lo, hi = min(x + y) - 10, max(x + y) + 10
    xx = np.linspace(lo, hi, 2)
    ax.plot(xx, xx, ":", color="0.5", lw=0.8)
    ax.plot(xx, cal["a"] + cal["b"] * xx, "-", color="#C8423B", lw=1)
    ax.set_xlabel("Tg (MD) / K")
    ax.set_ylabel("Tg (DSC) / K")
    for sp in ("top", "right"):
        ax.spines[sp].set_visible(False)
    fig.tight_layout()
    fig.savefig(out, dpi=300, facecolor="white")
    plt.close(fig)
    return out
