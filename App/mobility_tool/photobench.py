# -*- coding: utf-8 -*-
"""Measured photophysics of MR-TADF and inverted-gap emitters, comparison with computed values and calibration of
k_RISC (v2.12, photo-bench).

The reference set (assets/photobench_ref.csv) lists peak, FWHM, PLQY, ΔE_ST, prompt and delayed lifetimes, k_r,
k_ISC and k_RISC with the article, host, concentration, temperature and a grade (A: all conditions stated in the
primary article; B: a condition implicit or quoted by a later article; C: doubtful, never used). Rows with role core
enter the k_RISC calibration; gap_only and ref_only rows are listed and used for the quantities they have.

Calibration (Δ-learning on log10 k_RISC, the same models, leave-one-out selection and jackknife+ intervals as
ml-calib): the physics baseline is the computed k_RISC of each emitter (calc table from tadf / tadf-ens), or, as a
semi-empirical baseline when no calculations exist yet, the Marcus rate from the measured ΔE_ST with one SOC and λ for
all emitters (--baseline marcus). Descriptors: ΔE_ST, film (1) or solution (0), inverted gap, heavy-atom host. Then
a new emitter (computed k_RISC, or its ΔE_ST for the Marcus baseline) gets a calibrated k_RISC with an interval."""
import csv
import math
import os
import re
import tempfile

import numpy as np

REF = os.path.join(os.path.dirname(__file__), "assets", "photobench_ref.csv")
NUM = ("conc_wt", "T_K", "peak_nm", "fwhm_nm", "fwhm_meV", "plqy", "dEST_eV", "tau_p_ns", "tau_d_us", "k_r", "k_isc",
       "k_risc", "host_heavy")
QUANT = {"k_risc": ("k_RISC", "log"), "k_r": ("k_r", "log"), "k_isc": ("k_ISC", "log"), "tau_d_us": ("τ_d", "log"),
         "peak_nm": ("peak", "eV"), "fwhm_meV": ("FWHM", "ratio"), "dEST_eV": ("ΔE_ST", "diff")}
NO_CALC = "{p}: no rows match reference emitters (name column; same spelling as photo-bench --list)"


def _f(v):
    try:
        x = float(str(v).strip())
        return x if math.isfinite(x) else None
    except (TypeError, ValueError):
        return None


def norm(name):
    return re.sub(r"[\s\-_()]", "", str(name)).lower().replace("ν", "nu").replace("v-dabna", "nudabna")


def load_reference(path=REF, grades="AB", roles=None, cls=None):
    with open(path, encoding="utf-8") as fh:
        rows = list(csv.DictReader(l for l in fh if not l.startswith("#")))
    out = []
    for r in rows:
        if r["grade"] not in grades:
            continue
        if roles and r["role"] not in roles:
            continue
        if cls and r["class"].lower() != cls.lower():
            continue
        for k in NUM:
            r[k] = _f(r.get(k))
        if r["fwhm_meV"] is None and r["fwhm_nm"] and r["peak_nm"]:
            r["fwhm_meV"] = 1239.84 * r["fwhm_nm"] / r["peak_nm"] ** 2 * 1000
        out.append(r)
    return out


def label(r):
    host = r["host"] + (f" {r['conc_wt']:g} wt%" if r["conc_wt"] else "")
    return f"{r['name']} [{host}]" if host.strip() else r["name"]


def counts(rows):
    c = {"rows": len(rows), "molecules": len({norm(r["name"]) for r in rows}),
         "articles": len({r["doi"] for r in rows})}
    for k in ("k_risc", "fwhm_meV", "peak_nm", "dEST_eV", "tau_d_us", "k_r"):
        c[k] = sum(1 for r in rows if r[k] is not None)
    c["grade_A"] = sum(1 for r in rows if r["grade"] == "A")
    c["INVEST"] = sum(1 for r in rows if r["class"] == "INVEST")
    return c


def write_reference(rows, path):
    keys = ["name", "class", "medium", "host", "conc_wt", "T_K", "peak_nm", "fwhm_nm", "fwhm_meV", "plqy", "dEST_eV",
            "tau_p_ns", "tau_d_us", "k_r", "k_isc", "k_risc", "host_heavy", "grade", "role", "source", "doi", "note"]
    with open(path, "w", newline="", encoding="utf-8") as fh:
        w = csv.writer(fh)
        w.writerow(keys)
        for r in rows:
            w.writerow(["" if r.get(k) is None else (f"{r[k]:.4g}" if isinstance(r[k], float) else r[k]) for k in keys])


# --------------------------------------------------------------------------------------------- calc
CALC_ALIASES = {"k_risc": ("k_risc", "k_risc_calc", "krisc"), "k_r": ("k_r", "k_r_s1", "kr"),
                "k_isc": ("k_isc", "kisc"), "tau_d_us": ("tau_d_us",), "peak_nm": ("peak_nm", "peak"),
                "fwhm_meV": ("fwhm_mev",), "fwhm_nm": ("fwhm_nm",), "dEST_eV": ("dest_ev", "dest", "de_st")}


def read_calc(path):
    """name → {quantity: value} (host optional: name,host,…)."""
    with open(path, encoding="utf-8-sig") as fh:
        rows = list(csv.DictReader(l for l in fh if l.strip() and not l.startswith("#")))
    out = []
    for r in rows:
        low = {k.strip().lower(): v for k, v in r.items() if k}
        d = {"name": low.get("name") or low.get("molecule"), "host": (low.get("host") or "").strip()}
        for q, al in CALC_ALIASES.items():
            for a in al:
                if _f(low.get(a)) is not None:
                    d[q] = _f(low[a])
                    break
        if "tau_d_us" not in d and _f(low.get("tau_d_s")) is not None:
            d["tau_d_us"] = _f(low["tau_d_s"]) * 1e6
        if "fwhm_meV" not in d and d.get("fwhm_nm") and d.get("peak_nm"):
            d["fwhm_meV"] = 1239.84 * d["fwhm_nm"] / d["peak_nm"] ** 2 * 1000
        out.append(d)
    return out


def match(ref, calc):
    """Pairs (reference row, calc row): same molecule; with a host in the calc row, the same host."""
    pairs = []
    for c in calc:
        cands = [r for r in ref if norm(r["name"]) == norm(c["name"])]
        if c.get("host"):
            cands = [r for r in cands if norm(r["host"]) == norm(c["host"])] or cands
        pairs += [(r, c) for r in cands]
    return pairs


def compare(pairs):
    """Error statistics per quantity: log10 ratio (rates, lifetimes), eV (peak), ratio (FWHM), eV (ΔE_ST)."""
    out = {}
    for q, (lab, kind) in QUANT.items():
        d, names = [], []
        for r, c in pairs:
            e, v = r.get(q), c.get(q)
            if e is None or v is None:
                continue
            if kind == "log":
                if e <= 0 or v <= 0:
                    continue
                d.append(math.log10(v / e))
            elif kind == "eV":
                d.append(1239.84 / v - 1239.84 / e)
            elif kind == "ratio":
                d.append(math.log10(v / e))
            else:
                d.append(v - e)
            names.append(label(r))
        if d:
            a = np.array(d)
            out[q] = {"label": lab, "kind": kind, "n": len(a), "mean": float(a.mean()), "mae": float(np.abs(a).mean()),
                      "rmse": float(np.sqrt(np.mean(a ** 2))), "rows": list(zip(names, d))}
            if kind in ("log", "ratio"):
                out[q]["within3"] = float(np.mean(np.abs(a) <= math.log10(3)))
    return out


_GROUP = {"peak_nm": "pl", "dEST_eV": "phos", "fwhm_meV": "pl_width", "k_risc": "rates", "k_r": "rates",
          "k_isc": "rates", "tau_d_us": "decay"}


def metrics(pairs):
    """Rows group / quantity / calc / exp / calc_minus_exp / unit (eV for peak and ΔE_ST, factor × for rates and
    lifetimes) for the calibration centre."""
    out = []
    for r, c in pairs:
        for q, (lab, kind) in QUANT.items():
            e, v = r.get(q), c.get(q)
            if e is None or v is None or (kind in ("log", "ratio") and (e <= 0 or v <= 0)):
                continue
            row = {"name": label(r), "group": _GROUP[q], "quantity": q, "calc": v, "exp": e}
            if kind == "eV":
                row.update(calc_minus_exp=1239.84 / v - 1239.84 / e, unit="eV")
            elif kind == "diff":
                row.update(calc_minus_exp=v - e, unit="eV")
            else:
                lr = math.log10(v / e)
                row.update(calc_minus_exp=None, log10_ratio=lr, factor=10 ** abs(lr), unit="×")
            out.append(row)
    return out


# --------------------------------------------------------------------------------------------- calibration
def marcus_krisc(dest, soc=0.5, lam=0.15, T=300.0):
    from .tadfens import rates_marcus
    return float(rates_marcus(np.array([dest]), np.array([soc]), lam, T)[1][0])


def features(r):
    return {"dEST_eV": r.get("dEST_eV"), "film": 1.0 if r.get("medium") == "film" else 0.0,
            "inverted": 1.0 if (r.get("dEST_eV") is not None and r["dEST_eV"] < 0) else 0.0,
            "host_heavy": r.get("host_heavy") or 0.0}


def build_table(ref, baseline="marcus", calc=None, new=None, soc=0.5, lam=0.15, T=300.0, feats=None):
    """Rows for ml-calib: name, mu_exp (= measured k_RISC), mu_calc (= baseline), descriptors. new: rows to predict
    ({name, k_risc (computed) or dEST_eV, medium, host_heavy})."""
    feats = feats or ["dEST_eV", "film", "host_heavy"]
    rows = []
    cmap = {}
    for c in calc or []:
        cmap.setdefault(norm(c["name"]), []).append(c)
    for r in ref:
        if r["role"] != "core" or r["k_risc"] is None:
            continue
        if baseline == "calc":
            cs = cmap.get(norm(r["name"]), [])
            cs = [c for c in cs if not c.get("host") or norm(c["host"]) == norm(r["host"])] or cs
            if not cs or not cs[0].get("k_risc"):
                continue
            base = cs[0]["k_risc"]
        else:
            if r["dEST_eV"] is None:
                continue
            base = marcus_krisc(r["dEST_eV"], soc, lam, r["T_K"] or T)
        f = features(r)
        rows.append({"name": label(r), "mu_exp": r["k_risc"], "mu_calc": base, **{k: f[k] for k in feats}})
    for n in new or []:
        if baseline == "calc":
            base = n.get("k_risc")
        else:
            base = marcus_krisc(n["dEST_eV"], soc, lam, T) if n.get("dEST_eV") is not None else None
        if not base:
            continue
        f = features({"dEST_eV": n.get("dEST_eV"), "medium": n.get("medium", "film"),
                      "host_heavy": n.get("host_heavy", 0.0)})
        rows.append({"name": n["name"], "mu_exp": "", "mu_calc": base, **{k: f[k] for k in feats}})
    return rows, feats


def calibrate(rows, feats, models=None, coverage=0.8, log=print):
    from . import mlcalib as M
    fd, p = tempfile.mkstemp(suffix=".csv")
    os.close(fd)
    with open(p, "w", newline="", encoding="utf-8") as fh:
        w = csv.DictWriter(fh, fieldnames=["name", "mu_exp", "mu_calc"] + feats)
        w.writeheader()
        for r in rows:
            w.writerow({k: ("" if r.get(k) is None else r[k]) for k in ["name", "mu_exp", "mu_calc"] + feats})
    try:
        rep = M.run(p, features=feats, baseline="calc", models=models, coverage=coverage, log=log)
    finally:
        os.remove(p)
    rep["table"] = "photo-bench"
    return rep


def read_new(path):
    with open(path, encoding="utf-8-sig") as fh:
        rows = list(csv.DictReader(l for l in fh if l.strip() and not l.startswith("#")))
    out = []
    for r in rows:
        low = {k.strip().lower(): v for k, v in r.items() if k}
        out.append({"name": low.get("name") or low.get("molecule"),
                    "k_risc": _f(low.get("k_risc") or low.get("k_risc_calc")),
                    "dEST_eV": _f(low.get("dest_ev") or low.get("dest")),
                    "medium": (low.get("medium") or "film").strip(), "host_heavy": _f(low.get("host_heavy")) or 0.0})
    return out


def plot(rep, path, quantity="k_RISC / s⁻¹"):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    fig, ax = plt.subplots(figsize=(5, 5))
    e = np.array([r["mu_exp"] for r in rep["train"]])
    b = np.array([r["mu_phys"] for r in rep["train"]])
    m = np.array([r["mu_loo"] for r in rep["train"]])
    ax.loglog(e, b, "o", mfc="none", label="physics baseline")
    ax.loglog(e, m, "s", ms=4, label=f"calibrated ({rep['selected']}, LOO)")
    lo, hi = min(e.min(), b.min(), m.min()) / 3, max(e.max(), b.max(), m.max()) * 3
    xx = np.array([lo, hi])
    ax.plot(xx, xx, "k-", lw=0.8)
    ax.fill_between(xx, xx / 3, xx * 3, color="0.9")
    for p in rep.get("predictions", []):
        ax.errorbar([p["mu_pred"]], [p["mu_pred"]], yerr=[[p["mu_pred"] - (p["lo"] or p["mu_pred"])],
                                                          [(p["hi"] or p["mu_pred"]) - p["mu_pred"]]], fmt="*",
                    color="C3")
    ax.set_xlabel("measured " + quantity)
    ax.set_ylabel("computed " + quantity)
    ax.legend(fontsize=8)
    fig.tight_layout()
    fig.savefig(path, dpi=150)
    plt.close(fig)
