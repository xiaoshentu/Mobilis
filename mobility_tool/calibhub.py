# -*- coding: utf-8 -*-
"""Calibration centre (v2.12): one map of every predicted property of Mobilis against measurement.

For each property the map gives the commands that predict it, the commands that compare or calibrate it, the
measured values already built into Mobilis (counted from the reference tables of crystal-bench, bench-ref and
bench-gen), the error metric with its target, and the data still missing. A folder scan recognises the JSON outputs
of the calibration and comparison commands (crystal-bench, ml-calib, theta-calib, tg-calib, bench-ref, bench-run,
risc-rank, exp-compare) by their keys and fills in the status of every property: calibrated (error within the
target), calibrated above target, compared only, ready (built-in references, no run yet) or measured data needed."""
import csv
import json
import math
import os
from pathlib import Path

# ---------------------------------------------------------------------------------------------- property map
# metric kinds: factor (10^MAE of log10), abs (same unit as the quantity), rho (Spearman, larger is better)
PROPS = [
    dict(key="mu_crystal", area="transport", name="single-crystal mobility",
         predict=["crystal-bench", "tlt", "hopping", "kmc", "ceds", "optoel"], calibrate=["crystal-bench", "ml-calib"],
         metric="factor", unit="×", target=2.0, min_n=10,
         next="crystal-bench CIF_FOLDER --lambda-dir LAMBDA_FOLDER (ml-calib follows automatically)",
         need="CIF files of the 13 calibration crystals (CCDC) and λ of each molecule"),
    dict(key="mu_film", area="transport", name="amorphous-film mobility",
         predict=["film-kmc", "film-network", "film-kmc-mc", "film-units"], calibrate=["bench-ref", "mu-t", "ml-calib"],
         metric="factor", unit="×", target=3.0, min_n=6,
         next="bench-ref --dataset exp4 --results MY_RESULTS.csv (columns log10_mu_h, log10_mu_e), then ml-calib",
         need="computed film mobilities of at least 6 materials with measured TOF / SCLC values"),
    dict(key="sigma", area="transport", name="energetic disorder σ",
         predict=["site-disorder", "site-conf", "film-sites"], calibrate=["bench-ref", "tsl"],
         metric="abs", unit="eV", target=0.015, min_n=5,
         next="bench-ref --dataset mondal2021 --results MY_RESULTS.csv (column sigma_h)",
         need="σ from μ(T) or TSL of the same films; electron σ is hardly measured"),
    dict(key="ie_solid", area="transport", name="solid-state ionization energy",
         predict=["polar", "site-disorder", "film-sites"], calibrate=["bench-ref"],
         metric="abs", unit="eV", target=0.15, min_n=5,
         next="bench-ref --dataset mondal2021 --results MY_RESULTS.csv (column IE_solid)",
         need="UPS / PESA of the same films"),
    dict(key="ea_solid", area="transport", name="solid-state electron affinity",
         predict=["polar", "site-disorder", "film-sites"], calibrate=["bench-ref"],
         metric="abs", unit="eV", target=0.2, min_n=5, next="",
         need="LEIPS / IPES electron affinities (none built in: CV reduction potentials are only a proxy)"),
    dict(key="tg", area="film", name="glass transition temperature Tg",
         predict=["tg-fit", "dep-scan"], calibrate=["tg-calib", "bench-ref"],
         metric="abs", unit="K", target=15.0, min_n=5,
         next="tg-calib with the tg-fit results of 5 or more materials with DSC Tg",
         need="Tg of the same force field for at least 5 materials"),
    dict(key="orientation", area="film", name="molecular orientation (S, Θ)",
         predict=["order", "theta", "dep-scan"], calibrate=["theta-calib", "order-model"],
         metric="abs", unit="Θ", target=0.05, min_n=4,
         next="theta-calib --ref MOL_theta.json=MEASURED ... (4 or more emitters with angle-resolved PL)",
         need="angle-resolved PL Θ or VASE S of 4 or more emitters deposited on the same substrate temperature"),
    dict(key="dn", area="film", name="birefringence Δn and n, k",
         predict=["refractive"], calibrate=["bench-ref", "exp-compare"],
         metric="abs", unit="", target=0.03, min_n=5,
         next="bench-ref --dataset scherer2024 --results MY_RESULTS.csv (column dn); exp-compare --nk for spectra",
         need="VASE n_o, n_e of the films"),
    dict(key="gsp", area="film", name="spontaneous orientation polarization (GSP)",
         predict=["gsp"], calibrate=["bench-ref"], metric="abs", unit="mV/nm", target=20.0, min_n=3,
         next="bench-ref --dataset exp4 --results MY_RESULTS.csv (column gsp)",
         need="Kelvin-probe slopes of 3 or more polar materials"),
    dict(key="levels", area="optics", name="excited-state levels S1, T1, ΔE_ST",
         predict=["excited-read", "dh-energies", "hl-energies", "film-sites"], calibrate=["bench-ref", "exp-compare"],
         metric="abs", unit="eV", target=0.1, min_n=5,
         next="bench-ref --dataset exp4 --results MY_RESULTS.csv (columns T1, dEST)",
         need="77 K phosphorescence 0–0 (T1) and fluorescence onset (S1) of the same films"),
    dict(key="rates", area="optics", name="photophysical rates k_r, k_ISC, k_RISC, k_IC",
         predict=["tadf", "tvcf", "emitter-report", "tadf-ens"], calibrate=["bench-run", "risc-rank", "photo-bench"],
         metric="factor", unit="×", target=3.0, min_n=6,
         next="bench-gen BENCH_FOLDER, run the jobs, then bench-run BENCH_FOLDER --out bench",
         need="the jobs of the built-in rate benchmark; own TRPL(T) and PLQY of the films"),
    dict(key="spectra", area="optics", name="absorption / PL peaks and widths",
         predict=["spectrum", "aggregate", "solvato"], calibrate=["exp-compare"],
         metric="abs", unit="eV", target=0.1, min_n=4,
         next="exp-compare --pl MEASURED_PL.csv --calc SPECTRUM.csv --out cmp",
         need="measured absorption and PL spectra of the films (own measurement plan)"),
    dict(key="plqy", area="optics", name="PLQY and lifetimes",
         predict=["tadf", "emitter-report", "hyperfluor"], calibrate=["exp-compare"],
         metric="factor", unit="×", target=2.0, min_n=4,
         next="exp-compare --decay TRPL.csv --calc-rates TADF.json --out cmp",
         need="PLQY and TRPL of the films"),
    dict(key="device", area="device", name="outcoupling, EQE and roll-off",
         predict=["outcouple", "rolloff", "eqe-series", "device-diagram"], calibrate=["eqe-series"],
         metric="abs", unit="%", target=3.0, min_n=3, next="eqe-series OUTCOUPLE_JSON_FILES --exp EQE.csv",
         need="device stacks with measured EQE (left for after the film calibration)"),
]
PROP = {p["key"]: p for p in PROPS}
AREAS = {"transport": "charge transport", "film": "film structure", "optics": "photophysics", "device": "device"}
ORDER = ("calibrated", "above_target", "compared", "ready", "needs_data")
STATUS = {"calibrated": "calibrated", "above_target": "calibrated, above target or too few data",
          "compared": "compared with experiment, not calibrated", "ready": "reference data built in, not run yet",
          "needs_data": "measured data needed"}


def _uniq(names):
    from .benchref import norm
    return {norm(n) for n in names if n}


def builtin_references():
    """Measured values built into Mobilis per property: {key: {"n": molecules, "sets": [(set, n)]}}."""
    from . import bench, benchref as BR, crystalbench as CB
    out = {k: {"names": set(), "sets": []} for k in PROP}

    def add(key, label, names):
        u = _uniq(names)
        if u:
            out[key]["names"] |= u
            out[key]["sets"].append((label, len(u)))

    core = [r["name"] + ":" + r["carrier"] for r in CB.REFERENCE if r.get("role", "core") == "core"]
    cross = [r["name"] + ":" + r["carrier"] for r in CB.REFERENCE if r.get("role") == "crosscheck"]
    add("mu_crystal", "crystal-bench core", core)
    add("mu_crystal", "crystal-bench crosscheck", cross)
    for ds, cols in (("mondal2021", {"mu_film": ("mu_h_exp", "mu_e_exp"), "sigma": ("sigma_h_exp",),
                                     "ie_solid": ("IE_exp",), "tg": ("Tg_exp_C",)}),
                     ("exp4", {"mu_film": ("mu_h_exp", "mu_e_exp"), "sigma": ("sigma_h_exp",), "ie_solid": ("IE_exp",),
                               "tg": ("Tg_exp_C",), "levels": ("T1_exp", "dEST_exp"), "orientation": ("S_exp",),
                               "gsp": ("gsp_exp_mV_nm",)}),
                     ("scherer2024", {"tg": ("Tg_exp_K",), "dn": ("dn_exp",)}),
                     ("lin2021tadf", {"levels": ("S1_exp", "dEST_exp")})):
        d = BR.DATASETS[ds]
        for key, cs in cols.items():
            names = [n for i, n in enumerate(d["names"]) if any(d["data"][c][i] is not None for c in cs)]
            add(key, "bench-ref " + ds, names)
    add("rates", "bench-gen", list(bench.REFERENCE))
    from . import photobench as PB                                    # v2.13: MR-TADF / inverted-gap reference set
    pref = PB.load_reference()
    add("rates", "photo-bench", [r["name"] for r in pref if r["k_risc"] is not None])
    add("spectra", "photo-bench", [r["name"] for r in pref if r["peak_nm"] is not None or r["fwhm_meV"] is not None])
    add("levels", "photo-bench", [r["name"] for r in pref if r["dEST_eV"] is not None])
    add("plqy", "photo-bench", [r["name"] for r in pref if r["plqy"] is not None or r["tau_d_us"] is not None])
    return {k: {"n": len(v["names"]), "sets": v["sets"]} for k, v in out.items()}


# ---------------------------------------------------------------------------------------------- recognisers
def _entry(key, kind, path, n, value, note="", model=""):
    p = PROP[key]
    ok = None
    if value is not None and math.isfinite(value):
        ok = value <= p["target"] if p["metric"] != "rho" else value >= p["target"]
    return {"key": key, "kind": kind, "file": str(path), "n": int(n or 0), "value": value, "metric": p["metric"],
            "unit": p["unit"], "target": p["target"], "ok": ok, "model": model, "note": note}


def _from_crystal_bench(d, path):
    out = []
    summ = d.get("summary") or {}
    core = summ.get("core", summ) if isinstance(summ, dict) else {}
    models = {k: v for k, v in core.items() if isinstance(v, dict) and v.get("factor")}
    if models:
        k, v = min(models.items(), key=lambda kv: kv[1]["factor"])
        out.append(_entry("mu_crystal", "compared", path, v.get("n"), float(v["factor"]), model=k))
    return out


def _from_ml_calib(d, path, key="mu_film"):
    sel = d.get("selected")
    m = (d.get("models") or {}).get(sel) or {}
    mae = (m.get("loo") or {}).get("mae")
    raw = ((d.get("models") or {}).get("raw") or {}).get("loo", {}).get("mae")
    if mae is None:
        return []
    note = f"LOO 10^MAE {10 ** raw:.2f} -> {10 ** mae:.2f}" if raw is not None else ""
    return [_entry(key, "calibrated", path, d.get("n_train"), 10 ** float(mae), note=note, model=str(sel))]


def _from_theta_calib(d, path):
    return [_entry("orientation", "calibrated", path, d.get("n_ref"), d.get("loo_rms"), model=str(d.get("model")))]


def _from_tg_calib(d, path):
    note = f"MAE before {d['MAE_raw_K']:.0f} K" if d.get("MAE_raw_K") is not None else ""
    return [_entry("tg", "calibrated", path, d.get("n"), d.get("LOO_MAE_K"), note=note)]


_BR_KEY = {"log10_mu_h": "mu_film", "log10_mu_e": "mu_film", "sigma_h": "sigma", "sigma_e": "sigma",
           "IE_solid": "ie_solid", "EA_solid": "ea_solid", "Tg_C": "tg", "Tg_K": "tg", "S": "orientation", "dn": "dn",
           "gsp": "gsp", "T1": "levels", "S1": "levels", "dEST": "levels"}


def _from_bench_ref(d, path):
    groups = {}
    for q, v in d.items():
        key = _BR_KEY.get(q)
        s = (v or {}).get("vs_exp") or {}
        if not key or not s.get("n"):
            continue
        mae = s.get("MAE")
        if mae is None:
            continue
        val = 10 ** mae if q.startswith("log10_") else float(mae)
        g = groups.setdefault(key, [])
        g.append((q, int(s["n"]), val))
    out = []
    for key, items in groups.items():
        n = sum(x[1] for x in items)
        val = max(x[2] for x in items)
        out.append(_entry(key, "compared", path, n, val, note=", ".join(f"{q} n={k}" for q, k, _ in items)))
    return out


def _from_bench_run(d, path):
    lr = [x["log10_ratio"] for v in d.values() if isinstance(v, dict) for x in v.get("rows", [])
          if x.get("log10_ratio") is not None]
    if not lr:
        return []
    rms = math.sqrt(sum(x * x for x in lr) / len(lr))
    return [_entry("rates", "compared", path, len(lr), 10 ** rms, note="RMS of log10(calc/exp)")]


def _from_risc_rank(d, path):
    best = None
    for k, r in (d.get("ranking") or {}).items():
        rho = r.get("rho") if isinstance(r, dict) else None
        if rho is not None and (best is None or rho > best[1]):
            best = (k, rho)
    if best is None:
        return []
    n = len([m for m in d.get("molecules", []) if "k_exp" in m])
    e = _entry("rates", "compared", path, n, None, note=f"k_RISC ranking: Spearman {best[1]:.2f} ({best[0]})")
    return [e]


_EXP_GROUP = {"pl": "spectra", "abs": "spectra", "ple": "spectra", "phos": "levels", "decay": "plqy", "nk": "dn",
              "rates": "rates"}


def _from_exp_compare(d, path):
    groups = {}
    for r in d.get("metrics", []):
        key = _EXP_GROUP.get(str(r.get("group", "")).lower())
        if key and r.get("calc_minus_exp") is not None and r.get("unit") in ("eV", "", None):
            groups.setdefault(key, []).append(abs(float(r["calc_minus_exp"])))
        elif key and r.get("unit") == "×" and r.get("factor") is not None and PROP[key]["metric"] == "factor":
            groups.setdefault(key, []).append(float(r["factor"]))       # v2.13: lifetimes / rates as factors
    return [_entry(k, "compared", path, len(v), max(v), note="largest |calc − exp|") for k, v in groups.items()]


def recognise(d, path):
    """Calibration / comparison entries found in one JSON object (empty list for other outputs)."""
    if not isinstance(d, dict):
        return []
    if "crystals" in d and "summary" in d:
        return _from_crystal_bench(d, path)
    if d.get("quantity") == "k_RISC" and "models" in d and "selected" in d:      # v2.13: photo-bench
        return _from_ml_calib(d, path, "rates")
    if "models" in d and "selected" in d and "n_train" in d:
        hint = (Path(path).name + " " + Path(str(d.get("table", ""))).name).lower()
        key = "mu_crystal" if "crystal" in hint else "mu_film"
        return _from_ml_calib(d, path, key)
    if "references" in d and "n_ref" in d and "k" in d:
        return _from_theta_calib(d, path)
    if "LOO_MAE_K" in d and "MAE_raw_K" in d:
        return _from_tg_calib(d, path)
    if "ranking" in d and "lams" in d:
        return _from_risc_rank(d, path)
    if "metrics" in d and isinstance(d["metrics"], list):
        return _from_exp_compare(d, path)
    vals = list(d.values())
    if vals and all(isinstance(v, dict) and "vs_exp" in v for v in vals):
        return _from_bench_ref(d, path)
    if vals and all(isinstance(v, dict) and "rows" in v and "info" in v for v in vals):
        return _from_bench_run(d, path)
    return []


def scan(folder, max_files=5000, max_mb=20):
    """Walk a folder for JSON outputs of the calibration commands. Returns (entries, files read)."""
    entries, nread = [], 0
    for root, dirs, files in os.walk(folder):
        dirs[:] = [x for x in dirs if not x.startswith(".") and x != "__pycache__"]
        for f in sorted(files):
            if not f.lower().endswith(".json") or nread >= max_files:
                continue
            p = Path(root) / f
            try:
                if p.stat().st_size > max_mb * 1e6:
                    continue
                d = json.loads(p.read_text(encoding="utf-8"))
            except Exception:
                continue
            nread += 1
            entries += recognise(d, p)
    # an ml-calib named by crystal-bench belongs to the crystal mobility
    for e in list(entries):
        if e["key"] == "mu_crystal" and e["kind"] == "compared":
            try:
                d = json.loads(Path(e["file"]).read_text(encoding="utf-8"))
                ml = d.get("mlcalib")
                if ml:
                    mp = (Path(e["file"]).parent / Path(ml).name).resolve()
                    for x in entries:
                        if Path(x["file"]).resolve() == mp and x["key"] == "mu_film":
                            x["key"] = "mu_crystal"
            except Exception:
                pass
    return entries, nread


# ---------------------------------------------------------------------------------------------- status
def status(entries, refs=None):
    """One row per property: status, best calibration or comparison, built-in reference count, next step."""
    refs = refs if refs is not None else builtin_references()
    rows = []
    for p in PROPS:
        k = p["key"]
        mine = [e for e in entries if e["key"] == k]
        cal = [e for e in mine if e["kind"] == "calibrated" and e["value"] is not None]
        cmp_ = [e for e in mine if e["kind"] == "compared"]
        best = None
        if cal:
            best = min(cal, key=lambda e: e["value"])
            st = "calibrated" if best["ok"] and best["n"] >= p["min_n"] else "above_target"
        elif cmp_:
            vals = [e for e in cmp_ if e["value"] is not None]
            best = min(vals, key=lambda e: e["value"]) if vals else cmp_[0]
            st = "compared"
        elif refs[k]["n"] >= 2:
            st = "ready"
        else:
            st = "needs_data"
        rows.append({"key": k, "area": p["area"], "property": p["name"], "status": st,
                     "n_builtin": refs[k]["n"], "builtin_sets": refs[k]["sets"],
                     "value": best["value"] if best else None, "unit": p["unit"], "metric": p["metric"],
                     "target": p["target"], "n_used": best["n"] if best else 0, "min_n": p["min_n"],
                     "model": best["model"] if best else "", "note": best["note"] if best else "",
                     "file": best["file"] if best else "", "predict": p["predict"], "calibrate": p["calibrate"],
                     "next": p["next"], "need": p["need"]})
    return rows


def fmt_value(r):
    v = r["value"]
    if v is None:
        return "—"
    if r["metric"] == "factor":
        return f"×{v:.2f}"
    if r["unit"] == "eV":
        return f"{1000 * v:.0f} meV"
    if r["unit"] == "Θ":
        return f"{100 * v:.1f}%"
    return f"{v:.3g} {r['unit']}".strip()


def fmt_target(r):
    v = r["target"]
    if r["metric"] == "factor":
        return f"≤ ×{v:g}"
    if r["unit"] == "eV":
        return f"≤ {1000 * v:.0f} meV"
    if r["unit"] == "Θ":
        return f"≤ {100 * v:.0f}%"
    return f"≤ {v:g} {r['unit']}".strip()


def summary(rows):
    c = {s: sum(1 for r in rows if r["status"] == s) for s in ORDER}
    c["total"] = len(rows)
    return c


def write(rows, entries, stem, tr=lambda s: s):
    """JSON (rows, entries, summary), CSV and a Markdown report."""
    stem = str(stem)
    rep = {"summary": summary(rows), "properties": rows, "entries": entries}
    Path(stem + ".json").write_text(json.dumps(rep, indent=1, ensure_ascii=False, default=float), encoding="utf-8")
    cols = ["area", "property", "status", "value", "target", "n_used", "min_n", "n_builtin", "model", "file", "next",
            "need"]
    with open(stem + ".csv", "w", newline="", encoding="utf-8") as fh:
        w = csv.writer(fh)
        w.writerow(cols)
        for r in rows:
            w.writerow([r["area"], r["property"], r["status"], fmt_value(r), fmt_target(r), r["n_used"], r["min_n"],
                        r["n_builtin"], r["model"], r["file"], r["next"], r["need"]])
    L = ["# " + tr("Mobilis calibration status"), ""]
    s = rep["summary"]
    L.append(tr("{a} of {n} properties calibrated within target, {b} above target, {c} compared only, {d} ready to "
                "run, {e} waiting for measured data").format(a=s["calibrated"], n=s["total"], b=s["above_target"],
                                                             c=s["compared"], d=s["ready"], e=s["needs_data"]))
    L += ["", "| " + " | ".join(tr("area|property|status|error|target|n|built-in references").split("|")) + " |",
          "|---|---|---|---|---|---|---|"]
    for r in rows:
        L.append(f"| {tr(AREAS[r['area']])} | {tr(r['property'])} | {tr(STATUS[r['status']])} | {fmt_value(r)} | "
                 f"{fmt_target(r)} | {r['n_used']} | {r['n_builtin']} |")
    L += ["", "## " + tr("Next steps"), ""]
    for st in ORDER[1:]:
        for r in rows:
            if r["status"] != st:
                continue
            L.append(f"- **{tr(r['property'])}** ({tr(STATUS[st])})")
            if r["next"] and st in ("ready", "compared", "above_target"):
                L.append(f"  - {tr('command to run')}: `{tr(r['next'])}`")
            L.append(f"  - {tr('data to add')}: {tr(r['need'])}")
    Path(stem + ".md").write_text("\n".join(L) + "\n", encoding="utf-8")
    return rep
