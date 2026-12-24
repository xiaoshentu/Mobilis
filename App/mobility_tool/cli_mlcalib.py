# -*- coding: utf-8 -*-
"""ml-calib (v2.7): computed mobilities calibrated against measurements, cross-validated, with prediction intervals."""
import json
from pathlib import Path

from .i18n import tr_cli as _t

T_HEAD = "\nleave-one-out cross-validation ({n} materials; errors in log10 μ):"
T_COLS = "  {m:<7s} {mae:>6s} {rmse:>6s} {rho:>8s} {w2:>5s} {w3:>5s} {w10:>6s} {cov:>9s}"
T_ROW = "  {m:<7s} {mae:6.3f} {rmse:6.3f} {rho:8.2f} {w2:5.0%} {w3:5.0%} {w10:6.0%} {cov:9.0%}"
T_SEL = "\nselected: {m} — {f}"
T_GHEAD = "\nleave-one-family-out cross-validation ({n} families; used for the model choice):"
T_GROW = "  {m:<7s} MAE {mae:6.3f}  RMSE {rmse:6.3f}  within ×3 {w3:5.0%}  (RMSE {d:+.3f} vs leave-one-out)"
T_GAIN = "  error factor (10^MAE): {a:.2f} → {b:.2f}; within ×3: {c:.0%} → {d:.0%}"
T_OUT = "  largest leave-one-out errors: {s}"
T_GPCOV = "  GP {p:.0%} intervals hold {c:.0%} of the left-out materials"
T_PRED_HEAD = "\npredictions ({p:.0%} jackknife+ intervals):"
T_PRED = "  {n:<18s} physics {a:9.3g}  →  {b:9.3g}   [{lo}, {hi}] cm²/Vs"
T_SAVED = "\noutputs: {j}, {c}, {p}"
T_APPLY = "model {k} applied ({b}); interval ±{q:.2f} in log10 (factor {f:.2f}):"
A_RAW = ("  → the uncorrected physics model is already the best: no systematic error the data can remove; check the "
         "outliers instead")
A_SMALL = "  → fewer than 10 materials: keep to scale / linear and report the LOO numbers, not the training fit"


def _fmt(v):
    return f"{v:.3g}" if v else "—"


def cmd_ml_calib(a):
    from . import mlcalib as M
    if a.apply:
        model = M.load_model(a.apply)
        out, how, q = M.apply_model(model, a.table)
        print(_t(T_APPLY).format(k=model["kind"], b=how, q=q, f=10 ** q))
        for r in out:
            print(_t(T_PRED).format(n=r["name"], a=r["mu_phys"], b=r["mu_pred"], lo=_fmt(r["lo"]), hi=_fmt(r["hi"])))
        if a.out:
            Path(a.out).with_suffix(".json").write_text(json.dumps(out, indent=1), encoding="utf-8")
        return
    feats = [c.strip() for c in a.features.split(",") if c.strip()] if a.features else None
    models = [m.strip() for m in a.models.split(",") if m.strip()] if a.models else None
    try:
        rep = M.run(a.table, features=feats, baseline=a.baseline, models=models, coverage=a.coverage,
                    cv=getattr(a, "cv", "loo") or "loo", monotone=getattr(a, "monotone", "") or "")
    except ValueError as e:
        raise SystemExit(str(e))
    print(_t(T_HEAD).format(n=rep["n_train"]))
    print(_t(T_COLS).format(m="model", mae="MAE", rmse="RMSE", rho="Spearman", w2="×2", w3="×3", w10="×10",
                            cov="coverage"))
    for k, r in rep["models"].items():
        m = r["loo"]
        print(_t(T_ROW).format(m=k, mae=m["mae"], rmse=m["rmse"], rho=m["spearman"], w2=m["within2"],
                               w3=m["within3"], w10=m["within10"], cov=r["loo_coverage"]))
    if rep.get("cv") == "group":
        print(_t(T_GHEAD).format(n=len(set(rep["groups"]))))
        for k, r in rep["models"].items():
            m = r["group_cv"]
            print(_t(T_GROW).format(m=k, mae=m["mae"], rmse=m["rmse"], w3=m["within3"], d=m["rmse"] - r["loo"]["rmse"]))
    sel = rep["selected"]
    print(_t(T_SEL).format(m=sel, f=rep["models"][sel]["formula"]))
    m0, m1 = rep["models"]["raw"]["loo"], rep["models"][sel]["loo"]
    print(_t(T_GAIN).format(a=10 ** m0["mae"], b=10 ** m1["mae"], c=m0["within3"], d=m1["within3"]))
    if "gp_coverage" in rep["models"].get("gp", {}):
        print(_t(T_GPCOV).format(p=rep["coverage"], c=rep["models"]["gp"]["gp_coverage"]))
    worst = sorted(rep["train"], key=lambda r: -abs(__import__("math").log10(r["mu_loo"] / r["mu_exp"])))[:3]
    print(_t(T_OUT).format(s=", ".join(f"{r['name']} ×{max(r['mu_loo'] / r['mu_exp'], r['mu_exp'] / r['mu_loo']):.1f}"
                                      for r in worst)))
    if sel == "raw":
        print(_t(A_RAW))
    if rep["n_train"] < 10:
        print(_t(A_SMALL))
    if rep["predictions"]:
        print(_t(T_PRED_HEAD).format(p=rep["coverage"]))
        for r in rep["predictions"]:
            print(_t(T_PRED).format(n=r["name"], a=r["mu_phys"], b=r["mu_pred"], lo=_fmt(r["lo"]), hi=_fmt(r["hi"])))
    stem = a.out or (Path(a.table).stem + "_mlcalib")
    model = rep.pop("_model")
    rep["model"] = model
    jp, cp, pp = Path(stem + ".json"), Path(stem + ".csv"), Path(stem + "_parity.png")
    jp.write_text(json.dumps(rep, indent=1, ensure_ascii=False, default=float), encoding="utf-8")
    M.write_csv(rep, cp)
    M.plot(rep, pp)
    print(_t(T_SAVED).format(j=jp, c=cp, p=pp))


def add_parsers(sub):
    p = sub.add_parser("ml-calib", help="Calibrate computed mobilities against measured ones (Δ-learning on log μ: "
                       "offset, linear, ridge on descriptors, Gaussian process), judged by leave-one-out "
                       "cross-validation, with jackknife+ prediction intervals for new materials; regime-weighted "
                       "consensus of TLT and hopping results as the physics baseline")
    p.add_argument("table", help="CSV: name, mu_exp (empty for materials to predict), mu_calc or mu_tlt + mu_hop "
                   "(+ p_tlt or j_over_lambda), optional mu_exp_sd and descriptor columns (J, sigma_J, lambda …)")
    p.add_argument("--baseline", choices=["auto", "calc", "consensus", "tlt", "hop"], default="auto",
                   help="physics baseline: auto = mu_calc, else the TLT/hopping consensus, else the one given")
    p.add_argument("--features", default="", help="descriptor columns for ridge / gp (comma list; default: every "
                   "numeric column that is not reserved)")
    p.add_argument("--models", default="", help="models to compare (default raw,scale,linear,ridge,gp; those with "
                   "too few data are skipped)")
    p.add_argument("--coverage", type=float, default=0.8, help="nominal coverage of the prediction intervals")
    p.add_argument("--cv", choices=["loo", "group"], default="loo", help="cross-validation for the model choice: "
                   "loo (leave one material out) or group (leave one family out; column group / family / scaffold)")
    p.add_argument("--monotone", default="", help="sign constraints of ridge coefficients, e.g. 'D_eff:+,"
                   "sigma_over_J:-' (a descriptor may only act in the given direction)")
    p.add_argument("--apply", default="", help="saved model (JSON of an earlier run) applied to the table")
    p.add_argument("--out", default="", help="prefix of the outputs (default <table>_mlcalib)")
    p.set_defaults(func=cmd_ml_calib)
