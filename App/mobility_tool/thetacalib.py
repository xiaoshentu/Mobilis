"""Calibration of computed horizontal dipole ratios Θ against measured ones (theta-calib).

All-atom vapour-deposition MD runs ~10⁹ times faster than the experiment, so the films come out biased towards
face-on orientations and the computed Θ is too horizontal (Scherer et al., Adv. Energy Mater. 14, 2403124 (2024)).
The absolute value is only usable after a calibration on emitters of the same series with measured Θ.

The calibration works on the orientational order parameter of the transition dipole, S = 1 − 3Θ/2
(Θ = (2 − 2S)/3; isotropic Θ = 2/3 ↔ S = 0, fully horizontal Θ = 1 ↔ S = −1/2), the quantity that `theta --S`
uses as well:

    scale  (default)  S_exp = k · S_calc,          k = Σ S_exp S_calc / Σ S_calc²
                      i.e. Θ_cal = 2/3 + k (Θ_calc − 2/3): the anisotropy is scaled, isotropy is kept
    linear            S_exp = a + b · S_calc       (ordinary least squares; at least 4 reference emitters)

The uncertainty of a calibrated Θ is the leave-one-out error over the reference emitters (each one predicted from a
fit without it). Spearman's ρ between computed and measured Θ tells whether the computed values at least rank the
series correctly.
"""
import json
import os

import numpy as np

ISO = 2.0 / 3.0


def S_of(theta):
    return 1.0 - 1.5 * np.asarray(theta, float)


def theta_of(S):
    return (2.0 - 2.0 * np.asarray(S, float)) / 3.0


def as_theta(v):
    """Θ as a fraction; values above 1.5 are taken as percent (92 → 0.92)."""
    v = float(v)
    return v / 100.0 if v > 1.5 else v


def read_theta(item):
    """A number (fraction or percent) or a JSON written by `theta --out` (key "theta")."""
    if os.path.isfile(item):
        d = json.load(open(item, encoding="utf-8"))
        if "theta" not in d:
            raise ValueError(f"{item}: no 'theta' entry (expected the JSON of theta --out)")
        return float(d["theta"]), d.get("theta_sem")
    return as_theta(item), None


def name_of(item):
    if not os.path.isfile(item):
        return item
    b = os.path.basename(item)
    for suf in ("_theta.json", ".theta.json", ".json"):
        if b.endswith(suf):
            return b[: -len(suf)]
    return b


def fit(Sc, Se, model="scale"):
    """Parameters (a, b) of S_exp = a + b·S_calc; the scale model has a = 0."""
    Sc, Se = np.asarray(Sc, float), np.asarray(Se, float)
    if model == "scale":
        den = float((Sc * Sc).sum())
        if den < 1e-12:
            raise ValueError("all reference emitters are computed isotropic (S_calc = 0): the scale cannot be fitted")
        return 0.0, float((Sc * Se).sum() / den)
    if len(Sc) < 3 or np.ptp(Sc) < 1e-6:
        raise ValueError("the linear model needs at least 3 reference emitters with different computed Θ")
    b, a = np.polyfit(Sc, Se, 1)
    return float(a), float(b)


def spearman(x, y):
    if len(x) < 3:
        return None
    from scipy.stats import spearmanr
    r = spearmanr(x, y).correlation
    return None if r is None or not np.isfinite(r) else float(r)


def calibrate(refs, predict=(), model="scale"):
    """refs: [(name, theta_calc, theta_exp)], predict: [(name, theta_calc)] → result dictionary.

    model: scale, linear or auto (linear with ≥ 4 references whose computed S spans ≥ 0.05, otherwise scale)."""
    if not refs:
        raise ValueError("no reference emitters with a measured Θ")
    names = [r[0] for r in refs]
    tc = np.array([r[1] for r in refs], float)
    te = np.array([r[2] for r in refs], float)
    for arr, what in ((tc, "computed"), (te, "measured")):
        if np.any((arr < 0) | (arr > 1)):
            raise ValueError(f"{what} Θ outside 0–1 (give fractions such as 0.92 or percent such as 92)")
    Sc, Se = S_of(tc), S_of(te)
    if model == "auto":
        model = "linear" if len(refs) >= 4 and np.ptp(Sc) >= 0.05 else "scale"
    if model == "linear" and len(refs) < 4:
        raise ValueError("the linear model needs at least 4 reference emitters (use --model scale)")
    a, b = fit(Sc, Se, model)
    loo = []
    need = 2 if model == "scale" else 4
    if len(refs) >= need:
        for i in range(len(refs)):
            m = np.arange(len(refs)) != i
            try:
                ai, bi = fit(Sc[m], Se[m], model)
            except ValueError:
                loo = []
                break
            loo.append(float(theta_of(ai + bi * Sc[i]) - te[i]))
    loo = np.array(loo)
    rows = []
    fitted = theta_of(a + b * Sc)
    for i, n in enumerate(names):
        rows.append({"name": n, "theta_calc": float(tc[i]), "theta_exp": float(te[i]), "theta_cal": float(fitted[i]),
                     "residual": float(fitted[i] - te[i]), "loo_error": float(loo[i]) if len(loo) else None})
    unc = float(np.sqrt(np.mean(loo ** 2))) if len(loo) else None
    preds = []
    for n, t in predict:
        if not 0 <= t <= 1:
            raise ValueError(f"{n}: computed Θ outside 0–1")
        preds.append({"name": n, "theta_calc": float(t), "theta_cal": float(np.clip(theta_of(a + b * S_of(t)), 0, 1)),
                      "uncertainty": unc})
    spread = float(np.ptp(te))
    warnings = []
    if np.ptp(tc) < 0.015 and len(refs) > 1:
        warnings.append("the computed Θ of the reference emitters are almost equal (saturated orientation): the fit "
                        "cannot distinguish them; use the computed Θ for ranking only, or longer deposition cycles "
                        "(--cycle-ps) and a higher substrate temperature (--T-sub)")
    if unc is not None and len(refs) > 1 and spread > 0 and unc >= 0.5 * spread:
        warnings.append(f"the leave-one-out error ({100 * unc:.1f}%) is not small against the spread of the measured Θ "
                        f"({100 * spread:.1f}%): report the ranking, not calibrated absolute values")
    if unc is None:
        warnings.append("no leave-one-out error (too few reference emitters): the calibrated Θ has no uncertainty "
                        "estimate")
    if model == "scale" and not 0.0 < b < 1.5:
        warnings.append(f"scale factor k = {b:.3f} is outside 0–1.5: check that all emitters were run with the same "
                        "film-setup parameters and that the measured values are Θ (not S or the vertical ratio)")
    return {"model": model, "a": a, "k": b, "n_ref": len(refs), "references": rows, "predictions": preds,
            "loo_rms": unc, "loo_mae": float(np.mean(np.abs(loo))) if len(loo) else None,
            "loo_max": float(np.max(np.abs(loo))) if len(loo) else None,
            "spearman_rho": spearman(tc, te), "exp_spread": spread, "warnings": warnings,
            "definition": "S = 1 - 3*theta/2; scale: S_exp = k*S_calc; linear: S_exp = a + b*S_calc (b stored as k)"}


def read_table(path):
    """CSV with columns name, theta_calc (number or theta JSON), theta_exp (empty for emitters to predict)."""
    import csv
    refs, pred = [], []
    with open(path, encoding="utf-8-sig") as fh:
        for r in csv.DictReader(fh):
            r = {(k or "").strip().lower(): (v or "").strip() for k, v in r.items()}
            calc = r.get("theta_calc") or r.get("theta_json") or ""
            if not calc:
                continue
            base = os.path.dirname(os.path.abspath(path))
            item = calc if not os.path.isfile(os.path.join(base, calc)) else os.path.join(base, calc)
            t, _ = read_theta(item)
            name = r.get("name") or name_of(item)
            if r.get("theta_exp"):
                refs.append((name, t, as_theta(r["theta_exp"])))
            else:
                pred.append((name, t))
    return refs, pred
