"""One scale factor for the built-in EHT couplings, shared by diagnose, tlt, kmc, ceds, crystal-bench and cif-audit
(--eht-scale).

EHT couplings are systematically smaller than B3LYP/6-31G(d) dimer-projection couplings. Since v2.14.1 the default
factors come from 19 crystals: the 45 calibration dimers of the 15-crystal benchmark (acenes, thienoacenes, TES-ADT,
BQQDI, PDIF-CN2, rubrene; holes and electrons) plus the 26 dimer groups of the four hydrocarbon TOF crystals
(naphthalene, anthracene, perylene, phenanthrene). A fit through the origin weighted by J_DFT² gives
|J_DFT| ≈ k·|J_EHT| with k_h = 2.27 and k_e = 2.67 (DEFAULT). The earlier factors from the four hydrocarbons alone
(k_h = 2.87, k_e = 2.14) overestimated hole couplings of sulfur-containing crystals and underestimated electron
couplings by about ×0.64; they stay available as --eht-scale hc4.

`diagnose` scales with DEFAULT unless --eht-scale is given; its regime thresholds and the --uq error model refer to
these factors. crystal-bench and cif-audit use DEFAULT (--eht-scale bench); tlt, kmc and ceds use the unscaled EHT
couplings unless --eht-scale is given, so that results of earlier versions are reproduced.

--eht-scale values: 1 (unscaled), bench (DEFAULT), hc4 (the four-hydrocarbon factors before v2.14.1), one number for
both carriers, two numbers 'k_h,k_e' (e.g. from your own DFT calibration with compare-ti or eht-scale-fit), adaptive
(built-in model below) or the JSON written by eht-scale-fit.

Adaptive scale: one factor per dimer from the element make-up of the frontier π orbital and the contact distance,
    ln(J_DFT / J_EHT) = a0 + Σ_E a_E ρ_E + b (d_min − d0),     k = exp(a0 + Σ_E a_E ρ_E + b (d_min − d0))
ρ_E: weight of element E (S, N, O, F, Si, Cl, Se) in the frontier π orbital of molecule A (squared coefficients,
normalized), d_min: shortest heavy-atom distance of the dimer (Å), d0 = 3.6 Å. Fitted by weighted ridge regression
(weights J_DFT², ridge pull of every a_E towards 0 so that elements without data keep the hydrocarbon value) with
eht-scale-fit. The built-in model (v2.14.1) is fitted on the same 19 crystals; in leave-one-crystal-out validation it
is not better than the constant factors (error factor 2.44 vs 2.49 for holes), so the constants stay the default.
"""
import json
import math

# v2.14.1: 19 crystals (45 calibration dimers of the 15-crystal benchmark + 4 hydrocarbon TOF crystals), B3LYP/6-31G(d)
K_EHT_DEFAULT = {"hole": 2.27, "electron": 2.67}
# before v2.14.1: four hydrocarbon TOF crystals only (26 dimer groups)
K_EHT_HC4 = {"hole": 2.87, "electron": 2.14}
K_EHT_BENCH = K_EHT_DEFAULT          # old name, kept for code that imports it
SOURCE = "19 crystals, 45 + 26 B3LYP/6-31G(d) dimers (v2.14.1)"


def default():
    """The default factors of diagnose / crystal-bench / cif-audit (a copy)."""
    return dict(K_EHT_DEFAULT)


def parse(value):
    """--eht-scale → {'hole': k_h, 'electron': k_e}."""
    v = str(value if value is not None else "1").strip().lower()
    if v in ("", "1", "none", "off", "raw"):
        return {"hole": 1.0, "electron": 1.0}
    if v in ("bench", "benchmark", "b3lyp", "default"):
        return dict(K_EHT_DEFAULT)
    if v in ("hc4", "old", "v2.14.0", "hydrocarbon", "hydrocarbons"):
        return dict(K_EHT_HC4)
    if v in ("adaptive", "ml", "auto"):
        return model_scale(ADAPTIVE_BUILTIN)
    if v.endswith(".json"):
        try:
            m = json.load(open(str(value), encoding="utf-8"))
        except OSError as e:
            raise ValueError(f"--eht-scale {value}: {e}")
        return model_scale(m.get("model", m))
    parts = [p for p in v.replace(";", ",").replace(" ", ",").split(",") if p]
    try:
        ks = [float(p) for p in parts]
    except ValueError:
        raise ValueError(f"--eht-scale {value}: use 1, bench, hc4, adaptive, one number, 'k_h,k_e' or a model JSON")
    if len(ks) == 1:
        ks = ks * 2
    if len(ks) != 2 or min(ks) <= 0:
        raise ValueError(f"--eht-scale {value}: use 1, bench, one positive number or 'k_h,k_e'")
    return {"hole": ks[0], "electron": ks[1]}


def is_unit(k):
    return "model" not in k and all(abs(k[c] - 1.0) < 1e-12 for c in ("hole", "electron"))


def label(k):
    if is_unit(k):
        return "unscaled EHT"
    if "model" in k:
        m = k["model"]
        return (f"EHT × adaptive k ({m.get('name', 'model')}; k_h ≈ {k['hole']:.2f}, k_e ≈ {k['electron']:.2f} "
                f"for a hydrocarbon contact at {m.get('d0', D0):g} Å)")
    tag = (" (default, 19-crystal B3LYP calibration)" if k == K_EHT_DEFAULT else
           " (four-hydrocarbon factors before v2.14.1)" if k == K_EHT_HC4 else "")
    return f"EHT × k (k_h = {k['hole']:g}, k_e = {k['electron']:g}){tag}"


def apply(couplings, k):
    """Scale the {group: {'hole': J, 'electron': J, ...}} dictionary of workflow.eht_couplings_for_crystal in place."""
    if is_unit(k):
        return couplings
    for row in couplings.values():
        for c in ("hole", "electron"):
            if row.get(c) is not None:
                f = factor(k, c, row.get("weights", {}).get(c), row.get("d_min")) if "model" in k else k[c]
                row[c] = f * row[c]
                if "model" in k:
                    row.setdefault("k_used", {})[c] = f
    return couplings


# ----------------------------------------------------------------------------------------------
# v2.14 adaptive (element- and distance-aware) scale
# ----------------------------------------------------------------------------------------------
ELEMENTS = ("S", "N", "O", "F", "Si", "Cl", "Se")
D0 = 3.6
# 19 crystals (15-crystal benchmark calibration dimers + four hydrocarbons), B3LYP/6-31G(d) dimer projection, fitted
# with eht-scale-fit (ridge 1, distance term). Leave-one-crystal-out: no gain over the constants (see module text).
ADAPTIVE_BUILTIN = {"kind": "mobilis-eht-scale", "name": "built-in (19 crystals)", "d0": D0,
                    "carriers": {"hole": {"a0": 0.92368, "a": {"S": -0.63640, "N": 0.15492, "O": 0.18611},
                                          "b": 0.38755},
                                 "electron": {"a0": 1.01604, "a": {"S": 0.02221, "N": 0.11970, "O": 0.11768},
                                              "b": 0.18194}}}
# the four-hydrocarbon model before v2.14.1 (no heteroatom terms)
ADAPTIVE_HC4 = {"kind": "mobilis-eht-scale", "name": "built-in (4 hydrocarbons, before v2.14.1)", "d0": D0,
                "carriers": {"hole": {"a0": 1.0543, "a": {}, "b": 0.0}, "electron": {"a0": 0.7608, "a": {}, "b": 0.0}}}


def model_scale(m):
    if m.get("kind") != "mobilis-eht-scale" or "carriers" not in m:
        raise ValueError("--eht-scale: not an eht-scale-fit model (JSON with kind = mobilis-eht-scale)")
    k = {"model": m}
    for c in ("hole", "electron"):
        k[c] = math.exp(m["carriers"][c]["a0"])
    return k


def factor(k, carrier, weights=None, d_min=None):
    """Scale factor of one dimer: model with element weights of the frontier π orbital and contact distance."""
    m = k["model"]
    p = m["carriers"][carrier]
    x = p["a0"]
    for el, a in p.get("a", {}).items():
        x += a * float((weights or {}).get(el, 0.0))
    if d_min is not None and p.get("b"):
        x += p["b"] * (float(d_min) - m.get("d0", D0))
    return math.exp(x)


def features(weights, d_min, d0=D0):
    return [float((weights or {}).get(el, 0.0)) for el in ELEMENTS] + [float(d_min) - d0]


def fit(rows, ridge=1.0, min_abs=1.0, use_distance=True, groups=None):
    """rows: [{'carrier', 'J_eht', 'J_dft', 'weights', 'd_min', 'name'}] → model dict with leave-one-group-out errors.
    Only elements that occur (ρ_E > 0.02 in some dimer) get a coefficient. groups: key for the cross-validation folds
    (default the 'name' of the crystal or molecule)."""
    import numpy as np
    model = {"kind": "mobilis-eht-scale", "name": "eht-scale-fit", "d0": D0, "carriers": {}, "cv": {}}
    for c in ("hole", "electron"):
        R = [r for r in rows if r["carrier"] == c and abs(r["J_dft"]) >= min_abs and abs(r["J_eht"]) > 1e-3]
        if len(R) < 2:
            model["carriers"][c] = dict(ADAPTIVE_BUILTIN["carriers"][c])
            model["cv"][c] = {"n": len(R), "note": "too few dimers: built-in parameters kept"}
            continue
        els = [e for e in ELEMENTS if any(float(r["weights"].get(e, 0)) > 0.02 for r in R)]
        X = np.array([[float(r["weights"].get(e, 0)) for e in els] + ([float(r["d_min"]) - D0] if use_distance else [])
                      for r in R]).reshape(len(R), len(els) + (1 if use_distance else 0))
        y = np.array([math.log(abs(r["J_dft"]) / abs(r["J_eht"])) for r in R])
        w = np.array([r["J_dft"] ** 2 for r in R])            # mobility ∝ J²: large couplings matter most
        w = w / w.mean()

        def solve(Xs, ys, ws):
            A = np.hstack([np.ones((len(ys), 1)), Xs])
            P = np.eye(A.shape[1]) * ridge
            P[0, 0] = 0.0
            if use_distance:
                P[-1, -1] = ridge * 0.1               # distance slope: weak pull
            W = ws[:, None]
            return np.linalg.solve(A.T @ (A * W) + P, A.T @ (ws * ys))
        sol = solve(X, y, w)
        g = [str(r.get(groups or "name", i)) for i, r in enumerate(R)]
        ug = sorted(set(g))
        err_cv, err_const = [], []
        if len(ug) >= 2:
            for u in ug:
                m_ = np.array([x != u for x in g])
                s_ = solve(X[m_], y[m_], w[m_])
                pred = s_[0] + X[~m_] @ s_[1:]
                err_cv += list(pred - y[~m_])
                c0 = float(np.sum(w[m_] * y[m_]) / np.sum(w[m_]))
                err_const += list(c0 - y[~m_])
        fit_err = (sol[0] + X @ sol[1:]) - y
        a = {e: float(sol[1 + i]) for i, e in enumerate(els)}
        model["carriers"][c] = {"a0": float(sol[0]), "a": a, "b": float(sol[-1]) if use_distance else 0.0}
        rms = lambda e: float(np.sqrt(np.mean(np.square(e)))) if len(e) else None   # noqa: E731
        model["cv"][c] = {"n": len(R), "n_groups": len(ug), "elements": els, "rmse_ln_fit": rms(fit_err),
                          "rmse_ln_cv_group": rms(err_cv), "rmse_ln_cv_constant": rms(err_const),
                          "factor_cv_group": math.exp(rms(err_cv)) if err_cv else None,
                          "factor_cv_constant": math.exp(rms(err_const)) if err_const else None}
    return model


HELP = ("scale of the built-in EHT couplings: 1 (default, unscaled), bench (k_h = 2.27, k_e = 2.67 from the 19-crystal "
        "B3LYP calibration, as in diagnose), hc4 (2.87 / 2.14, the four-hydrocarbon factors before v2.14.1), one "
        "number or 'k_h,k_e' from your own DFT calibration, adaptive (element- and distance-aware factor per dimer) or "
        "a model JSON of eht-scale-fit")
HELP_DIAGNOSE = ("scale of the built-in EHT couplings: bench (default: k_h = 2.27, k_e = 2.67 from the 19-crystal B3LYP "
                 "calibration), hc4 (2.87 / 2.14, as before v2.14.1), one number or 'k_h,k_e' from your own DFT "
                 "calibration, or an eht-scale-fit model JSON / adaptive (its hydrocarbon factor exp(a0) is used); "
                 "the --uq error model is shifted by ln(k / k_bench)")


def scalar(k, carrier):
    """One factor per carrier (diagnose): the constant, or exp(a0) of a model (hydrocarbon contact at d0)."""
    return float(k[carrier])
