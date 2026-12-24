# -*- coding: utf-8 -*-
"""Calibration of computed mobilities against measurements (v2.7, command ml-calib).

A physics prediction comes first: the computed mobility of each material, or a regime-weighted consensus of the
transient-localization (TLT) and hopping results,
    log μ_cons = p·log μ_TLT + (1 − p)·log μ_hop,
with p the probability of the TLT regime (from diagnose --uq) or a logistic function of 2|J|/λ centred at 1.
Then a correction is learned on log10 μ (Δ-learning) with models of growing flexibility:
    raw      log μ = log μ_phys                                      (no correction)
    scale    log μ = log μ_phys + b                                  (one constant: systematic offset)
    linear   log μ = a·log μ_phys + b                                (offset and compression of the range)
    ridge    log μ = log μ_phys + b + w·x                            (standardized descriptors, ridge penalty
                                                                      chosen by leave-one-out inside each fold)
    gp       log μ = log μ_phys + b + GP(x)                          (Gaussian process on the residual, ARD
                                                                      squared-exponential kernel, noise from the
                                                                      measurement scatter, maximum likelihood)
Every model is judged by leave-one-out cross-validation (all fitting, incl. hyperparameters, repeated in each fold).
v2.14: --cv group judges (and selects) the models by leave-one-group-out cross-validation instead: all materials of
one family (column group, e.g. the five BQQDI derivatives) are left out together, so that close relatives in the
training set cannot make the error look smaller than it is for a new family. LOO numbers are still reported.
--monotone 'D_eff:+,sigma_over_J:-' fixes the sign of ridge coefficients (a coefficient with the wrong sign is set
to zero and the rest refitted), so that a descriptor can only act in the physically expected direction.
The model kept is the simplest one whose LOO error is within one standard error of the best (small data sets).
Prediction intervals for new materials: jackknife+ (conformal, distribution-free; coverage ≥ 1 − 2α, ≈ 1 − α in
practice) from the leave-one-out models, and for the GP also its predictive σ. The LOO coverage of both is reported.
"""
from __future__ import annotations

import csv
import json
import math
from pathlib import Path

import numpy as np
from scipy.optimize import minimize
from scipy.stats import spearmanr

from .i18n import tr_cli as _t

LN10 = math.log(10.0)
RESERVED = {"name", "material", "molecule", "mu_exp", "mu_exp_sd", "mu_calc", "mu_tlt", "mu_hop", "p_tlt",
            "j_over_lambda", "group", "note", "notes", "method", "source", "doi"}
MODELS = ("raw", "scale", "linear", "ridge", "gp")
MIN_N = {"raw": 1, "scale": 3, "linear": 6, "ridge": 10, "gp": 12}
DEFAULT_SD_LOG = 0.15          # measurement scatter when not given (log10; factor ≈ 1.4)
LOGIT_WIDTH = 0.25             # width of the logistic in 2|J|/λ

W_FEW = "only {n} materials with a measured mobility: models with more parameters than data are skipped"
W_NOFEAT = "no descriptor columns: ridge and gp use log μ_phys only"
W_BASE = "physics baseline: {b}"


# ----------------------------------------------------------------------------------------------
# Table
# ----------------------------------------------------------------------------------------------
def _num(v):
    try:
        x = float(str(v).strip())
        return x if math.isfinite(x) else None
    except (TypeError, ValueError):
        return None


def read_table(path):
    rows = list(csv.DictReader(open(path, newline="", encoding="utf-8-sig")))
    if not rows:
        raise ValueError(f"{path}: empty table")
    cols = [c.strip() for c in rows[0].keys()]
    rows = [{k.strip(): (v.strip() if isinstance(v, str) else v) for k, v in r.items() if k} for r in rows]
    name_col = next((c for c in cols if c.lower() in ("name", "material", "molecule")), cols[0])
    return rows, cols, name_col


def p_from_ratio(x):
    return 1.0 / (1.0 + math.exp(-(x - 1.0) / LOGIT_WIDTH))


def physics_baseline(rows, mode="auto"):
    """log10 μ_phys per row and the description of the baseline."""
    out, used = [], set()
    for r in rows:
        calc, tlt, hop = _num(r.get("mu_calc")), _num(r.get("mu_tlt")), _num(r.get("mu_hop"))
        p = _num(r.get("p_tlt"))
        if p is None and _num(r.get("j_over_lambda")) is not None:
            p = p_from_ratio(_num(r.get("j_over_lambda")))
        val = None
        if mode in ("auto", "calc") and calc and calc > 0:
            val, how = math.log10(calc), "mu_calc"
        elif mode in ("auto", "consensus") and tlt and hop and tlt > 0 and hop > 0 and p is not None:
            val, how = p * math.log10(tlt) + (1 - p) * math.log10(hop), "consensus"
        elif mode in ("auto", "tlt") and tlt and tlt > 0:
            val, how = math.log10(tlt), "mu_tlt"
        elif mode in ("auto", "hop") and hop and hop > 0:
            val, how = math.log10(hop), "mu_hop"
        else:
            how = None
        out.append(val)
        if how:
            used.add(how)
    return out, ", ".join(sorted(used)) or "none"


def feature_columns(rows, cols, name_col, wanted=None):
    if wanted:
        miss = [c for c in wanted if c not in cols]
        if miss:
            raise ValueError(f"descriptor column(s) not in the table: {', '.join(miss)}")
        return list(wanted)
    feats = []
    for c in cols:
        if c == name_col or c.lower() in RESERVED:
            continue
        vals = [_num(r.get(c)) for r in rows]
        if sum(v is not None for v in vals) >= max(3, 0.8 * len(rows)):
            feats.append(c)
    return feats


# ----------------------------------------------------------------------------------------------
# Models (y = log10 μ_exp, z = log10 μ_phys, X = descriptors incl. z, standardized inside each fit)
# ----------------------------------------------------------------------------------------------
class Fit:
    def __init__(self, kind, mono=None):
        self.kind = kind
        self.p = {}
        self.mono = mono or {}           # {column of X: +1 / −1} sign constraints (ridge)

    # -- training
    def fit(self, z, X, y, s):
        w = 1.0 / np.maximum(s, 0.05) ** 2
        k = self.kind
        if k == "raw":
            pass
        elif k == "scale":
            self.p["b"] = float(np.sum(w * (y - z)) / np.sum(w))
        elif k == "linear":
            A = np.vstack([z, np.ones_like(z)]).T
            W = np.sqrt(w)
            a, b = np.linalg.lstsq(A * W[:, None], y * W, rcond=None)[0]
            self.p.update(a=float(a), b=float(b))
        elif k == "ridge":
            self._std(X)
            Xs = self._s(X)
            r = y - z
            best = None
            for alpha in (0.01, 0.03, 0.1, 0.3, 1.0, 3.0, 10.0, 30.0, 100.0):
                coef, b, H = self._ridge_mono(Xs, r, alpha)
                pred = Xs @ coef + b
                h = np.clip(np.diag(H), 0, 0.999)
                e = np.mean(((r - pred) / (1 - h)) ** 2)
                if best is None or e < best[0]:
                    best = (e, alpha, coef, b)
            _, alpha, coef, b = best
            self.p.update(alpha=alpha, w=coef.tolist(), b=float(b))
        elif k == "gp":
            self._std(X)
            Xs = self._s(X)
            r = y - z
            b = float(np.mean(r))
            d = Xs.shape[1]

            def nll(th):
                sf, ell, sn = math.exp(th[0]), np.exp(th[1:1 + d]), math.exp(th[-1])
                K = _kern(Xs, Xs, sf, ell) + np.diag(sn ** 2 + s ** 2)
                try:
                    L = np.linalg.cholesky(K)
                except np.linalg.LinAlgError:
                    return 1e10
                a = np.linalg.solve(L.T, np.linalg.solve(L, r - b))
                return float(0.5 * (r - b) @ a + np.sum(np.log(np.diag(L))))
            sd_r = max(float(np.std(r)), 0.05)
            th0 = np.array([math.log(sd_r)] + [0.0] * d + [math.log(0.1)])
            bnds = [(math.log(0.01), math.log(5.0))] + [(math.log(0.2), math.log(20.0))] * d + \
                [(math.log(0.01), math.log(2.0))]
            best = None
            for start in (th0, th0 + np.r_[0, [0.7] * d, 0], th0 + np.r_[0, [-0.5] * d, 0.5]):
                res = minimize(nll, np.clip(start, [lo for lo, _ in bnds], [hi for _, hi in bnds]),
                               method="L-BFGS-B", bounds=bnds)
                if best is None or res.fun < best.fun:
                    best = res
            th = best.x
            self.p.update(b=b, sf=float(math.exp(th[0])), ell=np.exp(th[1:1 + d]).tolist(),
                          sn=float(math.exp(th[-1])))
            self._train = (Xs, r, s)
        return self

    def _std(self, X):
        self.mu_x = X.mean(0)
        self.sd_x = np.where(X.std(0) > 1e-12, X.std(0), 1.0)

    def _s(self, X):
        return (X - self.mu_x) / self.sd_x

    def _ridge_mono(self, Xs, r, alpha):
        """ridge with sign constraints: columns whose coefficient has the wrong sign are dropped (coefficient 0)."""
        active = list(range(Xs.shape[1]))
        while True:
            coef_a, b, H = self._ridge(Xs[:, active], r, alpha)
            bad = [c for c, w in zip(active, coef_a) if self.mono.get(c, 0) * w < 0]
            if not bad:
                coef = np.zeros(Xs.shape[1])
                coef[active] = coef_a
                return coef, b, H
            worst = max(bad, key=lambda c: abs(coef_a[active.index(c)]))
            active.remove(worst)

    @staticmethod
    def _ridge(Xs, r, alpha):
        n, d = Xs.shape
        A = np.hstack([Xs, np.ones((n, 1))])
        P = np.eye(d + 1) * alpha
        P[-1, -1] = 0.0
        M = np.linalg.solve(A.T @ A + P, A.T)
        sol = M @ r
        return sol[:-1], sol[-1], A @ M

    # -- prediction: mean and (gp) σ in log10
    def predict(self, z, X):
        k = self.kind
        if k == "raw":
            return z.copy(), None
        if k == "scale":
            return z + self.p["b"], None
        if k == "linear":
            return self.p["a"] * z + self.p["b"], None
        if k == "ridge":
            return z + self._s(X) @ np.array(self.p["w"]) + self.p["b"], None
        Xs_t, r, s = self._train
        Xs = self._s(X)
        sf, ell, sn, b = self.p["sf"], np.array(self.p["ell"]), self.p["sn"], self.p["b"]
        K = _kern(Xs_t, Xs_t, sf, ell) + np.diag(sn ** 2 + s ** 2)
        Ks = _kern(Xs, Xs_t, sf, ell)
        L = np.linalg.cholesky(K)
        a = np.linalg.solve(L.T, np.linalg.solve(L, r - b))
        mean = z + b + Ks @ a
        v = np.linalg.solve(L, Ks.T)
        var = np.maximum(sf ** 2 - np.sum(v * v, axis=0), 0.0) + sn ** 2
        return mean, np.sqrt(var)

    def describe(self, feats):
        k, p = self.kind, self.p
        if k == "raw":
            return "log μ = log μ_phys"
        if k == "scale":
            return f"log μ = log μ_phys {p['b']:+.3f} (factor {10 ** p['b']:.2f})"
        if k == "linear":
            return f"log μ = {p['a']:.3f}·log μ_phys {p['b']:+.3f}"
        names = ["log μ_phys"] + list(feats)
        if k == "ridge":
            terms = " ".join(f"{w:+.3f}·{n}*" for w, n in zip(p["w"], names))
            return f"log μ = log μ_phys {p['b']:+.3f} {terms}  (* standardized; ridge α = {p['alpha']:g})"
        rel = [1.0 / l for l in p["ell"]]
        order = sorted(zip(rel, names), reverse=True)
        return (f"log μ = log μ_phys {p['b']:+.3f} + GP (amplitude {p['sf']:.2f}, noise {p['sn']:.2f}); relevance "
                + ", ".join(f"{n} {v:.2f}" for v, n in order))


def _kern(A, B, sf, ell):
    d = (A[:, None, :] - B[None, :, :]) / ell
    return sf ** 2 * np.exp(-0.5 * np.sum(d * d, axis=-1))


# ----------------------------------------------------------------------------------------------
# Cross-validation, intervals, selection
# ----------------------------------------------------------------------------------------------
def metrics(y, yhat):
    e = yhat - y
    rho = float(spearmanr(y, yhat).correlation) if len(y) > 2 and np.std(yhat) > 0 else float("nan")
    ae = np.abs(e)
    return dict(mae=float(np.mean(ae)), rmse=float(np.sqrt(np.mean(e ** 2))), bias=float(np.mean(e)),
                max=float(np.max(ae)), spearman=rho, within2=float(np.mean(ae <= math.log10(2))),
                within3=float(np.mean(ae <= math.log10(3))), within10=float(np.mean(ae <= 1.0)),
                se_rmse=float(np.std(e ** 2) / max(1, math.sqrt(len(e))) / max(2 * math.sqrt(np.mean(e ** 2)), 1e-9)))


def _impute(train, *others):
    """Fit descriptor means on this fold only, never on its validation rows."""
    count = np.isfinite(train).sum(axis=0)
    means = np.nansum(train, axis=0) / np.maximum(count, 1)
    return tuple(np.where(np.isnan(values), means, values) for values in (train, *others))


def group_cv(kind, z, X, y, s, groups, mono=None):
    """leave-one-group-out predictions (every material of a group predicted by a model trained on the other groups)."""
    g = np.asarray(groups)
    pred = np.zeros(len(y))
    for u in sorted(set(g.tolist())):
        m = g != u
        train, valid = _impute(X[m], X[~m])
        f = Fit(kind, mono).fit(z[m], train, y[m], s[m])
        pred[~m] = f.predict(z[~m], valid)[0]
    return pred


def loo(kind, z, X, y, s, z_new, X_new, mono=None):
    """leave-one-out: predictions at the left-out points and, from every fold, at the new points."""
    n = len(y)
    pred = np.zeros(n)
    sig = np.full(n, np.nan)
    new = np.zeros((n, len(z_new)))
    for i in range(n):
        m = np.ones(n, bool)
        m[i] = False
        train, valid, future = _impute(X[m], X[i:i + 1], X_new)
        f = Fit(kind, mono).fit(z[m], train, y[m], s[m])
        p, sd = f.predict(z[i:i + 1], valid)
        pred[i] = p[0]
        if sd is not None:
            sig[i] = sd[0]
        if len(z_new):
            new[i] = f.predict(z_new, future)[0]
    return pred, sig, new


def jackknife_plus(new_preds, resid, alpha):
    """intervals [lo, hi] for every new point from the LOO models (Barber et al., Ann. Stat. 2021)."""
    n = len(resid)
    k_lo = int(math.floor(alpha * (n + 1)))
    k_hi = int(math.ceil((1 - alpha) * (n + 1)))
    lo, hi = [], []
    for j in range(new_preds.shape[1]):
        a = np.sort(new_preds[:, j] - resid)
        b = np.sort(new_preds[:, j] + resid)
        lo.append(a[max(k_lo - 1, 0)] if k_lo >= 1 else -np.inf)
        hi.append(b[min(k_hi - 1, n - 1)] if k_hi <= n else np.inf)
    return np.array(lo), np.array(hi)


def loo_coverage(pred, y, alpha):
    """fraction of left-out points inside pred ± (1−α) quantile of the other residuals."""
    R = np.abs(y - pred)
    n = len(y)
    hit = 0
    for i in range(n):
        o = np.delete(R, i)
        k = min(int(math.ceil((1 - alpha) * n)), len(o))
        q = np.sort(o)[k - 1]
        hit += R[i] <= q
    return hit / n


def select(results, order, key="loo"):
    """simplest model within one standard error of the lowest cross-validated RMSE (key: loo or group_cv)."""
    best = min(results.values(), key=lambda r: r[key]["rmse"])
    lim = best[key]["rmse"] + best[key]["se_rmse"]
    for k in order:
        if k in results and results[k][key]["rmse"] <= lim:
            return k
    return min(results, key=lambda k: results[k][key]["rmse"])


GROUP_COLS = ("group", "family", "scaffold")
W_SLOPE = ("linear model has slope {a:.2f} ≤ 0 (it would invert the ranking of the physics model): not selected; "
           "check outliers (e.g. thin-film values in a single-crystal set) and the measured values")
W_GROUPS = "--cv group: {n} families ({g})"
W_NOGROUP = "--cv group needs a column group (or family / scaffold) with at least two families: leave-one-out used"


def parse_monotone(spec, feats):
    """'D_eff:+,sigma_over_J:-' → {column of X: sign} (column 0 of X is log μ_phys)."""
    out = {}
    for part in (spec or "").replace(";", ",").split(","):
        if not part.strip():
            continue
        name, _, sg = part.strip().rpartition(":")
        if not name or sg not in ("+", "-"):
            raise ValueError(f"--monotone {part}: use name:+ or name:-")
        if name not in feats:
            raise ValueError(f"--monotone: {name} is not a descriptor column ({', '.join(feats) or 'none'})")
        out[1 + feats.index(name)] = 1 if sg == "+" else -1
    return out


def run(table, features=None, baseline="auto", models=None, coverage=0.8, log=print, cv="loo", monotone=""):
    rows, cols, name_col = read_table(table)
    zb, how = physics_baseline(rows, baseline)
    log(_t(W_BASE).format(b=how))

    train, new = [], []
    for i, r in enumerate(rows):
        if zb[i] is None:
            continue
        y = _num(r.get("mu_exp"))
        (train if (y is not None and y > 0) else new).append(i)
    if len(train) < 2:
        raise ValueError("need at least two materials with both a measured and a computed mobility")

    feats = feature_columns([rows[i] for i in train], cols, name_col, features)

    def xmat(idx):
        X = []
        for i in idx:
            row = [zb[i]]
            for c in feats:
                v = _num(rows[i].get(c))
                row.append(np.nan if v is None else v)
            X.append(row)
        X = np.array(X, float).reshape(len(idx), 1 + len(feats))
        return X
    Xraw, Xfuture = xmat(train), xmat(new)
    Xt, Xn = _impute(Xraw, Xfuture)
    zt = Xt[:, 0].copy()
    zn = Xn[:, 0].copy() if len(Xn) else np.zeros(0)
    yt = np.array([math.log10(_num(rows[i]["mu_exp"])) for i in train])
    st = []
    for i in train:
        sd = _num(rows[i].get("mu_exp_sd"))
        st.append(sd / (_num(rows[i]["mu_exp"]) * LN10) if sd else DEFAULT_SD_LOG)
    st = np.array(st)
    n = len(train)
    wanted = list(models or MODELS)
    if set(wanted) - set(MODELS):
        raise ValueError(f"ml-calib: {wanted}")
    allowed = [k for k in wanted if n >= MIN_N[k]]
    if len(allowed) < len(wanted):
        log(_t(W_FEW).format(n=n))
    if not feats and any(k in allowed for k in ("ridge", "gp")):
        log(_t(W_NOFEAT))
    alpha = 1 - coverage
    mono = parse_monotone(monotone, feats)
    gcol = next((c for c in cols if c.lower() in GROUP_COLS), None)
    groups = [str(rows[i].get(gcol) or rows[i][name_col]) for i in train] if gcol else None
    if cv == "group" and (not groups or len(set(groups)) < 2):
        log(_t(W_NOGROUP))
        cv = "loo"
    elif cv == "group":
        from collections import Counter
        cnt = Counter(groups)
        log(_t(W_GROUPS).format(n=len(cnt), g=", ".join(f"{k} {v}" for k, v in cnt.most_common())))
    res = {}
    for k in dict.fromkeys(["raw", *allowed]):
        pred, sig, newp = loo(k, zt, Xraw, yt, st, zn, Xfuture, mono)
        full = Fit(k, mono).fit(zt, Xt, yt, st)
        m = metrics(yt, pred)
        r = dict(loo=m, formula=full.describe(feats), params=_jsonable(full.p), loo_pred=pred.tolist(),
                 loo_coverage=loo_coverage(pred, yt, alpha))
        if cv == "group":
            gp_ = group_cv(k, zt, Xraw, yt, st, groups, mono)
            r["group_cv"] = metrics(yt, gp_)
            r["group_pred"] = gp_.tolist()
        if k == "gp":
            zsc = np.abs(yt - pred) / sig
            from scipy.stats import norm
            r["gp_coverage"] = float(np.mean(zsc <= norm.ppf(0.5 + coverage / 2)))
        if len(zn):
            mean_full, sd_full = full.predict(zn, Xn)
            lo, hi = jackknife_plus(newp, np.abs(yt - pred), alpha)
            r["new"] = dict(mean=mean_full.tolist(), lo=lo.tolist(), hi=hi.tolist(),
                            gp_sd=(sd_full.tolist() if sd_full is not None else None))
        r["_fit"] = full
        res[k] = r
    order = [k for k in MODELS if k in allowed]
    if "linear" in res and res["linear"]["params"].get("a", 1.0) <= 0:      # v2.14: a slope ≤ 0 inverts the ranking
        res["linear"]["unphysical"] = True
        log(_t(W_SLOPE).format(a=res["linear"]["params"]["a"]))
        order = [k for k in order if k != "linear"]
    order = order or ["raw"]
    sel = select({k: res[k] for k in order}, order, "group_cv" if cv == "group" else "loo")
    fitsel = res[sel].pop("_fit")
    for v in res.values():
        v.pop("_fit", None)
    rep = dict(table=str(table), interval_method="jackknife+", baseline=how, features=feats, n_train=n, n_new=len(new), coverage=coverage,
               models=res, selected=sel, cv=cv, monotone=monotone or "",
               groups=groups if cv == "group" else None,
               train=[dict(name=rows[i][name_col], mu_exp=10 ** yt[k], mu_phys=10 ** zt[k],
                           mu_loo=10 ** res[sel]["loo_pred"][k]) for k, i in enumerate(train)],
               predictions=[])
    if len(zn):
        nw = res[sel]["new"]
        for k, i in enumerate(new):
            rep["predictions"].append(dict(name=rows[i][name_col], mu_phys=10 ** zn[k], mu_pred=10 ** nw["mean"][k],
                                           lo=10 ** nw["lo"][k] if np.isfinite(nw["lo"][k]) else None,
                                           hi=10 ** nw["hi"][k] if np.isfinite(nw["hi"][k]) else None,
                                           gp_factor=(10 ** nw["gp_sd"][k] if nw.get("gp_sd") else None)))
    rep["_model"] = dict(kind=sel, params=_jsonable(fitsel.p), features=feats, baseline=baseline,
                         mu_x=_jsonable(getattr(fitsel, "mu_x", None)), sd_x=_jsonable(getattr(fitsel, "sd_x", None)),
                         train=dict(X=Xt.tolist(), r=(yt - zt).tolist(), s=st.tolist()) if sel == "gp" else None,
                         loo_resid=np.abs(yt - np.array(res[sel]["loo_pred"])).tolist(), coverage=coverage)
    return rep


def _jsonable(v):
    if v is None:
        return None
    if isinstance(v, np.ndarray):
        return v.tolist()
    if isinstance(v, dict):
        return {k: _jsonable(x) for k, x in v.items()}
    if isinstance(v, (np.floating, np.integer)):
        return v.item()
    return v


# ----------------------------------------------------------------------------------------------
# Saved model applied to new materials
# ----------------------------------------------------------------------------------------------
def load_model(path):
    m = json.loads(Path(path).read_text(encoding="utf-8"))
    return m.get("model", m)


def apply_model(model, table):
    rows, cols, name_col = read_table(table)
    zb, how = physics_baseline(rows, model.get("baseline", "auto"))
    f = Fit(model["kind"])
    f.p = model["params"]
    if model.get("mu_x") is not None:
        f.mu_x, f.sd_x = np.array(model["mu_x"]), np.array(model["sd_x"])
    if model["kind"] == "gp":
        tr = model["train"]
        f._train = (f._s(np.array(tr["X"])), np.array(tr["r"]), np.array(tr["s"]))
    R = np.array(model["loo_resid"])
    alpha = 1 - model.get("coverage", 0.8)
    k = min(int(math.ceil((1 - alpha) * (len(R) + 1))), len(R))
    q = float(np.sort(R)[k - 1])
    out = []
    for i, r in enumerate(rows):
        if zb[i] is None:
            continue
        x = [zb[i]] + [(_num(r.get(c)) if _num(r.get(c)) is not None else
                        (model["mu_x"][j + 1] if model.get("mu_x") else 0.0)) for j, c in enumerate(model["features"])]
        X = np.array([x])
        mean, sd = f.predict(X[:, 0], X)
        out.append(dict(name=r[name_col], interval_method="loo_residual_quantile", mu_phys=10 ** zb[i], mu_pred=10 ** mean[0], lo=10 ** (mean[0] - q),
                        hi=10 ** (mean[0] + q), gp_factor=(10 ** sd[0] if sd is not None else None)))
    return out, how, q


def write_csv(rep, path):
    with open(path, "w", newline="", encoding="utf-8") as fh:
        w = csv.writer(fh)
        w.writerow(["name", "set", "mu_exp", "mu_phys", "mu_model", "lo", "hi"])
        for r in rep["train"]:
            w.writerow([r["name"], "train (LOO)", f"{r['mu_exp']:.4g}", f"{r['mu_phys']:.4g}", f"{r['mu_loo']:.4g}",
                        "", ""])
        for r in rep["predictions"]:
            w.writerow([r["name"], "prediction", "", f"{r['mu_phys']:.4g}", f"{r['mu_pred']:.4g}",
                        f"{r['lo']:.4g}" if r["lo"] else "", f"{r['hi']:.4g}" if r["hi"] else ""])


def plot(rep, path):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    tr = rep["train"]
    ye = np.array([r["mu_exp"] for r in tr])
    yp = np.array([r["mu_phys"] for r in tr])
    yl = np.array([r["mu_loo"] for r in tr])
    fig, ax = plt.subplots(figsize=(5.2, 4.8))
    allv = np.r_[ye, yp, yl]
    lo, hi = allv.min() / 3, allv.max() * 3
    xx = np.array([lo, hi])
    ax.plot(xx, xx, "k-", lw=0.8)
    ax.fill_between(xx, xx / 3, xx * 3, color="0.9", zorder=0)
    ax.loglog(ye, yp, "o", mfc="none", color="0.55", label="physics model")
    ax.loglog(ye, yl, "o", color="C0", label=f"{rep['selected']} (leave-one-out)")
    for r in tr:
        ax.annotate(r["name"], (r["mu_exp"], r["mu_loo"]), fontsize=6, xytext=(3, 2), textcoords="offset points")
    m0, m1 = rep["models"]["raw"]["loo"], rep["models"][rep["selected"]]["loo"]
    ax.set_xlabel("measured μ / cm² V⁻¹ s⁻¹")
    ax.set_ylabel("predicted μ / cm² V⁻¹ s⁻¹")
    ax.set_title(f"MAE(log) {m0['mae']:.2f} → {m1['mae']:.2f}; within ×3: {m0['within3']:.0%} → {m1['within3']:.0%}",
                 fontsize=9)
    ax.set_xlim(lo, hi)
    ax.set_ylim(lo, hi)
    ax.legend(fontsize=8, loc="upper left")
    fig.tight_layout()
    fig.savefig(path, dpi=200)
    plt.close(fig)
