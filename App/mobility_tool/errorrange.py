# -*- coding: utf-8 -*-
"""Error range printed with every film mobility (film-network, film-kmc, film-uq, film-ensemble).

Two errors are kept apart:

1. numerical error, a 95 % range of ln μ made of independent parts added in quadrature:
   - σ of the site energies is estimated from the N molecules of one MD box. Its interval follows from the χ²
     distribution with the effective number of molecules N² / Σ_ij ρ_ij², ρ the fitted spatial correlation. The effect
     on μ is solved, not taken from a formula: the same random networks with their energies stretched to both limits;
   - scatter between the random networks (Student t of ln μ); for a single film the scatter between random films of the
     same size, i.e. its network with energies drawn anew (shuffling the computed energies would keep the deepest
     sites and give a scatter several times too small);
   - if the box size is not converged, the distance to the large-system value, on that side only;
2. deviation from experiment: known for four hole transporters only, always quoted separately and never as part of 1.

Differences between independently prepared films are not part of 1: film-ensemble measures them.
μ itself is never changed by this module."""
import math

import numpy as np

from .mobility import KB_EV

LEVEL = 0.95
SOLVE_SITES = 2500          # the stretched energies are solved on networks up to this size (seconds)
FILM_DRAWS = 12             # random films of the size of the computed one (film-kmc)
SIGMA_KT_MAX = 5.0          # same limit as grade C of film-uq
SPAN_MAX = 10.0             # high / low of the numerical range above which only the order of magnitude counts


# ---------------------------------------------------------------------------------------------- σ
def effective_number(pos, box, a, xi):
    """Independent samples behind a variance estimated from correlated site energies: N² / Σ_ij ρ_ij²."""
    pos = np.asarray(pos, float)
    n = len(pos)
    if n < 2 or a <= 0:
        return float(n)
    from scipy.spatial import cKDTree
    per = [k for k in range(3) if box[k] is not None]
    rmax = 5.0 * xi                                                # ρ² < 5e-5 beyond
    shifts = [np.zeros(3)]
    if per:
        import itertools
        B = np.array([box[k] for k in per], float)
        h = 1 / np.linalg.norm(np.linalg.pinv(B), axis=0)          # distances between the cell faces
        rmax = min(rmax, float(h.min()))
        shifts = [np.array(c) @ B for c in itertools.product((-1, 0, 1), repeat=len(per))]
    tree, total = cKDTree(pos), 0.0
    for s in shifts:
        d = tree.sparse_distance_matrix(cKDTree(pos + s), rmax, output_type="coo_matrix").data
        d = d[d > 1e-9]
        total += float(np.sum((a * np.exp(-d / xi)) ** 2))
    return float(n / (1 + total / n))


def sigma_interval(sigma, n_eff):
    """95 % interval of σ from the χ² distribution; None with fewer than three independent molecules."""
    if not n_eff or n_eff < 3 or not sigma > 0:
        return None
    from scipy.stats import chi2
    f = n_eff - 1
    q = (1 - LEVEL) / 2
    return [float(sigma * math.sqrt(f / chi2.ppf(1 - q, f))), float(sigma * math.sqrt(f / chi2.ppf(q, f)))]


def sigma_part(net, box, a, xi, stats):
    """{res: {sigma, low, high, n, n_eff}} of the film, or None when no species has an interval."""
    res = np.array(net["res"])
    out = {}
    for s, st in stats.items():
        ne = effective_number(net["pos"][res == s], box, a, xi)
        ci = sigma_interval(st["sigma"], ne)
        if ci:
            out[s] = {"sigma_eV": float(st["sigma"]), "low_eV": ci[0], "high_eV": ci[1], "n": int(st["n"]), "n_eff": ne}
    return out or None


def stretched(net, species, which):
    """The same network with the energies of every species stretched around their mean to the lower or upper σ."""
    res = np.array(net["res"])
    eps = net["eps"].copy()
    for s, d in species.items():
        m = res == s
        c = eps[m].mean()
        eps[m] = c + (eps[m] - c) * d[which] / d["sigma_eV"]
    return dict(net, eps=eps)


def solve_size(sizes, sites, periodic):
    """Supercell on which the stretched energies are solved: the largest one up to SOLVE_SITES, else the smallest."""
    ok = [n for n in sizes if sites * n ** periodic <= SOLVE_SITES]
    return max(ok) if ok else min(sizes)


def sensitivity(solve, net, species):
    """[ln μ(σ_low) − ln μ, ln μ(σ_high) − ln μ] of one network; solve(net) → μ."""
    m0 = solve(net)
    v = [solve(stretched(net, species, k)) for k in ("low_eV", "high_eV")]
    if not (m0 > 0 and min(v) > 0):
        return None
    return [math.log(x / m0) for x in v]


# ---------------------------------------------------------------------------------------------- range
def _combine(mu, dsig, half, drift):
    """Quadrature of the parts in ln μ: dsig = (shift at σ_low, shift at σ_high), half = scatter, drift = signed."""
    up = max([0.0, *(dsig or ())])
    dn = -min([0.0, *(dsig or ())])
    h, d = half or 0.0, drift or 0.0
    lo = math.sqrt(dn ** 2 + h ** 2 + min(d, 0.0) ** 2)
    hi = math.sqrt(up ** 2 + h ** 2 + max(d, 0.0) ** 2)
    return {"level": LEVEL, "mu": float(mu), "low": float(mu * math.exp(-lo)), "high": float(mu * math.exp(hi)),
            "factor_low": math.exp(lo), "factor_high": math.exp(hi)}


def _sigma_dict(species, dsig, how):
    if not species or dsig is None:
        return None
    return {"species": species, "method": how, "factor_low": math.exp(-min(0.0, *dsig)),
            "factor_high": math.exp(max(0.0, *dsig))}


def _reasons(out, sigma_kT, extra):
    r = [["disorder", float(sigma_kT)]] if sigma_kT >= SIGMA_KT_MAX else []
    r += extra
    span = out["high"] / out["low"]
    if span > SPAN_MAX:
        r.append(["wide", float(span)])
    out["sigma_kT"] = float(sigma_kT)
    out["reasons"] = r
    out["order_of_magnitude"] = bool(r)
    out["not_included"] = ["independent films", "deviation from experiment"]
    return out


def network(res):
    """Range of a film-network carrier result (its JSON). Uses res["sigma_error"] of stochnet.size_scan; results of
    older versions without it get the Gaussian-disorder estimate exp[−(2σ/3kT)²]."""
    from scipy.stats import t
    last = res["sizes"][-1]
    mu, T = float(last["mu"]), float(res["T"])
    se = res.get("sigma_error")
    if se:
        species, dsig, how = se["species"], se["ln_shift"], "solved"
    else:
        species = {}
        for s, st in res["species"].items():
            ci = sigma_interval(st["sigma"], st["n"])
            if ci:
                species[s] = {"sigma_eV": st["sigma"], "low_eV": ci[0], "high_eV": ci[1], "n": st["n"], "n_eff": st["n"]}
        dsig, how = None, "gdm"
        if species:
            d = max(species.values(), key=lambda x: x["sigma_eV"])
            c = (2 / (3 * KB_EV * T)) ** 2
            dsig = [c * (d["sigma_eV"] ** 2 - d[k] ** 2) for k in ("low_eV", "high_eV")]
    v = np.log([x for x in last.get("mu_all", []) if x > 0])
    half = float(t.ppf((1 + LEVEL) / 2, len(v) - 1) * v.std(ddof=1) / math.sqrt(len(v))) if len(v) > 1 else None
    drift = None
    if not res.get("converged") and len(res["sizes"]) > 1:
        target = res.get("mu_inf") or mu
        prev = float(res["sizes"][-2]["mu"])
        # the fit in 1/L can turn negative or jump with noisy sizes: keep it within one more step of the last change
        step = abs(math.log(mu / prev))
        drift = float(np.clip(math.log(target / mu), -step, step))
    out = _combine(mu, dsig, half, drift)
    out["parts"] = {"sigma": _sigma_dict(species, dsig, how),
                    "networks": {"n": int(len(v)), "factor": None if half is None else math.exp(half)},
                    "size": None if not drift else {"mu": float(mu * math.exp(drift)), "ln_shift": drift}}
    sk = max(st["sigma"] for st in res["species"].values()) / (KB_EV * T)
    extra = [] if res.get("converged") else [["size", None]]
    if len(v) < 2:
        extra.append(["networks", None])
    return _reasons(out, sk, extra)


def film(r, net, box, T, solve):
    """Range of the direct solution of one film (film-kmc, energies averaged over the frames)."""
    from scipy.stats import t
    from . import stochnet as SN
    z, stats = SN.standardized(net)
    a, xi = SN.fit_correlation(*SN.correlation(net["pos"], z, box))
    species = sigma_part(net, box, a, xi, stats)
    dsig = sensitivity(solve, net, species) if species else None
    rng = np.random.default_rng(1)
    draws = FILM_DRAWS if len(net["eps"]) <= SOLVE_SITES else 5
    sh = [solve(SN.realize(net, box, 1, a, xi, stats, rng, "keep")[0]) for _ in range(draws)]
    sh = np.log([x for x in sh if x > 0])
    m = len(sh)
    half = float(t.ppf((1 + LEVEL) / 2, m - 1) * sh.std(ddof=1) * math.sqrt(1 + 1 / m)) if m > 1 else None
    rep = r.get("mu_report") or {}
    mu = float(r["mu_inplane"])
    ex = rep.get("extrapolated")
    drift = math.log(ex / mu) if ex and ex > 0 and mu > 0 and not rep.get("converged") else None
    out = _combine(mu, dsig, half, drift)
    out["parts"] = {"sigma": _sigma_dict(species, dsig, "solved"),
                    "arrangement": {"n_sites": int(len(net["eps"])), "factor": None if half is None else math.exp(half)},
                    "size": None if drift is None else {"mu": float(ex), "ln_shift": drift}}
    extra = [] if rep.get("converged", True) else [["film", float(r["n_eff_sites"])]]
    return _reasons(out, r["sigma_eV"] / (KB_EV * T), extra)


def ensemble(mu, ci, n, grades_c):
    """Range between independent films (film-ensemble); the spread of σ and networks is already in it."""
    why = [["morph", None]] if grades_c else []
    if ci and ci[1] / ci[0] > SPAN_MAX:
        why.append(["ens_wide", float(ci[1] / ci[0])])
    return {"level": LEVEL, "mu": mu, "low": ci[0] if ci else None, "high": ci[1] if ci else None, "films": n,
            "reasons": why, "order_of_magnitude": bool(why), "not_included": ["deviation from experiment"]}


# ---------------------------------------------------------------------------------------------- text
def why(e, say):
    return say("sep").join(say("why_" + k, x=x) if x is not None else say("why_" + k) for k, x in e["reasons"])


def warning(e, say, car=None):
    """Hard system (disorder, wide range) or a calculation that can still be completed: both count as orders of
    magnitude, the advice differs."""
    hard = any(k in ("disorder", "wide", "ens_wide", "morph") for k, _ in e["reasons"])
    key = "order" if hard else "unfinished"
    return say(key, why=why(e, say)) if car is None else say("g_" + key, car=car, why=why(e, say))


def _experiment(e, carrier, say):
    out = [say("exp_hole", list=say("checked")) if carrier == "hole" else say("exp_electron")]
    if carrier == "hole" and e.get("sigma_kT", 0) >= SIGMA_KT_MAX:
        out.append(say("exp_like"))
    return out


def lines(e, carrier, fields=False):
    """The block printed under a mobility."""
    from ._errorrange_text import msg as say
    if "films" in e:
        out = [say("ens_head", n=e["films"], mu=e["mu"])]
        out.append(say("ens_one") if e["low"] is None else say(
            "ens_range", low=e["low"], high=e["high"], fl=e["mu"] / e["low"], fh=e["high"] / e["mu"]))
        if e["low"] is not None:
            out.append(say("scope_ens"))
    else:
        out = [say("head", mu=e["mu"], low=e["low"], high=e["high"], fl=e["factor_low"], fh=e["factor_high"])]
        p = e["parts"]
        s = p["sigma"]
        if s:
            who = say("sep").join(say("p_sigma_one", res=k, s=1000 * d["sigma_eV"], lo=1000 * d["low_eV"],
                                      hi=1000 * d["high_eV"]) for k, d in s["species"].items())
            out.append(say("p_sigma", n=sum(d["n"] for d in s["species"].values()), who=who, fl=s["factor_low"],
                           fh=s["factor_high"]))
            if s["method"] == "gdm":
                out.append(say("p_gdm"))
        else:
            out.append(say("p_sigma_none"))
        if "networks" in p:
            q = p["networks"]
            out.append(say("p_net", n=q["n"], f=q["factor"]) if q["factor"] else say("p_net_none"))
        elif p["arrangement"]["factor"]:
            out.append(say("p_shuffle", n=p["arrangement"]["n_sites"], f=p["arrangement"]["factor"]))
        if p["size"]:
            out.append(say("p_size", side=say("side_low" if p["size"]["ln_shift"] < 0 else "side_high"),
                           mu=p["size"]["mu"]))
        out.append(say("scope"))
        if fields:
            out.append(say("field"))
    if e["order_of_magnitude"]:
        out.append(warning(e, say))
    return out + _experiment(e, carrier, say)


def show(e, carrier, fields=False):
    print("\n".join(lines(e, carrier, fields)))


def cell(e, mu=None):
    """low – high for a table of the interface; mu: value at a field, with the zero-field factors."""
    if not e or e.get("low") is None:
        return "—"
    if mu is None:
        return f"{e['low']:.2e} – {e['high']:.2e}"
    return f"{mu / e['factor_low']:.2e} – {mu * e['factor_high']:.2e}"


def banner(e, carrier):
    """(text, warn) for the coloured lines above a result in the interface."""
    from ._errorrange_text import gui_msg as say
    out = []
    if e.get("low") is not None:
        out.append(say("g_banner", car=say(carrier), mu=e["mu"], low=e["low"], high=e["high"]))
    if e["order_of_magnitude"]:
        out.append(warning(e, say, say(carrier)))
    out += [x.strip() for x in _experiment(e, carrier, say)]
    return "\n".join(out), e["order_of_magnitude"]
