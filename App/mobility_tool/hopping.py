"""Hopping mobility with dynamic (thermal) coupling disorder — the regime of weakly coupled emitters (2|V|/λ ≪ 1).

When the couplings fluctuate faster than a hop but slower than the nuclear motion that sets the Franck–Condon factor
(non-Condon, fast-modulation limit: Troisi, Orlandi, Anthony, Chem. Mater. 17, 5024 (2005); Nan, Wang, Shuai, PCCP 11,
9541 (2009)), the hopping rate is the golden-rule rate with the mean squared coupling:

    k_ij = (2π/ħ) ⟨V_ij²⟩ FC(ΔG = 0),   ⟨V²⟩ = ⟨V⟩² + σ_V²

so thermal disorder raises the hopping mobility (σ_V can exceed |⟨V⟩| for slipped contacts, where ⟨V⟩ ≈ 0 by
symmetry but the rate is not). FC: Marcus (classical), Marcus–Levich–Jortner (one effective quantum mode ħω,
S = λ_q/ħω) or the full FGR line shape from the normal modes (tunneling.FGRRate).

Inputs: ⟨V⟩ and σ_V per dimer group and temperature, the first table of every ceds mc / md / traj result csv
(T_K, group, carrier, V_mean_meV, sigma_meV), or a plain table (group, hole, electron[, sigma_hole, sigma_electron]).
Mobility: zero-field tensor on the full crystal graph (all molecules of the cell, homogenized random walk, exact for
equivalent sites, kmc.analytic_equivalent_sites), with a KMC check on request.
"""
import csv

import numpy as np

from .kmc import KB_EV, rate_jortner, rate_marcus

CARRIERS = ("hole", "electron")


def read_stats(path):
    """{T: {gid: {carrier: (mean meV, sigma meV)}}} from a ceds result csv, or {None: {...}} from a plain table."""
    out = {}
    with open(path, encoding="utf-8-sig", errors="ignore") as fh:
        rows = list(csv.reader(fh))
    if not rows:
        raise ValueError(f"{path}: empty")
    head = [h.strip() for h in rows[0]]
    if "V_mean_meV" in head and "group" in head:
        ix = {k: head.index(k) for k in ("T_K", "group", "carrier", "V_mean_meV", "sigma_meV")}
        for r in rows[1:]:
            if not r or not r[0].strip():
                break                                       # end of the first section
            try:
                T, g = float(r[ix["T_K"]]), int(float(r[ix["group"]]))
                out.setdefault(T, {}).setdefault(g, {})[r[ix["carrier"]].strip()] = (
                    float(r[ix["V_mean_meV"]]), float(r[ix["sigma_meV"]] or 0.0))
            except (ValueError, IndexError):
                continue
        return out
    low = [h.lower() for h in head]
    gi = next((k for k, h in enumerate(low) if h in ("group", "gid", "g", "id")), 0)
    tab = {}
    for r in rows[1:]:
        if not r or not r[0].strip():
            continue
        try:
            g = int(float(r[gi]))
        except ValueError:
            continue
        d = {}
        for c in CARRIERS:
            try:
                m = float(r[low.index(c)])
            except (ValueError, IndexError):
                continue
            s = 0.0
            for key in (f"sigma_{c}", f"std_{c}", f"sigma_{c[0]}"):
                if key in low and r[low.index(key)].strip():
                    s = float(r[low.index(key)])
            d[c] = (m, s)
        tab[g] = d
    out[None] = tab
    return out


class RateModel:
    """k/V² (s⁻¹ eV⁻²) at ΔG = 0 for one temperature."""

    def __init__(self, model, lam, T, hw=0.17, lam_out=0.0, modes=None, classical_below=0.0, f_classical=0.3):
        """lam: intramolecular λ (eV); lam_out: outer-sphere λ. MLJ: quantum mode ħω carries (1 − f_classical) λ,
        the low-frequency modes (f_classical λ) and lam_out are classical (with ≈ 0 classical λ the 0–0 line is a
        δ-function and MLJ is meaningless)."""
        self.model, self.T = model, float(T)
        self.lam = float(lam) + float(lam_out)
        if model == "marcus":
            self.c0 = float(rate_marcus(1.0, self.lam, 0.0, T))
        elif model == "mlj":
            lo = max(f_classical * float(lam) + lam_out, 1e-3)
            self.c0 = float(rate_jortner(1.0, max(self.lam - lo, 0.0), lo, 0.0, T, hw))
        elif model == "fgr":
            from .tunneling import FGRRate
            if not modes:
                raise ValueError("model 'fgr' needs the normal modes (ω, S)")
            f = FGRRate(modes, T, lam_cl=lam_out, classical_below_cm=classical_below)
            self.lam = f.lam
            self.c0 = float(f.k_over_v2(0.0))
        else:
            raise ValueError(f"unknown rate model {model!r} (marcus / mlj / fgr)")
        self.marcus_c0 = float(rate_marcus(1.0, self.lam, 0.0, T))

    def __call__(self, v2_ev2):
        return self.c0 * np.asarray(v2_ev2, float)


def homogenized_tensor(n_sites, edges):
    """Zero-field mobility tensor (cm² V⁻¹ s⁻¹ · kT) of a periodic graph of equivalent sites with rate k per directed
    edge (i, j, r_ij Å, k): solve Σ_j k_ij (r_ij + χ_j − χ_i) = 0, D = (1/2n) Σ k u uᵀ. Returns D (cm² s⁻¹)."""
    n = int(n_sites)
    L = np.zeros((n, n))
    b = np.zeros((n, 3))
    E = [(int(i), int(j), np.asarray(v, float) * 1e-8, float(k)) for i, j, v, k in edges]
    for i, j, vc, k in E:
        b[i] += k * vc
        L[i, i] -= k
        L[i, j] += k
    chi = np.linalg.lstsq(L, -b, rcond=None)[0]
    D = np.zeros((3, 3))
    for i, j, vc, k in E:
        u = vc + chi[j] - chi[i]
        D += 0.5 * k * np.outer(u, u)
    return D / n


def crystal_edges(cif, cutoff=4.0):
    """CEDS crystal graph of a CIF: (CEDS, edges [(i, j, v Å, t, gid)]), group numbers as in ceds results."""
    from .ceds import CEDS
    from .crystal import find_molecules, read_cif
    crys = read_cif(cif)
    mols = find_molecules(crys)
    big = max(len(m["symbols"]) for m in mols)
    ce = CEDS(crys, [m for m in mols if len(m["symbols"]) > 0.5 * big], cutoff=cutoff)
    return ce, list(ce.edges)


def mobility(n_sites, edges, stats, rate, carrier, dynamic=True, sigma_scale=1.0):
    """μ tensor (cm² V⁻¹ s⁻¹) with ⟨V²⟩ = ⟨V⟩² + (s σ)² (dynamic) or ⟨V⟩² (static). stats {gid: {carrier: (m, s)}}."""
    rows, missing = [], set()
    for (i, j, v, t, gid) in edges:
        st = (stats.get(int(gid)) or {}).get(carrier)
        if st is None:
            missing.add(int(gid))
            continue
        m, s = st[0] / 1000.0, (sigma_scale * st[1] / 1000.0 if dynamic else 0.0)
        rows.append((i, j, v, rate(m * m + s * s)))
    D = homogenized_tensor(n_sites, rows)
    return D / (KB_EV * rate.T), sorted(missing)


def analyze(cif, stats_by_T, lam, model="marcus", carriers=CARRIERS, temps=None, hw=0.17, lam_out=0.0, modes=None,
            classical_below=0.0, cutoff=4.0, kmc=False, lam_by_carrier=None, ce_edges=None, f_classical=0.3):
    """μ_static (⟨V⟩²) and μ_dynamic (⟨V⟩² + σ²) for every temperature and carrier."""
    ce, edges = ce_edges or crystal_edges(cif, cutoff)
    n = len(ce.mols)
    Ts = sorted(t for t in stats_by_T if t is not None) or [None]
    if temps:
        Ts = [t for t in Ts if t is None or any(abs(t - x) < 0.5 for x in temps)] or Ts
    out = []
    for T0 in Ts:
        stats = stats_by_T[T0]
        Ts_run = [T0] if T0 is not None else list(temps or [300.0])
        for T in Ts_run:
            for c in carriers:
                lc = (lam_by_carrier or {}).get(c, lam)
                rate = RateModel(model, lc, T, hw, lam_out, modes, classical_below, f_classical)
                mu_d, miss = mobility(n, edges, stats, rate, c, True)
                mu_s, _ = mobility(n, edges, stats, rate, c, False)
                ed, es = np.linalg.eigvalsh(mu_d)[::-1], np.linalg.eigvalsh(mu_s)[::-1]
                vs = [(abs(v[c][0]), v[c][1]) for v in stats.values() if c in v]
                vmax = max((m for m, _ in vs), default=0.0)
                row = {"T": T, "carrier": c, "model": model, "lambda_eV": rate.lam,
                       "k_over_marcus": rate.c0 / rate.marcus_c0, "mu_dyn": float(ed[0]), "mu_dyn_avg": float(ed.mean()),
                       "mu_static": float(es[0]), "mu_static_avg": float(es.mean()),
                       "enhancement": float(ed[0] / es[0]) if es[0] > 0 else float("inf"),
                       "tensor_dyn": mu_d.tolist(), "principal_dyn": ed.tolist(), "V_max_meV": vmax,
                       "sigma_max_meV": max((s for _, s in vs), default=0.0),
                       "two_V_over_lambda": 2 * np.sqrt(max((m * m + s * s for m, s in vs), default=0.0)) / 1000 / rate.lam,
                       "missing_groups": miss}
                row["regime_ok"] = row["two_V_over_lambda"] < 0.5
                if kmc:
                    row.update(kmc_check(ce, edges, stats, rate, c))
                out.append(row)
    return out


def kmc_check(ce, edges, stats, rate, carrier, walkers=600, steps=2500, seed=3):
    """Independent KMC with the same rates (graph J = √⟨V²⟩, Marcus with the λ that reproduces rate.c0)."""
    from .kmc import run_kmc
    g = {"n_sites": len(ce.mols), "edges": [], "kind": "crystal", "periodic": True}
    for (i, j, v, t, gid) in edges:
        st = (stats.get(int(gid)) or {}).get(carrier)
        if st is None:
            continue
        v2 = (st[0] / 1000.0) ** 2 + (st[1] / 1000.0) ** 2
        g["edges"].append((i, j, np.asarray(v, float), float(np.sqrt(v2 * rate.c0 / rate.marcus_c0)), 1.0, tuple(t)))
    r = run_kmc(g, rate.lam, rate.T, method="marcus", carrier=carrier, walkers=walkers, steps=steps, seed=seed)
    return {"mu_kmc": float(r["mu_principal"][0]), "mu_kmc_err": float(r.get("mu_avg_err", float("nan")))}


def write_csv(rows, path):
    keys = ["T", "carrier", "model", "lambda_eV", "k_over_marcus", "V_max_meV", "sigma_max_meV", "two_V_over_lambda",
            "mu_static", "mu_dyn", "enhancement", "mu_static_avg", "mu_dyn_avg", "mu_kmc", "mu_kmc_err"]
    with open(path, "w", newline="", encoding="utf-8-sig") as fh:
        w = csv.writer(fh)
        w.writerow(keys)
        for r in rows:
            w.writerow([r.get(k, "") if not isinstance(r.get(k), float) else f"{r[k]:.5g}" for k in keys])
    return path
