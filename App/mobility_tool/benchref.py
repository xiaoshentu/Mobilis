"""Literature reference data for amorphous OLED materials and the comparison of Mobilis results with them
(bench-ref).

Data sets (numbers transcribed from the tables of the papers; units in the column names):

  mondal2021   Mondal et al., Chem. Phys. Rev. 2, 031304 (2021), Tables I–III: 12 hosts / transport materials.
               Tg (°C, MD and DSC), gas-phase IE0 / EA0 (M06-2X), solid-state shifts and IE_tot / EA_tot (
               GDMA multipoles + Thole, onsets = mean ∓ 2σ), σ for holes and electrons, measured IE (PESA / UPS),
               σ (TSL / SCLC) and room-temperature mobilities (KMC, Marcus; measured TOF / SCLC).
               The signs of the electrostatic shifts and of EA0 are lost in the published PDF text; they are restored
               here from IE_tot = IE0 + ΔIE_elec − IE_ind − 2σ and EA_tot = EA0 + ΔEA_elec + EA_ind + 2σ, which all
               12 rows satisfy within 0.01 eV.
  scherer2024  Scherer et al., Adv. Energy Mater. 14, 2403124 (2024), Table 1: 8 materials, Tg (K: DSC, all-atom,
               coarse-grained), coarse-grained deposition temperature and the refractive-index anisotropy
               Δn = n_e − n_o (ellipsometry at 620 nm and simulation).
  lin2021tadf  Lin et al., Front. Chem. 9, 800027 (2021): CzDBA, E(S1) and ΔE_ST (ω-tuned TDA) against experiment.
  exp4         Measured reference values of TAPC, NPB (α-NPD), CBP and mCP collected from several papers (v1.93.0):
               hole / electron mobility, hole disorder σ, film ionization energy, T1, ΔE_ST, Tg, orientation order
               parameter S and surface-potential slope. Every value carries method, conditions, source and a check
               level (A: read in the paper or its abstract/table; B: quoted by another paper). Where sources
               disagree the central value is given with *_lo / *_hi. Quantities without a checkable source are
               left empty (never guessed). --detail prints the sources.

Comparison: a csv with a name column and any of the quantity columns (names as listed by --list); rows are matched by
name (case-insensitive, '-' and '_' ignored) and every common quantity gets MAE, mean signed error, R², Pearson r
and Spearman ρ against the measured values and against the published simulation."""
import csv

import numpy as np

_M_NAMES = ["BCP", "CBP", "mCBP", "mCP", "MTDATA", "NBPhen", "NPB", "Spiro-TAD", "TCTA", "TMBT", "TPBi", "2-TNATA"]
_M = {
    "Tg_sim_C": [143.6, 133.0, 155.3, 140.3, 164.7, 238.2, 166.9, 217.6, 184.7, 68.5, 204.8, 212.2],
    "Tg_exp_C": [None, 115, 93.1, 66, 78, None, 99.5, 135, 154, 57, None, None],
    "Tg_lit_C": [89, 109, 97, 60, 75, 105, 98, 133, 151, 95, 127, 110],
    "sigma_e_sim": [0.192, 0.118, 0.151, 0.145, 0.109, 0.200, 0.098, 0.102, 0.189, 0.159, 0.125, 0.187],
    "EA0": [0.39, 0.45, 0.41, -0.27, -0.11, 1.04, 0.12, 0.29, 0.08, 0.98, 0.59, 0.16],
    "dEA_elec": [-0.30, 0.003, -0.19, -0.22, -0.12, -0.43, -0.21, -0.13, 0.01, -0.36, -0.18, -0.10],
    "EA_ind": [0.66, 0.68, 0.69, 0.80, 0.95, 0.58, 0.73, 0.69, 1.43, 0.70, 0.69, 1.04],
    "EA_tot_sim": [1.14, 1.37, 1.21, 0.61, 0.93, 1.58, 0.83, 1.05, 1.90, 1.64, 1.35, 1.47],
    "sigma_h_sim": [0.190, 0.096, 0.122, 0.127, 0.079, 0.194, 0.087, 0.090, 0.122, 0.141, 0.134, 0.097],
    "sigma_h_exp": [None, 0.125, 0.131, 0.140, None, 0.167, 0.088, 0.110, 0.110, None, 0.150, 0.10],
    "sigma_h_exp_method": [None, "TSL", "TSL", "TSL", None, "TSL", "TSL", "TSL", "TSL", None, "TSL", "SCLC"],
    "sigma_h_sclc": [None, 0.10, None, None, None, None, 0.09, 0.09, 0.10, None, None, 0.10],
    "IE0": [7.57, 7.10, 7.32, 7.38, 5.70, 7.23, 6.25, 6.23, 6.63, 8.06, 7.40, 5.72],
    "dIE_elec": [-0.29, 0.05, -0.09, -0.21, -0.12, -0.43, -0.20, -0.15, 0.02, -0.35, -0.17, -0.09],
    "IE_ind": [0.59, 0.59, 0.65, 0.77, 0.54, 0.55, 0.60, 0.62, 0.79, 0.77, 0.66, 0.50],
    "IE_tot_sim": [6.31, 6.37, 6.34, 6.14, 4.88, 5.86, 5.28, 5.28, 5.62, 6.66, 6.30, 4.94],
    "IE_exp": [6.52, 6.07, 6.07, 5.98, 5.13, 5.8, 5.47, 5.50, 5.71, 6.41, 6.2, 5.0],
    "IE_exp_method": ["PESA", "PESA", "PESA", "PESA", "PESA", "UPS", "PESA", "PESA", "PESA", "PESA", "UPS", "UPS"],
    "mu_h_sim": [6.42e-11, 4.91e-4, 9.00e-4, 2.35e-4, 1.56e-5, 2.41e-11, 2.04e-4, 4.99e-4, 1.00e-4, 7.47e-6, 1.18e-7,
                 1.72e-5],
    "mu_h_exp": [None, 2.2e-4, None, 5.0e-4, 1.3e-5, None, 2.3e-4, 3.1e-4, 8.9e-5, None, None, 2.7e-5],
    "mu_h_exp_method": [None, "SCLC", None, "TOF", "TOF", None, "SCLC", "SCLC", "SCLC", None, None, "SCLC"],
    "mu_e_sim": [6.59e-9, 3.64e-5, 8.24e-5, 1.35e-7, 8.17e-6, 6.22e-10, 4.04e-4, 3.67e-5, 1.61e-9, 6.38e-5, 1.18e-5,
                 4.64e-6],
    "mu_e_exp": [None, None, None, None, None, None, 7.5e-4, None, None, 1.2e-4, 6.5e-5, 2.0e-4],
    "mu_e_exp_method": [None, None, None, None, None, None, "TOF (6–9e-4)", None, "TOF < 1e-8", "TOF", "SCLC",
                        "TOF (1–3e-4)"],
}
_S_NAMES = ["BTST", "P2512", "BCzPh", "mCBP", "DIPD", "BPIDP", "PIPD", "TMBT"]
_S = {
    "Tg_exp_K": [433, 408, 371, 366, 366, 379, 351, 330],
    "Tg_AA_K": [486, 480, 446, 442, 453, 432, 419, 362],
    "Tg_CG_K": [347, 264, 237, 224, 295, 301, 276, 277],
    "Tdep_CG_K": [247, 199, 197, 189, 248, 240, 180, 259],
    "dn_exp": [-0.17, -0.07, -0.04, 0.00, 0.08, -0.12, 0.13, 0.14],
    "dn_sim": [-0.11, -0.02, -0.04, 0.03, 0.13, -0.07, 0.06, 0.15],
}

_E_NAMES = ["TAPC", "NPB", "CBP", "mCP"]
_E = {
    "mu_h_exp": [1.0e-2, 2.33e-4, 2.17e-4, 1.0e-4],
    "mu_h_166_exp": [None, None, None, 2.8e-4],
    "mu_h_250_exp": [None, None, None, 3.9e-4],
    "mu_h_333_exp": [None, None, None, 4.4e-4],
    "mu_h_413_exp": [None, None, None, 4.9e-4],
    "mu_h_lo": [None, 2.33e-4, 2.17e-4, None],
    "mu_h_hi": [None, 3.0e-4, 5.0e-4, None],
    "mu_e_exp": [None, 7.5e-4, None, None],
    "mu_e_lo": [None, 6e-4, None, None],
    "mu_e_hi": [None, 9e-4, None, None],
    "sigma_h_exp": [None, 0.09, 0.10, 0.140],
    "sigma_h_lo": [None, 0.088, 0.10, None],
    "sigma_h_hi": [None, 0.09, 0.125, None],
    "IE_exp": [5.50, 5.4, 6.0, 5.9],
    "IE_lo": [None, 5.4, 6.0, 5.9],
    "IE_hi": [None, 5.47, 6.1, 6.15],
    "T1_exp": [2.87, 2.32, 2.58, 2.9],
    "T1_lo": [None, None, 2.56, 2.9],
    "T1_hi": [None, None, 2.58, 3.0],
    "dEST_exp": [None, 0.56, None, None],
    "Tg_exp_C": [None, 99.5, 62, 60],
    "Tg_lo_C": [None, 95, 62, 55],
    "Tg_hi_C": [None, 99.5, 115, 66],
    "S_exp": [None, -0.16, None, None],
    "S_lo": [None, -0.18, None, None],
    "S_hi": [None, -0.15, None, None],
    "gsp_exp_mV_nm": [None, 5.3, None, -3.9],
}
_WU = "Wu et al., Adv. Funct. Mater. 17, 1887 (2007), doi:10.1002/adfm.200600800, Fig. 7b"
_E_SRC = {
    "mu_h": ["TOF, 295 K, vapour-deposited film; Borsenberger et al., J. Chem. Phys. 94, 8276 (1991), "
             "doi:10.1063/1.460112 [A]",
             "SCLC 295 K 2.33e-4 (Kotadiya et al., Adv. Electron. Mater. 4, 1800366 (2018), doi:10.1002/aelm.201800366) "
             "[A]; TOF 2.7-3.0e-4 [A/B]",
             "SCLC 295 K 2.17e-4; TOF 5.0e-4 (Kotadiya et al. 2018, doi:10.1002/aelm.201800366) [A]",
             "zero field, Poole-Frenkel extrapolation of the four TOF points of log10_mu_h@F (1.66e5-4.13e5 V/cm, room "
             "temperature, 1.2 um film); " + _WU + " [derived from A]; compare calculations at a finite field with the "
             "point at the same field"],
    **{f"mu_h_{k}": [None, None, None, f"TOF at {f} V/cm, room temperature, ITO/mCP 1.2 um/Al; {_WU} [A, read from the "
                                       f"figure, +-10%]"]
       for k, f in (("166", "1.66e5"), ("250", "2.50e5"), ("333", "3.33e5"), ("413", "4.13e5"))},
    "mu_e": [None, "TOF, 290 K, 0.04-0.8 MV/cm; Tse, Kwok, So, Appl. Phys. Lett. 89, 262102 (2006), "
                   "doi:10.1063/1.2420785 [A]", None, None],
    "sigma_h": [None, "SCLC mu(T) 0.09 (Kotadiya 2018) [A]; TSL 0.088 (Mondal et al., Chem. Phys. Rev. 2, 031304 "
                      "(2021)) [B]",
                "SCLC 0.10 (Kotadiya 2018) [A]; TSL 0.125 (Mondal 2021) [B]", "TSL (Mondal 2021, no primary source) [B]"],
    "IE": ["method not stated; Tseng et al., Polymers 13, 1668 (2021), doi:10.3390/polym13101668 [B, low confidence]",
           "UPS 5.4 (Kotadiya 2018) [A]; PESA 5.47 (Mondal 2021) [B]",
           "UPS 6.0-6.1 (Kotadiya 2018; Mondal 2021) [A/B]; PESA 6.07",
           "UPS 5.9 (Holmes et al., Appl. Phys. Lett. 83, 3818 (2003)); PESA 5.98 (Mondal 2021) [B]; "
           "AC-2 6.15 as deposited, 5.96 annealed (Wu et al. 2007, Fig. 6) [A]"],
    "T1": ["phosphorescence, quoted by Tseng 2021 from Vamvounis et al., Synth. Met. 143, 69 (2004) [B]",
           "RT phosphorescence 0-0 peak, 2 wt% in PMMA; Reineke, Baldo, Sci. Rep. 4, 3797 (2014), "
           "doi:10.1038/srep03797 [A]",
           "RT phosphorescence 0-0 peak 2.58 (Reineke, Baldo 2014) [A]; often quoted 2.56",
           "phosphorescence ~2.9 (Holmes et al., Appl. Phys. Lett. 82, 2422 (2003), doi:10.1063/1.1568146); ~3.0 "
           "also quoted [B]"],
    "dEST": [None, "RT, 2 wt% in PS / 4BrPS; Reineke, Baldo 2014 [A]", None, None],
    "Tg": [None, "DSC 99.5 (Mondal 2021); literature 95-98 [B]",
           "sources disagree: 62 (often quoted), 112 (ellipsometry, Aulika et al., Materials 18, 2261 (2025)), "
           "115 (DSC, Mondal 2021); CBP crystallizes easily",
           "DSC 66 (Mondal 2021); literature 55 / 60 / 65 [B]"],
    "S": [None, "absorption with heat-randomized reference, 20/50/100 nm films -0.15/-0.16/-0.18 (VASE -0.20); "
                "Sakai et al., Appl. Phys. Express 8, 096601 (2015), doi:10.7567/APEX.8.096601 [A]", None, None],
    "gsp": [None, "Kelvin probe; Noguchi et al., J. Appl. Phys. 111, 114508 (2012), via the review Jpn. J. Appl. "
                  "Phys. 58, SF0801 (2019) [B]", None,
            "Kelvin probe; Osada et al., Org. Electron. 58, 313 (2018), via the same review [B]"],
}

_E_FIELDS = (("1.66e5", "166"), ("2.50e5", "250"), ("3.33e5", "333"), ("4.13e5", "413"))     # V/cm

DATASETS = {
    "mondal2021": {"ref": "Mondal et al., Chem. Phys. Rev. 2, 031304 (2021)", "names": _M_NAMES, "data": _M,
                   "pairs": {"Tg_C": ("Tg_exp_C", "Tg_sim_C"), "IE_solid": ("IE_exp", "IE_tot_sim"),
                             "sigma_h": ("sigma_h_exp", "sigma_h_sim"), "log10_mu_h": ("mu_h_exp", "mu_h_sim"),
                             "log10_mu_e": ("mu_e_exp", "mu_e_sim"), "IE_gas": (None, "IE0"), "EA_gas": (None, "EA0"),
                             "EA_solid": (None, "EA_tot_sim"), "sigma_e": (None, "sigma_e_sim")}},
    "scherer2024": {"ref": "Scherer et al., Adv. Energy Mater. 14, 2403124 (2024)", "names": _S_NAMES, "data": _S,
                    "pairs": {"Tg_K": ("Tg_exp_K", "Tg_AA_K"), "dn": ("dn_exp", "dn_sim"),
                              "Tg_CG_K": (None, "Tg_CG_K"), "Tdep_CG_K": (None, "Tdep_CG_K")}},
    "lin2021tadf": {"ref": "Lin et al., Front. Chem. 9, 800027 (2021)", "names": ["CzDBA"],
                    "data": {"S1_exp": [2.48], "S1_sim": [2.487], "dEST_exp": [0.033], "dEST_sim": [0.016]},
                    "pairs": {"S1": ("S1_exp", "S1_sim"), "dEST": ("dEST_exp", "dEST_sim")}},
    "exp4": {"ref": "Measured values of TAPC, NPB, CBP, mCP from several papers (see --detail)", "names": _E_NAMES,
             "data": _E, "sources": _E_SRC,
             "pairs": {"log10_mu_h": ("mu_h_exp", None),
                       **{f"log10_mu_h@{f}": (f"mu_h_{k}_exp", None) for f, k in _E_FIELDS},
                       "log10_mu_e": ("mu_e_exp", None),
                       "sigma_h": ("sigma_h_exp", None), "IE_solid": ("IE_exp", None), "T1": ("T1_exp", None),
                       "dEST": ("dEST_exp", None), "Tg_C": ("Tg_exp_C", None), "S": ("S_exp", None),
                       "gsp": ("gsp_exp_mV_nm", None)},
             "ranges": {"log10_mu_h": ("mu_h_lo", "mu_h_hi"), "log10_mu_e": ("mu_e_lo", "mu_e_hi"),
                        "sigma_h": ("sigma_h_lo", "sigma_h_hi"), "IE_solid": ("IE_lo", "IE_hi"),
                        "T1": ("T1_lo", "T1_hi"), "Tg_C": ("Tg_lo_C", "Tg_hi_C"), "S": ("S_lo", "S_hi")}},
}

_SRC_KEY = {"log10_mu_h": "mu_h", **{f"log10_mu_h@{f}": f"mu_h_{k}" for f, k in _E_FIELDS},
            "log10_mu_e": "mu_e", "sigma_h": "sigma_h", "IE_solid": "IE", "T1": "T1",
            "dEST": "dEST", "Tg_C": "Tg", "S": "S", "gsp": "gsp"}


def detail(ds):
    """Rows (name, quantity, value, lo, hi, source) of a data set that carries sources; [] otherwise."""
    d = DATASETS[ds]
    if "sources" not in d:
        return []
    out = []
    for q, (ce, _) in d["pairs"].items():
        lo_c, hi_c = d.get("ranges", {}).get(q, (None, None))
        for i, n in enumerate(d["names"]):
            src = d["sources"].get(_SRC_KEY.get(q, q), [None] * len(d["names"]))[i]
            v = d["data"][ce][i]
            if v is None and "@" in q:                                 # field-resolved points: only where measured
                continue
            out.append({"name": n, "quantity": q, "value": v,
                        "lo": d["data"][lo_c][i] if lo_c else None, "hi": d["data"][hi_c][i] if hi_c else None,
                        "source": src or ("no checkable source" if v is None else "")})
    return out


def norm(n):
    return str(n).strip().lower().replace("-", "").replace("_", "").replace(" ", "")


def table(ds):
    d = DATASETS[ds]
    return [dict(name=n, **{k: v[i] for k, v in d["data"].items()}) for i, n in enumerate(d["names"])]


def write_dataset(ds, path):
    rows = table(ds)
    cols = list(rows[0])
    with open(path, "w", newline="", encoding="utf-8") as fh:
        w = csv.writer(fh)
        w.writerow(cols)
        for r in rows:
            w.writerow(["" if r[c] is None else r[c] for c in cols])
    return path


def read_results(path):
    out = {}
    with open(path, encoding="utf-8-sig") as fh:
        for r in csv.DictReader(fh):
            low = {(k or "").strip(): v for k, v in r.items()}
            nm = low.get("name") or low.get("Name") or low.get("system") or low.get("molecule")
            if not nm:
                continue
            vals = {}
            for k, v in low.items():
                if k.lower() in ("name", "system", "molecule"):
                    continue
                try:
                    vals[k] = float(v)
                except (TypeError, ValueError):
                    pass
            out[norm(nm)] = (nm, vals)
    return out


def _stats(x, y):
    x, y = np.asarray(x, float), np.asarray(y, float)
    out = {"n": int(len(x))}
    if len(x) == 0:
        return out
    out["MAE"] = float(np.abs(x - y).mean())
    out["MSE_signed"] = float((x - y).mean())
    if len(x) >= 3:
        from scipy.stats import pearsonr, spearmanr
        ss = float(((y - y.mean()) ** 2).sum())
        out["R2_identity"] = 1 - float(((x - y) ** 2).sum()) / ss if ss > 0 else None
        out["pearson"] = float(pearsonr(x, y)[0])
        out["spearman"] = float(spearmanr(x, y).correlation)
    return out


def compare(ds, results):
    """results: {norm(name): (name, {column: value})}. Columns are the keys of the dataset's 'pairs' (e.g. IE_solid,
    sigma_h, log10_mu_h, Tg_C, dn). Returns dict per quantity with the matched rows and statistics against the
    measurement (exp) and against the published simulation (lit)."""
    d = DATASETS[ds]
    idx = {norm(n): i for i, n in enumerate(d["names"])}
    out = {}
    for q, (ce, cs) in d["pairs"].items():
        rows = []
        for key, (nm, vals) in results.items():
            if key not in idx or q not in vals:
                continue
            i = idx[key]
            mine = vals[q]
            e = d["data"][ce][i] if ce else None
            s = d["data"][cs][i] if cs else None
            if q.startswith("log10_"):
                e = None if e is None else float(np.log10(e))
                s = None if s is None else float(np.log10(s))
            row = {"name": d["names"][i], "mobilis": mine, "exp": e, "lit_sim": s}
            lo_c, hi_c = d.get("ranges", {}).get(q, (None, None))
            if lo_c and d["data"][lo_c][i] is not None and d["data"][hi_c][i] is not None:
                lo, hi = d["data"][lo_c][i], d["data"][hi_c][i]
                if q.startswith("log10_"):
                    lo, hi = float(np.log10(lo)), float(np.log10(hi))
                row["exp_range"] = [lo, hi]
                row["in_range"] = bool(lo <= mine <= hi)
            rows.append(row)
        if not rows:
            continue
        ex = [(r["mobilis"], r["exp"]) for r in rows if r["exp"] is not None]
        ls = [(r["mobilis"], r["lit_sim"]) for r in rows if r["lit_sim"] is not None]
        le = [(r["lit_sim"], r["exp"]) for r in rows if r["exp"] is not None and r["lit_sim"] is not None]
        out[q] = {"rows": rows,
                  "vs_exp": _stats(*zip(*ex)) if ex else {"n": 0},
                  "vs_lit_sim": _stats(*zip(*ls)) if ls else {"n": 0},
                  "lit_sim_vs_exp": _stats(*zip(*le)) if le else {"n": 0}}
    return out


def figure(cmp, out, ref=""):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    qs = [q for q, v in cmp.items() if any(r["exp"] is not None or r["lit_sim"] is not None for r in v["rows"])]
    if not qs:
        return None
    n = len(qs)
    fig, axs = plt.subplots(1, n, figsize=(3.2 * n, 3.1), squeeze=False)
    for ax, q in zip(axs[0], qs):
        rows = cmp[q]["rows"]
        for key, col, lab in (("exp", "#C8423B", "exp."), ("lit_sim", "#3C5DA8", "published sim.")):
            pts = [(r[key], r["mobilis"], r["name"]) for r in rows if r[key] is not None]
            if pts:
                ax.plot([p[0] for p in pts], [p[1] for p in pts], "o", ms=4, color=col, label=lab)
                for p in pts:
                    ax.annotate(p[2], (p[0], p[1]), fontsize=5, xytext=(2, 2), textcoords="offset points")
        lim = [v for r in rows for v in (r["mobilis"], r["exp"], r["lit_sim"]) if v is not None]
        lo, hi = min(lim), max(lim)
        pad = 0.05 * (hi - lo or 1)
        ax.plot([lo - pad, hi + pad], [lo - pad, hi + pad], ":", color="0.5", lw=0.8)
        ax.set_xlabel(f"{q} (reference)")
        ax.set_ylabel(f"{q} (Mobilis)")
        ax.legend(frameon=False, fontsize=6)
        for sp in ("top", "right"):
            ax.spines[sp].set_visible(False)
    if ref:
        fig.suptitle(ref, fontsize=7)
    fig.tight_layout()
    fig.savefig(out, dpi=300, facecolor="white")
    plt.close(fig)
    return out
