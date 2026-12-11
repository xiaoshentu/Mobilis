"""Reorganization energies for film-kmc: internal (per species, from the batch folders) and outer (from the MD frames
of the film).

Internal λ of a species (batch layout NAME_01_S0_optfreq, 04_cation_optfreq, 05_anion_optfreq; batch 2:
08_cation_at_S0, 09_anion_at_S0, 10_S0_at_cation, 11_S0_at_anion):
    four-point   λ_h = [E₊(R₀) − E₊(R₊)] + [E₀(R₊) − E₀(R₀)]       (needs 01, 04, 08, 10; electron: 01, 05, 09, 11)
    harmonic     λ = ½ Σ ω_k² ΔQ_k² on both surfaces (normal modes of 01 and 04 / 05; no single points needed)
MLJ split (from the normal-mode decomposition): modes above cutoff_cm form one quantum mode
ħω_eff = Σ λ_k ω_k / Σ λ_k carrying λ_q; the rest (torsions, soft modes) is classical λ_cl. The four-point total is
kept and split in the same proportions. Gas-phase adiabatic IP / EA from the same energies (trap depths of guests).

Outer λ (slow nuclear polarization of the film): linear response of the energy gap of a pair,
    λ_out = ⟨δΔE_ij²⟩ / (2 k_B T),  ΔE_ij(t) = E_j(t) − E_i(t)
over MD frames (site-disorder energies of the same molecules in every frame). Electronic polarization follows the
charge instantaneously and is not reorganization; it is in the site energies themselves. The frames must be
equilibrium samples at T (e.g. the final relaxation of film-run). Compute the site energies with --geometry qm
(rigid reference molecules) so that intramolecular vibrations of the force field, already in λ_int, are not counted
again.
"""
import json
import os
import re

import numpy as np

from .mobility import KB_EV

HARTREE_EV = 27.211386245988
JOBS = {"hole": ("01_S0_optfreq", "04_cation_optfreq", "08_cation_at_S0", "10_S0_at_cation"),
        "electron": ("01_S0_optfreq", "05_anion_optfreq", "09_anion_at_S0", "11_S0_at_anion")}


def _find(folder, name, tag, exts=(".out", ".log", ".fchk")):
    for ext in exts:
        p = os.path.join(folder, f"{name}_{tag}{ext}")
        if os.path.exists(p):
            return p
    return None


def final_energy(path):
    """Last SCF energy (Hartree) of a Gaussian output, or the Total Energy of a fchk; None if missing / failed."""
    if path is None:
        return None
    if path.lower().endswith((".fchk", ".fch")):
        txt = open(path, errors="ignore").read()
        m = re.search(r"^Total Energy\s+R\s+(-?\d+\.\d+E[+-]\d+)", txt, re.M)
        return float(m.group(1)) if m else None
    txt = open(path, errors="ignore").read()
    if "Normal termination" not in txt[-3000:]:
        return None
    e = re.findall(r"SCF Done:\s+E\([^)]*\)\s*=\s*(-?\d+\.\d+)", txt)
    return float(e[-1]) if e else None


def species_lambda(folder, name=None, cutoff_cm=1000.0):
    """Internal reorganization energies of one molecule (batch folder) for hole and electron.
    Returns {carrier: {lambda_eV, method, lambda1_eV, lambda2_eV, q_eV, cl_eV, hw_eV, IP_a / EA_a, notes}}."""
    from .compare import mlj_from_modes
    from .decomposition import decompose_reorg
    name = name or os.path.basename(os.path.normpath(folder))
    out = {}
    for car, (j0, jion, jion_at0, j0_at_ion) in JOBS.items():
        r = {"notes": []}
        f0 = _find(folder, name, j0)
        fi = _find(folder, name, jion)
        e00 = final_energy(f0)
        eii = final_energy(fi)
        ei0 = final_energy(_find(folder, name, jion_at0))
        e0i = final_energy(_find(folder, name, j0_at_ion))
        if None not in (e00, eii, ei0, e0i):
            r.update(method="four-point", lambda1_eV=(e0i - e00) * HARTREE_EV, lambda2_eV=(ei0 - eii) * HARTREE_EV)
            r["lambda_eV"] = r["lambda1_eV"] + r["lambda2_eV"]
        if None not in (e00, eii):
            d = (eii - e00) * HARTREE_EV
            r["IP_a_eV" if car == "hole" else "EA_a_eV"] = d if car == "hole" else -d
        # normal-mode decomposition (needs the Hessians: fchk, or the freq output)
        fh0 = _find(folder, name, j0, (".fchk", ".out", ".log"))
        fhi = _find(folder, name, jion, (".fchk", ".out", ".log"))
        dec = None
        if fh0 and fhi:
            try:
                dec = decompose_reorg(fh0, fhi)
            except Exception as e:  # noqa: BLE001
                r["notes"].append(f"简正模式分解失败：{e}")
        if dec is not None:
            lam_nm = dec["lambda_total_normal_modes_meV"] / 1000
            r["lambda_harmonic_eV"] = lam_nm
            if "lambda_eV" not in r:
                r.update(method="harmonic", lambda_eV=lam_nm,
                         lambda1_eV=dec["neutral"]["lambda_normal_modes_meV"] / 1000,
                         lambda2_eV=dec["ion"]["lambda_normal_modes_meV"] / 1000)
                r["notes"].append("没有 08–11 单点：用简谐 (简正模式) 重组能")
            try:
                hw, f_low = mlj_from_modes([dec["neutral"]["modes"], dec["ion"]["modes"]], cutoff_cm)
                r.update(hw_eV=float(hw), f_classical=float(f_low), q_eV=r["lambda_eV"] * (1 - f_low),
                         cl_eV=r["lambda_eV"] * f_low, cutoff_cm=cutoff_cm)
            except ValueError as e:
                r["notes"].append(str(e))
            n_im = dec["neutral"]["n_imaginary"] + dec["ion"]["n_imaginary"]
            if n_im:
                r["notes"].append(f"{n_im} 个虚频 (结构未到极小点)")
            r["rmsd_A"] = dec.get("rmsd_A")
            r["max_displacement_A"] = dec.get("max_displacement_A")
            if dec.get("relabelled_atoms"):
                ra = dec["relabelled_atoms"]
                r["notes"].append(f"等价原子重新配对 {ra['n_relabelled']} 个 (甲基 H / 翻转的环)：RMSD "
                                  f"{ra['rmsd_before_A']:.2f} → {ra['rmsd_after_A']:.2f} Å")
            top = sorted(dec["neutral"]["modes"] + dec["ion"]["modes"], key=lambda m: -m["lambda_meV"])[:3]
            r["top_modes"] = [{"freq_cm-1": float(m["freq_cm-1"]), "lambda_meV": float(m["lambda_meV"])} for m in top]
            if r.get("method") == "four-point" and r["lambda_eV"] > 0:
                ratio = lam_nm / r["lambda_eV"]
                r["harmonic_ratio"] = float(ratio)
                if ratio > 1.5 or ratio < 1 / 1.5:
                    bad = ratio > 2 or ratio < 0.5
                    r["harmonic_unreliable"] = bool(bad)
                    r["notes"].append(
                        ("简谐结果不可信" if bad else "简谐结果偏差较大 (柔性分子常见)")
                        + f"：是四点法的 {ratio:.1f} 倍；中性与离子结构差 RMSD {dec.get('rmsd_A', 0):.2f} Å、"
                        f"最大位移 {dec.get('max_displacement_A', 0):.2f} Å (大幅度扭转或构象变化，超出简谐近似)。"
                        "λ 用四点法；MLJ 的量子 / 经典拆分来自简谐模式，只作参考。贡献最大的模式："
                        + "、".join(f"{m['freq_cm-1']:.0f} cm⁻¹ {m['lambda_meV']:.0f} meV" for m in r["top_modes"]))
        if "lambda_eV" not in r:
            missing = [t for t in (j0, jion) if _find(folder, name, t) is None]
            r["notes"].append("缺少 " + "、".join(missing) if missing else "能量或 Hessian 读不出 (计算未正常结束？)")
            out[car] = r
            continue
        if "q_eV" not in r:
            r.update(q_eV=r["lambda_eV"], cl_eV=0.0)
            r["notes"].append("没有频率信息：全部按量子模式处理 (--hw)")
        out[car] = r
    return out


# ---------------------------------------------------------------------------------------------- outer λ
STATE = {"hole": "cation", "electron": "anion"}


def lambda_out_fluctuation(sites, pairs, carrier, T=300.0, min_frames=5):
    """λ_out per pair from the frame-to-frame variance of ΔE_ij; pairs present in at least min_frames frames with
    energies of both molecules. Returns summary (median, mean, quartiles, per pair type) and the values."""
    st = STATE[carrier]
    E = {}
    res = {}
    for s in sites:
        if st in s:
            E[(s["frame"], s["mol"])] = s[st]
            res[s["mol"]] = s["res"]
    seen = {}
    for p in pairs:
        seen.setdefault(p["key"][:2], set()).add(p["frame"])
    frames = sorted({s["frame"] for s in sites})
    kt = KB_EV * T
    vals, types = [], []
    for (i, j), fr in seen.items():
        f_ok = [f for f in frames if (f, i) in E and (f, j) in E]
        if len(f_ok) < min_frames:
            continue
        d = np.array([E[(f, j)] - E[(f, i)] for f in f_ok])
        vals.append(d.var(ddof=1) / (2 * kt))
        types.append("–".join(sorted((res[i], res[j]))))
    if not vals:
        return {"carrier": carrier, "n_pairs": 0, "frames": len(frames)}, np.array([])
    v = np.array(vals)
    out = {"carrier": carrier, "n_pairs": len(v), "frames": len(frames), "median_eV": float(np.median(v)),
           "mean_eV": float(v.mean()), "q25_eV": float(np.percentile(v, 25)), "q75_eV": float(np.percentile(v, 75)),
           "types": {t: float(np.median(v[np.array(types) == t])) for t in sorted(set(types))}}
    # single-site estimate for comparison: 2 σ_dyn² (1 − c) / 2kT with the measured site fluctuations
    dev = []
    by = {}
    for (f, m), e in E.items():
        by.setdefault(m, []).append(e)
    for m, e in by.items():
        if len(e) >= min_frames:
            dev.append(np.var(e, ddof=1))
    if dev:
        out["sigma_dyn_eV"] = float(np.sqrt(np.mean(dev)))
        out["uncorrelated_estimate_eV"] = float(2 * np.mean(dev) / (2 * kt))
    return out, v


def write_json(path, obj):
    with open(path, "w", encoding="utf-8") as fh:
        json.dump(obj, fh, ensure_ascii=False, indent=1, default=float)
    return path


def kmc_parameters(species_res, outer, carrier):
    """film-kmc input for one carrier: {res: {q, cl, hw}}, λ_out, gas-phase levels."""
    lam, gas = {}, {}
    for res, d in species_res.items():
        r = d.get(carrier, {})
        if "lambda_eV" in r:
            lam[res] = {"q": r["q_eV"], "cl": r["cl_eV"], **({"hw": r["hw_eV"]} if "hw_eV" in r else {})}
        key = "IP_a_eV" if carrier == "hole" else "EA_a_eV"
        if key in r:
            gas[res] = {"IP" if carrier == "hole" else "EA": r[key]}
    lo = outer.get(carrier, {}).get("median_eV") if outer else None
    return {"lam": lam, "lam_out": lo, "gas": gas}


# ---------------------------------------------------------------------------------------------- two ensembles
def _centroids(sites):
    return {(s["frame"], s["mol"]): s["pos"] for s in sites}


def lambda_out_two_ensembles(sites_n, sites_c, charged_mol, carrier, T=300.0, shell=8.0, min_frames=3):
    """Outer λ of the pairs (i, j) around the charged molecule i from two ensembles (Marcus, linear response test):

        λ_2ens(i, j) = ⟨ΔE_ij⟩_charged − ⟨ΔE_ij⟩_neutral,     ΔE_ij = E_j − E_i

    with the frames of an MD in which molecule i carries the charge (sites_c) and the neutral MD (sites_n, same
    molecule numbering). Linear response predicts λ_2ens = λ_LR = ⟨δΔE_ij²⟩_neutral / 2kT; a clear difference means a
    nonlinear response of the environment, e.g. the first shell contracting around the ion (Landi et al., J. Mater.
    Chem. C (2025)), which the neutral MD alone misses. Also returns the centroid distance i–j in both ensembles.
    Neighbours j: centroid distance < shell Å in the charged frames (mean)."""
    st = STATE[carrier]
    En = {(s["frame"], s["mol"]): s[st] for s in sites_n if st in s}
    Ec = {(s["frame"], s["mol"]): s[st] for s in sites_c if st in s}
    Pn, Pc = _centroids(sites_n), _centroids(sites_c)
    fn = sorted({s["frame"] for s in sites_n})
    fc = sorted({s["frame"] for s in sites_c})
    i = int(charged_mol)
    if not any((f, i) in Ec for f in fc):
        raise ValueError(f"molecule {i} has no {st} energy in the charged frames")
    mols = sorted({s["mol"] for s in sites_c if s["mol"] != i})
    kt = KB_EV * T
    rows = []
    for j in mols:
        dc = [np.linalg.norm(Pc[(f, j)] - Pc[(f, i)]) for f in fc if (f, j) in Pc and (f, i) in Pc]
        if not dc or np.mean(dc) >= shell:
            continue
        gc = np.array([Ec[(f, j)] - Ec[(f, i)] for f in fc if (f, i) in Ec and (f, j) in Ec])
        gn = np.array([En[(f, j)] - En[(f, i)] for f in fn if (f, i) in En and (f, j) in En])
        if len(gc) < min_frames or len(gn) < min_frames:
            continue
        dn = [np.linalg.norm(Pn[(f, j)] - Pn[(f, i)]) for f in fn if (f, j) in Pn and (f, i) in Pn]
        rows.append({"j": j, "res_j": next(s["res"] for s in sites_c if s["mol"] == j),
                     "d_charged_A": float(np.mean(dc)), "d_neutral_A": float(np.mean(dn)) if dn else float("nan"),
                     "lambda_2ens_eV": float(gc.mean() - gn.mean()), "lambda_LR_eV": float(gn.var(ddof=1) / (2 * kt)),
                     "lambda_LR_charged_eV": float(gc.var(ddof=1) / (2 * kt)),
                     "frames_charged": int(len(gc)), "frames_neutral": int(len(gn))})
    if not rows:
        return {"carrier": carrier, "charged_mol": i, "n_pairs": 0}, rows
    l2 = np.array([r["lambda_2ens_eV"] for r in rows])
    lr = np.array([r["lambda_LR_eV"] for r in rows])
    dd = np.array([r["d_charged_A"] - r["d_neutral_A"] for r in rows])
    out = {"carrier": carrier, "charged_mol": i, "n_pairs": len(rows), "shell_A": shell,
           "frames_charged": len(fc), "frames_neutral": len(fn),
           "lambda_2ens_median_eV": float(np.median(l2)), "lambda_LR_median_eV": float(np.median(lr)),
           "lambda_LR_charged_median_eV": float(np.median([r["lambda_LR_charged_eV"] for r in rows])),
           "ratio_2ens_over_LR": float(np.median(l2) / np.median(lr)) if np.median(lr) > 0 else float("nan"),
           "shell_distance_change_A": float(np.nanmean(dd)), "nonlinear": False}
    out["nonlinear"] = bool(abs(out["ratio_2ens_over_LR"] - 1) > 0.2)
    return out, rows
