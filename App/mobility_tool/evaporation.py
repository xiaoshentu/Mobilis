# -*- coding: utf-8 -*-
"""Vacuum thermal evaporation: cohesive energy and sublimation enthalpy from MD, sublimation temperature against the
source vapour pressure, and the temperature at which the weakest bond homolyses at a given rate.

    E_coh = ⟨E_pot⟩_gas − ⟨E_pot⟩_bulk / N_mol          (same force field and temperature; GROMACS kJ/mol)
    ΔH_sub ≈ E_coh + RT,   CED = E_coh / V_m,   δ_H = √CED     (V_m = M/ρ)
    ln(p/p°) = −ΔH_sub/RT + ΔS_sub/R  →  T(p) = ΔH_sub / (ΔS_sub − R ln(p/p°)),   p° = 1 bar
ΔS_sub is not given by the MD; it comes from one measured point (--ref-T at --ref-p: a sublimation temperature in
vacuum, e.g. from train sublimation or TGA under vacuum) or is given directly. A practical deposition rate needs a
vapour pressure of roughly 0.01–1 Pa at the source (not the chamber base pressure).
Homolysis of the weakest bond (bde-read) as a first-order reaction k = A exp(−BDE/RT): the temperature where k
reaches k_crit, T_d = BDE / [R ln(A/k_crit)] (default A = 10¹⁵ s⁻¹, k_crit = 10⁻⁵ s⁻¹: 1 % in ~ 15 min). This is an
upper bound for decomposition by homolysis; catalysed or bimolecular paths, impurities and residual oxygen are not
included. ΔH_sub and T(p) are for the force-field model (temperature dependence of ΔH_sub neglected).
"""
import json
import math

import numpy as np

R = 8.314462618                 # J mol⁻¹ K⁻¹
EV_KJ = 96.48533212


def read_xvg_mean(path, column=None, discard=0.5, name="Potential"):
    """Mean of a GROMACS .xvg column (by legend name, or the first data column), the first `discard` fraction left
    out, with a block error (5 blocks)."""
    from .bulk import read_xvg
    d, leg = read_xvg(path)
    if column is None:
        low = [x.lower() for x in leg]
        column = 1 + low.index(name.lower()) if name.lower() in low else 1
    v = d[int(len(d) * discard):, column]
    if len(v) < 5:
        raise ValueError(f"{path}: fewer than 5 points after discarding {discard:.0%}")
    blocks = np.array_split(v, 5)
    err = float(np.std([b.mean() for b in blocks], ddof=1) / math.sqrt(5))
    return float(v.mean()), err


def cohesive(e_bulk, n_mol, e_gas, M, rho, T):
    """E_coh (kJ/mol), ΔH_sub (kJ/mol, eV), CED (J cm⁻³ = MPa), Hildebrand δ (MPa^½)."""
    ecoh = e_gas - e_bulk / n_mol
    if ecoh <= 0:
        raise ValueError(f"cohesive energy {ecoh:.1f} kJ/mol ≤ 0: the gas and bulk energies do not come from the same "
                         "force field / terms")
    vm = M / rho
    ced = ecoh * 1000 / vm
    dh = ecoh + R * T / 1000
    return {"E_coh_kJ_mol": ecoh, "dH_sub_kJ_mol": dh, "dH_sub_eV": dh / EV_KJ, "CED_MPa": ced,
            "hildebrand_MPa05": math.sqrt(ced), "V_m_cm3_mol": vm}


def dS_from_reference(dh_kj, T_ref, p_ref_pa):
    """ΔS_sub (J mol⁻¹ K⁻¹, at p° = 1 bar) from one point (T_ref, p_ref) of the sublimation curve."""
    return dh_kj * 1000 / T_ref + R * math.log(p_ref_pa / 1e5)


def T_sub(dh_kj, dS, p_pa):
    den = dS - R * math.log(p_pa / 1e5)
    return dh_kj * 1000 / den if den > 0 else float("nan")


def T_decomp(bde_ev, A=1e15, k_crit=1e-5):
    return bde_ev * EV_KJ * 1000 / (R * math.log(A / k_crit))


def weakest_bond(bde_json):
    """(label, BDE_S0 eV) of the weakest bond of a bde-read JSON."""
    d = json.load(open(bde_json, encoding="utf-8"))
    rows = d["bonds"] if isinstance(d, dict) else d
    r = min(rows, key=lambda x: x["BDE_S0_eV"])
    return r["label"], float(r["BDE_S0_eV"])
