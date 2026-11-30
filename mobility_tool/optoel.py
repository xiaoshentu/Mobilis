"""Charge transport and photophysics of one crystal in one run: the trade-off between emission and transport.

    crystal (CIF)  → EHT couplings (π frontier orbitals), Marcus hopping mobility tensor of holes and electrons
                     (regime check 2|J|/λ), TrESP exciton couplings, Davydov splitting, Holstein aggregate spectrum
    S0/S1/T1 fchk  → k_r, k_IC, k_ISC, k_RISC (T2/T3, HT optional), lifetimes, PLQY, emission peak and FWHM
    cation/anion   → λ_h, λ_e (harmonic, both surfaces: λ = λ_ion + λ_neutral)
"""
import numpy as np


def reorganization(neutral, ion):
    from .tvcf import Pair
    p = Pair.from_fchk(neutral, ion)
    return p.lambda_f() + p.lambda_i()


def crystal_transport(cif, lam_h, lam_e, T=300.0, j_scale=1.0, cutoff=4.0):
    from .crystal import find_molecules, read_cif
    from .workflow import eht_couplings_for_crystal, mobility_from_dimers
    crys = read_cif(cif)
    mols = find_molecules(crys)
    big = max(len(m["symbols"]) for m in mols)
    mols = [m for m in mols if len(m["symbols"]) > 0.5 * big]
    res, coup = eht_couplings_for_crystal(crys, mols, cutoff, pi=True)
    for g in coup.values():
        g["hole"] *= j_scale
        g["electron"] *= j_scale
    mob = mobility_from_dimers(res, coup, lam_e, lam_h, T)
    jmax = {c: max(abs(g[c]) for g in coup.values()) for c in ("hole", "electron")}
    out = {"n_groups": len(coup), "J_max_meV": jmax, "mobility": {}}
    for c, lam in (("hole", lam_h), ("electron", lam_e)):
        r = mob.get(c, {})
        ratio = 2 * jmax[c] / 1000 / lam
        out["mobility"][c] = {"mu_max": r.get("mu_max"), "mu_avg": r.get("mu_avg"), "two_J_over_lambda": ratio,
                              "regime": "hopping" if ratio < 0.5 else ("intermediate" if ratio < 1 else
                                                                      "band-like / transient localization")}
    out["couplings"] = {int(k): {"hole": v["hole"], "electron": v["electron"], "r": v["r_centroid"]}
                        for k, v in coup.items()}
    return out


def crystal_exciton(cif, s0=None, s1=None, T=300.0, supercell=(3, 3, 2), screening=1.0):
    from . import aggregate as AG
    from . import exciton as EX
    from .ceds import CEDS
    from .crystal import find_molecules, read_cif
    from .spectra import summarize
    crys = read_cif(cif)
    mols = find_molecules(crys)
    big = max(len(m["symbols"]) for m in mols)
    ce = CEDS(crys, [m for m in mols if len(m["symbols"]) > 0.5 * big])
    Y = np.asarray(ce.Y, float)
    try:
        EX.crystal_molecules(ce)
    except ValueError as e:
        return {"skipped": str(e)}
    r = EX.indo_cis(ce.sym, Y, n_states=4, n_occ=12, n_virt=12)
    k = next((i for i, st in enumerate(r["states"]) if st["f"] >= 0.05), 0)
    q = EX.neutralize(r["states"][k]["q"])
    rows = EX.lattice_couplings(ce, Y, q, screening, r_max=25.0)
    wd, _ = EX.davydov(rows, len(ce.frames))
    if s0 and s1:
        from .tvcf import Pair
        pr = Pair.from_fchk(s1, s0)
        em = AG.effective_mode(pr, 800.0, T)
        w0, S, e00, sig = em["omega_eV"], em["S"], pr.dE_fchk, max(em["sigma_low_eV"], 0.005)
    else:
        w0, S, e00, sig = 0.17, 1.0, 3.0, 0.02
    J, u, _ = AG.crystal_aggregate(ce, Y, q, supercell, screening, 25.0)
    agg = AG.Aggregate(J, u, e00, w0, S, 4)
    E = np.linspace(e00 - 0.25 - 4 * w0, e00 + 4 * w0 + 0.25, 2500)
    sp, mono = agg.spectra(E, sig, T), agg.monomer_reference(E, sig, T)
    return {"davydov_meV": [float(x) for x in wd], "split_meV": float(wd[-1] - wd[0]) if len(wd) > 1 else 0.0,
            "I00_I01": sp["I00"] / sp["I0nu"][0], "I00_I01_monomer": mono["I00"] / mono["I0nu"][0],
            "N_coh": sp["I00"] / mono["I00"], "emission": summarize(E, sp["emission"]),
            "emission_monomer": summarize(E, mono["emission"]), "charges": f"INDO/S–CIS S{k + 1}"}


def photophysics(s0, s1, t1, T=300.0, **kw):
    from .spectra import emitter_spectra, summarize
    from .tvcf import Emitter
    em = Emitter(s0, s1, t1, **kw)
    r = em.rates(T)
    b = emitter_spectra(s0, s1, None, T)
    fl = summarize(*b["fluorescence"])
    out = {k: r[k] for k in ("k_r_S1", "k_IC_S1", "k_ISC", "k_RISC", "tau_prompt_s", "tau_delayed_s", "PLQY_total")}
    if "multistate" in r:
        ms = r["multistate"]
        out.update(tau_delayed_s=ms["tau_delayed_s"], PLQY_total=ms["PLQY_total"],
                   k_RISC_app=ms.get("k_RISC_app"), RISC_share=ms["RISC_share"])
    out["fluorescence"] = fl
    out["dE_ST_eV"] = em.e_s1 - em.e_t1
    return out
