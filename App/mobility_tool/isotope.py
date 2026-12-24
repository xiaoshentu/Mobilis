# -*- coding: utf-8 -*-
"""Isotope effect on hopping transport with quantum nuclear tunneling (command `isotope`).

Within the Born–Oppenheimer approximation an isotope substitution changes neither the potential-energy surfaces nor
the equilibrium geometries: the Cartesian Hessians H of the neutral molecule and the ion and the displacement Δx
between their minima stay the same; only the masses change. The isotopologue is therefore treated exactly (within the
harmonic, displaced-oscillator picture of the FGR rate) by rebuilding the mass-weighted Hessian M^-½ H M^-½ with the
new masses, diagonalizing it again and projecting the same Δx on the new normal modes:

    ΔQ'_k = L'_kᵀ M'^½ Δx,   λ'_k = ½ ω'_k² ΔQ'_k²,   S'_k = λ'_k / ħω'_k

All modes mix again, so there is no need to guess which modes are "C–H modes". The total reorganization energy
½ ΔxᵀHΔx does not depend on the masses (test), hence a classical (Marcus) rate shows no isotope effect, while the
FGR rate (tunneling.FGRRate) decreases when the modes carrying λ become softer: fewer quantum (tunneling) channels.
Predicted negative isotope effects: Y. Jiang, H. Geng, W. Shi, Q. Peng, X. Zheng, Z. Shuai, J. Phys. Chem. Lett. 5,
2267 (2014) (alkyl-deuterated NDI −18 %, ¹³C backbone −7 %; rubrene, tetracene ≈ 0); Phys. Chem. Chem. Phys. 17 (2015), doi:10.1039/C4CP04826A.

Not included: frequency changes and Duschinsky rotation between the two surfaces (the FGR rate uses displaced
oscillators, as `tunneling`), the effect of zero-point motion on the lattice and on the couplings J (J is taken as
mass independent, so μ(iso)/μ(H) = k(iso)/k(H) for the zero-field random-walk tensor), anharmonicity.

Substitution specification (several joined by "+"):
    D, T, 13C, 15N, 18O, 34S, 37Cl        every atom of that element
    D@aromatic   H on a carbon with three neighbours (sp², aromatic / vinylic)
    D@alkyl      H on a carbon with four neighbours (sp³: alkyl chains, methyl)
    D@N, D@O, D@S  H on that heteroatom (N–H, O–H, S–H)
    13C@1,3,7-12  atoms by number (1-based, as in the input file)
    X@1,2=2.5     explicit mass / amu for the listed atoms (any element)
"""
import csv

import numpy as np

from .decomposition import (AMU2ME, BOHR2ANG, HARTREE2EV, find_bonds, kabsch_align, match_equivalent_atoms,
                            normal_modes, permute_state)

# mass / amu of the heavy isotopes (AME 2020)
ISOTOPES = {"D": ("H", 2.01410178), "T": ("H", 3.01604928), "13C": ("C", 13.00335484), "15N": ("N", 15.00010889),
            "18O": ("O", 17.99915961), "34S": ("S", 33.96786701), "37Cl": ("Cl", 36.96590260)}
SITES = ("aromatic", "alkyl", "N", "O", "S")


def _atom_numbers(text, n):
    out = []
    for part in text.split(","):
        part = part.strip()
        if not part:
            continue
        if "-" in part:
            a, b = part.split("-", 1)
            out += list(range(int(a), int(b) + 1))
        else:
            out.append(int(part))
    bad = [k for k in out if k < 1 or k > n]
    if bad:
        raise ValueError(f"atom numbers out of range 1–{n}: {bad}")
    return [k - 1 for k in out]


def _h_sites(symbols, coords, site):
    """Indices of H atoms bound to the given kind of site (aromatic / alkyl carbon, or N, O, S)."""
    bonds = find_bonds(symbols, coords)
    nb = [[] for _ in symbols]
    for i, j in bonds:
        nb[i].append(j)
        nb[j].append(i)
    out = []
    for h, s in enumerate(symbols):
        if s != "H" or not nb[h]:
            continue
        a = min(nb[h], key=lambda k: np.linalg.norm(np.asarray(coords[k]) - np.asarray(coords[h])))
        if site in ("N", "O", "S"):
            if symbols[a] == site:
                out.append(h)
        elif symbols[a] == "C":
            if (site == "aromatic" and len(nb[a]) <= 3) or (site == "alkyl" and len(nb[a]) >= 4):
                out.append(h)
    return out


def parse_spec(spec, symbols, coords):
    """{atom index: new mass / amu} for a substitution specification (see the module docstring)."""
    masses = {}
    for term in str(spec).split("+"):
        term = term.strip()
        if not term:
            continue
        iso, _, site = term.partition("@")
        mass_override = None
        if "=" in site:
            site, m = site.split("=", 1)
            mass_override = float(m)
        if iso not in ISOTOPES and mass_override is None:
            raise ValueError(f"unknown isotope {iso!r} (known: {', '.join(ISOTOPES)}; or X@atoms=mass)")
        elem, mass = ISOTOPES.get(iso, (None, None))
        if mass_override is not None:
            mass = mass_override
        if not site:
            idx = [k for k, s in enumerate(symbols) if s == elem]
        elif site in SITES:
            if elem != "H":
                raise ValueError(f"site {site!r} applies to hydrogen isotopes only ({term})")
            idx = _h_sites(symbols, coords, site)
        else:
            idx = _atom_numbers(site, len(symbols))
            if elem is not None and mass_override is None:
                wrong = [k + 1 for k in idx if symbols[k] != elem]
                if wrong:
                    raise ValueError(f"{term}: atoms {wrong} are not {elem}")
        if not idx:
            raise ValueError(f"{term}: no atom matches")
        for k in idx:
            masses[k] = float(mass)
    if not masses:
        raise ValueError(f"empty substitution {spec!r}")
    return masses


def modes(state, other_coords, masses):
    """Normal modes of one surface with the given masses: rows {freq_cm-1, S, lambda_meV}, the Cartesian
    (normalized) mode vectors for matching, and the total λ / meV."""
    x0 = np.asarray(state["coords"], float)
    other = kabsch_align(x0, np.asarray(other_coords, float), masses)
    dx = ((other - x0) / BOHR2ANG).ravel()
    freq, L, w2, _ = normal_modes(state["hessian"], masses, x0)
    sm = np.repeat(np.sqrt(np.asarray(masses) * AMU2ME), 3)
    dq = L.T @ (sm * dx)
    lam = 0.5 * w2 * dq ** 2
    om = np.sqrt(np.abs(w2))
    S = np.where(w2 > 0, lam / np.where(om > 0, om, 1), 0.0)
    rows = [{"mode": i + 1, "freq_cm-1": float(f), "S": float(s), "lambda_meV": float(l * HARTREE2EV * 1000)}
            for i, (f, s, l) in enumerate(zip(freq, S, lam))]
    cart = L / sm[:, None]
    cart /= np.linalg.norm(cart, axis=0)
    lam_total = 0.5 * dx @ state["hessian"] @ dx * HARTREE2EV * 1000
    return rows, cart, float(lam_total)


def read_pair(neutral, ion, match_atoms=True):
    """Neutral and ion freq calculations (fchk, Gaussian log, ORCA hess) in the same atom order."""
    from .gaussian_io import read_fchk_hessian
    neu, io = read_fchk_hessian(neutral), read_fchk_hessian(ion)
    if neu["symbols"] != io["symbols"]:
        raise ValueError("the two frequency calculations have different atoms or atom order")
    if match_atoms:
        perm, _, _ = match_equivalent_atoms(neu["coords"], io["coords"], neu["masses"], neu["symbols"])
        if not np.array_equal(perm, np.arange(len(perm))):
            io = permute_state(io, perm)
    return neu, io


def isotopologue(neu, io, mass_map=None):
    """Mode sets (neutral surface, ion surface) with the masses of the input files changed by mass_map."""
    m = np.array(neu["masses"], float)
    for k, v in (mass_map or {}).items():
        m[k] = v
    rn, cn, ln = modes(neu, io["coords"], m)
    ri, ci, li = modes(io, neu["coords"], m)
    return {"masses": m, "neutral": rn, "ion": ri, "cart": (cn, ci), "lambda_total_meV": (ln, li)}


def mode_list(iso, min_s=0.0):
    return [(r["freq_cm-1"], r["S"]) for surf in ("neutral", "ion") for r in iso[surf]
            if r["freq_cm-1"] > 0 and r["S"] > min_s]


def k0(mode_pairs, T, lam_out=0.0, classical_below=0.0):
    """FGR k/|V|² at ΔG = 0 and the total λ (eV)."""
    from .tunneling import FGRRate
    f = FGRRate(mode_pairs, T, lam_cl=lam_out, classical_below_cm=classical_below, emax=0.004, de=0.002)
    return float(f.k_over_v2(0.0)), f.lam


def match_modes(cart_a, cart_b):
    """One-to-one assignment of the modes b to the modes a by the largest overlap of the Cartesian mode vectors."""
    from scipy.optimize import linear_sum_assignment
    ov = np.abs(cart_a.T @ cart_b)
    ra, cb = linear_sum_assignment(-ov)
    out = np.empty(cart_a.shape[1], int)
    out[ra] = cb
    return out, ov[ra, cb]


def mode_contributions(ref, iso, T, lam_out=0.0, classical_below=0.0, min_lambda_meV=0.1):
    """Contribution of each mode to ln[k(ref)/k(iso)]: the mode (ω, S) of the reference is replaced by its partner in
    the isotopologue (largest overlap of the Cartesian vectors), all other modes kept. The contributions add up to the
    full ln ratio only to first order (the sum is reported for comparison); modes that mix strongly (overlap < 0.8)
    are flagged. Returns rows sorted by contribution."""
    base = mode_list(ref)
    k_ref, _ = k0(base, T, lam_out, classical_below)
    rows = []
    for si, surf in enumerate(("neutral", "ion")):
        partner, ov = match_modes(ref["cart"][si], iso["cart"][si])
        for i, r in enumerate(ref[surf]):
            if r["lambda_meV"] < min_lambda_meV or r["freq_cm-1"] <= 0:
                continue
            p = iso[surf][partner[i]]
            swapped = [(m["freq_cm-1"], m["S"]) for surf2 in ("neutral", "ion") for j, m in enumerate(ref[surf2])
                       if m["freq_cm-1"] > 0 and m["S"] > 0 and not (surf2 == surf and j == i)]
            if p["freq_cm-1"] > 0 and p["S"] > 0:
                swapped.append((p["freq_cm-1"], p["S"]))
            k_sw, _ = k0(swapped, T, lam_out, classical_below)
            rows.append({"surface": surf, "mode": r["mode"], "freq_cm-1": r["freq_cm-1"], "lambda_meV": r["lambda_meV"],
                         "S": r["S"], "freq_iso_cm-1": p["freq_cm-1"], "lambda_iso_meV": p["lambda_meV"],
                         "S_iso": p["S"], "overlap": float(ov[i]),
                         "dln_k": float(np.log(k_ref / k_sw)) if k_sw > 0 else float("nan")})
    rows.sort(key=lambda x: -x["dln_k"])
    return rows


def lambda_weighted_freq(iso):
    lam = sum(r["lambda_meV"] for s in ("neutral", "ion") for r in iso[s] if r["freq_cm-1"] > 0)
    return sum(r["lambda_meV"] * r["freq_cm-1"] for s in ("neutral", "ion") for r in iso[s]
               if r["freq_cm-1"] > 0) / lam if lam > 0 else 0.0


def isotope_effect(neutral, ion, specs, temps=(300.0,), lam_out=0.0, classical_below=0.0, match_atoms=True,
                   decompose_T=None, pair=None):
    """k_FGR(iso)/k_FGR(natural) for each substitution and temperature. pair: (neu, ion) states already read
    (instead of the file names). Result: {"natural": {...}, "isotopologues": [{spec, n_substituted, ratio rows,
    mode contributions}], ...}."""
    neu, io = pair if pair is not None else read_pair(neutral, ion, match_atoms)
    ref = isotopologue(neu, io)
    temps = [float(t) for t in temps]
    k_ref = {T: k0(mode_list(ref), T, lam_out, classical_below)[0] for T in temps}
    out = {"symbols": list(neu["symbols"]), "temps": temps, "lam_out_eV": lam_out,
           "classical_below_cm": classical_below,
           "natural": {"lambda1_meV": ref["lambda_total_meV"][0], "lambda2_meV": ref["lambda_total_meV"][1],
                       "omega_lambda_cm": lambda_weighted_freq(ref), "modes_neutral": ref["neutral"],
                       "modes_ion": ref["ion"]},
           "isotopologues": []}
    for spec in specs:
        mm = parse_spec(spec, neu["symbols"], neu["coords"])
        iso = isotopologue(neu, io, mm)
        rows = []
        for T in temps:
            k_iso, lam = k0(mode_list(iso), T, lam_out, classical_below)
            rows.append({"T_K": T, "k_ratio_iso_over_natural": k_iso / k_ref[T],
                         "mu_ratio_natural_over_iso": k_ref[T] / k_iso,
                         "isotope_effect_percent": 100 * (k_iso / k_ref[T] - 1), "lambda_eV": lam,
                         "marcus_ratio": 1.0})
        ent = {"spec": spec, "n_substituted": len(mm), "atoms": sorted(k + 1 for k in mm),
               "lambda1_meV": iso["lambda_total_meV"][0], "lambda2_meV": iso["lambda_total_meV"][1],
               "lambda_normal_modes_meV": sum(r["lambda_meV"] for s in ("neutral", "ion") for r in iso[s]),
               "omega_lambda_cm": lambda_weighted_freq(iso), "rows": rows,
               "modes_neutral": iso["neutral"], "modes_ion": iso["ion"]}
        if decompose_T:
            c = mode_contributions(ref, iso, float(decompose_T), lam_out, classical_below)
            k_iso, _ = k0(mode_list(iso), float(decompose_T), lam_out, classical_below)
            k_r, _ = k0(mode_list(ref), float(decompose_T), lam_out, classical_below)
            ent["contributions"] = {"T_K": float(decompose_T), "rows": c, "sum_dln_k": float(sum(r["dln_k"] for r in c)),
                                    "exact_dln_k": float(np.log(k_r / k_iso))}
        out["isotopologues"].append(ent)
    return out


def write_modes_csv(rows, path):
    with open(path, "w", newline="", encoding="utf-8-sig") as fh:
        w = csv.DictWriter(fh, fieldnames=["mode", "freq_cm-1", "S", "lambda_meV"])
        w.writeheader()
        w.writerows(rows)


def safe_name(spec):
    return "".join(c if c.isalnum() else "_" for c in spec).strip("_")
