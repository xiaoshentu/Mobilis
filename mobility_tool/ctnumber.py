"""Charge-transfer number of excited states from fragment-based transition-density analysis (ct-number), and the
frontier-orbital ratios R_A, R_D of donor and acceptor building blocks (fmo-ratio).

Transition density of state n in the AO basis from the configurations printed by Gaussian TD (i → a, coefficient
c_ia; de-excitations ignored, as in hole-electron):  T = Σ_ia c_ia C_i C_aᵀ.  Löwdin orthogonalized (
Plasser & Lischka, J. Chem. Theory Comput. 8, 2777 (2012)):

    T_L = S^½ T S^½,    Ω_AB = Σ_{μ∈A, ν∈B} (T_L)_μν²,     Ω = Σ_AB Ω_AB

    CT  = Σ_{A≠B} Ω_AB / Ω       0: local excitation, 1: full charge transfer between fragments
    hole on A:      Σ_B Ω_AB / Ω;   electron on B:  Σ_A Ω_AB / Ω
    PR  = 1 / Σ_A [(hole_A + elec_A)/2]²       participation ratio (number of fragments involved)

S from the MO coefficients of the fchk, S = (C Cᵀ)⁻¹ (all basis functions kept); with linearly dependent functions
removed (fewer MOs than AOs) the pseudo-inverse is used, which is exact on the space spanned by the MOs.

Lin, Wetzelaer, Blom & Andrienko, Front. Chem. 9, 800027 (2021) split TADF emitters into the core and the two
bridge + arm pairs and use CT(S1) − CT(Tn) > 0.5 for a near-degenerate triplet Tn (|E(S1) − E(Tn)| < 0.1 eV) as a
proxy of a sizeable spin–orbit coupling (El-Sayed rule). With Mobilis the SOC itself can be computed (batch2-gen →
socnac → risc-rank / tadf); the CT number is the cheap prescreen.

fmo-ratio (Lin 2021, after Blaskovits et al.):
    R_A = (E_LUMO^A − E_HOMO^A) / (E_LUMO^A − E_HOMO^D),   R_D = (E_LUMO^D − E_HOMO^D) / (E_LUMO^A − E_HOMO^D)
from separate calculations of the donor and acceptor fragments (capped with H). R ≫ 1: the lowest excitations are
CT; R ≲ 1.2: a local excitation of that fragment competes (locally excited T1)."""
import re

import numpy as np


def parse_fragments(specs, natom):
    """['core=1-20', 'arms=21-60'] or ['1-20'] (the rest becomes a second fragment). Returns {name: [0-based]}."""
    from .orbcomp import parse_ranges
    frags = {}
    for k, s in enumerate(specs):
        name, rng = (s.split("=", 1) if "=" in s else (f"F{k + 1}", s))
        frags[name.strip()] = parse_ranges(rng, natom)
    used = set(i for v in frags.values() for i in v)
    if len(used) != sum(len(v) for v in frags.values()):
        raise ValueError("fragments overlap")
    rest = [i for i in range(natom) if i not in used]
    if rest:
        frags["rest"] = rest
    if len(frags) < 2:
        raise ValueError("at least two fragments are needed")
    return frags


def lowdin_vectors(wfn):
    """O = S^½ C (orthonormal columns)."""
    C = wfn.Ca
    M = C @ C.T
    if C.shape[0] == C.shape[1]:
        S = np.linalg.inv(M)
    else:
        S = np.linalg.pinv(M)
    w, U = np.linalg.eigh(0.5 * (S + S.T))
    Sh = (U * np.sqrt(np.clip(w, 0, None))) @ U.T
    return Sh @ C


def list_states(log):
    """[(number, multiplicity text, E eV, f)] of the last TD block."""
    txt = open(log, encoding="utf-8", errors="ignore").read()
    blocks = [m.start() for m in re.finditer(r"Excitation energies and oscillator strengths:", txt)]
    if not blocks:
        raise ValueError(f"{log}: no TD excitation block")
    out = []
    for m in re.finditer(r"Excited State\s+(\d+):\s+(\S+)\s+([-\d.]+) eV\s+[-\d.]+ nm\s+f=([-\d.]+)",
                         txt[blocks[-1]:]):
        out.append((int(m.group(1)), m.group(2), float(m.group(3)), float(m.group(4))))
    return out


def ct_analysis(wfn, log, state, frags, O=None):
    from .orbplot import parse_td_configs
    configs, e, mult = parse_td_configs(log, state)
    if not configs:
        raise ValueError(f"state {state}: no configurations printed (use IOp(9/40=3) or a smaller threshold)")
    if any(c[3] == "B" for c in configs):
        raise ValueError("unrestricted TD outputs are not supported (closed-shell ground states only)")
    if O is None:
        O = lowdin_vectors(wfn)
    T = np.zeros((O.shape[0], O.shape[0]))
    for i, a, c, _ in configs:
        T += c * np.outer(O[:, i - 1], O[:, a - 1])
    names = list(frags)
    bf = wfn.atom_of_bf
    idx = [np.where(np.isin(bf, frags[n]))[0] for n in names]
    Om = np.array([[float((T[np.ix_(ia, ib)] ** 2).sum()) for ib in idx] for ia in idx])
    tot = Om.sum()
    if tot <= 0:
        raise ValueError(f"state {state}: zero transition density")
    Om /= tot
    hole = Om.sum(1)
    elec = Om.sum(0)
    ct = float(1.0 - np.trace(Om))
    pr = float(1.0 / (((hole + elec) / 2) ** 2).sum())
    return {"state": state, "multiplicity": mult, "E_eV": e, "CT": ct, "PR": pr, "omega_total": float(tot),
            "fragments": names, "Omega": Om.tolist(), "hole": dict(zip(names, hole.tolist())),
            "electron": dict(zip(names, elec.tolist())), "n_configs": len(configs)}


def analyse_states(fchk, log, frag_specs, states=None):
    from .wavefunction import Wavefunction
    wfn = Wavefunction(fchk)
    if wfn.open_shell:
        raise ValueError(f"{fchk}: open-shell wavefunction (closed-shell ground states only)")
    frags = parse_fragments(frag_specs, len(wfn.Z))
    avail = list_states(log)
    if states:
        avail = [s for s in avail if s[0] in states]
    O = lowdin_vectors(wfn)
    rows = []
    for n, mult, e, f in avail:
        r = ct_analysis(wfn, log, n, frags, O)
        r["f"] = f
        rows.append(r)
    lab = {}
    for r in rows:
        key = "S" if r["multiplicity"].lower().startswith("singlet") else (
            "T" if r["multiplicity"].lower().startswith("triplet") else "X")
        lab[key] = lab.get(key, 0) + 1
        r["label"] = f"{key}{lab[key]}"
    return {"fchk": str(fchk), "log": str(log), "fragments": {k: [i + 1 for i in v] for k, v in frags.items()},
            "states": rows}


def summary(res, window=0.1, dct=0.5):
    """S1, T1, ΔEST, and the triplets within `window` eV of S1 with CT(S1) − CT(Tn) > dct (Lin 2021)."""
    S = [r for r in res["states"] if r["label"].startswith("S")]
    T = [r for r in res["states"] if r["label"].startswith("T")]
    out = {}
    if S:
        out.update(S1_eV=S[0]["E_eV"], CT_S1=S[0]["CT"], f_S1=S[0]["f"])
    if T:
        out.update(T1_eV=T[0]["E_eV"], CT_T1=T[0]["CT"])
    if S and T:
        out["dEST_eV"] = S[0]["E_eV"] - T[0]["E_eV"]
        near = [t for t in T if abs(S[0]["E_eV"] - t["E_eV"]) < window]
        out["near_triplets"] = [{"label": t["label"], "E_eV": t["E_eV"], "CT": t["CT"],
                                 "dCT": S[0]["CT"] - t["CT"]} for t in near]
        out["tn_rule"] = any(abs(x["dCT"]) > dct for x in out["near_triplets"])
    return out


# ------------------------------------------------------------------------------------------------ FMO ratios
def frontier(path):
    """HOMO, LUMO (eV) from a fchk or a Gaussian output, or 'homo,lumo' given as numbers."""
    import os
    if not os.path.exists(path) and "," in path:
        h, l = (float(x) for x in path.split(","))
        return h, l
    if path.lower().endswith((".fchk", ".fch")):
        from .wavefunction import Wavefunction
        w = Wavefunction(path)
        o = w.orbitals()
        occ = [x for x in o if x["occ"] > 0]
        vir = [x for x in o if x["occ"] == 0]
        return occ[-1]["energy_eV"], vir[0]["energy_eV"]
    from .omegatune import HARTREE_EV
    txt = open(path, encoding="utf-8", errors="ignore").read()
    occ, vir = [], []
    for ln in txt.splitlines():
        s = ln.strip()
        if s.startswith("Alpha  occ. eigenvalues"):
            if vir:
                occ, vir = [], []
            occ += [float(v) for v in re.findall(r"-?\d+\.\d+", s.split("--", 1)[1].replace("-", " -"))]
        elif s.startswith("Alpha virt. eigenvalues") and occ:
            vir += [float(v) for v in re.findall(r"-?\d+\.\d+", s.split("--", 1)[1].replace("-", " -"))]
    if not occ or not vir:
        raise ValueError(f"{path}: no orbital energies")
    return occ[-1] * HARTREE_EV, vir[0] * HARTREE_EV


def fmo_ratios(donor, acceptor):
    hd, ld = donor
    ha, la = acceptor
    den = la - hd
    if den <= 0:
        raise ValueError("LUMO of the acceptor lies below the HOMO of the donor")
    ra = (la - ha) / den
    rd = (ld - hd) / den
    return {"HOMO_D": hd, "LUMO_D": ld, "HOMO_A": ha, "LUMO_A": la, "R_A": ra, "R_D": rd,
            "CT_favoured": bool(min(ra, rd) > 1.2)}
