# -*- coding: utf-8 -*-
"""Hopping units inside molecules (film-units, v2.1).

A molecule built from weakly coupled units (two triarylamine halves joined through an sp³ carbon, as in TAPC) carries
a localized carrier on one unit when the two units differ in energy by more than their coupling. Then the hopping
site is the unit, and a hop between the two units of the same molecule has to be added. Here every molecule of a
film is split into units and the network of units is written in the format of film-kmc (sites CSV + pairs CSV), so
that the usual mobility, μ(T), TOF and SCLC calculations run on it unchanged.

1. units: given as atom ranges per species, or found automatically: the sp³ carbons are removed from the bond graph
   of the reference geometry, connected parts with ≥ 6 heavy atoms are the units, and the remaining atoms are given
   to the nearest unit along the bonds;
2. unit orbitals: for every molecule and frame (MD coordinates), the n frontier orbitals of the whole molecule (EHT;
   HOMO … HOMO−(n−1) for holes, LUMO … LUMO+(n−1) for electrons, n = number of units) are rotated among themselves
   so that each lies as far as possible on one unit (Pipek–Mezey localization with Mulliken populations of the units,
   Jacobi sweeps). Because the rotation stays within the frontier space, the Hamiltonian in the unit orbitals gives
   the unit energies ε_u (diagonal) and the intramolecular coupling J_intra (off-diagonal) directly;
3. intermolecular unit couplings: J between the unit orbitals of neighbouring molecules (pairs of the film-couplings
   CSV, same images), Löwdin-orthogonalized: J_eff = (J − S(ε_a + ε_b)/2)/(1 − S²);
4. unit site energies: E_u = E_mol (site-disorder, the delocalized charge change) + conformational part ∓(ε_u − ε̄)
   (holes: −, electrons: +; ε̄ = mean over all units of the species and frames; --eps-scale) + localization part
   (Δq_u − Δq)·φ_env: the charge change of the ion restricted to unit u (normalized to the carrier charge) in the
   potential of the permanent charges of the neighbours, minus the delocalized one. v2.3: with induction=True the
   localization part is the full site-energy difference in the polarizable environment (static + induction, Thole
   model of site-disorder): a localized charge polarizes its neighbours more strongly than the spread one.
5. unit reorganization energies (v2.3, unit_lambda_*): explicit values, or factors from the atom decomposition of the
   whole-molecule λ (harmonic, neutral and ion frequency outputs): λ_u = λ_mol · (λ_u^share / λ_harm) / p_u², with
   p_u the fraction of the ion charge on unit u in that calculation (harmonic response ∝ charge²: a charge spread over
   two units gives each half the displacement and a quarter of the energy). Capped unit fragments (--export-fragments)
   allow a direct four-point calculation of each unit.

Diagnostics per species: localization of the unit orbitals (population on their unit), rms J_intra, σ of the unit
energies, and the fraction of molecules with |ε_0 − ε_1| > 2|J_intra| (carrier localized on one unit; otherwise the
molecule is better kept as one site)."""
import itertools
import re

import numpy as np

from . import filmexc as FE

COUL = 14.399645
CARRIERS = ("hole", "electron")
COV = {"H": 0.31, "C": 0.76, "N": 0.71, "O": 0.66, "F": 0.57, "S": 1.05, "P": 1.07, "Si": 1.11, "B": 0.84,
       "Cl": 1.02, "Br": 1.2, "I": 1.39, "Se": 1.2, "Ir": 1.41, "Pt": 1.36, "Zn": 1.22, "Cu": 1.32, "Al": 1.21}
UNITS_ONE = "{res}: the automatic split finds only one unit (no sp³ carbon between two conjugated parts); give the " \
            "atom ranges, e.g. {res}=1-40;41-80"
ULAM_SYNTAX = "--unit-lambda {it}: expected RES=λ, RES=λ1,λ2 (one per unit, eV) or RES=neutral_freq,ion_freq (outputs)"
ULAM_NEED_PARENT = "--unit-lambda {res}: the factors from the decomposition need the λ of the molecule: give --lambda-json"
ULAM_COUNT = "--unit-lambda {res}: {n} values for {m} units"
ULAM_FEW_P = "{res} unit {u}: only {p:.0%} of the ion charge in the decomposed calculation; factor taken from an equivalent unit"
ULAM_NO_EQ = "{res} unit {u}: only {p:.0%} of the ion charge and no equivalent unit; the molecular λ is used"
UNITS_SYNTAX = "--units {it}: expected RES=auto or RES=1-40;41-80 (atom numbers from 1, every atom in one unit)"


# ---------------------------------------------------------------------------------------------- units
def bonds(symbols, Y):
    Y = np.asarray(Y, float)
    r = np.array([COV.get(s, 0.8) for s in symbols])
    d = np.linalg.norm(Y[:, None] - Y[None], axis=-1)
    B = (d < 1.2 * (r[:, None] + r[None])) & (d > 0.1)
    return B


def _components(nodes, B):
    nodes = set(nodes)
    out = []
    while nodes:
        st = [nodes.pop()]
        comp = set(st)
        while st:
            a = st.pop()
            for b in np.where(B[a])[0]:
                if b in nodes:
                    nodes.discard(b)
                    comp.add(b)
                    st.append(b)
        out.append(sorted(comp))
    return out


def auto_units(symbols, Y, min_heavy=6):
    """Atom index lists of the units: sp³ carbons (four bonded neighbours) removed, parts with ≥ min_heavy heavy atoms
    are units, the other atoms join the nearest unit along the bonds (ties: the first unit)."""
    B = bonds(symbols, Y)
    n = len(symbols)
    heavy = [i for i in range(n) if symbols[i] != "H"]
    sp3 = {i for i in heavy if symbols[i] == "C" and B[i].sum() >= 4}
    parts = [c for c in _components([i for i in heavy if i not in sp3], B) if len(c) >= min_heavy]
    if len(parts) < 2:
        return [list(range(n))]
    lab = -np.ones(n, int)
    front = []
    for u, c in enumerate(sorted(parts, key=min)):
        lab[c] = u
        front += c
    while front:                                    # breadth-first growth of all units at once
        nxt = []
        for a in front:
            for b in np.where(B[a])[0]:
                if lab[b] < 0:
                    lab[b] = lab[a]
                    nxt.append(b)
        front = nxt
    lab[lab < 0] = 0
    return [sorted(np.where(lab == u)[0].tolist()) for u in range(lab.max() + 1)]


def parse_units(spec, n_atoms):
    """'1-40;41-80' → [[0..39], [40..79]] (every atom exactly once)."""
    units = []
    for part in re.split(r"[;|]", spec):
        idx = []
        for rng in part.split(","):
            rng = rng.strip()
            if not rng:
                continue
            a, _, b = rng.partition("-")
            idx += list(range(int(a) - 1, int(b or a)))
        if idx:
            units.append(sorted(idx))
    allx = sorted(i for u in units for i in u)
    if allx != list(range(n_atoms)):
        raise ValueError(f"the units must contain every atom 1–{n_atoms} exactly once")
    return units


# ---------------------------------------------------------------------------------------------- orbitals
def _ao_atoms(shells, nbf):
    from .eht import NSPH
    a = np.empty(nbf, int)
    for sh in shells:
        a[sh["offset"]:sh["offset"] + NSPH[sh["l"]]] = sh["atom"]
    return a


def localize(C, S, ao_unit, n_units, sweeps=20):
    """Rotation V (n × n, orthogonal) of the frontier orbitals C (nbf × n) that maximizes Σ_k Σ_u P_u(k)² (Pipek–Mezey
    with unit populations), the unit of each rotated orbital (one orbital per unit) and the populations P (n × units).
    """
    n = C.shape[1]
    SC = S @ C
    W = [0.5 * (C[ao_unit == u].T @ SC[ao_unit == u] + SC[ao_unit == u].T @ C[ao_unit == u]) for u in range(n_units)]
    V = np.eye(n)

    def pops(V):
        return np.array([[V[:, k] @ W[u] @ V[:, k] for u in range(n_units)] for k in range(n)])
    th = np.linspace(0, np.pi, 181)[:-1]
    for _ in range(sweeps):
        changed = False
        for p, q in itertools.combinations(range(n), 2):
            best, bt = None, 0.0
            for t in th:
                c, s = np.cos(t), np.sin(t)
                vp, vq = c * V[:, p] + s * V[:, q], -s * V[:, p] + c * V[:, q]
                f = sum((vp @ w @ vp) ** 2 + (vq @ w @ vq) ** 2 for w in W)
                if best is None or f > best + 1e-12:
                    best, bt = f, t
            if abs(bt) > 1e-9:
                c, s = np.cos(bt), np.sin(bt)
                V[:, p], V[:, q] = c * V[:, p] + s * V[:, q], -s * V[:, p] + c * V[:, q]
                changed = True
        if not changed:
            break
    P = pops(V)
    perm = max(itertools.permutations(range(n)), key=lambda pr: sum(P[k, pr[k]] for k in range(n)))
    order = np.argsort(perm)                         # orbital that belongs to unit u
    return V[:, order], P[order]


def mol_eht(symbols, X):
    """EHT of one molecule with its basis (shells, nbf)."""
    from .eht import eht, build_basis
    r = eht(list(symbols), X)
    r["shells"], r["nbf"], _ = build_basis(list(symbols), X)
    return r


def unit_orbitals(r, units, carrier):
    """Unit orbitals of one carrier from the EHT result r of the molecule (mol_eht): AO coefficients (nbf × n_u),
    ε_u (eV), H in the unit orbitals (n × n, eV), populations on their own unit."""
    n = len(units)
    h = r["nocc"] - 1
    cols = list(range(h - n + 1, h + 1)) if carrier == "hole" else list(range(h + 1, h + 1 + n))
    C = r["C"][:, cols]
    e = r["e"][cols]
    atom_unit = np.empty(sum(len(u) for u in units), int)
    for u, idx in enumerate(units):
        atom_unit[idx] = u
    ao_unit = atom_unit[_ao_atoms(r["shells"], r["nbf"])]
    if n == 1:
        V, P = np.eye(1), np.ones((1, 1))
    else:
        V, P = localize(C, r["S"], ao_unit, n)
    Hu = V.T @ np.diag(e) @ V
    return {"C": C @ V, "eps": np.diag(Hu).copy(), "H": Hu, "pop": np.diag(P).copy(), "shells": r["shells"],
            "nbf": r["nbf"]}


def inter_couplings(A, B):
    """J_eff (eV, n_A × n_B) between the unit orbitals of two molecules (Löwdin-orthogonalized)."""
    from .eht import _coupling_block
    sab, hab = _coupling_block({"shells": A["shells"], "nbf": A["nbf"]}, {"shells": B["shells"], "nbf": B["nbf"]})
    J = A["C"].T @ hab @ B["C"]
    S = A["C"].T @ sab @ B["C"]
    return (J - 0.5 * (A["eps"][:, None] + B["eps"][None, :]) * S) / (1 - S ** 2)


# ---------------------------------------------------------------------------------------------- electrostatics
def env_potential(mols, species, I, box, R=20.0):
    """Potential (e/Å) of the permanent charges of all other molecules within R (centroid distance; x, y images,
    and z images for a 4-row box) at the atoms of molecule I."""
    cen = mols[I]["c"]
    C = np.array([m["c"] for m in mols])
    X, q = [], []
    for s in FE.xy_shifts(box, R):
        near = np.where(np.linalg.norm(C + s - cen, axis=1) <= R)[0]
        for j in near:
            if j == I and np.linalg.norm(s) < 1e-9:
                continue
            X.append(mols[j]["X"] + s)
            q.append(species[mols[j]["res"]]["q0"])
    if not X:
        return np.zeros(len(mols[I]["X"]))
    X, q = np.concatenate(X), np.concatenate(q)
    return (q[None, :] / np.linalg.norm(mols[I]["X"][:, None, :] - X[None], axis=-1)).sum(1)


def unit_dq(dq, units, charge):
    """Charge change restricted to each unit, normalized to the carrier charge (the rest spread evenly)."""
    out = []
    for idx in units:
        d = np.zeros_like(dq)
        d[idx] = dq[idx] + (charge - dq[idx].sum()) / len(idx)
        out.append(d)
    return out


# ---------------------------------------------------------------------------------------------- unit λ
CAP = {"C": 1.09, "N": 1.01, "O": 0.96, "S": 1.34, "Si": 1.48, "B": 1.19, "P": 1.42}


def cap_fragment(symbols, Y, idx):
    """Unit fragment with hydrogen caps on the cut bonds (along the bond, X–H length of the unit atom). Returns
    (symbols, coordinates, number of caps)."""
    Y = np.asarray(Y, float)
    B = bonds(list(symbols), Y)
    inside = set(int(i) for i in idx)
    sym = [symbols[i] for i in sorted(inside)]
    X = [Y[i] for i in sorted(inside)]
    n = 0
    for i in sorted(inside):
        for j in np.where(B[i])[0]:
            if int(j) in inside:
                continue
            v = Y[j] - Y[i]
            X.append(Y[i] + v / np.linalg.norm(v) * CAP.get(symbols[i], 1.09))
            sym.append("H")
            n += 1
    return sym, np.array(X), n


def export_fragments(outdir, species, units):
    """<res>_u<k>.xyz: capped unit fragments for a four-point λ (reorg-gen) of each unit. Returns the files."""
    import os
    from .gaussian_io import write_xyz
    os.makedirs(outdir, exist_ok=True)
    out = []
    for res, us in units.items():
        sp = species[res]
        for u, idx in enumerate(us):
            sym, X, n = cap_fragment(sp["symbols"], sp["Y"], idx)
            f = os.path.join(outdir, f"{res}_u{u + 1}.xyz")
            write_xyz(f, [(s_, *map(float, x)) for s_, x in zip(sym, X)], f"{res} unit {u + 1}: {len(idx)} atoms + {n} H caps")
            out.append(f)
    return out


def _composition(symbols, idx):
    return tuple(sorted(symbols[i] for i in idx))


def unit_lambda_decomp(sp, us, neutral, ion, state, p_min=0.3, res=None):
    """Factors λ_u / λ_mol of the units of one species from the atom decomposition of the harmonic λ (both states,
    decomposition.decompose_reorg on the two frequency outputs) and the ion-charge fraction p_u of each unit in that
    calculation (Δq of the species for `state`). Returns {factors, p, share, lambda_harm_meV, notes}."""
    from .decomposition import decompose_reorg
    from .polar import match_atoms
    d = decompose_reorg(neutral, ion)
    sym_f = [r["element"] for r in d["neutral"]["atoms"]]
    lam_f = np.array([a["lambda_meV"] + b["lambda_meV"] for a, b in zip(d["neutral"]["atoms"], d["ion"]["atoms"])])
    from .gaussian_io import read_fchk_hessian
    X_f = np.asarray(read_fchk_hessian(neutral)["coords"], float)
    perm, _ = match_atoms(sp["symbols"], sp["Y"], sym_f, X_f)
    lam_a = lam_f[np.asarray(perm)]
    tot = float(lam_a.sum())
    dq, p_src = None, "species"
    if str(neutral).lower().endswith((".log", ".out")) and str(ion).lower().endswith((".log", ".out")):
        try:                                          # charge change in the decomposed calculation itself
            from .interaction import read_charges
            q1, _ = read_charges(ion)
            q0, _ = read_charges(neutral)
            if len(q1) == len(q0) == len(perm):
                dq, p_src = (np.asarray(q1) - np.asarray(q0))[np.asarray(perm)], "outputs"
        except ValueError:
            dq = None
    if dq is None:
        dq = np.asarray(sp["dq"][state], float)
    qa = np.array([abs(dq[idx].sum()) for idx in us])
    p = qa / qa.sum() if qa.sum() > 0 else np.full(len(us), 1.0 / len(us))
    share = np.array([lam_a[idx].sum() for idx in us]) / tot
    f = np.full(len(us), np.nan)
    ok = p >= p_min
    f[ok] = share[ok] / p[ok] ** 2
    notes = []
    comp = [_composition(sp["symbols"], idx) for idx in us]
    for u in np.where(~ok)[0]:
        eq = [w for w in np.where(ok)[0] if comp[w] == comp[u]]
        if eq:
            f[u] = float(np.mean(f[eq]))
            notes.append(ULAM_FEW_P.format(res=res or sp["name"], u=u + 1, p=p[u]))
        else:
            f[u] = 1.0
            notes.append(ULAM_NO_EQ.format(res=res or sp["name"], u=u + 1, p=p[u]))
    return {"factors": [float(x) for x in f], "p": [float(x) for x in p], "share": [float(x) for x in share],
            "lambda_harm_meV": tot, "p_source": p_src, "notes": notes}


def _scale_lam(v, f):
    if isinstance(v, dict):
        out = dict(v)
        for k in ("q", "cl"):
            if k in out:
                out[k] = out[k] * f
        return out
    return float(v) * f


def _lam_total(v):
    return v["q"] + v.get("cl", 0.0) if isinstance(v, dict) else float(v)


def apply_unit_lambda(unit_sites, unit_pairs, lam_json, per_unit, units, carriers):
    """λ of the unit network for film-kmc. per_unit: {res: {"factors": [...]} or {"values": [...]} (eV)}. Units of a
    species with different λ get their own residue labels RES_u1, RES_u2 … in the sites and pairs (the gas-phase
    levels of the parent are copied to them). Returns the new film-lambda-like JSON (λ_out and levels kept)."""
    import copy
    LJ = copy.deepcopy(lam_json) if lam_json else {}
    LJ.setdefault("kmc", {})
    relabel = {}
    for res, d in per_unit.items():
        vals = d.get("factors") or d.get("values")
        if len(set(round(float(x), 4) for x in vals)) > 1:
            relabel[res] = [f"{res}_u{u + 1}" for u in range(len(units[res]))]
    report = {}
    for car in carriers:
        kp = LJ["kmc"].setdefault(car, {})
        lam0 = kp.get("lam")
        res_all = sorted({s["res"] for s in unit_sites})
        lam = {}
        for r in res_all:
            par = lam0[r] if isinstance(lam0, dict) else lam0
            d = per_unit.get(r)
            if d is None:
                if par is None:
                    raise ValueError(f"no λ for {r} ({car}): give --lambda-json or --unit-lambda {r}=…")
                lam[r] = par
                continue
            nu = len(units[r])
            vv = []
            for u in range(nu):
                if "factors" in d:
                    if par is None:
                        raise ValueError(ULAM_NEED_PARENT.format(res=r))
                    vv.append(_scale_lam(par, d["factors"][u]))
                else:
                    x = float(d["values"][u if len(d["values"]) > 1 else 0])
                    vv.append(_scale_lam(par, x / _lam_total(par)) if par is not None else x)
            if r in relabel:
                for u, lab in enumerate(relabel[r]):
                    lam[lab] = vv[u]
            else:
                lam[r] = vv[0]
            report.setdefault(r, {})[car] = [_lam_total(v) for v in vv]
        kp["lam"] = lam
        gas = kp.get("gas") or {}
        for r, labs in relabel.items():
            for lab in labs:
                if r in gas:
                    gas[lab] = dict(gas[r])
                elif len({s["res"] for s in unit_sites}) == 1:
                    gas[lab] = {"IP": 0.0, "EA": 0.0}
        if gas:
            kp["gas"] = gas
    for s in unit_sites:
        if s["res"] in relabel:
            s["res"] = relabel[s["res"]][s["unit"]]
    lab_of = {s["mol"]: s["res"] for s in unit_sites}
    for p in unit_pairs:
        p["res_i"], p["res_j"] = lab_of.get(p["i"], p["res_i"]), lab_of.get(p["j"], p["res_j"])
    LJ["unit_lambda"] = {"per_unit": per_unit, "lambda_eV": report, "labels": relabel}
    return LJ


# ---------------------------------------------------------------------------------------------- network
def _loc_induction(mols, species, i, box, R, us, carriers, r_pol):
    """Localization energies of each unit (static + induction) against the delocalized charge change, one cluster
    calculation per molecule: {car: (E_total[u], E_static[u])}."""
    sp = species[mols[i]["res"]]
    dqs, keys = {}, []
    for car in carriers:
        st = "cation" if car == "hole" else "anion"
        if st not in sp["dq"]:
            continue
        q_ = 1.0 if car == "hole" else -1.0
        dq = np.asarray(sp["dq"][st], float)
        for u, d in enumerate(unit_dq(dq, us, q_)):
            dqs[f"{st}_u{u}"] = d
        dqs[f"{st}_ref"] = dq
        keys.append((car, st))
    if not keys:
        return {}
    sp2 = {k: x for k, x in sp.items() if k not in ("mp_ion",)}
    sp2["dq"] = dqs
    sp_all = dict(species)
    sp_all[mols[i]["res"]] = sp2
    e, _ = FE.site_energies(mols, sp_all, i, box, R, states=tuple(dqs), r_pol=r_pol)
    out = {}
    for car, st in keys:
        ref = e[f"{st}_ref"]
        out[car] = (np.array([e[f"{st}_u{u}"]["total"] - ref["total"] for u in range(len(us))]),
                    np.array([e[f"{st}_u{u}"]["static"] - ref["static"] for u in range(len(us))]))
    return out


def build(frames, species, units, sites, pairs, carriers=CARRIERS, R=20.0, eps_scale=1.0, box_fn=None,
          on_progress=None, loc=True, induction=False, r_pol=10.0):
    """Unit network of the film. units: {res: [atom lists]} (species without an entry are one unit). sites / pairs:
    records of filmkmc.read_sites / filmcoupling.read_pairs_csv (molecule level). box_fn(frame_index, frame, mols):
    cell (3- or 4-row) for images and the environment; default the MD box. Returns (unit_sites, unit_pairs, report)."""
    E = {(s["frame"], s["mol"]): s for s in sites}
    P = {}
    for p in pairs:
        P.setdefault(p["frame"], []).append(p)
    out_s, out_p = [], []
    stat = {}
    uid = None
    for f, fr in enumerate(frames):
        mols = FE.map_film(fr, species)
        if uid is None:                               # unit numbering, the same in every frame
            uid, k = {}, 0
            for i, m in enumerate(mols):
                for u in range(len(units.get(m["res"], [None]))):
                    uid[(i, u)] = k
                    k += 1
        box = box_fn(f, fr, mols) if box_fn else np.asarray(fr["box"], float)[:3]
        orb = {}
        need = {p["i"] for p in P.get(f, [])} | {p["j"] for p in P.get(f, [])}
        for i, m in enumerate(mols):
            us = units.get(m["res"])
            if us is None or (f, i) not in E:
                continue
            sp = species[m["res"]]
            phi = env_potential(mols, species, i, box, R) if loc and not induction else None
            ind = _loc_induction(mols, species, i, box, R, us, carriers, r_pol) if loc and induction else {}
            r_ = mol_eht(sp["symbols"], m["X"])
            for car in carriers:
                st = "cation" if car == "hole" else "anion"
                o = unit_orbitals(r_, us, car)
                orb[(i, car)] = o
                if loc and induction and car in ind:
                    o["E_loc"], o["E_loc_static"] = ind[car]
                elif loc and st in sp["dq"]:
                    q_ = 1.0 if car == "hole" else -1.0
                    dqu = unit_dq(np.asarray(sp["dq"][st], float), us, q_)
                    o["E_loc"] = np.array([COUL * float((d - sp["dq"][st]) @ phi) for d in dqu])
                stat.setdefault((m["res"], car), []).append((f, i, o["eps"].copy(), o["H"][0, 1] if len(us) > 1 else 0.0,
                                                           o["pop"].copy(), o.get("E_loc"), o.get("E_loc_static")))
            if on_progress and i % 50 == 0:
                on_progress(f"frame {f + 1}/{len(frames)}: molecule {i + 1}/{len(mols)}")
        for i in need:                                # one-unit molecules that take part in pairs
            m = mols[i]
            if m["res"] in units:
                continue
            r_ = mol_eht(species[m["res"]]["symbols"], m["X"])
            for car in carriers:
                if (i, car) not in orb:
                    o = unit_orbitals(r_, [list(range(len(m["X"])))], car)
                    o["E_loc"] = np.zeros(1)
                    orb[(i, car)] = o
        frame_orb = orb
        # unit sites
        for i, m in enumerate(mols):
            if (f, i) not in E:
                continue
            us = units.get(m["res"], [list(range(len(m["X"])))])
            for u, idx in enumerate(us):
                rec = {"frame": f, "res": m["res"], "mol": uid[(i, u)], "pos": m["X"][idx].mean(0),
                       "parent": i, "unit": u}
                for car in carriers:
                    st = "cation" if car == "hole" else "anion"
                    if st not in E[(f, i)]:
                        continue
                    o = frame_orb.get((i, car))
                    extra = 0.0
                    if o is not None and m["res"] in units:
                        extra = float(o.get("E_loc", np.zeros(len(us)))[u])
                        rec.setdefault("_eps", {})[car] = float(o["eps"][u])
                    rec[st] = E[(f, i)][st] + extra
                out_s.append(rec)
            if m["res"] in units and len(us) > 1:      # intramolecular hops
                for u, w in itertools.combinations(range(len(us)), 2):
                    J = {car: float(frame_orb[(i, car)]["H"][u, w]) if (i, car) in frame_orb else 0.0
                         for car in CARRIERS}
                    c_u, c_w = m["X"][us[u]].mean(0), m["X"][us[w]].mean(0)
                    out_p.append(_pair(f, uid[(i, u)], uid[(i, w)], m["res"], m["res"], (0, 0, 0), c_w - c_u, J,
                                       _dmin(m["X"][us[u]], m["X"][us[w]])))
        # intermolecular unit pairs
        for p in P.get(f, []):
            i, j = p["i"], p["j"]
            if (f, i) not in E or (f, j) not in E:
                continue
            mi, mj = mols[i], mols[j]
            dvec = np.array([p["dx"], p["dy"], p["dz"]])
            shift = dvec - (mj["c"] - mi["c"])
            Xj = mj["X"] + shift
            ui = units.get(mi["res"], [list(range(len(mi["X"])))])
            uj = units.get(mj["res"], [list(range(len(mj["X"])))])
            Js = {}
            for car in carriers:
                A = frame_orb[(i, car)]
                B = dict(frame_orb[(j, car)])
                if np.linalg.norm(shift) > 1e-6:      # shifted copy of molecule j
                    from .eht import build_basis
                    B["shells"], B["nbf"], _ = build_basis(list(species[mj["res"]]["symbols"]), Xj)
                Js[car] = inter_couplings(A, B)
            for u in range(len(ui)):
                for w in range(len(uj)):
                    cu, cw = mi["X"][ui[u]].mean(0), Xj[uj[w]].mean(0)
                    J = {car: float(Js[car][u, w]) if car in Js else 0.0 for car in CARRIERS}
                    out_p.append(_pair(f, uid[(i, u)], uid[(j, w)], mi["res"], mj["res"], p["image"], cw - cu, J,
                                       _dmin(mi["X"][ui[u]], Xj[uj[w]]), p["key"][2:]))
    # conformational part of the unit energies (deviation from the species mean)
    for car in carriers:
        st = "cation" if car == "hole" else "anion"
        sgn = -1.0 if car == "hole" else 1.0
        for res in units:
            ee = [s["_eps"][car] for s in out_s if s["res"] == res and car in s.get("_eps", {})]
            if not ee:
                continue
            m_ = float(np.mean(ee))
            for s in out_s:
                if s["res"] == res and car in s.get("_eps", {}) and st in s:
                    s[st] += eps_scale * sgn * (s["_eps"][car] - m_)
    report = summarize(stat, units)
    return out_s, out_p, report


def _dmin(A, B):
    return float(np.min(np.linalg.norm(A[:, None] - B[None], axis=-1)))


def _pair(f, a, b, ra, rb, image, d, J, dmin, kimg=None):
    img = tuple(image) + (0,) * (3 - len(image))
    k = tuple(kimg) + (0,) * (3 - len(kimg)) if kimg is not None else img
    return {"frame": f, "i": a, "j": b, "res_i": ra, "res_j": rb, "image": img, "key": (a, b) + tuple(k),
            "dx": float(d[0]), "dy": float(d[1]), "dz": float(d[2]), "r": float(np.linalg.norm(d)), "d_min": dmin,
            "J_hole": J["hole"], "J_electron": J["electron"], "n_orb": 1}


def summarize(stat, units):
    out = {}
    for (res, car), rows in stat.items():
        eps = np.array([r[2] for r in rows])
        J = np.array([r[3] for r in rows])
        pop = np.concatenate([r[4] for r in rows])
        d = {"units": len(units[res]), "atoms_per_unit": [len(u) for u in units[res]], "n": len(rows),
             "population_mean": float(pop.mean()), "population_min": float(pop.min())}
        if eps.shape[1] > 1:
            gap = np.abs(eps[:, 0] - eps[:, 1])
            d.update(rms_J_intra_meV=float(1000 * np.sqrt(np.mean(J ** 2))),
                     median_gap_meV=float(1000 * np.median(gap)),
                     sigma_eps_meV=float(1000 * eps.std(ddof=1)),
                     frac_localized=float(np.mean(gap > 2 * np.abs(J))))
        el = [r[5] for r in rows if r[5] is not None]
        if el:
            d["sigma_E_loc_meV"] = float(1000 * np.concatenate(el).std(ddof=1))
        es = [r[6] for r in rows if len(r) > 6 and r[6] is not None]
        if es:                                        # v2.3: induction part of the localization energy
            ind = np.concatenate(el) - np.concatenate(es)
            d["sigma_E_loc_static_meV"] = float(1000 * np.concatenate(es).std(ddof=1))
            d["mean_E_ind_meV"] = float(1000 * ind.mean())
            d["sigma_E_ind_meV"] = float(1000 * ind.std(ddof=1))
        out[f"{res}:{car}"] = d
    return out


def write_sites_csv(path, recs):
    import csv
    with open(path, "w", newline="", encoding="utf-8") as fh:
        w = csv.writer(fh)
        w.writerow(["frame", "res", "mol", "x_A", "y_A", "z_A", "E_cation_eV", "E_anion_eV", "parent_mol", "unit"])
        for r in recs:
            w.writerow([r["frame"], r["res"], r["mol"], *[f"{x:.3f}" for x in r["pos"]],
                        "" if "cation" not in r else f"{r['cation']:.5f}", "" if "anion" not in r else f"{r['anion']:.5f}",
                        r["parent"], r["unit"]])
    return path
