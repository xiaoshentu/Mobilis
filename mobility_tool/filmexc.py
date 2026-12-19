"""Doped films (host + emitter) from MD (film-run or any GROMACS .gro): energies of every molecule in its own
environment, energetic disorder, trap depths, inhomogeneous broadening, and exciton hopping between emitters.

Site energies (microelectrostatics, as in VOTCA-XTP / the polar module, now for several species)
    For a molecule i in state s (S1, T1, cation, anion) with atomic charges q0 + Δq_s:
        ΔE_i(s) = Σ_a Δq_a φ_env(a)  − μ0·ΔF − ½ Δμ·ΔF
    φ_env: potential of the permanent charges q0 of all other molecules (radius R, periodic images in x, y — the film is
    a slab); F0, μ0: field and induced dipoles of the neutral film; ΔF, Δμ: from Δq_s. Atomic Thole polarizabilities
    (van Duijnen & Swart), scaled to the DFT molecular polarizability when a polar output is present.
    Solid-state levels: IE = IE_gas + ΔE(cation), EA = EA_gas − ΔE(anion), E_S1 = E_S1,gas + ΔE(S1).
    σ of the S1 energies of the emitters → inhomogeneous broadening (Gaussian, FWHM = 2.355 σ).

Exciton hopping between emitters (Marcus golden rule, site energies from above)
    singlets: point-dipole (Förster) coupling of the S1 transition dipoles, screened by 1/n²;
    triplets: Dexter coupling by superexchange through the charge-transfer states,
              V_T = 2 t_HOMO t_LUMO / ΔE_CT  (EHT transfer integrals of the superposed DFT monomers).
    KMC on the emitter network (periodic in x, y) → diffusion coefficient D (from the in-plane mean-square displacement),
    diffusion length √(Dτ), and the diffusion-limited annihilation constant k = 8π D a (Smoluchowski, two identical
    diffusing excitons, capture radius a).
    Limitations: host-mediated transfer and Förster-type annihilation through T1→Tn absorption are not included; at
    1–3 wt% most emitters have no Dexter neighbour, which is itself the result (TTA then needs the host).
"""
import json
import os

import numpy as np

from .polar import COUL, THOLE_ALPHA, Thole

HARTREE_EV = 27.211386245988
BOHR = 0.529177210903
KB_EV = 8.617333262e-5
HBAR_EVS = 6.582119569e-16
STATES = ("S1", "T1", "cation", "anion")
CHARGE_JOBS = {"S0": "17_S0_chelpg", "S1": "18_S1_chelpg", "T1": "19_T1_chelpg", "cation": "20_cation_chelpg",
               "anion": "21_anion_chelpg"}


# ---------------------------------------------------------------------------------------------- species
def _find(folder, name, tag):
    for ext in (".out", ".log", ".fchk", ".chg"):
        p = os.path.join(folder, f"{name}_{tag}{ext}")
        if os.path.exists(p):
            return p
    return None


def _charges_from_table(sym, Y, path):
    """Charges of an 'element x y z q' table (.chg) in the atom order of the reference (matched by geometry)."""
    from .ffbuild import match_table
    from .ffcharges import read_charge_source
    tsym, tX, tq, _, _ = read_charge_source(path)
    if len(tq) != len(sym):
        raise ValueError(f"{len(tq)} charges for {len(sym)} atoms")
    perm = match_table(list(sym), Y, list(tsym), tX)
    return np.asarray(tq, float)[perm]


def load_species(spec, name=None):
    """spec: a batch folder (geometry from <name>_01_S0_optfreq, charges from 17–21, polarizability from 12) or a
    structure file (defaults: OPLS-like neutral charges, frontier-orbital Δq for the ions, no exciton Δq)."""
    from .bench import molecule_from_file
    from .polar import charges_from_log, default_charges, read_polarizability, scale_alpha
    notes = []
    if os.path.isdir(spec):
        folder = spec
        name = name or os.path.basename(os.path.normpath(folder))
        ref = _find(folder, name, "01_S0_optfreq")
        if ref is None or ref.endswith(".chg"):
            xyz = os.path.join(folder, f"{name}_01_S0_optfreq.xyz")      # quick route: optimized xyz + .chg tables
            ref = xyz if os.path.exists(xyz) else None
        if ref is None:
            raise FileNotFoundError(f"{folder}: no {name}_01_S0_optfreq (.fchk / .out / .xyz)")
    else:
        folder, ref = os.path.dirname(spec), spec
        name = name or os.path.splitext(os.path.basename(spec))[0]
    sym, Y = molecule_from_file(ref)
    sym, Y = list(sym), np.asarray(Y, float)
    dflt = default_charges(sym, Y)
    q = {}
    for st, tag in CHARGE_JOBS.items():
        p = _find(folder, name, tag) if os.path.isdir(spec) else None
        if p and p.endswith(".chg"):          # 'element x y z q' table from any charge program
            try:
                q[st] = _charges_from_table(sym, Y, p)
            except Exception as e:  # noqa: BLE001
                notes.append(f"{os.path.basename(p)}: {e}")
        elif p and not p.endswith(".fchk"):
            try:
                q[st], kind, rmsd = charges_from_log(sym, Y, p)
                if kind not in ("ESP", "Charges"):
                    notes.append(f"{os.path.basename(p)}: {kind} charges (no ESP fit)")
            except Exception as e:  # noqa: BLE001
                notes.append(f"{os.path.basename(p)}: {e}")
    q0 = q.get("S0")
    if q0 is None:
        mixed = sorted(st for st in q if st != "S0")
        if mixed:     # Δq = q(state) − q0 would contain the difference between the two charge models
            raise ValueError(f"{folder}: ESP charges of {', '.join(mixed)} but none for the neutral molecule "
                             f"({name}_{CHARGE_JOBS['S0']}): the charge changes would mix two charge models; add the "
                             "neutral job or remove the ion jobs")
        q0 = np.asarray(dflt["q0"], float)
        notes.append("neutral charges: built-in defaults (" + dflt["note"] + ")")
    dq = {}
    for st in STATES:
        if st in q:
            dq[st] = q[st] - q0
        elif st in ("cation", "anion"):
            dq[st] = np.asarray(dflt["dq_h" if st == "cation" else "dq_e"], float)
            notes.append(f"{st}: frontier-orbital Δq (no {CHARGE_JOBS[st]} output)")
    alpha_table = None
    pol = _find(folder, name, "12_polar") if os.path.isdir(spec) else None
    if pol and not pol.endswith(".fchk"):
        try:
            a_dft = float(np.trace(read_polarizability(pol)) / 3)
            alpha_table, s = scale_alpha(sym, Y, a_dft)
            notes.append(f"Thole polarizabilities scaled ×{s:.2f} to the DFT α = {a_dft:.1f} Å³")
        except Exception as e:  # noqa: BLE001
            notes.append(f"{os.path.basename(pol)}: {e}")
    t = dict(THOLE_ALPHA, **(alpha_table or {}))
    miss = sorted({e for e in sym if e not in t})
    for e in miss:                                   # boron etc.: carbon-like value
        t[e] = t["C"]
        notes.append(f"no Thole polarizability for {e}: carbon value used")
    alpha = np.array([t[e] for e in sym])
    return {"name": name, "symbols": sym, "Y": Y, "q0": np.asarray(q0, float), "dq": dq, "alpha": alpha,
            "notes": notes, "folder": folder}


# ---------------------------------------------------------------------------------------------- film
def map_film(frame, species):
    """Molecules of the film whose residue name is in `species` ({resname: species}): whole (unwrapped) molecules
    with the coordinates of the MD, atom order checked against the reference."""
    from .morphology import guess_element, split_residues, unwrap
    box = frame["box"]
    mols = []
    for res, idx in split_residues(frame):
        sp = species.get(res)
        if sp is None:
            continue
        if len(idx) != len(sp["symbols"]):
            raise ValueError(f"residue {res}: {len(idx)} atoms, the reference {sp['name']} has {len(sp['symbols'])}")
        if "checked" not in sp:
            el = [guess_element(frame["names"][a]).capitalize() for a in idx]
            if el != [e.capitalize() for e in sp["symbols"]]:
                # the quantum-chemistry reference was written in another atom order than the force field: match the
                # two bond graphs once (same order for every molecule of this residue)
                sp["_perm"] = film_atom_order(res, sp, el, unwrap(frame["X"][idx], box))
                sp.setdefault("notes", []).append(f"{res}: atom order of the film differs from {sp['name']}; "
                                                  "matched by the bond graph")
            sp["checked"] = True
        X = unwrap(frame["X"][idx], box)
        if sp.get("_perm") is not None:
            X = X[sp["_perm"]]
        mols.append({"res": res, "X": X, "c": X.mean(0), "heavy": sp.setdefault(
            "_heavy", np.array([str(e).capitalize() != "H" for e in sp["symbols"]]))})
    if species and not mols:
        # v1.98.3: say which residue names the frames do contain (e.g. CBP_0 written by bulk-setup v1.98.1 for the
        # Sobtop moleculetype CBP_01_S0_optfreq), instead of failing later with an empty film
        present = sorted({r for r, _ in split_residues(frame)})
        raise ValueError("none of the residue names given in --species (" + ", ".join(sorted(species))
                         + ") occur in the frames; residue names in the frames: " + ", ".join(present)
                         + ". Use these names in --species")
    return mols


def film_atom_order(res, sp, film_el, X):
    """perm with film atom perm[k] ↔ reference atom k, from the bond graphs (elements as node labels)."""
    import networkx as nx
    from networkx.algorithms import isomorphism as iso
    from .mdsetup import crystal_bonds
    ref_el = [e.capitalize() for e in sp["symbols"]]
    if sorted(ref_el) != sorted(film_el):
        raise ValueError(f"residue {res}: the film molecule and the reference {sp['name']} differ in composition")
    g1, g2 = nx.Graph(), nx.Graph()
    for g, el, Y in ((g1, ref_el, np.asarray(sp["Y"], float)), (g2, film_el, np.asarray(X, float))):
        for i, e in enumerate(el):
            g.add_node(i, el=e)
        g.add_edges_from(crystal_bonds(el, Y))
    gm = iso.GraphMatcher(g1, g2, node_match=lambda a, b: a["el"] == b["el"])
    Y = np.asarray(sp["Y"], float)
    Y = Y - Y.mean(0)
    best = None
    for n, m in enumerate(gm.isomorphisms_iter()):     # symmetric molecules: the automorphism closest in space
        perm = np.array([m[k] for k in range(len(ref_el))])
        P = np.asarray(X, float)[perm]
        P = P - P.mean(0)
        U, _, Vt = np.linalg.svd(P.T @ Y)
        d = np.sign(np.linalg.det(U @ Vt))
        R = U @ np.diag([1, 1, d]) @ Vt
        rmsd = float(np.sqrt(((P @ R - Y) ** 2).sum(1).mean()))
        if best is None or rmsd < best[0]:
            best = (rmsd, perm)
        if n >= 500:
            break
    if best is not None:
        return best[1]
    raise ValueError(f"residue {res}: atom names do not follow the element order of {sp['name']} and the bond "
                     "graphs differ (the itp / film must describe the same molecule)")


def xy_shifts(box, R):
    """Image translations within reach of R: x, y periodic; a 4-row box (rows a, b, c, z-period vector, see z_setup)
    adds the images along z."""
    B = np.asarray(box, float)
    a, b = B[0], B[1]
    na = int(np.ceil(R / max(np.linalg.norm(a), 1e-9))) + 1
    nb = int(np.ceil(R / max(np.linalg.norm(b), 1e-9))) + 1
    if len(B) == 4:
        c = B[3]
        nc = int(np.ceil(R / max(np.linalg.norm(c), 1e-9))) + 1
        return np.array([i * a + j * b + k * c for i in range(-na, na + 1) for j in range(-nb, nb + 1)
                         for k in range(-nc, nc + 1)])
    return np.array([i * a + j * b for i in range(-na, na + 1) for j in range(-nb, nb + 1)])


Z_CONTACT = 4.0     # Å, heavy-atom contact of neighbours (same as film-couplings)
Z_CLASH = 2.8       # Å, shortest heavy-atom distance accepted across the stacking interface


def _heavy_atoms(mols, sel):
    A, owner = [], []
    for k in sel:
        m = mols[k]
        h = m.get("heavy")
        X = m["X"] if h is None else m["X"][h]
        A.append(X)
        owner.append(np.full(len(X), k))
    if not A:
        return np.zeros((0, 3)), np.zeros(0, int)
    return np.concatenate(A), np.concatenate(owner)


def _cross_contacts(A, oa, B, ob, lx, ly, dz, cutoff=Z_CONTACT):
    """Molecule pairs (a in A, b in B shifted by dz along z) with a heavy-atom distance < cutoff, periodic in x, y
    (rectangular cell). Returns (number of pairs, shortest distance or None)."""
    from scipy.spatial import cKDTree
    if not len(A) or not len(B):
        return 0, None
    big = 1e6
    f = lambda X, s: np.c_[np.mod(X[:, 0], lx), np.mod(X[:, 1], ly), X[:, 2] + s + big / 2]  # noqa: E731
    ta = cKDTree(f(A, 0.0), boxsize=[lx, ly, big])
    tb = cKDTree(f(B, dz), boxsize=[lx, ly, big])
    d = ta.sparse_distance_matrix(tb, cutoff, output_type="ndarray")
    if not len(d):
        return 0, None
    pairs = set(zip(oa[d["i"]].tolist(), ob[d["j"]].tolist()))
    return len(pairs), float(d["v"].min())


def auto_z_period(mols, idx, box, report=None):
    """Stacking period of a trimmed slab: the largest L at which the molecules of the top layer touch those of the
    bottom layer (shifted by L) as often as the molecules on the two sides of a plane through the middle of the slab
    (heavy-atom contacts < 4 Å), provided the shortest distance across the interface stays ≥ 2.8 Å; otherwise the
    smallest L without such clashes. A guess from the density (t + d, d³ = A (t + d) / N) is used when the cell is
    not rectangular, the slab is too thin or no molecules touch inside it."""
    box = np.asarray(box, float)
    z = np.array([mols[k]["c"][2] for k in idx])
    t = float(z.max() - z.min()) if len(z) else 0.0
    area = float(np.linalg.norm(np.cross(box[0], box[1])))
    d = (area * max(t, 1.0) / max(len(idx), 1)) ** (1 / 3)
    for _ in range(30):                                       # d³ = A (t + d) / N
        d = (area * (t + d) / max(len(idx), 1)) ** (1 / 3)
    guess = t + d
    rect = abs(box[0][1]) < 1e-6 and abs(box[1][0]) < 1e-6
    if report is not None:
        report.update({"method": "density", "L_A": guess, "L_density_A": guess})
    if not rect or t < 2 * d:
        return guess
    lx, ly = float(box[0][0]), float(box[1][1])
    zmin, zmax = float(z.min()), float(z.max())
    zmid = 0.5 * (zmin + zmax)
    lay = 1.5 * d
    lo = [k for k, zz in zip(idx, z) if zmid - lay <= zz < zmid]
    hi = [k for k, zz in zip(idx, z) if zmid <= zz <= zmid + lay]
    n_ref, _ = _cross_contacts(*_heavy_atoms(mols, lo), *_heavy_atoms(mols, hi), lx, ly, 0.0)
    if n_ref == 0:                                            # no contacts < 4 Å inside: criterion undefined
        return guess
    top = [k for k, zz in zip(idx, z) if zz >= zmax - lay]
    bot = [k for k, zz in zip(idx, z) if zz <= zmin + lay]
    At, ot = _heavy_atoms(mols, top)
    Ab, ob = _heavy_atoms(mols, bot)
    scan = []
    for L in np.arange(max(t, guess - d), guess + 1.5 * d, 0.2):
        n, dm = _cross_contacts(At, ot, Ab, ob, lx, ly, L)
        scan.append((float(L), n, dm))
    ok = [x for x in scan if x[1] >= n_ref]
    L, n, dm = max(ok, key=lambda x: x[0]) if ok else min(scan, key=lambda x: x[0])
    if dm is not None and dm < Z_CLASH:                     # clash: open the gap until it is gone
        free = [x for x in scan if x[0] >= L and (x[2] is None or x[2] >= Z_CLASH)]
        if free:
            L, n, dm = min(free, key=lambda x: x[0])
    if report is not None:
        report.update({"method": "contacts", "L_A": L, "n_interface": n, "n_bulk_plane": n_ref,
                       "dmin_interface_A": dm})
    return L


def z_setup(mols, box, z_period=None, trim=0.0, report=None):
    """Which molecules to keep and the cell for z. trim: drop molecules with the centroid within trim Å of the top /
    bottom of the film (rough surface, substrate). z_period: None (slab), "box" (3D-periodic MD box: the third box
    vector), "auto" (stack the kept slab with the period of auto_z_period: as many contacts across the interface as
    across a plane inside the film, no clashes) or a length in Å. report: optional dict (auto: L, contacts, shortest
    distance). Returns (indices kept, box) with box 4 × 3 (a, b, c, z vector) when periodic in z."""
    box = np.asarray(box, float)
    z = np.array([m["c"][2] for m in mols])
    keep = np.ones(len(mols), bool)
    if trim > 0:
        keep = (z >= z.min() + trim) & (z <= z.max() - trim)
    idx = np.where(keep)[0]
    if not z_period or z_period == "none":
        return idx, box
    if z_period == "box":
        zv = box[2].copy()
    else:
        L = auto_z_period(mols, idx, box, report) if z_period == "auto" else float(z_period)
        zv = np.array([0.0, 0.0, L])
    return idx, np.vstack([box[:3], zv])


def _mp_sources(entries, species):
    """Rotated point dipoles / quadrupoles of the molecules in entries [(mol, shift, id)] whose species carries
    distributed multipoles ("mp"). Each atom's dipole and quadrupole is rotated with its own local frame (the atom and
    its bonded neighbours, polar.local_rotations), so that the multipoles follow the torsions of a flexible molecule
    on MD coordinates; for a rigid molecule this equals the rotation of the whole molecule. Returns
    (X, ids, dip, quad) or None."""
    from .polar import local_rotations, local_sets
    X, ids, dip, quad = [], [], [], []
    for m, s, k in entries:
        mp = species[m["res"]].get("mp")
        if mp is None:
            continue
        Rm = m.get("_mpR")
        if Rm is None:
            if "sets" not in mp:
                mp["sets"] = local_sets(species[m["res"]]["symbols"], mp["Y"])
            Rm = m["_mpR"] = local_rotations(mp["Y"], m["X"], mp["sets"])
        X.append(m["X"] + s)
        ids.append(np.full(len(m["X"]), k))
        dip.append(np.einsum("na,nab->nb", mp["mu"], Rm))
        quad.append(np.einsum("nji,njk,nkl->nil", Rm, mp["th"], Rm))
    if not X:
        return None
    return np.concatenate(X), np.concatenate(ids), np.concatenate(dip), np.concatenate(quad)


def attach_multipoles(sp, path):
    """Distributed multipoles of the neutral molecule (GDMA punch) for species sp: the charges replace q0 (the
    state Δq are kept) and the dipoles / quadrupoles are added to the permanent field and potential. An .itp file
    gives the force-field charges of the MD (charges only)."""
    if str(path).lower().endswith(".itp"):
        # force-field charges of the MD (e.g. RESP): charges only, same atom order as the reference geometry
        from .mdsetup import read_itp
        from .morphology import guess_element
        at = read_itp(path)["atoms"]
        if len(at) != len(sp["symbols"]):
            raise ValueError(f"{os.path.basename(path)}: {len(at)} atoms, {sp['name']} has {len(sp['symbols'])}")
        el = [guess_element(a["name"]).capitalize() for a in at]
        if el != [e.capitalize() for e in sp["symbols"]]:
            raise ValueError(f"{os.path.basename(path)}: atom order differs from the reference geometry of {sp['name']}")
        q = np.array([a["charge"] for a in at], float)
        sp["q0"] = q
        sp["notes"].append(f"neutral charges from {os.path.basename(path)} (total {q.sum():+.3f} e); the state Δq "
                           "are kept")
        return {"q": q, "q_total": float(q.sum())}
    from .polar import multipole_set
    mp = multipole_set(sp["symbols"], sp["Y"], path)
    sp["mp"] = mp
    sp["q0"] = np.asarray(mp["q"], float)
    sp["notes"].append(f"distributed multipoles {os.path.basename(path)}: total charge {mp['q_total']:+.3f} e, "
                       f"dipole {mp['dipole_D']:.2f} D, atom match RMSD {mp['rmsd']:.2f} Å")
    return mp


def attach_ion_multipoles(sp, state, path):
    """Distributed multipoles of an ion (cation / anion punch) for species sp (v2.1). Needs the neutral multipoles
    (attach_multipoles) so that both states use the same charge model: the state charge change becomes
    Δq = q_ion − q_neutral of the two punch files, and the dipole and quadrupole changes Δμ, ΔΘ of the ion enter the
    static energy in the permanent field of the environment (−Δμ·F − ⅓ ΔΘ:∇F). The induction terms keep Δq."""
    from .polar import multipole_set
    if sp.get("mp") is None:
        raise ValueError(ION_MP_NEED_NEUTRAL.format(name=sp["name"]))
    if state not in ("cation", "anion"):
        raise ValueError(f"ion multipoles: state {state} (cation or anion)")
    mi = multipole_set(sp["symbols"], sp["mp"]["Y"], path)
    tot = round(mi["q_total"])
    want = 1 if state == "cation" else -1
    if tot != want:
        raise ValueError(f"{os.path.basename(path)}: total charge {mi['q_total']:+.3f} e, expected {want:+d} for the "
                         f"{state}")
    mn = sp["mp"]
    sp.setdefault("mp_ion", {})[state] = {"dmu": mi["mu"] - mn["mu"], "dth": mi["th"] - mn["th"],
                                         "dq": np.asarray(mi["q"], float) - np.asarray(mn["q"], float)}
    dq_old = sp["dq"].get(state)
    sp["dq"][state] = sp["mp_ion"][state]["dq"]
    sp["notes"].append(f"{state} multipoles {os.path.basename(path)} (atom match RMSD {mi['rmsd']:.2f} Å): Δq from the "
                       "two punch files" + ("" if dq_old is None else
                                           f" (max change against the batch charges {np.abs(sp['dq'][state] - dq_old).max():.3f} e)")
                       + "; Δμ, ΔΘ in the permanent field")
    return mi


ION_MP_NEED_NEUTRAL = ("{name}: ion multipoles need the multipoles of the neutral molecule as well (--multipoles "
                       "RES=neutral.punch), so that the neutral molecule and the ion use the same charge model")


def env_field_and_gradient(Xt, src_X, src_q, mps=None, h=0.005):
    """Permanent field (e/Å²) and its gradient G[a, b] = ∂F_b/∂x_a (e/Å³) at the targets Xt from point charges
    (undamped) and, optionally, the multipole sources mps = (X, ids, dip, quad) of other molecules (target id 0).
    Central differences of the field for the gradient."""
    from .polar import multipole_field_potential

    def field(P):
        F = np.zeros((len(P), 3))
        for a0 in range(0, len(P), 256):
            dv = P[a0:a0 + 256, None, :] - src_X[None, :, :]
            r3 = np.linalg.norm(dv, axis=-1) ** 3
            F[a0:a0 + 256] = np.einsum("ab,abc->ac", src_q[None, :] / r3, dv)
        if mps is not None:
            Fm, _ = multipole_field_potential(P, np.zeros(len(P), int), *mps)
            F += Fm
        return F
    F0 = field(Xt)
    G = np.zeros((len(Xt), 3, 3))
    for a in range(3):
        e = np.zeros(3)
        e[a] = h
        G[:, a, :] = (field(Xt + e) - field(Xt - e)) / (2 * h)
    return F0, G


def ion_multipole_energy(molI, spI, src_X, src_q, mps):
    """{state: eV} energy of the ion's dipole and quadrupole changes in the permanent field of the environment,
    −Δμ·F − ⅓ ΔΘ:∇F, rotated with the local frames of molecule I (v2.1)."""
    from .polar import local_rotations, local_sets
    mp = spI["mp"]
    if "sets" not in mp:
        mp["sets"] = local_sets(spI["symbols"], mp["Y"])
    RI = molI.get("_mpR")
    if RI is None:
        RI = molI["_mpR"] = local_rotations(mp["Y"], molI["X"], mp["sets"])
    Fe, Ge = env_field_and_gradient(molI["X"], src_X, src_q, mps)
    out = {}
    for st, d in spI["mp_ion"].items():
        dmu = np.einsum("na,nab->nb", d["dmu"], RI)
        dth = np.einsum("nji,njk,nkl->nil", RI, d["dth"], RI)
        out[st] = COUL * float(-(dmu * Fe).sum() - np.einsum("nab,nab->", dth, Ge) / 3.0)
    return out


def site_energies(mols, species, I, box, R=20.0, states=STATES, r_pol=None, r_dd=None):
    """Energy changes (eV) of molecule I on going from S0 to each state, in its environment (cluster of radius R).
    r_pol (≤ R): only molecules with the centroid within r_pol carry induced dipoles; the others (r_pol < r ≤ R)
    contribute their permanent charges (static term and the field that polarizes the inner zone). The induction
    missing beyond r_pol is close to a continuum (Born) term, equal for all sites of the same charge, so it cancels
    in energy differences and in σ; it shifts the absolute solid-state levels (report r_pol). None = R.
    r_dd: truncate the dipole–dipole interaction at r_dd (sparse solver); the charge field stays complete.
    None = dense (exact)."""
    sh = xy_shifts(box, R)
    cen = mols[I]["c"]
    parts = []
    for j, m in enumerate(mols):
        for s in sh:
            if j == I and np.linalg.norm(s) < 1e-9:
                continue
            dist = np.linalg.norm(m["c"] + s - cen)
            if dist <= R:
                parts.append((m, s, dist))
    rp = R if r_pol is None else min(float(r_pol), R)
    inner = [(m, s) for m, s, dd in parts if dd <= rp]
    outer = [(m, s) for m, s, dd in parts if dd > rp]
    spI = species[mols[I]["res"]]
    states = [s for s in states if s in spI["dq"]]
    X = [mols[I]["X"]] + [m["X"] + s for m, s in inner]
    nat = [len(x) for x in X]
    mol = np.repeat(np.arange(len(X)), nat)
    Xa = np.concatenate(X)
    alpha = np.concatenate([spI["alpha"]] + [species[m["res"]]["alpha"] for m, _ in inner])
    q0 = np.concatenate([spI["q0"]] + [species[m["res"]]["q0"] for m, _ in inner])
    Q = np.zeros((len(Xa), 1 + len(states)))
    Q[:, 0] = q0
    nI = nat[0]
    for k, st in enumerate(states):
        Q[:nI, 1 + k] = spI["dq"][st]
    if r_dd:
        from .polar import SparseThole
        th = SparseThole(Xa, alpha, mol, r_dd=r_dd, cache_mb=0)
    else:
        th = Thole(Xa, alpha, mol)
    F = th.charge_field(Q)
    mps = _mp_sources([(m, sft, k + 1) for k, (m, sft) in enumerate(inner)]
                      + [(m, sft, len(X) + k) for k, (m, sft) in enumerate(outer)], species)
    phi_mp = 0.0
    if mps is not None:                         # dipoles / quadrupoles of the environment (inner zone polarized)
        from .polar import multipole_field_potential
        Fm, _ = multipole_field_potential(Xa, mol, *mps)
        F[:, :, 0] += Fm
        _, phi_mp = multipole_field_potential(Xa[:nI], mol[:nI], *mps, field=False)
    if outer:                                   # permanent charges of the outer zone polarize the inner zone
        Xo = np.concatenate([m["X"] + s for m, s in outer])
        qo = np.concatenate([species[m["res"]]["q0"] for m, _ in outer])
        for a0 in range(0, len(Xa), 512):
            dv = Xa[a0:a0 + 512, None, :] - Xo[None, :, :]
            r3 = np.linalg.norm(dv, axis=-1) ** 3
            F[a0:a0 + 512, :, 0] += np.einsum("ab,abc->ac", qo[None, :] / r3, dv)
    mu = th.solve(F)
    allX = Xa[nI:]
    allq = q0[nI:]
    if outer:
        allX = np.concatenate([allX, Xo])
        allq = np.concatenate([allq, qo])
    d = Xa[:nI, None, :] - allX[None, :, :]
    phi = (allq[None, :] / np.linalg.norm(d, axis=-1)).sum(1) + phi_mp
    cross_o = np.zeros(len(states))
    pol_o = np.zeros(len(states))
    if outer:
        # outer zone: first-order (non-iterative) induction μ = α F, F = field of the permanent charges (other
        # molecules) + field of Δq of I + field of the inner induced dipoles
        ao = np.concatenate([species[m["res"]]["alpha"] for m, _ in outer])
        molo = np.repeat(np.arange(len(outer)), [len(m["X"]) for m, _ in outer])
        Fo = np.zeros((len(Xo), 3, Q.shape[1]))
        src_X = np.concatenate([Xa, Xo])
        src_q = np.concatenate([q0, qo])
        src_m = np.concatenate([np.full(len(Xa), -1), molo])
        for a0 in range(0, len(Xo), 256):
            sl = slice(a0, a0 + 256)
            dv = Xo[sl, None, :] - src_X[None, :, :]                       # r_out − r_src
            r = np.linalg.norm(dv, axis=-1)
            own = molo[sl, None] == src_m[None, :]                         # no field from the own molecule
            w = src_q[None, :] / np.where(own, 1.0, r) ** 3
            w[own] = 0.0
            Fo[sl, :, 0] = np.einsum("ab,abc->ac", w, dv)
            dvi = dv[:, :nI, :]
            ri = r[:, :nI]
            for k in range(len(states)):                                   # Δq on molecule I
                Fo[sl, :, 1 + k] = np.einsum("ab,abc->ac", Q[:nI, 1 + k][None, :] / ri ** 3, dvi)
            dvn = dv[:, :len(Xa), :]
            rn = r[:, :len(Xa)]
            for c in range(Q.shape[1]):                                    # inner induced dipoles (undamped)
                dm = np.einsum("abc,bc->ab", dvn, mu[:, :, c])
                Fo[sl, :, c] += np.einsum("ab,abc->ac", 3 * dm / rn ** 5, dvn) - (mu[:, :, c][None] / rn[:, :, None] ** 3).sum(1)
        # missing outer–outer dipole interaction (depolarization): in a continuum the first-order energy is too
        # large by 3ε/(ε + 2); ε from Clausius–Mossotti with the polarizability density of the cluster
        nalpha = (alpha.sum() + ao.sum()) / (4 / 3 * np.pi * R ** 3)
        x = 4 * np.pi * nalpha / 3
        eps = (1 + 2 * x) / (1 - x) if x < 0.95 else 40.0
        muo = (eps + 2) / (3 * eps) * ao[:, None, None] * Fo
        for k in range(len(states)):
            dFo = np.zeros_like(Fo[:, :, 0])
            for a0 in range(0, len(Xo), 256):                              # external field of Δq only
                sl = slice(a0, a0 + 256)
                dv = Xo[sl, None, :] - Xa[None, :nI, :]
                dFo[sl] = np.einsum("ab,abc->ac", Q[:nI, 1 + k][None, :] / np.linalg.norm(dv, axis=-1) ** 3, dv)
            cross_o[k] = -COUL * float((muo[:, :, 0] * dFo).sum())
            pol_o[k] = -0.5 * COUL * float(((muo[:, :, 1 + k]) * dFo).sum())
    ion_mp = {}
    if spI.get("mp_ion"):                       # v2.1: dipole / quadrupole change of the ion in the permanent field
        sX, sq = Xa[nI:], q0[nI:]
        if outer:
            sX, sq = np.concatenate([sX, Xo]), np.concatenate([sq, qo])
        ion_mp = ion_multipole_energy(mols[I], spI, sX, sq, mps)
    out = {}
    for k, st in enumerate(states):
        dF, dmu = F[:, :, 1 + k], mu[:, :, 1 + k]
        stat = COUL * float(spI["dq"][st] @ phi) + ion_mp.get(st, 0.0)
        cross = -COUL * float((mu[:, :, 0] * dF).sum()) + cross_o[k]
        pol = -0.5 * COUL * float((dmu * dF).sum()) + pol_o[k]
        out[st] = {"static": stat, "cross": cross, "pol": pol, "total": stat + cross + pol}
        if st in ion_mp:
            out[st]["ion_multipoles"] = ion_mp[st]
    return out, {"molecules": len(X), "atoms": len(Xa), "outer_molecules": len(outer)}


def film_sites(frames, species, targets, R=20.0, seed=7, on_progress=None, r_pol=None, r_dd=None):
    """Site energies of sampled molecules. targets: {resname: number per frame (None = all)}."""
    rng = np.random.default_rng(seed)
    recs = []
    for f, fr in enumerate(frames):
        mols = map_film(fr, species)
        for res, n in targets.items():
            idx = [i for i, m in enumerate(mols) if m["res"] == res]
            if n is not None and len(idx) > n:
                idx = sorted(rng.choice(idx, n, replace=False).tolist())
            for k, I in enumerate(idx):
                if on_progress:
                    on_progress(f"frame {f + 1}/{len(frames)}: {res} {k + 1}/{len(idx)}")
                e, info = site_energies(mols, species, I, fr["box"], R, r_pol=r_pol, r_dd=r_dd)
                recs.append({"frame": f, "res": res, "mol": I, "z": float(mols[I]["c"][2]),
                             **{st: v["total"] for st, v in e.items()},
                             **{f"{st}_parts": v for st, v in e.items()}, "cluster_molecules": info["molecules"]})
    return recs


def summarize(recs, gas=None):
    """Mean, σ per species and state; solid-state levels and trap depths when gas-phase values are given.
    gas: {resname: {"IP": eV, "EA": eV, "S1": eV, "T1": eV}}."""
    gas = gas or {}
    out = {}
    for res in sorted({r["res"] for r in recs}):
        rr = [r for r in recs if r["res"] == res]
        d = {"n": len(rr)}
        for st in STATES:
            v = np.array([r[st] for r in rr if st in r])
            if len(v):
                d[st] = {"mean": float(v.mean()), "sigma": float(v.std(ddof=1)) if len(v) > 1 else 0.0, "n": len(v)}
        g = gas.get(res, {})
        if "cation" in d and "IP" in g:
            d["IP_solid"] = g["IP"] + d["cation"]["mean"]
        if "anion" in d and "EA" in g:
            d["EA_solid"] = g["EA"] - d["anion"]["mean"]
        for st in ("S1", "T1"):
            if st in d and st in g:
                d[f"{st}_solid"] = g[st] + d[st]["mean"]
        if "S1" in d:
            d["FWHM_inh_meV"] = 1000 * 2.3548 * d["S1"]["sigma"]
        out[res] = d
    return out


def trap_depths(summary, guest, hosts):
    """Hole and electron trap depths of the emitter in each host (eV, > 0: the emitter traps)."""
    g = summary.get(guest, {})
    out = {}
    for h in hosts:
        s = summary.get(h, {})
        r = {}
        if "IP_solid" in g and "IP_solid" in s:
            r["hole"] = s["IP_solid"] - g["IP_solid"]
        if "EA_solid" in g and "EA_solid" in s:
            r["electron"] = g["EA_solid"] - s["EA_solid"]
        if "T1_solid" in g and "T1_solid" in s:
            r["triplet_host_minus_guest"] = s["T1_solid"] - g["T1_solid"]
        out[h] = r
    return out


def broaden(csv_path, sigma_eV, column="fluorescence"):
    """Convolve a calculated spectrum (spectrum CSV: E_eV, column) with a Gaussian of σ; FWHM before and after."""
    import csv
    E, I = [], []
    with open(csv_path, encoding="utf-8") as fh:
        for row in csv.DictReader(fh):
            E.append(float(row["E_eV"]))
            I.append(float(row[column]))
    E, I = np.array(E), np.array(I)
    o = np.argsort(E)
    E, I = E[o], I[o]
    dE = np.median(np.diff(E))
    if sigma_eV > 0:
        k = np.arange(-int(5 * sigma_eV / dE) - 1, int(5 * sigma_eV / dE) + 2) * dE
        g = np.exp(-0.5 * (k / sigma_eV) ** 2)
        J = np.convolve(I, g / g.sum(), mode="same")
    else:
        J = I.copy()
    return E, I, J, fwhm(E, I), fwhm(E, J)


def fwhm(E, I):
    i = int(np.argmax(I))
    h = I[i] / 2
    lo = i
    while lo > 0 and I[lo] > h:
        lo -= 1
    hi = i
    while hi < len(I) - 1 and I[hi] > h:
        hi += 1
    if lo == 0 or hi == len(I) - 1:
        return float("nan")
    el = E[lo] + (h - I[lo]) * (E[lo + 1] - E[lo]) / (I[lo + 1] - I[lo])
    eh = E[hi - 1] + (h - I[hi - 1]) * (E[hi] - E[hi - 1]) / (I[hi] - I[hi - 1])
    return float(eh - el)


# ---------------------------------------------------------------------------------------------- excitons
def marcus(V, dG, lam, T=300.0):
    """Golden-rule rate (s⁻¹) with a classical Marcus line shape; V, dG, lam in eV (dG = E_final − E_initial)."""
    kT = KB_EV * T
    return 2 * np.pi / HBAR_EVS * V * V / np.sqrt(4 * np.pi * lam * kT) * np.exp(-(dG + lam) ** 2 / (4 * lam * kT))


def dipole_coupling(mu_a, mu_b, r_vec, n_refr=1.7):
    """Point-dipole coupling (eV); μ in a.u., r in Å; screened by 1/n²."""
    r = np.linalg.norm(r_vec) / BOHR
    e = r_vec / np.linalg.norm(r_vec)
    v = (mu_a @ mu_b - 3 * (mu_a @ e) * (mu_b @ e)) / r ** 3
    return HARTREE_EV * v / n_refr ** 2


def emitter_network(frame, species, guest, energies=None, mu_s1=None, R_F=40.0, R_D=7.0, n_refr=1.7, dE_CT=1.0,
                    lam_S=0.10, lam_T=0.15, T=300.0, eht=True):
    """Emitters of one frame with their x, y images: S1 (Förster) and T1 (Dexter) hopping rates.
    energies: {mol index: {"S1": ΔE, "T1": ΔE}} (site energies; zero if missing). mu_s1: transition dipole of the
    reference (a.u., molecular frame of the reference geometry)."""
    from .morphology import kabsch_batch
    sp = species[guest]
    mols = [m for m in map_film(frame, species)]
    gidx = [i for i, m in enumerate(mols) if m["res"] == guest]
    G = [mols[i] for i in gidx]
    if not G:
        return {"n": 0, "edges_S": [], "edges_T": []}
    P = np.array([m["X"] for m in G])
    Rm, t, rmsd = kabsch_batch(P, sp["Y"])
    sh = xy_shifts(frame["box"], R_F)
    heavy = np.array([e != "H" for e in sp["symbols"]])
    eS = np.array([(energies or {}).get(gi, {}).get("S1", 0.0) for gi in gidx])
    eT = np.array([(energies or {}).get(gi, {}).get("T1", 0.0) for gi in gidx])
    edges_S, edges_T = [], []
    mono = None
    if eht:
        from .eht import monomer
        mono = monomer(sp["symbols"], sp["Y"])
    for a in range(len(G)):
        for b in range(len(G)):
            for s in sh:
                if a == b and np.linalg.norm(s) < 1e-9:
                    continue
                rv = G[b]["c"] + s - G[a]["c"]
                r = np.linalg.norm(rv)
                if r > R_F:
                    continue
                if mu_s1 is not None:
                    V = dipole_coupling(Rm[a] @ mu_s1, Rm[b] @ mu_s1, rv, n_refr)
                    k = marcus(V, eS[b] - eS[a], lam_S, T)
                    edges_S.append((a, b, rv, float(V), float(k)))
                dmin = np.linalg.norm(G[a]["X"][heavy][:, None] - (G[b]["X"][heavy] + s)[None], axis=-1).min()
                if dmin <= R_D:
                    if eht:
                        from .eht import eht_transfer_integrals
                        Xa = sp["Y"] @ Rm[a].T + t[a]
                        Xb = sp["Y"] @ Rm[b].T + t[b] + s
                        res = eht_transfer_integrals([(e, *x) for e, x in zip(sp["symbols"], Xa)],
                                                     [(e, *x) for e, x in zip(sp["symbols"], Xb)], esd=False,
                                                     _mono_a=mono, _mono_b=mono)["results"]
                        th, tl = res["HOMO"]["J_eff_meV"] / 1000, res["LUMO"]["J_eff_meV"] / 1000
                        VT = 2 * th * tl / dE_CT
                    else:
                        VT = 0.0
                    k = marcus(VT, eT[b] - eT[a], lam_T, T)
                    edges_T.append((a, b, rv, float(VT), float(k), float(dmin)))
    return {"n": len(G), "edges_S": edges_S, "edges_T": edges_T, "rmsd": rmsd.tolist(), "mol_index": gidx,
            "box": np.asarray(frame["box"]).tolist()}


def kmc_diffusion(n, edges, t_max=None, walkers=2000, seed=3):
    """Single-exciton KMC on a periodic (x, y) network: D (cm² s⁻¹) from the in-plane mean-square displacement.
    edges: (i, j, r_vec Å, …, k). Walkers start on random sites; isolated sites contribute zero displacement."""
    rng = np.random.default_rng(seed)
    out_k = [[] for _ in range(n)]
    for e in edges:
        out_k[e[0]].append((e[1], np.asarray(e[2]), e[4]))
    ktot = np.array([sum(x[2] for x in o) for o in out_k])
    if n == 0 or not np.any(ktot > 0):
        return {"D_cm2_s": 0.0, "isolated_fraction": 1.0 if n else float("nan"), "t_max_s": 0.0}
    if t_max is None:
        t_max = 200.0 / np.median(ktot[ktot > 0])
    msd = 0.0
    for w in range(walkers):
        i = int(rng.integers(n))
        t, r = 0.0, np.zeros(3)
        while ktot[i] > 0:
            dt = rng.exponential(1.0 / ktot[i])
            if t + dt > t_max:
                break
            t += dt
            ks = np.array([x[2] for x in out_k[i]])
            c = rng.choice(len(ks), p=ks / ks.sum())
            j, rv, _ = out_k[i][c]
            r = r + rv
            i = j
        msd += r[0] ** 2 + r[1] ** 2
    D = msd / walkers / (4 * t_max) * 1e-16          # Å² → cm²
    return {"D_cm2_s": float(D), "isolated_fraction": float(np.mean(ktot == 0)), "t_max_s": float(t_max)}


def annihilation_constant(D_cm2_s, a_nm=1.0):
    """Smoluchowski k = 8π D a (two identical diffusing excitons), cm³ s⁻¹."""
    return float(8 * np.pi * D_cm2_s * a_nm * 1e-7)


def write_json(path, obj):
    with open(path, "w", encoding="utf-8") as fh:
        json.dump(obj, fh, indent=1, default=lambda x: x.tolist() if hasattr(x, "tolist") else float(x))
