# -*- coding: utf-8 -*-
"""Dynamic disorder of the transfer integrals from the measured atomic displacement parameters (command adp-disorder).

The anisotropic displacement parameters U_ij of a single-crystal structure are the measured mean-square thermal
displacements of every atom. In a molecular crystal they are dominated by the rigid-body motion of the molecules, so
a TLS fit (Schomaker & Trueblood, Acta Cryst. B 24, 63 (1968)) of the U_ij of each molecule gives the covariance of
its translations t and librations λ:

    u_atom = t + λ × r = t + M(r) λ,     M(r) = −[r]×
    U_atom = T + M L Mᵀ + M S + Sᵀ Mᵀ,   T = ⟨t tᵀ⟩, L = ⟨λ λᵀ⟩, S = ⟨λ tᵀ⟩  (tr S = 0 fixed)

Rigid displacements of the two molecules of every dimer are drawn from N(0, C), C = [[T, Sᵀ], [S, L]], scaled from
the measurement temperature to the target temperature (harmonic lattice: C ∝ T), and the transfer integral of every
sample is computed with the built-in EHT (one monomer calculation per molecule; the MO coefficients are rotated).

Bounds. The U_ij do not say how the motions of neighbouring molecules are correlated. Independent molecules
(optical-like, out-of-phase motion) give the upper bound of σ_J; long-wavelength acoustic translations move both
molecules together and do not change J, so the libration-only estimate (translations fully correlated) is the lower
bound. Phonon calculations (ceds phonons) usually fall between the two.

Linear analysis. ∂J/∂(t, λ) of both molecules by central differences gives σ²_lin = gᵀ C g and its shares in the
molecular frame (x long axis, y short axis, z normal; T_ = translation, R_ = libration).

Units: Å, Å², rad, meV."""
import math
import re

import numpy as np

KEYS = ("T_long", "T_short", "T_normal", "R_long", "R_short", "R_normal")
HEAVY_MIN = 4


# ---------------------------------------------------------------------------------------------- CIF
def _num(v):
    try:
        return float(re.sub(r"\(.*?\)", "", str(v)))
    except ValueError:
        return None


def read_adp(path):
    """Asymmetric-unit atoms with U (Cartesian, Å²) and the symmetry-expanded unit cell.
    Returns {"lattice", "atoms": [(label, symbol, frac, Ucart, aniso)], "cell_atoms": [(symbol, frac, Ucart, aniso)],
    "T_meas": K or None, "n_aniso": int}."""
    from pathlib import Path

    from .crystal import COVALENT_RADII, _cif_tokens, _parse_symop, cell_matrix
    text = Path(path).read_text(errors="ignore")
    blocks = re.split(r"(?im)^data_", text)
    text = next((b for b in blocks if "_atom_site_fract_x" in b.lower()), text)
    tags, loops = _cif_tokens(text)
    cell = [_num(tags[k]) for k in ("_cell_length_a", "_cell_length_b", "_cell_length_c",
                                    "_cell_angle_alpha", "_cell_angle_beta", "_cell_angle_gamma")]
    lat = cell_matrix(*cell)
    A = lat.T                                                     # columns = lattice vectors
    rec = np.linalg.inv(lat).T                                    # rows = reciprocal vectors (no 2π)
    N = np.diag(np.linalg.norm(rec, axis=1))
    ops = ["x,y,z"]
    for lp in loops:
        for key in ("_symmetry_equiv_pos_as_xyz", "_space_group_symop_operation_xyz"):
            if key in lp["heads"]:
                ops = [row[lp["heads"].index(key)] for row in lp["rows"]]
    site = next((lp for lp in loops if "_atom_site_fract_x" in lp["heads"]), None)
    if site is None:
        raise ValueError(f"{path}: no _atom_site_fract_x coordinates")
    aniso = {}
    for lp in loops:
        h = lp["heads"]
        if "_atom_site_aniso_u_11" in h:
            lab = h.index("_atom_site_aniso_label")
            ks = [h.index(f"_atom_site_aniso_u_{k}") for k in ("11", "22", "33", "12", "13", "23")]
            for row in lp["rows"]:
                v = [_num(row[k]) for k in ks]
                if None not in v:
                    u = np.array([[v[0], v[3], v[4]], [v[3], v[1], v[5]], [v[4], v[5], v[2]]])
                    aniso[row[lab]] = A @ N @ u @ N @ A.T
        elif "_atom_site_aniso_b_11" in h:
            lab = h.index("_atom_site_aniso_label")
            ks = [h.index(f"_atom_site_aniso_b_{k}") for k in ("11", "22", "33", "12", "13", "23")]
            for row in lp["rows"]:
                v = [_num(row[k]) for k in ks]
                if None not in v:
                    u = np.array([[v[0], v[3], v[4]], [v[3], v[1], v[5]], [v[4], v[5], v[2]]]) / (8 * math.pi ** 2)
                    aniso[row[lab]] = A @ N @ u @ N @ A.T
    h = site["heads"]
    get = lambda row, k: row[h.index(k)] if k in h else None  # noqa: E731
    atoms = []
    for row in site["rows"]:
        lab = get(row, "_atom_site_label") or ""
        sym = get(row, "_atom_site_type_symbol") or lab
        sym = re.match(r"[A-Za-z]{1,2}", sym).group(0)
        sym = sym[0].upper() + sym[1:].lower()
        if sym not in COVALENT_RADII and sym[0] in COVALENT_RADII:
            sym = sym[0]
        occ = _num(get(row, "_atom_site_occupancy") or 1) or 1.0
        grp = (get(row, "_atom_site_disorder_group") or ".").strip()
        if grp not in (".", "?", "1") or occ < 0.5:
            continue
        f = np.array([_num(get(row, k)) for k in ("_atom_site_fract_x", "_atom_site_fract_y", "_atom_site_fract_z")])
        if lab in aniso:
            U, an = aniso[lab], True
        else:
            ui = _num(get(row, "_atom_site_u_iso_or_equiv") or "")
            if ui is None:
                bi = _num(get(row, "_atom_site_b_iso_or_equiv") or "")
                ui = bi / (8 * math.pi ** 2) if bi is not None else None
            U, an = (np.eye(3) * ui if ui is not None else None), False
        atoms.append((lab, sym, f, U, an))
    cell_atoms = []
    for op in ops:
        rot, tr = _parse_symop(op)
        rot = np.asarray(rot, float)
        Rc = A @ rot @ np.linalg.inv(A)
        for lab, sym, f, U, an in atoms:
            f2 = (rot @ f + np.asarray(tr, float)) % 1.0
            dup = False
            for s2, g2, _, _ in cell_atoms:
                if s2 == sym:
                    d = f2 - g2
                    d -= np.round(d)
                    if np.linalg.norm(d @ lat) < 0.3:
                        dup = True
                        break
            if not dup:
                cell_atoms.append((sym, f2, None if U is None else Rc @ U @ Rc.T, an))
    T = None
    for k in ("_diffrn_ambient_temperature", "_cell_measurement_temperature"):
        if k in tags and _num(tags[k]):
            T = _num(tags[k])
            break
    return {"lattice": lat, "atoms": atoms, "cell_atoms": cell_atoms, "T_meas": T,
            "n_aniso": sum(1 for a in atoms if a[4]), "n_atoms": len(atoms), "n_symops": len(ops)}


def lookup(adp, symbols, X, tol=0.25):
    """U (Cartesian) and anisotropy flag of every atom of a molecule (any lattice translation) from the cell list."""
    lat = adp["lattice"]
    inv = np.linalg.inv(lat)
    fr = np.array([a[1] for a in adp["cell_atoms"]])
    out = []
    for s, x in zip(symbols, np.asarray(X, float)):
        d = (x @ inv) - fr
        d -= np.round(d)
        dist = np.linalg.norm(d @ lat, axis=1)
        k = int(np.argmin(dist))
        if dist[k] < tol and adp["cell_atoms"][k][0] == s:
            out.append((adp["cell_atoms"][k][2], adp["cell_atoms"][k][3]))
        else:
            out.append((None, False))
    return out


# ---------------------------------------------------------------------------------------------- TLS
def _M(r):
    x, y, z = r
    return np.array([[0.0, z, -y], [-z, 0.0, x], [y, -x, 0.0]])


def _tls_U(p, r):
    T = np.array([[p[0], p[3], p[4]], [p[3], p[1], p[5]], [p[4], p[5], p[2]]])
    L = np.array([[p[6], p[9], p[10]], [p[9], p[7], p[11]], [p[10], p[11], p[8]]])
    S = np.array([[p[12], p[13], p[14]], [p[15], p[16], p[17]], [p[18], p[19], -p[12] - p[16]]])
    M = _M(r)
    return T + M @ L @ M.T + M @ S + S.T @ M.T, T, L, S


def tls_fit(X, U, origin=None):
    """TLS fit of the Cartesian U (list of 3×3, Å²) at positions X (Å). Returns dict with T, L (rad²), S, C (6×6,
    order t, λ, projected on positive semidefinite), R (fit residual Σ|ΔU|²/Σ|U|², square root), origin."""
    X = np.asarray(X, float)
    o = X.mean(0) if origin is None else np.asarray(origin, float)
    iu = [(0, 0), (1, 1), (2, 2), (0, 1), (0, 2), (1, 2)]
    rows, obs = [], []
    for x, u in zip(X, U):
        r = x - o
        cols = []
        for k in range(20):
            p = np.zeros(20)
            p[k] = 1.0
            Uk = _tls_U(p, r)[0]
            cols.append([Uk[i, j] for i, j in iu])
        rows += list(np.array(cols).T)
        obs += [u[i, j] for i, j in iu]
    Amat, b = np.array(rows), np.array(obs)
    p, *_ = np.linalg.lstsq(Amat, b, rcond=None)
    _, T, L, S = _tls_U(p, np.zeros(3))
    res = b - Amat @ p
    R = float(np.sqrt((res ** 2).sum() / max((b ** 2).sum(), 1e-30)))
    C = np.block([[T, S.T], [S, L]])
    C = (C + C.T) / 2
    w, v = np.linalg.eigh(C)
    clipped = float(-w.min() / max(w.max(), 1e-30)) if w.min() < 0 else 0.0
    C = v @ np.diag(np.clip(w, 0, None)) @ v.T
    return {"T": T, "L": L, "S": S, "C": C, "R": R, "origin": o, "n_atoms": len(X), "clipped_rel": clipped,
            "rms_lib_deg": float(np.degrees(np.sqrt(max(np.trace(L), 0) / 3))),
            "rms_trans_A": float(np.sqrt(max(np.trace(T), 0) / 3))}


def molecule_tls(adp, symbols, X, use_h=False):
    """TLS of one molecule; heavy atoms with anisotropic U by default."""
    look = lookup(adp, symbols, X)
    idx = [i for i, (s, (U, an)) in enumerate(zip(symbols, look))
           if U is not None and (an or use_h) and (use_h or s != "H")]
    if len(idx) < HEAVY_MIN:
        raise ValueError(f"only {len(idx)} atoms of the molecule have anisotropic displacement parameters in the CIF "
                         f"(at least {HEAVY_MIN} needed)")
    X = np.asarray(X, float)
    heavy = [i for i, s in enumerate(symbols) if s != "H"]
    o = X[heavy].mean(0)
    f = tls_fit(X[idx], [look[i][0] for i in idx], origin=o)
    f["n_missing"] = len([1 for s, (U, _) in zip(symbols, look) if s != "H" and U is None])
    return f


def molecular_frame(symbols, X):
    """Rows: long axis, short axis, plane normal (heavy-atom inertia)."""
    X = np.asarray(X, float)
    h = X[[i for i, s in enumerate(symbols) if s != "H"]]
    h = h - h.mean(0)
    w, v = np.linalg.eigh(h.T @ h)
    ax = v[:, ::-1].T
    if np.linalg.det(ax) < 0:
        ax[2] *= -1
    return ax


# ---------------------------------------------------------------------------------------------- sampling
def _rodrigues(w):
    th = np.linalg.norm(w)
    if th < 1e-14:
        return np.eye(3)
    k = w / th
    K = np.array([[0, -k[2], k[1]], [k[2], 0, -k[0]], [-k[1], k[0], 0]])
    return np.eye(3) + math.sin(th) * K + (1 - math.cos(th)) * K @ K


class _Mover:
    def __init__(self, symbols, X, origin):
        from .eht import monomer
        self.s = list(symbols)
        self.X = np.asarray(X, float)
        self.o = np.asarray(origin, float)
        self.mono = monomer(self.s, self.X)

    def moved(self, z):
        from .eht import build_basis, rotate_coefficients
        R = _rodrigues(z[3:])
        x = (self.X - self.o) @ R.T + self.o + z[:3]
        shells, _, _ = build_basis(self.s, x)
        mono = dict(self.mono, C=rotate_coefficients(self.mono["shells"], self.mono["C"], R), shells=shells)
        return [(s, *p) for s, p in zip(self.s, x)], mono


def _J(ma, mb, za, zb, pi=False):
    from .eht import eht_transfer_integrals
    aa, mA = ma.moved(za)
    bb, mB = mb.moved(zb)
    r = eht_transfer_integrals(aa, bb, esd=False, _mono_a=mA, _mono_b=mB, pi=pi)["results"]
    return r["HOMO"]["J_eff_meV"], r["LUMO"]["J_eff_meV"]


def dimer_disorder(sa, Xa, sb, Xb, tls_a, tls_b, scale=1.0, n_samples=100, seed=7, pi=False, linear=True,
                   frame=None):
    """⟨J⟩ and σ_J (meV, hole/electron) of one dimer: independent rigid motions (upper bound), librations only
    (lower bound), linear estimate and its shares in the molecular frame of A (or `frame`)."""
    rng = np.random.default_rng(seed)
    ma, mb = _Mover(sa, Xa, tls_a["origin"]), _Mover(sb, Xb, tls_b["origin"])
    Ca, Cb = tls_a["C"] * scale, tls_b["C"] * scale
    j0 = np.array(_J(ma, mb, np.zeros(6), np.zeros(6), pi))
    La, Lb = Ca[3:, 3:], Cb[3:, 3:]
    ind, lib = [], []
    for _ in range(n_samples):
        ind.append(_J(ma, mb, rng.multivariate_normal(np.zeros(6), Ca, method="eigh"),
                      rng.multivariate_normal(np.zeros(6), Cb, method="eigh"), pi))
    for _ in range(n_samples):
        za = np.r_[np.zeros(3), rng.multivariate_normal(np.zeros(3), La, method="eigh")]
        zb = np.r_[np.zeros(3), rng.multivariate_normal(np.zeros(3), Lb, method="eigh")]
        lib.append(_J(ma, mb, za, zb, pi))
    ind, lib = np.array(ind), np.array(lib)
    out = {}
    for c, car in enumerate(("hole", "electron")):
        out[car] = {"J0_meV": float(j0[c]), "mean_meV": float(ind[:, c].mean()),
                    "sigma_meV": float(ind[:, c].std(ddof=1)), "sigma_lib_meV": float(lib[:, c].std(ddof=1)),
                    "mean_lib_meV": float(lib[:, c].mean())}
    if linear:
        ht, hr = 0.02, 0.003
        g = np.zeros((2, 12))
        for k in range(12):
            h = ht if k % 6 < 3 else hr
            dz = np.zeros(12)
            dz[k] = h
            jp = np.array(_J(ma, mb, dz[:6], dz[6:], pi))
            jm = np.array(_J(ma, mb, -dz[:6], -dz[6:], pi))
            g[:, k] = (jp - jm) / (2 * h)
        ax = molecular_frame(sa, Xa) if frame is None else frame
        Q = np.zeros((6, 6))
        Q[:3, :3] = ax
        Q[3:, 3:] = ax
        for c, car in enumerate(("hole", "electron")):
            sh = np.zeros(6)
            tot = 0.0
            for gm, Cm in ((g[c, :6], Ca), (g[c, 6:], Cb)):
                gq, Cq = Q @ gm, Q @ Cm @ Q.T
                part = gq * (Cq @ gq)
                sh += part
                tot += float(gm @ Cm @ gm)
            out[car]["sigma_lin_meV"] = math.sqrt(max(tot, 0.0))
            out[car]["shares"] = {k: float(v / tot) if tot > 0 else 0.0 for k, v in zip(KEYS, sh)}
    return out


# ---------------------------------------------------------------------------------------------- crystal
def analyse(cif, T=300.0, cutoff=4.0, n_samples=100, seed=7, t_meas=None, scale=None, use_h=False, pi=False,
            min_J=2.0, on_progress=None):
    """All dimer groups of the reference molecule. Returns a JSON-ready dict."""
    from .crystal import find_dimers, find_molecules, read_cif
    adp = read_adp(cif)
    warns = []
    if adp["n_aniso"] == 0:
        raise ValueError(f"{cif}: no anisotropic displacement parameters (_atom_site_aniso_U_11 …) in the CIF")
    Tm = t_meas or adp["T_meas"]
    if Tm is None:
        Tm = 293.0
        warns.append("measurement temperature not found in the CIF; 293 K assumed (set --t-meas)")
    if Tm < 150 and scale is None:
        warns.append(f"measured at {Tm:g} K: zero-point motion is a sizeable part of U, so scaling by T/T_meas "
                     "overestimates the room-temperature amplitudes (σ_J is an upper estimate)")
    f = float(scale) if scale is not None else T / Tm
    crys = read_cif(cif)
    mols = find_molecules(crys)
    res = find_dimers(crys, mols, ref=0, cutoff=cutoff)
    sa = [s for s, _ in res["atoms_a"]]
    Xa = np.array([x for _, x in res["atoms_a"]])
    tls_a = molecule_tls(adp, sa, Xa, use_h)
    if tls_a["R"] > 0.25:
        warns.append(f"TLS fit residual R = {tls_a['R']:.2f}: internal motions or static disorder are large; "
                     "the rigid-body picture is approximate")
    if tls_a["clipped_rel"] > 0.05:
        warns.append("the fitted TLS covariance was not positive definite and has been corrected")
    frame = molecular_frame(sa, Xa)
    groups = []
    for n, g in enumerate(res["groups"]):
        d = g["members"][0]
        sb = [s for s, _ in d["atoms_b"]]
        Xb = np.array([x for _, x in d["atoms_b"]])
        tls_b = molecule_tls(adp, sb, Xb, use_h)
        r = dimer_disorder(sa, Xa, sb, Xb, tls_a, tls_b, f, n_samples, seed + n, pi, frame=frame)
        groups.append({"id": g["id"], "r_centroid_A": d["r_centroid"], "multiplicity": len(g["members"]),
                       "vector_A": d["vector"], **r})
        if on_progress:
            on_progress(n + 1, len(res["groups"]))
    summ = {}
    for car in ("hole", "electron"):
        sel = [g for g in groups if abs(g[car]["J0_meV"]) >= min_J]
        if not sel:
            summ[car] = None
            continue
        wJ = sum(g["multiplicity"] * g[car]["J0_meV"] ** 2 for g in sel)
        s_up = math.sqrt(sum(g["multiplicity"] * g[car]["sigma_meV"] ** 2 for g in sel) / wJ)
        s_lo = math.sqrt(sum(g["multiplicity"] * g[car]["sigma_lib_meV"] ** 2 for g in sel) / wJ)
        summ[car] = {"sigma_over_J": s_up, "sigma_over_J_lib": s_lo,
                     "sigma_over_J_mid": math.sqrt(s_up * s_lo), "n_groups": len(sel)}
    return {"cif": cif, "T": T, "T_meas": Tm, "scale": f, "n_aniso": adp["n_aniso"], "n_atoms": adp["n_atoms"],
            "tls": {k: (v.tolist() if isinstance(v, np.ndarray) else v) for k, v in tls_a.items()},
            "groups": groups, "summary": summ, "warnings": warns, "min_J_meV": min_J, "cutoff": cutoff,
            "n_samples": n_samples}


def per_bond_sigma(cif, result, carrier, cutoff, eht_coup):
    """{bond index: relative σ} for transport.tlt_mobility via the group of every edge (upper and lower bound)."""
    from .crystal import find_molecules, read_cif
    from .kmc import graph_from_crystal
    from .transport import bond_index
    crys = read_cif(cif)
    mols = find_molecules(crys)
    code = {gid: {carrier: float(gid)} for gid in eht_coup}
    gcode = graph_from_crystal(crys, mols, code, cutoff, carrier=carrier, signed=True)
    rel = {}
    for g in result["groups"]:
        j = abs(g[carrier]["J0_meV"])
        rel[g["id"]] = ((g[carrier]["sigma_meV"] / j, g[carrier]["sigma_lib_meV"] / j) if j > 1e-6 else (0.0, 0.0))
    return gcode, rel, bond_index


def format_report(r):
    t = r["tls"]
    lines = [f"{r['cif']}: {r['n_aniso']}/{r['n_atoms']} atoms with anisotropic U; measured at {r['T_meas']:g} K, "
             f"amplitudes scaled ×{r['scale']:.2f} → {r['T']:g} K",
             f"TLS of the reference molecule: R = {t['R']:.3f}, rms translation {t['rms_trans_A']:.3f} Å, "
             f"rms libration {t['rms_lib_deg']:.2f}° (at the measurement temperature)"]
    for w in r["warnings"]:
        lines.append(f"  [warning] {w}")
    for car in ("hole", "electron"):
        lines.append(f"{car}: group  r/Å  ×m   J/meV   σ_J indep.  σ_J lib.   σ_lin   σ/|J|   largest shares")
        for g in r["groups"]:
            c = g[car]
            if abs(c["J0_meV"]) < r["min_J_meV"]:
                continue
            sh = sorted(c.get("shares", {}).items(), key=lambda kv: -kv[1])[:2]
            shs = ", ".join(f"{k} {100 * v:.0f}%" for k, v in sh)
            lines.append(f"  {g['id']:>5} {g['r_centroid_A']:5.2f} {g['multiplicity']:>3} {c['J0_meV']:8.1f} "
                         f"{c['sigma_meV']:10.1f} {c['sigma_lib_meV']:10.1f} {c.get('sigma_lin_meV', float('nan')):8.1f} "
                         f"{c['sigma_meV'] / max(abs(c['J0_meV']), 1e-9):7.2f}   {shs}")
        s = r["summary"].get(car)
        if s:
            lines.append(f"  σ/J̄ = {s['sigma_over_J_lib']:.2f} (librations only, lower bound) … "
                         f"{s['sigma_over_J']:.2f} (independent molecules, upper bound); geometric mean "
                         f"{s['sigma_over_J_mid']:.2f} → tlt --sigma {s['sigma_over_J_mid']:.2f}")
    return "\n".join(lines)
