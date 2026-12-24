# -*- coding: utf-8 -*-
"""Refractive-index anisotropy of a deposited film from the polarizability of every molecule in its own film
conformation (refractive --thole).

1. Atomic Thole model (isotropic atomic polarizabilities, linear damping) for each molecule of the film; the molecular
   tensor α_m = Σ_ij B⁻¹_ij, B = diag(1/α_i) − T_ij (dipole–dipole tensor damped at short range), solved directly
   (one 3N × 3N system per molecule).
2. The atomic polarizabilities are calibrated on the quantum-chemical α of the reference geometry: "iso" scales all
   atomic values so that the mean polarizability is reproduced; "full" also fits the damping width so that the three
   principal values are reproduced as well as possible (anisotropy of the molecule).
3. Laboratory tensor ⟨α⟩ over the molecules of the film interior (top and bottom surface layers left out, number
   density counted in the same slab), z = film normal.
4. Tensor Clausius–Mossotti relation for each principal direction i (o: in-plane, e: normal):
       (ε_i − 1)/(ε_i + 2) = (4π/3) N ⟨α⟩_ii,   n_i = √ε_i,
   compared with the Vuks form of the rigid model.
5. Wavelength: the static α is scaled by α_iso(ω)/α_iso(0) of the excited states (--td: sum over states plus the
   background oscillator) or of one oscillator at E0 (--e0); without them the static (long-wavelength) values are
   given.
"""
import math

import numpy as np

from .polar import THOLE_A, THOLE_ALPHA

A3_CM3 = 1e-24
BOHR3_A3 = 0.529177210903 ** 3


# ------------------------------------------------------------------------------------------------ Thole tensors
def _relay(Y, alpha, a):
    """B matrices (M, 3N, 3N) for molecule coordinates Y (M, N, 3) Å and atomic polarizabilities alpha (N,) Å³."""
    Y = np.asarray(Y, float)
    if Y.ndim == 2:
        Y = Y[None]
    M, N, _ = Y.shape
    d = Y[:, None, :, :] - Y[:, :, None, :]                     # (M, N, N, 3): r_j − r_i
    r2 = (d * d).sum(-1)
    eye = np.eye(N, dtype=bool)
    r2[:, eye] = np.inf
    r = np.sqrt(r2)
    s = np.asarray(alpha, float) ** (1.0 / 6.0)
    v = r / (a * s[:, None] * s[None, :])
    v = np.where(np.isfinite(v), v, 2.0)
    near = v < 1.0
    l3 = np.where(near, 4 * v ** 3 - 3 * v ** 4, 1.0)
    l5 = np.where(near, v ** 4, 1.0)
    c3 = l3 / (r2 * r)
    c5 = 3.0 * l5 / (r2 * r2 * r)
    T = c5[..., None, None] * d[..., :, None] * d[..., None, :] - c3[..., None, None] * np.eye(3)
    T[:, eye] = 0.0
    B = -T.transpose(0, 1, 3, 2, 4).reshape(M, 3 * N, 3 * N)
    idx = np.arange(3 * N)
    B[:, idx, idx] += np.repeat(1.0 / np.asarray(alpha, float), 3)
    return B


def molecular_tensors(Y, alpha, a=THOLE_A, chunk=64):
    """Thole polarizability tensors (M, 3, 3) / Å³ of M molecules with coordinates Y (M, N, 3) / Å."""
    Y = np.asarray(Y, float)
    if Y.ndim == 2:
        Y = Y[None]
    M, N, _ = Y.shape
    rhs = np.tile(np.eye(3), (N, 1))
    out = np.empty((M, 3, 3))
    step = max(1, int(chunk * (60.0 / max(N, 1)) ** 2))
    for i0 in range(0, M, step):
        B = _relay(Y[i0:i0 + step], alpha, a)
        X = np.linalg.solve(B, np.broadcast_to(rhs, (len(B),) + rhs.shape))
        out[i0:i0 + step] = X.reshape(len(B), N, 3, 3).sum(1)
    return 0.5 * (out + out.transpose(0, 2, 1))


def atomic_alpha(symbols, scale=1.0, table=None):
    t = dict(THOLE_ALPHA, **(table or {}))
    miss = sorted({e for e in symbols if e not in t})
    if miss:
        raise ValueError("no Thole atomic polarizability for the elements " + ", ".join(miss))
    return np.array([t[e] for e in symbols], float) * scale


def calibrate(symbols, X, alpha_ref, mode="iso", table=None):
    """Atomic polarizabilities that reproduce the reference tensor alpha_ref (Å³) on geometry X. mode "iso": common
    scale factor for the mean; "full": scale factor and damping width for the three principal values. Returns
    {"alpha": atomic values Å³, "scale", "a", "principal_ref", "principal_model", "anisotropy_ref", ...}."""
    ref_w = np.linalg.eigvalsh(0.5 * (np.asarray(alpha_ref) + np.asarray(alpha_ref).T))
    base = atomic_alpha(symbols, 1.0, table)

    def model(s, a):
        return np.linalg.eigvalsh(molecular_tensors(X, base * s, a)[0])

    def iso_scale(a):
        lo, hi = 0.2, 3.0
        for _ in range(40):
            mid = 0.5 * (lo + hi)
            if model(mid, a).mean() < ref_w.mean():
                lo = mid
            else:
                hi = mid
        return 0.5 * (lo + hi)

    a = THOLE_A
    s = iso_scale(a)
    if mode == "full":
        from scipy.optimize import minimize_scalar

        def cost(la):
            aa = math.exp(la)
            return float((((model(iso_scale(aa), aa) - ref_w) / ref_w.mean()) ** 2).sum())
        r = minimize_scalar(cost, bounds=(math.log(0.6), math.log(4.0)), method="bounded",
                            options={"xatol": 1e-3})
        a = math.exp(r.x)
        s = iso_scale(a)
    w = model(s, a)

    def aniso(v):
        return float(v[2] - 0.5 * (v[0] + v[1]))
    return {"alpha": base * s, "scale": float(s), "a": float(a), "mode": mode, "principal_ref": ref_w.tolist(),
            "principal_model": w.tolist(), "anisotropy_ref": aniso(ref_w), "anisotropy_model": aniso(w),
            "iso_ref": float(ref_w.mean()), "iso_model": float(w.mean())}


# ------------------------------------------------------------------------------------------------ film
def film_molecules(path, natoms, resname=None, frames=None, normal=(0, 0, 1)):
    """Per frame: (coordinates (M, natoms, 3) unwrapped, centroid z, box area Å²) of the residues with natoms atoms."""
    from .morphology import read_trajectory, split_residues, unwrap
    nz = np.asarray(normal, float) / np.linalg.norm(normal)
    out = []
    for f in read_trajectory(path, None, frames):
        res = [idx for rn, idx in split_residues(f) if len(idx) == natoms and (resname is None or rn == resname)]
        if not res:
            raise ValueError(f"{path}: no residue with {natoms} atoms" + (f" named {resname}" if resname else ""))
        P = np.array([unwrap(f["X"][idx], f["box"]) for idx in res])
        b = np.asarray(f["box"], float)
        area = float(abs(np.cross(b[0], b[1])[2])) if b.ndim == 2 else float(b[0] * b[1])
        out.append((P, P.mean(1) @ nz, area))
    return out


def film_tensors(path, symbols, alpha_atoms, a=THOLE_A, resname=None, frames=None, trim_bottom=10.0,
                 trim_top=10.0, max_mol=None, seed=0):
    """Thole tensors of the molecules in the film interior. trim_*: Å of centroid height left out at the bottom and
    top. max_mol: at most this many molecules per frame (random subset; the density still counts all). Returns
    {"T": (K, 3, 3) Å³, "z": (K,), "N_cm-3": density of the slab, "slab_A": (z0, z1) of the last frame,
    "molecules_per_frame", "frames", "area_A2"}."""
    rng = np.random.default_rng(seed)
    thin = False
    Ts, zs, dens, nin, areas = [], [], [], [], []
    slab = (0.0, 0.0)
    fr = film_molecules(path, len(symbols), resname, frames)
    for P, zc, area in fr:
        z0, z1 = float(zc.min()) + trim_bottom, float(zc.max()) - trim_top
        if z1 - z0 < 5.0:                   # thin film: keep every molecule, the density then includes the surfaces
            z0, z1, thin = float(zc.min()), float(zc.max()) + 1e-6, True
            if z1 - z0 < 5.0:
                raise ValueError(f"{path}: film thinner than 5 Å")
        sel = np.where((zc >= z0) & (zc <= z1))[0]
        dens.append(len(sel) / (area * (z1 - z0) * A3_CM3))
        nin.append(len(sel))
        areas.append(area)
        slab = (z0, z1)
        if max_mol and len(sel) > max_mol:
            sel = rng.choice(sel, max_mol, replace=False)
        Ts.append(molecular_tensors(P[sel], alpha_atoms, a))
        zs.append(zc[sel])
    return {"T": np.concatenate(Ts), "z": np.concatenate(zs), "N_cm-3": float(np.mean(dens)), "slab_A": slab,
            "molecules_per_frame": float(np.mean(nin)), "frames": len(fr), "area_A2": float(np.mean(areas)),
            "thin": thin, "all": fr}


def order_of_tensors(T, normal=(0, 0, 1)):
    """S of the long polarizability axis of each molecule relative to the film normal."""
    nz = np.asarray(normal, float) / np.linalg.norm(normal)
    _, V = np.linalg.eigh(T)
    c = V[:, :, 2] @ nz
    return float(np.mean(1.5 * c ** 2 - 0.5))


# ------------------------------------------------------------------------------------------------ indices
def indices_cm(alpha_lab_A3, N_cm3, factor=1.0):
    """Tensor Clausius–Mossotti: ε_i = (1 + 2 K α_ii)/(1 − K α_ii), K = 4πN/3. alpha_lab in Å³ (lab frame, z =
    normal), factor = dispersion scaling of α. Returns n_o, n_e, n_iso, Δn and the Vuks values for comparison."""
    a = np.asarray(alpha_lab_A3, float) * factor
    K = 4 * math.pi / 3 * N_cm3 * A3_CM3
    ao, ae, ai = 0.5 * (a[0, 0] + a[1, 1]), a[2, 2], float(np.trace(a) / 3)
    if K * max(ao, ae) >= 1:
        raise ValueError("K·α ≥ 1 (polarization catastrophe): check the density")

    def eps(x):
        return (1 + 2 * K * x) / (1 - K * x)
    no, ne, ni = math.sqrt(eps(ao)), math.sqrt(eps(ae)), math.sqrt(eps(ai))
    nb2 = eps(ai)
    vo, ve = math.sqrt(1 + K * ao * (nb2 + 2)), math.sqrt(1 + K * ae * (nb2 + 2))
    return {"n_o": no, "n_e": ne, "n_iso": ni, "birefringence": ne - no, "alpha_inplane_A3": ao * 1.0,
            "alpha_normal_A3": ae * 1.0, "alpha_iso_A3": ai, "K_alpha_iso": K * ai,
            "vuks_n_o": vo, "vuks_n_e": ve, "vuks_birefringence": ve - vo}


def dispersion_factor(lam_nm, e0=None, td=None, alpha0_bohr3=None, gamma=0.15, e_bg=None, shape="gauss"):
    """α_iso(λ)/α_iso(0): one oscillator at e0 (eV) or the excited states td (read_td_states, dipoles in any frame)
    with the background to the static alpha0 (bohr³). None: 1 (static)."""
    from .refractive import HC_EV_NM, background, sos_alpha
    w = HC_EV_NM / float(lam_nm)
    if e0:
        x = (w / e0) ** 2
        if x >= 0.97:
            raise ValueError(f"λ = {lam_nm:g} nm is at or above E0 = {e0:g} eV")
        return 1.0 / (1 - x)
    if td is not None and alpha0_bohr3 is not None:
        E, d = np.asarray(td["E_eV"], float), np.asarray(td["d_au"], float)
        bg, _ = background(alpha0_bohr3, E, d, gamma, shape)
        eb = float(e_bg or 1.5 * E.max())
        A = sos_alpha(E, d, w, gamma, shape).real + bg / (1 - (w / eb) ** 2)
        return float(np.trace(A) / np.trace(alpha0_bohr3))
    return 1.0


def depth_profile_cm(T, z, area, nframes, factor=1.0, dz=10.0, min_mol=3):
    """n_o(z), n_e(z) (Clausius–Mossotti) in slices of thickness dz Å; slices with < min_mol molecules per frame are
    skipped."""
    T, z = np.asarray(T), np.asarray(z)
    edges = np.arange(float(z.min()), float(z.max()) + dz, dz)
    out = []
    for k, (z0, z1) in enumerate(zip(edges[:-1], edges[1:])):
        sel = (z >= z0) & ((z < z1) | (k == len(edges) - 2))
        n = int(sel.sum())
        if n / nframes < min_mol:
            continue
        N = n / (nframes * area * dz * A3_CM3)
        try:
            r = indices_cm(T[sel].mean(0), N, factor)
        except ValueError:
            continue
        out.append({"z0": float(z0), "z1": float(z1), "molecules": n / nframes, "N_cm-3": N, "n_o": r["n_o"],
                    "n_e": r["n_e"], "birefringence": r["birefringence"]})
    return out


def analyse_film(path, symbols, cal, resname=None, frames=None, trim_bottom=10.0, trim_top=10.0, density_cm3=None,
                 factor=1.0, profile_dz=None, max_mol=None):
    """Thole tensors of one film → indices (static and at the wavelength factor). Returns a result dictionary."""
    ft = film_tensors(path, symbols, cal["alpha"], cal["a"], resname, frames, trim_bottom, trim_top, max_mol)
    N = density_cm3 or ft["N_cm-3"]
    Tm = ft["T"].mean(0)
    st = indices_cm(Tm, N, 1.0)
    at = indices_cm(Tm, N, factor)
    res = {"film": path, "molecules_per_frame": ft["molecules_per_frame"], "frames": ft["frames"],
           "molecules_used": int(len(ft["T"])), "N_cm-3": N, "N_from_film_cm-3": ft["N_cm-3"],
           "slab_A": list(ft["slab_A"]), "thin_film": ft["thin"], "alpha_lab_A3": Tm.tolist(), "S_long_alpha": order_of_tensors(ft["T"]),
           "alpha_iso_film_A3": float(np.trace(Tm) / 3), "static": st, "factor": factor,
           "n_o": at["n_o"], "n_e": at["n_e"], "n_iso": at["n_iso"], "birefringence": at["birefringence"],
           "vuks_birefringence": at["vuks_birefringence"], "spread_alpha_iso_A3":
               float(np.std(np.trace(ft["T"], axis1=1, axis2=2) / 3))}
    if profile_dz:
        res["depth_profile"] = depth_profile_cm(ft["T"], ft["z"], ft["area_A2"], ft["frames"], factor, profile_dz)
    return res
