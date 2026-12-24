"""Spontaneous orientation polarization (SOP) and surface potential of a deposited film (gsp).

Vapour-deposited films of polar molecules often show a surface potential that grows linearly with the thickness
(giant surface potential, measured by Kelvin probe; it shifts injection barriers and causes charge accumulation at
interfaces). Here it comes from the MD film and the fixed force-field charges in two ways:

  dipoles     P_z = Σ μ_z / V of the molecules in the film interior (surface slabs left out);
              slope dV/dd = P_z / (ε0 ε_r), SOP charge density σ = P_z (at the interfaces);
  profile     φ(z) by integrating Poisson's equation twice over the laterally averaged charge density of all atoms
              (molecules whole), so surface quadrupole layers are included; V(d) = φ(top) − φ(substrate).

Convention: V > 0 when the molecular dipoles (− → +) point on average away from the substrate (positive ends to the
free surface). Kelvin-probe papers differ in the sign of the contact potential difference: compare magnitudes and the
direction of the dipoles. The MD charges are not polarizable, so the bare potential is screened by the electronic
permittivity ε_r ≈ n² (≈ 3 for organic films, or the n̄² of refractive).
"""
import json
import os

import numpy as np

E_A_TO_D = 4.80320                  # 1 e·Å in Debye
COUL_V_A = 180.9512                 # e / ε0 in V·Å  (4π × 14.3996)


def film_charges(film_dir):
    """{residue name: charges} from a film-setup directory (film.json + molecule itps)."""
    from .mdsetup import read_itp
    rec = json.load(open(os.path.join(film_dir, "film.json"), encoding="utf-8"))
    out = {}
    for nm, mt in zip(rec["names"], rec["moltypes"]):
        t = read_itp(os.path.join(film_dir, f"{mt}.itp"))
        out[nm] = np.array([a["charge"] for a in t["atoms"]])
    return out


def analyse(frames, charges, dz=0.5, trim=10.0, eps_r=3.0, slab=None):
    """frames: gro dictionaries (SUB atoms ignored); charges: {resname: q per atom}. trim: Å left out at the bottom
    and top of the film for the interior polarization. slab: thickness / Å of the slices of the P_z depth profile
    (default 4 × dz, at least 5 Å). Returns dict."""
    from .morphology import split_residues, unwrap
    zs, qs, mu_z, mu_abs, cz, area, zsub = [], [], [], [], [], [], []
    nfr = 0
    for f in frames:
        nfr += 1
        box = np.asarray(f["box"], float)
        area.append(float(abs(np.cross(box[0], box[1])[2])) if box.ndim == 2 else float(box[0] * box[1]))
        zf, qf = [], []
        for rn, idx in split_residues(f):
            if rn == "SUB":
                zsub.append(float(f["X"][idx, 2].max()))
                continue
            if rn not in charges:
                continue
            q = charges[rn]
            if len(q) != len(idx):
                raise ValueError(f"residue {rn}: {len(idx)} atoms, {len(q)} charges")
            X = unwrap(f["X"][idx], box)
            zf.append(X[:, 2]); qf.append(q)
            c = X.mean(0)
            mu = (q[:, None] * (X - c)).sum(0)                     # e·Å (origin-free for neutral molecules)
            mu_z.append(mu[2]); mu_abs.append(np.linalg.norm(mu)); cz.append((nfr - 1, c[2]))
        if not zf:
            raise ValueError("no molecules with charges in a frame (check the residue names)")
        zs.append(np.concatenate(zf)); qs.append(np.concatenate(qf))
    mu_z, mu_abs = np.array(mu_z), np.array(mu_abs)
    fid = np.array([k for k, _ in cz], int)
    czv = np.array([c for _, c in cz])
    A = float(np.mean(area))
    # film limits frame by frame: a film that moves as a whole (or a trajectory of a growing film) must not be
    # taken as one thick film
    bot = np.array([czv[fid == k].min() for k in range(nfr)])
    top = np.array([czv[fid == k].max() for k in range(nfr)])
    czr = czv - bot[fid]                                            # height above the bottom of its own frame
    thick = float(np.mean(top - bot))
    z_bot = 0.0
    # interior polarization from the molecular dipoles
    inside = (czr > trim) & (czv < top[fid] - trim)
    if inside.sum() < 5:
        raise ValueError(f"too few molecules in the film interior (trim {trim:g} Å): use a smaller --trim")
    vol = A * float(np.sum(np.maximum(top - bot - 2 * trim, 1e-6)))
    P = float(mu_z[inside].sum() / vol)                             # e/Å²
    slope_bare = COUL_V_A * P                                       # V/Å
    zs = [z - b for z, b in zip(zs, bot)]
    # potential profile
    zmin = min(float(z.min()) for z in zs) - 5.0
    zmax = max(float(z.max()) for z in zs) + 5.0
    edges = np.arange(zmin, zmax + dz, dz)
    rho = np.zeros(len(edges) - 1)
    for z, q in zip(zs, qs):
        h, _ = np.histogram(z, edges, weights=q)
        rho += h
    rho /= nfr * A * dz                                             # e/Å³
    zc = 0.5 * (edges[1:] + edges[:-1])
    Ez = np.cumsum(rho) * dz                                        # (ε0/e) E, e/Å²
    phi = -COUL_V_A * np.cumsum(Ez) * dz                            # V (bare)
    phi -= phi[0]
    # depth profile of P_z
    w = slab or max(5.0, 4 * dz)
    prof = []
    for z0 in np.arange(0.0, thick, w):
        s = (czr >= z0) & (czr < z0 + w)
        if s.sum() >= 3:
            prof.append({"z0_A": float(z0), "z1_A": float(z0 + w), "molecules": float(s.sum() / nfr),
                         "P_z_mC_m2": float(mu_z[s].sum() / (A * w * nfr) * 1.602176634e-19 / 1e-20 * 1e3),
                         "cos_order": float(mu_z[s].sum() / max(mu_abs[s].sum(), 1e-12))})
    V_bare = float(phi[-1])
    return {"frames": nfr, "area_A2": A, "thickness_nm": thick / 10, "molecules_per_frame": float(len(mu_z) / nfr),
            "interior_molecules_per_frame": float(inside.sum() / nfr), "trim_A": trim, "eps_r": eps_r,
            "mean_abs_dipole_D": float(mu_abs.mean() * E_A_TO_D),
            "mean_dipole_z_D": float(mu_z.mean() * E_A_TO_D),
            "dipole_order": float(mu_z[inside].sum() / max(mu_abs[inside].sum(), 1e-12)),
            "P_z_mC_m2": P * 1.602176634e-19 / 1e-20 * 1e3,
            "slope_bare_mV_nm": slope_bare * 1e4, "slope_mV_nm": slope_bare * 1e4 / eps_r,
            "V_profile_bare_V": V_bare, "V_profile_V": V_bare / eps_r,
            "V_dipole_V": slope_bare * thick / eps_r,
            "z_A": (zc - z_bot).tolist(), "phi_V": (phi / eps_r).tolist(), "rho_e_A3": rho.tolist(),
            "depth_profile": prof, "net_charge_e": float(sum(q.sum() for q in qs) / nfr)}


def figure(res, out):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    fig, axs = plt.subplots(1, 2, figsize=(9, 3.6))
    z = np.array(res["z_A"]) / 10
    axs[0].plot(z, np.array(res["phi_V"]) * 1e3, color="#3C5DA8")
    axs[0].axvline(0, color="0.6", lw=0.8)
    axs[0].axvline(res["thickness_nm"], color="0.6", lw=0.8)
    axs[0].set_xlabel("height above the film bottom / nm")
    axs[0].set_ylabel(f"φ / mV  (ε_r = {res['eps_r']:g})")
    pr = res["depth_profile"]
    if pr:
        zz = [0.05 * (p["z0_A"] + p["z1_A"]) for p in pr]
        axs[1].plot(zz, [p["P_z_mC_m2"] for p in pr], "o-", color="#C8423B")
        axs[1].axhline(res["P_z_mC_m2"], color="0.4", ls="--", lw=0.8)
    axs[1].set_xlabel("height / nm")
    axs[1].set_ylabel("P_z / mC m⁻²")
    for ax in axs:
        for sp in ("top", "right"):
            ax.spines[sp].set_visible(False)
    fig.tight_layout()
    fig.savefig(out, dpi=200, facecolor="white")
    plt.close(fig)
