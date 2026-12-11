# -*- coding: utf-8 -*-
"""Förster energy transfer and hyperfluorescence: spectral overlap, Förster radius, and the exciton kinetics of a film
host : sensitizer (TADF or phosphor) : terminal emitter (e.g. an MR-TADF emitter).

Spectral overlap and Förster radius (Lakowicz, Principles of Fluorescence Spectroscopy, 3rd ed., ch. 13)
    J = ∫ F_D(λ) ε_A(λ) λ⁴ dλ              F_D: donor emission per wavelength, area 1;  ε_A: M⁻¹ cm⁻¹;  λ: nm
    R0⁶ = 8.79×10⁻⁵ κ² Φ_D n⁻⁴ J  (Å⁶)     R0 = 0.02108 (κ² Φ_D n⁻⁴ J)^{1/6} nm
    k_FRET(r) = (1/τ_D)(R0/r)⁶ = k_r,D · κ² · A / r⁶,   A = 8.79×10⁻⁵ n⁻⁴ J (Å⁶; Φ_D = 1, κ² = 1)
The last form uses the radiative rate of the donor singlet only, so it holds for a TADF sensitizer whose S1 also
decays by intersystem crossing (the prompt lifetime and the total PLQY do not enter).
A spectrum given per energy is converted to per wavelength with the Jacobian E²/hc; ε is a property of each photon
energy and is not converted. ε from a band shape A(E) and an oscillator strength f: ∫ε dν̃ = f / 4.319×10⁻⁹.

Film model
    Molecules on a simple cubic lattice, spacing a = (M̄ / ρ N_A)^{1/3} (M̄: mole-fraction average molar mass);
    every site around a sensitizer is a terminal emitter with probability x_A (mole fraction from the weight
    fractions). For each sampled sensitizer the transfer rates to all emitters within r_c are summed (FRET beyond r_c
    as a continuum, 4π n_A ⟨κ²⟩ A / 3r_c³). κ² of every pair: a number (2/3: dynamic isotropic average) or sampled
    from the orientations of the two transition dipoles (static film; isotropic, or with the horizontal dipole ratios
    Θ of both molecules from the theta command).
    Dexter (triplet) transfer to an emitter: k = k_D0 exp[−β (r − a)] (k_D0: rate to a nearest neighbour, an input
    parameter), optionally also for singlets.

Kinetics of one sensitizer and its emitters (first order; states S_D, T_D, S_A, T_A):
    S_D → S0 (k_r,D + k_nr,D), → T_D (k_ISC,D), → S_A (Σ k_FRET [+ Σ k_Dex,S])
    T_D → S_D (k_RISC,D), → S0 (k_nr,T,D), → T_A (Σ k_Dex,T)
    S_A → S0 (k_r,A + k_nr,A), → T_A (k_ISC,A);   T_A → S_A (k_RISC,A), → S0 (k_nr,T,A)
Yields from the exact time integral (linear solve per sensitizer), the ensemble transient from the eigenvalues of
every sensitizer's rate matrix, analysed as in transient-PL experiments (tvcf.fit_transient). Not included: exciton
migration among sensitizers or host molecules, back transfer from the emitter, and bimolecular annihilation
(see rolloff).
"""
import math

import numpy as np

HC = 1239.841984            # eV·nm
EV_CM = 8065.543937
N_A = 6.02214076e23
F_TO_EPS = 1.0 / 4.319e-9   # ∫ ε dν̃ (M⁻¹ cm⁻²) per unit oscillator strength
R0_CONST = 8.79e-5          # Å⁶ per (M⁻¹ cm⁻¹ nm⁴)


# ------------------------------------------------------------------------------------------------ spectra
def read_columns(spec):
    """'file.csv' or 'file.csv:column' → (x, y) of a two- or multi-column table (header optional). With a header
    the column is chosen by name (or 1-based number); without, the second column is used."""
    path, col = spec, None
    if ":" in spec and not (len(spec) > 1 and spec[1] == ":" and spec.count(":") == 1):
        path, col = spec.rsplit(":", 1)
    header, rows = None, []
    with open(path, encoding="utf-8-sig", errors="ignore") as fh:
        for line in fh:
            parts = [p for p in line.replace(",", " ").replace(";", " ").replace("\t", " ").split() if p]
            if not parts or parts[0].startswith("#"):
                continue
            try:
                rows.append([float(p) for p in parts])
            except ValueError:
                if not rows:
                    header = parts
    rows = [r for r in rows if len(r) >= 2]
    if len(rows) < 5:
        raise ValueError(f"{path}: fewer than 5 numeric rows")
    k = 1
    if col is not None:
        if col.isdigit():
            k = int(col) - 1
        elif header and col in header:
            k = header.index(col)
        else:
            raise ValueError(f"{path}: no column '{col}' (header: {header})")
    a = np.array([(r[0], r[k]) for r in rows if len(r) > k])
    if len(a) < 5:
        raise ValueError(f"{path}: column {k + 1} has fewer than 5 values")
    return a[:, 0], a[:, 1]


def to_energy(x, y, per="unit"):
    """x in nm (median > 100) or eV → increasing E (eV). per='density': y is a spectral density (emission per nm)
    and gets the Jacobian; per='unit': y is a property of each photon energy (ε, cross section) and is kept."""
    x, y = np.asarray(x, float), np.asarray(y, float)
    if np.median(x) > 100:
        E = HC / x
        if per == "density":
            y = y * x ** 2 / HC
    else:
        E = x
    o = np.argsort(E)
    return E[o], np.clip(y[o], 0, None)


def eps_from_shape(E, A, f):
    """ε(E) / M⁻¹cm⁻¹ of a band with shape A(E) (absorbance-like) and oscillator strength f."""
    E, A = np.asarray(E, float), np.asarray(A, float)
    area = _trapz(A, E * EV_CM)
    if area <= 0:
        raise ValueError("absorption band with zero area")
    return F_TO_EPS * f * A / area


def eps_from_states(states, E, fwhm_ev=0.25, nmax=None):
    """ε(E) from vertical excitations [(E_eV, f)] with Gaussian bands (Gaussian broadening, FWHM in eV)."""
    E = np.asarray(E, float)
    s = fwhm_ev / (2 * math.sqrt(2 * math.log(2))) * EV_CM          # σ in cm⁻¹
    eps = np.zeros_like(E)
    for k, (e, f) in enumerate(states):
        if nmax and k >= nmax:
            break
        g = np.exp(-0.5 * ((E - e) * EV_CM / s) ** 2) / (s * math.sqrt(2 * math.pi))
        eps += F_TO_EPS * f * g
    return eps


def overlap(E_d, I_d, E_a, eps_a, npts=4000):
    """J (M⁻¹cm⁻¹nm⁴) of a donor emission I_d(E) (per energy, any scale) and acceptor ε_a(E) (M⁻¹cm⁻¹)."""
    if min(E_d.max(), E_a.max()) <= max(E_d.min(), E_a.min()):
        return 0.0, None
    lam =np.linspace(HC / E_d.max(), HC / E_d.min(), npts)
    Fd = np.interp(HC / lam, E_d, I_d, left=0, right=0) * (HC / lam) ** 2 / HC
    Fd /= _trapz(Fd, lam)
    ea = np.interp(HC / lam, E_a, eps_a, left=0, right=0)
    integrand = Fd * ea * lam ** 4
    J = _trapz(integrand, lam)
    return float(J), (lam, Fd, ea, integrand)


def _trapz(y, x):
    y, x = np.asarray(y, float), np.asarray(x, float)
    return float(((y[1:] + y[:-1]) * np.diff(x)).sum() / 2)


def r0_nm(J, kappa2=2 / 3, phi=1.0, n=1.8):
    """Förster radius / nm."""
    return 0.02108 * (kappa2 * phi * n ** -4 * J) ** (1 / 6) if J > 0 else 0.0


# ------------------------------------------------------------------------------------------------ film model
def mole_fractions(wt, M):
    """wt: {'host', 'sens', 'emit'} weight percent (host = the rest), M: molar masses → mole fractions, M̄."""
    w = dict(wt)
    w["host"] = max(100.0 - w.get("sens", 0.0) - w.get("emit", 0.0), 0.0)
    n = {k: w[k] / M[k] for k in w if w[k] > 0}
    tot = sum(n.values())
    x = {k: n.get(k, 0.0) / tot for k in w}
    Mbar = sum(x[k] * M[k] for k in w)
    return x, Mbar


def lattice_spacing(Mbar, rho):
    """Simple-cubic spacing / Å for a film of density rho (g/cm³)."""
    return (Mbar / (rho * N_A)) ** (1 / 3) * 1e8


def _shell(a, rc):
    n = int(math.ceil(rc / a))
    g = np.arange(-n, n + 1)
    p = np.stack(np.meshgrid(g, g, g, indexing="ij"), -1).reshape(-1, 3) * a
    r = np.linalg.norm(p, axis=1)
    ok = (r > 0) & (r <= rc)
    return p[ok], r[ok]


def _orient(rng, n, theta=None):
    """n unit vectors: isotropic (theta None or 2/3) or with horizontal dipole ratio Θ (film normal z): a mixture of
    isotropic and in-plane (Θ > 2/3) or isotropic and vertical (Θ < 2/3) dipoles with the given ⟨sin²θ⟩."""
    v = rng.normal(size=(n, 3))
    v /= np.linalg.norm(v, axis=1)[:, None]
    if theta is None or abs(theta - 2 / 3) < 1e-9:
        return v
    if not 0 <= theta <= 1:
        raise ValueError("Θ must lie between 0 and 1")
    u = rng.random(n)
    if theta > 2 / 3:
        sel = u < 1 - 3 * (1 - theta)                   # in-plane fraction
        v[sel, 2] = 0.0
    else:
        sel = u < 1 - 1.5 * theta                       # vertical fraction
        v[sel] = [0.0, 0.0, 1.0]
    v /= np.linalg.norm(v, axis=1)[:, None]
    return v


def sample_transfer(x_A, a, A6, k_rD, rc, nconf=4000, kappa2="static", theta_d=None, theta_a=None, kD0=0.0, beta=1.0,
                    dexter_singlet=False, seed=1):
    """Per sensitizer: total FRET rate k_F, Dexter rates k_DT (triplet) and k_DS (singlet), number of emitters within
    R0 (κ² = 2/3). A6: 8.79e-5 n⁻⁴ J (Å⁶). kappa2: a number or 'static' (sampled orientations)."""
    rng = np.random.default_rng(seed)
    pos, r = _shell(a, rc)
    ns = len(r)
    n_a = x_A / a ** 3                                     # emitters per Å³
    kF, kDT, kDS, nin, k2all = (np.zeros(nconf) for _ in range(5))
    r0ref6 = A6 * (2 / 3)
    rh = pos / r[:, None]
    for c in range(nconf):
        m = rng.binomial(ns, x_A) if x_A > 0 else 0
        if m == 0:
            continue
        idx = rng.choice(ns, m, replace=False)
        rr = r[idx]
        if kappa2 == "static":
            d = _orient(rng, 1, theta_d)[0]
            q = _orient(rng, m, theta_a)
            rhat = rh[idx]
            k2 = (q @ d - 3 * (rhat @ d) * (q * rhat).sum(1)) ** 2
        else:
            k2 = np.full(m, float(kappa2))
        k2all[c] = k2.mean()
        kF[c] = k_rD * (k2 * A6 / rr ** 6).sum()
        nin[c] = int((rr ** 6 < r0ref6).sum())
        if kD0 > 0:
            dex = kD0 * np.exp(-beta * (rr - a))
            kDT[c] = dex.sum()
            if dexter_singlet:
                kDS[c] = kDT[c]
    k2m = float(np.mean(k2all[k2all > 0])) if (k2all > 0).any() else (2 / 3 if kappa2 == "static" else float(kappa2))
    tail = k_rD * 4 * math.pi * n_a * k2m * A6 / (3 * rc ** 3)
    return {"k_F": kF + tail, "k_DexT": kDT, "k_DexS": kDS, "n_within_R0": nin, "tail_k_F": tail,
            "kappa2_mean": k2m, "n_sites_shell": ns}


def rate_matrices(d, e, kF, kDT, kDS):
    """Rate matrices M (n, 4, 4), dP/dt = M P, P = (S_D, T_D, S_A, T_A)."""
    n = len(kF)
    M = np.zeros((n, 4, 4))
    outSD = d["k_r"] + d.get("k_nr", 0.0) + d.get("k_isc", 0.0) + kF + kDS
    outTD = d.get("k_risc", 0.0) + d.get("k_nrT", 0.0) + kDT
    M[:, 0, 0] = -outSD
    M[:, 1, 0] = d.get("k_isc", 0.0)
    M[:, 2, 0] = kF + kDS
    M[:, 1, 1] = -outTD
    M[:, 0, 1] = d.get("k_risc", 0.0)
    M[:, 3, 1] = kDT
    M[:, 2, 2] = -(e["k_r"] + e.get("k_nr", 0.0) + e.get("k_isc", 0.0))
    M[:, 3, 2] = e.get("k_isc", 0.0)
    M[:, 3, 3] = -(e.get("k_risc", 0.0) + e.get("k_nrT", 0.0))
    M[:, 2, 3] = e.get("k_risc", 0.0)
    idx = np.arange(4)
    M[:, idx, idx] = np.minimum(M[:, idx, idx], -1e-12)   # a state without decay: lifetime 10¹² s, not singular
    return M


def kinetics(d, e, kF, kDT, kDS, p0, transient=True):
    """Yields (ensemble averages over the sampled sensitizers) and the emission transient components."""
    kF, kDT, kDS = (np.asarray(v, float) for v in (kF, kDT, kDS))
    M = rate_matrices(d, e, kF, kDT, kDS)
    p0 = np.asarray(p0, float)
    integ = -np.linalg.solve(M, np.broadcast_to(p0, (len(kF), 4))[..., None])[..., 0]   # ∫P dt, (n, 4)
    SD, TD, SA, TA = integ.T
    out = {
        "Phi_D": float(np.mean(d["k_r"] * SD)),
        "Phi_A": float(np.mean(e["k_r"] * SA)),
        "eta_FRET": float(np.mean(kF * SD)),
        "eta_DexS": float(np.mean(kDS * SD)),
        "eta_DexT": float(np.mean(kDT * TD)),
        "loss_nr_D": float(np.mean(d.get("k_nr", 0.0) * SD + d.get("k_nrT", 0.0) * TD)),
        "loss_nr_A": float(np.mean(e.get("k_nr", 0.0) * SA + e.get("k_nrT", 0.0) * TA)),
        "per_site_Phi_A": e["k_r"] * SA, "per_site_Phi_D": d["k_r"] * SD,
    }
    out["PLQY"] = out["Phi_D"] + out["Phi_A"]
    out["emitter_share"] = out["Phi_A"] / out["PLQY"] if out["PLQY"] > 0 else float("nan")
    if transient:
        comps = []
        w, V = np.linalg.eig(M)
        for k in range(len(kF)):
            wk, Vk = w[k], V[k]
            if np.abs(wk.imag).max() > 1e-9 * np.abs(wk.real).max() or np.linalg.cond(Vk) > 1e10:
                pert = np.diag([1 + 1e-7, 1 - 1e-7, 1 + 2e-7, 1 - 2e-7])
                wk, Vk = np.linalg.eig(M[k] @ pert)
            wk, Vk = wk.real, Vk.real
            c = np.linalg.solve(Vk, p0)
            amp = (d["k_r"] * Vk[0] + e["k_r"] * Vk[2]) * c
            comps.append([(-wk[j], amp[j]) for j in range(4) if -wk[j] > 0])
        from .tvcf import fit_transient
        # prompt window: down to 1/1000 of I(0), but not into the delayed part (TADF with a strong delayed tail)
        r = np.array([x[0] for c in comps for x in c])
        A = np.array([x[1] for c in comps for x in c])
        dr = 1e3
        if r.size and r.max() > 100 * r.min():
            slow = r < np.sqrt(r.max() * r.min())
            i0, islow = A.sum(), A[slow].sum()
            if islow > 0:
                dr = float(np.clip(0.1 * i0 / islow, 10.0, 1e3))
        try:
            out["transient"] = fit_transient(comps, dynamic_range=dr)
        except Exception as exc:                            # pragma: no cover - reported, not fatal
            out["transient"] = {"error": str(exc)}
        out["_components"] = comps
    return out


def parse_rates(text, json_path=None, which="sens"):
    """'k_r=1e6,k_isc=1e7,k_risc=1e5,k_nr=0,k_nrT=1e3' and/or a tadf JSON (first result: k_r_S1, k_IC_S1, k_ISC,
    k_RISC, k_p_T1 + k_nr_T1)."""
    r = {"k_r": 0.0, "k_nr": 0.0, "k_isc": 0.0, "k_risc": 0.0, "k_nrT": 0.0}
    if json_path:
        import json
        js = json.load(open(json_path, encoding="utf-8"))
        res = js["results"][0] if "results" in js else js
        r.update(k_r=res.get("k_r_S1", 0.0), k_nr=res.get("k_IC_S1", 0.0), k_isc=res.get("k_ISC", 0.0),
                 k_risc=res.get("k_RISC_obs", res.get("k_RISC", 0.0)),
                 k_nrT=res.get("k_p_T1", 0.0) + res.get("k_nr_T1", 0.0))
    alias = {"kr": "k_r", "k_r": "k_r", "knr": "k_nr", "k_nr": "k_nr", "k_ic": "k_nr", "kic": "k_nr",
             "kisc": "k_isc", "k_isc": "k_isc", "krisc": "k_risc", "k_risc": "k_risc", "knrt": "k_nrT",
             "k_nrt": "k_nrT", "k_t": "k_nrT", "kt": "k_nrT"}
    for kv in (text or "").replace(";", ",").split(","):
        if "=" not in kv:
            continue
        k, v = kv.split("=", 1)
        key = alias.get(k.strip().lower())
        if key is None:
            raise ValueError(f"unknown rate '{k.strip()}' (k_r, k_nr, k_isc, k_risc, k_nrT)")
        r[key] = float(v)
    if r["k_r"] <= 0:
        raise ValueError(f"{which}: k_r must be > 0")
    return r


def figure(rows, path, title=""):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    w = [r["wt_emit"] for r in rows]
    fig, ax = plt.subplots(figsize=(4.6, 3.3))
    for key, lab, c in (("PLQY", "PLQY", "#222222"), ("Phi_A", "emitter", "#3b6fb6"), ("Phi_D", "sensitizer", "#d1495b"),
                        ("eta_FRET", "η FRET", "#2a9d8f"), ("eta_DexT", "Dexter (T)", "#e9a03b")):
        ax.plot(w, [r[key] for r in rows], "o-", ms=3, lw=1.2, color=c, label=lab)
    ax.set_xlabel("emitter / wt%")
    ax.set_ylabel("yield per exciton")
    ax.set_ylim(0, 1.02)
    ax.legend(fontsize=7, frameon=False)
    if title:
        ax.set_title(title, fontsize=9)
    fig.tight_layout()
    fig.savefig(path, dpi=300)
    plt.close(fig)
