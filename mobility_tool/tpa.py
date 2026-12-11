# -*- coding: utf-8 -*-
"""Two-photon absorption (degenerate, one linearly polarized beam) by sum over states, with few-state analysis.

Two-photon transition tensor of the transition 0 → f (atomic units, ω_n: excitation energies, ω_f/2 per photon)
    S_ab = Σ_n [μ^a_0n μ^b_nf + μ^b_0n μ^a_nf] / (ω_n − ω_f/2)          n = 0, 1, …, N  (n = 0 and n = f included)
The n = 0 and n = f terms combine into the dipole difference: [μ^a_0f Δμ^b_f + μ^b_0f Δμ^a_f] / (ω_f/2),
Δμ_f = μ_ff − μ_00 (so the result does not depend on the origin). Rotational average (Monson–McClain, F = G = H = 2):
    δ = (1/15) Σ_ab (S_aa S_bb + 2 S_ab S_ab)                             (a.u.)
    σ = N π³ α a0⁵ ω² δ g(2ω) / c,  N = 4, ω = ω_f/2, g: Lorentzian of half width Γ (a.u.) → GM (10⁻⁵⁰ cm⁴ s)
(Beerepoot, Friese, List, Kongsted, Ruud, Phys. Chem. Chem. Phys. 17, 19306 (2015): conventions and the factor N.)
Two-state model of state f: δ_2SM = (16/15) |μ_0f|² |Δμ_f|² (1 + 2cos²θ) / ω_f², θ the angle between μ_0f and Δμ_f.

Input: transition dipoles between all states (rows "i j μx μy μz [ΔE/eV …]", i ≤ j, 0 = ground state; i = j rows are
the state dipoles), e.g. exported by Multiwfn from a Gaussian TD output (main function 18, transition dipole moments
between all states) or written by any program; energies from the 0 → n rows (fifth numeric column) or from the
Gaussian TD output. Sum-over-states results need enough states (typically 20–50) and are sensitive to the excited
state dipoles; check the convergence with --nstates.
"""
import math

import numpy as np

EH_EV = 27.211386245988
ALPHA = 7.2973525693e-3
A0_CM = 5.29177210903e-9
C_CM = 2.99792458e10
HC = 1239.841984


def read_dipoles(path):
    """{(i, j): μ (3,)} (both orders) and energies {n: E_eV} found in the 0 → n rows (if any)."""
    mu, en = {}, {}
    with open(path, encoding="utf-8", errors="ignore") as fh:
        for line in fh:
            p = line.replace(",", " ").split()
            if len(p) < 5 or not (p[0].lstrip("-").isdigit() and p[1].lstrip("-").isdigit()):
                continue
            try:
                i, j = int(p[0]), int(p[1])
                v = [float(x.replace("D", "E")) for x in p[2:]]
            except ValueError:
                continue
            if len(v) < 3 or i < 0 or j < 0:
                continue
            d = np.array(v[:3])
            mu[(i, j)] = d
            mu[(j, i)] = d
            if i == 0 and j > 0 and len(v) >= 4 and v[3] > 0:
                en[j] = v[3]
    if not mu:
        raise ValueError(f"{path}: no rows 'i j x y z' with transition dipoles")
    return mu, en


def tensors(mu, en_ev, nstates=None, finals=None, damping_ev=0.0):
    """S tensors (3×3, a.u.) of the final states; mu: {(i, j): (3,)}; en_ev: {n: E}. Missing state dipoles μ_nn are
    taken as μ_00 (Δμ = 0) and reported."""
    states = sorted(n for n in en_ev if n > 0)
    if nstates:
        states = states[:nstates]
    finals = finals or states
    w = {n: en_ev[n] / EH_EV for n in states}
    w[0] = 0.0
    mu00 = mu.get((0, 0))
    missing = set()
    out = {}
    for f in finals:
        if f not in w:
            continue
        hw = w[f] / 2
        S = np.zeros((3, 3), complex)
        for n in [0] + states:
            a = mu.get((0, n))
            b = mu.get((n, f))
            if n == 0 or n == f:
                # the two dipole terms together: Δμ_f with the ground-state dipole
                continue
            if a is None or b is None:
                missing.add((0, n) if a is None else (n, f))
                continue
            den = w[n] - hw - 1j * damping_ev / EH_EV
            S += (np.outer(a, b) + np.outer(b, a)) / den
        m0f = mu.get((0, f))
        mff = mu.get((f, f))
        if m0f is not None:
            if mff is None or mu00 is None:
                missing.add(("dipole", f) if mff is None else ("dipole", 0))
                dmu = np.zeros(3)
            else:
                dmu = mff - mu00
            S += (np.outer(m0f, dmu) + np.outer(dmu, m0f)) / hw
        out[f] = S
    return out, sorted(missing, key=str)


def delta(S):
    """Rotationally averaged two-photon strength (a.u.), linearly polarized single beam."""
    S = np.asarray(S)
    tr = np.trace(S)
    return float(((tr * np.conj(tr)).real + 2 * (S * np.conj(S)).sum().real) / 15)


def two_state(m0f, dmu, w_f_au):
    m0f, dmu = np.asarray(m0f, float), np.asarray(dmu, float)
    a, b = np.linalg.norm(m0f), np.linalg.norm(dmu)
    if a == 0 or b == 0:
        return 0.0
    c = float(m0f @ dmu) / (a * b)
    return 16 / 15 * a * a * b * b * (1 + 2 * c * c) / w_f_au ** 2


def sigma_gm(delta_au, w_f_ev, gamma_ev=0.1, photon_ev=None, N=4):
    """σ (GM) of a transition at photon energy ω (default ω_f/2: peak), Lorentzian half width Γ (eV)."""
    w = (photon_ev if photon_ev is not None else w_f_ev / 2) / EH_EV
    g0 = gamma_ev / EH_EV
    x = 2 * w - w_f_ev / EH_EV
    g = g0 / math.pi / (x * x + g0 * g0)
    return N * math.pi ** 3 * ALPHA * A0_CM ** 5 * w ** 2 * delta_au * g / C_CM / 1e-50


def spectrum(deltas, en_ev, photon_ev, gamma_ev=0.1):
    """σ(ω) in GM on photon energies (sum over the final states)."""
    out = np.zeros(len(photon_ev))
    for f, d in deltas.items():
        out += np.array([sigma_gm(d, en_ev[f], gamma_ev, p) for p in photon_ev])
    return out


def figure(photon_ev, sig, rows, path, title=""):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    fig, ax = plt.subplots(figsize=(4.8, 3.3))
    ax.plot(HC / photon_ev, sig, color="#3b6fb6", lw=1.3)
    for r in rows:
        ax.vlines(HC / (r["E_eV"] / 2), 0, r["sigma_GM"], color="#d1495b", lw=0.8)
    ax.set_xlabel("laser wavelength / nm")
    ax.set_ylabel("σ₂ / GM")
    if title:
        ax.set_title(title, fontsize=9)
    fig.tight_layout()
    fig.savefig(path, dpi=300)
    plt.close(fig)
