# -*- coding: utf-8 -*-
"""Resonance Raman spectra and excitation profiles (time-dependent, Heller / Myers), independent-mode displaced
harmonic oscillators (IMDHO) at T = 0.

With Huang–Rhys factors S_k = Δ_k²/2 of the ground-state modes ω_k (from the S0 and S1 freq fchk files, or a mode
table of reorg-decomp / FCHT) and the 0–0 energy E00 (all energies in eV, t in ħ/eV):
    G(t)          = exp[−Σ_k S_k (1 − e^{−iω_k t})]                             ⟨0|0(t)⟩ without zero-point phases
    ⟨1_k|0(t)⟩   = G(t) · (Δ_k/√2)(e^{−iω_k t} − 1)                           fundamental of mode k
    ⟨2_k|0(t)⟩   = G(t) · (Δ_k²/(2√2))(e^{−iω_k t} − 1)²                      first overtone
    α_f(E_L)      = ∫₀^∞ ⟨f|0(t)⟩ e^{i(E_L − E00)t − Γt} dt                    (= Σ_v ⟨f|v⟩⟨v|0⟩ / (E00 + ε_v − E_L − iΓ))
    σ_A(E)       ∝ E · Re ∫₀^∞ G(t) e^{i(E − E00)t − Γt} dt                     absorption with the same Γ
    I_f(E_L)     ∝ E_L (E_L − ε_f)³ |α_f(E_L)|²
Γ: homogeneous half width (Lorentzian, cm⁻¹); inhomogeneous broadening: E00 averaged over a Gaussian of standard
deviation σ_inh (in |α|², not in α). Relative intensities only; the Franck–Condon (A-term) mechanism of the
resonant state, without Duschinsky mixing, frequency changes or Herzberg–Teller terms.
"""
import math

import numpy as np

CM_EV = 1 / 8065.543937
HC = 1239.841984


def modes_from_pair(pair):
    """(ω_k / eV, S_k) of the final state of a tvcf.Pair built as Pair.from_fchk(S1, S0): ground-state modes."""
    return np.asarray(pair.w_f, float), np.asarray(pair.huang_rhys_f(), float)


def read_modes(path):
    """Mode table: columns freq (cm⁻¹) and S (header with 'freq'/'S'/'HR' or the first two numeric columns)."""
    from .fret import read_columns
    x, y = read_columns(path)
    return np.asarray(x, float) * CM_EV, np.asarray(y, float)


class Model:
    def __init__(self, w_ev, S, e00, gamma_cm=300.0, sigma_inh_cm=0.0, dt=None, nt=None):
        w, S = np.asarray(w_ev, float), np.asarray(S, float)
        keep = (w > 0) & (S > 0)
        self.w, self.S = w[keep], S[keep]
        self.e00 = float(e00)
        self.gamma = gamma_cm * CM_EV
        self.sig = sigma_inh_cm * CM_EV
        wmax = self.w.max() if self.w.size else 0.2
        lam = float((self.S * self.w).sum())
        self.lam = lam
        # time step resolves E_L − E00 up to 6λ + 4 ω_max + 1 eV; window 12/Γ (Lorentz tail e⁻¹²)
        erange = 6 * lam + 4 * wmax + 1.0 + 5 * self.sig
        self.dt = dt or min(0.25, math.pi / erange)
        tmax = 12.0 / self.gamma
        n = nt or int(math.ceil(tmax / self.dt))
        self.t = (np.arange(n) + 0.5) * self.dt
        ph = np.exp(-1j * np.outer(self.t, self.w))                  # (nt, nmodes)
        self.ph = ph
        self.G = np.exp(-((1 - ph) * self.S).sum(1)) * np.exp(-self.gamma * self.t)
        if self.sig > 0:
            x, wts = np.polynomial.hermite_e.hermegauss(21)
            self.shifts, self.wts = x * self.sig, wts / wts.sum()
        else:
            self.shifts, self.wts = np.zeros(1), np.ones(1)

    def _ft(self, F, E):
        """∫ F(t) e^{i(E − E00)t} dt for every E (rows) and column of F."""
        ph = np.exp(1j * np.outer(np.asarray(E, float) - self.e00, self.t))
        return (ph @ F) * self.dt

    def absorption(self, E):
        E = np.asarray(E, float)
        out = np.zeros_like(E)
        for d, wt in zip(self.shifts, self.wts):
            out += wt * self._ft(self.G[:, None], E - d)[:, 0].real
        return E * out

    def amplitudes(self, EL, overtones=True):
        """α of the fundamentals (n_modes) and, with overtones, of the first overtones, at the excitation energies EL;
        returns |α|² averaged over the inhomogeneous distribution: (nE, n_modes[, 2])."""
        D = np.sqrt(2 * self.S)
        f1 = self.G[:, None] * (D / math.sqrt(2)) * (self.ph - 1)
        cols = [f1]
        if overtones:
            cols.append(self.G[:, None] * (D ** 2 / (2 * math.sqrt(2))) * (self.ph - 1) ** 2)
        F = np.concatenate(cols, 1)
        a2 = 0.0
        for d, wt in zip(self.shifts, self.wts):
            a2 = a2 + wt * np.abs(self._ft(F, np.asarray(EL, float) - d)) ** 2
        n = len(self.w)
        return a2[:, :n], (a2[:, n:] if overtones else None)

    def intensities(self, EL, overtones=True):
        """Raman intensities ∝ E_L E_S³ |α|² of the fundamentals (and overtones) at each E_L."""
        EL = np.atleast_1d(np.asarray(EL, float))
        a1, a2 = self.amplitudes(EL, overtones)
        I1 = EL[:, None] * np.clip(EL[:, None] - self.w[None, :], 0, None) ** 3 * a1
        I2 = None if a2 is None else EL[:, None] * np.clip(EL[:, None] - 2 * self.w[None, :], 0, None) ** 3 * a2
        return I1, I2

    def short_time(self):
        """Relative intensities in the short-time (pre-resonance) limit, ∝ ω_k² Δ_k² = 2 ω_k² S_k."""
        v = 2 * self.w ** 2 * self.S
        return v / max(v.max(), 1e-300)


def stick_spectrum(w, I1, I2=None, fwhm_cm=10.0, shift_max_cm=None):
    """Raman spectrum (Lorentzian lines, FWHM in cm⁻¹) over the Raman shift; intensities normalized to the strongest."""
    wc = np.asarray(w) / CM_EV
    lines = [(wc, I1)] + ([(2 * wc, I2)] if I2 is not None else [])
    top = max(float(np.max(I1)), float(np.max(I2)) if I2 is not None else 0.0, 1e-300)
    xmax = shift_max_cm or float(min(4000.0, wc.max() * 2.2 + 200))
    x = np.linspace(0, xmax, 4000)
    y = np.zeros_like(x)
    g = fwhm_cm / 2
    for pos, inten in lines:
        for p, a in zip(pos, inten):
            if p <= xmax:
                y += (a / top) * g ** 2 / ((x - p) ** 2 + g ** 2)
    return x, y


def figure(E, A, profiles, spectra, path, title=""):
    """E, A: absorption; profiles: {label: (EL, I)}; spectra: {label: (x, y)}."""
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    fig, axs = plt.subplots(2, 1, figsize=(5.0, 5.6))
    ax = axs[0]
    ax.plot(HC / E, A / max(A.max(), 1e-300), color="0.3", lw=1.4, label="absorption")
    for (lab, (EL, I)), c in zip(profiles.items(), ("#3b6fb6", "#d1495b", "#2a9d8f", "#e9a03b", "#6a4c93", "#888888")):
        ax.plot(HC / EL, I, lw=1.0, color=c, label=lab)
    ax.set_xlabel("excitation wavelength / nm")
    ax.set_ylabel("absorption / excitation profile (norm.)")
    ax.legend(fontsize=6, frameon=False)
    for (lab, (x, y)), c in zip(spectra.items(), ("#3b6fb6", "#d1495b", "#2a9d8f", "#e9a03b")):
        axs[1].plot(x, y, lw=1.0, color=c, label=lab)
    axs[1].set_xlabel("Raman shift / cm⁻¹")
    axs[1].set_ylabel("intensity (norm.)")
    axs[1].legend(fontsize=7, frameon=False)
    if title:
        axs[0].set_title(title, fontsize=9)
    fig.tight_layout()
    fig.savefig(path, dpi=300)
    plt.close(fig)
