# -*- coding: utf-8 -*-
"""Thermal vibration correlation function (TVCF) rates for excited-state decay: radiative rate and emission spectrum
(Franck–Condon and Herzberg–Teller), internal conversion (promoting modes, non-adiabatic coupling), intersystem
crossing and reverse intersystem crossing (spin–orbit coupling, FC and HT), and the S1/T1 kinetics of TADF emitters.

Harmonic potentials with frequency changes and Duschinsky rotation, Q_f = J Q_i + D (i: initial, f: final state),
following Q. Peng, Y. Yi, Z. Shuai, J. Shao, J. Chem. Phys. 126, 114302 (2007); Y. Niu, Q. Peng, C. Deng, X. Gao,
Z. Shuai, J. Phys. Chem. A 114, 7817 (2010); Q. Peng, Y. Niu, Q. Shi, X. Gao, Z. Shuai, J. Chem. Theory Comput. 9,
1132 (2013).

Every rate is a golden-rule expression  k = (1/ħ) ∫ dt e^{iΔE t/ħ} C(t),

    C(t) = Z_i⁻¹ Tr[ e^{−iτ_i h_i} Ô₁ e^{−iτ_f h_f} Ô₂ ],    τ_f = t,  τ_i = −iħβ − t,

with ΔE = E_i − E_f the adiabatic energy gap and Ô = 1 (FC), a coordinate (HT) or a momentum (promoting mode). In
the coordinate representation the trace is a Gaussian integral over two copies of the nuclear coordinates (x, y);
with u = (x + y)/√2 and v = (x − y)/√2 it factorizes into two N × N problems,

    A_u = −i[(B_i − A_i) + Jᵀ(B_f − A_f)J],   A_v = −i[(B_i + A_i) + Jᵀ(B_f + A_f)J],
    a = ω / sin(ωτ),  b = ω / tan(ωτ)   (Mehler kernels),

so that ρ(t) = C_FC(t) = √W · exp[c + ½ b_uᵀ A_u⁻¹ b_u] and the HT / promoting-mode correlations follow from the first
and second moments of that Gaussian. The branch of √W is followed continuously in t from ρ(0) = 1. A Gaussian damping
exp[−(t/τ_d)²] (τ_d = 500 fs, an energy broadening of ≈ 2 meV) makes the integrals converge.

Units inside: ħ = 1, energies in eV, time in ħ/eV (0.658 fs), mass-weighted coordinates q with h = ½(p² + ω²q²).
Checked in tests/test_v52.py against exact sums over vibrational states (one and two modes, frequency change,
Duschinsky rotation, HT and promoting modes), against tunneling.FGRRate for displaced oscillators, and against
detailed balance between forward and reverse rates."""
import csv
import math

import numpy as np

from .mobility import HBAR_EVS, KB_EV

EV_AU = 27.211386245988             # eV per hartree
AMU_ME = 1822.888486209
HBAR_FS = 0.6582119569              # fs per (ħ/eV)
CM_EV = 1 / 8065.543937
DEBYE_AU = 0.393430307              # e·a0 per debye
# Einstein A coefficient: k_r = K_RAD · n² · (E/eV)³ · |μ/(e a0)|²   (s⁻¹)
_E, _A0, _EPS0, _HBAR_JS, _C = 1.602176634e-19, 5.29177210903e-11, 8.8541878128e-12, 1.054571817e-34, 2.99792458e8
K_RAD = _E ** 3 * (_E * _A0) ** 2 / (3 * math.pi * _EPS0 * _HBAR_JS ** 4 * _C ** 3)
Q_AU_TO_EV = 1 / math.sqrt(EV_AU)   # q (ħ = 1, eV units) per mass-weighted a.u. coordinate (√m_e · a0)
DT_CAP, PTS_PER_PERIOD = 0.6, 10   # time-step limits (ħ/eV; points per period of the highest mode)


# ----------------------------------------------------------------------------------------------
# harmonic pair of electronic states
# ----------------------------------------------------------------------------------------------
class Pair:
    """Two harmonic electronic states: frequencies ħω_i, ħω_f (eV), Duschinsky matrix J and shift D (Q_f = J Q_i + D,
    D in q units). Built from two Gaussian fchk files, from a displaced-oscillator mode table or directly."""

    def __init__(self, w_i, w_f, J=None, D=None, label_i="i", label_f="f", warnings=()):
        self.w_i = np.asarray(w_i, float)
        self.w_f = np.asarray(w_f, float)
        n = len(self.w_i)
        if len(self.w_f) != n:
            raise ValueError("the two states need the same number of modes")
        self.J = np.eye(n) if J is None else np.asarray(J, float)
        self.D = np.zeros(n) if D is None else np.asarray(D, float)
        if np.any(self.w_i <= 0) or np.any(self.w_f <= 0):
            raise ValueError("all frequencies must be positive (imaginary or zero modes: use floor_cm)")
        self.label_i, self.label_f = label_i, label_f
        self.warnings = list(warnings)
        off = self.J - np.diag(np.diag(self.J))
        self.diagonal = bool(np.abs(off).max() < 1e-12) if n else True
        self.detJ = abs(float(np.linalg.det(self.J))) if n else 1.0

    @property
    def n(self):
        return len(self.w_i)

    def huang_rhys_f(self):
        """Huang–Rhys factors of the final-state modes, S = ω_f D² / 2."""
        return 0.5 * self.w_f * self.D ** 2

    def lambda_f(self):
        """Reorganization energy on the final surface (eV)."""
        return float(0.5 * (self.w_f ** 2 * self.D ** 2).sum())

    def lambda_i(self):
        """Reorganization energy on the initial surface (eV): displacement of the final minimum in Q_i."""
        di = np.linalg.solve(self.J, -self.D)
        return float(0.5 * (self.w_i ** 2 * di ** 2).sum())

    def swapped(self):
        """The same two states with initial and final exchanged (Q_i = J⁻¹(Q_f − D))."""
        Jinv = np.linalg.inv(self.J)
        return Pair(self.w_f, self.w_i, Jinv, -Jinv @ self.D, self.label_f, self.label_i, self.warnings)

    @classmethod
    def displaced(cls, freq_cm, S, label_i="i", label_f="f"):
        """Same frequencies in both states, no rotation, Huang–Rhys factors S."""
        w = np.asarray(freq_cm, float) * CM_EV
        S = np.asarray(S, float)
        return cls(w, w, None, np.sqrt(2 * S / w), label_i, label_f)

    @classmethod
    def from_fchk(cls, initial, final, floor_cm=0.0, label_i=None, label_f=None, atoms=None, freeze_below=0.0,
                  curvilinear=False, env=None, duschinsky="full"):
        """Normal modes of both states from their freq fchk files (same atoms, same order). The final geometry and
        its modes are rotated onto the initial one (mass-weighted Kabsch). Imaginary modes are taken as real with
        a warning; modes below floor_cm are raised to floor_cm.

        atoms: indices of the QM molecule in a cluster (ONIOM) calculation. Its block of the Hessian is the
        Hessian with the environment held fixed: no rotation/translation is projected out (the cage turns them
        into librations), the geometries are not superimposed (common fixed frame).
        freeze_below: displacements of modes below this frequency (cm⁻¹) are set to zero (motion hindered in the
        solid).
        curvilinear: the displacement between the minima is taken in internal coordinates (bonds, angles,
        dihedrals) and mapped back with the Wilson B matrix of the final state, Δx = B⁺Δs. A large torsion of a
        phenyl or mesityl group then stays a torsion instead of appearing as spurious stretches and bends
        (rectilinear artefact), which otherwise inflates λ and k_IC.
        env: an envcage.EnvCage — restraint of the environment along the low S0 modes, centred at the S0 minimum
        (stiffer caged modes, smaller displacements between the states).
        duschinsky: "full" (default) keeps the rectilinear Duschinsky rotation J = L_fᵀL_i. "none" pairs every
        initial mode with the final mode it overlaps most (maximum Σ J_kl² assignment) and sets J to the identity,
        keeping the frequency change and the displacement of every mode. For molecules with soft torsions of
        peripheral aryl groups the rectilinear rotation mixes the lowest modes strongly and broadens the bands
        artificially (PTZBN2/3: FWHM 3–4 × the measured one); with "none" and curvilinear displacements the
        widths of PTZBN1–3 agree with experiment."""
        from pathlib import Path
        from .decomposition import kabsch_align, normal_modes
        from .gaussian_io import BOHR2ANG, read_fchk_hessian
        si, sf = read_fchk_hessian(initial), read_fchk_hessian(final)
        if si["symbols"] != sf["symbols"]:
            raise ValueError("the two fchk files have different atoms or atom order")
        if atoms is not None:
            idx = np.asarray(atoms, int)
            cart = (3 * idx[:, None] + np.arange(3)).ravel()
            for st in (si, sf):
                st["symbols"] = [st["symbols"][k] for k in idx]
                st["coords"] = np.asarray(st["coords"])[idx]
                st["masses"] = np.asarray(st["masses"])[idx]
                st["hessian"] = st["hessian"][np.ix_(cart, cart)]
        mass = si["masses"]
        nat = len(mass)
        if atoms is not None:
            li, w2i = _embedded_modes(si["hessian"], mass)
            lf, w2f = _embedded_modes(sf["hessian"], sf["masses"])
            xf = np.asarray(sf["coords"], float)
        else:
            _, li, w2i, q = normal_modes(si["hessian"], mass, si["coords"])
            _, lf, w2f, _ = normal_modes(sf["hessian"], sf["masses"], sf["coords"])
            xf, rot = kabsch_align(si["coords"], sf["coords"], mass, return_rotation=True)
            lf = (lf.T.reshape(-1, nat, 3) @ rot).reshape(lf.shape[1], -1).T
            lf = lf - q @ (q.T @ lf)
            lf /= np.linalg.norm(lf, axis=0)
        dy_env = None
        if env is not None:
            if atoms is not None or curvilinear:
                raise ValueError("--env-cage / --env-modes cannot be combined with --qm-atoms or --curvilinear")
            li, w2i, lf, w2f, dy_env = env.apply(np.asarray(si["coords"], float), xf, mass, li, w2i, lf, w2f, q)
        J = lf.T @ li
        sm = np.repeat(np.sqrt(mass * AMU_ME), 3)
        dx = ((si["coords"] - xf) / BOHR2ANG).ravel()
        if curvilinear:
            from .decomposition import _q_values, _wrap, build_internal_coords, wilson_b
            ic = build_internal_coords(sf["symbols"], xf)
            xfb, xib = xf / BOHR2ANG, np.asarray(si["coords"]) / BOHR2ANG
            B = wilson_b(xfb, ic)
            ds = _wrap(_q_values(xib, ic) - _q_values(xfb, ic), len(ic["bond"]))
            dx = B.T @ np.linalg.lstsq(B @ B.T, ds, rcond=1e-10)[0]
        D = lf.T @ (sm * dx if dy_env is None else dy_env) * Q_AU_TO_EV
        warn = [] if env is None else [f"environment: {len(env.kappa)} S0 mode(s) caged"]
        out = []
        for w2, lab in ((w2i, "initial"), (w2f, "final")):
            w = np.sqrt(np.abs(w2)) * EV_AU
            if (w2 < 0).any():
                warn.append(f"{int((w2 < 0).sum())} imaginary mode(s) of the {lab} state taken as real")
            low = w < floor_cm * CM_EV
            if floor_cm > 0 and low.any():
                warn.append(f"{int(low.sum())} mode(s) of the {lab} state below {floor_cm:g} cm⁻¹ raised to it")
                w = np.where(low, floor_cm * CM_EV, w)
            if (w <= 0).any():
                raise ValueError(f"zero frequency in the {lab} state: use floor_cm")
            out.append(w)
        if freeze_below:
            fz = out[1] < freeze_below * CM_EV
            if fz.any():
                warn.append(f"displacements of {int(fz.sum())} final-state mode(s) below {freeze_below:g} cm⁻¹ set to "
                            "zero (frozen)")
                D = np.where(fz, 0.0, D)
        if duschinsky not in ("full", "none"):
            raise ValueError("duschinsky: 'full' or 'none'")
        if duschinsky == "none":
            from scipy.optimize import linear_sum_assignment
            rows, cols = linear_sum_assignment(-(J ** 2))          # final mode r ↔ initial mode c
            perm = np.empty(len(rows), int)
            perm[rows] = cols
            purity = float(np.mean(J[rows, cols] ** 2))
            out[0] = out[0][perm]
            li = li[:, perm]
            J = np.eye(len(perm))
            warn.append(f"Duschinsky rotation removed: modes paired by maximum overlap (mean J_kk² = {purity:.2f})")
        p = cls(out[0], out[1], J, D, label_i or Path(initial).stem, label_f or Path(final).stem, warn)
        p.symbols, p.coords_i, p.modes_i, p.masses = si["symbols"], si["coords"], li, mass
        p.embedded = atoms is not None
        e_i, e_f = si.get("energy"), sf.get("energy")
        p.dE_fchk = (e_i - e_f) * EV_AU if e_i is not None and e_f is not None else None
        return p

    def project_cartesian(self, vec_au, mass_weighted=False):
        """Per-mode components (q units) of a Cartesian derivative vector given in a.u. per bohr (e.g. a
        non-adiabatic coupling ⟨Φ_f|∂Φ_i/∂R⟩ or a gradient), on the initial-state normal modes (from_fchk only).
        ∂/∂q_k = Σ_a L_ak / √m_a ∂/∂x_a."""
        if not hasattr(self, "modes_i"):
            raise ValueError("Cartesian vectors need a pair built from fchk files")
        v = np.asarray(vec_au, float).reshape(-1)
        if v.size != 3 * len(self.masses):
            raise ValueError(f"vector has {v.size // 3} atoms, molecule has {len(self.masses)}")
        sm = np.repeat(np.sqrt(self.masses * AMU_ME), 3)
        n_au = self.modes_i.T @ (v if mass_weighted else v / sm)
        return n_au / Q_AU_TO_EV


def _embedded_modes(hessian, masses_amu):
    """All 3N modes of a molecule held in a fixed environment: eigenvectors of the mass-weighted Hessian block."""
    sm = np.repeat(np.sqrt(np.asarray(masses_amu, float) * AMU_ME), 3)
    w2, vec = np.linalg.eigh(hessian / np.outer(sm, sm))
    return vec, w2


# ----------------------------------------------------------------------------------------------
# correlation functions
# ----------------------------------------------------------------------------------------------
def _f_kernel(w, t):
    """Mehler kernel coefficients of the final state at real time t: b − a = −ω tan(ωt/2), b + a = ω cot(ωt/2),
    and log of ω/(2πi sin ωt)."""
    x = np.outer(t, w)
    tm = -w * np.tan(x / 2)
    tp = w / np.tan(x / 2)
    logpre = np.log(w / (2j * np.pi * np.sin(x)))
    return tm, tp, logpre


def _i_kernel(w, t, beta):
    """Initial-state coefficients at τ_i = −iβ − t, written with z = e^{−βω} e^{iωt} so that T → 0 is stable:
    b = iω(1+z²)/(1−z²), a = 2iωz/(1−z²); log of ω/(2πi sin ωτ_i)/Z_i²."""
    eb = np.exp(-beta * w) if np.isfinite(beta) else np.zeros_like(w)
    ph = np.exp(1j * np.outer(t, w))
    z = eb * ph
    den = 1 - z ** 2
    b = 1j * w * (1 + z ** 2) / den
    a = 2j * w * z / den
    logpre = np.log(w * ph * (1 - eb) ** 2 / (np.pi * den))
    return b - a, b + a, a, b, logpre


def _sym_factor(A):
    """Bunch–Kaufman factorizations (LAPACK zsytrf) of a batch of complex symmetric matrices and their log det
    (det A = det D: block-diagonal D with 1×1 and 2×2 blocks)."""
    from scipy.linalg import lapack
    facs, logdet = [], np.empty(len(A), complex)
    for k in range(len(A)):
        lu, ipiv, info = lapack.zsytrf(A[k])
        if info < 0:
            raise RuntimeError(f"zsytrf failed (info {info})")
        d = np.diagonal(lu)
        neg = ipiv < 0
        if neg.any():
            # negative pivots come in adjacent pairs, one per 2×2 block: blocks start at even offsets of each run
            pos = np.arange(len(d))
            start_run = neg & ~np.concatenate(([False], neg[:-1]))
            run0 = np.maximum.accumulate(np.where(start_run, pos, 0))
            i = pos[neg & ((pos - run0) % 2 == 0)]
            mask = ~neg
            ld = np.log(d[mask]).sum() + np.log(d[i] * d[i + 1] - lu[i, i + 1] ** 2).sum()
        else:
            ld = np.log(d).sum()
        facs.append((lu, ipiv))
        logdet[k] = ld
    return facs, logdet


def _sym_solve(facs, B):
    from scipy.linalg import lapack
    out = np.empty(B.shape, complex)
    for k, (lu, ipiv) in enumerate(facs):
        out[k], info = lapack.zsytrs(lu, ipiv, B[k])
    return out


class Correlator:
    """Correlation functions of a Pair at temperature T (K) on a time grid t_k = (k + ½) dt, k ≥ 0 (ħ/eV).
    Operators (dict name → spec):
        "fc"                                   ρ(t)
        ("coord", g0, G)   G: (N,) or (N, m)   ⟨(g0 + Gᵀq)(g0 + Gᵀq)⟩  (Herzberg–Teller; g0 scalar or (m,))
        ("nac", Nvec)      Nvec: (N,)          Σ_kl N_k N_l ⟨P_l … P_k⟩  (promoting modes, initial-state coordinates)
    run() returns {name: C(t)}; the FC factor ρ(t) is included in every C."""

    def __init__(self, pair, T=300.0, damping_fs=500.0, dt_fs=None, tmax_fs=None, batch=None, emax=4.0, tol=1e-13):
        """emax: largest |ΔE| (eV) the rates and spectra will be evaluated at; it sets the time step together with the
        highest frequency. tol: the integration stops once every |C(t)| has stayed below tol × its maximum for a
        whole batch (the correlation of a large molecule decays long before the damping does)."""
        self.pair = pair
        self.T = float(T)
        self.beta = 1 / (KB_EV * T) if T > 0 else np.inf
        self.tau = damping_fs / HBAR_FS
        wmax = max(pair.w_i.max(), pair.w_f.max()) if pair.n else 0.1
        self.tol = tol
        self.batch = batch or (4096 if pair.diagonal else max(16, min(1024, int(1.2e8 / max(pair.n, 1) ** 2 / 16))))
        if dt_fs:
            dt = dt_fs / HBAR_FS
        else:
            # short-time expansion log ρ ≈ −iω_c t − σ²t²/2: the spectrum of ρ lies within ω_c ± σ, so the grid has to
            # resolve |ω_c| + 10σ + |ΔE| (aliasing below e⁻⁵⁰)
            h = 0.004
            lw, ex, _ = self._chunk(np.array([h, 2 * h]), {"fc": "fc"})
            ph = np.unwrap(np.angle(np.exp(1j * lw.imag)))
            ph -= 2 * np.pi * np.round(ph[0] / (2 * np.pi))
            L = 0.5 * (lw.real + 1j * ph) + ex
            a1 = (4 * L[0] - L[1]) / (2 * h)
            b2 = (L[1] - 2 * L[0]) / (2 * h * h)
            wc, sig = abs(a1), math.sqrt(2 * abs(b2))
            dt = min(DT_CAP, 2 * np.pi / wmax / PTS_PER_PERIOD, np.pi / (wc + 10 * sig + abs(emax) + 0.5))
        tmax = (tmax_fs / HBAR_FS) if tmax_fs else 6.0 * self.tau
        self.dt = dt
        self.t = (np.arange(int(np.ceil(tmax / dt))) + 0.5) * dt
        self.damp = np.exp(-(self.t / self.tau) ** 2)

    def run(self, ops=None):
        ops = {"fc": "fc"} if ops is None else dict(ops)
        ops.setdefault("fc", "fc")
        logw, expo, moments = [], [], {k: [] for k in ops if ops[k] != "fc"}
        peak = {k: 0.0 for k in ops}
        quiet = 0
        for a in range(0, len(self.t), self.batch):
            sl = slice(a, a + self.batch)
            lw, ex, mom = self._chunk(self.t[sl], ops)
            logw.append(lw)
            expo.append(ex)
            for k in mom:
                moments[k].append(mom[k])
            if self.tol:
                amp = np.exp(0.5 * lw.real + ex.real) * self.damp[sl][:len(lw)]   # integrand incl. damping
                small = True
                for k in ops:
                    m = amp * (np.abs(mom[k]) if k in mom else 1.0)
                    cur = float(m.max())
                    small &= cur < self.tol * max(peak[k], cur, 1e-300) or cur == 0.0
                    peak[k] = max(peak[k], cur)
                quiet = quiet + 1 if small and a > 0 else 0
                if quiet >= 2:
                    break
        logw, expo = np.concatenate(logw), np.concatenate(expo)
        nt = len(logw)
        self.t, self.damp = self.t[:nt], self.damp[:nt]
        # continuous branch of √W from ρ(0) = 1
        mag = np.exp(0.5 * logw.real)
        phase = np.unwrap(np.angle(np.exp(1j * logw.imag)))
        phase -= 2 * np.pi * np.round(phase[0] / (2 * np.pi))
        rho = mag * np.exp(0.5j * phase) * np.exp(expo)
        return {k: rho if ops[k] == "fc" else rho * np.concatenate(moments[k]) for k in ops}

    def _chunk(self, t, ops):
        p = self.pair
        n = p.n
        tmf, tpf, lpf = _f_kernel(p.w_f, t)
        tmi, tpi, ai, bi, lpi = _i_kernel(p.w_i, t, self.beta)
        J, D = p.J, p.D
        r2 = math.sqrt(2.0)
        if p.diagonal:
            j = np.diag(J)
            Au = -1j * (tmi + j ** 2 * tmf)
            Av = -1j * (tpi + j ** 2 * tpf)
            bu = r2 * 1j * j * tmf * D
            logdet = np.log(Au).sum(1) + np.log(Av).sum(1)
            mu = bu / Au
            expo = 1j * (tmf * D ** 2).sum(1) + 0.5 * (bu * mu).sum(1)
            su = lambda vec1, vec2: (vec1 * vec2 / Au).sum(-1)  # noqa: E731
            sv = lambda vec1, vec2: (vec1 * vec2 / Av).sum(-1)  # noqa: E731
        else:
            JT = J.T
            Au = -1j * ((JT[None] * tmf[:, None, :]) @ J)
            Av = -1j * ((JT[None] * tpf[:, None, :]) @ J)
            idx = np.arange(n)
            Au[:, idx, idx] += -1j * tmi
            Av[:, idx, idx] += -1j * tpi
            bu = r2 * 1j * ((tmf * D) @ J)                 # Jᵀ (T_f D)
            # A_u, A_v are complex symmetric: one Bunch–Kaufman factorization each gives log det and every solve
            fu, ldu = _sym_factor(Au)
            fv, ldv = _sym_factor(Av)
            logdet = ldu + ldv
            mu = _sym_solve(fu, bu)
            expo = 1j * (tmf * D ** 2).sum(1) + 0.5 * (bu * mu).sum(1)

            def su(vec1, vec2):
                return (vec1 * _sym_solve(fu, np.broadcast_to(vec2, mu.shape))).sum(-1)

            def sv(vec1, vec2):
                return (vec1 * _sym_solve(fv, np.broadcast_to(vec2, mu.shape))).sum(-1)
        logw = lpf.sum(1) + lpi.sum(1) + 2 * n * np.log(2 * np.pi) + 2 * np.log(p.detJ) - logdet
        mom = {}
        for name, spec in ops.items():
            if spec == "fc":
                continue
            kind = spec[0]
            if kind == "coord":
                g0 = np.atleast_1d(np.asarray(spec[1], float))
                G = np.asarray(spec[2], float).reshape(n, -1)
                tot = 0
                for c in range(G.shape[1]):
                    # L1 = g0 + Gᵀy, L2 = g0 + Gᵀx  →  u: G/√2 each, v: −G/√2 and +G/√2
                    gu = np.broadcast_to(G[:, c] / r2, mu.shape)
                    m1 = g0[c % len(g0)] + (gu * mu).sum(-1)
                    tot = tot + m1 * m1 + su(gu, gu) - sv(gu, gu)
                mom[name] = tot
            elif kind == "nac":
                N = np.asarray(spec[1], float)
                # L1 = −Nᵀ(B_i y − A_i x): α1 = A_i N, γ1 = −B_i N
                a1, g1 = ai * N, -bi * N
                # L2 = −Nᵀ Jᵀ(B_f (Jx + D) − A_f (Jy + D)): α2 = −Jᵀ B_f J N, γ2 = Jᵀ A_f J N, δ2 = −NᵀJᵀ(B_f − A_f)D
                bf = (tpf + tmf) / 2
                af = (tpf - tmf) / 2
                JN = J @ N
                a2 = -(bf * JN) @ J if not p.diagonal else -(bf * JN) * np.diag(J)
                g2 = (af * JN) @ J if not p.diagonal else (af * JN) * np.diag(J)
                d2 = -(JN * tmf * D).sum(-1)
                p1, r1 = (a1 + g1) / r2, (a1 - g1) / r2
                p2, r2v = (a2 + g2) / r2, (a2 - g2) / r2
                mom[name] = (p1 * mu).sum(-1) * ((p2 * mu).sum(-1) + d2) + su(p1, p2) + sv(r1, r2v)
            else:
                raise ValueError(f"unknown operator {spec!r}")
        return logw, expo, mom

    # ------------------------------------------------------------------------------------------
    def rate(self, C, dE):
        """(1/ħ) ∫ dt e^{iΔE t} C(t) e^{−(t/τ)²}  (s⁻¹ per unit coupling² in eV²) at gap(s) ΔE = E_i − E_f (eV)."""
        dE = np.atleast_1d(np.asarray(dE, float))
        ph = np.exp(1j * np.outer(dE, self.t))
        val = 2 * (ph @ (C * self.damp)).real * self.dt
        return val / HBAR_EVS

    def lineshape(self, C, dE, E):
        """Spectral density σ(E) = (1/2π) ∫ dt e^{i(ΔE − E)t} C(t) e^{−(t/τ)²} (per eV) on photon energies E."""
        E = np.asarray(E, float)
        ph = np.exp(1j * np.outer(dE - E, self.t))
        return (ph @ (C * self.damp)).real * self.dt / np.pi


def _trapz(y, x):
    y, x = np.asarray(y), np.asarray(x)
    return float(((y[1:] + y[:-1]) * np.diff(x)).sum() / 2)


# ----------------------------------------------------------------------------------------------
# rates
# ----------------------------------------------------------------------------------------------
def radiative(pair, T, dE, mu0_au, ht=None, n_refr=1.0, damping_fs=500.0, e_grid=None, corr=None):
    """Spontaneous emission rate k_r (s⁻¹) and emission spectrum from the initial state. mu0_au: transition dipole
    (e·a0; scalar or 3-vector); ht: dμ/dq per mode, (N, 3) in e·a0 per q unit (see ht_from_au)."""
    mu0 = np.atleast_1d(np.asarray(mu0_au, float))
    if mu0.size == 1:
        mu0 = np.array([0.0, 0.0, float(mu0[0])])
    G = np.zeros((pair.n, 3)) if ht is None else np.asarray(ht, float).reshape(pair.n, 3)
    corr = corr or Correlator(pair, T, damping_fs)
    C = corr.run({"fc": "fc", "mu": ("coord", mu0, G), "mu_fc": ("coord", mu0, np.zeros((pair.n, 3)))})
    lam = pair.lambda_f()
    if e_grid is None:
        e_grid = np.linspace(max(dE - 6 * lam - 1.0, 0.05), dE + 0.5, 1500)
    sig = corr.lineshape(C["mu"], dE, e_grid)
    sig_fc = corr.lineshape(C["mu_fc"], dE, e_grid)
    rate = K_RAD * n_refr ** 2 * _trapz(e_grid ** 3 * sig, e_grid)
    rate_fc = K_RAD * n_refr ** 2 * _trapz(e_grid ** 3 * sig_fc, e_grid)
    spec = e_grid ** 3 * np.clip(sig, 0, None)
    k = int(np.argmax(spec))
    return {"k_r": float(rate), "k_r_FC": float(rate_fc), "E_eV": e_grid, "spectrum": spec / max(spec.max(), 1e-300),
            "peak_eV": float(e_grid[k]), "peak_nm": 1239.841984 / float(e_grid[k])}


def internal_conversion(pair, T, dE, nac_q, damping_fs=500.0, corr=None):
    """k_IC (s⁻¹) from the non-adiabatic coupling vector in initial-state normal coordinates (q units, eV^½;
    Pair.project_cartesian converts a Cartesian vector)."""
    corr = corr or Correlator(pair, T, damping_fs)
    C = corr.run({"nac": ("nac", np.asarray(nac_q, float))})
    return float(corr.rate(C["nac"], dE)[0])


def spin_orbit(pair, T, dE, soc_cm, ht=None, damping_fs=500.0, corr=None, average=1.0):
    """ISC rate (s⁻¹), FC with ⟨S|H_SO|T⟩ (cm⁻¹; Σ over triplet sublevels of |·|², i.e. the root-sum-square) plus
    optional HT dH_SO/dq per mode (cm⁻¹ per q unit). average = 1/3 for T → S (average over the triplet sublevels)."""
    v0 = float(soc_cm) * CM_EV
    G = np.zeros(pair.n) if ht is None else np.asarray(ht, float) * CM_EV
    corr = corr or Correlator(pair, T, damping_fs)
    C = corr.run({"fc": "fc", "soc": ("coord", v0, G)})
    return {"k": float(corr.rate(C["soc"], dE)[0]) * average,
            "k_FC": float(corr.rate(C["fc"], dE)[0]) * v0 ** 2 * average}


def decay_rates(pair, T, dE, mu=None, ht_mu=None, nac=None, soc=None, ht_soc=None, soc_average=1.0, n_refr=1.0,
                damping_fs=500.0, e_grid=None):
    """All rates of one initial → final pair from a single TVCF run (any of the couplings may be None):
    mu (e·a0, scalar or 3-vector) [+ ht_mu (N, 3) per q unit] → k_r, k_r_FC and the emission spectrum;
    nac (N,) per q unit → k_IC;  soc (cm⁻¹) [+ ht_soc (N,) cm⁻¹ per q unit] → k_ISC, k_ISC_FC (× soc_average)."""
    corr = Correlator(pair, T, damping_fs, emax=abs(dE) + 0.6)
    ops = {"fc": "fc"}
    if mu is not None:
        mu0 = np.atleast_1d(np.asarray(mu, float))
        mu0 = np.array([0.0, 0.0, float(mu0[0])]) if mu0.size == 1 else mu0
        G = np.zeros((pair.n, 3)) if ht_mu is None else np.asarray(ht_mu, float).reshape(pair.n, 3)
        ops["mu"] = ("coord", mu0, G)
        if ht_mu is not None:
            ops["mu_fc"] = ("coord", mu0, np.zeros((pair.n, 3)))
    if nac is not None:
        ops["nac"] = ("nac", np.asarray(nac, float))
    if soc is not None:
        G = np.zeros(pair.n) if ht_soc is None else np.asarray(ht_soc, float) * CM_EV
        ops["soc"] = ("coord", float(soc) * CM_EV, G)
    C = corr.run(ops)
    out = {"T": float(T), "dE_eV": float(dE), "n_time_steps": len(corr.t), "dt_fs": corr.dt * HBAR_FS,
           "k_FC_per_eV2": float(corr.rate(C["fc"], dE)[0])}
    if mu is not None:
        if e_grid is None:
            e_grid = np.linspace(max(dE - 4 * pair.lambda_f() - 1.0, 0.05), dE + 0.5, 1500)
        sig = corr.lineshape(C["mu"], dE, e_grid)
        out["k_r"] = K_RAD * n_refr ** 2 * _trapz(e_grid ** 3 * sig, e_grid)
        out["k_r_FC"] = out["k_r"] if ht_mu is None else \
            K_RAD * n_refr ** 2 * _trapz(e_grid ** 3 * corr.lineshape(C["mu_fc"], dE, e_grid), e_grid)
        spec = e_grid ** 3 * np.clip(sig, 0, None)
        k = int(np.argmax(spec))
        out.update(E_eV=e_grid, spectrum=spec / max(spec.max(), 1e-300), peak_eV=float(e_grid[k]),
                   peak_nm=1239.841984 / float(e_grid[k]))
    if nac is not None:
        out["k_IC"] = float(corr.rate(C["nac"], dE)[0])
    if soc is not None:
        out["k_ISC"] = float(corr.rate(C["soc"], dE)[0]) * soc_average
        out["k_ISC_FC"] = out["k_FC_per_eV2"] * (float(soc) * CM_EV) ** 2 * soc_average
    return out


def mu_from_fosc(f, e_vert_ev):
    """|μ| (e·a0) from an oscillator strength f = (2/3) ΔE |μ|² (a.u.)."""
    return math.sqrt(3 * f / (2 * e_vert_ev / EV_AU))


def ht_from_au(pair, dmu_dQ_au, amu=True):
    """Convert per-mode derivatives given per mass-weighted a.u. coordinate (per √amu·a0 if amu, else per √m_e·a0)
    to per q unit."""
    g = np.asarray(dmu_dQ_au, float)
    if amu:
        g = g / math.sqrt(AMU_ME)
    return g / Q_AU_TO_EV


def tadf_kinetics(k_rS, k_icS, k_isc, k_risc, k_rT=0.0, k_nrT=0.0):
    """S1/T1 kinetics: prompt and delayed lifetimes (s), quantum yields of prompt and delayed fluorescence."""
    rates = (k_rS, k_icS, k_isc, k_risc, k_rT, k_nrT)
    if not np.isfinite(rates).all() or min(rates) < 0:
        raise ValueError("TADF: finite rates >= 0")
    kS = k_rS + k_icS + k_isc
    kT = k_risc + k_rT + k_nrT
    M = np.array([[-kS, k_risc], [k_isc, -kT]])
    ev = np.sort(np.linalg.eigvals(M).real)
    phi_pf = k_rS / kS if kS > 0 else 0.0
    phi_isc = k_isc / kS if kS > 0 else 0.0
    phi_risc = k_risc / kT if kT > 0 else 0.0
    loop = phi_isc * phi_risc
    # Evaluate the escape probability without subtracting nearly equal numbers.
    escape = ((k_rS + k_icS) / kS if kS else 0.0) + phi_isc * ((k_rT + k_nrT) / kT if kT else 1.0)
    phi_df = phi_pf * loop / escape if escape else 0.0
    phi_ph = phi_isc * (k_rT / kT if kT else 0.0) / escape if escape else 0.0
    return {"tau_prompt_s": float(-1 / ev[0]) if ev[0] < 0 else float("inf"),
            "tau_delayed_s": float(-1 / ev[1]) if ev[1] < 0 else float("inf"),
            "PLQY_prompt": float(phi_pf), "PLQY_delayed": float(phi_df), "PLQY_phos": float(phi_ph),
            "PLQY_total": float(phi_pf + phi_df + phi_ph), "Phi_ISC": float(phi_isc), "Phi_RISC": float(phi_risc)}


def apparent_rates(tau_p, tau_d, phi_p, phi_d):
    """Rate constants as extracted from transient PL in experiments (two-state S1/T1 model, no non-radiative S1
    decay; e.g. Masui et al., Org. Electron. 2013, 14, 2721): k_r = Φ_p/τ_p, k_ISC = (1 − Φ_p)/τ_p,
    k_RISC = Φ_d/(Φ_p τ_d) · k_p/k_ISC."""
    kp, kd = 1.0 / tau_p, 1.0 / tau_d
    k_isc = kp * (1.0 - phi_p)
    k_risc = kp * kd * phi_d / (k_isc * phi_p) if k_isc > 0 and phi_p > 0 else float("nan")
    return {"k_r_app": phi_p * kp, "k_ISC_app": k_isc, "k_RISC_app": k_risc}


def fit_transient(components, n_t=300, dynamic_range=1e3, split=10.0):
    """Prompt and delayed parts of an ensemble transient I(t) = (1/N) Σ_sites Σ_j A_ij e^{−r_ij t} (A in s⁻¹, so ∫I dt
    is the fluorescence yield), analysed as in transient-PL experiments: the prompt and delayed decays are measured
    on different time windows. τ_p: single-exponential fit from t = 0 over `dynamic_range` of the prompt intensity;
    the split time t_s ≥ split · τ_p, late enough that the prompt components are < 1% of the delayed intensity;
    τ_d: single-exponential fit of I(t) from t_s over `dynamic_range` of I(t_s);
    Φ_p = ∫_0^{t_s} I dt, Φ_d = ∫_{t_s}^∞ I dt. Returns also the rms of log I of both fits."""
    r = np.array([x[0] for c in components for x in c])
    A = np.array([x[1] for c in components for x in c]) / len(components)
    keep = (np.abs(A) > 0) & (r > 0)
    r, A = r[keep], A[keep]

    def I(t):
        return (A[None, :] * np.exp(-np.outer(np.atleast_1d(t), r))).sum(1)

    def fit1(t0):
        i0 = I(t0)[0]
        if i0 <= 0:
            return float("inf"), 0.0, t0
        # end of the window: I(t) = i0 / dynamic_range (bisection on a log grid)
        lo, hi = t0, t0 + 1.0 / r.min() * 50
        for _ in range(200):
            mid = np.sqrt(lo * hi) if lo > 0 else hi / 2
            if I(mid)[0] > i0 / dynamic_range:
                lo = mid
            else:
                hi = mid
        t = np.linspace(t0, hi, n_t)
        y = I(t)
        ok = y > 0
        c = np.polyfit(t[ok] - t0, np.log(y[ok]), 1)
        rms = float(np.sqrt(np.mean((np.polyval(c, t[ok] - t0) - np.log(y[ok])) ** 2)))
        return (-1.0 / c[0] if c[0] < 0 else float("inf")), rms, hi

    tau_p, rms_p, _ = fit1(0.0)
    ts = split * tau_p
    # the delayed window starts when the prompt components have died out (< 1% of the delayed intensity)
    fast = r > np.sqrt(r.max() * r.min()) if r.max() > 100 * r.min() else np.ones(len(r), bool)
    if (~fast).any():
        for _ in range(60):
            pf = (A[fast] * np.exp(-r[fast] * ts)).sum()
            ps = (A[~fast] * np.exp(-r[~fast] * ts)).sum()
            if ps <= 0 or pf <= 0.01 * ps:
                break
            ts *= 1.5
    tot = float((A / r).sum())
    php = float((A / r * (1 - np.exp(-r * ts))).sum())
    phd = tot - php
    if phd <= 1e-12 * tot:
        return {"tau_p_s": tau_p, "tau_d_s": float("inf"), "Phi_p": tot, "Phi_d": 0.0, "rms_log": rms_p,
                "t_split_s": ts}
    tau_d, rms_d, t_end = fit1(ts)
    e = A * np.exp(-r * ts)                                   # all components: I(t) ≥ 0, single amplitudes may not be
    tau_amp = float((e / r).sum() / e.sum())                  # ∫_{t_s} I / I(t_s): initial delayed decay
    tau_int = float((e / r ** 2).sum() / (e / r).sum())       # intensity-weighted mean delay after t_s
    return {"tau_p_s": float(tau_p), "tau_d_s": float(tau_d), "Phi_p": php, "Phi_d": float(phd),
            "tau_d_amp_s": float(tau_amp), "tau_d_int_s": float(tau_int),
            "rms_log": max(rms_p, rms_d), "rms_log_prompt": rms_p, "rms_log_delayed": rms_d, "t_split_s": float(ts),
            "t_end_s": float(t_end)}


def multistate_kinetics(names, rates, k_r, start="S1", k_p=None):
    """First-order kinetics among excited states (S0 is the sink). rates: {(from, to): k / s⁻¹}; k_r: radiative rate
    of the emitting singlet `start`; k_p: {state: phosphorescence rate}. The S1 population after excitation of S1 is
    a sum of exponentials; components decaying faster than √(k_S1 · k_slowest) form the prompt fluorescence, the
    others the delayed fluorescence. Also returns the share of each triplet in the RISC flux of the delayed phase."""
    n = len(names)
    ix = {s: i for i, s in enumerate(names)}
    K = np.zeros((n, n))
    for (a, b), k in rates.items():
        if k <= 0 or a not in ix:
            continue
        K[ix[a], ix[a]] -= k
        if b in ix:
            K[ix[b], ix[a]] += k
    lam, V = np.linalg.eig(K)
    lam, V = lam.real, V.real
    p0 = np.zeros(n)
    p0[ix[start]] = 1.0
    c = np.linalg.solve(V, p0)
    amp = V[ix[start]] * c                                # P_S1(t) = Σ_j amp_j e^{λ_j t}
    rate = -lam
    order = np.argsort(rate)
    slow = rate[order[0]]
    kS = -K[ix[start], ix[start]]
    split = np.sqrt(max(kS, slow) * max(slow, 1e-300))
    yld = k_r * amp / np.where(rate > 0, rate, np.inf)
    prompt = rate > split
    jp = max(np.where(prompt)[0], key=lambda j: yld[j]) if prompt.any() else order[-1]
    try:
        integ = np.linalg.solve(-K, p0)                   # ∫ P(t) dt
    except np.linalg.LinAlgError:                         # no channel to S0 (e.g. k_r = 0 and no T1 decay)
        integ = np.linalg.solve(-K + 1e-12 * max(np.abs(K).max(), 1.0) * np.eye(n), p0)
    phi_ph = sum(k * integ[ix[s]] for s, k in (k_p or {}).items() if s in ix)
    # The eigen-expansion amplitudes lose precision when the rates span many decades (k_TT ~1e11 next to RISC ~1e0):
    # the total yield comes from the linear solve ∫P dt = (−K)⁻¹ p0, which is exact; the prompt part from the fast
    # components, bounded by the total; delayed = total − prompt.
    tot_fl = float(min(k_r * integ[ix[start]], 1.0))      # ≤ 1 up to round-off
    pr = float(min(max(yld[prompt].sum(), 0.0), tot_fl))
    out = {"tau_prompt_s": float(1 / rate[jp]), "tau_delayed_s": float(1 / slow) if slow > 0 else float("inf"),
           "PLQY_prompt": pr, "PLQY_delayed": tot_fl - pr,
           "PLQY_phos": float(phi_ph), "rates_eig_s-1": sorted(float(x) for x in rate)}
    out["PLQY_total"] = tot_fl + out["PLQY_phos"]
    out["S1_components"] = [(float(rate[j]), float(amp[j])) for j in range(n) if rate[j] > 0]
    v = V[:, order[0]]
    flux = {a: k * v[ix[a]] for (a, b), k in rates.items() if b == start and a in ix and a != start}
    tot = sum(flux.values())
    out["RISC_share"] = {a: float(f / tot) for a, f in flux.items()} if tot else {}
    return out


def ln_zvib(w_ev, T):
    """ln of the harmonic vibrational partition function measured from the potential minimum (zero-point included):
    −Σ [βħω/2 + ln(1 − e^{−βħω})]."""
    w = np.asarray(w_ev, float)
    if T <= 0:
        return float(-0.5 * w.sum() * 1e300) if w.size else 0.0
    x = w / (KB_EV * T)
    return float(-(0.5 * x + np.log1p(-np.exp(-x))).sum())


def triplet_population_ratio(gap, T, lnz_s, lnz_t, g=3.0):
    """Equilibrium P_T / P_S of a singlet and a triplet whose minima are gap = E_S − E_T apart (eV), with the
    vibrational partition functions (ln Z) of both states and the spin degeneracy g of the triplet."""
    gap = np.asarray(gap, float)
    if T <= 0:
        return np.where(gap > 0, np.inf, 0.0)
    return g * np.exp(np.clip(lnz_t - lnz_s + gap / (KB_EV * T), -700, 700))


def apply_balance(kf, kb, gap, T, lnz_s, lnz_t, mode="auto"):
    """Detailed balance between S → T (kf, ISC) and T → S (kb, RISC, per triplet population, i.e. sublevel-averaged):
    kf · P_S = kb · P_T. The exothermic direction is taken from the correlation function and the endothermic one from
    detailed balance, which keeps the tiny uphill rate free of the numerical noise of the Fourier integral.
    mode 'auto': only when the singlet lies below the triplet (inverted gap: ISC uphill); 'on': always (ISC or RISC,
    whichever is uphill); 'off': both directions from the correlation functions. Works on arrays of gaps."""
    kf = np.asarray(kf, float)
    kb = np.asarray(kb, float)
    if mode == "off" or T <= 0:
        return kf, kb
    gap = np.broadcast_to(np.asarray(gap, float), np.broadcast(kf, kb).shape)
    K = triplet_population_ratio(gap, T, lnz_s, lnz_t)
    inv = gap < 0
    kf2 = np.where(inv, kb * K, kf)
    if mode == "on":
        kb2 = np.where(~inv, np.divide(kf, K, out=np.zeros_like(K), where=K > 0), kb)
    else:
        kb2 = kb
    return kf2, kb2


def triplet_chain(levels, k_tt, T):
    """Internal conversion within the triplet manifold ordered by energy: levels [(name, E / eV)] in any order; the
    downhill step between neighbours has rate k_tt (array or scalar), the uphill one follows from detailed balance.
    Returns {(from, to): k} and the names from low to high energy."""
    lv = sorted(levels, key=lambda x: x[1])
    out = {}
    for (lo, elo), (hi, ehi) in zip(lv[:-1], lv[1:]):
        out[(hi, lo)] = k_tt
        out[(lo, hi)] = k_tt * math.exp(-(ehi - elo) / (KB_EV * T)) if T > 0 else 0.0
    return out, [n for n, _ in lv]


class Emitter:
    """S0 / S1 / T1 (optionally T2, T3, …) of one molecule from freq fchk files, with the couplings needed for its
    decay channels. rates(T) returns k_r(S1), k_IC(S1), k_ISC, k_RISC, k_p(T1), k_nr(T1) and the kinetics.

    Higher triplets: triplets = [{"name": "T2", "e": E above S0 / eV, "soc": ⟨S1|H_SO|T2⟩ / cm⁻¹,
    "fchk": optional freq fchk}, …]. Without an fchk file the T1 surface is used, shifted to the energy of Tn.
    Triplet-to-triplet internal conversion T_{n+1} → T_n has the rate k_tt (s⁻¹); the upward rate follows from
    detailed balance with the adiabatic gap."""

    def __init__(self, s0, s1, t1, soc, fosc=None, e_vert=None, mu_s1=None, mu_t1=None, soc_t1s0=0.0, nac=None,
                 e_s1=None, e_t1=None, n_refr=1.0, floor_cm=0.0, damping_fs=500.0, triplets=(), k_tt=1e11,
                 ht_mu=None, ht_soc=None, ht_sv=None, sv_samples=8, atoms=None, freeze_below=0.0,
                 curvilinear=False, env=None, duschinsky="full", balance="auto"):
        if balance not in ("auto", "on", "off"):
            raise ValueError("balance: auto, on or off")
        self.balance = balance
        fk = dict(floor_cm=floor_cm, atoms=atoms, freeze_below=freeze_below, curvilinear=curvilinear, env=env,
                  duschinsky=duschinsky)
        self.s1s0 = Pair.from_fchk(s1, s0, label_i="S1", label_f="S0", **fk)
        self.s1t1 = Pair.from_fchk(s1, t1, label_i="S1", label_f="T1", **fk)
        self.t1s0 = Pair.from_fchk(t1, s0, label_i="T1", label_f="S0", **fk)
        self.e_s1 = e_s1 if e_s1 is not None else self.s1s0.dE_fchk
        self.e_t1 = e_t1 if e_t1 is not None else self.t1s0.dE_fchk
        if self.e_s1 is None or self.e_t1 is None:
            raise ValueError("no total energies in the fchk files: give the adiabatic S1 and T1 energies")
        self.mu = mu_from_fosc(fosc, e_vert or self.e_s1) if fosc is not None else (mu_s1 or 0.0)
        self.mu_t1 = mu_t1
        self.soc, self.soc_t1s0 = float(soc), float(soc_t1s0 or 0.0)
        if nac:
            from .socnac import read_nac
            self.nac = self.s1s0.project_cartesian(read_nac(nac, len(self.s1s0.masses)))
        else:
            self.nac = None
        self.n_refr, self.damping_fs = n_refr, damping_fs
        self.k_tt = float(k_tt)
        # Herzberg–Teller derivatives along the S1 normal modes (tables of htderiv / ht-read, per √amu·a0)
        self.ht_mu = ht_from_au(self.s1s0, _mode_table(ht_mu, self.s1s0.n, 3)) if ht_mu is not None else None
        self.ht_soc = ht_from_au(self.s1t1, _mode_table(ht_soc, self.s1t1.n, 1)[:, 0]) if ht_soc is not None else None
        # second-order spin-vibronic coupling V(S1,T2) λ_k(T1,T2) / ΔE(T2−T1) along the S1 modes (signs unknown:
        # sampled over random sign vectors, the spread is reported)
        self.ht_sv = ht_from_au(self.s1t1, _mode_table(ht_sv, self.s1t1.n, 1)[:, 0]) if ht_sv is not None else None
        self.sv_mode, self.ht_sv_perp = "random", None
        if ht_sv is not None and (isinstance(ht_sv, (str, bytes)) or hasattr(ht_sv, "__fspath__")):
            head = open(ht_sv, encoding="utf-8-sig").readline()
            if "signs=fixed" in head:
                # signs from wavefunction overlaps (state-match / ht-read --overlap): columns mode, dV_sv (part parallel
                # to ⟨S1|H_SO|T1⟩), λ, dV_sv_perp (part perpendicular in the space of the triplet sublevels)
                self.sv_mode = "fixed" if "coherence=unknown" not in head else "global"
                if self.sv_mode == "fixed":
                    self.ht_sv_perp = ht_from_au(self.s1t1, _mode_table(ht_sv, self.s1t1.n, 3)[:, 2])
        self.sv_samples = int(sv_samples)
        self.triplets = []
        for t in triplets:
            if t.get("e") is None:
                raise ValueError(f"{t['name']}: give its adiabatic energy above S0")
            pair = Pair.from_fchk(s1, t["fchk"], label_i="S1", label_f=t["name"], **fk) \
                if t.get("fchk") else None
            self.triplets.append({"name": t["name"], "e": float(t["e"]), "soc": float(t.get("soc") or 0.0),
                                  "pair": pair})
        self.triplets.sort(key=lambda t: t["e"])
        self.warnings = sorted(set(self.s1s0.warnings + self.s1t1.warnings + self.t1s0.warnings +
                                   sum((list(t["pair"].warnings) for t in self.triplets if t["pair"]), [])))

    def lnz(self, T, name="T1"):
        """ln Z_vib of S1 and of a triplet (own fchk, or the T1 surface)."""
        if name == "S1":
            return ln_zvib(self.s1t1.w_i, T)
        for t in self.triplets:
            if t["name"] == name and t.get("pair") is not None:
                return ln_zvib(t["pair"].w_f, T)
        return ln_zvib(self.s1t1.w_f, T)

    def balanced(self, kf, kb, gap, T, name="T1"):
        """apply_balance with this emitter's partition functions and mode; scalars in, scalars out."""
        scalar = np.ndim(kf) == 0 and np.ndim(kb) == 0 and np.ndim(gap) == 0
        a, b = apply_balance(kf, kb, gap, T, self.lnz(T, "S1"), self.lnz(T, name), self.balance)
        return (float(a), float(b)) if scalar else (a, b)

    def summary(self):
        out = {"E_S1_eV": self.e_s1, "E_T1_eV": self.e_t1, "dE_ST_eV": self.e_s1 - self.e_t1,
               "lambda_S1S0_eV": self.s1s0.lambda_f(), "lambda_S1T1_eV": self.s1t1.lambda_f(),
               "lambda_T1S0_eV": self.t1s0.lambda_f(), "n_modes": self.s1s0.n}
        for t in self.triplets:
            out[f"E_{t['name']}_eV"] = t["e"]
            out[f"SOC_S1{t['name']}_cm-1"] = t["soc"]
            out[f"surface_{t['name']}"] = "own fchk" if t["pair"] else "T1 surface shifted"
        return out

    def _st_rates(self, T, pair, chans):
        """S1 → T and T → S1 rates (FC) for channels [(gap E_S1 − E_T, SOC cm⁻¹)] on one S1/T pair."""
        emax = max(abs(g) for g, _ in chans) + 0.6
        out = []
        cf = Correlator(pair, T, self.damping_fs, emax=emax)
        Cf = cf.run({"fc": "fc"})
        cb = Correlator(pair.swapped(), T, self.damping_fs, emax=emax)
        Cb = cb.run({"fc": "fc"})
        for g, v in chans:
            v2 = (v * CM_EV) ** 2
            out.append((float(cf.rate(Cf["fc"], g)[0]) * v2, float(cb.rate(Cb["fc"], -g)[0]) * v2 / 3))
        return out

    def _sv_rates(self, T, k_isc_fc, k_risc_fc):
        """S1 ⇄ T1 with direct HT (ht_soc) plus the spin-vibronic term with random relative signs per mode."""
        n = self.s1t1.n
        base = self.ht_soc if self.ht_soc is not None else np.zeros(n)
        rng = np.random.default_rng(2026)
        perp = np.zeros(n)
        if self.sv_mode == "fixed":
            Gs = [base + self.ht_sv]
            perp = self.ht_sv_perp if self.ht_sv_perp is not None else perp
        elif self.sv_mode == "global":
            Gs = [base + self.ht_sv, base - self.ht_sv]
        else:
            Gs = [base + self.ht_sv * rng.choice([-1.0, 1.0], n) for _ in range(max(self.sv_samples, 1))]
        gap = self.e_s1 - self.e_t1
        emax = abs(gap) + 0.6
        sw = self.s1t1.swapped()
        cf = Correlator(self.s1t1, T, self.damping_fs, emax=emax)
        # two channels: the part along ⟨S1|H_SO|T1⟩ interferes with the direct coupling, the perpendicular part adds
        Cf = cf.run({f"s{j}": ("coord", np.array([self.soc, 0.0]) * CM_EV, np.stack([G, perp], 1) * CM_EV)
                     for j, G in enumerate(Gs)})
        cb = Correlator(sw, T, self.damping_fs, emax=emax)
        Cb = cb.run({f"s{j}": ("coord", np.array([self.soc + float(G @ sw.D), float(perp @ sw.D)]) * CM_EV,
                               np.stack([sw.J.T @ G, sw.J.T @ perp], 1) * CM_EV) for j, G in enumerate(Gs)})
        kf = np.array([float(cf.rate(Cf[f"s{j}"], gap)[0]) for j in range(len(Gs))])
        kb = np.array([float(cb.rate(Cb[f"s{j}"], -gap)[0]) / 3 for j in range(len(Gs))])
        kf, kb = self.balanced(kf, kb, gap, T)
        return {"k_ISC_FC": k_isc_fc, "k_RISC_FC": k_risc_fc, "k_ISC_mean": float(kf.mean()),
                "k_RISC_mean": float(kb.mean()), "k_ISC_range": [float(kf.min()), float(kf.max())],
                "k_RISC_range": [float(kb.min()), float(kb.max())], "sv_samples": len(Gs), "sv_signs": self.sv_mode}

    def uncertainty(self, T, n=1000, sd_gap=0.05, sd_soc=0.3, ktt=None, sd_tn=0.05, seed=7, nominal=None):
        """Monte Carlo propagation: ΔE_ST ~ N(ΔE, sd_gap), each Tn − T1 ~ N(·, sd_tn), every SOC × lognormal(sd_soc),
        k_TT log-uniform in ktt = (lo, hi). The S1 ⇄ T correlation functions are computed once and evaluated at the
        sampled gaps; Herzberg–Teller and spin-vibronic enhancements are kept as factors of the nominal FC rates.
        Returns percentiles (2.5, 16, 50, 84, 97.5) of k_ISC, k_RISC, k_RISC_app, τ_delayed and PLQY."""
        nom = nominal or self.rates(T)
        rng = np.random.default_rng(seed)
        emax = abs(self.e_s1 - self.e_t1) + 4 * sd_gap + 0.8
        cf = Correlator(self.s1t1, T, self.damping_fs, emax=emax)
        Cf = cf.run({"fc": "fc"})["fc"]
        cb = Correlator(self.s1t1.swapped(), T, self.damping_fs, emax=emax)
        Cb = cb.run({"fc": "fc"})["fc"]
        own = {}
        for t in self.triplets:
            if t["pair"] is not None:
                a = Correlator(t["pair"], T, self.damping_fs, emax=emax)
                b = Correlator(t["pair"].swapped(), T, self.damping_fs, emax=emax)
                own[t["name"]] = (a, a.run({"fc": "fc"})["fc"], b, b.run({"fc": "fc"})["fc"])
        gap0 = self.e_s1 - self.e_t1
        f_isc = nom.get("k_ISC", 0) / max(nom.get("k_ISC_FC", nom["k_ISC"]), 1e-300)
        f_risc = nom.get("k_RISC", 0) / max(nom.get("k_RISC_FC", nom["k_RISC"]), 1e-300)
        gaps = gap0 + rng.normal(0, sd_gap, n) if sd_gap else np.full(n, gap0)
        soc = self.soc * np.exp(rng.normal(0, sd_soc, n)) if sd_soc else np.full(n, self.soc)
        v2 = (soc * CM_EV) ** 2
        k_isc = cf.rate(Cf, gaps) * v2 * f_isc
        k_risc = cb.rate(Cb, -gaps) * v2 / 3 * f_risc
        k_isc, k_risc = self.balanced(k_isc, k_risc, gaps, T)
        out = {"k_ISC": k_isc, "k_RISC": k_risc}
        kS0 = nom["k_r_S1"] + nom["k_IC_S1"]
        kT0 = nom["k_p_T1"] + nom["k_nr_T1"]
        if self.triplets:
            lo, hi = ktt or (self.k_tt / 10, self.k_tt * 10)
            kt = np.exp(rng.uniform(np.log(lo), np.log(hi), n))
            tn = []
            for t in self.triplets:
                off = (t["e"] - self.e_t1) + (rng.normal(0, sd_tn, n) if sd_tn else 0.0)
                g = gaps - off                                           # E_S1 − E_Tn
                vs = (t["soc"] * np.exp(rng.normal(0, sd_soc, n)) if sd_soc else np.full(n, t["soc"])) * CM_EV
                if t["name"] in own:
                    a, Ca, b, Cb2 = own[t["name"]]
                    kf, kb = a.rate(Ca, g) * vs ** 2, b.rate(Cb2, -g) * vs ** 2 / 3
                else:
                    kf, kb = cf.rate(Cf, g) * vs ** 2, cb.rate(Cb, -g) * vs ** 2 / 3
                kf, kb = self.balanced(kf, kb, g, T, t["name"])
                tn.append((t["name"], off, kf, kb))
            app, td, plqy = np.empty(n), np.empty(n), np.empty(n)
            aisc, tp = np.empty(n), np.empty(n)
            for i in range(n):
                names = ["S1", "T1"]
                rates = {("S1", "S0"): kS0, ("S1", "T1"): k_isc[i], ("T1", "S1"): k_risc[i], ("T1", "S0"): kT0}
                lv = [("T1", 0.0)]
                for name, off, kf, kb in tn:
                    o = off[i] if np.ndim(off) else off
                    names.append(name)
                    rates[("S1", name)], rates[(name, "S1")] = kf[i], kb[i]
                    lv.append((name, o))
                rates.update(triplet_chain(lv, kt[i], T)[0])
                ms = multistate_kinetics(names, rates, nom["k_r_S1"], k_p={"T1": nom["k_p_T1"]})
                ap = apparent_rates(ms["tau_prompt_s"], ms["tau_delayed_s"], ms["PLQY_prompt"], ms["PLQY_delayed"]) \
                    if ms["PLQY_delayed"] > 0 else {"k_RISC_app": float("nan"), "k_ISC_app": float("nan")}
                app[i], td[i], plqy[i] = ap["k_RISC_app"], ms["tau_delayed_s"], ms["PLQY_total"]
                aisc[i], tp[i] = ap["k_ISC_app"], ms["tau_prompt_s"]
            out.update(k_RISC_app=app, k_ISC_app=aisc, tau_delayed_s=td, tau_prompt_s=tp, PLQY_total=plqy)
        else:
            td, plqy, app = np.empty(n), np.empty(n), np.empty(n)
            aisc, tp = np.empty(n), np.empty(n)
            for i in range(n):
                kin = tadf_kinetics(nom["k_r_S1"], nom["k_IC_S1"], k_isc[i], k_risc[i], nom["k_p_T1"], nom["k_nr_T1"])
                td[i], plqy[i] = kin["tau_delayed_s"], kin["PLQY_total"]
                ap = apparent_rates(kin["tau_prompt_s"], kin["tau_delayed_s"], kin["PLQY_prompt"], kin["PLQY_delayed"]) \
                    if kin["PLQY_delayed"] > 0 else {"k_RISC_app": float("nan"), "k_ISC_app": float("nan")}
                app[i], aisc[i], tp[i] = ap["k_RISC_app"], ap["k_ISC_app"], kin["tau_prompt_s"]
            out.update(k_RISC_app=app, k_ISC_app=aisc, tau_delayed_s=td, tau_prompt_s=tp, PLQY_total=plqy)
        q = (2.5, 16, 50, 84, 97.5)
        return {k: [float(x) for x in np.nanpercentile(v, q)] for k, v in out.items()} | {"n": n, "percentiles": q}

    def disorder(self, T, shifts, nominal=None):
        """Ensemble of emitters whose levels are shifted site by site (static disorder of a film or solution).
        shifts: array (n, 3) of ΔE(S1), ΔE(T1), ΔE(T2) / eV relative to the levels of this Emitter (T3, … follow T2).
        Every site gets its own S1–T1 and S1–Tn gaps (the correlation functions are computed once), k_r ∝ E_S1³; its
        S1 population is a sum of exponentials. The ensemble transient I(t) = ⟨k_r P_S1(t)⟩ is fitted with two
        exponentials as in experiments, and the apparent k_ISC, k_RISC follow from τ_p, τ_d, Φ_p, Φ_d."""
        nom = nominal or self.rates(T)
        sh = np.atleast_2d(np.asarray(shifts, float))
        n = len(sh)
        dS1, dT1 = sh[:, 0], sh[:, 1]
        dT2 = sh[:, 2] if sh.shape[1] > 2 else np.zeros(n)
        gap0 = self.e_s1 - self.e_t1
        gaps = gap0 + dS1 - dT1
        emax = abs(gap0) + 6 * float(np.std(dS1 - dT1) + abs(np.mean(dS1 - dT1))) + 0.8
        cf = Correlator(self.s1t1, T, self.damping_fs, emax=emax)
        Cf = cf.run({"fc": "fc"})["fc"]
        cb = Correlator(self.s1t1.swapped(), T, self.damping_fs, emax=emax)
        Cb = cb.run({"fc": "fc"})["fc"]
        f_isc = nom.get("k_ISC", 0) / max(nom.get("k_ISC_FC", nom["k_ISC"]), 1e-300)
        f_risc = nom.get("k_RISC", 0) / max(nom.get("k_RISC_FC", nom["k_RISC"]), 1e-300)
        v2 = (self.soc * CM_EV) ** 2
        if sh.shape[1] > 3 and np.all(np.isfinite(sh[:, 3])) and np.mean(sh[:, 3] ** 2) > 0:
            v2 = v2 * sh[:, 3] ** 2 / np.mean(sh[:, 3] ** 2)       # v2.12: SOC per site, mean ⟨V²⟩ kept
        k_isc = cf.rate(Cf, gaps) * v2 * f_isc
        k_risc = cb.rate(Cb, -gaps) * v2 / 3 * f_risc
        k_isc, k_risc = self.balanced(k_isc, k_risc, gaps, T)
        tn = []
        for t in self.triplets:
            off = (t["e"] - self.e_t1) + dT2 - dT1                     # E_Tn − E_T1 per site
            g = gaps - off
            vs = t["soc"] * CM_EV
            if t["pair"] is not None:
                a_ = Correlator(t["pair"], T, self.damping_fs, emax=emax)
                b_ = Correlator(t["pair"].swapped(), T, self.damping_fs, emax=emax)
                kf, kb = a_.rate(a_.run({"fc": "fc"})["fc"], g) * vs ** 2, \
                    b_.rate(b_.run({"fc": "fc"})["fc"], -g) * vs ** 2 / 3
            else:
                kf, kb = cf.rate(Cf, g) * vs ** 2, cb.rate(Cb, -g) * vs ** 2 / 3
            kf, kb = self.balanced(kf, kb, g, T, t["name"])
            tn.append((t["name"], off, kf, kb))
        kr = nom["k_r_S1"] * ((self.e_s1 + dS1) / self.e_s1) ** 3
        kT0 = nom["k_p_T1"] + nom["k_nr_T1"]
        comps, plqy, krisc_site, share = [], np.empty(n), np.empty(n), []
        for i in range(n):
            names = ["S1", "T1"]
            rates = {("S1", "S0"): kr[i] + nom["k_IC_S1"], ("S1", "T1"): k_isc[i], ("T1", "S1"): k_risc[i],
                     ("T1", "S0"): kT0}
            lv = [("T1", 0.0)]
            for name, off, kf, kb in tn:
                names.append(name)
                rates[("S1", name)], rates[(name, "S1")] = kf[i], kb[i]
                lv.append((name, off[i]))
            rates.update(triplet_chain(lv, self.k_tt, T)[0])
            ms = multistate_kinetics(names, rates, kr[i], k_p={"T1": nom["k_p_T1"]})
            comps.append([(r_, kr[i] * a_) for r_, a_ in ms["S1_components"]])
            plqy[i] = ms["PLQY_total"]
            ap = apparent_rates(ms["tau_prompt_s"], ms["tau_delayed_s"], ms["PLQY_prompt"], ms["PLQY_delayed"]) \
                if ms["PLQY_delayed"] > 0 else {"k_RISC_app": float("nan")}
            krisc_site[i] = ap["k_RISC_app"]
            share.append(ms.get("RISC_share", {}))
        fit = fit_transient(comps)
        ap = apparent_rates(fit["tau_p_s"], fit["tau_d_s"], fit["Phi_p"], fit["Phi_d"]) if fit["Phi_d"] > 0 else {}
        rng_ = [apparent_rates(fit["tau_p_s"], fit[k], fit["Phi_p"], fit["Phi_d"])["k_RISC_app"]
                for k in ("tau_d_int_s", "tau_d_amp_s") if fit["Phi_d"] > 0]
        q = (2.5, 16, 50, 84, 97.5)
        out = {"n_sites": n, "gap_mean_eV": float(gaps.mean()), "gap_sigma_eV": float(gaps.std()),
               "sigma_S1_eV": float(dS1.std()), "sigma_T1_eV": float(dT1.std()), "sigma_T2_eV": float(dT2.std()),
               "corr_S1_T1": float(np.corrcoef(dS1, dT1)[0, 1]) if n > 2 and dS1.std() > 0 and dT1.std() > 0 else None,
               "tau_prompt_s": fit["tau_p_s"], "tau_delayed_s": fit["tau_d_s"], "PLQY_prompt": fit["Phi_p"],
               "PLQY_delayed": fit["Phi_d"], "PLQY_total": float(plqy.mean()), "fit_rms_log": fit["rms_log"],
               "k_r_app": ap.get("k_r_app"), "k_ISC_app": ap.get("k_ISC_app"), "k_RISC_app": ap.get("k_RISC_app"),
               "tau_delayed_amp_s": fit.get("tau_d_amp_s"), "tau_delayed_int_s": fit.get("tau_d_int_s"),
               "k_RISC_app_range": [float(x) for x in rng_] if rng_ else None,
               "fit_rms_log_delayed": fit.get("rms_log_delayed"),
               "k_RISC_site_percentiles": [float(x) for x in np.nanpercentile(krisc_site, q)],
               "mean_of_site_k_RISC": float(np.nanmean(krisc_site)), "percentiles": q}
        if fit["Phi_d"] > 0:                                       # v2.12: stretched exponential of the delay
            from .tadfens import curve, kww_fit
            td = fit["tau_d_s"] if np.isfinite(fit["tau_d_s"]) else 1e-3
            ts = fit.get("t_split_s", 10 * fit["tau_p_s"])
            tt = np.concatenate([np.linspace(0, ts, 150)[:-1], np.geomspace(max(ts, 1e-12), 40 * td, 300)])
            yy = curve(comps, tt)
            out["kww"] = kww_fit(tt, yy, t0=ts)
            out["transient"] = {"t_s": tt.tolist(), "I": yy.tolist()}
        if sh.shape[1] > 3:
            out["soc_cv"] = float(np.std(sh[:, 3]) / np.mean(sh[:, 3])) if np.mean(sh[:, 3]) > 0 else None
        if share and share[0]:
            out["RISC_share"] = {k: float(np.mean([s_.get(k, 0.0) for s_ in share])) for k in share[0]}
        return out

    def rates(self, T):
        kw = dict(damping_fs=self.damping_fs)
        r1 = decay_rates(self.s1s0, T, self.e_s1, mu=self.mu, ht_mu=self.ht_mu, nac=self.nac, n_refr=self.n_refr,
                         **kw)
        shared = [(self.e_s1 - self.e_t1, self.soc)] + [(self.e_s1 - t["e"], t["soc"]) for t in self.triplets
                                                          if t["pair"] is None]
        st = self._st_rates(T, self.s1t1, shared)
        k_isc, k_risc = st[0]
        ht = {}
        if self.ht_sv is not None:
            ht = self._sv_rates(T, k_isc, k_risc)
            k_isc, k_risc = ht["k_ISC_mean"], ht["k_RISC_mean"]
        elif self.ht_soc is not None:
            # V(Q_S1) = V0 + gᵀQ_S1; on the T1 modes (Q_S1 = J′Q_T1 + D′): V0 + gᵀD′ + (J′ᵀg)ᵀQ_T1
            gap = self.e_s1 - self.e_t1
            f = spin_orbit(self.s1t1, T, gap, self.soc, ht=self.ht_soc, damping_fs=self.damping_fs)
            sw = self.s1t1.swapped()
            g_t = sw.J.T @ self.ht_soc
            v0_t = self.soc + float(self.ht_soc @ sw.D)
            b = spin_orbit(sw, T, -gap, v0_t, ht=g_t, damping_fs=self.damping_fs, average=1 / 3)
            ht = {"k_ISC_FC": k_isc, "k_RISC_FC": k_risc}
            k_isc, k_risc = f["k"], b["k"]
        gap1 = self.e_s1 - self.e_t1
        bal = {"mode": self.balance, "gap_eV": gap1, "K_eq_T1_S1": float(triplet_population_ratio(
            gap1, T, self.lnz(T, "S1"), self.lnz(T, "T1"))) if T > 0 else None}
        if "k_ISC_FC" in ht:
            ht["k_ISC_FC"], ht["k_RISC_FC"] = self.balanced(ht["k_ISC_FC"], ht["k_RISC_FC"], gap1, T)
        kb_isc, kb_risc = self.balanced(k_isc, k_risc, gap1, T)
        if kb_isc != k_isc or kb_risc != k_risc:
            bal["uphill"] = "ISC" if gap1 < 0 else "RISC"
            bal["uphill_from_correlation_function"] = k_isc if gap1 < 0 else k_risc
            bal["uphill_from_detailed_balance"] = kb_isc if gap1 < 0 else kb_risc
        k_isc, k_risc = kb_isc, kb_risc
        r4 = decay_rates(self.t1s0, T, self.e_t1, soc=self.soc_t1s0 or None, mu=self.mu_t1 or None,
                         soc_average=1 / 3, n_refr=self.n_refr, **kw) if (self.soc_t1s0 or self.mu_t1) else {}
        k = {"k_r_S1": r1.get("k_r", 0.0), "k_IC_S1": r1.get("k_IC", 0.0), "k_ISC": k_isc,
             "k_RISC": k_risc, "k_p_T1": r4.get("k_r", 0.0), "k_nr_T1": r4.get("k_ISC", 0.0)}
        kin = tadf_kinetics(k["k_r_S1"], k["k_IC_S1"], k["k_ISC"], k["k_RISC"], k["k_p_T1"], k["k_nr_T1"])
        res = {"T": float(T), **k, **kin, **ht, "peak_nm": r1.get("peak_nm"), "E_eV": r1.get("E_eV"),
               "spectrum": r1.get("spectrum"), "balance": bal}
        if self.ht_mu is not None:
            res["k_r_S1_FC"] = r1.get("k_r_FC")
        if self.triplets:
            it = iter(st[1:])
            names, rates = ["S1", "T1"], {("S1", "S0"): k["k_r_S1"] + k["k_IC_S1"], ("S1", "T1"): k_isc,
                                          ("T1", "S1"): k_risc, ("T1", "S0"): k["k_p_T1"] + k["k_nr_T1"]}
            lv = [("T1", self.e_t1)]
            for t in self.triplets:
                kf, kb = self._st_rates(T, t["pair"], [(self.e_s1 - t["e"], t["soc"])])[0] if t["pair"] \
                    else next(it)
                kf, kb = self.balanced(kf, kb, self.e_s1 - t["e"], T, t["name"])
                n = t["name"]
                names.append(n)
                rates[("S1", n)], rates[(n, "S1")] = kf, kb
                lv.append((n, t["e"]))
                res[f"k_ISC_S1{n}"], res[f"k_RISC_{n}S1"] = kf, kb
            chain, order = triplet_chain(lv, self.k_tt, T)
            rates.update(chain)
            if order[0] != "T1":
                res.setdefault("warnings", []).append(f"{order[0]} lies below T1: the triplet manifold is ordered by "
                                                      "energy (" + " < ".join(order) + ")")
            levels = sorted([("S1", self.e_s1)] + [(n, e) for n, e in lv], key=lambda x: x[1])
            res["levels_order"] = [n for n, _ in levels]
            ms = multistate_kinetics(names, rates, k["k_r_S1"], k_p={"T1": k["k_p_T1"]})
            # pre-equilibrium of the triplet manifold (fast T–T conversion): Boltzmann-weighted RISC
            es = [self.e_t1] + [t["e"] for t in self.triplets]
            kr_n = [k_risc] + [res[f"k_RISC_{t['name']}S1"] for t in self.triplets]
            w = np.exp(-(np.array(es) - self.e_t1) / (KB_EV * T)) if T > 0 else np.eye(len(es))[0]
            ms["k_RISC_eq"] = float((w * kr_n).sum() / w.sum())
            ms.update(apparent_rates(ms["tau_prompt_s"], ms["tau_delayed_s"], ms["PLQY_prompt"],
                                     ms["PLQY_delayed"]) if ms["PLQY_delayed"] > 0 else {})
            res["multistate"] = ms
        return res


# ----------------------------------------------------------------------------------------------
# input helpers
# ----------------------------------------------------------------------------------------------
def _mode_table(src, n, ncol):
    """Per-mode table (path or array) → (n, ncol) array; rows given as 'mode, values' with 1-based mode numbers."""
    if isinstance(src, (str, bytes)) or hasattr(src, "__fspath__"):
        rows = []
        with open(src, encoding="utf-8-sig") as fh:
            for r in csv.reader(fh):
                try:
                    vals = [float(x.split("#")[0]) for x in r if x.strip() and not x.strip().startswith("#")]
                except ValueError:
                    continue
                if len(vals) >= ncol + 1:
                    rows.append(vals[:ncol + 1])
        out = np.zeros((n, ncol))
        for r in rows:
            k = int(round(r[0]))
            if not 1 <= k <= n:
                raise ValueError(f"{src}: mode {k} outside 1–{n}")
            out[k - 1] = r[1:]
        return out
    a = np.asarray(src, float).reshape(n, ncol)
    return a


def read_vector(path, natoms=None):
    """Cartesian vector (one row per atom, the last three numbers of each row: x y z). Understands ORCA's
    'CARTESIAN NON-ADIABATIC COUPLINGS' block; otherwise every row with ≥ 3 numbers is taken."""
    import re
    text = open(path, encoding="utf-8", errors="ignore").read()
    num = re.compile(r"[-+]?\d*\.\d+(?:[EeDd][-+]?\d+)?")
    m = re.search(r"CARTESIAN NON-ADIABATIC COUPLINGS[^\n]*\n", text)
    lines = text[m.end():].splitlines() if m else text.splitlines()
    rows = []
    for line in lines:
        vals = num.findall(line)
        if len(vals) >= 3:
            rows.append([float(v.replace("D", "E")) for v in vals[-3:]])
            if natoms and len(rows) == natoms:
                break
        elif rows and m:
            if line.strip() and not line.strip().startswith(("-", "=")):
                break
    if not rows:
        raise ValueError(f"{path}: no Cartesian vector found")
    return np.array(rows)


def read_mode_table(path, ncol):
    """Per-mode table: rows 'mode, v1[, v2, v3]' (header allowed); returns (N, ncol)."""
    out = []
    with open(path, encoding="utf-8-sig") as fh:
        for r in csv.reader(fh):
            try:
                vals = [float(x) for x in r if x.strip()]
            except ValueError:
                continue
            if len(vals) >= ncol + 1:
                out.append(vals[1:ncol + 1])
            elif len(vals) == ncol:
                out.append(vals)
    if not out:
        raise ValueError(f"{path}: no numeric rows")
    return np.array(out)
