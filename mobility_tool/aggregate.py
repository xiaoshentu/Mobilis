"""Vibronic exciton spectra of molecular aggregates and crystals (Holstein Hamiltonian, one-particle approximation).

Basis |n, ṽ⟩: molecule n electronically excited with ṽ quanta of an effective mode (ħω0, Huang–Rhys factor S) in its
displaced excited-state potential, every other molecule in its vibrationless ground state (Spano, Acc. Chem. Res. 43,
429 (2010)). H = Σ (E00 + ṽ ω0 + ε_n) |nṽ⟩⟨nṽ| + Σ_{n≠m} J_nm ⟨ṽ|0⟩⟨0|ṽ′⟩ |nṽ⟩⟨mṽ′|.

  absorption   A(E) ∝ E Σ_α |Σ_nṽ c^α_nṽ ⟨ṽ|0⟩ μ_n|² Γ(E − E_α)
  emission     I(E) ∝ E³ Σ_α p_α [ |Σ_nṽ c^α_nṽ ⟨0|ṽ⟩ μ_n|² Γ(E − E_α)                      (0–0, coherent)
                                   + Σ_{ν≥1} Σ_n |Σ_ṽ c^α_nṽ ⟨ν|ṽ⟩|² |μ_n|² Γ(E − E_α + ν ω0) ]   (0–ν)
  p_α: Boltzmann weights of the emitting states (thermalized excitons).

Sites can be diluted (fraction c of emitters on the lattice, e.g. a doped film or a mixed crystal) and given static
site-energy disorder σ_E or dynamic coupling disorder (σ_V per pair from MD, sampled per realization). The isotropic
spectra average over the three Cartesian polarizations.
"""
import math

import numpy as np

KB = 8.617333262e-5


def fc_overlap(S, vmax):
    """⟨ν|ṽ⟩ for ν, ṽ = 0..vmax of two displaced oscillators with Huang–Rhys factor S (ground ν, excited ṽ)."""
    from scipy.special import eval_genlaguerre
    out = np.zeros((vmax + 1, vmax + 1))
    for n in range(vmax + 1):
        for m in range(vmax + 1):
            a, b = min(n, m), max(n, m)
            val = math.sqrt(math.factorial(a) / math.factorial(b)) * math.exp(-S / 2) * S ** ((b - a) / 2) * \
                eval_genlaguerre(a, b - a, S)
            out[n, m] = val * ((-1) ** (n - m) if n > m else 1)     # ⟨0|ṽ⟩ ≥ 0
    return out


def effective_mode(pair, cut_cm=800.0, T=300.0):
    """Effective high-frequency mode (ħω0 eV, S) of the vibronic progression and the low-frequency reorganization
    energy (eV) of a Pair (modes above / below cut_cm), with the Gaussian width it produces at T:
    σ² = Σ_low S_k ω_k² coth(ω_k/2kT)."""
    from .tvcf import CM_EV
    w = pair.w_f
    S = pair.huang_rhys_f()
    hi = w >= cut_cm * CM_EV
    lam_hi = float((S[hi] * w[hi]).sum())
    S_hi = float(S[hi].sum())
    w0 = lam_hi / S_hi if S_hi > 0 else 0.17
    lo = ~hi
    coth = 1 / np.tanh(w[lo] / (2 * KB * T)) if T > 0 else np.ones(lo.sum())
    sig = float(np.sqrt((S[lo] * w[lo] ** 2 * coth).sum()))
    return {"omega_eV": w0, "S": S_hi, "lambda_low_eV": float((S[lo] * w[lo]).sum()), "sigma_low_eV": sig}


class Aggregate:
    """Sites at positions R (Å) with transition-dipole unit vectors u, couplings J (meV, symmetric matrix)."""

    def __init__(self, J_meV, u, e00, omega, S, vmax=4):
        self.J = np.asarray(J_meV, float) / 1000.0
        self.u = np.asarray(u, float).reshape(len(self.J), 3)
        self.e00, self.w, self.S, self.vmax = float(e00), float(omega), float(S), int(vmax)
        self.fc = fc_overlap(self.S, self.vmax)

    def spectra(self, E, sigma=0.02, T=300.0, occupied=None, eps=None, n_emit=None):
        n = len(self.J)
        occ = np.ones(n, bool) if occupied is None else np.asarray(occupied, bool)
        idx = np.where(occ)[0]
        m = len(idx)
        nv = self.vmax + 1
        f0 = self.fc[0]                                 # ⟨0|ṽ⟩
        H = np.zeros((m * nv, m * nv))
        eps = np.zeros(n) if eps is None else np.asarray(eps, float)
        for a, i in enumerate(idx):
            for v in range(nv):
                H[a * nv + v, a * nv + v] = self.e00 + v * self.w + eps[i]
        Jm = self.J[np.ix_(idx, idx)]
        H += np.kron(Jm, np.outer(f0, f0)) * (1 - np.kron(np.eye(m), np.ones((nv, nv))))
        Eα, C = np.linalg.eigh(H)
        C = C.reshape(m, nv, -1)                        # c[a, ṽ, α]
        u = self.u[idx]
        # absorption: amplitude vector Σ_aṽ c ⟨ṽ|0⟩ u_a
        amp = np.einsum("avk,v,ax->kx", C, f0, u)
        osc = (amp ** 2).sum(1)
        gauss = lambda x: np.exp(-0.5 * (x / sigma) ** 2) / (sigma * math.sqrt(2 * math.pi))  # noqa: E731
        A = E * (osc[None, :] * gauss(E[:, None] - Eα[None, :])).sum(1)
        # emission from thermalized low states
        kT = KB * T
        ne = n_emit or min(len(Eα), 60)
        p = np.exp(-(Eα[:ne] - Eα[0]) / kT) if T > 0 else np.eye(ne)[0]
        p /= p.sum()
        I = np.zeros_like(E)
        i00 = (osc[:ne] * p).sum()
        I += (gauss(E[:, None] - Eα[None, :ne]) * (p * osc[:ne])[None, :]).sum(1)
        i0nu = []
        for nu in range(1, nv):
            w_nu = np.einsum("avk,v->ak", C[:, :, :ne], self.fc[nu]) ** 2       # |Σ_ṽ c ⟨ν|ṽ⟩|² per site
            s = (w_nu * (u ** 2).sum(1)[:, None]).sum(0)                         # × |μ_a|²
            I += (gauss(E[:, None] - Eα[None, :ne] + nu * self.w) * (p * s)[None, :]).sum(1)
            i0nu.append(float((p * s).sum()))
        I *= E ** 3
        return {"E": E, "absorption": A, "emission": I, "I00": float(i00), "I0nu": i0nu, "E_exc": Eα,
                "n_sites": m}

    def monomer_reference(self, E, sigma=0.02, T=300.0):
        one = Aggregate(np.zeros((1, 1)), [1.0, 0.0, 0.0], self.e00, self.w, self.S, self.vmax)
        return one.spectra(E, sigma, T)


def crystal_aggregate(ceds, Y, q, supercell=(4, 4, 2), screening=1.0, r_max=25.0, md_stats=None, rng=None):
    """Sites of a periodic supercell of the crystal with TrESP couplings (meV) under minimum-image wrapping; with
    md_stats {(i, j, cell): {"mean", "std"}} the contact couplings are drawn from N(mean, std) (dynamic disorder,
    one realization). Returns (J, u, positions)."""
    from .exciton import crystal_molecules, lattice_couplings
    mols = crystal_molecules(ceds)
    lat = np.asarray(ceds.crys["lattice"], float)
    nm = len(mols)
    sc = tuple(int(x) for x in supercell)
    cells = [(a, b, c) for a in range(sc[0]) for b in range(sc[1]) for c in range(sc[2])]
    index = {(cl, k): s * nm + k for s, cl in enumerate(cells) for k in range(nm)}
    N = len(cells) * nm
    J = np.zeros((N, N))
    mu_mol = q @ Y                                                        # molecular frame transition dipole
    u = np.zeros((N, 3))
    pos = np.zeros((N, 3))
    for (cl, k), s in index.items():
        R, c = mols[k]
        v = R @ mu_mol
        u[s] = v / max(np.linalg.norm(v), 1e-12)
        pos[s] = c + np.array(cl) @ lat
    rows = lattice_couplings(ceds, Y, q, screening, r_max)
    rng = rng or np.random.default_rng()
    for r in rows:
        Vm = r["V"]
        if md_stats is not None:
            st = md_stats.get((r["i"], r["j"], tuple(r["cell"])))
            if st is not None:
                Vm = None
        for cl in cells:
            tgt = tuple((np.array(cl) + np.array(r["cell"])) % np.array(sc))
            a, b = index[(cl, r["i"])], index[(tgt, r["j"])]
            if a == b:
                continue
            if Vm is None:
                st = md_stats[(r["i"], r["j"], tuple(r["cell"]))]
                val = rng.normal(st["mean"], st["std"])
            else:
                val = Vm
            J[a, b] += val
    J = 0.5 * (J + J.T)
    return J, u, pos


def width_metrics(E, I):
    from .spectra import summarize
    return summarize(E, I)
