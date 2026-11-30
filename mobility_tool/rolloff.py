"""Efficiency roll-off of a TADF OLED: steady-state exciton kinetics with bimolecular quenching.

    dS/dt = ¼ G − (F k_r + k_nrS + k_ISC) S + k_RISC T − k_ST S T
    dT/dt = ¾ G + k_ISC S − (k_RISC + k_nrT) T − k_TT T²
    G = J / (e d)   excitons per volume and time (recombination zone of width d),  EQE ∝ F k_r S / G

k_TT: triplet–triplet annihilation (T + T → T + S0, loss of one triplet), k_ST: singlet–triplet annihilation
(S + T → S0 + T). Typical values for doped TADF films are 10⁻¹³–10⁻¹¹ cm³ s⁻¹ (Masui, Nakanotani, Adachi, Org.
Electron. 14, 2721 (2013)); they are parameters here and can be fitted to measured EQE(J) points. The intrinsic
figure of merit is the steady-state triplet density per unit generation at low current, tau_T_s = T/G: a short
τ_T (fast RISC) gives a small roll-off.
"""
import numpy as np

E_CHARGE = 1.602176634e-19


def steady_state(G, k, F=1.0, k_tt=1e-12, k_st=1e-11):
    """S, T (cm⁻³) at generation G (cm⁻³ s⁻¹). k: {k_r, k_nrS, k_isc, k_risc, k_nrT}."""
    kS = F * k["k_r"] + k.get("k_nrS", 0.0) + k.get("k_isc", 0.0)
    kT = k.get("k_risc", 0.0) + k.get("k_nrT", 0.0)
    kisc, krisc = k.get("k_isc", 0.0), k.get("k_risc", 0.0)

    def S_of(T):
        return (0.25 * G + krisc * T) / (kS + k_st * T)

    def f(T):
        return 0.75 * G + kisc * S_of(T) - kT * T - k_tt * T * T
    lo, hi = 0.0, G / max(kT, 1e-30) + 1.0
    while f(hi) > 0:
        hi *= 2
    for _ in range(200):
        mid = 0.5 * (lo + hi)
        if f(mid) > 0:
            lo = mid
        else:
            hi = mid
    T = 0.5 * (lo + hi)
    return S_of(T), T


def curve(k, J_mA=None, d_nm=20.0, F=1.0, k_tt=1e-12, k_st=1e-11):
    """Relative EQE(J) = η(J)/η(0), with S, T densities. J in mA cm⁻²."""
    J = np.logspace(-3, 3, 61) if J_mA is None else np.asarray(J_mA, float)
    kr = F * k["k_r"]
    G0 = 1e10                                               # low-density limit
    S0, _ = steady_state(G0, k, F, 0.0, 0.0)
    eta0 = kr * S0 / G0
    out = {"J_mA_cm2": J, "rel": [], "S": [], "T": []}
    for j in J:
        G = j * 1e-3 / (E_CHARGE * d_nm * 1e-7)
        S, T = steady_state(G, k, F, k_tt, k_st)
        out["rel"].append(kr * S / G / eta0)
        out["S"].append(S)
        out["T"].append(T)
    for key in ("rel", "S", "T"):
        out[key] = np.array(out[key])
    out["eta_exc0"] = float(eta0)
    _, Tl = steady_state(G0, k, F, 0.0, 0.0)
    out["tau_T_s"] = float(Tl / G0)
    return out


def j_at(c, level):
    """Current density where EQE has dropped to `level` × EQE(0) (log interpolation); None if not reached."""
    rel, J = c["rel"], c["J_mA_cm2"]
    below = np.where(rel < level)[0]
    if not len(below):
        return None
    i = below[0]
    if i == 0:
        return float(J[0])
    x0, x1 = np.log10(J[i - 1]), np.log10(J[i])
    return float(10 ** (x0 + (rel[i - 1] - level) / (rel[i - 1] - rel[i]) * (x1 - x0)))


def fit(k, J_exp, rel_exp, d_nm=20.0, F=1.0, ratio_st=10.0):
    """k_TT (with k_ST = ratio_st · k_TT) that reproduces measured relative EQE points (least squares in rel)."""
    J_exp, rel_exp = np.asarray(J_exp, float), np.asarray(rel_exp, float)
    best = None
    for lg in np.linspace(-15, -9, 121):
        ktt = 10 ** lg
        c = curve(k, J_exp, d_nm, F, ktt, ratio_st * ktt)
        err = float(((c["rel"] - rel_exp) ** 2).sum())
        if best is None or err < best[0]:
            best = (err, ktt)
    return {"k_tt": best[1], "k_st": ratio_st * best[1], "rms": float(np.sqrt(best[0] / len(J_exp)))}
