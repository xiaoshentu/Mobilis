"""Charge transport in an amorphous / doped film from computed site energies (site-disorder _sites.csv) and
couplings (film-couplings _pairs.csv): hopping rates (Marcus–Levich–Jortner, Marcus, Miller–Abrahams), the exact
zero-field mobility of the periodic network and kinetic Monte Carlo with an electric field.

Site energy of a carrier on molecule i (eV, energy of the system with the carrier on i):
    hole      ε_i = IP_gas(res_i) + ΔE_i(cation)          ΔE: energy change in the film (site-disorder)
    electron  ε_i = −EA_gas(res_i) + ΔE_i(anion)
Only differences enter; the gas-phase values are needed when hosts and guests are mixed.
Hop i → j:  ΔG_ij = ε_j − ε_i − q F·r_ij   (q = +1 hole, −1 electron)
    MLJ     k = (2π/ħ) J² (4πλ_out k_BT)^−½ Σ_n w_n exp[−(ΔG + nħω + λ_out)²/(4λ_out k_BT)],  n = −N … N,
            w_n = e^(−S(2ν̄+1)) I_n(2S√(ν̄(ν̄+1))) ((ν̄+1)/ν̄)^(n/2),  S = λ_int/ħω,  ν̄ = 1/(e^(ħω/kT) − 1)
            (finite temperature; reduces to Σ_n≥0 e^−S Sⁿ/n! … for ν̄ → 0 and obeys detailed balance)
    Marcus  k = (2π/ħ) J² (4πλ k_BT)^−½ exp[−(ΔG + λ)²/(4λ k_BT)],  λ = λ_int + λ_out
    Miller–Abrahams  k = k_Marcus(ΔG = 0) · min(1, e^−ΔG/k_BT)
    mlj0    the T = 0 Jortner form (n ≥ 0, Poisson weights e^−S Sⁿ/n!): violates detailed balance; comparison only
    mlj2    MLJ with separate neutral and charged vibrational frequencies of each species (λ1 ≠ λ2 of the four-point
            method, --lam-split): forward λ1_i + λ2_j and backward λ1_j + λ2_i differ for unlike molecules; exact
            Franck–Condon sums, detailed balance with the site energies (ratemlj2.py)
    λ_int of a pair = (λ_i + λ_j)/2 (λ of each species: the reorganization energy of the self-exchange).
Couplings of several frames: J² averaged over the frames per pair (absent in a frame → 0); energies averaged per
molecule (static disorder; the dynamic part averages out during a hop) — or every frame on its own.

Exact zero-field mobility (single carrier, periodic in x, y): for rates that obey detailed balance (mlj, marcus,
miller) the walk is reversible with π_i ∝ e^−ε_i/kT;
homogenization gives D = ½ Σ_i π_i Σ_j k_ij u_ij u_ijᵀ, u_ij = r_ij + χ_j − χ_i, with the corrector χ from
Σ_j π_i k_ij (r_ij + χ_j − χ_i) = 0 (a symmetric graph-Laplacian system). μ = D/k_BT. Free of statistical noise; z is
not periodic (slab), so only the in-plane components are meaningful.
Rates without detailed balance (mlj0) have neither a Boltzmann occupation nor a symmetric π_i k_ij, and a periodic
network can even drift without a field. Their zero-field mobility is the linear response of the stationary master
equation, μ_ab = q ∂v_a/∂F_b at F = 0 (central difference; v(0) ≠ 0 is reported as the drift without field), and
the field-dependent mobility is q (v(F) − v(0))·F̂/|F|. exact_mobility refuses such rates (v1.71.2; before it
symmetrized them and returned nearly the mlj value).

μ(T): the same exact solution at several temperatures for the frozen film (static energies, ⟨J²⟩, λ_out of the MD
temperature), fitted like experimental data: GDM ln μ = ln μ∞ − (2σ/3kT)², correlated disorder (3σ/5kT)², Arrhenius.
"""
import csv
import json
from math import factorial

import numpy as np

from .mobility import HBAR_EVS, KB_EV

CARRIERS = ("hole", "electron")
STATE = {"hole": "cation", "electron": "anion"}
REVERSIBLE = ("mlj", "mlj2", "marcus", "miller")   # rate models that obey detailed balance


# ---------------------------------------------------------------------------------------------- rates
def rate(J2, dG, lam_int, lam_out, T, model="mlj", hw=0.2, nmax=30):
    """Hopping rate (s⁻¹); arrays broadcast. J2: ⟨J²⟩ (eV²)."""
    if model in {"mlj", "mlj0"} and (np.ndim(hw) or np.ndim(T)):
        # Keep the vectorized API for heterogeneous mode energies / temperatures.
        arrays = np.broadcast_arrays(J2, dG, lam_int, lam_out, T, hw)
        result = np.empty(arrays[0].shape)
        for temp, quantum in np.unique(np.stack(arrays[-2:], axis=-1).reshape(-1, 2), axis=0):
            if not np.isfinite([temp, quantum]).all():
                raise ValueError("MLJ: T > 0, hw > 0")
            mask = (arrays[4] == temp) & (arrays[5] == quantum)
            result[mask] = rate(*(x[mask] for x in arrays[:4]), temp, model, quantum, nmax)
        return result
    if (not np.all(np.isfinite(T)) or np.any(np.asarray(T) <= 0)
            or (model in {"mlj", "mlj0"} and (not np.isfinite(hw) or hw <= 0))):
        raise ValueError("MLJ: T > 0, hw > 0")
    kt = KB_EV * T
    pre = 2 * np.pi / HBAR_EVS * J2
    if model == "marcus" or model == "miller":
        lam = lam_int + lam_out
        if model == "marcus":
            return pre / np.sqrt(4 * np.pi * lam * kt) * np.exp(-(dG + lam) ** 2 / (4 * lam * kt))
        k0 = pre / np.sqrt(4 * np.pi * lam * kt) * np.exp(-lam / (4 * kt))
        return k0 * np.where(dG > 0, np.exp(-np.maximum(dG, 0) / kt), 1.0)
    if model == "mlj0":
        # T = 0 Jortner (emission only, Poisson weights): common in the literature, kept for comparison only —
        # it violates detailed balance (uphill hops cannot absorb a quantum)
        lo = np.maximum(lam_out, 1e-4)
        S = lam_int / hw
        tot = 0.0
        for n in range(nmax + 1):
            tot = tot + np.exp(-S) * S ** n / factorial(n) * np.exp(-(dG + n * hw + lo) ** 2 / (4 * lo * kt))
        return pre / np.sqrt(4 * np.pi * lo * kt) * tot
    if model != "mlj":
        raise ValueError("rate model: mlj, mlj0, marcus or miller")
    # Jortner at finite temperature: the quantum mode absorbs as well as emits (Bose occupation ν̄), so that
    # k(ΔG)/k(−ΔG) = e^(−ΔG/kT) holds exactly. The common T = 0 form (n ≥ 0 only) misses the uphill channels that
    # absorb a thermal quantum and breaks detailed balance (wrong occupation of traps).
    from scipy.special import ive, hyp0f1, gammaln
    lo = np.maximum(lam_out, 1e-4)
    S = lam_int / hw
    nb = np.exp(-hw / kt) / (-np.expm1(-hw / kt))
    z = 2 * S * np.sqrt(nb * (nb + 1))
    tot = 0.0
    for n in range(-nmax, nmax + 1):
        # e^(−S(2ν̄+1)) I_n(z) = ive(n, z) e^(z − S(2ν̄+1)); ((ν̄+1)/ν̄)^(n/2) = e^(n ħω/2kT)
        # Cold limit: I_m(2√ab) (a/b)^(m/2) = a^m 0F1(m+1; ab) / m!.
        # This cancels the divergent Boltzmann factor before evaluation.
        if hw / kt > 10:
            m = abs(n)
            a = S * (nb + 1 if n >= 0 else nb)
            w = np.exp(-S * (2 * nb + 1) - gammaln(m + 1)) * a**m * hyp0f1(m + 1, (z / 2)**2)
        else:
            w = ive(n, z) * np.exp(z - S * (2 * nb + 1) + n * hw / (2 * kt))
        tot = tot + w * np.exp(-(dG + n * hw + lo) ** 2 / (4 * lo * kt))
    result = pre / np.sqrt(4 * np.pi * lo * kt) * tot
    if not np.all(np.isfinite(result)):
        raise ValueError("MLJ: nonfinite rates")
    return result


# ---------------------------------------------------------------------------------------------- input
def read_sites(path):
    with open(path, encoding="utf-8-sig") as stream:
        rows = list(csv.DictReader(stream))
    if not rows:
        raise ValueError(f"{path}: empty")
    out = []
    for r in rows:
        d = {"frame": int(r["frame"]), "res": r["res"], "mol": int(r["mol"]),
             "pos": np.array([float(r["x_A"]), float(r["y_A"]), float(r["z_A"])])}
        for st in ("cation", "anion", "S1", "T1"):
            v = r.get(f"E_{st}_eV", "")
            if str(v).strip():
                d[st] = float(v)
        out.append(d)
    return out


def build_network(sites, pairs, carrier, gas=None, frames="average", frame=None, trim=0.0):
    """Sites and edges of one carrier. frames: "average" (⟨ε⟩ per molecule, ⟨J²⟩ per pair over all frames, positions
    and vectors of the first appearance) or "single" (only `frame`). gas: {res: {"IP": .., "EA": ..}}.
    trim: drop molecules within trim Å of the top / bottom of the film (surface sites).
    Returns dict(res, eps, pos, edges i, j, r (3), J2, n_frames, dropped)."""
    st = STATE[carrier]
    fr_all = sorted({s["frame"] for s in sites})
    use = fr_all if frames == "average" else [fr_all[0] if frame is None else frame]
    S = [s for s in sites if s["frame"] in use and st in s]
    if not S:
        raise ValueError(f"no {st} site energies in the sites CSV (site-disorder --states {st})")
    res_set = sorted({s["res"] for s in S})
    if len(res_set) > 1:
        miss = [r for r in res_set if not gas or r not in gas or ("IP" if carrier == "hole" else "EA") not in gas[r]]
        if miss:
            raise ValueError(f"several species ({', '.join(res_set)}): give the gas-phase "
                             f"{'IP' if carrier == 'hole' else 'EA'} of {', '.join(miss)} (--gas RES:IP=..,EA=..)")
    by = {}
    for s in S:
        by.setdefault(s["mol"], []).append(s)
    mols = sorted(by)
    idx = {m: k for k, m in enumerate(mols)}
    res = [by[m][0]["res"] for m in mols]
    pos = np.array([by[m][0]["pos"] for m in mols])
    eps = np.array([np.mean([x[st] for x in by[m]]) for m in mols])
    if len(res_set) > 1:
        off = np.array([gas[r]["IP"] if carrier == "hole" else -gas[r]["EA"] for r in res])
        eps = eps + off
    keep = np.ones(len(mols), bool)
    if trim > 0:
        z = pos[:, 2]
        keep = (z > z.min() + trim) & (z < z.max() - trim)
    P = [p for p in pairs if p["frame"] in use]
    J2, vec = {}, {}
    for p in P:
        k = p["key"]
        J2[k] = J2.get(k, 0.0) + p[f"J_{carrier}"] ** 2
        vec.setdefault(k, (p["i"], p["j"], np.array([p["dx"], p["dy"], p["dz"]])))
    ii, jj, rr, jj2 = [], [], [], []
    dropped = 0
    for k, (i, j, v) in vec.items():
        if i not in idx or j not in idx:
            dropped += 1
            continue
        a, b = idx[i], idx[j]
        if not (keep[a] and keep[b]):
            continue
        ii.append(a)
        jj.append(b)
        rr.append(v)
        jj2.append(J2[k] / len(use))
    sel = np.where(keep)[0]
    # z-periodic network: a hop vector differs from the difference of the two centroids by a z period
    zper = False
    if rr:
        dz = np.array(rr)[:, 2] - (pos[np.array(jj, int), 2] - pos[np.array(ii, int), 2])
        zper = bool(np.any(np.abs(dz) > 3.0))
    remap = -np.ones(len(mols), int)
    remap[sel] = np.arange(len(sel))
    return {"res": [res[k] for k in sel], "eps": eps[sel], "pos": pos[sel], "mol": [mols[k] for k in sel],
            "i": remap[np.array(ii, int)], "j": remap[np.array(jj, int)], "r": np.array(rr).reshape(-1, 3),
            "J2": np.array(jj2), "n_frames": len(use), "dropped_pairs": dropped, "carrier": carrier,
            "trimmed": int((~keep).sum()), "z_periodic": zper}


def _species_params(lam, res, hw):
    """λ per site: lam is a number, {res: λ_int} or {res: {"q": λ_quantum, "cl": λ_classical, "hw": ħω}} (film-lambda).
    Returns arrays (λ_q, λ_cl, ħω) per site."""
    lq, lc, w = [], [], []
    for r in res:
        v = lam[r] if isinstance(lam, dict) else lam
        if isinstance(v, dict):
            lq.append(v["q"])
            lc.append(v.get("cl", 0.0))
            w.append(v.get("hw", hw))
        else:
            lq.append(v)
            lc.append(0.0)
            w.append(hw)
    return np.array(lq, float), np.array(lc, float), np.array(w, float)


def edge_rates(net, lam, lam_out, T, model="mlj", hw=0.2, field=(0, 0, 0)):
    """Directed edges (both directions) with rates. lam: see _species_params; a pair takes the mean of its two
    molecules. MLJ: λ_q in the quantum mode ħω, λ_cl + λ_out classical; Marcus / Miller–Abrahams: λ = sum of all.
    field in V/cm. mlj2: separate neutral / charged frequencies per species (ratemlj2.py)."""
    if model == "mlj2":
        from .ratemlj2 import edge_rates as _mlj2_rates
        return _mlj2_rates(net, lam, lam_out, T, hw, field)
    q = 1.0 if net["carrier"] == "hole" else -1.0
    F = np.asarray(field, float) * 1e-8
    lq, lc, w = _species_params(lam, net["res"], hw)
    i = np.concatenate([net["i"], net["j"]])
    j = np.concatenate([net["j"], net["i"]])
    r = np.concatenate([net["r"], -net["r"]])
    J2 = np.concatenate([net["J2"], net["J2"]])
    dG = net["eps"][j] - net["eps"][i] - q * (r @ F)
    pq, pc, pw = 0.5 * (lq[i] + lq[j]), 0.5 * (lc[i] + lc[j]), 0.5 * (w[i] + w[j])
    if model in ("mlj", "mlj0"):
        if np.ptp(pw) == 0:
            k = rate(J2, dG, pq, pc + lam_out, T, model, float(pw[0]) if len(pw) else hw)
        else:
            k = np.empty(len(dG))
            for val in np.unique(pw):
                m = pw == val
                k[m] = rate(J2[m], dG[m], pq[m], pc[m] + lam_out, T, model, float(val))
    else:
        k = rate(J2, dG, pq + pc, lam_out, T, model, hw)
    ok = k > 0
    return i[ok], j[ok], r[ok], k[ok]


# ---------------------------------------------------------------------------------------------- exact zero field
def detailed_balance_error(net, i, j, k, T):
    """Largest relative asymmetry |π_i k_ij − π_j k_ji| / max of the two over the edges (π Boltzmann); 0 for rates
    that obey detailed balance, 1 for an edge without its reverse. Edges with a negligible flux (below 10⁻¹² of the
    largest) are ignored, so that underflowing uphill rates do not count."""
    from scipy.sparse import coo_matrix, csr_matrix
    n = len(net["eps"])
    e = net["eps"]
    w = np.exp(-(e - e.min()) / (KB_EV * T))
    pi = w / w.sum()
    A = csr_matrix(coo_matrix((pi[i] * k, (i, j)), shape=(n, n)))
    B = A.T.tocsr()
    a = np.asarray(A[i, j]).ravel()
    b = np.asarray(B[i, j]).ravel()
    if not len(a):
        return 0.0
    den = np.maximum(a, b)
    use = den > 1e-12 * den.max()                     # edges whose flux underflows on both sides do not count
    return float(np.max(np.abs(a - b)[use] / den[use]))


ITERATIVE_MIN = 1500      # sites: larger networks use the preconditioned iterative solver


def _solve_large(S, b, tol=1e-10):
    """Solve S x = b (one or several right-hand sides; rows and columns already scaled to a unit diagonal) with
    ILU-preconditioned GMRES. Returns None when the factorization fails or the residual stays above 10·tol, so that
    the caller falls back to the direct solver. For three-dimensional networks the direct factorization fills in
    strongly (minutes to hours above 10⁴ sites); this takes seconds."""
    from scipy.sparse.linalg import LinearOperator, gmres, spilu
    S = S.tocsc()
    try:
        ilu = spilu(S, drop_tol=1e-3, fill_factor=8)
    except (RuntimeError, MemoryError, ValueError):
        return None
    B = b.reshape(len(b), -1)
    X = np.zeros_like(B)
    M = LinearOperator(S.shape, ilu.solve)
    for c in range(B.shape[1]):
        nb = np.linalg.norm(B[:, c])
        if nb == 0:
            continue
        x, _ = gmres(S, B[:, c], rtol=tol, atol=0.0, restart=80, maxiter=20, M=M)
        if not np.isfinite(x).all() or np.linalg.norm(S @ x - B[:, c]) > 10 * tol * nb:
            return None
        X[:, c] = x
    return X.reshape(b.shape)


def exact_mobility(net, i, j, r, k, T, check=True):
    """Zero-field mobility tensor (cm²/Vs) of the periodic network, exact for a single carrier (see module doc).
    Only for rates with detailed balance: others raise ValueError (use linear_response_mobility)."""
    from scipy.sparse import coo_matrix, csr_matrix
    from scipy.sparse.csgraph import connected_components
    from scipy.sparse.linalg import spsolve
    if check:
        err = detailed_balance_error(net, i, j, k, T)
        if err > 1e-6:
            raise ValueError(f"the rates violate detailed balance (largest asymmetry of π_i k_ij {err:.1e}): the "
                             "homogenization solution does not apply; use linear_response_mobility (rate mlj0)")
    n = len(net["eps"])
    kt = KB_EV * T
    e = net["eps"]
    w = np.exp(-(e - e.min()) / kt)
    pi = w / w.sum()
    A = csr_matrix(coo_matrix((pi[i] * k, (i, j)), shape=(n, n)))          # symmetric by detailed balance
    A = 0.5 * (A + A.T)
    b = np.zeros((n, 3))
    np.add.at(b, i, (pi[i] * k)[:, None] * r)
    deg = np.asarray(A.sum(1)).ravel()
    ncomp, lab = connected_components(A, directed=False)
    chi = np.zeros((n, 3))
    for c in range(ncomp):
        mem = np.where(lab == c)[0]
        if len(mem) < 2:
            continue
        sub = A[mem][:, mem]
        L = (coo_matrix((deg[mem], (np.arange(len(mem)), np.arange(len(mem)))), shape=sub.shape) - sub).tocsr()
        # fix χ of one site per component (gauge); scale rows for conditioning
        keep = np.arange(1, len(mem))
        Lr = L[keep][:, keep]
        x = None
        if len(mem) > ITERATIVE_MIN:                                       # symmetric scaling to a unit diagonal
            from scipy.sparse import diags
            g = 1 / np.sqrt(Lr.diagonal())
            x = _solve_large(diags(g) @ Lr @ diags(g), g[:, None] * b[mem][keep])
            x = None if x is None else g[:, None] * x
        if x is None:
            x = spsolve(Lr.tocsc(), b[mem][keep])
        chi[mem[keep]] = np.asarray(x).reshape(-1, 3)
    u = (r + chi[j] - chi[i]) * 1e-8                                       # cm
    D = 0.5 * np.einsum("e,ea,eb->ab", pi[i] * k, u, u)
    mu = D / kt
    # carriers in finite (non-spanning) clusters contribute nothing; report the occupation of the largest cluster
    big = np.bincount(lab, weights=pi).max()
    return {"mu_tensor_cm2_Vs": mu, "mu_inplane": float((mu[0, 0] + mu[1, 1]) / 2), "D_tensor_cm2_s": D,
            "components": int(ncomp), "occupation_largest_cluster": float(big),
            "n_eff_sites": float(1 / np.sum(pi ** 2)), "eps_eq_eV": float(pi @ (e - e.mean()))}


def stationary_occupation(net, i, j, k, T=300.0):
    """Stationary occupation p of the master equation Σ_j (p_j k_ji − p_i k_ij) = 0 in each connected part, the
    parts weighted by their zero-field Boltzmann occupation (a carrier starting in equilibrium never leaves its
    part). Returns (p, number of parts, part label of each site)."""
    from scipy.sparse import coo_matrix, csr_matrix
    from scipy.sparse.csgraph import connected_components
    from scipy.sparse.linalg import spsolve
    n = len(net["eps"])
    A = csr_matrix(coo_matrix((np.ones(len(i)), (i, j)), shape=(n, n)))
    ncomp, lab = connected_components(A, directed=False)
    kt = KB_EV * T
    e = net["eps"]
    w0 = np.exp(-(e - e.min()) / kt)
    p = np.zeros(n)
    for c in range(ncomp):
        mem = np.where(lab == c)[0]
        wc = w0[mem].sum()
        if len(mem) == 1:
            p[mem] = wc
            continue
        loc = -np.ones(n, int)
        loc[mem] = np.arange(len(mem))
        m = (lab[i] == c)
        ii, jj, kk = loc[i[m]], loc[j[m]], k[m]
        nm = len(mem)
        out = np.bincount(ii, weights=kk, minlength=nm)
        if nm > ITERATIVE_MIN and out.min() > 0:
            # visits y = p·k_out: y_j = Σ_i y_i k_ij / k_out,i, with y of the most visited site fixed
            from scipy.sparse import identity
            P_ = csr_matrix(coo_matrix((kk / out[ii], (jj, ii)), shape=(nm, nm)))
            m0 = int(np.argmax(w0[mem] * out))
            keep = np.delete(np.arange(nm), m0)
            y = _solve_large((identity(nm, format="csr") - P_)[keep][:, keep],
                             np.asarray(P_[keep][:, [m0]].todense()).ravel())
            if y is not None:
                pc = np.empty(nm)
                pc[m0], pc[keep] = 1.0, y
                pc = np.maximum(pc, 0) / out
                p[mem] = wc * pc / pc.sum()
                continue
        Q = (csr_matrix(coo_matrix((kk, (jj, ii)), shape=(nm, nm)))
             - csr_matrix(coo_matrix((out, (np.arange(nm), np.arange(nm))), shape=(nm, nm)))).tolil()
        m0 = int(np.argmax(w0[mem]))
        Q[m0, :] = np.ones(nm)
        rhs = np.zeros(nm)
        rhs[m0] = 1.0
        pc = spsolve(Q.tocsc(), rhs)
        pc = np.maximum(np.real(pc), 0)
        p[mem] = wc * pc / pc.sum()
    p /= p.sum()
    return p, int(ncomp), lab


def drift_velocity(net, i, j, r, k, T=300.0):
    """Stationary drift velocity (cm/s, vector) for the given rates; zero without field for rates with detailed
    balance."""
    p, _, _ = stationary_occupation(net, i, j, k, T)
    return (p[i] * k) @ (r * 1e-8)


def steady_state_mobility(net, i, j, r, k, field, T=300.0, v0=None):
    """Exact mobility along the field from the stationary master equation of the periodic network (single carrier):
    Σ_j (p_j k_ji − p_i k_ij) = 0 in each connected part, Σ p = 1;  v = Σ_ij p_i k_ij r_ij,  μ = q (v − v0)·F̂/|F|.
    Any field strength; no noise. Disconnected parts (e.g. isolated stacks) are solved separately and weighted by
    their zero-field Boltzmann occupation. v0: drift without field (cm/s), to be subtracted for rates without
    detailed balance (drift_velocity with the zero-field rates); None = 0."""
    F = np.asarray(field, float)
    Fv = np.linalg.norm(F)
    if Fv == 0:
        raise ValueError("field must be non-zero (use exact_mobility at zero field)")
    p, ncomp, _ = stationary_occupation(net, i, j, k, T)
    q = 1.0 if net["carrier"] == "hole" else -1.0
    v = (p[i] * k) @ (r * 1e-8)                                              # cm/s
    dv = v - (np.zeros(3) if v0 is None else np.asarray(v0, float))
    return {"mu_field": float(q * dv @ (F / Fv) / Fv), "velocity_cm_s": v, "field_V_cm": float(Fv),
            "components": int(ncomp)}


def linear_response_mobility(net, lam, lam_out, T, model="mlj0", hw=0.2, dF=1e3):
    """Zero-field mobility tensor for any rates (needed for rates without detailed balance, mlj0): μ_ab =
    q [v_a(+dF b̂) − v_a(−dF b̂)] / 2dF from the stationary master equation (exact up to O(dF²)); b over x, y and z
    when the network is z-periodic. Same keys as exact_mobility plus the drift without field."""
    q = 1.0 if net["carrier"] == "hole" else -1.0
    i0, j0, r0, k0 = edge_rates(net, lam, lam_out, T, model, hw)
    p0, ncomp, lab = stationary_occupation(net, i0, j0, k0, T)
    v0 = (p0[i0] * k0) @ (r0 * 1e-8)
    mu = np.zeros((3, 3))
    axes = (0, 1, 2) if net.get("z_periodic") else (0, 1)
    for b in axes:
        vv = []
        for s_ in (1.0, -1.0):
            F = np.zeros(3)
            F[b] = s_ * dF
            ii, jj, rr, kk = edge_rates(net, lam, lam_out, T, model, hw, tuple(F))
            p, _, _ = stationary_occupation(net, ii, jj, kk, T)
            vv.append((p[ii] * kk) @ (rr * 1e-8))
        mu[:, b] = q * (vv[0] - vv[1]) / (2 * dF)
    e = net["eps"]
    big = float(np.bincount(lab, weights=p0).max())
    return {"mu_tensor_cm2_Vs": mu, "mu_inplane": float((mu[0, 0] + mu[1, 1]) / 2), "D_tensor_cm2_s": None,
            "components": ncomp, "occupation_largest_cluster": big, "n_eff_sites": float(1 / np.sum(p0 ** 2)),
            "eps_eq_eV": float(p0 @ (e - e.mean())), "zero_field_drift_cm_s": v0, "method": "linear response",
            "dF_V_cm": float(dF)}


def zero_field_mobility(net, lam, lam_out, T, model="mlj", hw=0.2):
    """exact_mobility for rates with detailed balance, linear_response_mobility otherwise."""
    if model in REVERSIBLE:
        out = exact_mobility(net, *edge_rates(net, lam, lam_out, T, model, hw), T)
        out["method"] = "homogenization"
        return out
    return linear_response_mobility(net, lam, lam_out, T, model, hw)


# ---------------------------------------------------------------------------------------------- KMC
def kmc(net, i, j, r, k, T, walkers=1000, hops=3000, seed=1, field=(0, 0, 0), n_record=30):
    """Fixed-time KMC (single carriers, no interaction). Start: Boltzmann distribution; burn-in of hops/5.
    Returns mobility from MSD (zero field, in-plane) and from the drift along the field."""
    from .kmc import _check_complete
    if walkers < 2 or hops < 1 or n_record < 4 or not np.isfinite(T) or T <= 0:
        raise ValueError("KMC: walkers >= 2, hops >= 1, n_record >= 4, T > 0")
    if not np.all(np.isfinite(k)) or np.any(k < 0) or not np.any(k > 0):
        raise ValueError("KMC: invalid rates")
    rng = np.random.default_rng(seed)
    n = len(net["eps"])
    kt = KB_EV * T
    order = np.argsort(i, kind="stable")
    i, j, r, k = i[order], j[order], r[order], k[order]
    start = np.searchsorted(i, np.arange(n + 1))
    ktot = np.bincount(i, weights=k, minlength=n)
    isolated = int((ktot <= 0).sum())
    cumk = np.cumsum(k)
    base = np.concatenate([[0.0], cumk])
    e = net["eps"]
    pe = np.exp(-(e - e.min()) / kt) * (ktot > 0)
    pe /= pe.sum()
    site = rng.choice(n, size=walkers, p=pe)

    def hop(s):
        u = rng.random(len(s)) * ktot[s] + base[start[s]]
        m = np.searchsorted(cumk, u, side="right")
        m = np.minimum(np.maximum(m, start[s]), start[s + 1] - 1)
        return m
    for _ in range(hops // 5):
        site = j[hop(site)]
    t_max = hops / float(pe @ ktot)
    t = np.zeros(walkers)
    pos = np.zeros((walkers, 3))
    active = np.ones(walkers, bool)
    tk = t_max * np.arange(1, n_record + 1) / n_record
    tk[-1] = t_max
    nb = min(10, walkers)
    blk = np.arange(walkers) % nb
    msd = np.zeros((nb, n_record, 3))
    nxt = np.zeros(walkers, int)
    visited = np.zeros(n, bool)
    visited[site] = True
    events = it = 0
    while active.any() and it < 50 * hops:
        it += 1
        a = np.where(active)[0]
        dt = -np.log(rng.random(len(a))) / ktot[site[a]]
        tn = t[a] + dt
        tt = np.minimum(tn, t_max)                     # checkpoints passed while the carrier waits at pos
        idx_ = a
        while True:
            ok = nxt[idx_] < n_record
            ok[ok] = tk[nxt[idx_[ok]]] <= tt[ok]
            if not ok.any():
                break
            idx_, tt = idx_[ok], tt[ok]
            np.add.at(msd, (blk[idx_], nxt[idx_]), pos[idx_] ** 2)
            nxt[idx_] += 1
        stop = tn > t_max
        active[a[stop]] = False
        go = a[~stop]
        events += len(go)
        m = hop(site[go])
        t[go] = tn[~stop]
        pos[go] += r[m]
        site[go] = j[m]
        visited[site[go]] = True
    _check_complete(active, nxt, n_record, events)
    t[:] = t_max
    rc = pos * 1e-8
    F = np.asarray(field, float)
    q = 1.0 if net["carrier"] == "hole" else -1.0
    cnt = np.bincount(blk, minlength=nb)[:, None]
    msd_b = msd[:, :, :2].sum(2) / cnt                     # in-plane MSD per block (Å²)
    out = {"t_max_s": t_max, "walkers": walkers, "hops_per_walker": hops, "actual_hops": events,
           "actual_hops_per_walker": events / walkers, "completed": True, "unfinished": 0, "visited_frac": float(visited.mean()),
           "isolated_sites": isolated, "msd_t_s": tk.tolist(), "msd_A2": (msd.sum(0) / walkers).tolist()}
    blocks = np.array_split(np.arange(walkers), nb)
    if np.linalg.norm(F) == 0:
        # slope of the in-plane MSD over the second half: excursions out of and back into traps give a bounded
        # offset that MSD/t only dilutes slowly
        h = n_record // 2
        sl = np.array([np.polyfit(tk[h:], m[h:], 1)[0] for m in msd_b]) * 1e-16 / 4 / kt
        mm = msd[:, :, :2].sum(axis=(0, 2)) / walkers
        out.update(mu_inplane=float(np.polyfit(tk[h:], mm[h:], 1)[0] * 1e-16 / 4 / kt),
                   mu_err=float(sl.std(ddof=1) / np.sqrt(nb)),
                   mu_msd_over_t=float(mm[-1] * 1e-16 / (4 * t_max) / kt))
    else:
        fh = F / np.linalg.norm(F)
        Fv = np.linalg.norm(F)
        v = q * (rc @ fh).mean() / t_max
        vb = [q * (rc[b] @ fh).mean() / t_max for b in blocks]
        out.update(mu_field=float(v / Fv), mu_err=float(np.std(vb, ddof=1) / np.sqrt(nb) / Fv), field_V_cm=float(Fv))
    return out


def solve(net, lam, lam_out, T, model="mlj", hw=0.2):
    """Exact zero-field mobility plus two ablations: no energetic disorder (ε = const per species) and energies
    shuffled within each species (same σ, no spatial correlation; mean of 5 shuffles)."""
    i, j, r, k = edge_rates(net, lam, lam_out, T, model, hw)
    out = zero_field_mobility(net, lam, lam_out, T, model, hw)
    out["z_periodic"] = bool(net.get("z_periodic"))
    if out["z_periodic"]:
        out["mu_zz"] = float(out["mu_tensor_cm2_Vs"][2][2])
        out["mu_isotropic"] = float(np.trace(out["mu_tensor_cm2_Vs"]) / 3)
    e0 = net["eps"].copy()
    res = np.array(net["res"])
    flat = e0.copy()
    for s_ in sorted(set(net["res"])):
        flat[res == s_] = e0[res == s_].mean()
    out["mu_no_energy_disorder"] = zero_field_mobility(dict(net, eps=flat), lam, lam_out, T, model, hw)["mu_inplane"]
    rng = np.random.default_rng(3)
    sh = []
    for _ in range(5):
        e = e0.copy()
        for s_ in sorted(set(net["res"])):
            m = np.where(res == s_)[0]
            e[m] = rng.permutation(e0[m])
        n2 = dict(net, eps=e)
        sh.append(zero_field_mobility(n2, lam, lam_out, T, model, hw)["mu_inplane"])
    out["mu_shuffled"] = float(np.exp(np.mean(np.log(np.maximum(sh, 1e-300)))))
    out["mu_shuffled_range"] = [float(min(sh)), float(max(sh))]
    kt = KB_EV * T
    w = np.exp(-(e0 - e0.min()) / kt)
    w /= w.sum()
    out["occupation_by_res"] = {s_: float(w[res == s_].sum()) for s_ in sorted(set(net["res"]))}
    counts = {s: int((res == s).sum()) for s in sorted(set(net["res"]))}
    host = max(counts, key=counts.get)
    out["majority_species"] = [s for s in counts if counts[s] == counts[host]]
    out["sigma_by_res_eV"] = {s: float(e0[res == s].std(ddof=1)) if counts[s] > 1 else None for s in counts}
    out["sigma_eV"] = out["sigma_by_res_eV"][host] if counts[host] > 1 else 0.0
    out["sigma_res"] = host
    out["eps_eq_gaussian_eV"] = -out["sigma_eV"] ** 2 / kt
    out["edges"] = int(len(net["i"]))
    out["sites"] = int(len(e0))
    out["mean_rate_s"] = float(np.mean(k)) if len(k) else 0.0
    return out, (i, j, r, k)


# ---------------------------------------------------------------------------------------------- μ(T)
def temperature_scan(net, lam, lam_out, temps, model="mlj", hw=0.2):
    """Exact zero-field mobility at each temperature. The film is frozen: static site energies, ⟨J²⟩ and λ_out are
    those of the MD temperature (λ_out = ⟨δΔE²⟩/2kT is temperature independent for classical fluctuations); only the
    rates and the Boltzmann occupation change."""
    rows = []
    for T in temps:
        m = zero_field_mobility(net, lam, lam_out, T, model, hw)
        row = {"T": float(T), "mu_inplane": m["mu_inplane"], "n_eff_sites": m["n_eff_sites"],
               "eps_eq_eV": m["eps_eq_eV"], "occupation_largest_cluster": m["occupation_largest_cluster"]}
        if net.get("z_periodic"):
            row["mu_zz"] = float(m["mu_tensor_cm2_Vs"][2][2])
        rows.append(row)
    return rows


ND_TEMPS = tuple(range(300, 1001, 50))


def nondispersive_extrapolation(net, lam, lam_out, targets, model="mlj", hw=0.2, temps=ND_TEMPS, n_min=20.0,
                                n_fit=5):
    """Mobility of the non-dispersive (large-system) limit from a small film, as in Lukyanov and Andrienko (Phys. Rev. B
    82, 193202, 2010) and Mondal et al. (Chem. Phys. Rev. 2, 031304, 2021): the exact zero-field mobility of the frozen
    film is computed at raised temperatures, the lowest n_fit temperatures at which at least n_min sites are
    effectively occupied (the carrier samples the density of states, not a few deep sites of the cell) are fitted with
    ln μ = a − (2σ/3kT)², and the fit is extrapolated to the target temperatures. Returns a dict; "ok" is False when
    fewer than three temperatures qualify."""
    rows = temperature_scan(net, lam, lam_out, temps, model, hw)
    out = {"n_min": float(n_min), "temps_scanned": [float(t) for t in temps],
           "scan": [{k: x[k] for k in ("T", "mu_inplane", "n_eff_sites") if k in x} | (
               {"mu_zz": x["mu_zz"]} if "mu_zz" in x else {}) for x in rows]}
    good = sorted((x for x in rows if x["n_eff_sites"] >= n_min and x["mu_inplane"] > 0), key=lambda x: x["T"])
    if len(good) < 3:
        out["ok"] = False
        return out
    use = good[:n_fit]
    T = np.array([x["T"] for x in use])
    b2 = (1 / (KB_EV * T)) ** 2
    out.update({"ok": True, "T_fit": [float(t) for t in T], "n_eff_fit": [float(x["n_eff_sites"]) for x in use]})
    for key in ("mu_inplane", "mu_zz"):
        if not all(key in x and x[key] > 0 for x in use):
            continue
        y = np.log([x[key] for x in use])
        c = np.polyfit(b2, y, 1)
        p = np.polyval(c, b2)
        r2 = float(1 - np.sum((y - p) ** 2) / max(np.sum((y - y.mean()) ** 2), 1e-300))
        out[key] = {"sigma_GDM_eV": float(1.5 * np.sqrt(max(-c[0], 0.0))), "r2": r2,
                    "mu_extrap": {f"{float(t):g}": float(np.exp(np.polyval(c, (1 / (KB_EV * t)) ** 2)))
                                  for t in targets}}
    return out


N_EFF_MIN = 20.0


def mobility_report(r, T):
    """The mobility to quote (v2.0): the direct exact solution when the film is large enough (at least N_EFF_MIN
    effectively occupied sites), otherwise the range between the direct solution and the non-dispersive extrapolation
    (Mobilis 2 paper: above σ/kT ≈ 4 a cell of a few hundred molecules is not converged, so a single value is not
    meaningful). Returns {mu, low, high, converged, n_eff_sites, sigma_kT, reason, [mu_zz, low_zz, high_zz]}."""
    kt = KB_EV * T
    out = {"mu": float(r["mu_inplane"]), "n_eff_sites": float(r["n_eff_sites"]),
           "sigma_kT": float(r["sigma_eV"] / kt), "T": float(T)}
    nd = r.get("nondispersive") or {}
    key = f"{float(T):g}"
    ok = r["n_eff_sites"] >= N_EFF_MIN
    for sfx, mk in (("", "mu_inplane"), ("_zz", "mu_zz")):
        d = r.get(mk)
        if d is None:
            continue
        ex = (nd.get(mk) or {}).get("mu_extrap", {}).get(key) if nd.get("ok") else None
        if sfx:
            out["mu_zz"] = float(d)
        if ok or ex is None:
            out["low" + sfx], out["high" + sfx] = float(d), float(d)
        else:
            out["low" + sfx], out["high" + sfx] = float(min(d, ex)), float(max(d, ex))
        if ex is not None:
            out["extrapolated" + sfx] = float(ex)
    out["converged"] = bool(ok)
    if ok:
        out["reason"] = "converged"
    elif nd.get("ok"):
        out["reason"] = "finite size: range direct – extrapolated"
    else:
        out["reason"] = "finite size: no extrapolation possible"
    return out


def fit_temperature(T, mu, sigma=None, n_eff=None, n_min=20.0):
    """Analyses of ln μ(T) as done with experimental data.
    GDM (Bässler): ln μ = ln μ∞ − (2σ/3kT)²  → σ_GDM;  correlated disorder (Novikov): coefficient (3σ/5kT)² → σ_CDM;
    Arrhenius: ln μ = ln μ0 − E_a/kT;  polaron + disorder: ln μ = a − b/kT − (c/kT)²  → E_a (≈ λ/4 for Marcus) and
    σ_eff = (3/2)c (three parameters: unstable over a narrow range). sigma: σ of the computed DOS, for comparison.
    n_eff: effective number of occupied sites per temperature; points below n_min (a few deep sites decide μ — finite
    size, which makes ln μ fall too steeply) are left out when at least three points remain."""
    T, mu = np.asarray(T, float), np.asarray(mu, float)
    ok = mu > 0
    out_excl = []
    if n_eff is not None:
        good = ok & (np.asarray(n_eff, float) >= n_min)
        if good.sum() >= 3:
            out_excl = [float(t) for t in T[ok & ~good]]
            ok = good
    T, y = T[ok], np.log(mu[ok])
    out = {"n": int(len(T)), "T_fit": [float(t) for t in T], "T_excluded_finite_size": out_excl}
    if len(T) < 3:
        return out
    b = 1 / (KB_EV * T)

    def r2(x, yy, c):
        p = np.polyval(c, x)
        return float(1 - np.sum((yy - p) ** 2) / max(np.sum((yy - yy.mean()) ** 2), 1e-300))
    c2 = np.polyfit(b ** 2, y, 1)
    s2 = np.sqrt(max(-c2[0], 0.0))                       # = 2σ/3 (GDM) or 3σ/5 (CDM), in eV
    out.update({"sigma_GDM_eV": 1.5 * s2, "sigma_CDM_eV": s2 / 0.6, "mu_inf_GDM": float(np.exp(c2[1])),
                "r2_GDM": r2(b ** 2, y, c2)})
    c1 = np.polyfit(b, y, 1)
    out.update({"Ea_arrhenius_eV": float(-c1[0]), "r2_arrhenius": r2(b, y, c1)})
    if len(T) >= 4:
        c3 = np.polyfit(b, y, 2)                         # y = c3[0] b² + c3[1] b + c3[2]
        out.update({"Ea_polaron_eV": float(-c3[1]), "sigma_eff_eV": float(1.5 * np.sqrt(max(-c3[0], 0.0))),
                    "r2_polaron": r2(b, y, c3)})
    if sigma is not None:
        out["sigma_dos_eV"] = float(sigma)
    return out


# ---------------------------------------------------------------------------------------------- extrinsic traps
# Two regimes, both analysis options (an assumed trap density is not a prediction):
#  * add_trap_sites: a fraction of the molecules (impurities) gets the energy ⟨ε⟩ − depth (+ Gaussian width); the
#    network is solved as it is, trap-to-trap hopping included. Needs fraction ≥ 1 / N_sites.
#  * trap_factor: dilute traps (10¹⁵–10¹⁷ cm⁻³, far fewer than one per film model) in equilibrium with the host
#    network (multiple trapping, trapped carriers immobile): μ_eff = μ Z_host / (Z_host + Z_trap) at low density,
#    Z_host = (1/N) Σ_i e^(−ε_i/kT) from the computed site energies, Z_trap = c_t e^(−ε_t/kT + σ_t²/2(kT)²).
#    The SCLC device takes the trap charge into Poisson's equation (filmsclc).
def add_trap_sites(net, fraction, depth, width=0.0, seed=1):
    """Copy of net with round(fraction · N) random sites at ⟨ε⟩ − depth + N(0, width) (carrier energies, eV)."""
    eps = np.asarray(net["eps"], float).copy()
    n = len(eps)
    k = int(round(fraction * n))
    if k < 1:
        raise ValueError(f"trap fraction {fraction:g} gives no trap site among {n} sites "
                         f"(at least {1 / n:.1e}; for dilute traps use the trap concentration)")
    rng = np.random.default_rng(seed)
    idx = np.sort(rng.choice(n, k, replace=False))
    eps[idx] = eps.mean() - depth + (rng.normal(0.0, width, k) if width > 0 else 0.0)
    out = dict(net, eps=eps)
    out["trap_sites"] = idx.tolist()
    return out


def trap_factor(eps, T, c_t, depth, width=0.0):
    """Dilute traps, c_t per site, centre ⟨ε⟩ − depth, Gaussian width: (μ_eff / μ, Z_trap / Z_host)."""
    eps = np.asarray(eps, float)
    b = 1.0 / (KB_EV * T)
    e0 = eps.min()
    zh = float(np.mean(np.exp(-b * (eps - e0))))
    zt = float(c_t * np.exp(-b * (eps.mean() - depth - e0) + 0.5 * (b * width) ** 2))
    return zh / (zh + zt), zt / zh


def write_json(path, obj):
    def conv(o):
        if isinstance(o, np.ndarray):
            return o.tolist()
        if isinstance(o, (np.integer,)):
            return int(o)
        if isinstance(o, (np.floating,)):
            return float(o)
        return str(o)
    with open(path, "w", encoding="utf-8") as fh:
        json.dump(obj, fh, ensure_ascii=False, indent=1, default=conv)
    return path
