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
    λ_int of a pair = (λ_i + λ_j)/2 (λ of each species: the reorganization energy of the self-exchange).
Couplings of several frames: J² averaged over the frames per pair (absent in a frame → 0); energies averaged per
molecule (static disorder; the dynamic part averages out during a hop) — or every frame on its own.

Exact zero-field mobility (single carrier, periodic in x, y): the walk is reversible with π_i ∝ e^−ε_i/kT;
homogenization gives D = ½ Σ_i π_i Σ_j k_ij u_ij u_ijᵀ, u_ij = r_ij + χ_j − χ_i, with the corrector χ from
Σ_j π_i k_ij (r_ij + χ_j − χ_i) = 0 (a symmetric graph-Laplacian system). μ = D/k_BT. Free of statistical noise; z is
not periodic (slab), so only the in-plane components are meaningful.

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


# ---------------------------------------------------------------------------------------------- rates
def rate(J2, dG, lam_int, lam_out, T, model="mlj", hw=0.2, nmax=30):
    """Hopping rate (s⁻¹); arrays broadcast. J2: ⟨J²⟩ (eV²)."""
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
    from scipy.special import ive
    lo = np.maximum(lam_out, 1e-4)
    S = lam_int / hw
    nb = 1.0 / np.expm1(hw / kt)
    z = 2 * S * np.sqrt(nb * (nb + 1))
    tot = 0.0
    for n in range(-nmax, nmax + 1):
        # e^(−S(2ν̄+1)) I_n(z) = ive(n, z) e^(z − S(2ν̄+1)); ((ν̄+1)/ν̄)^(n/2) = e^(n ħω/2kT)
        w = ive(n, z) * np.exp(z - S * (2 * nb + 1) + n * hw / (2 * kt))
        tot = tot + w * np.exp(-(dG + n * hw + lo) ** 2 / (4 * lo * kt))
    return pre / np.sqrt(4 * np.pi * lo * kt) * tot


# ---------------------------------------------------------------------------------------------- input
def read_sites(path):
    rows = list(csv.DictReader(open(path, encoding="utf-8-sig")))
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
    field in V/cm."""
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
def exact_mobility(net, i, j, r, k, T):
    """Zero-field mobility tensor (cm²/Vs) of the periodic network, exact for a single carrier (see module doc)."""
    from scipy.sparse import coo_matrix, csr_matrix
    from scipy.sparse.csgraph import connected_components
    from scipy.sparse.linalg import spsolve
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


def steady_state_mobility(net, i, j, r, k, field, T=300.0):
    """Exact mobility along the field from the stationary master equation of the periodic network (single carrier):
    Σ_j (p_j k_ji − p_i k_ij) = 0 in each connected part, Σ p = 1;  v = Σ_ij p_i k_ij r_ij,  μ = q v·F̂/|F|.
    Any field strength; no noise. Disconnected parts (e.g. isolated stacks) are solved separately and weighted by
    their zero-field Boltzmann occupation (a carrier starting in equilibrium never leaves its part)."""
    from scipy.sparse import coo_matrix, csr_matrix
    from scipy.sparse.csgraph import connected_components
    from scipy.sparse.linalg import spsolve
    n = len(net["eps"])
    F = np.asarray(field, float)
    Fv = np.linalg.norm(F)
    if Fv == 0:
        raise ValueError("field must be non-zero (use exact_mobility at zero field)")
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
    q = 1.0 if net["carrier"] == "hole" else -1.0
    v = (p[i] * k) @ (r * 1e-8)                                              # cm/s
    return {"mu_field": float(q * v @ (F / Fv) / Fv), "velocity_cm_s": v, "field_V_cm": float(Fv),
            "components": int(ncomp)}


# ---------------------------------------------------------------------------------------------- KMC
def kmc(net, i, j, r, k, T, walkers=1000, hops=3000, seed=1, field=(0, 0, 0), n_record=30):
    """Fixed-time KMC (single carriers, no interaction). Start: Boltzmann distribution; burn-in of hops/5.
    Returns mobility from MSD (zero field, in-plane) and from the drift along the field."""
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
    nb = 10
    blk = np.arange(walkers) % nb
    msd = np.zeros((nb, n_record, 3))
    nxt = np.zeros(walkers, int)
    visited = np.zeros(n, bool)
    visited[site] = True
    it = 0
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
        m = hop(site[go])
        t[go] = tn[~stop]
        pos[go] += r[m]
        site[go] = j[m]
        visited[site[go]] = True
    t[:] = t_max
    rc = pos * 1e-8
    F = np.asarray(field, float)
    q = 1.0 if net["carrier"] == "hole" else -1.0
    cnt = np.bincount(blk, minlength=nb)[:, None]
    msd_b = msd[:, :, :2].sum(2) / cnt                     # in-plane MSD per block (Å²)
    out = {"t_max_s": t_max, "walkers": walkers, "hops_per_walker": hops, "visited_frac": float(visited.mean()),
           "isolated_sites": isolated, "msd_t_s": tk.tolist(), "msd_A2": (msd.sum(0) / walkers).tolist()}
    blocks = np.array_split(np.arange(walkers), nb)
    if np.linalg.norm(F) == 0:
        # slope of the in-plane MSD over the second half: excursions out of and back into traps give a bounded
        # offset that MSD/t only dilutes slowly
        h = n_record // 2
        sl = np.array([np.polyfit(tk[h:], m[h:], 1)[0] for m in msd_b]) * 1e-16 / 4 / kt
        mm = msd_b.mean(0)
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
    out = exact_mobility(net, i, j, r, k, T)
    out["z_periodic"] = bool(net.get("z_periodic"))
    if out["z_periodic"]:
        out["mu_zz"] = float(out["mu_tensor_cm2_Vs"][2][2])
        out["mu_isotropic"] = float(np.trace(out["mu_tensor_cm2_Vs"]) / 3)
    e0 = net["eps"].copy()
    res = np.array(net["res"])
    flat = e0.copy()
    for s_ in set(net["res"]):
        flat[res == s_] = e0[res == s_].mean()
    out["mu_no_energy_disorder"] = exact_mobility(dict(net, eps=flat), *edge_rates(dict(net, eps=flat), lam, lam_out,
                                                                                   T, model, hw), T)["mu_inplane"]
    rng = np.random.default_rng(3)
    sh = []
    for _ in range(5):
        e = e0.copy()
        for s_ in set(net["res"]):
            m = np.where(res == s_)[0]
            e[m] = rng.permutation(e0[m])
        n2 = dict(net, eps=e)
        sh.append(exact_mobility(n2, *edge_rates(n2, lam, lam_out, T, model, hw), T)["mu_inplane"])
    out["mu_shuffled"] = float(np.exp(np.mean(np.log(np.maximum(sh, 1e-300)))))
    out["mu_shuffled_range"] = [float(min(sh)), float(max(sh))]
    kt = KB_EV * T
    w = np.exp(-(e0 - e0.min()) / kt)
    w /= w.sum()
    out["occupation_by_res"] = {s_: float(w[res == s_].sum()) for s_ in sorted(set(net["res"]))}
    host = max(set(net["res"]), key=lambda s_: (res == s_).sum())
    out["sigma_eV"] = float(e0[res == host].std(ddof=1))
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
        e = edge_rates(net, lam, lam_out, T, model, hw)
        m = exact_mobility(net, *e, T)
        row = {"T": float(T), "mu_inplane": m["mu_inplane"], "n_eff_sites": m["n_eff_sites"],
               "eps_eq_eV": m["eps_eq_eV"], "occupation_largest_cluster": m["occupation_largest_cluster"]}
        if net.get("z_periodic"):
            row["mu_zz"] = float(m["mu_tensor_cm2_Vs"][2][2])
        rows.append(row)
    return rows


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
