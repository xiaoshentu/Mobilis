# -*- coding: utf-8 -*-
"""Kinetic Monte Carlo of many carriers with Coulomb interaction on the computed film network (film-kmc-mc).

The single-carrier mobility (film-kmc) and the mean-field μ(F, n) (film-kmc --sclc-fracs) treat carriers as
independent apart from site exclusion in the average. In an OLED transport layer or an SCLC device the carrier
density is 10⁻⁴–10⁻² per site: carriers fill the deep states, block each other and repel each other. Here every
carrier is explicit:

    hop c: i → j (j empty)    ΔG = ε_j − ε_i − q F·r_ij + ΔE_C,
    ΔE_C = (e²/4πε₀ε_r) Σ_{k≠c} (1/r_jk − 1/r_ik)       (minimum image, cut off at r_c, like charges)

with the same hopping-rate models as film-kmc (Marcus, Miller–Abrahams, MLJ, mlj2), evaluated through a table of the
rate against ΔG for each pair of species, so the Coulomb-shifted driving force of every hop is exact. Time steps are
rejection-free (all possible hops of all carriers, one chosen with probability k/Σk, Δt = −ln u / Σk). The mobility
is the drift velocity along the field after equilibration (second half of the run), μ = v / (N F), with v the time
average of the expected velocity Σ k Δx of each configuration (same mean as the realized displacement, much less
noise at device fields) and an error from time blocks. The
same run without the Coulomb term isolates the effect of exclusion, and the mean-field result at the same density and
field shows where the mean-field description holds.

Electrostatics: the carriers form a periodic system with a uniform compensating background; the cut-off r_c should be
below half the box. Charges of opposite sign (bipolar transport, recombination) are not included.
"""
import numpy as np

from . import filmkmc as K

COULOMB_EV_A = 14.399645


# ---------------------------------------------------------------------------------------------- rate tables
def rate_tables(net, lam, lam_out, T, model="mlj", hw=0.2, dG_max=2.0, n=1601):
    """{(species_i, species_j): (grid ΔG, ln of the rate per unit J²)} for all species pairs. One call of the
    film-kmc rate function per pair: a network of n independent two-site edges with ε_j − ε_i on the grid."""
    res = sorted(set(net["res"]))
    g = np.linspace(-dG_max, dG_max, n)
    eps = np.zeros(2 * n)
    eps[1::2] = g
    tabs = {}
    for a in res:
        for b in res:
            sub = {"res": [a, b] * n, "eps": eps, "i": np.arange(0, 2 * n, 2), "j": np.arange(1, 2 * n, 2),
                   "r": np.zeros((n, 3)), "J2": np.ones(n), "carrier": net["carrier"], "pos": np.zeros((2 * n, 3))}
            i, j, r, k = K.edge_rates(sub, lam, lam_out, T, model, hw)
            ks = np.zeros(n)
            fwd = (i % 2 == 0)
            ks[i[fwd] // 2] = k[fwd]
            tabs[(a, b)] = (g, np.log(np.maximum(ks, 1e-300)))
    return tabs


def _table_rates(tabs, sa, sb, dG):
    g, lk = tabs[(sa, sb)]
    return np.exp(np.interp(dG, g, lk))


# ---------------------------------------------------------------------------------------------- geometry
def min_image(d, box):
    """Minimum-image vectors for the periodic directions (box rows; None = not periodic)."""
    per = [k for k in range(3) if box[k] is not None]
    if not per:
        return d
    B = np.array([box[k] for k in per])
    f = d @ np.linalg.pinv(B)
    return d - np.rint(f) @ B


# ---------------------------------------------------------------------------------------------- simulation
def simulate(net, box, tabs, n_carriers, field, T, eps_r=3.0, r_cut=30.0, coulomb=True, steps=40000, seed=1,
             n_blocks=8):
    """Many-carrier KMC; field in V/cm (vector). Returns mobility along the field and diagnostics."""
    rng = np.random.default_rng(seed)
    ns = len(net["eps"])
    if n_carriers < 1 or n_carriers >= ns:
        raise ValueError("number of carriers must be between 1 and the number of sites − 1")
    q = 1.0 if net["carrier"] == "hole" else -1.0
    F = np.asarray(field, float) * 1e-8                                    # V/Å
    Fv = np.linalg.norm(F)
    if Fv == 0:
        raise ValueError("a field is needed for the drift mobility")
    fh = F / Fv
    # neighbour lists (both directions)
    i_all = np.concatenate([net["i"], net["j"]])
    j_all = np.concatenate([net["j"], net["i"]])
    r_all = np.concatenate([net["r"], -net["r"]])
    J2_all = np.concatenate([net["J2"], net["J2"]])
    order = np.argsort(i_all, kind="stable")
    i_all, j_all, r_all, J2_all = i_all[order], j_all[order], r_all[order], J2_all[order]
    start = np.searchsorted(i_all, np.arange(ns + 1))
    res = np.array(net["res"])
    pairs_sp = {(a, b) for a in set(net["res"]) for b in set(net["res"])}
    eps = net["eps"]
    pos = net["pos"]
    kc = COULOMB_EV_A / eps_r
    occ = np.zeros(ns, bool)
    sites = rng.choice(ns, n_carriers, replace=False)
    occ[sites] = True
    use_c = bool(coulomb and n_carriers > 1)

    def u_from(s0):                                                        # shifted 1/r from site s0 to every site
        d = np.linalg.norm(min_image(pos - pos[s0], box), axis=1)
        out = np.where((d < r_cut) & (d > 0), 1.0 / np.maximum(d, 1e-9) - 1.0 / r_cut, 0.0)
        return out
    if use_c:
        phi = np.zeros(ns)                                                 # Σ over carriers of the shifted 1/r
        for s0 in sites:
            phi += u_from(s0)
        dh = np.linalg.norm(r_all, axis=1)
        u_hop = np.where(dh < r_cut, 1.0 / np.maximum(dh, 1e-9) - 1.0 / r_cut, 0.0)
    disp = np.zeros(n_carriers)
    t = 0.0
    burn = steps // 2                                                      # first half: relaxation into deep states
    blk = max(1, (steps - burn) // n_blocks)
    acc_t = acc_x = 0.0
    rec_t, rec_x = [], []
    e_rec = []
    for step in range(steps):
        cand_c, cand_e = [], []
        for c, s in enumerate(sites):
            e0, e1 = start[s], start[s + 1]
            if e1 > e0:
                cand_c.append(np.full(e1 - e0, c))
                cand_e.append(np.arange(e0, e1))
        cc = np.concatenate(cand_c)
        ee = np.concatenate(cand_e)
        tgt = j_all[ee]
        free = ~occ[tgt]
        cc, ee, tgt = cc[free], ee[free], tgt[free]
        if len(ee) == 0:
            raise ValueError("all carriers are blocked: lower the density")
        src = sites[cc]
        dG = eps[tgt] - eps[src] - q * (r_all[ee] @ F)
        if use_c:                                                          # φ includes the hopping carrier itself
            dG = dG + kc * (phi[tgt] - u_hop[ee] - phi[src])
        k = np.empty(len(ee))
        for a, b in pairs_sp:
            m = (res[src] == a) & (res[tgt] == b)
            if m.any():
                k[m] = J2_all[ee[m]] * _table_rates(tabs, a, b, dG[m])
        ktot = k.sum()
        if ktot <= 0:
            raise ValueError("no allowed hop (zero rates)")
        tau = 1.0 / ktot
        if step >= burn:                                                   # expected drift of this configuration
            acc_t += tau
            acc_x += tau * float(k @ (r_all[ee] @ fh))
            if (step - burn + 1) % blk == 0:
                rec_t.append(acc_t)
                rec_x.append(acc_x)
        pick = np.searchsorted(np.cumsum(k), rng.random() * ktot)
        pick = min(pick, len(k) - 1)
        t += -np.log(rng.random()) / ktot
        c = cc[pick]
        if use_c:
            phi += u_from(tgt[pick]) - u_from(sites[c])
        occ[sites[c]] = False
        occ[tgt[pick]] = True
        sites[c] = tgt[pick]
        disp[c] += r_all[ee[pick]] @ fh
        if step >= burn:
            e_rec.append(float(eps[sites].mean()))
    # velocity = time average of the expected velocity Σ k Δx of each configuration (residence time 1/Σk): the same
    # mean as the realized displacement, with far less noise at the low fields of a device
    tt = np.diff(np.concatenate([[0.0], rec_t]))
    xx = np.diff(np.concatenate([[0.0], rec_x]))
    v = acc_x / acc_t / n_carriers * 1e-8                                  # cm/s per carrier
    mu = q * v / (Fv * 1e8)                                                # holes drift along F, electrons against
    vb = xx / tt / n_carriers * 1e-8
    err = float(np.std(vb, ddof=1) / np.sqrt(len(vb)) / (Fv * 1e8)) if len(vb) > 1 else float("nan")
    return {"mu_cm2_Vs": float(mu) if np.isfinite(mu) else float("nan"), "mu_err": err,
            "carriers": int(n_carriers), "fraction": n_carriers / ns, "time_s": float(t), "steps": int(steps),
            "mean_site_energy_eV": float(np.mean(e_rec[len(e_rec) // 2:])), "coulomb": bool(coulomb),
            "field_V_cm": float(Fv * 1e8)}


def density_scan(net, box, lam, lam_out, T, fractions, field, model="mlj", hw=0.2, eps_r=3.0, r_cut=30.0,
                 steps=40000, seed=1, mean_field=True, on_progress=None):
    """μ(n) with Coulomb, without Coulomb (exclusion only) and in mean field, at one field."""
    tabs = rate_tables(net, lam, lam_out, T, model, hw)
    ns = len(net["eps"])
    rows = []
    edges = K.edge_rates(net, lam, lam_out, T, model, hw, tuple(field)) if mean_field else None
    for f in fractions:
        n = max(1, int(round(f * ns)))
        row = {"fraction_requested": f, "carriers": n, "fraction": n / ns}
        for label, coul in (("coulomb", True), ("exclusion", False)):
            if label == "coulomb" and n < 2:
                row[label] = None
                continue
            r = simulate(net, box, tabs, n, field, T, eps_r, r_cut, coul, steps, seed)
            row[label] = r
            if on_progress:
                on_progress(f, label, r)
        if mean_field:
            from .filmsclc import mean_field_mobility
            mu_mf, _ = mean_field_mobility(net, edges, n / ns, np.asarray(field, float), T)
            row["mean_field"] = float(mu_mf)
        rows.append(row)
    return rows


def plot(path, rows, single=None):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    fig, ax = plt.subplots(figsize=(5.4, 3.8))
    x = [r["fraction"] for r in rows]
    for key, lab, col, mk in (("coulomb", "explicit carriers, Coulomb", "#3C5DA8", "o"),
                              ("exclusion", "explicit carriers, exclusion only", "#2E9D6A", "s")):
        pts = [(r["fraction"], r[key]["mu_cm2_Vs"], r[key]["mu_err"]) for r in rows if r.get(key)]
        if pts:
            a = np.array(pts, float)
            ax.errorbar(a[:, 0], a[:, 1], yerr=np.nan_to_num(a[:, 2]), fmt=mk + "-", color=col, capsize=3, label=lab)
    if any("mean_field" in r for r in rows):
        ax.plot(x, [r.get("mean_field", np.nan) for r in rows], "k--", label="mean field")
    if single:
        ax.axhline(single, color="0.5", lw=0.8, ls=":", label="single carrier (exact)")
    ax.set_xscale("log")
    ax.set_yscale("log")
    ax.set_xlabel("carriers per site n/N")
    ax.set_ylabel("μ (cm²/Vs)")
    ax.legend(fontsize=7, frameon=False)
    fig.tight_layout()
    fig.savefig(path, dpi=200)
    plt.close(fig)


# ---------------------------------------------------------------------------------------------- bipolar
E_OVER_EPS0 = 1.602176634e-19 / 8.8541878128e-14                         # V·cm  (e/ε₀ in cm units)


def _csr(net):
    n = len(net["eps"])
    i_all = np.concatenate([net["i"], net["j"]])
    j_all = np.concatenate([net["j"], net["i"]])
    r_all = np.concatenate([net["r"], -net["r"]])
    J2_all = np.concatenate([net["J2"], net["J2"]])
    o = np.argsort(i_all, kind="stable")
    return np.searchsorted(i_all[o], np.arange(n + 1)), j_all[o], r_all[o], J2_all[o]


def site_volume_cm3(net, box):
    """Volume per molecule: periodic box / sites, or box area × slab thickness (+ one hop length) / sites."""
    ns = len(net["eps"])
    B = [np.asarray(b, float) for b in box if b is not None]
    if len(B) == 3:
        return abs(np.linalg.det(np.array(B))) / ns * 1e-24
    hop = float(np.median(np.linalg.norm(net["r"], axis=1))) if len(net["r"]) else 10.0
    if len(B) == 2:
        area = np.linalg.norm(np.cross(B[0], B[1]))
        nrm = np.cross(B[0], B[1]) / area
        h = np.ptp(net["pos"] @ nrm) + hop
        return area * h / ns * 1e-24
    return float(np.prod(np.ptp(net["pos"], axis=0) + hop)) / ns * 1e-24


def simulate_bipolar(net_h, net_e, box, tabs_h, tabs_e, n_pairs, field, T, eps_r=3.0, r_cut=30.0, k_rec=0.0,
                     steps=40000, seed=1, n_blocks=8):
    """Holes and electrons together, with Coulomb attraction / repulsion and recombination of an electron–hole pair
    on neighbouring molecules (instantly when k_rec ≤ 0, else with rate k_rec / s). Each recombined pair is replaced by
    a new pair at random free sites, so densities stay constant (steady injection). Returns μ_h, μ_e, the recombination
    coefficient γ = R / (n_h n_e), its ratio to the Langevin value e(μ_h + μ_e)/(ε₀ε_r), and where excitons form."""
    rng = np.random.default_rng(seed)
    ns = len(net_h["eps"])
    if len(net_e["eps"]) != ns or not np.allclose(net_h["pos"], net_e["pos"]):
        raise ValueError("hole and electron networks must contain the same molecules")
    if n_pairs < 1 or 2 * n_pairs >= ns:
        raise ValueError("number of carriers must be between 1 and the number of sites − 1")
    F = np.asarray(field, float) * 1e-8
    Fv = np.linalg.norm(F)
    if Fv == 0:
        raise ValueError("a field is needed for the drift mobility")
    fh = F / Fv
    pos = net_h["pos"]
    res = np.array(net_h["res"])
    species = sorted(set(net_h["res"]))
    G = {+1: _csr(net_h), -1: _csr(net_e)}
    EPS = {+1: net_h["eps"], -1: net_e["eps"]}
    TAB = {+1: tabs_h, -1: tabs_e}
    nb = [set() for _ in range(ns)]                                        # neighbours (either network) for capture
    for g in G.values():
        st, jj = g[0], g[1]
        for s in range(ns):
            nb[s].update(jj[st[s]:st[s + 1]].tolist())
    kc = COULOMB_EV_A / eps_r

    def u_from(s0):
        d = np.linalg.norm(min_image(pos - pos[s0], box), axis=1)
        return np.where((d < r_cut) & (d > 0), 1.0 / np.maximum(d, 1e-9) - 1.0 / r_cut, 0.0)
    U_HOP = {}
    for qc, g in G.items():
        dh = np.linalg.norm(g[2], axis=1)
        U_HOP[qc] = np.where(dh < r_cut, 1.0 / np.maximum(dh, 1e-9) - 1.0 / r_cut, 0.0)

    occ = {+1: np.zeros(ns, bool), -1: np.zeros(ns, bool)}
    phi = np.zeros(ns)
    sites = np.empty(2 * n_pairs, int)
    qs = np.array([+1] * n_pairs + [-1] * n_pairs)

    def place(c):
        """Put carrier c on a random free site that has no opposite carrier next to it."""
        q = qs[c]
        for _ in range(200):
            s = int(rng.integers(ns))
            if occ[+1][s] or occ[-1][s]:
                continue
            if any(occ[-q][m] for m in nb[s]):
                continue
            break
        sites[c] = s
        occ[q][s] = True
        phi[:] += q * u_from(s)
    for c in range(2 * n_pairs):
        place(c)
    burn = steps // 2
    blk = max(1, (steps - burn) // n_blocks)
    acc_t = 0.0
    acc_v = {+1: 0.0, -1: 0.0}
    rec_t, rec_v = [], {+1: [], -1: []}
    n_rec = 0
    rec_species = {}
    t = 0.0

    def recombine(ch, ce):
        nonlocal n_rec
        if t_measure[0]:
            n_rec += 1
            key = f"{res[sites[ch]]}/{res[sites[ce]]}"
            rec_species[key] = rec_species.get(key, 0) + 1
        for c in (ch, ce):
            occ[qs[c]][sites[c]] = False
            phi[:] -= qs[c] * u_from(sites[c])
        for c in (ch, ce):
            place(c)
    t_measure = [False]

    def owner(q, s):
        return int(np.where((sites == s) & (qs == q))[0][0])
    for step in range(steps):
        t_measure[0] = step >= burn
        CC, EE, TG, KK, DX, KIND = [], [], [], [], [], []
        for qc in (+1, -1):
            st, jj, rr, J2 = G[qc]
            idx = np.where(qs == qc)[0]
            src_all = sites[idx]
            cnt = st[src_all + 1] - st[src_all]
            if cnt.sum() == 0:
                continue
            cc = np.repeat(idx, cnt)
            ee = np.concatenate([np.arange(st[s], st[s + 1]) for s in src_all])
            tgt = jj[ee]
            ok = ~occ[+1][tgt] & ~occ[-1][tgt]
            cc, ee, tgt = cc[ok], ee[ok], tgt[ok]
            src = sites[cc]
            dG = EPS[qc][tgt] - EPS[qc][src] - qc * (rr[ee] @ F) + kc * qc * (phi[tgt] - qc * U_HOP[qc][ee] - phi[src])
            k = np.empty(len(ee))
            for a in species:
                for b in species:
                    m = (res[src] == a) & (res[tgt] == b)
                    if m.any():
                        k[m] = J2[ee[m]] * _table_rates(TAB[qc], a, b, dG[m])
            CC.append(cc); EE.append(ee); TG.append(tgt); KK.append(k); DX.append(qc * (rr[ee] @ fh))
            KIND.append(np.full(len(ee), qc))
        if k_rec > 0:                                                      # capture events of neighbouring pairs
            ph, pe = [], []
            for ch in np.where(qs == +1)[0]:
                for m in nb[sites[ch]]:
                    if occ[-1][m]:
                        ph.append(ch); pe.append(owner(-1, m))
            if ph:
                CC.append(np.array(ph)); EE.append(np.array(pe)); TG.append(np.zeros(len(ph), int))
                KK.append(np.full(len(ph), k_rec)); DX.append(np.zeros(len(ph))); KIND.append(np.zeros(len(ph), int))
        cc, ee, tg, k, dx, kind = (np.concatenate(x) for x in (CC, EE, TG, KK, DX, KIND))
        ktot = k.sum()
        if ktot <= 0:
            raise ValueError("no allowed hop (zero rates)")
        tau = 1.0 / ktot
        if t_measure[0]:
            acc_t += tau
            for qc in (+1, -1):
                m = kind == qc
                acc_v[qc] += tau * float(k[m] @ dx[m])
            if (step - burn + 1) % blk == 0:
                rec_t.append(acc_t)
                for qc in (+1, -1):
                    rec_v[qc].append(acc_v[qc])
        pick = min(int(np.searchsorted(np.cumsum(k), rng.random() * ktot)), len(k) - 1)
        t += -np.log(rng.random()) * tau
        if kind[pick] == 0:
            recombine(int(cc[pick]), int(ee[pick]))
            continue
        c, qc, s_new = int(cc[pick]), int(kind[pick]), int(tg[pick])
        occ[qc][sites[c]] = False
        phi[:] += qc * (u_from(s_new) - u_from(sites[c]))
        sites[c] = s_new
        occ[qc][s_new] = True
        if k_rec <= 0:                                                     # instant capture by a neighbour
            opp = [m for m in nb[s_new] if occ[-qc][m]]
            if opp:
                m = min(opp, key=lambda x: np.linalg.norm(min_image(pos[x] - pos[s_new], box)))
                o = owner(-qc, m)
                recombine(c, o) if qc == +1 else recombine(o, c)
    T_meas = acc_t
    mu = {qc: acc_v[qc] / T_meas / n_pairs * 1e-8 / (Fv * 1e8) for qc in (+1, -1)}
    err = {}
    for qc in (+1, -1):
        tt = np.diff(np.concatenate([[0.0], rec_t]))
        vv = np.diff(np.concatenate([[0.0], rec_v[qc]]))
        vb = vv / tt / n_pairs * 1e-8 / (Fv * 1e8)
        err[qc] = float(np.std(vb, ddof=1) / np.sqrt(len(vb))) if len(vb) > 1 else float("nan")
    v_site = site_volume_cm3(net_h, box)
    V = ns * v_site
    n_c = n_pairs / V                                                      # cm⁻³ of each sign
    R = n_rec / T_meas / V if T_meas > 0 else 0.0                         # cm⁻³ s⁻¹
    gamma = R / n_c ** 2 if n_c > 0 else float("nan")
    gamma_L = E_OVER_EPS0 * (max(mu[+1], 0) + max(mu[-1], 0)) / eps_r
    tot = sum(rec_species.values())
    return {"mu_hole_cm2_Vs": float(mu[+1]), "mu_hole_err": err[+1], "mu_electron_cm2_Vs": float(mu[-1]),
            "mu_electron_err": err[-1], "pairs": int(n_pairs), "fraction": n_pairs / ns, "density_cm3": float(n_c),
            "recombinations": int(n_rec), "time_s": float(T_meas), "gamma_cm3_s": float(gamma),
            "gamma_langevin_cm3_s": float(gamma_L),
            "gamma_ratio": float(gamma / gamma_L) if gamma_L > 0 and n_rec else float("nan"),
            "exciton_sites": {k_: v / tot for k_, v in sorted(rec_species.items())} if tot else {},
            "field_V_cm": float(Fv * 1e8), "k_rec": float(k_rec)}


def bipolar_scan(net_h, net_e, box, lam_h, lam_e, lam_out_h, lam_out_e, T, fractions, field, model="mlj", hw=0.2,
                 eps_r=3.0, r_cut=30.0, k_rec=0.0, steps=40000, seed=1, on_progress=None):
    tabs_h = rate_tables(net_h, lam_h, lam_out_h, T, model, hw)
    tabs_e = rate_tables(net_e, lam_e, lam_out_e, T, model, hw)
    ns = len(net_h["eps"])
    rows = []
    for f in fractions:
        n = max(1, int(round(f * ns)))
        r = simulate_bipolar(net_h, net_e, box, tabs_h, tabs_e, n, field, T, eps_r, r_cut, k_rec, steps, seed)
        r["fraction_requested"] = f
        rows.append(r)
        if on_progress:
            on_progress(r)
    return rows


def plot_bipolar(path, rows):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    fig, (a1, a2) = plt.subplots(1, 2, figsize=(8.4, 3.6))
    x = np.array([r["fraction"] for r in rows])
    for key, lab, col, mk in (("mu_hole", "holes", "#C0504D", "o"), ("mu_electron", "electrons", "#3C5DA8", "s")):
        a1.errorbar(x, [r[key + "_cm2_Vs"] for r in rows], yerr=np.nan_to_num([r[key + "_err"] for r in rows]),
                    fmt=mk + "-", color=col, capsize=3, label=lab)
    a1.set_xscale("log")
    a1.set_yscale("log")
    a1.set_xlabel("carriers of each sign per site")
    a1.set_ylabel("μ (cm²/Vs)")
    a1.legend(fontsize=7, frameon=False)
    g = np.array([r["gamma_ratio"] for r in rows], float)
    a2.plot(x, g, "ko-")
    a2.axhline(1.0, color="0.5", lw=0.8, ls=":")
    a2.set_xscale("log")
    a2.set_xlabel("carriers of each sign per site")
    a2.set_ylabel("γ / γ_Langevin")
    fig.tight_layout()
    fig.savefig(path, dpi=200)
    plt.close(fig)
