# -*- coding: utf-8 -*-
"""Large transport networks with the disorder statistics of a computed film (film-network).

A film from MD holds a few thousand molecules: the mobility computed on it depends on the box (few deep sites,
energy landscape repeated by the periodic boundary). Here the network is enlarged while the measured statistics are
kept:

1. topology: the hopping network of the film (sites, neighbour pairs, hop vectors) is tiled N × N (× N when the box
   is periodic in z), so coordination, hop lengths and orientations are the computed ones;
2. site energies: regenerated as a correlated Gaussian random field with the measured mean and width per species
   and the measured spatial correlation, fitted as  C(r) = a·exp(−r/ξ) for r > 0 (C(0) = 1; 1 − a is the
   uncorrelated part). The field is drawn on a grid over the whole supercell by the spectral method (power spectrum
   of the exponential, 8π a ξ³ / (1 + k²ξ²)²), interpolated to the sites and standardized, so the large network
   carries no periodic copy of the original landscape;
3. couplings: ⟨J²⟩ of each tiled pair is redrawn from the pairs of the original film with the same species pair, a
   similar hop length and a similar orientation to the film normal, which keeps the distribution J²(r) and the
   anisotropy without repeating the original values.

The exact zero-field mobility (homogenization of the master equation, as film-kmc) of several sizes and random
realizations gives μ(L) and its limit: μ∞ from a fit μ(L) = μ∞ + A/L over the largest sizes, with the convergence
measure |μ(L_max) − μ(L_max−1)|/μ. Ablations: the same network with uncorrelated energies (a = 0), and the original
film.
"""
import numpy as np

from .filmkmc import KB_EV


# ---------------------------------------------------------------------------------------------- lattice
def lattice_from_pairs(sites, pairs):
    """Box vectors (3 × 3, rows; None for directions with no periodic image) from the pair images:
    (dx, dy, dz) − (pos_j − pos_i) = n_a a + n_b b + n_c c, least squares over all pairs."""
    pos = {}
    f0 = min(s["frame"] for s in sites)
    for s in sites:
        if s["frame"] == f0:
            pos[s["mol"]] = s["pos"]
    rows, rhs = [], []
    for p in pairs:
        if p["frame"] != f0 or p["i"] not in pos or p["j"] not in pos:
            continue
        img = np.array(p["image"], float)
        if not img.any():
            continue
        w = np.array([p["dx"], p["dy"], p["dz"]]) - (pos[p["j"]] - pos[p["i"]])
        rows.append(img)
        rhs.append(w)
    box = [None, None, None]
    if not rows:
        return box
    A = np.array(rows)
    W = np.array(rhs)
    used = [k for k in range(3) if np.any(A[:, k] != 0)]
    sol, *_ = np.linalg.lstsq(A[:, used], W, rcond=None)
    for n, k in enumerate(used):
        box[k] = sol[n]
    return box


def edge_images(net, box):
    """Integer image (n_a, n_b, n_c) of every edge: r_ij = pos_j − pos_i + Σ n_k box_k."""
    w = net["r"] - (net["pos"][net["j"]] - net["pos"][net["i"]])
    per = [k for k in range(3) if box[k] is not None]
    img = np.zeros((len(w), 3), int)
    if per:
        B = np.array([box[k] for k in per])
        coef, *_ = np.linalg.lstsq(B.T, w.T, rcond=None)
        img[:, per] = np.rint(coef.T).astype(int)
    res = w - img @ np.array([b if b is not None else np.zeros(3) for b in box])
    return img, float(np.abs(res).max()) if len(res) else 0.0


# ---------------------------------------------------------------------------------------------- statistics
def standardized(net):
    """Site energies standardized per species: (ε − mean_s)/σ_s, with the means and widths."""
    res = np.array(net["res"])
    z = np.zeros(len(res))
    stats = {}
    for s in sorted(set(net["res"])):
        m = res == s
        mu = float(net["eps"][m].mean())
        sd = float(net["eps"][m].std(ddof=1)) if m.sum() > 1 else 0.0
        stats[s] = {"mean": mu, "sigma": sd, "n": int(m.sum())}
        z[m] = (net["eps"][m] - mu) / sd if sd > 0 else 0.0
    return z, stats


def correlation(pos, z, box, r_max=30.0, dr=1.0):
    """Spatial correlation of z (minimum image in the periodic directions): r bins, C(r), pair counts."""
    from scipy.spatial import cKDTree
    per = [k for k in range(3) if box[k] is not None]
    lengths = [np.linalg.norm(box[k]) for k in per]
    if per and r_max > 0.5 * min(lengths):
        r_max = 0.5 * min(lengths)
    # replicate the periodic images inside r_max (general cells: brute force over neighbouring images)
    shifts = [np.zeros(3)]
    if per:
        import itertools
        rng = [range(-1, 2) if box[k] is not None else range(0, 1) for k in range(3)]
        shifts = [sum(n * (box[k] if box[k] is not None else np.zeros(3)) for k, n in enumerate(c))
                  for c in itertools.product(*rng)]
    tree = cKDTree(pos)
    nb = int(np.ceil(r_max / dr))
    num = np.zeros(nb)
    cnt = np.zeros(nb)
    for s in shifts:
        is_zero = not np.any(s)
        t2 = cKDTree(pos + s)
        sm = tree.sparse_distance_matrix(t2, r_max, output_type="coo_matrix")
        i, j, d = sm.row, sm.col, sm.data
        keep = (i != j) if is_zero else np.ones(len(i), bool)
        i, j, d = i[keep], j[keep], d[keep]
        b = np.minimum((d / dr).astype(int), nb - 1)
        np.add.at(num, b, z[i] * z[j])
        np.add.at(cnt, b, 1)
    r = (np.arange(nb) + 0.5) * dr
    C = np.where(cnt > 0, num / np.maximum(cnt, 1), np.nan)
    return r, C, cnt


def fit_correlation(r, C, cnt, min_count=20):
    """C(r) = a exp(−r/ξ): weighted least squares on the bins with enough pairs. Returns (a, ξ)."""
    from scipy.optimize import curve_fit
    m = np.isfinite(C) & (cnt >= min_count) & (r > 0)
    if m.sum() < 3:
        return 0.0, 1.0
    f = (lambda x, a, xi: a * np.exp(-x / xi))
    try:
        (a, xi), _ = curve_fit(f, r[m], C[m], p0=(max(C[m][0], 0.05), 5.0), sigma=1 / np.sqrt(cnt[m]),
                               bounds=([0.0, 0.1], [1.0, 1e3]), maxfev=20000)
    except (RuntimeError, ValueError):
        return 0.0, 1.0
    return float(a), float(xi)


# ---------------------------------------------------------------------------------------------- generation
def tile(net, box, n):
    """Supercell n × n (× n if periodic in z; 1 in non-periodic directions) of the network topology."""
    reps = [n if box[k] is not None else 1 for k in range(3)]
    img, _ = edge_images(net, box)
    B = np.array([b if b is not None else np.zeros(3) for b in box])
    ns = len(net["eps"])
    cells = np.array([(u, v, w) for u in range(reps[0]) for v in range(reps[1]) for w in range(reps[2])])
    nc = len(cells)
    pos = (net["pos"][None, :, :] + (cells @ B)[:, None, :]).reshape(-1, 3)
    res = list(net["res"]) * nc
    cell_id = {tuple(c): k for k, c in enumerate(cells)}
    I, J, R, J2, SRC = [], [], [], [], []
    for k, c in enumerate(cells):
        tgt = (c[None, :] + img) % np.array(reps)
        kk = np.array([cell_id[tuple(t)] for t in tgt])
        I.append(k * ns + net["i"])
        J.append(kk * ns + net["j"])
        R.append(net["r"])
        J2.append(net["J2"])
        SRC.append(np.arange(len(net["i"])))
    superbox = [box[k] * reps[k] if box[k] is not None else None for k in range(3)]
    return {"res": res, "pos": pos, "eps": np.tile(net["eps"], nc), "i": np.concatenate(I), "j": np.concatenate(J),
            "r": np.concatenate(R), "J2": np.concatenate(J2), "carrier": net["carrier"], "src_edge": np.concatenate(SRC),
            "z_periodic": net.get("z_periodic", False), "reps": reps}, superbox


def random_field(pos, box, a, xi, rng, h=None, max_points=2e7):
    """Unit-variance Gaussian field at the positions with correlation a·exp(−r/ξ) (r > 0) plus an uncorrelated part
    1 − a. Spectral method on a grid spanning the box (non-periodic directions padded by 4ξ)."""
    n = len(pos)
    white = rng.standard_normal(n)
    if a <= 0:
        return white
    lo, hi = pos.min(0), pos.max(0)
    vecs, origin = [], lo.copy()
    for k in range(3):
        if box[k] is not None:
            vecs.append(np.asarray(box[k], float))
        else:
            e = np.zeros(3)
            e[k] = (hi[k] - lo[k]) + 4 * xi + 1.0
            origin[k] = lo[k] - 2 * xi - 0.5
            vecs.append(e)
    M = np.array(vecs)                                            # rows: grid cell vectors
    L = np.linalg.norm(M, axis=1)
    h = h or max(min(xi / 2.0, 2.0), 0.5)
    while np.prod(np.ceil(L / h)) > max_points:
        h *= 1.25
    G = [int(max(np.ceil(l / h), 4)) for l in L]
    rec = 2 * np.pi * np.linalg.inv(M).T                          # reciprocal vectors (columns of inv(M).T)
    k1 = [np.fft.fftfreq(g) * g for g in G]
    KX, KY, KZ = np.meshgrid(*k1, indexing="ij")
    kvec = KX[..., None] * rec[:, 0] + KY[..., None] * rec[:, 1] + KZ[..., None] * rec[:, 2]
    k2 = (kvec ** 2).sum(-1)
    S = 8 * np.pi * xi ** 3 / (1 + k2 * xi * xi) ** 2
    W = rng.standard_normal(G)
    F = np.real(np.fft.ifftn(np.fft.fftn(W) * np.sqrt(S)))
    F = (F - F.mean()) / F.std()
    # trilinear interpolation in fractional coordinates
    frac = (pos - origin) @ np.linalg.inv(M)
    g = frac * np.array(G)
    i0 = np.floor(g).astype(int)
    t = g - i0
    val = np.zeros(n)
    for dx in (0, 1):
        for dy in (0, 1):
            for dz in (0, 1):
                w = (t[:, 0] if dx else 1 - t[:, 0]) * (t[:, 1] if dy else 1 - t[:, 1]) * (t[:, 2] if dz else 1 - t[:, 2])
                idx = [(i0[:, 0] + dx) % G[0], (i0[:, 1] + dy) % G[1], (i0[:, 2] + dz) % G[2]]
                val += w * F[idx[0], idx[1], idx[2]]
    val = (val - val.mean()) / (val.std() or 1.0)
    out = np.sqrt(a) * val + np.sqrt(1 - a) * white
    return (out - out.mean()) / out.std()


def resample_couplings(net0, big, rng, dr=0.5):
    """⟨J²⟩ of every tiled edge redrawn among the original edges of the same species pair, hop-length bin (dr) and
    orientation to the film normal (|cos θ_z| in thirds), so that anisotropic films keep their anisotropy."""
    res0 = np.array(net0["res"])
    d0 = np.linalg.norm(net0["r"], axis=1)
    cz = np.abs(net0["r"][:, 2]) / np.maximum(d0, 1e-9)            # orientation to the film normal: 3 bins
    ob = np.minimum((cz * 3).astype(int), 2)
    key0 = [(min(a, b), max(a, b), int(d / dr), int(o))
            for a, b, d, o in zip(res0[net0["i"]], res0[net0["j"]], d0, ob)]
    groups = {}
    for e, k in enumerate(key0):
        groups.setdefault(k, []).append(e)
    groups = {k: np.array(v) for k, v in groups.items()}
    src = big["src_edge"]
    J2 = np.empty(len(src))
    keys = [key0[e] for e in range(len(key0))]
    for e0 in range(len(key0)):
        m = src == e0
        pool = groups[keys[e0]]
        J2[m] = net0["J2"][rng.choice(pool, size=int(m.sum()))]
    return J2


def realize(net0, box, n, a, xi, stats, rng, couplings="resample"):
    """One random network of size n with the measured statistics."""
    big, superbox = tile(net0, box, n)
    g = random_field(big["pos"], superbox, a, xi, rng)
    res = np.array(big["res"])
    eps = np.empty(len(res))
    for s, st in stats.items():
        m = res == s
        eps[m] = st["mean"] + st["sigma"] * g[m]
    big["eps"] = eps
    if couplings == "resample":
        big["J2"] = resample_couplings(net0, big, rng)
    return big, superbox


# ---------------------------------------------------------------------------------------------- scan
def size_scan(net0, box, sizes, lam, lam_out, T, model="mlj", hw=0.2, seeds=3, couplings="resample",
              correlated=True, a_xi=None, seed=1, on_progress=None, temps=None):
    """μ (in-plane, or isotropic for z-periodic boxes) of random networks of each size; ablation without correlation.
    temps (v2.0): μ(T) of the frozen networks of the largest size (geometric mean over the realizations), fitted like
    experimental data — σ_GDM and E_a without the finite-size distortion of the original film."""
    from .filmkmc import zero_field_mobility
    z, stats = standardized(net0)
    if a_xi is None:
        r, C, cnt = correlation(net0["pos"], z, box)
        a, xi = fit_correlation(r, C, cnt)
        corr = {"r_A": r.tolist(), "C": [None if not np.isfinite(c) else float(c) for c in C], "count": cnt.tolist()}
    else:
        a, xi = a_xi
        corr = None
    if not correlated:
        a = 0.0
    rng = np.random.default_rng(seed)

    def mu_of(net):
        out = zero_field_mobility(net, lam, lam_out, T, model, hw)
        M = np.asarray(out["mu_tensor_cm2_Vs"])
        return float(np.trace(M) / 3) if net.get("z_periodic") else float((M[0, 0] + M[1, 1]) / 2)

    def mu_neff(net, t):
        out = zero_field_mobility(net, lam, lam_out, t, model, hw)
        M = np.asarray(out["mu_tensor_cm2_Vs"])
        mu = float(np.trace(M) / 3) if net.get("z_periodic") else float((M[0, 0] + M[1, 1]) / 2)
        return mu, float(out["n_eff_sites"])

    base = mu_of(net0)
    rows = []
    tscan = []
    for n in sizes:
        vals, neff = [], []
        for s in range(seeds):
            big, superbox = realize(net0, box, n, a, xi, stats, rng, couplings)
            m_, ne_ = mu_neff(big, T)
            vals.append(m_)
            neff.append(ne_)
            if temps and n == sizes[-1]:
                tscan.append([mu_neff(big, t) for t in temps])
            if on_progress:
                on_progress(n, s, vals[-1])
        lv = np.log(np.maximum(vals, 1e-300))
        L = float(np.mean([np.linalg.norm(b) for b in superbox if b is not None])) if any(
            b is not None for b in superbox) else 0.0
        rows.append({"n": int(n), "sites": int(len(big["eps"])), "edges": int(len(big["i"])), "L_A": L,
                     "mu": float(np.exp(lv.mean())), "mu_min": float(min(vals)), "mu_max": float(max(vals)),
                     "mu_all": [float(v) for v in vals], "n_eff_sites": float(np.mean(neff))})
    out = {"a": a, "xi_A": xi, "species": stats, "mu_original": base, "sizes": rows, "correlation": corr,
           "T": T, "model": model, "couplings": couplings, "correlated": bool(correlated)}
    out.update(extrapolate(rows))
    if tscan:
        out["mu_T"] = temperature_rows(temps, tscan, int(sizes[-1]))
        sig = max(st["sigma"] for st in stats.values())
        from .filmkmc import fit_temperature
        out["mu_T_fit"] = fit_temperature([x["T"] for x in out["mu_T"]], [x["mu"] for x in out["mu_T"]], sig,
                                          [x["n_eff_sites"] for x in out["mu_T"]])
    return out


def temperature_rows(temps, tscan, n):
    """Rows {T, mu (geometric mean over realizations), mu_min, mu_max, n_eff_sites} of μ(T) on the size-n networks."""
    rows = []
    for k, t in enumerate(temps):
        v = np.array([r[k][0] for r in tscan])
        ne = np.array([r[k][1] for r in tscan])
        rows.append({"T": float(t), "mu": float(np.exp(np.mean(np.log(np.maximum(v, 1e-300))))),
                     "mu_min": float(v.min()), "mu_max": float(v.max()), "n_eff_sites": float(ne.mean()), "n": n})
    return rows


def extrapolate(rows):
    """μ∞ from μ(L) = μ∞ + A/L over the (up to) three largest sizes; relative change between the two largest."""
    if len(rows) < 2:
        return {"mu_inf": rows[-1]["mu"] if rows else None, "rel_change_last": None, "converged": False}
    L = np.array([r["L_A"] for r in rows], float)
    mu = np.array([r["mu"] for r in rows], float)
    rel = float(abs(mu[-1] - mu[-2]) / mu[-1])
    sel = slice(max(0, len(rows) - 3), len(rows))
    if np.all(L[sel] > 0) and len(L[sel]) >= 2:
        X = np.vstack([np.ones(len(L[sel])), 1 / L[sel]]).T
        (m_inf, A), *_ = np.linalg.lstsq(X, mu[sel], rcond=None)
        m_inf = float(m_inf) if m_inf > 0 else float(mu[-1])
    else:
        m_inf = float(mu[-1])
    return {"mu_inf": m_inf, "rel_change_last": rel, "converged": bool(rel < 0.1)}


def plot(path, res, res_unc=None):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    fig, axs = plt.subplots(1, 2, figsize=(8.6, 3.4))
    ax = axs[0]
    L = [r["L_A"] / 10 for r in res["sizes"]]
    mu = [r["mu"] for r in res["sizes"]]
    err = [[max(r["mu"] - r["mu_min"], 0.0) for r in res["sizes"]],
           [max(r["mu_max"] - r["mu"], 0.0) for r in res["sizes"]]]
    ax.errorbar(L, mu, yerr=err, fmt="o-", color="#3C5DA8", capsize=3, label="correlated energies")
    if res_unc:
        ax.plot([r["L_A"] / 10 for r in res_unc["sizes"]], [r["mu"] for r in res_unc["sizes"]], "s--", color="#C8423B",
                label="uncorrelated")
    ax.axhline(res["mu_original"], color="k", lw=0.8, ls=":", label="original film")
    if res.get("mu_inf"):
        ax.axhline(res["mu_inf"], color="#3C5DA8", lw=0.8, ls="--", label="μ∞ (fit)")
    ax.set_xscale("log")
    ax.set_yscale("log")
    ax.set_xlabel("box length L (nm)")
    ax.set_ylabel("μ (cm²/Vs)")
    ax.legend(fontsize=7, frameon=False)
    ax = axs[1]
    if res.get("correlation"):
        r = np.array(res["correlation"]["r_A"])
        C = np.array([np.nan if c is None else c for c in res["correlation"]["C"]], float)
        ax.plot(r / 10, C, "o", ms=3, color="0.4", label="film")
        rr = np.linspace(r.min(), r.max(), 200)
        ax.plot(rr / 10, res["a"] * np.exp(-rr / res["xi_A"]), color="#3C5DA8",
                label=f"a = {res['a']:.2f}, ξ = {res['xi_A'] / 10:.2f} nm")
        ax.axhline(0, color="k", lw=0.5)
        ax.set_xlabel("r (nm)")
        ax.set_ylabel("C(r)")
        ax.legend(fontsize=7, frameon=False)
    fig.tight_layout()
    fig.savefig(path, dpi=200)
    plt.close(fig)


def site_energy_sigma_check(net, T):
    """Gaussian estimate of the equilibrium energy −σ²/kT (for the report)."""
    _, stats = standardized(net)
    host = max(stats, key=lambda s: stats[s]["n"])
    return -stats[host]["sigma"] ** 2 / (KB_EV * T)
