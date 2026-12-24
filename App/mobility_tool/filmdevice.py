"""Transport across the film (z) as measured: time of flight (TOF) on a device built from the z-periodic cell of
film-kmc (site-disorder / film-couplings with --z-period).

Device: the periodic cell repeated n_z times along z (thickness L = n_z L_z), periodic in x, y; carriers are
injected in a thin layer at the bottom (photogeneration, not thermalized), the bottom electrode blocks, the top one
collects (hops leaving the top are absorbed). Field along +z for holes, −z for electrons, so that the carriers drift
towards the collecting electrode.

Exact (single carrier, master equation; no KMC):
  first-passage moments   (D − K) τ = 1,  (D − K) m₂ = 2τ  (D: total rates, K: rates between device sites)
                          t̄ = p₀·τ, σ_t² = p₀·m₂ − t̄²;  μ_mean = L / (F t̄)
  transient               dp/dt = Q p by implicit time stepping;  current I(t) = vᵀp(t) / L  (v_i = Σ_j k_ij Δz_ij,
                          Ramo), collected charge A(t) = ∫ eᵀp dt (e_i: rate of absorption at the top).
Transit time as in experiments: intersection of the pre- and post-transit asymptotes of log I – log t (dispersive
transients) and t½ (half of the charge collected); μ = L / (F t_tr). Thickness series show non-equilibrium
transport (μ_TOF decreasing with L until the carriers have relaxed in the DOS).
The same cell is repeated along z (periodic disorder): use a cell thicker than the correlation length, or several
frames (frame-mode each) for independent copies.
"""
import numpy as np

from . import filmkmc as K


def z_period(net):
    """Length of the z period of a z-periodic network (Å) from the image hops; None for a slab."""
    pos = net["pos"]
    dz = net["r"][:, 2] - (pos[net["j"], 2] - pos[net["i"], 2])
    m = np.abs(dz) > 3.0
    if not m.any():
        return None
    return float(np.median(np.abs(dz[m])))


def stack(net, n_z, field_z, lam, lam_out, T, model="mlj", hw=0.2):
    """Device of n_z copies along z with rates in a field along z (V/cm, sign as given). Returns dict with
    z (Å), directed edges (i, j, dz, k) between device sites, exit rates at the top, n, L."""
    Lz = z_period(net)
    if Lz is None:
        raise ValueError("the network is not periodic in z (use --z-period in site-disorder and film-couplings)")
    i, j, r, k = K.edge_rates(net, lam, lam_out, T, model, hw, (0.0, 0.0, field_z))
    pos = net["pos"]
    img = np.round((r[:, 2] - (pos[j, 2] - pos[i, 2])) / Lz).astype(int)   # copy offset of the target
    n = len(pos)
    z0 = pos[:, 2] - pos[:, 2].min()
    I, J, DZ, KK = [], [], [], []
    exit_rate = np.zeros(n * n_z)
    for c in range(n_z):
        t = c + img
        ok = (t >= 0) & (t < n_z)
        I.append(i[ok] + c * n)
        J.append(j[ok] + t[ok] * n)
        DZ.append(r[ok, 2])
        KK.append(k[ok])
        top = t >= n_z                                     # leaves the device at the top: collected
        np.add.at(exit_rate, i[top] + c * n, k[top])       # (hops out of the bottom are blocked: dropped)
    I, J, DZ, KK = (np.concatenate(x) for x in (I, J, DZ, KK))
    z = np.concatenate([z0 + c * Lz for c in range(n_z)])
    # current of the exit hops (Ramo): their dz
    vz_exit = np.zeros(n * n_z)
    c = n_z - 1
    top = (c + img) >= n_z
    np.add.at(vz_exit, i[top] + c * n, k[top] * r[top, 2])
    return {"i": I, "j": J, "dz": DZ, "k": KK, "exit": exit_rate, "vz_exit": vz_exit, "z": z, "n": n * n_z,
            "L": n_z * Lz, "Lz": Lz, "n_cell": n}


def _generator(dev):
    """Q (forward, dp/dt = Q p) and the total escape rates D."""
    from scipy.sparse import coo_matrix
    n = dev["n"]
    D = np.zeros(n)
    np.add.at(D, dev["i"], dev["k"])
    D += dev["exit"]
    Q = coo_matrix((dev["k"], (dev["j"], dev["i"])), shape=(n, n)).tocsc()
    return Q, D


def injection(dev, depth=10.0):
    """Uniform initial occupation of the sites within depth Å of the bottom."""
    p0 = (dev["z"] <= dev["z"].min() + depth).astype(float)
    if p0.sum() == 0:
        p0[np.argmin(dev["z"])] = 1.0
    return p0 / p0.sum()


def first_passage(dev, p0):
    """Mean and standard deviation of the transit time (s)."""
    from scipy.sparse import diags
    from scipy.sparse.linalg import splu
    Q, D = _generator(dev)
    A = (diags(D) - Q.T).tocsc()                          # (D − K) acting on τ (backward equation)
    lu = splu(A)
    tau = lu.solve(np.ones(dev["n"]))
    m2 = lu.solve(2 * tau)
    t = float(p0 @ tau)
    var = float(p0 @ m2) - t * t
    return t, float(np.sqrt(max(var, 0.0)))


def transient(dev, p0, t_first, t_max, m=64, stop=0.999):
    """Photocurrent I(t) (A per carrier, e·Σ p v_z / L), collected fraction A(t) and the times, from t_first/m up to
    t_max or until the fraction stop is collected. Time stepping of dp/dt = Q p with an L-stable two-stage method of
    second order; the step doubles after every m steps, so that one factorization serves a whole octave of time.
    The charge that has left plus the charge inside stays 1 to rounding. (The numerical inversion of the Laplace
    transform used before v2.21.0 diverges for long devices: with a field the generator is strongly non-normal and
    its resolvent grows exponentially at Re s < 0.)"""
    from scipy.sparse import diags, identity
    from scipy.sparse.linalg import splu
    Q, D = _generator(dev)
    G = (Q - diags(D)).tocsc()
    n = dev["n"]
    v = (np.bincount(dev["i"], dev["k"] * dev["dz"], minlength=n) + dev["vz_exit"]) / dev["L"]   # 1/s
    e = dev["exit"]
    g = 1 - 1 / np.sqrt(2)
    Id = identity(n, format="csc")
    p, dt, t, a = np.array(p0, float), t_first / m, 0.0, 0.0
    T, cur, col = [], [], []
    while t < t_max and a < stop:
        # diagonally dominant by columns: symmetric ordering without pivoting (faster, less fill)
        lu = splu((Id - g * dt * G).tocsc(), permc_spec="MMD_AT_PLUS_A", diag_pivot_thresh=0.01,
                  options={"SymmetricMode": True})
        for _ in range(m):
            k1 = lu.solve(G @ p)
            k2 = lu.solve(G @ (p + (1 - g) * dt * k1))
            a += dt * float((1 - g) * (e @ (p + g * dt * k1)) + g * (e @ (p + dt * ((1 - g) * k1 + g * k2))))
            p = p + dt * ((1 - g) * k1 + g * k2)
            t += dt
            T.append(t)
            cur.append(float(v @ p))
            col.append(a)
            if a >= stop:
                break
        dt *= 2
    return np.array(T), np.array(cur), np.array(col)


def transit_from_transient(times, I_t, A_t):
    """t½ (half of the charge collected) and t_tr from the intersection of the asymptotes of log I vs log t."""
    out = {"t_half_s": None, "t_asym_s": None}
    A = np.asarray(A_t)
    if A.max() >= 0.5:
        k = int(np.argmax(A >= 0.5))
        if k > 0:
            x0, x1 = np.log(times[k - 1]), np.log(times[k])
            out["t_half_s"] = float(np.exp(x0 + (0.5 - A[k - 1]) / (A[k] - A[k - 1]) * (x1 - x0)))
        else:
            out["t_half_s"] = float(times[0])
    I_t = np.asarray(I_t)
    ok = I_t > 1e-3 * I_t.max()                            # below: tail ended / noise floor of the inversion
    if ok.sum() >= 6:
        lt, li = np.log(np.asarray(times)[ok]), np.log(I_t[ok])
        sl = np.gradient(li, lt)
        cross = np.where(sl < -1)[0]
        if len(cross) and 1 < cross[0] < len(lt) - 1:
            c = cross[0]
            pre = slice(0, max(c - 1, 2))
            post = slice(c, len(lt))
            if post.stop - post.start >= 2:
                a1 = np.polyfit(lt[pre], li[pre], 1)
                a2 = np.polyfit(lt[post], li[post], 1)
                if a1[0] != a2[0]:
                    out["t_asym_s"] = float(np.exp((a2[1] - a1[1]) / (a1[0] - a2[0])))
                    out["slopes"] = [float(a1[0]), float(a2[0])]
    return out


def tof(net, thickness_nm, field_V_cm, lam, lam_out, T, model="mlj", hw=0.2, depth=10.0, n_times=28,
        transient_curve=True):
    """TOF of one carrier type at one thickness and field. Returns dict with t_mean, μ_mean, t½, μ½, t_asym, μ_asym,
    the dispersion σ_t / t̄ and the transient."""
    Lz = z_period(net)
    if Lz is None:
        raise ValueError("the network is not periodic in z (use --z-period in site-disorder and film-couplings)")
    n_z = max(1, int(round(thickness_nm * 10 / Lz)))
    sign = 1.0 if net["carrier"] == "hole" else -1.0
    dev = stack(net, n_z, sign * field_V_cm, lam, lam_out, T, model, hw)   # both carriers drift towards +z
    p0 = injection(dev, depth)
    t, st = first_passage(dev, p0)
    if not np.isfinite(t) or t <= 0:
        raise ValueError("TOF: the mean transit time is not finite (hopping rates underflow to zero: unphysical "
                         "λ or site energies, or no path across the device)")
    Lcm = dev["L"] * 1e-8
    out = {"thickness_nm": dev["L"] / 10, "copies": n_z, "sites": dev["n"], "field_V_cm": field_V_cm,
           "t_mean_s": t, "t_std_s": st, "dispersion": st / t if t > 0 else None,
           "mu_mean": Lcm / (field_V_cm * t) if t > 0 else None}
    if transient_curve:
        # dispersive transients: half of the charge can arrive long before the mean transit time
        T_, I_, A_ = transient(dev, p0, 1e-5 * t, 20 * t)
        out["t_half_s"] = float(np.interp(0.5, A_, T_)) if A_[-1] >= 0.5 else None
        lo = min(1e-3 * t, 0.02 * (out["t_half_s"] or t))
        tc = out["t_half_s"] or t
        times = np.unique(np.r_[np.geomspace(max(lo, T_[0]), T_[-1], max(n_times, 12)),
                                np.geomspace(max(0.4 * tc, T_[0]), min(2.5 * tc, T_[-1]), 14)])   # dense around it
        I_t, A_t = np.interp(times, T_, I_), np.interp(times, T_, A_)
        tr = transit_from_transient(times, I_t, A_t)
        tr["t_half_s"] = out["t_half_s"]
        out.update(times_s=times.tolist(), current=I_t.tolist(), collected=A_t.tolist(), **tr)
        for key, name in (("t_half_s", "mu_half"), ("t_asym_s", "mu_asym")):
            out[name] = Lcm / (field_V_cm * out[key]) if out.get(key) else None
    return out


def tangent_transit(times, I_t, t_ref, before=30.0, after=8.0):
    """Transit time as read from a log I – log t plot of a measured transient: the intersection of the two straight
    lines fitted to the window t_ref/before … t_ref·after. Returns (t, slope before, slope after, rms of the fit in
    ln I); the slopes add up to about −2 for dispersive transport, the first is near 0 for a plateau."""
    times, I_t = np.asarray(times, float), np.asarray(I_t, float)
    x = np.linspace(np.log(max(t_ref / before, times[0])), np.log(min(t_ref * after, times[-1])), 120)
    y = np.interp(x, np.log(times), np.log(np.maximum(I_t, 1e-300)))
    best = None
    for c in x[10:-10]:
        M = np.c_[np.ones_like(x), x, np.maximum(x - c, 0)]
        b = np.linalg.lstsq(M, y, rcond=None)[0]
        r = float(((M @ b - y) ** 2).sum())
        if best is None or r < best[0]:
            best = (r, c, b)
    r, c, b = best
    return float(np.exp(c)), float(b[1]), float(b[1] + b[2]), float(np.sqrt(r / len(x)))


def tof_film(net0, box, a, xi, stats, thickness_nm, fields, lam, lam_out, T, model="mlj", hw=0.2, seeds=8, seed=1,
             lateral=1, depth=10.0, m=32, on_progress=None):
    """TOF of a film whose disorder does not repeat along z, evaluated like the experiment.

    Each of the seeds is a device of the full thickness (tof() repeats one cell along z: the carriers meet the same
    traps again and the transport looks non-dispersive): random energies with the correlation a, ξ of the film and
    resampled couplings (stochnet.realize), lateral × lateral cells wide. A real electrode covers many such columns,
    so the photocurrents of the seeds are averaged before the transit time is read. Fields in V/cm, > 0.
    Returns {"thickness_nm", "sites", "seeds", "rows": [{"F", "mu_tangent", "mu_half", "slopes", "fit_rms",
    "ln_se" (bootstrap error of ln μ_tangent), "times_s", "current", "collected"}]}."""
    from . import stochnet as SN
    if box[2] is None:
        raise ValueError("the network is not periodic in z (use --z-period in site-disorder and film-couplings)")
    n_z = max(2, int(round(thickness_nm * 10 / np.linalg.norm(box[2]))))
    sign = 1.0 if net0["carrier"] == "hole" else -1.0
    runs = {F: [] for F in fields}
    for s in range(seeds):
        net, _ = SN.realize(net0, box, (lateral, lateral, n_z), a, xi, stats, np.random.default_rng((seed, s)))
        for F in fields:
            dev = stack(net, 1, sign * F, lam, lam_out, T, model, hw)
            p0 = injection(dev, depth)
            t, _ = first_passage(dev, p0)
            if not np.isfinite(t) or t <= 0:
                raise ValueError("TOF: the mean transit time is not finite (hopping rates underflow to zero: "
                                 "unphysical λ or site energies, or no path across the device)")
            runs[F].append(transient(dev, p0, 1e-6 * t, 20 * t, m=m, stop=0.98))
            if on_progress:
                on_progress(s, F)
    L = dev["L"] * 1e-8
    rows = []
    for F, R in runs.items():
        grid = np.geomspace(max(r[0][0] for r in R), max(r[0][-1] for r in R), 600)
        # after its last step (98 % collected) a device contributes no further current
        cur = np.array([np.interp(grid, r[0], r[1], right=0.0) for r in R])
        A = np.mean([np.interp(grid, r[0], r[2], right=1.0) for r in R], axis=0)
        t_half = float(np.interp(0.5, A, grid))
        end = min(r[0][-1] for r in R)                     # window: only times reached by every device
        after = float(np.clip(end / t_half, 1.5, 8.0))
        t_k, s1, s2, rms = tangent_transit(grid, cur.mean(0), t_half, after=after)
        se = None
        if len(R) > 2:
            rng = np.random.default_rng(0)
            b = [np.log(tangent_transit(grid, cur[rng.integers(0, len(R), len(R))].mean(0), t_half, after=after)[0])
                 for _ in range(40)]
            se = float(np.std(b))
        keep = np.unique(np.linspace(0, len(grid) - 1, 80).astype(int))
        rows.append({"F": float(F), "mu_tangent": L / (F * t_k), "mu_half": L / (F * t_half), "slopes": [s1, s2],
                     "fit_rms": rms, "ln_se": se, "times_s": grid[keep].tolist(),
                     "current": cur.mean(0)[keep].tolist(), "collected": A[keep].tolist()})
    return {"thickness_nm": L * 1e7, "sites": int(dev["n"]), "seeds": int(seeds), "rows": rows}


def plot_transients(path, result):
    """Averaged photocurrents of tof_film in the log–log plot used to read the transit time (dotted lines)."""
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    fig, ax = plt.subplots(figsize=(4.6, 3.4))
    colors = plt.cm.viridis(np.linspace(0.0, 0.8, max(len(result["rows"]), 1)))
    for x, col in zip(result["rows"], colors):
        t, cur = np.array(x["times_s"]) * 1e6, np.array(x["current"]) * 1.602176634e-19 * 1e15
        ok = cur > cur.max() * 1e-6
        ax.loglog(t[ok], cur[ok], color=col, lw=1.4, label=f"{x['F']:.3g} V/cm")
        ax.axvline(result["thickness_nm"] * 1e-7 / (x["F"] * x["mu_tangent"]) * 1e6, color=col, lw=0.8, ls=":")
    ax.set_xlabel("time / µs")
    ax.set_ylabel("photocurrent per carrier / fA")
    ax.legend(frameon=False, fontsize=8)
    fig.tight_layout()
    fig.savefig(path, dpi=200)
    plt.close(fig)
    return path
