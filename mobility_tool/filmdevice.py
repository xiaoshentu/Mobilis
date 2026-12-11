"""Transport across the film (z) as measured: time of flight (TOF) on a device built from the z-periodic cell of
film-kmc (site-disorder / film-couplings with --z-period).

Device: the periodic cell repeated n_z times along z (thickness L = n_z L_z), periodic in x, y; carriers are
injected in a thin layer at the bottom (photogeneration, not thermalized), the bottom electrode blocks, the top one
collects (hops leaving the top are absorbed). Field along +z for holes, −z for electrons, so that the carriers drift
towards the collecting electrode.

Exact (single carrier, master equation; no KMC):
  first-passage moments   (D − K) τ = 1,  (D − K) m₂ = 2τ  (D: total rates, K: rates between device sites)
                          t̄ = p₀·τ, σ_t² = p₀·m₂ − t̄²;  μ_mean = L / (F t̄)
  transient (Laplace)     p̃(s) = (sI − Q)⁻¹ p₀;  current Ĩ(s) = vᵀp̃(s) / L  (v_i = Σ_j k_ij Δz_ij, Ramo),
                          collected charge Ã(s) = eᵀp̃(s)/s (e_i: rate of absorption at the top), inverted with
                          the fixed Talbot method (Abate & Valkó 2004) at log-spaced times.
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


def transient(dev, p0, times, M=18):
    """Photocurrent I(t) (A per carrier, e·Σ p v_z / L) and collected fraction A(t) at the given times."""
    from scipy.sparse import diags, identity
    from scipy.sparse.linalg import splu
    Q, D = _generator(dev)
    G = (Q - diags(D)).tocsc()
    v = np.zeros(dev["n"])
    np.add.at(v, dev["i"], dev["k"] * dev["dz"])
    v += dev["vz_exit"]
    v *= 1e-8 / (dev["L"] * 1e-8)                         # Å/s ÷ L(Å) → 1/s (current per carrier / e)
    e = dev["exit"]
    I_t, A_t = [], []
    Id = identity(dev["n"], format="csc")
    for t in times:
        r = 2 * M / (5 * t)
        th = np.arange(1, M) * np.pi / M
        cot = 1 / np.tan(th)
        s_k = r * th * (cot + 1j)
        sig = th + (th * cot - 1) * cot
        s_all = np.r_[r, s_k]
        Fi, Fa = [], []
        for s in s_all:
            ps = splu((s * Id - G).astype(complex)).solve(p0.astype(complex))
            Fi.append(v @ ps)
            Fa.append(e @ ps / s)
        Fi, Fa = np.array(Fi), np.array(Fa)
        w = np.exp(t * s_k) * (1 + 1j * sig)
        I_t.append(r / M * (0.5 * Fi[0].real * np.exp(r * t) + np.sum((w * Fi[1:]).real)))
        A_t.append(r / M * (0.5 * Fa[0].real * np.exp(r * t) + np.sum((w * Fa[1:]).real)))
    return np.array(I_t), np.array(A_t)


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
        times = np.unique(np.r_[np.logspace(np.log10(t) - 3, np.log10(t) + 1.3, n_times),
                                np.geomspace(0.4 * t, 2.5 * t, 14)])          # dense around the transit
        I_t, A_t = transient(dev, p0, times)
        tr = transit_from_transient(times, I_t, A_t)
        out.update(times_s=times.tolist(), current=I_t.tolist(), collected=A_t.tolist(), **tr)
        for key, name in (("t_half_s", "mu_half"), ("t_asym_s", "mu_asym")):
            out[name] = Lcm / (field_V_cm * out[key]) if out.get(key) else None
    return out
