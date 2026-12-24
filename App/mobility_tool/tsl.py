"""Thermally stimulated luminescence (TSL) glow curves from a density of states (tsl).

TSL measures the energetic disorder directly: carriers made at low temperature relax into the deep tail of the DOS,
the film is heated at a constant rate and the light of recombining carriers released from the tail is recorded.
Comparing whole glow curves (peak temperature, width, initial rise) is a stricter test of a computed DOS than a single
σ value.

Model (transport-energy picture of hopping in a disordered DOS, multiple trapping with recombination):
  * transport energy E_tr(T): the energy that maximizes the upward hopping rate from a deep site,
        (2 / 3α) (4π/3)^(−1/3) N(E_tr)^(−4/3) g(E_tr) = 1 / kT,   N(E) = ∫_{−∞}^{E} g dE';
    hop distance r_tr = (4π/3 N(E_tr))^(−1/3);
  * release rate from energy E:  k(E, T) = ν0 exp(−2 r_tr/α) exp(−(E_tr − E)/kT)  (E < E_tr);
  * after excitation and a dwell t_dwell at T0, carriers have relaxed by downward hops into the tail below E_d,
    where the next deeper state is just within reach: N(E_d) (4π/3) r_max³ = 1, r_max = (α/2) ln(ν0 t_dwell)
    (occupation ∝ g(E) below E_d, smoothly cut);
  * heating T = T0 + β t: carriers released at the rate Σ k f either recombine (probability p_rec per release, the
    light) or are retrapped below E_tr in proportion to the DOS, so the population keeps thermalizing deeper while
    the film warms up — the reason glow curves are broad.
The DOS is a Gaussian of width σ or the histogram (smoothed) of computed site energies, e.g. the hole or electron
energies of film-sites / site-disorder, so non-Gaussian tails show up in the curve. Energies are hole-like here:
deep states are low E; for holes give −IE-type energies or use --flip.
"""
import math

import numpy as np

KB_EV = 8.617333262e-5


def gaussian_dos(sigma, n0_cm3, grid):
    g = np.exp(-0.5 * (grid / sigma) ** 2) / (sigma * math.sqrt(2 * math.pi))
    return g * n0_cm3


def sample_dos(energies, n0_cm3, grid, bw=None):
    """Smoothed histogram (Gaussian kernel, Silverman bandwidth unless bw) of site energies (eV), centred at 0."""
    e = np.asarray(energies, float)
    e = e - e.mean()
    if bw is None:
        bw = 1.06 * e.std() * len(e) ** (-0.2)
    g = np.exp(-0.5 * ((grid[:, None] - e[None]) / bw) ** 2).sum(1) / (len(e) * bw * math.sqrt(2 * math.pi))
    return g * n0_cm3, float(e.std()), float(bw)


def transport_energy(grid, g_A3, T, alpha_A):
    """E_tr(T) and r_tr (Å) for a DOS g (states per Å³ per eV) on the energy grid."""
    dE = grid[1] - grid[0]
    N = np.cumsum(g_A3) * dE
    kT = KB_EV * T
    with np.errstate(divide="ignore", invalid="ignore"):
        lhs = 2 / (3 * alpha_A) * (4 * math.pi / 3) ** (-1 / 3) * N ** (-4 / 3) * g_A3
    ok = np.where((N > 0) & np.isfinite(lhs))[0]
    # lhs decreases from the deep tail upwards: E_tr where lhs crosses 1/kT
    target = 1.0 / kT
    k = ok[np.argmax(lhs[ok] <= target)] if np.any(lhs[ok] <= target) else ok[-1]
    Etr = float(grid[k])
    r = float((4 * math.pi / 3 * N[k]) ** (-1 / 3))
    return Etr, r


def glow(grid, g_cm3, nu0=1e12, alpha_A=2.0, beta=0.1, T0=5.0, Tmax=300.0, dT=0.25, t_dwell=600.0, p_rec=0.01):
    """TSL glow curve. g_cm3: DOS (cm⁻³ eV⁻¹) on the grid (eV). Returns dict with T, I (normalized), E_tr(T), E_d,
    peak temperature, half width, initial-rise activation energy and the mean energy of the released carriers."""
    g = np.asarray(g_cm3, float) * 1e-24                      # Å⁻³ eV⁻¹
    dE = grid[1] - grid[0]
    Ts = np.arange(T0, Tmax + 0.5 * dT, dT)
    dt = dT / beta
    # relaxation during the dwell by downward hops (tunnelling, no activation needed at T0): carriers reach states
    # down to E_d where the next deeper state is just within the reach r_max = (α/2) ln(ν0 t_dwell)
    N = np.cumsum(g) * dE
    r_max = 0.5 * alpha_A * math.log(max(nu0 * t_dwell, math.e))
    kd = int(np.searchsorted(N, 1.0 / (4 * math.pi / 3 * r_max ** 3)))
    Ed = float(grid[min(kd, len(grid) - 1)])
    sig_eff = math.sqrt(max(float((g * grid ** 2).sum() / g.sum() - ((g * grid).sum() / g.sum()) ** 2), 1e-12))
    width = max(3 * KB_EV * T0, 0.1 * sig_eff)
    f0 = g * dE / (1 + np.exp((grid - Ed) / width))             # occupation of the tail below E_d
    if f0.sum() <= 0:
        raise ValueError("no occupied tail states after the dwell (DOS too narrow or dwell too long)")
    f0 /= f0.sum()
    f = f0.copy()
    I, Etr_T, Erel = [], [], []
    for T in Ts:
        Etr, r = transport_energy(grid, g, T, alpha_A)
        k = nu0 * math.exp(-2 * r / alpha_A) * np.exp(-np.clip(Etr - grid, 0, None) / (KB_EV * T))
        w = g * (grid < Etr)
        w = w / w.sum() if w.sum() > 0 else g / g.sum()
        # implicit step of multiple trapping: release k f, a fraction p_rec recombines (light), the rest is
        # retrapped in the states below E_tr in proportion to the DOS
        d = 1 + k * dt
        A = float((k * f / d).sum())
        B = float((k * w / d).sum())
        R = A / (1 - dt * (1 - p_rec) * B)
        f = (f + dt * (1 - p_rec) * R * w) / d
        I.append(p_rec * R)
        Erel.append(float((k * f * grid).sum() / max((k * f).sum(), 1e-300)))
        Etr_T.append(Etr)
    I = np.array(I)
    if I.max() <= 0:
        raise ValueError("no glow in the temperature range: raise --tmax")
    In = I / I.max()
    kp = int(np.argmax(I))
    above = np.where(In >= 0.5)[0]
    fwhm = float(Ts[above[-1]] - Ts[above[0]]) if len(above) else 0.0
    # initial rise: ln I vs 1/T on the low-temperature side of the main peak, after the last minimum before it
    # (an early shoulder from the carriers left at E_d is skipped), up to 30% of the peak
    first = int(np.argmax(In > 0.01))
    kmin = first + int(np.argmin(In[first:kp + 1])) if kp > first else kp
    floor = max(0.02, 1.5 * float(In[kmin]))
    lo = [i for i in range(kmin, kp) if floor <= In[i] <= 0.3]
    Ea = None
    if len(lo) >= 3:
        p = np.polyfit(1 / Ts[lo], np.log(I[lo]), 1)
        Ea = float(-p[0] * KB_EV)
    released = 1 - float(f.sum())
    return {"T_K": Ts.tolist(), "I": In.tolist(), "E_tr_eV": Etr_T, "E_released_eV": Erel, "E_d_eV": Ed,
            "T_peak_K": float(Ts[kp]), "fwhm_K": fwhm, "E_initial_rise_eV": Ea, "released_fraction": released,
            "params": {"nu0": nu0, "alpha_A": alpha_A, "beta_K_s": beta, "T0_K": T0, "t_dwell_s": t_dwell,
                       "p_rec": p_rec}}


def sigma_from_peak(T_peak, n0_cm3, lo=0.03, hi=0.25, **kw):
    """σ of a Gaussian DOS whose glow peaks at T_peak (bisection; peak temperature rises with σ)."""
    grid_of = lambda s: np.linspace(-7 * s, 3 * s, 1201)        # noqa: E731

    def tp(s):
        gr = grid_of(s)
        return glow(gr, gaussian_dos(s, n0_cm3, gr), **kw)["T_peak_K"]
    a, b = lo, hi
    ta, tb = tp(a), tp(b)
    if not (ta <= T_peak <= tb):
        raise ValueError(f"peak {T_peak:g} K outside the range of σ {lo:g}–{hi:g} eV ({ta:.0f}–{tb:.0f} K)")
    for _ in range(30):
        m = 0.5 * (a + b)
        if tp(m) < T_peak:
            a = m
        else:
            b = m
        if b - a < 2e-4:
            break
    return 0.5 * (a + b)


def read_exp(path):
    """Measured glow curve: two columns T / K, intensity (any units)."""
    rows = []
    for ln in open(path, encoding="utf-8", errors="ignore"):
        s = ln.replace(",", " ").split()
        try:
            rows.append((float(s[0]), float(s[1])))
        except (ValueError, IndexError):
            continue
    if len(rows) < 3:
        raise ValueError(f"{path}: need at least 3 rows T, I")
    a = np.array(sorted(rows))
    return a[:, 0], a[:, 1] / a[:, 1].max()


def read_energies(path, column=None):
    """Site energies (eV) from a CSV/text file: the named column, or the first numeric column."""
    import csv
    with open(path, encoding="utf-8", errors="ignore") as fh:
        rows = list(csv.reader(fh))
    head = rows[0]
    try:
        [float(x) for x in head if x.strip()]
        data, names = rows, None
    except ValueError:
        data, names = rows[1:], [h.strip() for h in head]
    if column is not None and names is None:
        raise ValueError(f"{path}: no header line, give the energies in the first column")
    j = names.index(column) if column is not None else None
    vals = []
    for r in data:
        if not r:
            continue
        if j is None:
            for x in r:
                try:
                    vals.append(float(x))
                    break
                except ValueError:
                    continue
        else:
            try:
                vals.append(float(r[j]))
            except (ValueError, IndexError):
                continue
    if len(vals) < 20:
        raise ValueError(f"{path}: fewer than 20 site energies")
    return np.array(vals)
