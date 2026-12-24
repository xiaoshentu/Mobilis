"""Vibronic absorption, fluorescence and phosphorescence spectra from the TVCF correlation functions, with peak,
FWHM and Stokes shift, optional Gaussian (inhomogeneous) broadening and comparison with measured spectra.

Line shapes (photon energy E):
    absorption      ε(E) ∝ E · σ_abs(E)      S0 → S1 (initial S0)
    fluorescence    I(E) ∝ E³ · σ_em(E)      S1 → S0, photon counts per energy (spontaneous emission)
    phosphorescence I(E) ∝ E³ · σ(E)         T1 → S0 (Franck–Condon shape)
Spectra per wavelength use the Jacobian dE/dλ: I(λ) = I(E) E² / hc.
"""
import numpy as np

from .tvcf import Correlator, Pair

HC = 1239.841984            # eV·nm


def to_nm(E, I):
    """Per-energy spectrum → per-wavelength spectrum on increasing λ (normalized to 1)."""
    E = np.asarray(E, float)
    lam = HC / E
    Il = np.asarray(I, float) * E ** 2 / HC
    o = np.argsort(lam)
    lam, Il = lam[o], Il[o]
    return lam, Il / max(Il.max(), 1e-300)


def broaden(E, I, fwhm_mev):
    """Gaussian convolution (FWHM in meV) on a uniform energy grid."""
    if not fwhm_mev:
        return np.asarray(I, float)
    E = np.asarray(E, float)
    dE = E[1] - E[0]
    sig = fwhm_mev / 1000 / 2.354820045
    m = int(np.ceil(5 * sig / dE))
    k = np.exp(-0.5 * (np.arange(-m, m + 1) * dE / sig) ** 2)
    out = np.convolve(np.asarray(I, float), k / k.sum(), mode="same")
    return out


def peak_fwhm(x, y):
    """Peak position and full width at half maximum of the main band (linear interpolation)."""
    x, y = np.asarray(x, float), np.asarray(y, float)
    k = int(np.argmax(y))
    half = y[k] / 2
    i = k
    while i > 0 and y[i] > half:
        i -= 1
    j = k
    while j < len(y) - 1 and y[j] > half:
        j += 1
    if y[i] > half or y[j] > half:
        return float(x[k]), float("nan")

    def cross(a, b):
        return x[a] + (half - y[a]) * (x[b] - x[a]) / (y[b] - y[a])
    return float(x[k]), float(abs(cross(j - 1, j) - cross(i, i + 1)))


def _width_at(x, y, frac):
    """Full width of the main band at frac × maximum (nan if the band does not fall below it on both sides)."""
    x, y = np.asarray(x, float), np.asarray(y, float)
    k = int(np.argmax(y))
    lev = y[k] * frac
    i, j = k, k
    while i > 0 and y[i] > lev:
        i -= 1
    while j < len(y) - 1 and y[j] > lev:
        j += 1
    if y[i] > lev or y[j] > lev:
        return float("nan"), float("nan"), float("nan")

    def cross(a, b):
        return x[a] + (lev - y[a]) * (x[b] - x[a]) / (y[b] - y[a])
    lo, hi = cross(i, i + 1), cross(j - 1, j)
    return float(hi - lo), float(x[k] - lo), float(hi - x[k])


def _shoulder(x, y, side, floor=0.25):
    """First shoulder or secondary maximum on one side of the main peak (side −1: lower x, +1: higher x): the
    point where the slope, after its steepest value, flattens to < 35 % of it while the band is still above
    floor × maximum. Returns (height relative to the maximum, |x − x_peak|) or None."""
    y = np.asarray(y, float) / max(np.max(y), 1e-300)
    k = int(np.argmax(y))
    idx = range(k, -1, -1) if side < 0 else range(k, len(y))
    idx = list(idx)
    if len(idx) < 5:
        return None
    yy = y[idx]
    sl = -np.diff(yy)                      # positive while the band falls away from the peak
    steep = 0.0
    for m in range(1, len(sl)):
        if yy[m] < floor:
            return None
        steep = max(steep, sl[m - 1])
        if steep > 0 and yy[m] < 0.97 and sl[m] < 0.35 * steep:
            return float(yy[m]), float(abs(x[idx[m]] - x[k]))
    return None


def band_shape(E, I):
    """FWHM of the main band and how much it depends on the half-height line: widths at 0.45 / 0.55 of the
    maximum, the first shoulder on each side, and a main-peak width that does not run into a shoulder (the side
    with a shoulder above 0.4 is replaced by the mirrored half-width of the other side). Energies in meV."""
    E, I = np.asarray(E, float), np.asarray(I, float)
    w, l, h = _width_at(E, I, 0.5)
    w45 = _width_at(E, I, 0.45)[0]
    w55 = _width_at(E, I, 0.55)[0]
    sh = {"low": _shoulder(E, I, -1), "high": _shoulder(E, I, +1)}
    main, mirrored = w, None
    for side, half, other in (("low", l, h), ("high", h, l)):
        s = sh[side]
        if s and s[0] > 0.4 and s[1] < half:
            main, mirrored = 2 * other, side
    sens = (w45 - w55) / w if w == w and w > 0 else float("nan")
    out = {"fwhm_meV": 1000 * w, "fwhm_045_meV": 1000 * w45, "fwhm_055_meV": 1000 * w55,
           "half_low_meV": 1000 * l, "half_high_meV": 1000 * h, "main_peak_fwhm_meV": 1000 * main,
           "main_peak_mirrored_side": mirrored,
           "shoulders": {k: (None if v is None else {"height": v[0], "offset_meV": 1000 * v[1]}) for k, v in sh.items()},
           "fwhm_sensitivity": sens, "warnings": []}
    if (sens == sens and sens > 0.3) or (mirrored and w > 1.25 * main):
        out["warnings"].append(
            f"FWHM depends on where the half-height line crosses a shoulder: {1000 * w55:.0f} meV at 0.55, "
            f"{1000 * w:.0f} at 0.50, {1000 * w45:.0f} at 0.45 of the maximum; compare the main-peak width "
            f"({1000 * main:.0f} meV) and the band shape, not the FWHM alone")
    return out


def low_frequency_width(pair, T=300.0, cut_cm=200.0, s_soft=0.5):
    """Contribution of the low-frequency modes of the final state to the band width (displaced-oscillator
    estimate): σ² = Σ S ω² coth(ħω/2kT); the Gaussian FWHM 2.355 σ of all modes and of the modes below cut_cm,
    the λ share of those modes, and the soft modes with S > s_soft (large-amplitude torsions, sensitive to the
    harmonic approximation and to the environment)."""
    w = np.asarray(pair.w_f, float)                       # eV
    S = np.asarray(pair.huang_rhys_f(), float)
    kT = 8.617333262e-5 * T
    coth = 1.0 / np.tanh(np.clip(w, 1e-6, None) / (2 * kT))
    var = S * w ** 2 * coth
    cm = w / 1.239841984e-4
    low = cm < cut_cm
    lam = S * w
    soft = [{"freq_cm-1": float(c), "S": float(s), "lambda_meV": 1000 * float(s * ww)}
            for c, s, ww in sorted(zip(cm, S, w), key=lambda r: -r[1]) if s > s_soft]
    tot = float(var.sum())
    return {"cut_cm-1": cut_cm, "fwhm_gauss_all_meV": 1000 * 2.354820045 * np.sqrt(tot),
            "fwhm_gauss_low_meV": 1000 * 2.354820045 * np.sqrt(float(var[low].sum())),
            "variance_share_low": float(var[low].sum() / tot) if tot > 0 else 0.0,
            "lambda_meV": 1000 * float(lam.sum()), "lambda_low_meV": 1000 * float(lam[low].sum()),
            "soft_modes": soft}


def read_spectrum(path):
    """Two columns (x, intensity); x in nm if its values exceed 100, else in eV. Returns (E eV, I) normalized."""
    rows = []
    with open(path, encoding="utf-8-sig", errors="ignore") as fh:
        for line in fh:
            parts = [p for p in line.replace(",", " ").replace(";", " ").replace("\t", " ").split() if p]
            try:
                v = [float(p) for p in parts[:2]]
            except ValueError:
                continue
            if len(v) == 2:
                rows.append(v)
    if len(rows) < 5:
        raise ValueError(f"{path}: fewer than 5 numeric rows (x, intensity)")
    a = np.array(rows)
    x, y = a[:, 0], a[:, 1]
    if np.median(x) > 100:                       # nm → eV, per-nm intensity → per-eV
        E = HC / x
        y = y * x ** 2 / HC
    else:
        E = x
    o = np.argsort(E)
    E, y = E[o], y[o]
    return E, y / max(y.max(), 1e-300)


def band(pair, T, dE, mu=None, ht=None, kind="emission", damping_fs=500.0, e_grid=None, fwhm_mev=0.0):
    """One vibronic band. pair: initial → final; dE = E_i − E_f (eV, < 0 for absorption). Returns E, I (normalized)."""
    corr = Correlator(pair, T, damping_fs, emax=abs(dE) + 1.0)
    if mu is None and ht is None:
        C = corr.run({"fc": "fc"})["fc"]
    else:
        mu0 = np.atleast_1d(np.asarray(mu if mu is not None else 1.0, float))
        mu0 = np.array([0.0, 0.0, float(mu0[0])]) if mu0.size == 1 else mu0
        G = np.zeros((pair.n, 3)) if ht is None else np.asarray(ht, float).reshape(pair.n, 3)
        C = corr.run({"fc": "fc", "mu": ("coord", mu0, G)})["mu"]
    lam = max(pair.lambda_f(), pair.lambda_i(), 0.02)
    e0 = abs(dE)
    if e_grid is None:
        lo, hi = (e0 - 6 * lam - 0.6, e0 + 0.4) if kind != "absorption" else (e0 - 0.4, e0 + 6 * lam + 0.6)
        e_grid = np.linspace(max(lo, 0.05), hi, 2400)
    if kind == "absorption":
        sig = corr.lineshape(C, dE, -e_grid)
        I = e_grid * sig
    else:
        sig = corr.lineshape(C, dE, e_grid)
        I = e_grid ** 3 * sig
    I = broaden(e_grid, np.clip(I, 0, None), fwhm_mev)
    return e_grid, I / max(I.max(), 1e-300)


def summarize(E, I):
    pe, we = peak_fwhm(E, I)
    lam, Il = to_nm(E, I)
    pl, wl = peak_fwhm(lam, Il)
    return {"peak_eV": pe, "fwhm_meV": 1000 * we, "peak_nm": pl, "fwhm_nm": wl}


def compare(E, I, Ex, Ix, shift=False):
    """Calculated against measured band: peak and FWHM differences; with shift=True the calculated band is moved
    onto the measured peak before the shapes are compared (overlap = ∫ I Ix / √(∫I² ∫Ix²) on the measured grid)."""
    sc, sx = summarize(E, I), summarize(Ex, Ix)
    d = sx["peak_eV"] - sc["peak_eV"] if shift else 0.0
    Ii = np.interp(Ex, E + d, I, left=0.0, right=0.0)
    ov = float((Ii * Ix).sum() / np.sqrt((Ii ** 2).sum() * (Ix ** 2).sum())) if Ii.any() else 0.0
    return {"calc": sc, "exp": sx, "d_peak_meV": 1000 * (sc["peak_eV"] - sx["peak_eV"]),
            "d_peak_nm": sc["peak_nm"] - sx["peak_nm"], "d_fwhm_meV": sc["fwhm_meV"] - sx["fwhm_meV"],
            "d_fwhm_nm": sc["fwhm_nm"] - sx["fwhm_nm"], "shift_meV": 1000 * d, "overlap": ov}


def emitter_spectra(s0, s1, t1=None, T=300.0, e_s1=None, e_t1=None, mu=None, ht=None, damping_fs=500.0,
                    fwhm_mev=0.0, floor_cm=0.0, atoms=None, freeze_below=0.0, curvilinear=False, env=None,
                    duschinsky="full"):
    """Absorption (S0→S1), fluorescence (S1→S0) and, with t1, phosphorescence (T1→S0) from freq fchk files."""
    fk = dict(floor_cm=floor_cm, atoms=atoms, freeze_below=freeze_below, curvilinear=curvilinear, env=env,
              duschinsky=duschinsky)
    em = Pair.from_fchk(s1, s0, label_i="S1", label_f="S0", **fk)
    e1 = e_s1 if e_s1 is not None else em.dE_fchk
    if e1 is None:
        raise ValueError("no total energies in the fchk files: give the adiabatic S1 energy")
    out = {"fluorescence": band(em, T, e1, mu, ht, "emission", damping_fs, fwhm_mev=fwhm_mev)}
    out["low_frequency"] = {"fluorescence": low_frequency_width(em, T)}
    out["absorption"] = band(em.swapped(), T, -e1, None, None, "absorption", damping_fs, fwhm_mev=fwhm_mev)
    if t1:
        ph = Pair.from_fchk(t1, s0, label_i="T1", label_f="S0", **fk)
        et = e_t1 if e_t1 is not None else ph.dE_fchk
        out["phosphorescence"] = band(ph, T, et, None, None, "emission", damping_fs, fwhm_mev=fwhm_mev)
        out["low_frequency"]["phosphorescence"] = low_frequency_width(ph, T)
    out["E00_S1_eV"] = e1
    return out


def plot(ax, bands, exps=None, unit="nm"):
    colors = {"absorption": "#3b6fb6", "fluorescence": "#d1495b", "phosphorescence": "#2a9d8f"}
    for name, (E, I) in bands.items():
        x, y = to_nm(E, I) if unit == "nm" else (E, I)
        ax.plot(x, y, color=colors.get(name, "k"), lw=1.6, label=f"{name} (calc.)")
    for name, (E, I) in (exps or {}).items():
        x, y = to_nm(E, I) if unit == "nm" else (E, I)
        ax.plot(x, y, color=colors.get(name, "k"), lw=1.0, ls="--", label=f"{name} (exp.)")
    ax.set_xlabel("wavelength / nm" if unit == "nm" else "energy / eV")
    ax.set_ylabel("normalized intensity")
    ax.legend(fontsize=7, frameon=False)
