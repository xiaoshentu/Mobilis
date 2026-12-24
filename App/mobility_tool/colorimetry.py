# -*- coding: utf-8 -*-
"""Colorimetry of an emission spectrum and the angular colour shift of an OLED microcavity.

CIE 1931 2° colour-matching functions (5 nm table, linearly interpolated to 1 nm):
    X = ∫ P(λ) x̄ dλ, Y = ∫ P(λ) ȳ dλ, Z = ∫ P(λ) z̄ dλ,  x = X/(X+Y+Z), y = Y/(X+Y+Z)
    CIE 1976: u' = 4x/(−2x + 12y + 3), v' = 9y/(−2x + 12y + 3)
    luminous efficacy of radiation LER = 683.002 lm/W · Y / ∫P dλ (380–780 nm)
P(λ) is a radiometric (power) spectrum per wavelength. Spectra per energy are converted with the Jacobian
E²/hc; photon-count spectra get one more factor E (power = photons × E). Mobilis `spectrum` writes photon counts per
energy, so its columns are 'photon' spectra; calibrated spectrometers usually give power per nm.
Dominant wavelength and excitation purity relative to the white point (D65 by default); primaries of BT.2020,
DCI-P3, sRGB and NTSC 1953.

Angular emission of a planar OLED (outcouple's plane-wave expansion): with u = k∥/k_e = sin θ_air / n_e the power
into air per u, P_air(u, λ), gives the radiant intensity per solid angle in air
    I(θ, λ) ∝ s(λ) · (hc/λ) · P_air(u, λ) cos θ / (n_e² u)
(s: intrinsic photon emission spectrum of the emitter, P_air normalized to the emitter in the bulk medium), from
which x, y, u'v'(θ), Δu'v'(θ) = |u'v'(θ) − u'v'(0)| and the luminous intensity relative to a Lambertian source follow.
"""
import math

import numpy as np

HC = 1239.841984
KM = 683.002                                     # lm/W, photopic maximum

_CIE_X_5NM = np.array([
    0.001368, 0.002236, 0.004243, 0.007650, 0.014310, 0.023190, 0.043510, 0.077630, 0.134380,
    0.214770, 0.283900, 0.328500, 0.348280, 0.348060, 0.336200, 0.318700, 0.290800, 0.251100,
    0.195360, 0.142100, 0.095640, 0.057950, 0.032010, 0.014700, 0.004900, 0.002400, 0.009300,
    0.029100, 0.063270, 0.109600, 0.165500, 0.225750, 0.290400, 0.359700, 0.433450, 0.512050,
    0.594500, 0.678400, 0.762100, 0.842500, 0.916300, 0.978600, 1.026300, 1.056700, 1.062200,
    1.045600, 1.002600, 0.938400, 0.854450, 0.751400, 0.642400, 0.541900, 0.447900, 0.360800,
    0.283500, 0.218700, 0.164900, 0.121200, 0.087400, 0.063600, 0.046770, 0.032900, 0.022700,
    0.015840, 0.011359, 0.008111, 0.005790, 0.004109, 0.002899, 0.002049, 0.001440, 0.001000,
    0.000690, 0.000476, 0.000332, 0.000235, 0.000166, 0.000117, 0.000083, 0.000059, 0.000042,
])
_CIE_Y_5NM = np.array([
    0.000039, 0.000064, 0.000120, 0.000217, 0.000396, 0.000640, 0.001210, 0.002180, 0.004000,
    0.007300, 0.011600, 0.016840, 0.023000, 0.029800, 0.038000, 0.048000, 0.060000, 0.073900,
    0.090980, 0.112600, 0.139020, 0.169300, 0.208020, 0.258600, 0.323000, 0.407300, 0.503000,
    0.608200, 0.710000, 0.793200, 0.862000, 0.914850, 0.954000, 0.980300, 0.994950, 1.000000,
    0.995000, 0.978600, 0.952000, 0.915400, 0.870000, 0.816300, 0.757000, 0.694900, 0.631000,
    0.566800, 0.503000, 0.441200, 0.381000, 0.321000, 0.265000, 0.217000, 0.175000, 0.138200,
    0.107000, 0.081600, 0.061000, 0.044580, 0.032000, 0.023200, 0.017000, 0.011920, 0.008210,
    0.005723, 0.004102, 0.002929, 0.002091, 0.001484, 0.001047, 0.000740, 0.000520, 0.000361,
    0.000249, 0.000172, 0.000120, 0.000085, 0.000060, 0.000042, 0.000030, 0.000021, 0.000015,
])
_CIE_Z_5NM = np.array([
    0.006450, 0.010550, 0.020050, 0.036210, 0.067850, 0.110200, 0.207400, 0.371300, 0.645600,
    1.039050, 1.385600, 1.622960, 1.747060, 1.782600, 1.772110, 1.744100, 1.669200, 1.528100,
    1.287640, 1.041900, 0.812950, 0.616200, 0.465180, 0.353300, 0.272000, 0.212300, 0.158200,
    0.111700, 0.078250, 0.057250, 0.042160, 0.029840, 0.020300, 0.013400, 0.008750, 0.005750,
    0.003900, 0.002750, 0.002100, 0.001800, 0.001650, 0.001400, 0.001100, 0.001000, 0.000800,
    0.000600, 0.000340, 0.000240, 0.000190, 0.000100, 0.000050, 0.000030, 0.000020, 0.000010,
    0.000000, 0.000000, 0.000000, 0.000000, 0.000000, 0.000000, 0.000000, 0.000000, 0.000000,
    0.000000, 0.000000, 0.000000, 0.000000, 0.000000, 0.000000, 0.000000, 0.000000, 0.000000,
    0.000000, 0.000000, 0.000000, 0.000000, 0.000000, 0.000000, 0.000000, 0.000000, 0.000000,
])

_WL5 = np.arange(380.0, 785.0, 5.0)
WL = np.arange(380.0, 781.0, 1.0)
XB = np.interp(WL, _WL5, _CIE_X_5NM)
YB = np.interp(WL, _WL5, _CIE_Y_5NM)
ZB = np.interp(WL, _WL5, _CIE_Z_5NM)

GAMUTS = {
    "bt2020": {"R": (0.708, 0.292), "G": (0.170, 0.797), "B": (0.131, 0.046)},
    "dci-p3": {"R": (0.680, 0.320), "G": (0.265, 0.690), "B": (0.150, 0.060)},
    "srgb": {"R": (0.640, 0.330), "G": (0.300, 0.600), "B": (0.150, 0.060)},
    "ntsc": {"R": (0.670, 0.330), "G": (0.210, 0.710), "B": (0.140, 0.080)},
}
WHITES = {"d65": (0.31271, 0.32902), "e": (1 / 3, 1 / 3), "c": (0.31006, 0.31616)}


def _trapz(y, x):
    y, x = np.asarray(y, float), np.asarray(x, float)
    return float(((y[1:] + y[:-1]) * np.diff(x)).sum() / 2)


def uv_prime(x, y):
    d = -2 * x + 12 * y + 3
    return (4 * x / d, 9 * y / d) if abs(d) > 1e-12 else (0.0, 0.0)


def to_power_nm(x, I, x_unit="auto", quantity="auto"):
    """(λ nm increasing, power per nm) from a spectrum given per nm or per eV, as photons or power.
    auto: x > 100 → nm; quantity auto: per eV → photon (Mobilis spectrum), per nm → power. Returns also the
    choices made."""
    x, I = np.asarray(x, float), np.clip(np.asarray(I, float), 0, None)
    unit = x_unit if x_unit != "auto" else ("nm" if np.median(x) > 100 else "ev")
    q = quantity if quantity != "auto" else ("photon" if unit == "ev" else "power")
    if unit == "ev":
        lam = HC / x
        I = I * x ** 2 / HC                       # per energy → per wavelength
    else:
        lam = x
    if q == "photon":
        I = I * HC / lam                          # photons → power
    o = np.argsort(lam)
    return lam[o], I[o], unit, q


def _locus():
    s = XB + YB + ZB
    return XB / s, YB / s


def dominant(x, y, white="d65"):
    """Dominant wavelength (nm; negative: complementary wavelength of a purple) and excitation purity."""
    wx, wy = WHITES[white]
    lx, ly = _locus()
    dx, dy = x - wx, y - wy
    r = math.hypot(dx, dy)
    if r < 1e-9:
        return None, 0.0
    best = None
    for sgn in (1.0, -1.0):
        for i in range(len(WL) - 1):
            sx, sy = lx[i + 1] - lx[i], ly[i + 1] - ly[i]
            cr = sgn * dx * sy - sgn * dy * sx
            if abs(cr) < 1e-15:
                continue
            t = ((lx[i] - wx) * sy - (ly[i] - wy) * sx) / cr
            u = ((lx[i] - wx) * sgn * dy - (ly[i] - wy) * sgn * dx) / cr
            if t > 0 and 0 <= u <= 1 and (best is None or t < best[1]):
                best = (sgn * (WL[i] + u), t)
        if best is not None:
            break
    if best is None:
        return None, float("nan")
    lam, t = best
    purity = 1.0 / t if lam > 0 else float("nan")   # white + t·(x − x_w): t = 1 / purity on the locus
    return float(lam), float(purity)


def metrics(lam, P, gamut="bt2020", white="d65"):
    """Colour coordinates and efficacy of a power spectrum per nm."""
    g = gamut.lower()
    if g not in GAMUTS:
        raise ValueError(f"unknown gamut '{gamut}' (bt2020, dci-p3, srgb, ntsc)")
    s = np.interp(WL, lam, P, left=0.0, right=0.0)
    tot = _trapz(s, WL)
    if tot <= 0:
        raise ValueError("the spectrum has no intensity between 380 and 780 nm")
    X, Y, Z = _trapz(s * XB, WL), _trapz(s * YB, WL), _trapz(s * ZB, WL)
    x, y = X / (X + Y + Z), Y / (X + Y + Z)
    u, v = uv_prime(x, y)
    dl, pur = dominant(x, y, white)
    near, dxy, duv = None, 1e9, None
    for name, (px, py) in GAMUTS[g].items():
        d = math.hypot(x - px, y - py)
        if d < dxy:
            pu, pv = uv_prime(px, py)
            near, dxy, duv = name, d, math.hypot(u - pu, v - pv)
    k = int(np.argmax(s))
    half = s >= s[k] / 2
    idx = np.where(half)[0]
    return {"x": x, "y": y, "u_prime": u, "v_prime": v, "X": X, "Y": Y, "Z": Z, "LER_lm_W": KM * Y / tot,
            "peak_nm": float(WL[k]), "fwhm_nm": float(WL[idx[-1]] - WL[idx[0]]) if idx.size > 1 else 0.0,
            "dominant_nm": dl, "purity": pur, "gamut": g, "nearest_primary": near, "delta_xy_primary": dxy,
            "delta_uv_primary": duv, "fraction_outside_380_780": max(0.0, 1 - tot / max(_trapz(P, lam), 1e-300))}


def angular_spectra(stack_text, lam, P, theta=2 / 3, z_fracs=(0.5,), files=None, angles=None, n_lam=41, nu=3000):
    """Radiant intensity per solid angle in air I(θ, λ) (power per nm, same scale for all angles) of an OLED stack
    for the emitter power spectrum P(λ); λ sampled at n_lam points of the emission band for the cavity factor."""
    from . import outcoupling as OC
    angles = np.arange(0, 85, 5.0) if angles is None else np.asarray(angles, float)
    stack, eml = OC.parse_stack(stack_text)
    lam, P = np.asarray(lam, float), np.asarray(P, float)
    band = lam[P >= 0.01 * P.max()]
    lg = np.linspace(max(band.min(), 380.0), min(band.max(), 780.0), n_lam)
    fac = np.zeros((len(angles), len(lg)))
    for j, L in enumerate(lg):
        for z in z_fracs:
            r = OC.dipole_power(stack, eml, L, z, theta, files, nu)
            u, Pa = r["u"], r["P_air"]
            sel = u < 1
            us, ps = u[sel], Pa[sel]
            o = np.argsort(us)
            us, ps = us[o], ps[o] / us[o]
            ne = r["n_e"]
            ua = np.sin(np.radians(angles)) / ne
            fac[:, j] += np.interp(np.maximum(ua, us[0]), us, ps, right=0.0) * np.cos(np.radians(angles)) / ne ** 2 \
                / len(z_fracs)
    photons = P * lam / HC                                  # photon spectrum of the emitter (per nm)
    I = np.array([photons * (HC / lam) * np.interp(lam, lg, fac[i]) for i in range(len(angles))])
    return angles, I


def angular_color(angles, lam, I, gamut="bt2020", white="d65"):
    """Colour per angle, Δu'v' from the normal direction, luminous intensity relative to 0° and to a Lambertian."""
    i0 = int(np.argmin(np.abs(angles)))
    m0 = metrics(lam, I[i0], gamut, white)
    rows = []
    for a, spec in zip(angles, I):
        m = metrics(lam, spec, gamut, white)
        rel = m["Y"] / m0["Y"] if m0["Y"] > 0 else float("nan")
        c = math.cos(math.radians(a))
        rows.append({"angle_deg": float(a), "x": m["x"], "y": m["y"], "u_prime": m["u_prime"], "v_prime": m["v_prime"],
                     "delta_uv": math.hypot(m["u_prime"] - m0["u_prime"], m["v_prime"] - m0["v_prime"]),
                     "peak_nm": m["peak_nm"], "I_rel": rel, "lambertian_ratio": rel / c if c > 1e-6 else float("nan"),
                     "LER_lm_W": m["LER_lm_W"]})
    within = [r for r in rows if r["angle_deg"] <= 60 + 1e-9]
    worst = max(within, key=lambda r: r["delta_uv"]) if within else rows[0]
    return {"rows": rows, "max_delta_uv_0_60": worst["delta_uv"], "angle_max_delta_uv": worst["angle_deg"]}


def plot_cie(points, path, gamut="bt2020", title="", path_points=None):
    """CIE 1931 diagram with the spectral locus, the gamut triangle and labelled points [(label, x, y)];
    path_points: [(x, y)] drawn as a line (angular colour path)."""
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    lx, ly = _locus()
    fig, ax = plt.subplots(figsize=(4.4, 4.6))
    ax.plot(np.append(lx, lx[0]), np.append(ly, ly[0]), color="0.2", lw=1.0)
    for w in (460, 480, 500, 520, 540, 560, 580, 600, 620):
        i = int(w - 380)
        ax.annotate(f"{w}", (lx[i], ly[i]), fontsize=6, color="0.4", xytext=(3, 2), textcoords="offset points")
    g = GAMUTS[gamut.lower()]
    gx = [g[k][0] for k in "RGBR"]
    gy = [g[k][1] for k in "RGBR"]
    ax.plot(gx, gy, "--", color="0.5", lw=0.9, label=gamut.upper())
    if path_points:
        ax.plot([p[0] for p in path_points], [p[1] for p in path_points], "-", color="#3b6fb6", lw=1.2, ms=2,
                marker="o", label="0° → max angle")
    for (lab, x, y), c in zip(points, ("#d1495b", "#2a9d8f", "#e9a03b", "#6a4c93", "#3b6fb6")):
        ax.scatter([x], [y], s=22, color=c, zorder=5, label=f"{lab} ({x:.3f}, {y:.3f})")
    ax.set_xlim(0, 0.8)
    ax.set_ylim(0, 0.9)
    ax.set_aspect("equal")
    ax.set_xlabel("x")
    ax.set_ylabel("y")
    ax.legend(fontsize=6.5, frameon=False, loc="upper right")
    if title:
        ax.set_title(title, fontsize=9)
    fig.tight_layout()
    fig.savefig(path, dpi=300)
    plt.close(fig)


def plot_angular(ang, path, title=""):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    r = ang["rows"]
    a = [x["angle_deg"] for x in r]
    fig, ax1 = plt.subplots(figsize=(4.8, 3.3))
    ax1.plot(a, [x["delta_uv"] for x in r], "o-", ms=3, color="#d1495b", label="Δu'v'")
    ax1.set_xlabel("viewing angle / °")
    ax1.set_ylabel("Δu'v' (from 0°)", color="#d1495b")
    ax1.set_ylim(bottom=0)
    ax2 = ax1.twinx()
    ax2.plot(a, [x["I_rel"] for x in r], "s-", ms=3, color="#3b6fb6", label="I(θ)/I(0)")
    ax2.plot(a, np.cos(np.radians(a)), "--", color="0.5", lw=0.9, label="Lambertian")
    ax2.set_ylabel("luminous intensity / I(0)", color="#3b6fb6")
    ax2.set_ylim(0, max(1.15, max(x["I_rel"] for x in r) * 1.05))
    h1, l1 = ax1.get_legend_handles_labels()
    h2, l2 = ax2.get_legend_handles_labels()
    ax1.legend(h1 + h2, l1 + l2, fontsize=7, frameon=False, loc="upper left")
    if title:
        ax1.set_title(title, fontsize=9)
    fig.tight_layout()
    fig.savefig(path, dpi=300)
    plt.close(fig)
