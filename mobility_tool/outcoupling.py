"""Light outcoupling of an OLED: oscillating-dipole emission in a planar multilayer (plane-wave expansion).

Power dissipated per normalized in-plane wavevector u = k_∥/k_e by a dipole in the emitting layer (index n_e) at
distance z₊ from the stack above and z₋ from the stack below (Chance, Prock, Silbey; Neyts, JOSA A 15, 962 (1998);
Furno et al., PRB 85, 115205 (2012)), with a± = r± e^{2ik_z z±}, a = r₊ r₋ e^{2ik_z d}:

    K_v^TM = 3/2 Re[ u³/√(1−u²) (1 + a₊ᵖ)(1 + a₋ᵖ)/(1 − aᵖ) ]
    K_h^TM = 3/4 Re[ u √(1−u²) (1 − a₊ᵖ)(1 − a₋ᵖ)/(1 − aᵖ) ]
    K_h^TE = 3/4 Re[ u/√(1−u²) (1 + a₊ˢ)(1 + a₋ˢ)/(1 − aˢ) ]
    K = Θ (K_h^TE + K_h^TM) + (1 − Θ) K_v^TM,   F = ∫ K du  (Purcell factor; F = 1 in the bulk emitter medium)

rᵖ is the Fresnel coefficient of the magnetic field (a perfect mirror has rᵖ = +1, rˢ = −1). The flux into the
outer media (glass on one side, a metal or air on the other) follows from the stack transmission; the thick glass
substrate is incoherent, and its exit into air is counted with the Fresnel transmission of the glass/air interface.
Channels (fractions of F): air, substrate (trapped in the glass), waveguided (n_glass/n_e < u < 1 and stack absorption
for u < 1), evanescent / surface plasmons (u > 1). η_out = P_air / F.

Effective radiative efficiency in the cavity: q_eff = F q / (1 − q + F q) (the cavity changes k_r by F).
OLED: EQE = γ · η_exc · η_out with η_exc from the singlet / triplet kinetics with k_r → F k_r (eqe()).
"""
import csv
import re

import numpy as np

HC = 1239.841984

# Approximate optical constants n + ik as (λ nm, n, k) tables (isotropic). Metals: Rakić et al., Appl. Opt. 37, 5271
# (1998); ITO: sputtered films (König et al. ACS AMI 2014); organics: typical small-molecule films 1.70–1.85. Give
# measured data (ellipsometry) with nk-files for quantitative work.
NK = {
    "air": [(300, 1.0, 0.0), (900, 1.0, 0.0)],
    "glass": [(400, 1.530, 0.0), (500, 1.521, 0.0), (600, 1.516, 0.0), (800, 1.511, 0.0)],
    "ito": [(400, 2.06, 0.020), (450, 1.98, 0.010), (500, 1.92, 0.006), (550, 1.87, 0.005), (600, 1.83, 0.006),
            (700, 1.75, 0.010), (800, 1.66, 0.020)],
    "al": [(400, 0.49, 4.86), (450, 0.62, 5.47), (500, 0.77, 6.08), (550, 0.96, 6.69), (600, 1.20, 7.26),
           (700, 1.83, 8.31), (800, 2.80, 8.45)],
    "ag": [(400, 0.05, 2.10), (450, 0.04, 2.66), (500, 0.05, 3.13), (550, 0.06, 3.59), (600, 0.06, 4.00),
           (700, 0.08, 4.80), (800, 0.10, 5.50)],
    "lif": [(400, 1.395, 0.0), (800, 1.390, 0.0)],
    "liq": [(400, 1.72, 0.002), (500, 1.66, 0.0), (800, 1.62, 0.0)],
    "hatcn": [(400, 1.75, 0.01), (450, 1.70, 0.0), (550, 1.66, 0.0), (800, 1.62, 0.0)],
    "organic": [(400, 1.86, 0.002), (450, 1.80, 0.0), (500, 1.77, 0.0), (550, 1.75, 0.0), (650, 1.72, 0.0),
                (800, 1.70, 0.0)],
}
ALIASES = {"sio2": "glass", "substrate": "glass", "aluminum": "al", "aluminium": "al", "silver": "ag", "mgag": "ag"}


def nk(material, lam_nm, files=None):
    """Complex index of a material at λ (interpolated); unknown names are treated as organic films."""
    key = material.lower()
    if files and material in files:
        tab = files[material]
    else:
        key = ALIASES.get(key, key)
        tab = NK.get(key, NK["organic"])
    a = np.array(tab, float)
    return complex(np.interp(lam_nm, a[:, 0], a[:, 1]), np.interp(lam_nm, a[:, 0], a[:, 2]))


def read_nk(path):
    """λ (nm), n, k columns."""
    rows = []
    for line in open(path, encoding="utf-8-sig", errors="ignore"):
        p = line.replace(",", " ").split()
        try:
            rows.append(tuple(float(x) for x in p[:3]))
        except (ValueError, IndexError):
            continue
    if len(rows) < 2:
        raise ValueError(f"{path}: need at least two rows of λ n k")
    return sorted(rows)


def parse_stack(text):
    """'glass / ITO 50 / HATCN 5 / … / EML 15 / … / Al 100' (light exits through the first layer, the substrate;
    the last layer is semi-infinite, a thick metal). Returns [(name, thickness nm or None)], index of the EML."""
    layers = []
    for part in re.split(r"/|\n", text):
        p = part.strip()
        if not p:
            continue
        m = re.match(r"^(.*?)\s*\(?\s*([\d.]+)\s*(nm)?\s*\)?\s*$", p)
        if m and m.group(1):
            layers.append((m.group(1).strip(), float(m.group(2))))
        else:
            layers.append((p, None))
    if layers[0][1] is not None:                     # no explicit substrate: glass
        layers.insert(0, ("glass", None))
    if layers[-1][1] is not None:                    # last layer (cathode) taken as semi-infinite
        layers[-1] = (layers[-1][0], None)
    eml = [k for k, (n, _) in enumerate(layers) if n.lower().startswith("eml")]
    if len(eml) != 1:
        raise ValueError("the stack needs exactly one layer named EML (the emitting layer)")
    return layers, eml[0]


def _kz(n, kx, k0):
    v = np.sqrt((n * k0) ** 2 - kx ** 2 + 0j)
    return np.where(v.imag < 0, -v, v)


def _fresnel(n1, n2, kz1, kz2, pol):
    if pol == "s":
        return (kz1 - kz2) / (kz1 + kz2), 2 * kz1 / (kz1 + kz2)
    e1, e2 = n1 ** 2, n2 ** 2
    return (e2 * kz1 - e1 * kz2) / (e2 * kz1 + e1 * kz2), 2 * e2 * kz1 / (e2 * kz1 + e1 * kz2)


def stack_rt(ns, ds, kx, k0, pol):
    """Reflection r (at the first interface, seen from layer 0) and power transmission into the last
    (semi-infinite) medium. ns: indices from the emitting layer (0) outwards; ds: thicknesses (nm) of layers 1…N−2."""
    kz = [_kz(n, kx, k0) for n in ns]
    N = len(ns)
    r, t = _fresnel(ns[N - 2], ns[N - 1], kz[N - 2], kz[N - 1], pol)
    for j in range(N - 3, -1, -1):
        rij, tij = _fresnel(ns[j], ns[j + 1], kz[j], kz[j + 1], pol)
        ph = np.exp(1j * kz[j + 1] * ds[j])                       # ds[j]: thickness of layer j + 1
        den = 1 + rij * r * ph ** 2
        t = tij * t * ph / den
        r = (rij + r * ph ** 2) / den
    if pol == "s":
        num, den = np.real(kz[-1]), np.real(kz[0])
    else:
        num, den = np.real(kz[-1] / ns[-1] ** 2), np.real(kz[0] / ns[0] ** 2)
    with np.errstate(divide="ignore", invalid="ignore"):
        T = np.where(den > 1e-12 * np.abs(kz[0]).max(), num / np.where(den == 0, 1, den) * np.abs(t) ** 2, 0.0)
    return r, T


def dipole_power(stack, eml, lam_nm, z_frac=0.5, theta=2 / 3, files=None, nu=4000, umax=None):
    """K(u) and the outcoupling channels for one wavelength and one emitter position (fraction of the EML from
    the substrate side)."""
    names = [n for n, _ in stack]
    th = [d for _, d in stack]
    n = [nk("organic" if nm.lower().startswith("eml") else nm, lam_nm, files) for nm in names]
    ne = n[eml].real + 0j
    n[eml] = ne
    k0 = 2 * np.pi / lam_nm
    ke = ne.real * k0
    dE = th[eml]
    zm = z_frac * dE                                   # distance to the lower (substrate-side) interface
    zp = dE - zm
    umax = umax or min(300.0, max(2.5, 1.2 * max(abs(x.real) for x in n) / ne.real, 6.0 / (ke * max(min(zp, zm), 0.1))))
    # u = sin φ below 1 and u = cosh τ above 1 remove the 1/√(1−u²) singularity; w = du per node (midpoint rule)
    ph = (np.arange(nu) + 0.5) * (np.pi / 2) / nu
    ta = (np.arange(nu) + 0.5) * np.arccosh(umax) / nu
    u = np.concatenate([np.sin(ph), np.cosh(ta)])
    w = np.concatenate([np.cos(ph) * (np.pi / 2) / nu, np.sinh(ta) * np.arccosh(umax) / nu])
    kx = u * ke
    below = [n[eml]] + n[:eml][::-1]                   # towards the substrate (glass, semi-infinite)
    dbel = [th[k] for k in range(eml - 1, 0, -1)]
    above = n[eml:]                                    # towards the cathode (last layer semi-infinite)
    dab = [th[k] for k in range(eml + 1, len(n) - 1)]
    kz = _kz(ne, kx, k0)
    out = {}
    for pol in ("s", "p"):
        rm, Tm = stack_rt(below, dbel, kx, k0, pol)
        rp, Tp = stack_rt(above, dab, kx, k0, pol)
        am, ap = rm * np.exp(2j * kz * zm), rp * np.exp(2j * kz * zp)
        a = rm * rp * np.exp(2j * kz * dE)
        out[pol] = (am, ap, a, Tm, Tp)
    sq = np.sqrt(1 - u ** 2 + 0j)
    sq = np.where(sq.imag < 0, -sq, sq)
    am, ap, a, Tm, Tp = out["p"]
    Kv = 1.5 * np.real(u ** 3 / sq * (1 + ap) * (1 + am) / (1 - a))
    Khp = 0.75 * np.real(u * sq * (1 - ap) * (1 - am) / (1 - a))
    # flux into the substrate (u < 1 only): |1 ± a₊|² / |1 − a|² × T₋ × bulk half-space density
    prop = u < 1
    Pv = np.where(prop, 0.75 * np.real(u ** 3 / sq) * np.abs(1 + ap) ** 2 / np.abs(1 - a) ** 2 * Tm, 0)
    Pv_top = np.where(prop, 0.75 * np.real(u ** 3 / sq) * np.abs(1 + am) ** 2 / np.abs(1 - a) ** 2 * Tp, 0)
    Php_top = np.where(prop, 0.375 * np.real(u * sq) * np.abs(1 - am) ** 2 / np.abs(1 - a) ** 2 * Tp, 0)
    Php = np.where(prop, 0.375 * np.real(u * sq) * np.abs(1 - ap) ** 2 / np.abs(1 - a) ** 2 * Tm, 0)
    am, ap, a, Tm_s, Tp_s = out["s"]
    Khs = 0.75 * np.real(u / sq * (1 + ap) * (1 + am) / (1 - a))
    Phs = np.where(prop, 0.375 * np.real(u / sq) * np.abs(1 + ap) ** 2 / np.abs(1 - a) ** 2 * Tm_s, 0)
    Phs_top = np.where(prop, 0.375 * np.real(u / sq) * np.abs(1 + am) ** 2 / np.abs(1 - a) ** 2 * Tp_s, 0)
    Ptop = theta * (Phs_top + Php_top) + (1 - theta) * Pv_top
    K = theta * (Khs + Khp) + (1 - theta) * Kv
    Psub = theta * (Phs + Php) + (1 - theta) * Pv
    # glass → air (incoherent thick substrate): Fresnel transmission per polarization at the in-glass angle
    ng = n[0].real
    ua = 1.0 / ne.real                                  # air escape cone in u
    cos_g = np.sqrt(np.clip(1 - (u * ne.real / ng) ** 2, 0, 1))
    cos_a = np.sqrt(np.clip(1 - (u * ne.real) ** 2, 0, 1))
    ts = 1 - ((ng * cos_g - cos_a) / (ng * cos_g + cos_a + 1e-300)) ** 2
    tp = 1 - ((cos_g - ng * cos_a) / (cos_g + ng * cos_a + 1e-300)) ** 2
    Ts_air = np.where(u < ua, ts, 0)
    Tp_air = np.where(u < ua, tp, 0)
    Pair = theta * (Phs * Ts_air + Php * Tp_air) + (1 - theta) * Pv * Tp_air
    F = float((K * w).sum())
    ug = ng / ne.real
    res = {"lambda_nm": lam_nm, "z_frac": z_frac, "theta": theta, "F": F,
           "air": float((Pair * w).sum()) / F, "substrate": float(((Psub - Pair) * w).sum()) / F,
           "waveguide_absorption": float((np.where(u < 1, K - Psub, 0) * w).sum()) / F,
           "evanescent_spp": float((np.where(u >= 1, K, 0) * w).sum()) / F,
           "top": float((Ptop * w).sum()) / F, "u": u, "K": K, "P_sub": Psub, "P_top": Ptop, "P_air": Pair, "n_e": ne.real, "u_glass": ug, "u_air": ua}
    res["eta_out"] = res["air"]
    return res


def device(stack_text, spectrum=None, lam_nm=None, theta=2 / 3, z_fracs=(0.5,), files=None, q=1.0, nu=3000):
    """Spectrally (PL spectrum, per wavelength) and spatially (z_fracs in the EML) averaged channels, F, η_out and
    q_eff. spectrum: (λ nm, I(λ)); otherwise the single wavelength lam_nm."""
    stack, eml = parse_stack(stack_text)
    if spectrum is not None:
        lam, I = np.asarray(spectrum[0], float), np.clip(np.asarray(spectrum[1], float), 0, None)
        keep = I >= 0.02 * I.max()
        lam, I = lam[keep], I[keep]
        sel = np.linspace(0, len(lam) - 1, min(15, len(lam))).astype(int)
        lam, wts = lam[sel], I[sel] / I[sel].sum()
    else:
        lam, wts = np.array([float(lam_nm)]), np.array([1.0])
    acc = {k: 0.0 for k in ("F", "air", "substrate", "waveguide_absorption", "evanescent_spp")}
    for L, wl in zip(lam, wts):
        for z in z_fracs:
            r = dipole_power(stack, eml, L, z, theta, files, nu)
            # channels as powers (fraction × F) so that averages are over emitted photons
            acc["F"] += wl * r["F"] / len(z_fracs)
            for k in ("air", "substrate", "waveguide_absorption", "evanescent_spp"):
                acc[k] += wl * r[k] * r["F"] / len(z_fracs)
    F = acc["F"]
    out = {k: acc[k] / F for k in ("air", "substrate", "waveguide_absorption", "evanescent_spp")}
    out.update(F=F, eta_out=out["air"], theta=theta, stack=[f"{n}{'' if d is None else f' {d:g}'}" for n, d in stack],
               lambda_nm=[float(x) for x in lam], q=q, q_eff=F * q / (1 - q + F * q))
    return out


def eta_exc(k_r, k_nrS, k_isc, k_risc, k_nrT, F=1.0, singlet_fraction=0.25):
    """Photons per exciton (before outcoupling) of a TADF emitter under electrical excitation: a fraction
    singlet_fraction of the excitons forms in S1 (spin statistics 0.25), the rest in T1; two-state kinetics with
    k_r → F k_r. Returns (η_exc, PLQY in the cavity, PLQY without the cavity)."""
    def yields(fac):
        kr = fac * k_r
        kS = kr + k_nrS + k_isc
        kT = k_risc + k_nrT
        loop = (k_isc / kS) * (k_risc / kT)
        yS = (kr / kS) / (1 - loop)
        yT = (k_risc / kT) * yS
        return yS, yT
    yS, yT = yields(F)
    yS0, _ = yields(1.0)
    return singlet_fraction * yS + (1 - singlet_fraction) * yT, yS, yS0


def eqe(out, rates=None, plqy=None, chi=1.0, gamma=1.0, singlet_fraction=0.25):
    """EQE = γ η_exc η_out. With rates {k_r, k_nrS, k_isc, k_risc, k_nrT} the kinetics include the Purcell effect and
    singlet_fraction of the excitons start in S1; with plqy only: EQE = γ χ q_eff η_out (χ = 1 for complete triplet
    harvesting, χ = singlet fraction for a fluorescent emitter)."""
    F = out["F"]
    if rates:
        ex, plqy_cav, plqy0 = eta_exc(rates["k_r"], rates.get("k_nrS", 0.0), rates.get("k_isc", 0.0),
                                      rates.get("k_risc", 0.0), rates.get("k_nrT", 0.0), F, singlet_fraction)
        # out["air"] is a fraction of the power emitted in the cavity (F), each radiative decay at rate F k_r
        return {"EQE": gamma * ex * out["eta_out"], "eta_exc": ex, "PLQY_cavity": plqy_cav, "PLQY_free": plqy0,
                "F": F, "eta_out": out["eta_out"], "gamma": gamma, "singlet_fraction": singlet_fraction,
                "rates": {k: float(rates.get(k, 0.0)) for k in ("k_r", "k_nrS", "k_isc", "k_risc", "k_nrT")}}
    q = 1.0 if plqy is None else plqy
    qe = F * q / (1 - q + F * q)
    return {"EQE": gamma * chi * qe * out["eta_out"], "q_eff": qe, "PLQY_free": q, "F": F, "eta_out": out["eta_out"],
            "chi": chi, "gamma": gamma}


def rates_from_tadf(path, T=None):
    """k_r, k_nrS, k_ISC, k_RISC, k_nrT from a tadf --out JSON (the temperature closest to T)."""
    import json
    js = json.load(open(path, encoding="utf-8"))
    res = js["results"]
    r = min(res, key=lambda x: abs(x.get("T", 300) - (T or 300)))
    knrT = r.get("k_nr_T1", 0.0) + r.get("k_p_T1", 0.0)
    return {"k_r": r["k_r_S1"], "k_nrS": r.get("k_IC_S1", 0.0), "k_isc": r["k_ISC"], "k_risc": r["k_RISC"],
            "k_nrT": knrT, "T": r.get("T")}


def read_spectrum_nm(path):
    from .spectra import HC as _HC, read_spectrum
    E, I = read_spectrum(path)
    lam = _HC / E
    Il = I * E ** 2 / _HC
    o = np.argsort(lam)
    return lam[o], Il[o]


def write_profile(res, path):
    with open(path, "w", newline="") as fh:
        w = csv.writer(fh)
        w.writerow(["u", "K"])
        for a, b in zip(res["u"], res["K"]):
            w.writerow([f"{a:.5f}", f"{b:.6g}"])
