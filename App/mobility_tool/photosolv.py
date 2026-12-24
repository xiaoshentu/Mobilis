# -*- coding: utf-8 -*-
"""Solvent and polarisation photophysics (v2.5): solvatochromism / host polarity (solvato) and fluorescence
anisotropy (pl-aniso).

solvato — point dipole in a spherical cavity of radius a (reaction field). With R(x) = 2(x − 1)/[(2x + 1) a³],
R_or = R(ε) − R(n²) (orientational part) and Δμ = μ_e − μ_g:

    E_abs  = E_abs⁰ − (μ_g·Δμ) R_or − ½(|μ_e|² − |μ_g|²) R(n²)      (solvent oriented for the ground state)
    E_em   = E_em⁰  − (μ_e·Δμ) R_or − ½(|μ_e|² − |μ_g|²) R(n²)      (solvent relaxed around the excited state)
    Stokes = |Δμ|² R_or = 2|Δμ|²/a³ · Δf,   Δf = (ε − 1)/(2ε + 1) − (n² − 1)/(2n² + 1)

By default the electronic term ½(|μ_e|² − |μ_g|²) R(n²) is left out: a point dipole without its own
polarizability overestimates it, and in the usual Lippert–Mataga treatment (solute polarizability ≈ a³/2) it is
largely cancelled; it then belongs to the constant gas → solution offset, like the error of the functional.
--electronic includes it.

T1 is treated like a second emitting state with its own dipole μ_T (a CT triplet follows S1, a locally excited
triplet stays close to the ground state), so ΔE_ST changes with the polarity of the solvent or host. In a rigid
film the orientational relaxation around the excited state may be incomplete: --relax f scales the excited-state
part of R_or (f = 1 full relaxation, f = 0 frozen at the ground-state orientation). Measured series (solvent,
abs, PL): the Stokes shift is fitted against Δf and the slope gives |Δμ| for the same cavity radius.

pl-aniso — fundamental anisotropy r₀ = (3cos²β − 1)/5 from the angle β between the absorbing (S0 geometry, state
N) and the emitting (S1 geometry) transition dipoles, the two frames superposed on the heavy atoms. In solution:
Perrin r = r₀/(1 + τ/θ), θ = ηV/(k_BT) (sphere, stick boundary). In a rigid film: energy migration between
identical molecules (Förster radius R₀) is simulated by a random walk on random sites at the density of the
given weight fraction; each emitting molecule keeps the correlation ⟨P2(cos γ)⟩ with the initially excited one,
r = r₀⟨P2(cos γ)⟩ (isotropic orientations: only emission from the excited molecule itself keeps r₀).
"""
import csv
import math
import re

import numpy as np

EV_D2_A3 = 0.624151          # 1 D²/Å³ (4πε₀ units) in eV
CM_PER_EV = 8065.54429
HC_NM = 1239.841984
AU_TO_D = 2.541746
KB_J = 1.380649e-23
NA = 6.02214076e23

# ε (static), n (sodium D), η / cP at 20–25 °C; textbook values
SOLVENTS = {
    "hexane": (1.88, 1.375, 0.30), "cyclohexane": (2.02, 1.426, 0.89), "dodecane": (2.01, 1.422, 1.34),
    "toluene": (2.38, 1.497, 0.56), "benzene": (2.27, 1.501, 0.60), "p-xylene": (2.27, 1.496, 0.61),
    "dioxane": (2.21, 1.422, 1.18), "diethyl ether": (4.33, 1.353, 0.22), "chloroform": (4.81, 1.446, 0.54),
    "chlorobenzene": (5.62, 1.524, 0.75), "ethyl acetate": (6.02, 1.372, 0.42), "2-methf": (6.97, 1.406, 0.46),
    "thf": (7.58, 1.407, 0.46), "dichloromethane": (8.93, 1.424, 0.41), "o-dichlorobenzene": (9.93, 1.551, 1.32),
    "acetone": (20.7, 1.359, 0.31), "ethanol": (24.5, 1.361, 1.07), "methanol": (32.7, 1.329, 0.54),
    "acetonitrile": (35.9, 1.344, 0.34), "dmf": (36.7, 1.430, 0.79), "dmso": (46.7, 1.479, 1.99),
    "glycerol": (42.5, 1.474, 934.0),
}
# rigid hosts of doped films: ε, n (viscosity not used)
HOSTS = {"zeonex": (2.3, 1.53, None), "ps": (2.55, 1.59, None), "pmma": (3.6, 1.49, None)}
ALIASES = {"dcm": "dichloromethane", "ch2cl2": "dichloromethane", "mecn": "acetonitrile", "acn": "acetonitrile",
           "etoac": "ethyl acetate", "meoh": "methanol", "etoh": "ethanol", "chex": "cyclohexane",
           "2-methyltetrahydrofuran": "2-methf", "tetrahydrofuran": "thf", "chcl3": "chloroform",
           "polystyrene": "ps", "dichlorobenzene": "o-dichlorobenzene", "odcb": "o-dichlorobenzene"}
DEFAULT_SERIES = ["cyclohexane", "toluene", "chloroform", "ethyl acetate", "thf", "dichloromethane", "acetone",
                  "acetonitrile"]


# ---------------------------------------------------------------------------------------------- media
def medium(spec):
    """'toluene' | 'pmma' | 'name:eps:n[:eta]' → (name, eps, n, eta_cP or None)."""
    s = spec.strip()
    if ":" in s:
        p = s.split(":")
        eta = float(p[3]) if len(p) > 3 and p[3] else None
        return p[0], float(p[1]), float(p[2]), eta
    k = ALIASES.get(s.lower(), s.lower())
    if k in SOLVENTS:
        return k, *SOLVENTS[k]
    if k in HOSTS:
        return k, *HOSTS[k]
    raise ValueError(f"unknown solvent or host '{spec}': give name:eps:n (known: "
                     f"{', '.join(sorted(SOLVENTS) + sorted(HOSTS))})")


def r_field(x, a):
    return 2.0 * (x - 1.0) / ((2.0 * x + 1.0) * a ** 3)


def delta_f(eps, n):
    return (eps - 1) / (2 * eps + 1) - (n * n - 1) / (2 * n * n + 1)


# ---------------------------------------------------------------------------------------------- outputs
_DIP_G = re.compile(r"Dipole moment \(field-independent basis, Debye\):\s*\n\s*X=\s*(\S+)\s+Y=\s*(\S+)\s+Z=\s*(\S+)")
_DIP_O = re.compile(r"Total Dipole Moment\s*:\s*(\S+)\s+(\S+)\s+(\S+)")


def read_dipole(path):
    """Last permanent dipole (Debye, vector) of a Gaussian or ORCA output; with the geometry it refers to."""
    txt = open(path, encoding="utf-8", errors="ignore").read()
    m = list(_DIP_G.finditer(txt))
    if m:
        mu = np.array([float(v) for v in m[-1].groups()])
        geo = _geometry_before(txt, m[-1].start())
        return mu, geo, "gaussian"
    m = list(_DIP_O.finditer(txt))
    if m:
        mu = np.array([float(v) for v in m[-1].groups()]) * AU_TO_D
        return mu, _orca_geometry(txt), "orca"
    raise ValueError(f"{path}: no dipole moment found")


def _geometry_before(txt, pos):
    from .gaussian_io import ELEMENTS
    head = txt[:pos]
    k = max(head.rfind("Standard orientation:"), head.rfind("Input orientation:"))
    if k < 0:
        return None
    sym, X = [], []
    for ln in head[k:].splitlines()[5:]:
        if ln.strip().startswith("---"):
            break
        p = ln.split()
        sym.append(ELEMENTS[int(p[1])])
        X.append([float(v) for v in p[3:6]])
    return sym, np.array(X)


def _orca_geometry(txt):
    k = txt.rfind("CARTESIAN COORDINATES (ANGSTROEM)")
    if k < 0:
        return None
    sym, X = [], []
    for ln in txt[k:].splitlines()[2:]:
        p = ln.split()
        if len(p) != 4:
            break
        sym.append(p[0])
        X.append([float(v) for v in p[1:]])
    return sym, np.array(X)


def read_s1_energy(path, state=1):
    from .expspec import read_td_sticks
    E, f = read_td_sticks(path)
    if len(E) < state:
        raise ValueError(f"{path}: state {state} not found")
    return float(E[state - 1]), float(f[state - 1])


def read_t1_energy(path):
    txt = open(path, encoding="utf-8", errors="ignore").read()
    m = re.findall(r"Excited State\s+\d+:\s+Triplet\S*\s+(-?\d+\.\d+)\s+eV", txt)
    return float(m[0]) if m else None


def kabsch_rotation(P, Q):
    """Rotation R with R·(P − p̄) ≈ (Q − q̄)."""
    P0, Q0 = P - P.mean(0), Q - Q.mean(0)
    H = P0.T @ Q0
    U, S, Vt = np.linalg.svd(H)
    d = np.sign(np.linalg.det(Vt.T @ U.T))
    D = np.diag([1.0, 1.0, d])
    R = Vt.T @ D @ U.T
    rmsd = float(np.sqrt(((P0 @ R.T - Q0) ** 2).sum(1).mean()))
    return R, rmsd


def to_frame(vec, geo_from, geo_to):
    """Rotate a vector given in the frame of geo_from into the frame of geo_to (heavy atoms, same order)."""
    if geo_from is None or geo_to is None:
        return vec, None
    s1, X1 = geo_from
    s2, X2 = geo_to
    if len(s1) != len(s2) or [a.upper() for a in s1] != [b.upper() for b in s2]:
        return vec, None
    heavy = [i for i, s in enumerate(s1) if s.upper() != "H"] or list(range(len(s1)))
    R, rmsd = kabsch_rotation(X1[heavy], X2[heavy])
    return R @ vec, rmsd


def mol_mass(sym):
    from .gaussian_io import MASSES
    return float(sum(MASSES.get(s.capitalize() if len(s) > 1 else s, 12.0) for s in sym))


def onsager_radius(mass, density=1.0):
    """Cavity radius / Å of a sphere with the molar volume M/ρ (ρ in g/cm³)."""
    v = mass / (density * NA) * 1e24       # Å³
    return (3 * v / (4 * math.pi)) ** (1 / 3)


# ---------------------------------------------------------------------------------------------- solvato
def solvato_predict(e_abs0, e_em0, mu_g, mu_e, a, media, mu_t=None, e_t0=None, relax=1.0, electronic=False):
    mu_g, mu_e = np.asarray(mu_g, float), np.asarray(mu_e, float)
    dmu = mu_e - mu_g
    rows = []
    for name, eps, n, _eta in media:
        ro = r_field(eps, a) - r_field(n * n, a)
        rn = r_field(n * n, a) if electronic else 0.0
        pol = 0.5 * (mu_e @ mu_e - mu_g @ mu_g) * rn
        dabs = -(mu_g @ dmu) * ro - pol
        ro_e = mu_g @ dmu * ro + relax * (dmu @ dmu) * ro     # μ_e·Δμ = μ_g·Δμ + |Δμ|²
        dem = -ro_e - pol
        r = {"medium": name, "eps": eps, "n": n, "delta_f": delta_f(eps, n),
             "E_abs_eV": e_abs0 + EV_D2_A3 * dabs if e_abs0 is not None else None,
             "E_em_eV": e_em0 + EV_D2_A3 * dem if e_em0 is not None else None,
             "shift_abs_meV": 1000 * EV_D2_A3 * dabs, "shift_em_meV": 1000 * EV_D2_A3 * dem}
        r["stokes_shift_change_meV"] = r["shift_abs_meV"] - r["shift_em_meV"]
        if r["E_abs_eV"] is not None and r["E_em_eV"] is not None:
            r["stokes_cm"] = (r["E_abs_eV"] - r["E_em_eV"]) * CM_PER_EV
        if mu_t is not None:
            mt = np.asarray(mu_t, float)
            dt = mt - mu_g
            st = -(mu_g @ dt * ro + relax * (dt @ dt) * ro) - 0.5 * (mt @ mt - mu_g @ mu_g) * rn
            r["shift_t1_meV"] = 1000 * EV_D2_A3 * st
            if e_t0 is not None:
                r["E_T1_eV"] = e_t0 + EV_D2_A3 * st
                if r["E_em_eV"] is not None:
                    r["dEST_meV"] = 1000 * (r["E_em_eV"] - r["E_T1_eV"])
        for k in ("E_abs_eV", "E_em_eV"):
            if r.get(k):
                r[k.replace("_eV", "_nm")] = HC_NM / r[k]
        rows.append(r)
    return {"rows": rows, "dmu_D": float(np.linalg.norm(dmu)), "lm_slope_cm": 2 * EV_D2_A3 * CM_PER_EV *
            float(dmu @ dmu) / a ** 3}


def read_exp_series(path):
    """CSV/TSV with a header: solvent (or medium), abs (nm), pl (nm) [, eps, n]. Returns list of dicts."""
    txt = open(path, encoding="utf-8-sig", errors="ignore").read()
    dialect = "excel-tab" if "\t" in txt.splitlines()[0] else "excel"
    rows = list(csv.DictReader(txt.splitlines(), dialect=dialect))
    if not rows:
        raise ValueError(f"{path}: empty table")
    keys = {k.lower().strip(): k for k in rows[0].keys() if k}

    def col(*names):
        for n in names:
            for k, orig in keys.items():
                if k.startswith(n):
                    return orig
        return None
    cs, ca, cp = col("solvent", "medium", "host", "sample"), col("abs"), col("pl", "em", "fl")
    ce, cn = col("eps", "ε"), col("n_", "n")
    if cs is None or cp is None:
        raise ValueError(f"{path}: needs the columns solvent and pl (abs optional; nm, or eV if < 10)")
    out = []
    for r in rows:
        if not (r.get(cs) or "").strip():
            continue
        if ce and cn and (r.get(ce) or "").strip():
            name, eps, n, eta = r[cs].strip(), float(r[ce]), float(r[cn]), None
        else:
            name, eps, n, eta = medium(r[cs])

        def energy(v):
            if v is None or not str(v).strip():
                return None
            x = float(v)
            return x if x < 10 else HC_NM / x
        out.append({"medium": name, "eps": eps, "n": n, "delta_f": delta_f(eps, n),
                    "E_abs_eV": energy(r.get(ca)) if ca else None, "E_em_eV": energy(r[cp])})
    if len(out) < 2:
        raise ValueError(f"{path}: at least two solvents are needed")
    return out


def linfit(x, y):
    x, y = np.asarray(x, float), np.asarray(y, float)
    A = np.vstack([x, np.ones_like(x)]).T
    (m, c), *_ = np.linalg.lstsq(A, y, rcond=None)
    yf = m * x + c
    ss = ((y - y.mean()) ** 2).sum()
    r2 = 1 - ((y - yf) ** 2).sum() / ss if ss > 0 else float("nan")
    se = float("nan")
    if len(x) > 2 and ((x - x.mean()) ** 2).sum() > 0:
        se = math.sqrt(((y - yf) ** 2).sum() / (len(x) - 2) / ((x - x.mean()) ** 2).sum())
    return float(m), float(c), float(r2), se


def fit_exp_series(exp, a):
    """Lippert–Mataga fit of the measured Stokes shifts: slope (cm⁻¹ per unit Δf) → |Δμ| (D) for radius a."""
    res = {}
    pts = [r for r in exp if r["E_abs_eV"] is not None and r["E_em_eV"] is not None]
    if len(pts) >= 2:
        x = [r["delta_f"] for r in pts]
        y = [(r["E_abs_eV"] - r["E_em_eV"]) * CM_PER_EV for r in pts]
        m, c, r2, se = linfit(x, y)
        res["stokes"] = {"slope_cm": m, "intercept_cm": c, "r2": r2, "slope_se_cm": se, "n": len(pts)}
        res["dmu_D"] = math.sqrt(max(m, 0.0) * a ** 3 / (2 * EV_D2_A3 * CM_PER_EV))
        if math.isfinite(se) and m > 0:
            res["dmu_se_D"] = 0.5 * res["dmu_D"] * se / m
    for k in ("E_abs_eV", "E_em_eV"):
        pts = [r for r in exp if r[k] is not None]
        if len(pts) >= 2:
            m, c, r2, se = linfit([r["delta_f"] for r in pts], [r[k] * CM_PER_EV for r in pts])
            res[k.replace("_eV", "")] = {"slope_cm": m, "intercept_cm": c, "r2": r2}
    return res


def compare_series(pred_rows, exp):
    """Per solvent calc − exp; a constant offset (functional error) is removed before the RMS of the trend."""
    out = {}
    byname = {r["medium"]: r for r in pred_rows}
    for k in ("E_abs_eV", "E_em_eV"):
        d = [(byname[e["medium"]][k] - e[k]) for e in exp if e[k] is not None and e["medium"] in byname
             and byname[e["medium"]].get(k) is not None]
        if d:
            d = np.array(d)
            out[k.replace("_eV", "")] = {"offset_meV": 1000 * float(d.mean()), "rms_trend_meV":
                                         1000 * float(np.sqrt(((d - d.mean()) ** 2).mean())), "n": int(len(d))}
    return out


# ---------------------------------------------------------------------------------------------- pl-aniso
def r0_from_beta(beta_deg):
    c = math.cos(math.radians(beta_deg))
    return (3 * c * c - 1) / 5


def beta_from_r0(r0):
    x = (5 * r0 + 1) / 3
    if x < 0 or x > 1:
        return None
    return math.degrees(math.acos(math.sqrt(x)))


def rot_time_ns(eta_cP, volume_A3, T=298.15):
    return eta_cP * 1e-3 * volume_A3 * 1e-30 / (KB_J * T) * 1e9


def perrin(r0, tau_ns, theta_ns):
    return r0 / (1 + tau_ns / theta_ns)


def number_density_nm3(wt_frac, mass, rho=1.18):
    """Molecules per nm³ of a guest at weight fraction w in a film of density ρ (g/cm³)."""
    return wt_frac * rho / mass * NA * 1e-21


def migration_walk(conc_nm3, r0_nm, n_walk=2000, theta_fr=None, seed=1, max_steps=60):
    """Random walk of an exciton over identical molecules at random positions (density conc / nm⁻³), Förster rates
    k = (1/τ)(3/2 κ²)(R₀/r)⁶ with static random orientations (isotropic, or horizontal fraction Θ about z) and decay
    1/τ. Returns P(self) (emission from the excited molecule, returns included) and ⟨P2(cos γ)⟩ between the first
    and the emitting dipole. Depends only on the reduced density c·R₀³."""
    rng = np.random.default_rng(seed)
    if conc_nm3 <= 0:
        return 1.0, 1.0
    from scipy.spatial import cKDTree
    rc = 2.5 * r0_nm
    N = int(min(max(conc_nm3 * (5 * rc) ** 3, 400), 12000))
    L = (N / conc_nm3) ** (1 / 3)
    rc = min(rc, 0.49 * L)
    X = rng.random((N, 3)) * L
    D = _random_dipoles(rng, N, theta_fr)
    tree = cKDTree(X, boxsize=L)
    pr = tree.query_pairs(rc, output_type="ndarray")
    if len(pr) == 0:
        return 1.0, 1.0
    a, b = pr[:, 0], pr[:, 1]
    dv = X[b] - X[a]
    dv -= L * np.round(dv / L)
    r = np.linalg.norm(dv, axis=1)
    u = dv / r[:, None]
    kap = np.einsum("ij,ij->i", D[a], D[b]) - 3 * np.einsum("ij,ij->i", u, D[a]) * np.einsum("ij,ij->i", u, D[b])
    k = 1.5 * kap ** 2 * (r0_nm / r) ** 6
    src = np.concatenate([a, b])
    dst = np.concatenate([b, a])
    kk = np.concatenate([k, k])
    o = np.argsort(src, kind="stable")
    src, dst, kk = src[o], dst[o], kk[o]
    start = np.searchsorted(src, np.arange(N + 1))
    csum = np.cumsum(kk)
    kmean = float(kk.sum()) / N
    max_steps = int(min(max(max_steps, 5 * kmean + 20), 4000))
    n_walk = int(min(n_walk, max(300, 3e5 / (kmean + 1))))      # step budget: high densities need fewer walks
    self_count, p2 = 0, 0.0
    for _ in range(n_walk):
        i0 = int(rng.integers(N))
        i = i0
        for _s in range(max_steps):
            s0, s1 = start[i], start[i + 1]
            if s1 == s0:
                break
            base = csum[s0 - 1] if s0 > 0 else 0.0
            ktot = csum[s1 - 1] - base
            if rng.random() * (1.0 + ktot) < 1.0:
                break
            q = np.searchsorted(csum[s0:s1], base + rng.random() * ktot)
            i = int(dst[s0 + min(q, s1 - s0 - 1)])
        if i == i0:
            self_count += 1
        c = float(D[i] @ D[i0])
        p2 += 1.5 * c * c - 0.5
    return self_count / n_walk, p2 / n_walk


def p2_master(theta_fr=None, seed=1, n_walk=600):
    """⟨P2⟩ against the reduced density c·R₀³ (R₀ = 1 nm), for fits: list of (cR³, P_self, P2)."""
    grid = np.logspace(-3.5, 0.5, 13)
    return [(float(g), *migration_walk(float(g), 1.0, n_walk=n_walk, theta_fr=theta_fr, seed=seed)) for g in grid]


def p2_interp(master, c_red):
    x = np.log([m[0] for m in master])
    y = [m[2] for m in master]
    if c_red <= master[0][0]:
        return 1.0 - (1.0 - y[0]) * c_red / master[0][0]
    return float(np.interp(math.log(c_red), x, y))


def _random_dipoles(rng, N, theta_fr=None):
    if theta_fr is None:
        v = rng.normal(size=(N, 3))
        return v / np.linalg.norm(v, axis=1)[:, None]
    # cos²θ distributed so that ⟨sin²θ⟩ = Θ: mix of in-plane and isotropic dipoles
    th = float(theta_fr)
    f_plane = min(max((th - 2 / 3) / (1 / 3), 0.0), 1.0)
    v = rng.normal(size=(N, 3))
    plane = rng.random(N) < f_plane
    v[plane, 2] = 0.0
    if th < 2 / 3:                       # more vertical than isotropic: mix with z-dipoles
        f_z = (2 / 3 - th) / (2 / 3)
        zz = rng.random(N) < f_z
        v[zz] = [0.0, 0.0, 1.0]
    return v / np.linalg.norm(v, axis=1)[:, None]


def read_exp_aniso(path):
    txt = open(path, encoding="utf-8-sig", errors="ignore").read()
    dialect = "excel-tab" if "\t" in txt.splitlines()[0] else "excel"
    rows = list(csv.DictReader(txt.splitlines(), dialect=dialect))
    out = []
    for r in rows:
        low = {k.lower().strip(): v for k, v in r.items() if k}
        if not (low.get("r") or "").strip():
            continue

        def g(*names):
            for n in names:
                for k, v in low.items():
                    if k.startswith(n) and str(v).strip():
                        try:
                            return float(v)
                        except ValueError:
                            return None
            return None
        out.append({"sample": low.get("sample", "") or low.get("medium", ""), "r": float(low["r"]),
                    "wt_percent": g("wt"), "viscosity_cP": g("visc", "eta"), "tau_ns": g("tau")})
    if not out:
        raise ValueError(f"{path}: needs a column r (and sample; wt_percent, viscosity_cP, tau_ns optional)")
    return out
