# -*- coding: utf-8 -*-
"""Band-structure anisotropy map of a molecular crystal and the optical conductivity of transient localization.

Anisotropy map (command tlt-map). In the transport layer the three leading couplings of a triangle of molecules
(a: between translation-equivalent molecules, b and c: the two other bonds of the triangle) are written as
    J̄ = √(J_a² + J_b² + J_c²),  |J_a| = J̄ |cos Θ|,  J_b = J̄ sin Θ cos φ,  J_c = J̄ sin Θ sin φ.
The product of the three carrier hoppings around the triangle P = H_ab H_bc H_ca does not depend on the arbitrary
phases of the molecular orbitals. P < 0: all three bonds can be bonding at once (unfrustrated, Θ < π/2);
P > 0: one bond is frustrated (Θ > π/2). The isotropic, unfrustrated structure (Θ₀ = arccos(1/√3) = 0.955,
φ = π/4) is the most robust against dynamic disorder; transient-localization mobilities of the same J̄ and σ/J
can differ several-fold across the map. The program evaluates TLT on a one-site triangular model lattice with the
geometry of the crystal for the actual (Θ, φ, sign) and for the ideal point, and reports the gain.

Optical conductivity (tlt --optcond). The Kubo formula with the eigenstates of the disordered Hamiltonians of TLT
and a Lorentzian of width ħ/τ:
    μ(ω) = (1 − e^{−βħω}) / (ħω) · (1/2τ) Σ_nm p_n |ħv_nm|² · 2 / ((ħ/τ)² + (E_m − E_n − ħω)²)
which tends to the TLT mobility for ω → 0. A maximum at finite frequency (displaced Drude peak, THz range) is the
spectroscopic signature of transient localization; a Drude-like curve peaked at ω = 0 indicates band transport.

Units: meV, Å, cm² V⁻¹ s⁻¹, THz."""
import math

import numpy as np

KB_EV = 8.617333262e-5
HBAR_EVS = 6.582119569e-16
THETA0 = math.acos(1 / math.sqrt(3))

# Calculated parameters of high-mobility molecular semiconductors (generic 2D model with three bonds a, b, c):
# J̄ / meV, σ/J (intermolecular vibrations; None: not given), Θ, φ, ħω₀ / meV (None: not given), source.
# Compiled in S. Fratini et al., Nat. Mater. 19, 491 (2020), Table 1, from Fratini 2017 (A), Harrelson 2019 (B),
# Schweicher 2019 (C) and Banks 2023-type Γ-point calculations (values in parentheses there are marked "gamma").
REF_FRATINI2020 = [
    ("rubrene", 143.9, 0.295, 0.210, 0.785, 5.9, "A"),
    ("rubrene", 118.7, 0.20, 0.259, 0.785, 11.33, "B gamma"),
    ("rubrene", 118.2, 0.315, 0.315, 0.785, 8.37, "C"),
    ("pentacene", 158.7, 0.268, 2.538, 0.969, None, "A"),
    ("pentacene", 151.2, 0.23, 2.445, 0.956, 12.33, "B gamma"),
    ("DNTT", 150.8, 0.20, 1.820, 0.952, 14.02, "B gamma"),
    ("C10-DNTT", 141.0, 0.437, 0.678, 0.785, None, "A"),
    ("C8-DNTT", 116.2, 0.32, 0.824, 0.785, 3.21, "B gamma"),
    ("C10-DNBDT", 113.5, 0.506, 0.828, 0.785, None, "A"),
    ("BTBT", 94.9, 0.342, 0.0019, 0.785, 4.85, "D"),
    ("BTBT", 63.0, 0.43, 0.201, 0.785, 10.61, "B gamma"),
    ("C8-BTBT", 161.8, 0.429, 0.909, 0.785, 6.11, "D"),
    ("C8-BTBT", 82.4, 0.50, 0.774, 0.785, 6.30, "B gamma"),
    ("m8-BTBT", 150.9, 0.663, 0.887, 0.846, 5.85, "D"),
    ("TIPS-pentacene", 72.8, 0.570, 0.033, 0.0, 6.08, "D"),
    ("TMTES-pentacene", 260.8, 0.268, 0.147, 0.793, 3.0, "A"),
    ("TES-ADT", 172.1, 0.416, 0.287, 0.079, 3.8, "A"),
    ("TES-ADT", 175.6, 0.3478, 0.332, 0.0, 8.05, "D"),
    ("diF-TES-ADT", 193.3, 0.313, 0.294, 1.537, 4.6, "A"),
    ("TIPS-ADT", 60.3, 0.574, 0.0, 0.0, 6.68, "D"),
]


def ref_rows(name=""):
    key = name.lower().replace("_", "-")
    if not key:
        return list(REF_FRATINI2020)
    return [r for r in REF_FRATINI2020 if r[0].lower() in key or key in r[0].lower()]


# ---------------------------------------------------------------------------------------------- couplings
def _plane_normal(lat, plane):
    i, j = ("abc".index(plane[0]), "abc".index(plane[1]))
    n = np.cross(lat[i], lat[j])
    return n / np.linalg.norm(n)


def layer_neighbours(crys, mols, plane="ab", cutoff=4.0, tol=1.5, pi=False):
    """In-plane neighbours of molecule 0 with their EHT couplings (meV, hole and electron)."""
    from .crystal import find_dimers
    from .eht import eht_transfer_integrals
    lat = np.asarray(crys["lattice"], float)
    nrm = _plane_normal(lat, plane)
    res = find_dimers(crys, mols, ref=0, cutoff=cutoff)
    a_atoms = [(s, *x) for s, x in res["atoms_a"]]
    out = []
    for d in res["dimers"]:
        v = np.asarray(d["vector"], float)
        if abs(v @ nrm) > tol:
            continue
        r = eht_transfer_integrals(a_atoms, [(s, *x) for s, x in d["atoms_b"]], esd=False, pi=pi)["results"]
        out.append({"mol": d["mol"], "t": tuple(d["translation"]), "vector": v, "group": d["group"],
                    "atoms": [(s, *x) for s, x in d["atoms_b"]], "hole": r["HOMO"]["J_eff_meV"],
                    "electron": r["LUMO"]["J_eff_meV"]})
    return out, a_atoms


def _pair_J(atoms1, atoms2, carrier, pi=False):
    from .eht import eht_transfer_integrals
    r = eht_transfer_integrals(atoms1, atoms2, esd=False, pi=pi)["results"]
    return r["HOMO" if carrier == "hole" else "LUMO"]["J_eff_meV"]


def anisotropy(neigh, a_atoms, carrier="hole", min_frac=0.1, pi=False):
    """Θ, φ, J̄ and the loop sign from the strongest triangle of molecule 0 and two of its in-plane neighbours."""
    sgn = -1.0 if carrier == "hole" else 1.0
    jmax = max((abs(n[carrier]) for n in neigh), default=0.0)
    if jmax <= 0:
        raise ValueError("no in-plane coupling found (check --plane and --cutoff)")
    strong = [n for n in neigh if abs(n[carrier]) >= min_frac * jmax]
    best = None
    for i in range(len(strong)):
        for k in range(i + 1, len(strong)):
            n1, n2 = strong[i], strong[k]
            d12 = n2["vector"] - n1["vector"]
            if np.linalg.norm(d12) > 12.0:
                continue
            j12 = _pair_J(n1["atoms"], n2["atoms"], carrier, pi)
            if abs(j12) < min_frac * jmax:
                continue
            P = n1[carrier] * j12 * n2[carrier]
            if best is None or abs(P) > abs(best["P_J"]):
                best = {"n1": n1, "n2": n2, "J12": j12, "P_J": P, "d12": d12}
    if best is None:                                                  # no closed triangle: (quasi) 1D
        top = sorted(strong, key=lambda n: -abs(n[carrier]))
        ja = abs(top[0][carrier])
        jb = abs(top[1][carrier]) if len(top) > 1 and top[1]["group"] != top[0]["group"] else 0.0
        jbar = math.hypot(ja, jb)
        return {"J_a": ja, "J_b": jb, "J_c": 0.0, "J_bar": jbar, "theta": math.acos(ja / jbar),
                "phi": 0.0, "frustrated": False, "loop": False, "carrier": carrier,
                "vectors": {"a": top[0]["vector"].tolist(),
                            "b": (top[1]["vector"].tolist() if jb else None), "c": None}}
    n1, n2 = best["n1"], best["n2"]
    bonds = [("01", n1[carrier], n1["vector"], n1["mol"] == 0),
             ("02", n2[carrier], n2["vector"], n2["mol"] == 0),
             ("12", best["J12"], best["d12"], n1["mol"] == n2["mol"])]
    trans = [b for b in bonds if b[3]]
    a = trans[0] if trans else max(bonds, key=lambda b: abs(b[1]))
    rest = sorted([b for b in bonds if b is not a], key=lambda b: -abs(b[1]))
    ja, jb, jc = abs(a[1]), abs(rest[0][1]), abs(rest[1][1])
    jbar = math.sqrt(ja ** 2 + jb ** 2 + jc ** 2)
    P_H = sgn ** 3 * best["P_J"]
    frus = P_H > 0
    theta = math.acos((-ja if frus else ja) / jbar)
    return {"J_a": ja, "J_b": jb, "J_c": jc, "J_bar": jbar, "theta": theta, "phi": math.atan2(jc, jb),
            "frustrated": bool(frus), "loop": True, "carrier": carrier, "P_H_meV3": P_H,
            "a_is_translation": bool(trans),
            "vectors": {"a": np.asarray(a[2]).tolist(), "b": np.asarray(rest[0][2]).tolist(),
                        "c": np.asarray(rest[1][2]).tolist()}}


# ---------------------------------------------------------------------------------------------- model TLT
def model_graph(vb, vc, Ha, Hb, Hc, carrier):
    """One-site triangular lattice: lattice vectors vb, vc; bonds b (vb), c (vc), a (vb − vc). H in eV (carrier
    convention); stored as the coupling J = H / sign so that transport.supercell_hamiltonian reproduces H."""
    sgn = -1.0 if carrier == "hole" else 1.0
    vb, vc = np.asarray(vb, float), np.asarray(vc, float)
    edges = []
    for v, t, H in ((vb, (1, 0, 0), Hb), (vc, (0, 1, 0), Hc), (vb - vc, (1, -1, 0), Ha)):
        edges.append((0, 0, v, H / sgn, 1.0, t))
        edges.append((0, 0, -v, H / sgn, 1.0, tuple(-x for x in t)))
    return {"n_sites": 1, "edges": edges, "kind": "model", "periodic": True}


def _mu_max(graph, T, carrier, sigma, hbar_tau, L, n_real, seed):
    from .transport import tlt_mobility
    r = tlt_mobility(graph, T, carrier, sigma, hbar_tau, (L, L, 1), (0, 1), n_real, seed)
    w = np.linalg.eigvalsh(r["mu_tensor_cm2_Vs"])
    return float(w.max()), float(np.sort(w)[-2]), r


def ideal_gain(an, T=300.0, sigma=0.3, hbar_tau_meV=5.0, L=24, n_real=8, seed=3):
    """TLT on the triangular model: actual (Θ, φ, sign), same J̄ unfrustrated, and the isotropic ideal."""
    carrier = an["carrier"]
    vec = an["vectors"]
    if vec["b"] is None:
        return None
    vb, vc = np.asarray(vec["b"], float), np.asarray(vec["c"], float)
    va = np.asarray(vec["a"], float)
    # orient so that vb − vc = ±va (closure of the triangle)
    if np.linalg.norm((vb - vc) - va) > 0.5 and np.linalg.norm((vb - vc) + va) > 0.5:
        if np.linalg.norm((vb + vc) - va) < 0.5 or np.linalg.norm((vb + vc) + va) < 0.5:
            vc = -vc
    ja, jb, jc = an["J_a"] / 1000, an["J_b"] / 1000, an["J_c"] / 1000
    ha = (ja if an["frustrated"] else -ja)
    g_act = model_graph(vb, vc, ha, -jb, -jc, carrier)
    g_unf = model_graph(vb, vc, -ja, -jb, -jc, carrier)
    j3 = an["J_bar"] / 1000 / math.sqrt(3)
    g_id = model_graph(vb, vc, -j3, -j3, -j3, carrier)
    out = {}
    for k, g in (("actual", g_act), ("unfrustrated", g_unf), ("ideal", g_id)):
        m1, m2, _ = _mu_max(g, T, carrier, sigma, hbar_tau_meV / 1000, L, n_real, seed)
        out[k] = {"mu_max": m1, "mu_second": m2, "mu_mean": (m1 + m2) / 2}
    a = out["actual"]["mu_mean"]
    out["gain_ideal"] = out["ideal"]["mu_mean"] / a if a > 0 else float("nan")
    out["gain_unfrustrated"] = out["unfrustrated"]["mu_mean"] / a if a > 0 else float("nan")
    out["settings"] = {"T": T, "sigma_over_J": sigma, "hbar_tau_meV": hbar_tau_meV, "L": L, "n_real": n_real}
    return out


# ---------------------------------------------------------------------------------------------- optical conductivity
def optical_conductivity(graph, T=300.0, carrier="hole", sigma=0.3, hbar_tau=0.005, sizes=(24, 24, 1),
                         keep_axes=(0, 1), n_real=10, seed=1, omega_meV=None, sigma_E=0.0, jscale=1.0):
    """μ(ω) tensor (cm²/Vs) on a grid of ħω (meV) with the TLT Hamiltonians; μ(0) equals transport.tlt_mobility."""
    from scipy import sparse as _sparse

    from .transport import supercell_hamiltonian
    if omega_meV is None:
        omega_meV = np.linspace(0, 100, 201)
    w = np.asarray(omega_meV, float) / 1000.0
    rng = np.random.default_rng(seed)
    beta = 1 / (KB_EV * T)
    tau = HBAR_EVS / hbar_tau
    acc = np.zeros((len(w), 3, 3))
    for _ in range(n_real):
        H, D, _b = supercell_hamiltonian(graph, sizes, carrier, sigma, rng, keep_axes)
        if jscale != 1.0:
            H *= jscale
        if sigma_E:
            H[np.diag_indices_from(H)] += rng.normal(0.0, sigma_E, len(H))
        e, c = np.linalg.eigh(H)
        p = np.exp(-beta * (e - e.min()))
        p /= p.sum()
        keep = p > 1e-12 * p.max()
        axes = [k for k in range(3) if np.any(D[:, :, k])]
        Ms = {k: (c[:, keep].T @ np.asarray(_sparse.csr_matrix(H * D[:, :, k]) @ c)) for k in axes}
        de = e[None, :] - e[keep][:, None]                                     # E_m − E_n
        pk = p[keep][:, None]
        for iw, om in enumerate(w):
            kern = 2.0 / (hbar_tau ** 2 + (de - om) ** 2)
            fac = beta if om < 1e-9 else (1 - math.exp(-beta * om)) / om
            wk = pk * kern * fac
            for i, a in enumerate(axes):
                Wa = wk * Ms[a]
                for b in axes[i:]:
                    val = float((Wa * Ms[b]).sum())
                    acc[iw, a, b] += val
                    acc[iw, b, a] = acc[iw, a, b]
    mu = acc / n_real * 1e-16 / (2 * tau)                                        # cm²/Vs
    return np.asarray(omega_meV, float), mu


def optcond_summary(omega_meV, mu):
    """Principal direction of μ(0): μ(ω) along it, the peak position and whether it is a displaced Drude peak."""
    w0, v0 = np.linalg.eigh(mu[0])
    u = v0[:, np.argmax(w0)]
    curve = np.einsum("i,wij,j->w", u, mu, u)
    k = int(np.argmax(curve))
    thz = omega_meV / 4.135667696
    return {"direction": u.tolist(), "mu_omega": curve.tolist(), "omega_meV": omega_meV.tolist(),
            "omega_THz": thz.tolist(), "mu0": float(curve[0]), "peak_meV": float(omega_meV[k]),
            "peak_THz": float(thz[k]), "peak_cm": float(omega_meV[k] * 8.0655), "peak_over_dc": float(curve[k] / curve[0])
            if curve[0] > 0 else float("nan"), "displaced_drude": bool(k > 0 and curve[k] > 1.02 * curve[0])}
