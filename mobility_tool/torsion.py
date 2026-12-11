# -*- coding: utf-8 -*-
"""Torsion profiles: relaxed-scan inputs, reading of the scan, Fourier / Ryckaert–Bellemans fit of the torsion term
and the conformer statistics that decide the conformational disorder of a film.

Fitted term (φ in degrees, IUPAC convention, the dihedral i–j–k–l):
    V(φ) = ΔE_QM(φ) − ΔE_MM,rest(φ)          (ΔE_MM,rest: force field with this torsion switched off; optional)
    V(φ) ≈ c0 + Σ_{n=1..N} a_n cos(nφ)      (cos-only: symmetric profile, Ryckaert–Bellemans form)
          + Σ b_n sin(nφ)                    (--asym: chiral / asymmetric profiles)
RB form used by GROMACS (function 3), ψ = φ − 180°:  V = Σ_{m=0..5} C_m cos^m ψ;  cos(nφ) = T_n(cos φ) = T_n(−cos ψ).
Proper-dihedral form (function 9, one line per n):  k_n [1 + cos(nφ − δ_n)], δ_n = 0 or 180° for cos-only terms.
Energies: kJ/mol throughout (input QM in hartree is converted)."""
import re
from pathlib import Path

import numpy as np

HARTREE_KJ = 2625.4996394799
KB_KJ = 0.0083144626


def dihedral(X, i, j, k, l):
    """Dihedral angle (degrees, −180…180) of atoms i–j–k–l (0-based)."""
    b0, b1, b2 = X[i] - X[j], X[k] - X[j], X[l] - X[k]
    b1n = b1 / np.linalg.norm(b1)
    v = b0 - (b0 @ b1n) * b1n
    w = b2 - (b2 @ b1n) * b1n
    x = v @ w
    y = np.cross(b1n, v) @ w
    return float(np.degrees(np.arctan2(y, x)))


def write_scan_input(path, symbols, X, atoms, step=10.0, n_steps=35, level="B3LYP/6-31G(d) EmpiricalDispersion=GD3BJ",
                     charge=0, mult=1, nproc=8, mem="8GB"):
    """Gaussian relaxed scan (opt=modredundant): dihedral atoms (1-based) from the current value in n_steps steps."""
    i, j, k, l = atoms
    stem = Path(path).stem
    lines = [f"%nprocshared={nproc}", f"%mem={mem}", f"%chk={stem}.chk", f"# opt=modredundant {level}", "",
             f"torsion scan {i}-{j}-{k}-{l}", "", f"{charge} {mult}"]
    lines += [f"{s:<2s} {x[0]:14.8f} {x[1]:14.8f} {x[2]:14.8f}" for s, x in zip(symbols, X)]
    lines += ["", f"D {i} {j} {k} {l} S {n_steps} {step:.1f}", "", ""]
    Path(path).write_text("\n".join(lines), encoding="utf-8")
    return dihedral(np.asarray(X, float), i - 1, j - 1, k - 1, l - 1)


_ORIENT = re.compile(r"(Standard|Input) orientation:")


def read_gaussian_scan(path, atoms):
    """Optimized points of a Gaussian relaxed scan: (φ / deg from the geometry, E / hartree). A point is the last
    geometry and SCF energy before each 'Stationary point found'."""
    i, j, k, l = (a - 1 for a in atoms)
    lines = Path(path).read_text(encoding="utf-8", errors="replace").splitlines()
    geo, ene, pts = None, None, []
    n = 0
    while n < len(lines):
        ln = lines[n]
        if _ORIENT.search(ln):
            X = []
            m = n + 5
            while m < len(lines) and not lines[m].strip().startswith("---"):
                p = lines[m].split()
                X.append([float(v) for v in p[3:6]])
                m += 1
            geo = np.array(X)
            n = m
        elif "SCF Done:" in ln:
            ene = float(ln.split("=")[1].split()[0])
        elif "Stationary point found" in ln and geo is not None and ene is not None:
            pts.append((dihedral(geo, i, j, k, l), ene))
        n += 1
    if len(pts) < 5:
        raise ValueError(f"{Path(path).name}: only {len(pts)} optimized scan points found")
    return np.array([p[0] for p in pts]), np.array([p[1] for p in pts])


def read_profile(path, unit="auto"):
    """Two columns φ / deg and energy (hartree if unit = 'hartree' or 'auto' and |E| > 50 or the spread < 0.05,
    else kJ/mol; 'kcal' for kcal/mol). Returns (φ, E / kJ mol⁻¹ relative to the minimum)."""
    rows = []
    for ln in Path(path).read_text(encoding="utf-8", errors="replace").splitlines():
        p = ln.replace(",", " ").split()
        try:
            rows.append((float(p[0]), float(p[1])))
        except (ValueError, IndexError):
            continue
    if len(rows) < 5:
        raise ValueError(f"{Path(path).name}: fewer than 5 (angle, energy) rows")
    a = np.array(rows)
    E = a[:, 1]
    if unit == "auto":
        unit = "hartree" if (np.abs(E).max() > 50 or np.ptp(E) < 0.05) else "kj"
    f = {"hartree": HARTREE_KJ, "kj": 1.0, "kcal": 4.184}[unit]
    E = (E - E.min()) * f
    return a[:, 0], E


def wrap(phi):
    return (np.asarray(phi, float) + 180.0) % 360.0 - 180.0


def fit(phi, V, n_terms=4, asym=False, weight_T=None):
    """Least-squares Fourier fit of V(φ) (kJ/mol). weight_T: Boltzmann weights exp(−V/kT) + 0.1 (low-energy points
    matter most for the populations). Returns {"c0", "a", "b", "rms", "max_err"}."""
    phi = np.radians(wrap(phi))
    cols = [np.ones_like(phi)] + [np.cos(n * phi) for n in range(1, n_terms + 1)]
    if asym:
        cols += [np.sin(n * phi) for n in range(1, n_terms + 1)]
    A = np.array(cols).T
    w = np.ones_like(V) if not weight_T else np.exp(-(V - V.min()) / (KB_KJ * weight_T)) + 0.1
    coef, *_ = np.linalg.lstsq(A * w[:, None], V * w, rcond=None)
    res = A @ coef - V
    a = coef[1:n_terms + 1]
    b = coef[n_terms + 1:] if asym else np.zeros(n_terms)
    return {"c0": float(coef[0]), "a": a.tolist(), "b": b.tolist(), "n_terms": n_terms, "asym": bool(asym),
            "rms": float(np.sqrt(np.mean(res ** 2))), "max_err": float(np.abs(res).max())}


def evaluate(f, phi):
    x = np.radians(wrap(phi))
    v = f["c0"] + sum(an * np.cos((n + 1) * x) for n, an in enumerate(f["a"]))
    return v + sum(bn * np.sin((n + 1) * x) for n, bn in enumerate(f["b"]))


def to_rb(f):
    """Ryckaert–Bellemans C0…C5 (kJ/mol, ψ = φ − 180°) of a cos-only fit with n ≤ 5."""
    from numpy.polynomial import chebyshev as C
    if f["asym"] or f["n_terms"] > 5:
        raise ValueError("RB form needs a cos-only fit with at most 5 terms")
    cheb = np.array([f["c0"]] + list(f["a"]))
    poly = C.cheb2poly(cheb)                                  # in x = cos φ
    poly = np.pad(poly, (0, 6 - len(poly)))
    return [float(c * (-1) ** m) for m, c in enumerate(poly)]  # x = −cos ψ


def to_proper(f):
    """[(n, δ / deg, k / kJ mol⁻¹)] for GROMACS function 9 (one line per multiplicity; cos-only terms)."""
    out = []
    for n, an in enumerate(f["a"], start=1):
        if abs(an) > 1e-6:
            out.append((n, 0.0 if an > 0 else 180.0, float(abs(an))))
    return out


def conformers(f, T=300.0, n=3600):
    """Minima, barriers and Boltzmann populations of the fitted profile at T (classical, along φ only)."""
    phi = np.linspace(-180, 180, n, endpoint=False)
    V = evaluate(f, phi)
    V = V - V.min()
    mins = [k for k in range(n) if V[k] <= V[k - 1] and V[k] <= V[(k + 1) % n]]
    w = np.exp(-V / (KB_KJ * T))
    w /= w.sum()
    # basin of each minimum: points whose steepest descent ends there
    basin = np.empty(n, int)
    for k in range(n):
        m = k
        while True:
            l_, r_ = (m - 1) % n, (m + 1) % n
            nxt = min((m, l_, r_), key=lambda q: V[q])
            if nxt == m:
                break
            m = nxt
        basin[k] = m
    rows = []
    for m in mins:
        rows.append({"phi": float(phi[m]), "E_kJ": float(V[m]), "population": float(w[basin == m].sum())})
    rows.sort(key=lambda r: r["E_kJ"])
    x = np.radians(phi)
    return {"minima": rows, "barrier_kJ": float(V.max()), "phi_max": float(phi[int(np.argmax(V))]),
            "cos2_mean": float((w * np.cos(x) ** 2).sum()), "T": float(T)}


def itp_lines(atoms, rb=None, proper=None):
    """[ dihedrals ] lines for an itp (atoms 1-based)."""
    i, j, k, l = atoms
    out = ["[ dihedrals ]", ";  ai    aj    ak    al  funct  parameters"]
    if rb is not None:
        out.append(f"{i:6d}{j:6d}{k:6d}{l:6d}     3  " + "  ".join(f"{c:10.5f}" for c in rb))
    for n, d, kk in proper or []:
        out.append(f"{i:6d}{j:6d}{k:6d}{l:6d}     9  {d:8.2f} {kk:10.5f} {n:3d}")
    return out
