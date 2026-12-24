# -*- coding: utf-8 -*-
"""Refractive indices of an amorphous (uniaxial) organic film from the molecular polarizability, the density and
the molecular orientation (Lorentz–Lorenz / Vuks).

Number density N = ρ N_A / M; K = (4π/3) N (a.u. volume → cm³).
    isotropic (Lorentz–Lorenz):  (n̄² − 1)/(n̄² + 2) = K α_iso
    anisotropic (Vuks):          (n_i² − 1)/(n̄² + 2) = K ⟨α⟩_ii,   i = in-plane (o) or along the film normal (e)
⟨α⟩ is the laboratory-frame tensor averaged over the molecules. Three ways to get it:
  • --film: the reference structure (the geometry of the polarizability calculation) fitted onto every molecule of
    an MD film (.gro, residue atom order = reference order, as made by film-setup) and R α Rᵀ averaged — exact for the
    film model;
  • --S: order parameter S = ⟨(3cos²β − 1)/2⟩ of the long polarizability axis (β from the film normal), uniaxial
    molecule: α_zz = α_iso + (2/3) S Δα, α_xx = α_iso − (1/3) S Δα, Δα = α_long − (α_mid + α_short)/2;
  • --theta: the same with S = 1 − (3/2)Θ, i.e. Θ = ⟨sin²β⟩ of the long polarizability axis. The Θ of the theta
    command is that of the transition dipole; it applies here only when the dipole lies along the long axis.
The polarizability of a 'polar' job is the static electronic one; at visible wavelengths α (and n) are a few
per cent larger (polar=dcshg or CPHF=RdFreq gives α(ω)).
"""
import math
import re

import numpy as np

N_A = 6.02214076e23
BOHR3_CM3 = (0.529177210903e-8) ** 3


def _sym6(v):
    xx, xy, yy, xz, yz, zz = v
    return np.array([[xx, xy, xz], [xy, yy, yz], [xz, yz, zz]], float)


def read_polar(path):
    """(α 3×3 in bohr³, symbols, coordinates Å in the same frame) from a Gaussian output (archive entry: Polar= and
    the archive geometry, both in the input orientation), a Gaussian fchk (Polarizability, Current cartesian
    coordinates) or an ORCA output (raw cartesian tensor; geometry from the last CARTESIAN COORDINATES (ANGSTROEM))."""
    text = open(path, encoding="utf-8", errors="ignore").read()
    low = path.lower()
    if low.endswith((".fchk", ".fch")):
        from .gaussian_io import read_fchk, BOHR2ANG, ELEMENTS
        d = read_fchk(path)
        if "Polarizability" not in d:
            raise ValueError(f"{path}: no Polarizability in the fchk (polar job)")
        xyz = np.array(d["Current cartesian coordinates"], float).reshape(-1, 3) * BOHR2ANG
        return _sym6(d["Polarizability"][:6]), [ELEMENTS[z] for z in d["Atomic numbers"]], xyz
    if "The raw cartesian tensor (atomic units):" in text:
        i = text.rindex("The raw cartesian tensor (atomic units):")
        rows = [ln.split() for ln in text[i:].splitlines()[1:4]]
        A = np.array([[float(x) for x in r[:3]] for r in rows])
        sym, X = [], []
        j = text.rfind("CARTESIAN COORDINATES (ANGSTROEM)")
        if j >= 0:
            for ln in text[j:].splitlines()[2:]:
                p = ln.split()
                if len(p) != 4:
                    break
                sym.append(p[0].capitalize())
                X.append([float(v) for v in p[1:]])
        return 0.5 * (A + A.T), sym, np.array(X)
    arch = _archive(text)
    if arch is not None:
        sep, secs = arch
        pol = re.search(r"Polar=([-\d.Ee,+]+)", sep.join(secs))
        if pol:
            geo = secs[3].split(sep)[1:]
            sym, X = [], []
            for g in geo:
                p = g.split(",")
                sym.append(p[0].split("-")[0].strip().capitalize())
                X.append([float(v) for v in p[-3:]])
            return _sym6([float(v) for v in pol.group(1).split(",")[:6]]), sym, np.array(X)
    m = re.findall(r"Exact polarizability:\s+" + r"\s+".join([r"(-?\d+\.\d+)"] * 6), text)
    if m:
        return _sym6([float(v) for v in m[-1]]), [], np.zeros((0, 3))
    raise ValueError(f"{path}: no polarizability (Gaussian polar / freq output or fchk, ORCA polar output)")


def _archive(text):
    starts = [m.start() for m in re.finditer(r"^ 1[\\|]1[\\|]", text, re.M)]
    if not starts:
        return None
    k = starts[-1]
    end = text.find("@", k)
    arch = "".join(line[1:] if line.startswith(" ") else line for line in text[k:end].splitlines())
    sep = "|" if arch[1] == "|" else "\\"
    return sep, arch.split(sep + sep)


def principal(alpha):
    w, V = np.linalg.eigh(0.5 * (np.asarray(alpha) + np.asarray(alpha).T))
    return w, V                                         # ascending: short, mid, long


def uniaxial_tensor(alpha, S):
    """Laboratory ⟨α⟩ (diagonal xx = yy, zz) of molecules whose long polarizability axis has order parameter S."""
    w, _ = principal(alpha)
    iso = float(w.mean())
    da = float(w[2] - 0.5 * (w[0] + w[1]))
    return np.diag([iso - S * da / 3, iso - S * da / 3, iso + 2 * S * da / 3])


def film_tensor(path, ref_sym, ref_X, alpha, resname=None, frames=None, normal=(0, 0, 1), per_molecule=None,
                fit_atoms=None, max_rmsd=1.5):
    """⟨R α Rᵀ⟩ over the molecules of an MD film (all frames unless `frames`); z = film normal. Also S of the long
    axis and the largest fit RMSD. fit_atoms: 0-based atoms of the rigid core used for the rotations (flexible
    molecules; default the heavy atoms); max_rmsd: Å above which the fit is refused."""
    from .morphology import kabsch_batch, read_trajectory, split_residues, unwrap
    from .orientation import _heavy
    ref_X = np.asarray(ref_X, float)
    hv = _heavy(ref_sym) if fit_atoms is None else np.asarray(fit_atoms, int)
    nz = np.asarray(normal, float) / np.linalg.norm(normal)
    Ts, cos2, rmax, nres = [], [], 0.0, 0
    _, V = principal(alpha)
    for f in read_trajectory(path, None, frames):
        res = [idx for rn, idx in split_residues(f) if len(idx) == len(ref_sym) and (resname is None or rn == resname)]
        if not res:
            raise ValueError(f"{path}: no residue with {len(ref_sym)} atoms" + (f" named {resname}" if resname else ""))
        nres = len(res)
        P = np.array([unwrap(f["X"][idx], f["box"]) for idx in res])
        R, _, rmsd = kabsch_batch(P[:, hv], ref_X[hv])
        rmax = max(rmax, float(rmsd.max()))
        if rmsd.max() > max_rmsd:
            raise ValueError(f"{path}: mapping RMSD up to {rmsd.max():.2f} Å — atom order differs from the reference, "
                             "or the molecule is flexible: fit on its rigid core (--fit-atoms) or raise --max-rmsd")
        Ts.append(np.einsum("mab,bc,mdc->mad", R, alpha, R))
        cos2.append(np.einsum("mab,b->ma", R, V[:, 2]) @ nz)
        if per_molecule is not None:
            per_molecule.setdefault("R", []).append(R)
            per_molecule.setdefault("z", []).append(P.mean(1) @ nz)
            per_molecule.setdefault("area", []).append(_box_area(f["box"]))
            per_molecule.setdefault("T", []).append(Ts[-1])
    T = np.concatenate(Ts)
    c = np.concatenate(cos2) ** 2
    # rotate the lab tensor so that z is the film normal (identity for the default normal)
    return T.mean(0), float(np.mean(1.5 * c - 0.5)), rmax, nres


def _box_area(box):
    b = np.asarray(box, float)
    if b.ndim == 1:
        return float(b[0] * b[1])
    return float(np.linalg.norm(np.cross(b[0], b[1])))


def indices(alpha_lab, rho, M, alpha_iso=None, N=None):
    """n_o (in-plane, mean of xx and yy), n_e (along z), n̄ from a laboratory tensor (bohr³). N (cm⁻³) overrides
    ρ N_A / M (used for the slices of a depth profile)."""
    a = np.asarray(alpha_lab, float)
    iso = float(np.trace(a) / 3) if alpha_iso is None else alpha_iso
    N = rho * N_A / M if N is None else N
    K = 4 * math.pi / 3 * N * BOHR3_CM3
    if K * iso >= 1:
        raise ValueError("K·α ≥ 1 (polarization catastrophe): check density, molar mass and units (bohr³)")
    nbar2 = (1 + 2 * K * iso) / (1 - K * iso)
    ao = 0.5 * (a[0, 0] + a[1, 1])
    ae = a[2, 2]
    no2 = 1 + K * ao * (nbar2 + 2)
    ne2 = 1 + K * ae * (nbar2 + 2)
    return {"N_cm-3": N, "K_alpha_iso": K * iso, "alpha_iso_bohr3": iso, "alpha_inplane_bohr3": ao,
            "alpha_normal_bohr3": ae, "n_iso": math.sqrt(nbar2), "n_o": math.sqrt(no2), "n_e": math.sqrt(ne2),
            "birefringence": math.sqrt(ne2) - math.sqrt(no2)}


def write_nk(path, n, lam=(380.0, 800.0)):
    """Constant-index table for outcouple --nk (λ n k)."""
    with open(path, "w", encoding="utf-8") as fh:
        for L in lam:
            fh.write(f"{L:.1f} {n:.5f} 0.0\n")



# ---------------------------------------------------------------------------------------------- dispersion, depth
HC_EV_NM = 1239.841984


def lambda_grid(spec="380:800:20"):
    """"a:b:step" (nm) or a comma list."""
    if ":" in spec:
        a, b, st = (float(x) for x in spec.split(":"))
        return list(np.arange(a, b + 0.5 * st, st))
    return [float(x) for x in spec.replace(",", " ").split()]


def dispersion(alpha_lab, rho, M, e0, lams):
    """n(λ) with a single-oscillator polarizability α(ω) = α(0) / (1 − (ħω/E0)²) (E0 / eV: the effective
    excitation energy of the polarizability, close to the first strong absorption; below the absorption edge only).
    Returns [{lambda_nm, n_iso, n_o, n_e, birefringence}]."""
    rows = []
    for L in lams:
        x = (HC_EV_NM / L / e0) ** 2
        if x >= 0.97:
            raise ValueError(f"λ = {L:g} nm is at or above the oscillator energy E0 = {e0:g} eV "
                             f"({HC_EV_NM / e0:.0f} nm): the model holds only below the absorption")
        r = indices(np.asarray(alpha_lab, float) / (1 - x), rho, M)
        rows.append({"lambda_nm": float(L), "n_iso": r["n_iso"], "n_o": r["n_o"], "n_e": r["n_e"],
                     "birefringence": r["birefringence"]})
    return rows


def write_nk_table(path, rows, key="n_o"):
    """λ n k table (k = 0) for outcouple --nk."""
    with open(path, "w", encoding="utf-8") as fh:
        for r in rows:
            fh.write(f"{r['lambda_nm']:.1f} {r[key]:.5f} 0.0\n")


def depth_profile(T_mol, z, area, nframes, dz=10.0, min_mol=3):
    """n_o(z), n_e(z) in slices of thickness dz (Å) along the film normal: local number density from the molecules
    whose centroid lies in the slice and their mean tensor (all frames pooled; area = mean box area / Å²). Slices
    with fewer than min_mol molecules per frame are skipped (surfaces). Returns [{z0, z1, molecules, N_cm-3, n_o, n_e,
    birefringence}]."""
    T_mol, z = np.asarray(T_mol), np.asarray(z)
    edges = np.arange(float(z.min()), float(z.max()) + dz, dz)
    out = []
    for k, (z0, z1) in enumerate(zip(edges[:-1], edges[1:])):
        sel = (z >= z0) & ((z < z1) | (k == len(edges) - 2))
        n = int(sel.sum())
        if n / nframes < min_mol:
            continue
        N = n / (nframes * area * dz * 1e-24)
        try:
            r = indices(T_mol[sel].mean(0), None, None, N=N)
        except ValueError:
            continue
        out.append({"z0": float(z0), "z1": float(z1), "molecules": n / nframes, "N_cm-3": N, "n_o": r["n_o"],
                    "n_e": r["n_e"], "birefringence": r["birefringence"]})
    return out


# ------------------------------------------------------------------------- sum over states: n(λ) and k(λ)
HARTREE_EV = 27.211386245988


def read_td_states(path):
    """Excited states of a Gaussian TD output: energies / eV, transition dipoles (au, n×3), oscillator strengths, and
    the geometry printed before the last dipole block (symbols, Å) — the frame of the dipoles."""
    from .orientation import read_tdm_log
    txt = open(path, encoding="utf-8", errors="ignore").read()
    E = {}
    for m in re.finditer(r"Excited State\s+(\d+):.*?(-?\d+\.\d+)\s+eV", txt):
        E[int(m.group(1))] = float(m.group(2))                # later blocks (last job step) win
    sym, X, _, _ = read_tdm_log(path, 1)
    pos = [m.start() for m in re.finditer(r"Ground to excited state transition electric dipole moments", txt)][-1]
    st, D, F = [], [], []
    for ln in txt[pos:].splitlines()[2:]:
        p = ln.split()
        if len(p) < 6 or not p[0].isdigit():
            break
        st.append(int(p[0]))
        D.append([float(x) for x in p[1:4]])
        F.append(float(p[5]))
    miss = [s for s in st if s not in E]
    if miss:
        raise ValueError(f"{path}: no excitation energy for states {miss}")
    return {"E_eV": np.array([E[s] for s in st]), "d_au": np.array(D), "f": np.array(F), "symbols": sym, "X": X}


def align_states(td, sym, X):
    """Rotate the transition dipoles of read_td_states into the frame of (sym, X) (the polarizability geometry) by
    a heavy-atom fit; returns (rotated dipoles, RMSD Å)."""
    from .orientation import _heavy
    from .polar import _kabsch
    if [s.capitalize() for s in td["symbols"]] != [s.capitalize() for s in sym]:
        raise ValueError("the TD output and the polarizability output have different atoms or atom order")
    hv = _heavy(sym)
    A, B = np.asarray(td["X"])[hv], np.asarray(X)[hv]
    R = _kabsch(A, B)
    rmsd = float(np.sqrt((((A - A.mean(0)) @ R - (B - B.mean(0))) ** 2).sum(1).mean()))
    return np.asarray(td["d_au"]) @ R, rmsd


def sos_alpha(E_eV, d_au, w_eV, gamma_eV=0.15, shape="lorentz"):
    """Complex polarizability tensor (bohr³) of the states at photon energy w: Σ 2E d dᵀ / (E² − ω² − iγω) (Lorentz
    oscillators, γ = full width / eV). shape "gauss": each band a Gaussian of FWHM gamma with the Kramers–Kronig
    partner (Dawson function), so the absorption falls off quickly below the band instead of a Lorentz tail."""
    E = np.asarray(E_eV, float) / HARTREE_EV
    w, g = w_eV / HARTREE_EV, gamma_eV / HARTREE_EV
    d = np.asarray(d_au, float)
    if shape == "gauss" and g > 0:
        from scipy.special import dawsn
        sg = g / (2 * math.sqrt(2 * math.log(2)))
        H = lambda x: math.sqrt(2) / sg * dawsn(x / (sg * math.sqrt(2)))          # Hilbert transform of the Gaussian
        G = lambda x: np.exp(-0.5 * (x / sg) ** 2) / (sg * math.sqrt(2 * math.pi))
        # 1/(E − ω) + 1/(E + ω) with δ → Gaussian: real −H(ω − E) + H(ω + E), imaginary π[G(ω − E) − G(ω + E)]
        c = (H(w + E) - H(w - E)) + 1j * math.pi * (G(w - E) - G(w + E))
    else:
        c = 2 * E / (E ** 2 - w ** 2 - 1j * g * w)
    return np.einsum("n,na,nb->ab", c, d, d)


def background(alpha0, E_eV, d_au, gamma_eV=0.0, shape="lorentz"):
    """Static polarizability not covered by the computed states: α(0) − α_SOS(0), negative eigenvalues set to 0.
    Returns (tensor, fraction of α_iso covered by the states)."""
    a_s = sos_alpha(E_eV, d_au, 0.0, gamma_eV if shape == "gauss" else 0.0, shape).real
    bg = np.asarray(alpha0, float) - a_s
    w, V = np.linalg.eigh(0.5 * (bg + bg.T))
    bg = (V * np.clip(w, 0, None)) @ V.T
    return bg, float(np.trace(a_s) / np.trace(alpha0))


def complex_indices(a_lab, N_cm3):
    """Vuks with complex tensors: (n_i² − 1)/(n̄² + 2) = K α_ii → n + ik for o (in-plane) and e (normal)."""
    K = 4 * math.pi / 3 * N_cm3 * BOHR3_CM3
    iso = np.trace(a_lab) / 3
    nb2 = (1 + 2 * K * iso) / (1 - K * iso)
    o = np.sqrt(1 + K * 0.5 * (a_lab[0, 0] + a_lab[1, 1]) * (nb2 + 2))
    e = np.sqrt(1 + K * a_lab[2, 2] * (nb2 + 2))
    b = np.sqrt(nb2)
    return o, e, b


def lab_operator(R=None, alpha=None, S=None):
    """Function A (molecular frame) → laboratory tensor: mean of R A Rᵀ over film molecules (R: M×3×3), or the
    uniaxial average with order parameter S of the long axis of alpha, or the isotropic average."""
    if R is not None:
        R = np.asarray(R)
        return lambda A: np.einsum("mab,bc,mdc->ad", R, A, R) / len(R)
    if S is not None:
        _, V = principal(alpha)

        def f(A):
            P = V.T @ A @ V                                  # components in the frame of α (short, mid, long)
            iso = np.trace(P) / 3
            da = P[2, 2] - 0.5 * (P[0, 0] + P[1, 1])
            return np.diag([iso - S * da / 3, iso - S * da / 3, iso + 2 * S * da / 3])
        return f
    return lambda A: np.eye(3) * np.trace(A) / 3


def sos_dispersion(alpha0, E_eV, d_au, lab, N_cm3, lams, gamma_eV=0.15, e_bg=None, shape="lorentz"):
    """n_o, k_o, n_e, k_e (and n̄, k̄) at the wavelengths: computed states as Lorentz (or Gaussian, shape) oscillators
    plus the background (α(0) not covered by them) as one oscillator at e_bg (default 1.5 × the highest state)."""
    bg, cover = background(alpha0, E_eV, d_au, gamma_eV, shape)
    e_bg = float(e_bg or 1.5 * max(E_eV))
    rows = []
    for L in lams:
        w = HC_EV_NM / L
        if w >= 0.97 * e_bg:
            raise ValueError(f"λ = {L:g} nm is at or above the background oscillator ({e_bg:g} eV)")
        A = sos_alpha(E_eV, d_au, w, gamma_eV, shape) + bg / (1 - (w / e_bg) ** 2)
        o, e, b = complex_indices(lab(A), N_cm3)
        rows.append({"lambda_nm": float(L), "n_iso": float(b.real), "k_iso": float(abs(b.imag)),
                     "n_o": float(o.real), "k_o": float(abs(o.imag)), "n_e": float(e.real), "k_e": float(abs(e.imag)),
                     "birefringence": float(e.real - o.real)})
    return rows, {"covered_fraction": cover, "E_bg_eV": e_bg, "gamma_eV": gamma_eV, "lineshape": shape,
                  "alpha_bg_bohr3": bg.tolist()}


def write_nk_complex(path, rows, comp="o"):
    """λ n k table with the absorption (outcouple --nk)."""
    with open(path, "w", encoding="utf-8") as fh:
        for r in rows:
            fh.write(f"{r['lambda_nm']:.1f} {r['n_' + comp]:.5f} {r['k_' + comp]:.5f}\n")
