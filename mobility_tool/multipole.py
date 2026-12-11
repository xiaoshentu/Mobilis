"""Molecular dipole and quadrupole moments as screening descriptors (multipole), and the distribution of molecular
dipoles in an MD film (film-dipoles).

Quadrupole (Buckingham, traceless):  Θ_ij = ½ Σ q (3 r_i r_j − r² δ_ij)
Sources: the moments Gaussian prints (Dipole moment / Quadrupole moment, field-independent basis, Debye and
Debye·Å, from the electron density), or atomic charges (ESP / CHELPG or Mulliken of the same output; a point-charge
approximation). The Cartesian second moment is moved to the centre of mass, Q'_ij = Q_ij − a_i μ_j − a_j μ_i
(neutral molecule), so the quadrupole of a polar molecule does not depend on the orientation Gaussian used.
Gaussian's own "Traceless Quadrupole moment" is Q_ij − δ_ij tr Q/3 = (2/3) Θ_ij; both conventions are written.

Molecular frame: gyration axes of the heavy atoms (long, short, plane normal; filmorder.axes). Θ_normal is the
component perpendicular to the π plane, the descriptor Qπ of Markina et al., Adv. Energy Mater. 11, 2102363 (2021)
(A–D–A acceptors: Θ_normal > 0 in their sign convention for the potential above the π face; they find the best
non-fullerene acceptors near Qπ ≈ 100 e·a0²). Units: D·Å and e·a0² (1 e·a0² = 1.34504 D·Å). Compare values computed
at one level of theory only.

film-dipoles: μ = Σ q_a r_a of every molecule of a film with the MD coordinates (conformational spread) and the
charges of the gas-phase molecule (atom order of the residue = order of the charges). Mondal et al., Chem. Phys.
Rev. 2, 031304 (2021) show broad dipole distributions from soft dihedrals and only a loose correlation of the mean
dipole with the energetic disorder σ (higher multipoles matter, e.g. TMBT)."""
import re

import numpy as np

EA0_DA = 1.34504          # 1 e·a0² in D·Å
E_A_TO_D = 4.80320        # 1 e·Å in Debye


def _frame_axes(sym, X):
    from .filmorder import axes
    hv = np.array([s != "H" for s in sym])
    if hv.sum() < 3:
        hv = np.ones(len(sym), bool)
    v, L = axes(np.asarray(X, float)[hv])
    return v, L


def _last_block(text, head, pos_limit=None):
    idx = [m.end() for m in re.finditer(re.escape(head), text) if pos_limit is None or m.start() < pos_limit]
    return idx[-1] if idx else None


def _vals(chunk, keys):
    out = {}
    for k in keys:
        m = re.search(rf"\b{k}=\s*(-?\d+\.\d+)", chunk)
        if not m:
            return None
        out[k] = float(m.group(1))
    return out


def read_gaussian_moments(path):
    """Dipole (D) and Cartesian quadrupole (D·Å) printed last in a Gaussian output, with the geometry of the
    orientation they refer to. Returns dict(symbols, X (Å), mu (3,), Q (3,3) or None)."""
    from .gaussian_io import ELEMENTS
    text = open(path, encoding="utf-8", errors="ignore").read()
    p = _last_block(text, "Dipole moment (field-independent basis, Debye):")
    if p is None:
        raise ValueError(f"{path}: no 'Dipole moment' block (single point or optimization output of Gaussian)")
    d = _vals(text[p:p + 400], ("X", "Y", "Z"))
    mu = np.array([d["X"], d["Y"], d["Z"]])
    Q = None
    q = text.find("Quadrupole moment (field-independent basis, Debye-Ang):", p)
    if q >= 0 and q - p < 600:
        v = _vals(text[q:q + 500], ("XX", "YY", "ZZ", "XY", "XZ", "YZ"))
        if v:
            Q = np.array([[v["XX"], v["XY"], v["XZ"]], [v["XY"], v["YY"], v["YZ"]], [v["XZ"], v["YZ"], v["ZZ"]]])
    blocks = [m for m in re.finditer(r"(Standard|Input) orientation:.*?-{5,}\n.*?-{5,}\n(.*?)\n\s*-{5,}", text, re.S)
              if m.start() < p]
    if not blocks:
        raise ValueError(f"{path}: no geometry before the dipole block")
    std = [m for m in blocks if m.group(1) == "Standard"]
    blk = (std or blocks)[-1].group(2)
    sym, X = [], []
    for ln in blk.splitlines():
        s = ln.split()
        sym.append(ELEMENTS[int(s[1])])
        X.append([float(s[3]), float(s[4]), float(s[5])])
    return {"symbols": sym, "X": np.array(X), "mu": mu, "Q": Q}


def moments_from_charges(sym, X, q, origin=None):
    """Dipole (D) and Cartesian second moment Σ q r r (D·Å) of point charges about `origin` (default: centre of
    mass)."""
    from .gaussian_io import MASSES
    X = np.asarray(X, float)
    q = np.asarray(q, float)
    if origin is None:
        m = np.array([MASSES.get(s, 12.0) for s in sym])
        origin = (m[:, None] * X).sum(0) / m.sum()
    R = X - origin
    mu = (q[:, None] * R).sum(0) * E_A_TO_D
    Q = np.einsum("a,ai,aj->ij", q, R, R) * E_A_TO_D
    return mu, Q, float(q.sum())


def shift_second_moment(Q, mu, a, qtot=0.0):
    """Cartesian second moment about a new origin shifted by a (Å) from the old one; μ in D, Q in D·Å."""
    a = np.asarray(a, float)
    return Q - np.outer(a, mu) - np.outer(mu, a) + qtot * E_A_TO_D * np.outer(a, a)


def buckingham(Q):
    tr = np.trace(Q)
    return 0.5 * (3 * Q - tr * np.eye(3))


def analyse(sym, X, mu, Q=None, qtot=0.0, origin_used=None):
    """Descriptors in the molecular frame. Q: Cartesian second moment about origin_used (Å; default: the
    coordinate origin) — moved to the centre of mass here."""
    from .gaussian_io import MASSES
    X = np.asarray(X, float)
    m = np.array([MASSES.get(s, 12.0) for s in sym])
    com = (m[:, None] * X).sum(0) / m.sum()
    v, L = _frame_axes(sym, X)
    out = {"n_atoms": len(sym), "dipole_D": float(np.linalg.norm(mu)), "mu_frame_D": (v @ mu).tolist(),
           "extents_A": L.tolist()}
    if Q is not None:
        o = np.zeros(3) if origin_used is None else np.asarray(origin_used, float)
        Qc = shift_second_moment(Q, mu, com - o, qtot)
        Th = buckingham(Qc)
        Tf = v @ Th @ v.T                        # rows/cols: long, short, normal
        w, U = np.linalg.eigh(Th)
        k = int(np.argmax(np.abs(w)))
        out.update({
            "theta_DA": Th.tolist(), "theta_frame_DA": Tf.tolist(),
            "theta_long_DA": float(Tf[0, 0]), "theta_short_DA": float(Tf[1, 1]), "theta_normal_DA": float(Tf[2, 2]),
            "theta_normal_au": float(Tf[2, 2] / EA0_DA), "theta_long_au": float(Tf[0, 0] / EA0_DA),
            "theta_principal_DA": sorted(w.tolist()),
            "theta_max_abs_DA": float(w[k]),
            "angle_main_axis_normal_deg": float(np.degrees(np.arccos(min(1.0, abs(U[:, k] @ v[2]))))),
            "gaussian_traceless_normal_DA": float(Tf[2, 2] * 2 / 3),
            "norm_DA": float(np.sqrt(np.sum(Th * Th) * 2 / 3)),
        })
    if out["dipole_D"] > 0.1 and Q is not None:
        out["note"] = "polar molecule: quadrupole taken about the centre of mass"
    return out


def multipole_from_log(path, source="density"):
    """source: density (moments printed by Gaussian) or charges (ESP / Mulliken charges of the same output)."""
    if source == "density":
        d = read_gaussian_moments(path)
        res = analyse(d["symbols"], d["X"], d["mu"], d["Q"])
        res["source"] = "density"
    else:
        from .gaussian_io import read_geometry
        from .interaction import read_charges
        q, kind = read_charges(path)
        atoms = read_geometry(path)
        sym = [a[0] for a in atoms]
        X = np.array([a[1:] for a in atoms], float)
        if len(q) != len(sym):
            raise ValueError(f"{path}: {len(q)} charges for {len(sym)} atoms")
        mu, Q, qt = moments_from_charges(sym, X, q, origin=np.zeros(3))
        res = analyse(sym, X, mu, Q, qt)
        res["source"] = f"charges ({kind})"
    res["file"] = str(path)
    return res


# ------------------------------------------------------------------------------------------------ film dipoles
def read_charge_list(path, natom=None):
    """Charges from a Gaussian output (ESP preferred) or a text file (one value per line, or 'element q')."""
    import os
    if os.path.splitext(path)[1].lower() in (".log", ".out"):
        from .interaction import read_charges
        q, _ = read_charges(path)
    else:
        q = []
        for ln in open(path, encoding="utf-8", errors="ignore"):
            s = ln.replace(",", " ").split()
            if not s or s[0].startswith("#"):
                continue
            try:
                q.append(float(s[-1]))
            except ValueError:
                continue
        q = np.array(q)
    if natom is not None and len(q) != natom:
        raise ValueError(f"{path}: {len(q)} charges, but the residue has {natom} atoms")
    return np.asarray(q, float)


def film_dipoles(gro, charges, resname=None, frames=None, gas=None):
    """Molecular dipoles (D) of all residues `resname` of a film from the MD coordinates and fixed charges.
    gas: Gaussian output of the isolated molecule (dipole printed there, for comparison). Returns dict."""
    from .morphology import read_trajectory, split_residues, unwrap
    fr = read_trajectory(gro, None, frames)
    res0 = split_residues(fr[0])
    if resname is None:
        names = [rn for rn, _ in res0]
        resname = max(set(names), key=names.count)
    sel = [idx for rn, idx in res0 if rn == resname]
    if not sel:
        raise ValueError(f"{gro}: no residue named {resname}")
    natom = len(sel[0])
    q = read_charge_list(charges, natom)
    qt = float(q.sum())
    vals, vecs = [], []
    for f in fr:
        for rn, idx in split_residues(f):
            if rn != resname or len(idx) != natom:
                continue
            X = unwrap(f["X"][idx], f["box"])
            mu = (q[:, None] * (X - X.mean(0))).sum(0) * E_A_TO_D
            vals.append(float(np.linalg.norm(mu)))
            vecs.append(mu)
    v = np.array(vals)
    V = np.array(vecs)
    out = {"file": str(gro), "resname": resname, "n_frames": len(fr), "n_values": int(len(v)), "charge_sum": qt,
           "mean_D": float(v.mean()), "sd_D": float(v.std(ddof=1)) if len(v) > 1 else 0.0,
           "median_D": float(np.median(v)), "p10_D": float(np.percentile(v, 10)), "p90_D": float(np.percentile(v, 90)),
           "rms_D": float(np.sqrt((v ** 2).mean())),
           "net_dipole_per_molecule_z_D": float(V[:, 2].mean()) if len(V) else 0.0,
           "values_D": v.tolist()}
    if gas:
        try:
            out["gas_D"] = float(np.linalg.norm(read_gaussian_moments(gas)["mu"]))
        except ValueError:
            from .gaussian_io import read_geometry
            atoms = read_geometry(gas)
            X = np.array([a[1:] for a in atoms], float)
            if len(X) == natom:
                out["gas_D"] = float(np.linalg.norm((q[:, None] * (X - X.mean(0))).sum(0)) * E_A_TO_D)
    return out


def dipole_figure(res, out):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    v = np.array(res["values_D"])
    fig, ax = plt.subplots(figsize=(4.0, 3.0))
    ax.hist(v, bins=min(40, max(8, len(v) // 10)), color="#3C5DA8", alpha=0.8)
    ax.axvline(res["mean_D"], color="#C8423B", lw=1, label=f"mean {res['mean_D']:.2f} D")
    if "gas_D" in res:
        ax.axvline(res["gas_D"], color="0.3", ls="--", lw=1, label=f"gas {res['gas_D']:.2f} D")
    ax.set_xlabel("|μ| / D")
    ax.set_ylabel("count")
    ax.legend(frameon=False, fontsize=7)
    for sp in ("top", "right"):
        ax.spines[sp].set_visible(False)
    fig.tight_layout()
    fig.savefig(out, dpi=300, facecolor="white")
    plt.close(fig)
    return out
