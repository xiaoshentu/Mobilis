"""Low-frequency modes of a molecule held by its environment (solid film, host, viscous solvent).

A gas-phase harmonic treatment lets the large-amplitude, low-frequency modes (butterfly bending, torsions of
peripheral groups) relax freely after excitation: they carry a large part of λ and broaden the bands. In a film the
surrounding molecules form a cage around the ground-state geometry. It is modelled as an extra harmonic restraint
along the S0 normal modes u_k below a cutoff, centred at the S0 minimum and the same for every electronic state:

    E_env(x) = ½ Σ_k κ_k [u_kᵀ (y − y_S0)]²            (y: mass-weighted Cartesian coordinates)

Each state X gets the Hessian H_X + K and the minimum y_X' = y_X − (H_X + K)⁺ K (y_X − y_S0): frequencies of the
caged modes rise (ω'² ≈ ω² + κ) and the displacements between the states shrink (≈ ω²/ω'² for a displaced
oscillator, so λ_k ∝ ω²/ω'² and S_k ∝ (ω/ω')³). Duschinsky mixing is kept.

κ_k come from
    * a uniform cage: κ = ω_env² for every S0 mode below the cutoff (a single parameter for scans), or
    * molecular dynamics of the molecule in its environment: classical equipartition ω_eff² = k_B T / ⟨δQ_k²⟩ of the
      S0-mode coordinates; with a reference trajectory of the free molecule (gas phase or dilute solution, same force
      field) the force-field error cancels: ω'_k = ω_k (⟨δQ_k²⟩_ref / ⟨δQ_k²⟩_env)^½, κ_k = ω'_k² − ω_k² (≥ 0).
"""
import json
import os

import numpy as np

AMU_ME = 1822.888486209
BOHR = 0.529177210903
AU2CM = 219474.6313705
KB_AU = 3.166811563e-6           # hartree per K


def _rigid_project(L, q):
    L = L - q @ (q.T @ L)
    return L / np.linalg.norm(L, axis=0)


def _internal_eig(H, q):
    """Eigenpairs of a mass-weighted Hessian in the internal space (rigid-body vectors q removed)."""
    n = H.shape[0]
    P = np.eye(n) - q @ q.T
    w2, vec = np.linalg.eigh(P @ H @ P)
    ov = np.linalg.norm(q.T @ vec, axis=0)
    keep = np.sort(np.argsort(ov)[:n - q.shape[1]])
    return vec[:, keep], w2[keep]


class EnvCage:
    """Restraint of the environment along S0 modes. kappa: {S0 mode index (ascending frequency, 0-based): κ in a.u.
    (hartree² in ω² units, i.e. ω'² − ω²)}."""

    def __init__(self, s0_fchk, kappa, source="", rows=None):
        from .decomposition import normal_modes
        from .gaussian_io import read_fchk_hessian
        st = read_fchk_hessian(s0_fchk)
        self.s0 = s0_fchk
        self.symbols = st["symbols"]
        self.coords = np.asarray(st["coords"], float)
        self.masses = np.asarray(st["masses"], float)
        _, self.L, self.w2, _ = normal_modes(st["hessian"], self.masses, self.coords)
        self.kappa = {int(k): float(v) for k, v in kappa.items() if v > 0}
        self.source = source
        self.rows = rows or []

    # ------------------------------------------------------------------ construction
    @classmethod
    def uniform(cls, s0_fchk, w_env_cm, below_cm=200.0):
        c = cls(s0_fchk, {})
        w = np.sqrt(np.abs(c.w2)) * AU2CM
        k2 = (w_env_cm / AU2CM) ** 2
        c.kappa = {int(i): k2 for i in np.where(w < below_cm)[0]}
        c.source = f"均匀笼：ω_env {w_env_cm:g} cm⁻¹，作用于 S0 中低于 {below_cm:g} cm⁻¹ 的 {len(c.kappa)} 个模"
        c.rows = [{"mode": int(i), "w_cm": float(w[i]), "w_new_cm": float(np.hypot(w[i], w_env_cm))} for i in c.kappa]
        return c

    @classmethod
    def from_json(cls, path):
        d = json.load(open(path, encoding="utf-8"))
        s0 = d["s0"] if os.path.isabs(d["s0"]) or os.path.exists(d["s0"]) else \
            os.path.join(os.path.dirname(os.path.abspath(path)), d["s0"])
        return cls(s0, {int(k): v for k, v in d["kappa_au"].items()}, d.get("source", path), d.get("rows"))

    def to_json(self, path):
        with open(path, "w", encoding="utf-8") as fh:
            json.dump({"s0": os.path.abspath(self.s0), "kappa_au": {str(k): v for k, v in self.kappa.items()},
                       "source": self.source, "rows": self.rows}, fh, ensure_ascii=False, indent=1)
        return path

    @classmethod
    def from_md(cls, s0_fchk, samples_env, samples_ref=None, T=300.0, below_cm=200.0, min_ratio=1.0):
        """samples_*: arrays (n_samples, n_atoms, 3) in Å, atoms in the order of the fchk file."""
        c = cls(s0_fchk, {})
        w = np.sqrt(np.abs(c.w2)) * AU2CM
        var_e = c.mode_variance(samples_env)
        var_r = c.mode_variance(samples_ref) if samples_ref is not None else None
        kT = KB_AU * T
        rows, kappa = [], {}
        for i in np.where(w < below_cm)[0]:
            w_md_env = np.sqrt(kT / var_e[i]) * AU2CM
            row = {"mode": int(i), "w_cm": float(w[i]), "w_md_env_cm": float(w_md_env)}
            if var_r is not None:
                w_md_ref = np.sqrt(kT / var_r[i]) * AU2CM
                ratio = max(var_r[i] / var_e[i], min_ratio)
                wn = w[i] * np.sqrt(ratio)
                row.update(w_md_ref_cm=float(w_md_ref), stiffening=float(np.sqrt(ratio)))
            else:
                wn = max(w[i], w_md_env)
            row["w_new_cm"] = float(wn)
            kappa[int(i)] = ((wn / AU2CM) ** 2 - (w[i] / AU2CM) ** 2)
            rows.append(row)
        c.kappa = {k: v for k, v in kappa.items() if v > 0}
        c.rows = rows
        c.source = ("MD：环境与参考轨迹之比" if var_r is not None else "MD：环境中的均分定理") + \
            f" ({len(samples_env)} 个样本，T = {T:g} K，S0 中低于 {below_cm:g} cm⁻¹ 的模)"
        return c

    def mode_variance(self, samples):
        """⟨δQ_k²⟩ (a.u.) of the S0 mode coordinates: every sample aligned onto S0 then onto the mean structure."""
        from .decomposition import kabsch_align
        X = np.asarray(samples, float)
        if X.shape[1] != len(self.masses):
            raise ValueError(f"轨迹中的分子有 {X.shape[1]} 个原子，S0 有 {len(self.masses)} 个")
        al = np.array([kabsch_align(self.coords, x, self.masses) for x in X])
        mean = al.mean(0)
        al = np.array([kabsch_align(mean, x, self.masses) for x in al])
        mean = al.mean(0)
        sm = np.repeat(np.sqrt(self.masses * AMU_ME), 3)
        dy = ((al - mean) / BOHR).reshape(len(al), -1) * sm
        # S0 modes rotated into the frame of the mean structure
        _, rot = kabsch_align(mean, self.coords, self.masses, return_rotation=True)
        nat = len(self.masses)
        L = (self.L.T.reshape(-1, nat, 3) @ rot).reshape(self.L.shape[1], -1).T
        Q = dy @ L
        return (Q ** 2).mean(0)

    # ------------------------------------------------------------------ use in Pair.from_fchk
    def apply(self, coords_i, coords_f, masses, li, w2i, lf, w2f, q):
        """New modes and the mass-weighted displacement y_i' − y_f' (a.u.) of a state pair in the frame of the
        initial state (coords in Å, final already aligned onto the initial one)."""
        from .decomposition import kabsch_align
        if len(masses) != len(self.masses) or not np.allclose(masses, self.masses, atol=1e-3):
            raise ValueError("--env：S0 的 fchk 与这对态的原子不一致")
        nat = len(masses)
        x0, rot = kabsch_align(coords_i, self.coords, masses, return_rotation=True)
        L0 = (self.L.T.reshape(-1, nat, 3) @ rot).reshape(self.L.shape[1], -1).T
        L0 = _rigid_project(L0, q)
        idx = sorted(self.kappa)
        U = L0[:, idx]
        K = U @ np.diag([self.kappa[i] for i in idx]) @ U.T
        sm = np.repeat(np.sqrt(masses * AMU_ME), 3)
        y0 = sm * (x0 / BOHR).ravel()
        out = []
        for L, w2, x in ((li, w2i, coords_i), (lf, w2f, coords_f)):
            H = L @ np.diag(w2) @ L.T
            Hn = H + K
            y = sm * (np.asarray(x) / BOHR).ravel()
            Ln, w2n = _internal_eig(Hn, q)
            inv = Ln @ np.diag(1.0 / w2n) @ Ln.T
            yn = y - inv @ (K @ (y - y0))
            out.append((Ln, w2n, yn))
        (lin, w2in, yi), (lfn, w2fn, yf) = out
        return lin, w2in, lfn, w2fn, yi - yf

    def describe(self):
        return self.source


def load(spec, s0_fchk, below_cm=200.0):
    """--env-modes JSON or --env-cage ω_env (cm⁻¹)."""
    if spec is None or spec == "":
        return None
    if isinstance(spec, (int, float)) or str(spec).replace(".", "", 1).isdigit():
        return EnvCage.uniform(s0_fchk, float(spec), below_cm)
    return EnvCage.from_json(spec)


# ---------------------------------------------------------------------- trajectories
def _whole(X, box):
    """Make a molecule whole across periodic boundaries (minimum image to the first atom; box rows in Å)."""
    if box is None:
        return X
    B = np.asarray(box, float)
    inv = np.linalg.inv(B)
    d = X - X[0]
    f = d @ inv
    d = (f - np.round(f)) @ B
    return X[0] + d


def samples_from_traj(paths, symbols, res=None, frames=0):
    """Coordinates (n, n_atoms, 3), Å, of every copy of the molecule in .gro (residue `res`) or multi-frame .xyz
    files; atom order must follow the fchk file (checked by element)."""
    out = []
    for p in paths:
        if p.lower().endswith(".gro"):
            from .morphology import read_gro
            frs = read_gro(p)
            if frames:
                frs = frs[-frames:]
            for fr in frs:
                rn = np.array(fr["resname"])
                names = sorted(set(rn)) if res is None else [res]
                if res is None and len(names) > 1:
                    raise ValueError(f"{p}: 有多种残基 ({', '.join(names)})，用 --res 指定")
                sel = rn == names[0]
                for rid in sorted(set(fr["resid"][sel])):
                    m = sel & (fr["resid"] == rid)
                    els = [_element(nm) for nm in np.array(fr["names"])[m]]
                    if len(els) != len(symbols) or any(a != b for a, b in zip(els, symbols)):
                        raise ValueError(f"{p}: 残基 {names[0]} {rid} 的原子 ({len(els)} 个) 与 fchk 的原子顺序不一致")
                    out.append(_whole(fr["X"][m], fr.get("box")))
        else:
            out += _xyz_frames(p, symbols, frames)
    if not out:
        raise ValueError("轨迹中没有找到分子")
    return np.array(out)


def _element(name):
    s = "".join(c for c in name if c.isalpha())
    if len(s) >= 2 and s[:2].capitalize() in ("Cl", "Br", "Si", "Se"):
        return s[:2].capitalize()
    return s[:1].upper()


def _xyz_frames(path, symbols, frames=0):
    L = open(path, encoding="utf-8", errors="ignore").read().splitlines()
    out, i = [], 0
    while i < len(L):
        if not L[i].strip():
            i += 1
            continue
        n = int(L[i].split()[0])
        rows = [l.split() for l in L[i + 2:i + 2 + n]]
        i += 2 + n
        els = [r[0].capitalize() for r in rows]
        if els != list(symbols):
            raise ValueError(f"{path}: 原子顺序与 fchk 不一致")
        out.append(np.array([[float(v) for v in r[1:4]] for r in rows]))
    return out[-frames:] if frames else out
