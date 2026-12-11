"""Molecular order in deposited films (order) and the rate model of orientation during vapour deposition
(order-model).

Order parameters of a molecular axis u with respect to the film normal e_z (Scherer et al., Adv. Energy Mater. 14,
2403124 (2024)):

    S_u = ½ ⟨3 (u·e_z)² − 1⟩          S = 1: all axes along the normal, S = −½: all axes in the film plane, 0: isotropic

Axes of every molecule from its own MD coordinates (heavy atoms, or the atoms given with --atoms, e.g. the
conjugated core), eigenvectors of the gyration tensor: long axis (largest extent), short axis, plane normal
(smallest extent). With the convention of Scherer 2024 (vector perpendicular to the molecular plane):
S_z(normal) > 0 → molecules lying flat (face-on), S_z(normal) < 0 → standing (edge-on), 0 → isotropic. For
rod-like molecules the long axis is the relevant one: S(long) = −½ when all lie in the plane. The plane normal is
only meaningful for flat molecules: the ratio L3/L2 of the smallest to the middle extent is reported (> 0.6:
the normal is ill-defined, e.g. spiro or star-shaped molecules).

Depth profile in slabs of the centroid z; surface layers can be left out (--trim-bottom / --trim-top, nm from the
lowest / highest centroid) as in Scherer 2024 before refractive indices are computed.

Rate model (Scherer 2024): mobile molecules at the surface reorient from flat-lying to standing with the rate
ω_f→u = ω0 exp(−ΔU/k_BT) before they are buried by the next layer (deposition rate Ω):

    S(T) = [S_f + η S_u] / (1 + η),     η = l ω_f→u / Ω = A exp(−ΔU / k_BT)

S_f, S_u: order parameters of flat-lying and standing molecules; A = l ω0 / Ω. A rate change by a factor f
(Ω → f Ω) changes A to A / f, so the model predicts S at the experimental rate from simulated temperatures once
A and ΔU are known — with the caveat of the paper that S_f and S_u broaden near Tg (films become isotropic), which
the constant-S_f, S_u model does not contain: fit only temperatures well below Tg."""
import numpy as np

KB_EV = 8.617333262e-5


def _elements(names):
    from .morphology import guess_element
    out = []
    for n in names:
        try:
            out.append(guess_element(n))
        except ValueError:
            out.append("X")
    return out


def parse_atoms(spec, n):
    """'1-12,15' (1-based) → 0-based index array; empty → None."""
    if not spec:
        return None
    idx = []
    for part in spec.replace(" ", "").split(","):
        if not part:
            continue
        if "-" in part:
            a, b = part.split("-", 1)
            idx.extend(range(int(a), int(b) + 1))
        else:
            idx.append(int(part))
    idx = np.array(sorted(set(idx)), int) - 1
    if idx.min() < 0 or idx.max() >= n:
        raise ValueError(f"atom numbers out of range 1–{n}")
    return idx


def axes(X):
    """Gyration axes of one molecule (rows: long, short, normal) and extents L1 ≥ L2 ≥ L3 (Å)."""
    Y = X - X.mean(0)
    w, v = np.linalg.eigh(Y.T @ Y / len(Y))
    w, v = w[::-1], v[:, ::-1]
    return v.T, 2 * np.sqrt(5 * np.clip(w, 0, None))


def S_of(cos):
    return float(np.mean(1.5 * cos ** 2 - 0.5)) if len(cos) else float("nan")


def film_order(path, resname=None, atoms=None, frames=None, trim_bottom=0.0, trim_top=0.0, nslab=5, normal=(0, 0, 1)):
    """Order parameters of the molecules of a film (.gro / .pdb, all frames unless `frames`).
    resname: only these residues (default: the most common residue name); atoms: 1-based atom numbers within the
    residue for the axes (default: heavy atoms). trim_bottom / trim_top: nm left out at the bottom / top of the
    centroid distribution. Returns dict."""
    from .morphology import read_trajectory, split_residues, unwrap
    fr = read_trajectory(path, None, frames)
    nz = np.asarray(normal, float)
    nz = nz / np.linalg.norm(nz)
    res0 = split_residues(fr[0])
    if resname is None:
        names = [rn for rn, _ in res0]
        resname = max(set(names), key=names.count)
    sel = [(rn, idx) for rn, idx in res0 if rn == resname]
    if not sel:
        raise ValueError(f"{path}: no residue named {resname}")
    natom = len(sel[0][1])
    el = _elements([fr[0]["names"][i] for i in sel[0][1]])
    if atoms:
        pick = parse_atoms(atoms, natom)
    else:
        pick = np.array([k for k, e in enumerate(el) if e not in ("H", "X")], int)
        if len(pick) < 3:
            pick = np.arange(natom)
    if len(pick) < 3:
        raise ValueError("at least three atoms are needed for the molecular axes")
    C, Z, L = [], [], []
    for f in fr:
        for rn, idx in split_residues(f):
            if rn != resname or len(idx) != natom:
                continue
            X = unwrap(f["X"][idx], f["box"])[pick]
            ax, ext = axes(X)
            C.append(ax @ nz)
            Z.append(float(X.mean(0) @ nz))
            L.append(ext)
    C, Z, L = np.abs(np.array(C)), np.array(Z), np.array(L)
    keep = np.ones(len(Z), bool)
    if trim_bottom > 0:
        keep &= Z >= Z.min() + 10 * trim_bottom
    if trim_top > 0:
        keep &= Z <= Z.max() - 10 * trim_top
    if keep.sum() < 3:
        raise ValueError("fewer than three molecules left after trimming the surfaces")
    Ck, Zk, Lk = C[keep], Z[keep], L[keep]
    ratio = float(np.median(Lk[:, 2] / np.maximum(Lk[:, 1], 1e-9)))
    out = {"file": str(path), "resname": resname, "n_frames": len(fr), "n_molecules": int(len(Z) // max(len(fr), 1)),
           "n_used": int(keep.sum()), "atoms_used": int(len(pick)),
           "S_long": S_of(Ck[:, 0]), "S_short": S_of(Ck[:, 1]), "S_normal": S_of(Ck[:, 2]),
           "L_A": np.median(Lk, 0).tolist(), "L3_over_L2": ratio, "normal_well_defined": ratio < 0.6,
           "z_range_A": [float(Zk.min()), float(Zk.max())]}
    out["theta_long"] = float(1 - (2 * out["S_long"] + 1) / 3)        # ⟨sin²⟩ of the long axis
    prof = []
    if len(Zk) >= 2 * nslab:
        edges = np.linspace(Zk.min(), Zk.max() + 1e-6, nslab + 1)
        for a, b in zip(edges[:-1], edges[1:]):
            m = (Zk >= a) & (Zk < b)
            if m.sum():
                prof.append({"z_A": float((a + b) / 2), "n": int(m.sum()), "S_long": S_of(Ck[m, 0]),
                             "S_normal": S_of(Ck[m, 2])})
    out["profile"] = prof
    return out


# ------------------------------------------------------------------------------------------------ rate model
def rate_model(T, Sf, Su, A, dU):
    eta = A * np.exp(-dU / (KB_EV * np.asarray(T, float)))
    return (Sf + eta * Su) / (1 + eta)


def fit_rate_model(T, S, Sf=None, Su=None):
    """Fit S(T) = [S_f + η S_u]/(1 + η), η = A exp(−ΔU/kT); S_f and/or S_u can be fixed. Returns dict."""
    from scipy.optimize import least_squares
    T = np.asarray(T, float)
    S = np.asarray(S, float)
    free = [k for k, v in (("Sf", Sf), ("Su", Su)) if v is None]
    if len(T) < len(free) + 2:
        raise ValueError(f"{len(free) + 2} free parameters need at least as many temperatures (have {len(T)})")
    lo_T = T[np.argmin(T)]
    hi_T = T[np.argmax(T)]
    best = None
    for dU0 in (0.05, 0.15, 0.3, 0.6):
        x0, lb, ub = [], [], []
        if Sf is None:
            x0.append(float(S[np.argmin(T)]))
            lb.append(-0.5)
            ub.append(1.0)
        if Su is None:
            x0.append(float(S[np.argmax(T)]))
            lb.append(-0.5)
            ub.append(1.0)
        Tm = 0.5 * (lo_T + hi_T)
        x0 += [np.log(np.exp(dU0 / (KB_EV * Tm))), dU0]      # η ≈ 1 in the middle of the range
        lb += [-50.0, 0.0]
        ub += [200.0, 5.0]

        def unpack(x):
            k = 0
            sf = Sf
            su = Su
            if Sf is None:
                sf = x[k]
                k += 1
            if Su is None:
                su = x[k]
                k += 1
            return sf, su, np.exp(x[k]), x[k + 1]

        r = least_squares(lambda x: rate_model(T, *unpack(x)) - S, x0, bounds=(lb, ub))
        if best is None or r.cost < best[0].cost:
            best = (r, unpack)
    r, unpack = best
    sf, su, A, dU = unpack(r.x)
    res = rate_model(T, sf, su, A, dU) - S
    return {"S_f": float(sf), "S_u": float(su), "A": float(A), "dU_eV": float(dU), "rms": float(np.sqrt((res ** 2).mean())),
            "fixed": [k for k in ("Sf", "Su") if k not in free], "n": int(len(T))}


def predict(fit, T, rate_factor=1.0):
    """S at temperatures T for a deposition rate changed by rate_factor (Ω → rate_factor·Ω, A → A / rate_factor)."""
    return rate_model(T, fit["S_f"], fit["S_u"], fit["A"] / rate_factor, fit["dU_eV"])


def read_table(path):
    """Columns T and S (header optional; extra columns ignored; 'T,S' or a JSON list of order outputs)."""
    import json
    import os
    if os.path.splitext(path)[1].lower() == ".json":
        d = json.load(open(path, encoding="utf-8"))
        rows = d if isinstance(d, list) else d.get("rows", [])
        return np.array([[r["T"], r["S"]] for r in rows], float)
    rows = []
    for ln in open(path, encoding="utf-8-sig", errors="ignore"):
        s = ln.strip()
        if not s or s[0] in "#;":
            continue
        try:
            v = [float(x) for x in s.replace(",", " ").split()[:2]]
        except ValueError:
            continue
        if len(v) == 2:
            rows.append(v)
    if not rows:
        raise ValueError(f"{path}: no T, S rows")
    return np.array(rows, float)


def model_figure(T, S, fit, out, rate_factors=(), T_mark=None):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    fig, ax = plt.subplots(figsize=(4.2, 3.2))
    ax.plot(T, S, "o", color="0.3", label="data")
    TT = np.linspace(min(T) * 0.9, max(T) * 1.1, 200)
    ax.plot(TT, predict(fit, TT), "-", color="#C8423B", label="fit")
    for f in rate_factors:
        ax.plot(TT, predict(fit, TT, f), "--", lw=1, label=f"rate × {f:g}")
    if T_mark:
        ax.axvline(T_mark, color="0.5", ls=":", lw=0.8)
    ax.axhline(0, color="0.8", lw=0.6)
    ax.set_xlabel("T / K")
    ax.set_ylabel("S")
    ax.legend(frameon=False, fontsize=7)
    for sp in ("top", "right"):
        ax.spines[sp].set_visible(False)
    fig.tight_layout()
    fig.savefig(out, dpi=300, facecolor="white")
    plt.close(fig)
    return out
