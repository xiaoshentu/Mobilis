"""The molecule in its crystal environment, without a wavefunction of the environment.

Hirshfeld surface (Spackman & Jayatilaka, CrystEngComm 11, 19 (2009))
    hirshfeld_surface(cluster)   w(r) = ρ_A(r) / Σ ρ(r) = 0.5 from spherical free-atom densities (atomdens.py),
                                 d_i, d_e, d_norm and the promolecular density on the surface, area, volume,
                                 contact fractions (C···H, H···H, C···C ...) and the 2D fingerprint (d_i, d_e).
    hirshfeld_figure(...)        surface coloured by d_norm (or ρ) from two sides + fingerprint plots.

Background charges (absorption / excitation energies in the crystal field)
    The central molecule is computed by TD-DFT with the environment molecules replaced by their CHELPG atomic charges
    (Gaussian keyword `charge`), which keeps an ordinary wavefunction (fchk) for hole–electron and orbital analyses;
    ONIOM is only needed when the geometry is optimized in the crystal (oniom-gen). Since every environment molecule
    is a rigid symmetry image of the same monomer in the same atom order, one CHELPG calculation of the H-optimized
    monomer gives the charges of all of them.
    write_stage1 → monomer H-only optimization + CHELPG;  write_stage2 → TD in the crystal field and in the gas phase;
    compare_td → excitation-energy shifts.
"""
import json
import os
import re

import numpy as np

from .gaussian_io import BOHR2ANG

VDW = {"H": 1.09, "B": 1.92, "C": 1.70, "N": 1.55, "O": 1.52, "F": 1.47, "Si": 2.10, "P": 1.80, "S": 1.80,
       "Cl": 1.75, "Br": 1.85, "I": 1.98, "Se": 1.90, "Ge": 2.11, "As": 1.85, "Te": 2.06}
Z = {"H": 1, "B": 5, "C": 6, "N": 7, "O": 8, "F": 9, "Si": 14, "P": 15, "S": 16, "Cl": 17, "Br": 35, "I": 53,
     "Se": 34, "Ge": 32, "As": 33, "Te": 52}


# ---------------------------------------------------------------------------------------------- cluster
def crystal_cluster(cif, radius=6.0):
    """CEDS of the crystal and [(symbols, X)] with the central molecule first (whole molecules, reference order)."""
    from .ceds import CEDS
    from .crystal import find_molecules, read_cif
    from .oniom import build_cluster
    crys = read_cif(cif)
    mols = find_molecules(crys)
    big = max(len(m["symbols"]) for m in mols)
    ce = CEDS(crys, [m for m in mols if len(m["symbols"]) > 0.5 * big])
    return ce, build_cluster(ce, radius)


def hirshfeld_cluster(cif, radius=6.0):
    """Central host molecule + every molecule (host and solvent) of the crystal within `radius` (whole molecules).
    Returns (cluster, info); the solvent of solvates is part of the environment, as in CrystalExplorer."""
    from .crysprep import classify, formula
    from .crystal import read_cif
    crys = read_cif(cif)
    cl = classify(crys)
    lat = np.asarray(crys["lattice"], float)
    mols = cl["molecules"]
    c0 = next(m for m in mols if formula(m["symbols"]) == cl["host"])
    X0 = np.asarray(c0["cart"], float)
    rmax = max(np.linalg.norm(np.asarray(m["cart"]) - m["centroid"], axis=1).max() for m in mols)
    r0 = np.linalg.norm(X0 - c0["centroid"], axis=1).max()
    reach = radius + r0 + rmax
    nmax = [int(np.ceil(reach / np.linalg.norm(lat[k]))) + 1 for k in range(3)]
    out, kinds = [(list(c0["symbols"]), X0)], {}
    for m in mols:
        Xm = np.asarray(m["cart"], float)
        for a in range(-nmax[0], nmax[0] + 1):
            for b in range(-nmax[1], nmax[1] + 1):
                for c in range(-nmax[2], nmax[2] + 1):
                    t = a * lat[0] + b * lat[1] + c * lat[2]
                    if m is c0 and a == b == c == 0:
                        continue
                    if np.linalg.norm(m["centroid"] + t - c0["centroid"]) > reach:
                        continue
                    X = Xm + t
                    if np.linalg.norm(X[:, None] - X0[None], axis=-1).min() <= radius:
                        out.append((list(m["symbols"]), X))
                        f = formula(m["symbols"])
                        kinds[f] = kinds.get(f, 0) + 1
    info = {"host": cl["host"], "neighbours": kinds,
            "solvent": {f: v for f, v in cl["kinds"].items() if v["role"] == "solvent"}}
    return out, info


# ---------------------------------------------------------------------------------------------- Hirshfeld
def _rho_table(sym, rmax_A=8.0, n=4000):
    from .atomdens import density_spline
    r = np.linspace(0.0, rmax_A, n)
    return r, density_spline(Z[sym])(r / BOHR2ANG)[0]


def promolecular(points, sym, X, cutoff=7.0):
    """Σ ρ_atom at the points (a.u.), atoms farther than cutoff ignored."""
    from scipy.spatial import cKDTree
    P = np.asarray(points, float)
    out = np.zeros(len(P))
    tree = cKDTree(P)
    tabs = {}
    for s, x in zip(sym, np.asarray(X, float)):
        idx = tree.query_ball_point(x, cutoff)
        if not idx:
            continue
        if s not in tabs:
            tabs[s] = _rho_table(s, cutoff + 0.5)
        r, rho = tabs[s]
        idx = np.asarray(idx)
        out[idx] += np.interp(np.linalg.norm(P[idx] - x, axis=1), r, rho)
    return out


def cluster_around(crys, mols, sym0, X0, radius=6.0):
    """[(symbols, X)] with the given molecule (as placed in the viewer) first and every molecule of the crystal
    (host and solvent) with an atom within `radius` Å of it; the copy that coincides with it is skipped."""
    lat = np.asarray(crys["lattice"], float)
    X0 = np.asarray(X0, float)
    c0 = X0.mean(0)
    r0 = np.linalg.norm(X0 - c0, axis=1).max()
    rmax = max(np.linalg.norm(np.asarray(m["cart"]) - np.asarray(m["cart"]).mean(0), axis=1).max() for m in mols)
    reach = radius + r0 + rmax
    nmax = [int(np.ceil(reach / np.linalg.norm(lat[k]))) + 1 for k in range(3)]
    out = [(list(sym0), X0)]
    for m in mols:
        Xm = np.asarray(m["cart"], float)
        cm = Xm.mean(0)
        for a in range(-nmax[0], nmax[0] + 1):
            for b in range(-nmax[1], nmax[1] + 1):
                for c in range(-nmax[2], nmax[2] + 1):
                    t = a * lat[0] + b * lat[1] + c * lat[2]
                    if np.linalg.norm(cm + t - c0) > reach:
                        continue
                    X = Xm + t
                    if len(X) == len(X0) and np.abs(X - X0).max() < 0.05:
                        continue                      # the molecule itself
                    if np.linalg.norm(X[:, None] - X0[None], axis=-1).min() <= radius:
                        out.append((list(m["symbols"]), X))
    return out


def surface_mesh(hs, color="dnorm", alpha=0.85):
    """Mesh dict for render.MolRenderer.meshes: per-face colours (d_norm red–white–blue, or d_e / d_i)."""
    vals = hs[color] if color in hs else hs["dnorm"]
    if color in ("dnorm",):
        vmin, vmax = dnorm_range(vals)
        cmap = dnorm_cmap(vmin, vmax)
    else:
        vmin, vmax = float(np.percentile(vals, 1)), float(np.percentile(vals, 99))
        cmap = _cmap("turbo")
    return {"verts": hs["verts"], "faces": hs["faces"], "vnormals": hs["vnormals"],
            "face_rgb": _face_rgb(vals, hs["faces"], cmap, vmin, vmax), "alpha": alpha, "specular": 0.25,
            "range": (vmin, vmax)}


def hirshfeld_surface(cluster, spacing=0.18, margin=3.2, smooth=6):
    """cluster: [(symbols, X)] with the central molecule first. Returns a dict with the mesh and surface properties."""
    from scipy.spatial import cKDTree
    from skimage.measure import marching_cubes
    from .orbplot import taubin
    symA, XA = list(cluster[0][0]), np.asarray(cluster[0][1], float)
    symE = [s for s, _ in cluster[1:] for s in s]
    XE = np.concatenate([np.asarray(x, float) for _, x in cluster[1:]]) if len(cluster) > 1 else np.zeros((0, 3))
    lo, hi = XA.min(0) - margin, XA.max(0) + margin
    n = np.ceil((hi - lo) / spacing).astype(int) + 1
    ax = [lo[k] + spacing * np.arange(n[k]) for k in range(3)]
    G = np.stack(np.meshgrid(*ax, indexing="ij"), -1).reshape(-1, 3)
    near = np.linalg.norm(XE - 0.5 * (lo + hi), axis=1) < np.linalg.norm(hi - lo) / 2 + 7.0
    rA = promolecular(G, symA, XA)
    rE = promolecular(G, [s for s, k in zip(symE, near) if k], XE[near])
    w = (rA / np.maximum(rA + rE, 1e-300)).reshape(n)
    v, f, _, _ = marching_cubes(w, level=0.5, spacing=(spacing,) * 3)
    v = v + lo
    # keep the closed component around the molecule (drop fragments in voids at the box edge)
    v = taubin(v, f, smooth) if smooth else v
    # vertex normals and areas
    a, b, c = v[f[:, 0]], v[f[:, 1]], v[f[:, 2]]
    cr = np.cross(b - a, c - a)
    tri_area = 0.5 * np.linalg.norm(cr, axis=1)
    vn = np.zeros_like(v)
    for k in range(3):
        np.add.at(vn, f[:, k], cr)
    vn /= np.maximum(np.linalg.norm(vn, axis=1, keepdims=True), 1e-12)
    if np.mean(np.einsum("ij,ij->i", vn, v - XA.mean(0))) < 0:
        vn = -vn
    varea = np.zeros(len(v))
    for k in range(3):
        np.add.at(varea, f[:, k], tri_area / 3)
    volume = abs(float(np.einsum("ij,ij->i", a, np.cross(b, c)).sum() / 6.0))
    di, ii = cKDTree(XA).query(v)
    de, ie = cKDTree(XE).query(v) if len(XE) else (np.full(len(v), np.inf), np.zeros(len(v), int))
    rvA = np.array([VDW.get(s, 1.8) for s in symA])
    rvE = np.array([VDW.get(s, 1.8) for s in symE]) if symE else np.ones(1)
    dnorm = (di - rvA[ii]) / rvA[ii] + (de - rvE[ie]) / rvE[ie]
    rho = promolecular(v, symA + symE, np.concatenate([XA, XE]))
    inside = np.array([symA[i] for i in ii])
    outside = np.array([symE[i] for i in ie]) if symE else np.array(["-"] * len(v))
    total = varea.sum()
    pairs = {}
    for s_in, s_out, ar in zip(inside, outside, varea):
        key = "···".join(sorted((s_in, s_out), key=lambda e: (e == "H", e)))
        pairs[key] = pairs.get(key, 0.0) + ar
    contacts = {k: 100 * x / total for k, x in sorted(pairs.items(), key=lambda t: -t[1])}
    molid = np.concatenate([np.full(len(x), k) for k, (_, x) in enumerate(cluster[1:], 1)]) if symE else np.zeros(1, int)
    env_mol = molid[ie]
    k_min = int(np.argmin(dnorm))
    return {"verts": v, "faces": f, "vnormals": vn, "varea": varea, "area_A2": float(total), "volume_A3": volume,
            "di": di, "de": de, "dnorm": dnorm, "rho": rho, "inside": inside, "outside": outside,
            "contacts_percent": contacts, "dnorm_min": float(dnorm[k_min]),
            "closest_contact": (symA[ii[k_min]], int(ii[k_min]) + 1, symE[ie[k_min]] if symE else "-",
                                float(di[k_min] + de[k_min])),
            "n_red_area_A2": float(varea[dnorm < 0].sum()), "symbols": symA, "X": XA,
            "env_mol": env_mol, "symE": symE, "XE": XE, "cluster": cluster}


def fingerprint(hs, pair=None, lo=0.4, hi=2.8, bin_A=0.01):
    """2D histogram of (d_i, d_e) weighted by surface area; pair='C···H' keeps those contacts (both directions)."""
    m = np.ones(len(hs["di"]), bool)
    if pair:
        a, b = pair.split("···")
        m = ((hs["inside"] == a) & (hs["outside"] == b)) | ((hs["inside"] == b) & (hs["outside"] == a))
    edges = np.arange(lo, hi + bin_A, bin_A)
    H, _, _ = np.histogram2d(hs["di"][m], hs["de"][m], bins=[edges, edges], weights=hs["varea"][m])
    return H, edges


def _cmap(name):
    import matplotlib
    return matplotlib.colormaps[name]


def dnorm_cmap(vmin, vmax):
    """Red (contacts shorter than the vdW sum) – white (d_norm = 0) – blue, white at the true position of zero."""
    from matplotlib.colors import LinearSegmentedColormap
    z = (0.0 - vmin) / (vmax - vmin)
    return LinearSegmentedColormap.from_list("dnorm", [(0.0, "#d7191c"), (z, "#ffffff"), (1.0, "#3a66e0")])


def dnorm_range(vals):
    """Colour range: CrystalExplorer-like, upper end clipped at 1.5 (voids and the surface edge give large d_e)."""
    return min(float(vals.min()), -0.1), float(np.clip(np.percentile(vals, 99), 0.5, 1.5))


def _face_rgb(vals, faces, cmap, vmin, vmax):
    fv = np.clip((vals[faces].mean(1) - vmin) / (vmax - vmin), 0, 1)
    return cmap(fv)[:, :3]


def _pair_label(p):
    return p.replace("···", r"$\cdots$")


def hirshfeld_figure(hs, out, color="dnorm", dpi=300, title=""):
    """Surface from both sides (coloured by d_norm or ρ) + full and decomposed fingerprint plots."""
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from matplotlib import cm
    from matplotlib.colors import Normalize
    from .orbplot import render_panel
    sym, X = hs["symbols"], hs["X"]
    if color == "rho":
        vmin, vmax = 0.0, float(np.percentile(hs["rho"], 99.5))
        cmap, vals, clabel = _cmap("RdBu_r"), hs["rho"], "promolecular ρ / a.u."
    else:
        vmin, vmax = dnorm_range(hs["dnorm"])
        cmap, vals, clabel = dnorm_cmap(vmin, vmax), hs["dnorm"], r"$d_{\mathrm{norm}}$"
    mesh = {"verts": hs["verts"], "faces": hs["faces"], "face_rgb": _face_rgb(vals, hs["faces"], cmap, vmin, vmax),
            "vnormals": hs["vnormals"], "alpha": 1.0, "specular": 0.2}
    pairs = [p for p in hs["contacts_percent"] if hs["contacts_percent"][p] >= 1.0][:3]
    fig = plt.figure(figsize=(13, 7.6))
    gs = fig.add_gridspec(2, 4, height_ratios=[1.25, 1], width_ratios=[1, 1, 1, 1], hspace=0.28, wspace=0.32)
    ax1 = fig.add_subplot(gs[0, 0:2])
    ax2 = fig.add_subplot(gs[0, 2:4])
    r = render_panel(ax1, sym, X, [mesh], "", show_h=False, fit=hs["verts"])
    ax1.set_title("front", fontsize=10)
    ax2.set_title("back", fontsize=10)
    render_panel(ax2, sym, X, [mesh], "", R=np.diag([-1.0, 1.0, -1.0]) @ r.R, show_h=False,
                 fit=hs["verts"])
    sm = cm.ScalarMappable(norm=Normalize(vmin, vmax), cmap=cmap)
    cb = fig.colorbar(sm, ax=[ax1, ax2], orientation="horizontal", fraction=0.04, pad=0.02, aspect=50, shrink=0.5)
    cb.set_label(clabel)
    H, e = fingerprint(hs)
    _fp(fig.add_subplot(gs[1, 0]), H, e, "all contacts")
    for k, p in enumerate(pairs, 1):
        Hp, _ = fingerprint(hs, p)
        _fp(fig.add_subplot(gs[1, k]), Hp, e, f"{_pair_label(p)}  {hs['contacts_percent'][p]:.1f} %", ghost=H)
    info = (f"area {hs['area_A2']:.0f} Å$^2$, volume {hs['volume_A3']:.0f} Å$^3$, "
            f"min $d_{{\\mathrm{{norm}}}}$ = {hs['dnorm_min']:.2f}")
    fig.suptitle((title + "\n" if title else "") + info, fontsize=11)
    fig.savefig(out, dpi=dpi, bbox_inches="tight", facecolor="white")
    plt.close(fig)
    return out


def _fp(ax, H, e, title, ghost=None):
    from matplotlib.colors import LinearSegmentedColormap, LogNorm
    from scipy.ndimage import gaussian_filter
    cmap = LinearSegmentedColormap.from_list("fp", ["#2040ff", "#20d0ff", "#30e030", "#ffe020", "#ff3010"])
    ext = [e[0], e[-1], e[0], e[-1]]
    if ghost is not None:
        g = gaussian_filter(ghost.T, 0.8) > 0.02 * ghost.max()
        ax.imshow(g.astype(float), origin="lower", extent=ext, cmap="Greys", vmin=0, vmax=5, aspect="equal",
                  interpolation="bilinear")
    Hs = gaussian_filter(H.T, 0.8)
    Hm = np.ma.masked_less_equal(Hs, 0.02 * Hs.max() if Hs.max() > 0 else 1)
    if Hm.count():
        ax.imshow(Hm, origin="lower", extent=ext, cmap=cmap, norm=LogNorm(vmin=Hm.min(), vmax=Hm.max()),
                  aspect="equal", interpolation="bilinear")
    ax.set_xlabel("$d_i$ / Å")
    ax.set_ylabel("$d_e$ / Å")
    ax.set_title(title, fontsize=10)
    ax.set_xlim(e[0], e[-1])
    ax.set_ylim(e[0], e[-1])
    ax.set_xticks([0.6, 1.0, 1.4, 1.8, 2.2, 2.6])
    ax.set_yticks([0.6, 1.0, 1.4, 1.8, 2.2, 2.6])
    ax.tick_params(labelsize=8)
    ax.grid(color="0.85", lw=0.4)
    ax.set_axisbelow(True)


def write_surface_files(hs, stem):
    """PLY mesh with d_norm colours (opens in many viewers) and a CSV of the vertex properties."""
    from matplotlib import cm
    from matplotlib.colors import TwoSlopeNorm
    v, f, d = hs["verts"], hs["faces"], hs["dnorm"]
    lo_, hi_ = dnorm_range(d)
    rgb = (255 * dnorm_cmap(lo_, hi_)(np.clip((d - lo_) / (hi_ - lo_), 0, 1))[:, :3]).astype(int)
    with open(stem + ".ply", "w") as fh:
        fh.write(f"ply\nformat ascii 1.0\nelement vertex {len(v)}\nproperty float x\nproperty float y\nproperty float z\n"
                 "property uchar red\nproperty uchar green\nproperty uchar blue\n"
                 f"element face {len(f)}\nproperty list uchar int vertex_indices\nend_header\n")
        for (x, y, z), (r, g, b) in zip(v, rgb):
            fh.write(f"{x:.4f} {y:.4f} {z:.4f} {r} {g} {b}\n")
        for a, b, c in f:
            fh.write(f"3 {a} {b} {c}\n")
    with open(stem + "_vertices.csv", "w", encoding="utf-8") as fh:
        fh.write("x,y,z,d_i,d_e,d_norm,rho_au,inside,outside,area_A2\n")
        for k in range(len(v)):
            fh.write(f"{v[k, 0]:.4f},{v[k, 1]:.4f},{v[k, 2]:.4f},{hs['di'][k]:.4f},{hs['de'][k]:.4f},"
                     f"{hs['dnorm'][k]:.4f},{hs['rho'][k]:.5f},{hs['inside'][k]},{hs['outside'][k]},{hs['varea'][k]:.5f}\n")
    return [stem + ".ply", stem + "_vertices.csv"]


# ---------------------------------------------------------------------------------------------- publication style
PAIR_COLORS = ["#3C5DA8", "#4E9F6E", "#C8423B", "#7B5EA7", "#D4A23A", "#3FA3B4", "#9A6B4F", "#D07AA8", "#7F8C8D",
               "#A3B33A", "#5A6E8C", "#C97D3A"]


def sample_surface(hs, n=400000, seed=0):
    """Points spread uniformly over the surface (per unit area): exact d_i, d_e and the element pair at each point.
    Gives dense, smooth fingerprint plots independent of the mesh resolution."""
    from scipy.spatial import cKDTree
    if "_samples" in hs and len(hs["_samples"]["di"]) == n:
        return hs["_samples"]
    v, f = hs["verts"], hs["faces"]
    a, b, c = v[f[:, 0]], v[f[:, 1]], v[f[:, 2]]
    area = 0.5 * np.linalg.norm(np.cross(b - a, c - a), axis=1)
    rng = np.random.default_rng(seed)
    k = rng.choice(len(f), size=n, p=area / area.sum())
    r1, r2 = rng.random(n), rng.random(n)
    sq = np.sqrt(r1)
    P = (1 - sq)[:, None] * a[k] + (sq * (1 - r2))[:, None] * b[k] + (sq * r2)[:, None] * c[k]
    di, ii = cKDTree(hs["X"]).query(P)
    de, ie = cKDTree(hs["XE"]).query(P)
    smp = {"di": di, "de": de, "inside": np.asarray(hs["symbols"])[ii], "outside": np.asarray(hs["symE"])[ie],
           "w": np.full(n, hs["area_A2"] / n)}
    hs["_samples"] = smp
    return smp


def contact_table(hs, min_pct=0.05):
    """[(label, percent)] with reciprocal contacts combined, e.g. 'C···H' = C(in)···H(out) + H(in)···C(out)."""
    return [(k, v) for k, v in hs["contacts_percent"].items() if v >= min_pct]


def draw_bars(ax, hs, min_pct=0.5, colors=None, fontsize=8):
    rows = contact_table(hs, min_pct)
    rest = 100.0 - sum(v for _, v in rows)
    if rest >= 0.05:
        rows = rows + [("others", rest)]
    cols = colors or PAIR_COLORS
    x = np.arange(len(rows))
    vals = [v for _, v in rows]
    ax.bar(x, vals, width=0.68, color=[cols[i % len(cols)] for i in x], edgecolor="black", linewidth=0.6, zorder=3)
    for i, v in enumerate(vals):
        ax.text(i, v + max(vals) * 0.015, f"{v:.2f}%", ha="center", va="bottom", fontsize=fontsize - 1,
                fontweight="bold")
    ax.set_xticks(x)
    ax.set_xticklabels([_pair_label(k) for k, _ in rows], fontsize=fontsize - 0.5, rotation=0 if len(rows) <= 8 else 30,
                       ha="center" if len(rows) <= 8 else "right")
    ax.set_ylabel("Percentage (%)", fontsize=fontsize + 1, fontweight="bold")
    ax.set_xlabel("Intermolecular contacts", fontsize=fontsize + 1, fontweight="bold")
    ax.set_ylim(0, max(vals) * 1.15)
    ax.tick_params(labelsize=fontsize, width=0.8, length=3)
    for sp in ("top", "right"):
        ax.spines[sp].set_visible(False)
    for sp in ("left", "bottom"):
        ax.spines[sp].set_linewidth(0.9)


def draw_fingerprint(ax, hs, pair=None, cmap="viridis", lo=0.6, hi=2.6, bin_A=0.01, title=None, fontsize=8,
                     n=400000, show_all=True):
    """Dense fingerprint plot (area-weighted point density, CrystalExplorer convention: d_i horizontal)."""
    from matplotlib.colors import PowerNorm
    from scipy.ndimage import gaussian_filter
    smp = sample_surface(hs, n)
    edges = np.arange(lo, hi + bin_A / 2, bin_A)
    full, _, _ = np.histogram2d(smp["di"], smp["de"], bins=[edges, edges], weights=smp["w"])
    if pair:
        a, b = pair.split("···")
        m = ((smp["inside"] == a) & (smp["outside"] == b)) | ((smp["inside"] == b) & (smp["outside"] == a))
        H, _, _ = np.histogram2d(smp["di"][m], smp["de"][m], bins=[edges, edges], weights=smp["w"][m])
    else:
        H = full
    ext = [lo, hi, lo, hi]
    if pair and show_all:
        g = gaussian_filter(full.T, 0.6) > 0
        ax.imshow(np.ma.masked_where(~g, g.astype(float)), origin="lower", extent=ext, cmap="Greys", vmin=0, vmax=4.5,
                  aspect="equal", interpolation="nearest", zorder=1)
    Hs = gaussian_filter(H.T, 0.7)
    Hm = np.ma.masked_less_equal(Hs, Hs.max() * 3e-4 if Hs.max() > 0 else 1)
    if Hm.count():
        ax.imshow(Hm, origin="lower", extent=ext, cmap=cmap, norm=PowerNorm(0.45, vmin=0, vmax=Hm.max()),
                  aspect="equal", interpolation="antialiased", zorder=2)
    ticks = np.round(np.arange(lo, hi + 1e-6, 0.2), 1)
    ax.set_xticks(ticks)
    ax.set_yticks(ticks)
    ax.set_xlim(lo, hi)
    ax.set_ylim(lo, hi)
    ax.grid(color="0.82", lw=0.45, zorder=0)
    ax.set_axisbelow(True)
    ax.tick_params(labelsize=fontsize - 1, width=0.7, length=2.5)
    ax.set_xlabel(r"$d_\mathrm{i}$ (Å)", fontsize=fontsize)
    ax.set_ylabel(r"$d_\mathrm{e}$ (Å)", fontsize=fontsize)
    if title:
        ax.set_title(title, fontsize=fontsize + 1)


def draw_scene(ax, hs, color="dnorm", neighbours=True, shell=3.6, carbon="#58B4C3", alpha=0.88, fit=1.0):
    """Hirshfeld surface (d_norm) inside its first shell of neighbouring molecules (sticks), as in VMD figures."""
    from .orbplot import _orient
    from .render import MolRenderer, JMOL
    from .orbplot import _orient as _o
    cl = hs["cluster"]
    mols = [(list(hs["symbols"]), np.asarray(hs["X"]))]
    if neighbours:
        for S, Y in cl[1:]:
            Y = np.asarray(Y)
            if np.linalg.norm(Y[:, None] - hs["X"][None], axis=-1).min() <= shell:
                mols.append((list(S), Y))
    if color == "rho":
        vmin, vmax = 0.0, float(np.percentile(hs["rho"], 99.5))
        cmap, vals = _cmap("RdBu_r"), hs["rho"]
    else:
        vmin, vmax = dnorm_range(hs["dnorm"])
        cmap, vals = dnorm_cmap(vmin, vmax), hs["dnorm"]
    mesh = {"verts": hs["verts"], "faces": hs["faces"], "face_rgb": _face_rgb(vals, hs["faces"], cmap, vmin, vmax),
            "vnormals": hs["vnormals"], "alpha": alpha, "specular": 0.3}
    r = MolRenderer(ax)
    r.background = "白色"
    r.style = "stick"
    r.show_h = False
    r.show_triad = False
    r.perspective = False
    r.set_scene(*mols[0], reset=True)
    _o(r, hs["X"], hs["verts"])
    r.center = hs["verts"].mean(0)
    w_in, h_in = ax.figure.get_size_inches()
    bb = ax.get_position()
    asp = (w_in * bb.width) / max(h_in * bb.height, 1e-6)
    Ps = (hs["verts"] - r.center) @ r.R.T
    ex, ey, ez = np.abs(Ps[:, 0]).max(), np.abs(Ps[:, 1]).max(), Ps[:, 2].max()
    L = fit * 1.55 * max(ey, ex / asp)                   # surface fills ~2/3 of the view
    sym, X = list(mols[0][0]), [mols[0][1]]
    for S, Y in mols[1:]:
        c = (Y.mean(0) - r.center) @ r.R.T
        if c[2] > 0.5 * ez and abs(c[0]) < ex and abs(c[1]) < ey:
            continue                                     # cut away molecules in front of the surface
        P = (Y - r.center) @ r.R.T
        if (np.abs(P[:, 0]) > 1.3 * L * asp).all() or (np.abs(P[:, 1]) > 1.3 * L).all():
            continue
        sym += S
        X.append(Y)
    X = np.concatenate(X)
    colors = [carbon if e == "C" else JMOL.get(e, "#FF1493") for e in sym]
    center, radius = r.center.copy(), r.radius
    r.set_scene(sym, X, colors=colors, reset=False)
    r.center, r.radius = center, radius
    r._radii = lambda: np.full(len(r.symbols), 0.10)     # thinner sticks for the crowded environment
    r._bond_radius = lambda: 0.10
    r.zoom = r.radius / L
    r.meshes = [mesh]
    r.draw()
    for art in getattr(r, "_artists", []):            # PDF / SVG: the 3D scene as an embedded image (small files)
        try:
            art.set_rasterized(True)
        except Exception:  # noqa: BLE001
            pass
    return r, (vmin, vmax, cmap)


def hirshfeld_paper(hs, prefix, name="", cmap="viridis", dpi=600, pairs=4, neighbours=True):
    """Publication panels, each as its own file (PNG at `dpi`; bars and fingerprints also as PDF / SVG vectors):
    <prefix>_surface.png, <prefix>_bars.*, <prefix>_fingerprint.*, <prefix>_fp_<pair>.*, and <prefix>_row.png/.pdf
    with surface | bars | fingerprint side by side (one row of a multi-molecule figure)."""
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from matplotlib import cm
    from matplotlib.colors import Normalize
    rc = {"font.family": "sans-serif", "font.sans-serif": ["Arial", "Helvetica", "DejaVu Sans"], "pdf.fonttype": 42,
          "svg.fonttype": "none"}
    files = []
    with plt.rc_context(rc):
        fig = plt.figure(figsize=(4.2, 4.2))
        ax = fig.add_axes([0, 0.08, 1, 0.92])
        _, (vmin, vmax, cm_) = draw_scene(ax, hs, neighbours=neighbours)
        cax = fig.add_axes([0.25, 0.05, 0.5, 0.025])
        cb = fig.colorbar(cm.ScalarMappable(norm=Normalize(vmin, vmax), cmap=cm_), cax=cax, orientation="horizontal")
        cb.set_label(r"$d_\mathrm{norm}$", fontsize=8)
        cb.ax.tick_params(labelsize=7)
        f = prefix + "_surface.png"
        fig.savefig(f, dpi=dpi, facecolor="white")
        files.append(f)
        plt.close(fig)
        fig, ax = plt.subplots(figsize=(4.2, 3.0))
        draw_bars(ax, hs)
        if name:
            ax.set_title(name, fontsize=11, fontweight="bold")
        fig.tight_layout()
        for ext in ("png", "pdf", "svg"):
            fig.savefig(f"{prefix}_bars.{ext}", dpi=dpi, facecolor="white")
        files.append(prefix + "_bars.png")
        plt.close(fig)
        fig, ax = plt.subplots(figsize=(3.3, 3.3))
        draw_fingerprint(ax, hs, cmap=cmap, title=name or None)
        fig.tight_layout()
        for ext in ("png", "pdf", "svg"):
            fig.savefig(f"{prefix}_fingerprint.{ext}", dpi=dpi, facecolor="white")
        files.append(prefix + "_fingerprint.png")
        plt.close(fig)
        top = [k for k, _ in contact_table(hs)][:pairs]
        if top:
            fig, axs = plt.subplots(1, len(top), figsize=(2.6 * len(top), 2.8))
            for a, k in zip(np.atleast_1d(axs), top):
                draw_fingerprint(a, hs, k, cmap=cmap, title=f"{_pair_label(k)}  {hs['contacts_percent'][k]:.1f}%")
            fig.tight_layout()
            for ext in ("png", "pdf"):
                fig.savefig(f"{prefix}_fp_decomposed.{ext}", dpi=dpi, facecolor="white")
            files.append(prefix + "_fp_decomposed.png")
            plt.close(fig)
        fig = plt.figure(figsize=(11, 3.4))
        paper_row(fig, [0.0, 0.0, 1.0, 1.0], hs, name, cmap, neighbours)
        for ext in ("png", "pdf"):
            fig.savefig(f"{prefix}_row.{ext}", dpi=dpi, facecolor="white")
        files.append(prefix + "_row.png")
        plt.close(fig)
    return files


def paper_row(fig, box, hs, name, cmap="viridis", neighbours=True):
    """surface | bars | fingerprint inside box = [x0, y0, w, h] (figure fraction)."""
    x0, y0, w, h = box
    a1 = fig.add_axes([x0, y0 + 0.04 * h, 0.30 * w, 0.92 * h])
    draw_scene(a1, hs, neighbours=neighbours)
    a2 = fig.add_axes([x0 + 0.37 * w, y0 + 0.33 * h, 0.33 * w, 0.60 * h])
    draw_bars(a2, hs, fontsize=7.5)
    if name:
        fig.text(x0 + 0.535 * w, y0 + 0.035 * h, name, ha="center", va="bottom", fontsize=12, fontweight="bold")
    a3 = fig.add_axes([x0 + 0.76 * w, y0 + 0.13 * h, 0.22 * w, 0.82 * h])
    draw_fingerprint(a3, hs, cmap=cmap, fontsize=7.5)


def hirshfeld_panel(items, out, cmap="viridis", dpi=600, neighbours=True):
    """Multi-molecule figure: one row (surface | bars | fingerprint) per molecule. items: [(name, hs)]."""
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    rc = {"font.family": "sans-serif", "font.sans-serif": ["Arial", "Helvetica", "DejaVu Sans"], "pdf.fonttype": 42}
    n = len(items)
    with plt.rc_context(rc):
        fig = plt.figure(figsize=(11, 3.4 * n))
        for k, (name, hs) in enumerate(items):
            paper_row(fig, [0.0, 1 - (k + 1) / n, 1.0, 1.0 / n], hs, name, cmap, neighbours)
        base = os.path.splitext(out)[0]
        for ext in ("png", "pdf"):
            fig.savefig(f"{base}.{ext}", dpi=dpi, facecolor="white")
        plt.close(fig)
    return [base + ".png", base + ".pdf"]


# ---------------------------------------------------------------------------------------------- background charges
def _gjf(path, chk, route, title, sym, X, q=0, m=1, tail="", nproc=16, mem="16GB"):
    L = [f"%chk={chk}", f"%nprocshared={nproc}", f"%mem={mem}", route, "", title, "", f"{q} {m}"]
    L += [f" {s:<2s} {x:14.8f} {y:14.8f} {z:14.8f}" for s, (x, y, z) in zip(sym, X)]
    with open(path, "w", newline="\r\n") as fh:
        fh.write("\n".join(L) + "\n\n" + tail)


def write_stage1(cif, out, radius=6.0, level="B3LYP/6-31G(d) em=GD3BJ", nproc=16, mem="16GB"):
    """Central molecule from the CIF: H-only optimization (heavy atoms at the X-ray positions) + CHELPG charges."""
    ce, cl = crystal_cluster(cif, radius)
    os.makedirs(out, exist_ok=True)
    stem = os.path.splitext(os.path.basename(cif))[0]
    sym, X0 = cl[0]
    tail = ("noatoms atoms=H\n\n--Link1--\n" f"%chk={stem}_01_optH.chk\n%nprocshared={nproc}\n%mem={mem}\n"
            f"#p {level} geom=allcheck guess=read pop=chelpg nosymm\n\n")
    _gjf(os.path.join(out, f"{stem}_01_optH.gjf"), f"{stem}_01_optH.chk", f"#p {level} opt=readopt nosymm",
         f"{stem}: H positions optimized, heavy atoms fixed at the crystal structure", sym, X0, tail=tail,
         nproc=nproc, mem=mem)
    with open(os.path.join(out, "embed.json"), "w", encoding="utf-8") as fh:
        json.dump({"cif": os.path.abspath(cif), "stem": stem, "radius": radius, "level": level,
                   "nproc": nproc, "mem": mem}, fh, indent=1)
    return {"stem": stem, "n_atoms": len(sym), "n_env": len(cl) - 1, "n_env_atoms": sum(len(s) for s, _ in cl[1:])}


def read_esp_charges(log, n):
    from .interaction import read_charges
    q, kind = read_charges(log)
    if kind not in ("ESP", "Charges"):
        raise ValueError(f"{log}: no CHELPG / ESP charges (only {kind})")
    q = np.asarray(q, float)
    if len(q) != n:
        raise ValueError(f"{log}: {len(q)} charges, the molecule has {n} atoms")
    return q


def write_stage2(out, optH_log=None, charges=None, nstates=10, level="B3LYP/6-31G(d)", radius=None, nproc=None,
                 mem=None):
    """TD in the crystal field (background charges) and in the gas phase, same geometry and level."""
    from .gaussian_io import read_log_geometry
    meta = json.load(open(os.path.join(out, "embed.json"), encoding="utf-8"))
    radius = radius or meta["radius"]
    nproc, mem = nproc or meta["nproc"], mem or meta["mem"]
    ce, cl = crystal_cluster(meta["cif"], radius)
    stem = meta["stem"]
    sym = list(ce.sym)
    ax0, c0 = [np.asarray(t, float) for t in ce.frames[0]]
    note = "X-ray H positions"
    if optH_log:
        at = read_log_geometry(optH_log)
        if [a[0] for a in at] != sym:
            raise ValueError(f"{optH_log}: atom order differs from the crystal molecule")
        Xo = np.array([a[1:] for a in at], float)
        ce.Y = (Xo - c0) @ ax0                       # frames are orthogonal: X = c + Y axᵀ
        from .oniom import build_cluster
        cl = build_cluster(ce, radius)
        note = "H positions from " + os.path.basename(optH_log)
        if charges is None:
            charges = read_esp_charges(optH_log, len(sym))
    if charges is None:
        raise ValueError("CHELPG charges needed: the log of stage 1 or --charges")
    q = np.asarray(charges, float)
    Xc = np.asarray(cl[0][1], float)
    bq = [f"{x:14.8f} {y:14.8f} {z:14.8f} {qq:10.6f}" for _, X in cl[1:] for (x, y, z), qq in zip(X, q)]
    td = f"td(50-50,nstates={nstates})"
    _gjf(os.path.join(out, f"{stem}_02_crystal_td.gjf"), f"{stem}_02_crystal_td.chk",
         f"#p {td} {level} charge nosymm", f"{stem} in the crystal field: {len(cl) - 1} molecules as CHELPG point "
         f"charges ({note})", sym, Xc, tail="\n".join(bq) + "\n\n", nproc=nproc, mem=mem)
    _gjf(os.path.join(out, f"{stem}_03_gas_td.gjf"), f"{stem}_03_gas_td.chk", f"#p {td} {level} nosymm",
         f"{stem} isolated, same geometry ({note})", sym, Xc, nproc=nproc, mem=mem)
    with open(os.path.join(out, f"{stem}_cluster.xyz"), "w") as fh:
        allX = [(s, x) for S, X in cl for s, x in zip(S, X)]
        fh.write(f"{len(allX)}\n{stem}: central molecule first, then the environment\n")
        fh.writelines(f"{s:<2s} {x[0]:12.6f} {x[1]:12.6f} {x[2]:12.6f}\n" for s, x in allX)
    return {"stem": stem, "n_charges": len(bq), "n_env": len(cl) - 1, "sum_q": float(q.sum()), "note": note}


def compare_td(crystal_log, gas_log):
    from .photophys import parse_excitations
    a = parse_excitations(open(crystal_log, encoding="utf-8", errors="ignore").read())
    b = parse_excitations(open(gas_log, encoding="utf-8", errors="ignore").read())
    rows = []
    for mult in ("Singlet", "Triplet"):
        A = [s for s in a if s["mult"] == mult]
        B = [s for s in b if s["mult"] == mult]
        for k, (x, y) in enumerate(zip(A, B), 1):
            rows.append({"state": f"{mult[0]}{k}", "E_crystal": x["E_eV"], "E_gas": y["E_eV"],
                         "shift_meV": 1000 * (x["E_eV"] - y["E_eV"]), "f_crystal": x["f"], "f_gas": y["f"]})
    S1 = next((r for r in rows if r["state"] == "S1"), None)
    T1 = next((r for r in rows if r["state"] == "T1"), None)
    dEST = (S1["E_crystal"] - T1["E_crystal"], S1["E_gas"] - T1["E_gas"]) if S1 and T1 else None
    return rows, dEST


def find_logs(out, stem, tag):
    for ext in (".log", ".out"):
        p = os.path.join(out, f"{stem}_{tag}{ext}")
        if os.path.exists(p):
            return p
    return None
