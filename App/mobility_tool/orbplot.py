"""Publication-quality orbital and excitation figures, and the analyses that go with them.

  smooth_isosurface   MO / density cube → isosurface with vertex normals from the field gradient, on a grid refined
                      by cubic interpolation and lightly Taubin-smoothed (no faceting at publication size)
  iso_for_fraction    isovalue that encloses a given fraction of |ψ|² (the same visual size for every molecule)
  orbital_figure      HOMO/LUMO (any set of orbitals) side by side in one view — molecular plane facing the viewer —
                      with an energy-level panel, gap, HOMO/LUMO overlap and centroid distance
  frontier_metrics    ∫|φ_H||φ_L| dr, centroid distance of |φ|², and the 'S' index of the two densities
  hole_electron       hole and electron densities of an excited state from the configurations of a Gaussian TD output
                      (i→a coefficients; Liu & Lu, Carbon 165, 461 (2020) definitions): Sr, D, H, t, Δσ —
                      LE / short-range CT / CT character, important for MR-TADF
  geometry_change     RMSD and per-atom displacement between states (S0/S1/T1), with a figure
  write_vmd / write_pml  scripts that render the exported cubes in VMD or PyMOL in the same style
"""
import logging
import re

import numpy as np

logging.getLogger("matplotlib.axes._base").setLevel(logging.ERROR)   # "Ignoring fixed x limits …" (equal aspect)

from .gaussian_io import BOHR2ANG

SCHEMES = {"studio": ("#E80719", "#1021E2"), "blue-red": ("#2F6FD6", "#D9483B"), "teal-orange": ("#1C9E8F", "#E07A2E"),
           "purple-gold": ("#7B4FC9", "#E3B23C"), "vmd": ("#1F5FD0", "#D0201F"),
           "hole-electron": ("#2F6FD6", "#2DA44E")}


# ------------------------------------------------------------------------------------------------- surfaces


def refine(cube, factor=2):
    """Cubic-spline refinement of a cube (finer grid for the same cost as a coarse MO evaluation)."""
    from scipy.ndimage import zoom
    if factor <= 1:
        return cube
    data = zoom(cube["data"], factor, order=3)
    axes = np.asarray(cube["axes"], float) * (np.array(cube["data"].shape) - 1)[:, None] / \
        (np.array(data.shape) - 1)[:, None]
    return dict(cube, data=data, axes=axes, shape=data.shape)


def taubin(verts, faces, iters=8, lam=0.5, mu=-0.53):
    """Volume-preserving Laplacian smoothing (Taubin λ|μ)."""
    V = np.asarray(verts, float).copy()
    F = np.asarray(faces, int)
    if not len(F):
        return V
    from scipy.sparse import coo_matrix
    n = len(V)
    i = np.concatenate([F[:, 0], F[:, 1], F[:, 2], F[:, 1], F[:, 2], F[:, 0]])
    j = np.concatenate([F[:, 1], F[:, 2], F[:, 0], F[:, 0], F[:, 1], F[:, 2]])
    A = coo_matrix((np.ones(len(i)), (i, j)), shape=(n, n)).tocsr()
    A.data[:] = 1.0
    deg = np.asarray(A.sum(1)).ravel()
    deg[deg == 0] = 1
    for _ in range(iters):
        for f in (lam, mu):
            V = V + f * ((A @ V) / deg[:, None] - V)
    return V


def smooth_isosurface(cube, value, refine_factor=2, smooth=6):
    """(verts Å, faces, vertex normals) of the isosurface ψ = value."""
    from skimage.measure import marching_cubes
    c = refine(cube, refine_factor)
    data = c["data"]
    if not (data.min() < value < data.max()):
        return np.zeros((0, 3)), np.zeros((0, 3), int), np.zeros((0, 3))
    spacing = tuple(np.linalg.norm(np.asarray(c["axes"], float), axis=1))
    v, f, nrm, _ = marching_cubes(data, level=value, spacing=spacing, gradient_direction="descent"
                                  if value > 0 else "ascent", allow_degenerate=False)
    ax_unit = np.asarray(c["axes"], float) / np.linalg.norm(np.asarray(c["axes"], float), axis=1)[:, None]
    xyz = (np.asarray(c["origin"], float) + v @ ax_unit) * BOHR2ANG
    if smooth:
        xyz = taubin(xyz, f, smooth)
    n_w = nrm @ ax_unit
    n_w /= np.maximum(np.linalg.norm(n_w, axis=1, keepdims=True), 1e-12)
    return xyz, f.astype(int), n_w


def iso_for_fraction(cube, frac=0.80):
    """|ψ| isovalue enclosing `frac` of ∫|ψ|² (normalized on the grid)."""
    a = np.abs(np.asarray(cube["data"], float)).ravel()
    w = a ** 2
    o = np.argsort(a)[::-1]
    cum = np.cumsum(w[o]) / w.sum()
    return float(a[o][min(np.searchsorted(cum, frac), len(o) - 1)])


# ------------------------------------------------------------------------------------------------- analysis


def _grid_points(cube):
    sh = cube["data"].shape
    i, j, k = np.meshgrid(*[np.arange(n) for n in sh], indexing="ij")
    idx = np.stack([i.ravel(), j.ravel(), k.ravel()], 1)
    return (np.asarray(cube["origin"], float) + idx @ np.asarray(cube["axes"], float)) * BOHR2ANG


def _dv(cube):
    return abs(np.linalg.det(np.asarray(cube["axes"], float))) * BOHR2ANG ** 3


def frontier_metrics(cube_a, cube_b):
    """Overlap of |φ_a| and |φ_b| (∫|φ_a||φ_b| dr, φ normalized on the grid), centroid distance of |φ|² (Å)."""
    dv = _dv(cube_a)
    a, b = np.asarray(cube_a["data"], float).ravel(), np.asarray(cube_b["data"], float).ravel()
    a = a / np.sqrt((a ** 2).sum() * dv)
    b = b / np.sqrt((b ** 2).sum() * dv)
    P = _grid_points(cube_a)
    ca = (a ** 2 * dv) @ P
    cb = (b ** 2 * dv) @ P
    return {"overlap_abs": float((np.abs(a) * np.abs(b)).sum() * dv), "centroid_distance_A": float(np.linalg.norm(ca - cb)),
            "centroid_a": ca, "centroid_b": cb}


def parse_td_configs(log, state):
    """Configurations (i, a, coefficient, spin) of excited state `state` in the last TD block of a Gaussian output
    (1-based orbital numbers; 'B' suffix = beta). Returns (configs, energy eV, multiplicity text)."""
    txt = open(log, encoding="utf-8", errors="ignore").read()
    blocks = [m.start() for m in re.finditer(r"Excitation energies and oscillator strengths:", txt)]
    if not blocks:
        raise ValueError(f"{log}: no TD excitation block")
    body = txt[blocks[-1]:]
    m = re.search(rf"Excited State\s+{state}:\s+(\S+)\s+([-\d.]+) eV", body)
    if not m:
        raise ValueError(f"{log}: excited state {state} not found")
    configs = []
    for ln in body[m.end():].splitlines()[1:]:
        q = re.match(r"\s*(\d+)([AB]?)\s*(->|<-)\s*(\d+)([AB]?)\s+(-?[\d.]+)", ln)
        if not q:
            if ln.strip().startswith("Excited State") or "SavETr" in ln or not ln.strip():
                break
            continue
        if q.group(3) == "<-":                                  # de-excitation (TDDFT Y vector): skip for the densities
            continue
        configs.append((int(q.group(1)), int(q.group(4)), float(q.group(6)), q.group(2) or "A"))
    return configs, float(m.group(2)), m.group(1)


def hole_electron(wfn, log, state=1, spacing_A=0.25):
    """Hole and electron densities of an excited state (configurations from the TD output, cross terms included).
    Returns indices and the two cubes."""
    configs, e, mult = parse_td_configs(log, state)
    if not configs:
        raise ValueError("no i→a configurations printed for this state")
    occ = sorted({c[0] for c in configs})
    vir = sorted({c[1] for c in configs})
    g = wfn.grid(spacing_A)
    pts = wfn.grid_points(g)
    idx = [o - 1 for o in occ + vir]
    phi = wfn.mo_values(pts, idx)
    po = {o: phi[k] for k, o in enumerate(occ)}
    pv = {a: phi[len(occ) + k] for k, a in enumerate(vir)}
    W = {}
    for i, a, c, sp in configs:
        W[(i, a)] = W.get((i, a), 0.0) + c
    hole = np.zeros(len(pts))
    elec = np.zeros(len(pts))
    for (i, a), c in W.items():                                   # local + cross terms
        for (j, b), d in W.items():
            if a == b:
                hole += c * d * po[i] * po[j]
            if i == j:
                elec += c * d * pv[a] * pv[b]
    dv = abs(np.linalg.det(g["axes"])) * BOHR2ANG ** 3
    norm = sum(c * c for c in W.values())
    hole /= norm
    elec /= norm
    hole = np.clip(hole, 0, None)
    elec = np.clip(elec, 0, None)
    hole /= hole.sum() * dv
    elec /= elec.sum() * dv
    P = pts * BOHR2ANG
    ch, ce = (hole * dv) @ P, (elec * dv) @ P
    sh = np.sqrt(np.clip((hole * dv) @ (P - ch) ** 2, 0, None))
    se = np.sqrt(np.clip((elec * dv) @ (P - ce) ** 2, 0, None))
    D = float(np.linalg.norm(ce - ch))
    u = (ce - ch) / D if D > 1e-8 else np.array([1.0, 0, 0])
    H = float(0.5 * (np.linalg.norm(sh * u) + np.linalg.norm(se * u)))
    res = {"state": state, "E_eV": e, "multiplicity": mult, "n_configs": len(W), "weight_printed": norm,
           "Sr": float(np.sqrt(hole * elec).sum() * dv), "Sm": float(np.minimum(hole, elec).sum() * dv),
           "D_A": D, "H_A": H, "t_A": D - H, "sigma_hole_A": float(np.linalg.norm(sh)),
           "sigma_elec_A": float(np.linalg.norm(se)), "delta_sigma_A": float(np.linalg.norm(se) - np.linalg.norm(sh)),
           "centroid_hole": ch, "centroid_elec": ce}
    cube_h = dict(g, data=hole.reshape(g["shape"]), Z=wfn.Z, coords=wfn.coords, title=f"hole S{state}")
    cube_e = dict(g, data=elec.reshape(g["shape"]), Z=wfn.Z, coords=wfn.coords, title=f"electron S{state}")
    return res, cube_h, cube_e


def classify(r):
    """Character of the excitation from the hole–electron indices (rules of thumb)."""
    if r["t_A"] > 0:
        return "partial / full CT (hole and electron centroids separated: t > 0)"
    if r["Sr"] > 0.6 and r["D_A"] < 1.5:
        return "LE or short-range CT (hole and electron on the same framework, typical of MR-TADF)"
    return "mixed LE / CT"


# ------------------------------------------------------------------------------------------------ geometry


def kabsch(P, Q, w=None):
    """Rotation and translation that bring P onto Q (least squares)."""
    w = np.ones(len(P)) if w is None else np.asarray(w, float)
    cp = (w[:, None] * P).sum(0) / w.sum()
    cq = (w[:, None] * Q).sum(0) / w.sum()
    H = ((P - cp) * w[:, None]).T @ (Q - cq)
    U, _, Vt = np.linalg.svd(H)
    d = np.sign(np.linalg.det(Vt.T @ U.T))
    R = Vt.T @ np.diag([1, 1, d]) @ U.T
    return R, cq - cp @ R.T


def geometry_change(sym, X_ref, X, heavy_only_fit=True):
    """RMSD (all atoms / heavy atoms, after the fit) and per-atom displacement of X relative to X_ref."""
    sym = list(sym)
    hv = np.array([s != "H" for s in sym])
    w = hv.astype(float) if heavy_only_fit else np.ones(len(sym))
    R, t = kabsch(np.asarray(X, float), np.asarray(X_ref, float), w)
    Y = np.asarray(X, float) @ R.T + t
    d = np.linalg.norm(Y - X_ref, axis=1)
    from .mdsetup import crystal_bonds
    bonds = crystal_bonds(sym, X_ref)
    bl = []
    for i, j in bonds:
        b0, b1 = np.linalg.norm(X_ref[i] - X_ref[j]), np.linalg.norm(Y[i] - Y[j])
        bl.append((i, j, sym[i], sym[j], float(b0), float(b1), float(b1 - b0)))
    bl.sort(key=lambda x: -abs(x[6]))
    return {"rmsd_all": float(np.sqrt((d ** 2).mean())), "rmsd_heavy": float(np.sqrt((d[hv] ** 2).mean())),
            "max_disp": float(d.max()), "max_atom": int(d.argmax()), "disp": d, "aligned": Y, "bonds": bl}


# --------------------------------------------------------------------------------------------------- figures


def _orient(R_obj, X, focus=None):
    """View with the molecular plane facing the viewer, long axis horizontal, small tilt for depth. focus: points
    (e.g. isosurface vertices) that define the plane of the chromophore instead of all atoms."""
    P = np.asarray(focus if focus is not None and len(focus) > 10 else X, float)
    Y = P - P.mean(0)
    _, v = np.linalg.eigh(Y.T @ Y)
    long_, short, normal = v[:, 2], v[:, 1], v[:, 0]
    R = np.array([long_, short, normal])
    if np.linalg.det(R) < 0:
        R[2] *= -1
    tilt = np.radians(10)
    Rx = np.array([[1, 0, 0], [0, np.cos(tilt), -np.sin(tilt)], [0, np.sin(tilt), np.cos(tilt)]])
    R_obj.R = Rx @ R
    R_obj.zoom, R_obj.pan = 1.0, np.zeros(2)


def render_panel(ax, sym, X, meshes, title="", style="stick", background="白色", R=None, show_h=True, zoom=1.0, fit=None):
    from .render import MolRenderer
    r = MolRenderer(ax)
    r.background = background
    r.style = style
    r.show_h = show_h
    r.show_triad = False
    r.perspective = False
    r.set_scene(sym, X, reset=True)
    if R is None:
        focus = np.concatenate([m["verts"] for m in meshes if len(m["verts"])]) if meshes else None
        _orient(r, X, focus)
    else:
        r.R = R
    r.zoom = zoom
    if fit is not None and len(fit):                 # 视野正好容纳这些点 (如 Hirshfeld 表面)
        Pv = (np.asarray(fit, float) - r.center) @ r.R.T
        w_in, h_in = ax.figure.get_size_inches()
        bb = ax.get_position()
        asp = (w_in * bb.width) / max(h_in * bb.height, 1e-6)
        L = 1.04 * max(np.abs(Pv[:, 1]).max(), np.abs(Pv[:, 0]).max() / asp)
        r.zoom = r.radius / L
    r.meshes = meshes
    r.draw()
    if title:
        ax.text(0.5, 0.02, title, transform=ax.transAxes, ha="center", va="bottom", fontsize=10)
    return r


def orbital_figure(wfn, out, orbitals=("HOMO", "LUMO"), iso=None, iso_frac=0.80, spacing_A=0.20, scheme="blue-red",
                   alpha=0.82, style="stick", levels=True, cube_prefix=None, dpi=300, spin="alpha"):
    """Panels of the requested orbitals in one common view, optional energy-level panel. Returns info dict."""
    from matplotlib.figure import Figure
    from .wavefunction import _symbol, write_cube
    sym = [_symbol(z) for z in wfn.Z]
    X = wfn.coords * BOHR2ANG
    nocc = wfn.nalpha if spin == "alpha" else wfn.nbeta
    orbs = wfn.orbitals(spin)

    def index(lab):
        lab = lab.upper().replace(" ", "")
        if lab.isdigit():
            return int(lab) - 1
        m = re.match(r"(HOMO|LUMO)([+-]\d+)?$", lab)
        if not m:
            raise ValueError(f"orbital {lab!r}: use HOMO, LUMO, HOMO-1, LUMO+2 or a number")
        k = int(m.group(2) or 0)
        return (nocc - 1 + k) if m.group(1) == "HOMO" else (nocc + k)
    idx = [index(o) for o in orbitals]
    cpos, cneg = SCHEMES.get(scheme, SCHEMES["blue-red"])
    cubes, panels, isos = [], [], []
    for k in idx:
        cube = wfn.mo_cube(k, spin, spacing_A=spacing_A)
        v = iso if iso else iso_for_fraction(cube, iso_frac)
        vp, fp, np_ = smooth_isosurface(cube, abs(v))
        vn, fn, nn = smooth_isosurface(cube, -abs(v))
        cubes.append(cube)
        isos.append(abs(v))
        panels.append([dict(verts=vp, faces=fp, vnormals=np_, color=cpos, alpha=alpha),
                       dict(verts=vn, faces=fn, vnormals=nn, color=cneg, alpha=alpha)])
        if cube_prefix:
            write_cube(f"{cube_prefix}_{orbs[k]['label']}.cub", cube)
    ext = X.max(0) - X.min(0)
    aspect = float(np.clip(ext.max() / max(np.sort(ext)[1], 1e-3), 1.0, 2.2))
    n = len(idx)
    wpan = 3.4 * aspect ** 0.5
    fig = Figure(figsize=(wpan * n + (2.0 if levels else 0), 3.4))
    gs = fig.add_gridspec(1, n + (1 if levels else 0), width_ratios=[wpan] * n + ([2.0] if levels else []),
                          wspace=0.02)
    Rref = None
    for p, k in enumerate(idx):
        ax = fig.add_subplot(gs[0, p])
        lab = orbs[k]
        r = render_panel(ax, sym, X, panels[p], f"{lab['label']}  {lab['energy_eV']:.2f} eV", style, R=Rref)
        Rref = r.R
    info = {"orbitals": [orbs[k]["label"] for k in idx], "energies_eV": [orbs[k]["energy_eV"] for k in idx],
            "isovalues": isos}
    if "HOMO" in [orbs[k]["label"] for k in idx] and "LUMO" in [orbs[k]["label"] for k in idx]:
        h = [orbs[k]["label"] for k in idx].index("HOMO")
        lo = [orbs[k]["label"] for k in idx].index("LUMO")
        info.update(frontier_metrics(cubes[h], cubes[lo]))
        info["gap_eV"] = orbs[idx[lo]]["energy_eV"] - orbs[idx[h]]["energy_eV"]
    if levels:
        ax = fig.add_subplot(gs[0, n])
        lo_i, hi_i = max(0, nocc - 3), min(len(orbs), nocc + 3)
        sel_o = orbs[lo_i:hi_i]
        span = max(o["energy_eV"] for o in sel_o) - min(o["energy_eV"] for o in sel_o)
        last_y = None
        for o in sel_o:
            occd = o["occ"] > 0
            sel = (o["index"] - 1) in idx
            ax.hlines(o["energy_eV"], 0.25, 0.75, color=("#2F6FD6" if occd else "#D9483B"),
                      lw=2.4 if sel else 1.2, alpha=1 if sel else 0.6)
            y = o["energy_eV"]
            if last_y is not None and y - last_y < 0.045 * span:          # keep labels of near-degenerate levels apart
                y = last_y + 0.045 * span
            ax.text(0.8, y, o["label"], va="center", fontsize=7)
            last_y = y
        if "gap_eV" in info:
            eh, el = orbs[nocc - 1]["energy_eV"], orbs[nocc]["energy_eV"]
            ax.annotate("", xy=(0.5, el), xytext=(0.5, eh), arrowprops=dict(arrowstyle="<->", lw=0.9))
            ax.text(0.53, (eh + el) / 2, f"{info['gap_eV']:.2f} eV", fontsize=8, va="center")
        ax.set_xlim(0, 1.25)
        ax.set_xticks([])
        ax.set_ylabel("orbital energy / eV", fontsize=8)
        ax.tick_params(labelsize=7)
        for s in ("top", "right", "bottom"):
            ax.spines[s].set_visible(False)
    fig.savefig(out, dpi=dpi, bbox_inches="tight", facecolor="white")
    info["R"] = Rref
    return info


def hole_electron_figure(wfn, res, cube_h, cube_e, out, iso=None, iso_frac=0.75, dpi=300):
    from matplotlib.figure import Figure
    from .wavefunction import _symbol
    sym = [_symbol(z) for z in wfn.Z]
    X = wfn.coords * BOHR2ANG
    ch, ce = SCHEMES["hole-electron"]
    meshes = []
    for cube, col in ((cube_h, ch), (cube_e, ce)):
        sq = dict(cube, data=np.sqrt(cube["data"]))                 # iso on √ρ: same visual scale as orbitals
        v = iso if iso else iso_for_fraction(sq, iso_frac)
        vv, ff, nn = smooth_isosurface(sq, v)
        meshes.append(dict(verts=vv, faces=ff, vnormals=nn, color=col, alpha=0.75))
    fig = Figure(figsize=(5.2, 3.6))
    ax = fig.add_axes([0, 0, 1, 1])
    render_panel(ax, sym, X, meshes, f"S{res['state']}: hole (blue) / electron (green)   Sr = {res['Sr']:.2f}, "
                 f"D = {res['D_A']:.2f} Å, t = {res['t_A']:.2f} Å")
    fig.savefig(out, dpi=dpi, bbox_inches="tight", facecolor="white")
    return out


def geometry_figure(sym, X_ref, gc, out, label="S1 vs S0", dpi=300):
    from matplotlib import colormaps
    from matplotlib.figure import Figure
    d = gc["disp"]
    cmap = colormaps["viridis"]
    cols = [cmap(min(x / max(d.max(), 1e-6), 1.0)) for x in d]
    fig = Figure(figsize=(9, 3.4))
    gs = fig.add_gridspec(1, 2, width_ratios=[1.1, 1.0])
    ax = fig.add_subplot(gs[0, 0])
    from .render import MolRenderer
    r = MolRenderer(ax)
    r.background = "白色"
    r.style = "ballstick"
    r.show_triad = False
    r.perspective = False
    r.set_scene(sym, X_ref, colors=[c[:3] for c in cols], reset=True)
    _orient(r, X_ref)
    r.draw()
    from matplotlib.cm import ScalarMappable
    from matplotlib.colors import Normalize
    cb = fig.colorbar(ScalarMappable(Normalize(0, d.max()), cmap), ax=ax, fraction=0.04, pad=0.0)
    cb.set_label("Å", fontsize=8)
    cb.ax.tick_params(labelsize=7)
    ax.text(0.5, 0.02, f"{label}: RMSD {gc['rmsd_all']:.3f} Å (heavy {gc['rmsd_heavy']:.3f} Å)",
            transform=ax.transAxes, ha="center", fontsize=9)
    ax2 = fig.add_subplot(gs[0, 1])
    ax2.bar(np.arange(1, len(d) + 1), d, color=cols, width=0.9)
    for k in np.argsort(d)[::-1][:5]:
        ax2.text(k + 1, d[k], f"{sym[k]}{k + 1}", ha="center", va="bottom", fontsize=7)
    ax2.set_xlabel("atom")
    ax2.set_ylabel("displacement / Å")
    ax2.tick_params(labelsize=7)
    fig.tight_layout()
    fig.savefig(out, dpi=dpi, facecolor="white")
    return out


# ---------------------------------------------------------------------------------------------- VMD / PyMOL


def write_vmd(path, cubes, iso, colors=("blue", "red")):
    """VMD script: CPK/licorice molecule and ± isosurfaces of each cube (glass material, white background)."""
    L = ["# Mobilis: render the exported cubes in VMD (source this file in the VMD console)",
         "color Display Background white", "display projection Orthographic", "display depthcue off",
         "axes location Off", "material change opacity Glass1 0.72", "light 2 on", "light 3 on"]
    for k, c in enumerate(cubes):
        L += [f"mol new {{{c}}} type cube", f"mol delrep 0 top",
              "mol representation Licorice 0.12 30 30", "mol color Element", "mol material AOChalky", "mol addrep top",
              f"mol representation Isosurface {iso:.4f} 0 0 0 1 1", f"mol color ColorID {23 if colors[0] == 'blue' else 0}",
              "mol material Glass1", "mol addrep top",
              f"mol representation Isosurface {-iso:.4f} 0 0 0 1 1", f"mol color ColorID {1 if colors[1] == 'red' else 3}",
              "mol material Glass1", "mol addrep top"]
        if k:
            L.append("mol off top")
    L.append("display resize 1200 900")
    open(path, "w", encoding="utf-8").write("\n".join(L) + "\n")
    return path


def write_pml(path, cubes, iso):
    L = ["# Mobilis: render the exported cubes in PyMOL (File → Run Script)", "bg_color white",
         "set ray_opaque_background, 1", "set transparency, 0.25", "set surface_quality, 2", "set antialias, 2",
         "set stick_radius, 0.12", "set sphere_scale, 0.18"]
    for c in cubes:
        name = re.sub(r"\W", "_", c.rsplit("/", 1)[-1].rsplit("\\", 1)[-1].rsplit(".", 1)[0])
        L += [f"load {c}, {name}", f"isosurface {name}_p, {name}, {iso:.4f}", f"isosurface {name}_n, {name}, {-iso:.4f}",
              f"color skyblue, {name}_p", f"color salmon, {name}_n", f"show sticks, {name}"]
    L += ["orient", "ray 2400, 1800"]
    open(path, "w", encoding="utf-8").write("\n".join(L) + "\n")
    return path
