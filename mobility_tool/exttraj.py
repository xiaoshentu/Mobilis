# -*- coding: utf-8 -*-
"""Trajectories from external MD programs (GROMACS, OpenMM, LAMMPS, AMBER, ...) as the thermal sampling of CEDS.

The coupling surfaces are functions of the six rigid-body coordinates of a dimer. A flexible-molecule trajectory is
mapped onto them through the conjugated core of every molecule:

1. Molecules are split by residue (or by bonds when the file has no residues). Each molecule is assigned to a
   site (cell, k) of the crystal supercell, and the atoms of its core to the atoms of the reference monomer, once,
   on the first frame. The core is the largest fused ring system (as `frame core` of CEDS), or atoms given by the
   user. Side chains (alkyl chains, phenyl substituents) do not enter the fit but their effect on the packing does,
   through the positions of the cores.
2. In every frame the reference core is fitted to the core atoms of each molecule (Kabsch). The fit gives the
   molecular frame (axes and origin) that the surfaces need; the fit RMSD measures how much the core itself is
   deformed. Large deformations are reported, because a rigid-body surface does not describe them.
3. Constant-pressure runs: the origins are taken in fractional coordinates of each frame's box and placed in the
   average box. The fluctuation of the box itself (a homogeneous strain of typically 0.1–0.3%) is thereby left out
   of the pair coordinates; its relative size is reported.

The result is an object with the interface of rigidmd.RigidCrystalMD that rigidmd.md_couplings, frametlt and the
lattice-stability check use unchanged.

Readers: .gro (multi-frame), .pdb (MODEL / CRYST1) and LAMMPS text dumps natively; .xtc / .trr / .dcd / .nc and other
binary formats through MDAnalysis or mdtraj when installed. Frames are processed one at a time, so the trajectory
is never held in memory."""
import math
import re
from pathlib import Path

import numpy as np

from .morphology import NM, _cryst1, _gro_box, guess_element, kabsch_batch, split_residues

CORE_RMSD_WARN = 0.25          # Å: mean core RMSD above which the rigid-body surfaces start to be questionable


# ----------------------------------------------------------------------------------------------
# readers (generators of frames {X (Å), box (rows, Å), time_ps}; the first frame also carries the topology)
# ----------------------------------------------------------------------------------------------
def _iter_gro(path):
    with open(path, errors="ignore") as fh:
        while True:
            title = fh.readline()
            if not title:
                return
            if not title.strip():
                continue
            n = int(fh.readline().split()[0])
            body = [fh.readline() for _ in range(n)]
            boxl = fh.readline()
            p1 = body[0].index(".", 20)
            w = body[0].index(".", p1 + 1) - p1
            X = np.array([[float(ln[20 + w * c:20 + w * (c + 1)]) for c in range(3)] for ln in body]) * NM
            m = re.search(r"t=\s*([-+0-9.eE]+)", title)
            yield {"X": X, "box": _gro_box(boxl.split()), "time_ps": float(m.group(1)) if m else None,
                   "names": [ln[10:15].strip() for ln in body], "resid": np.array([int(ln[0:5]) for ln in body]),
                   "resname": [ln[5:10].strip() for ln in body]}


def _iter_pdb(path):
    cur, box = None, None
    with open(path, errors="ignore") as fh:
        for ln in fh:
            if ln.startswith("CRYST1"):
                box = _cryst1(ln)
            elif ln.startswith(("ATOM", "HETATM")):
                if cur is None:
                    cur = {"names": [], "resid": [], "resname": [], "X": [], "elements": []}
                cur["names"].append(ln[12:16].strip())
                cur["resname"].append(ln[17:21].strip())
                cur["resid"].append(int(ln[22:26]))
                cur["X"].append([float(ln[30:38]), float(ln[38:46]), float(ln[46:54])])
                e = ln[76:78].strip()
                cur["elements"].append(e.capitalize() if e else None)
            elif ln.startswith(("ENDMDL", "END")) and cur:
                if box is None:
                    raise ValueError("PDB 中没有 CRYST1 (周期盒子)")
                yield dict(cur, X=np.array(cur["X"]), resid=np.array(cur["resid"]), box=box, time_ps=None)
                cur = None
    if cur:
        if box is None:
            raise ValueError("PDB 中没有 CRYST1 (周期盒子)")
        yield dict(cur, X=np.array(cur["X"]), resid=np.array(cur["resid"]), box=box, time_ps=None)


def _lammps_box(lines):
    """ITEM: BOX BOUNDS [xy xz yz] … → box rows (Å)."""
    v = [[float(x) for x in ln.split()] for ln in lines]
    if len(v[0]) == 3:                                 # triclinic: xlo_bound xhi_bound xy …
        (xlb, xhb, xy), (ylb, yhb, xz), (zlo, zhi, yz) = v
        xlo = xlb - min(0.0, xy, xz, xy + xz)
        xhi = xhb - max(0.0, xy, xz, xy + xz)
        ylo, yhi = ylb - min(0.0, yz), yhb - max(0.0, yz)
    else:
        (xlo, xhi), (ylo, yhi), (zlo, zhi) = v
        xy = xz = yz = 0.0
    return np.array([[xhi - xlo, 0.0, 0.0], [xy, yhi - ylo, 0.0], [xz, yz, zhi - zlo]]), np.array([xlo, ylo, zlo])


def _iter_lammps(path, timestep_fs=None):
    """LAMMPS text dump with columns id, mol (optional), type or element, x y z (or xs ys zs / xu yu zu)."""
    with open(path, errors="ignore") as fh:
        while True:
            ln = fh.readline()
            if not ln:
                return
            if not ln.startswith("ITEM: TIMESTEP"):
                continue
            step = int(fh.readline().split()[0])
            fh.readline()
            n = int(fh.readline().split()[0])
            fh.readline()
            box, lo = _lammps_box([fh.readline() for _ in range(3)])
            cols = fh.readline().split()[2:]
            rows = [fh.readline().split() for _ in range(n)]
            ci = {c: k for k, c in enumerate(cols)}
            ids = np.array([int(r[ci["id"]]) for r in rows])
            order = np.argsort(ids)
            if {"x", "y", "z"} <= ci.keys():
                X = np.array([[float(r[ci[c]]) for c in "xyz"] for r in rows]) - lo
            elif {"xu", "yu", "zu"} <= ci.keys():
                X = np.array([[float(r[ci[c]]) for c in ("xu", "yu", "zu")] for r in rows]) - lo
            elif {"xs", "ys", "zs"} <= ci.keys():
                X = np.array([[float(r[ci[c]]) for c in ("xs", "ys", "zs")] for r in rows]) @ box
            else:
                raise ValueError("LAMMPS dump 需要 x y z、xu yu zu 或 xs ys zs 列")
            fr = {"X": X[order], "box": box, "time_ps": step * timestep_fs / 1000 if timestep_fs else None}
            if "element" in ci:
                fr["elements"] = [rows[k][ci["element"]] for k in order]
            if "type" in ci:
                fr["names"] = [rows[k][ci["type"]] for k in order]
            if "mol" in ci:
                fr["resid"] = np.array([int(rows[k][ci["mol"]]) for k in order])
                fr["resname"] = ["MOL"] * n
            yield fr


def _iter_external(top, traj):
    try:
        import MDAnalysis as mda
        from MDAnalysis.lib.mdamath import triclinic_vectors
        u = mda.Universe(str(top), str(traj))
        for ts in u.trajectory:
            yield {"X": u.atoms.positions.astype(float).copy(), "box": np.asarray(triclinic_vectors(ts.dimensions)),
                   "time_ps": float(ts.time)}
        return
    except ImportError:
        pass
    try:
        import mdtraj
        for chunk in mdtraj.iterload(str(traj), top=str(top), chunk=100):
            for k in range(chunk.n_frames):
                yield {"X": chunk.xyz[k] * NM, "box": chunk.unitcell_vectors[k] * NM,
                       "time_ps": float(chunk.time[k])}
    except ImportError:
        raise ValueError(f"读取 {Path(traj).suffix} 需要 MDAnalysis 或 mdtraj (pip install MDAnalysis)；也可以先转成 .gro "
                         "(gmx trjconv -f traj.xtc -s topol.tpr -o frames.gro) 或 LAMMPS 文本 dump") from None


def iter_frames(top, traj=None, timestep_fs=None):
    """(topology frame, frame generator). The topology frame has names / resid / resname / elements where the
    format provides them; the generator yields every frame of the trajectory (or of `top` when traj is None)."""
    suf = Path(top).suffix.lower()
    if suf == ".gro":
        tgen = _iter_gro(top)
    elif suf == ".pdb":
        tgen = _iter_pdb(top)
    elif suf in (".lammpstrj", ".dump", ".lammps") or "dump" in Path(top).name.lower():
        tgen = _iter_lammps(top, timestep_fs)
    else:
        raise ValueError(f"拓扑文件 {Path(top).name} 应为 .gro、.pdb 或 LAMMPS dump (.lammpstrj)")
    topo = next(tgen)
    if traj is None:
        def gen():
            yield topo
            yield from tgen
        return topo, gen()
    tsuf = Path(traj).suffix.lower()
    if tsuf == ".gro":
        return topo, _iter_gro(traj)
    if tsuf == ".pdb":
        return topo, _iter_pdb(traj)
    if tsuf in (".lammpstrj", ".dump") or "dump" in Path(traj).name.lower():
        return topo, _iter_lammps(traj, timestep_fs)
    return topo, _iter_external(top, traj)


def topology_elements(topo, mapping=None):
    if topo.get("elements") and all(topo["elements"]):
        return [mapping.get(e, e) if mapping else e for e in topo["elements"]]
    names = topo.get("names")
    if not names:
        raise ValueError("轨迹中没有原子名或元素：请用 --type-map 给出 (LAMMPS 原子类型 → 元素，如 1:C,2:H)")
    return [guess_element(n, mapping) for n in names]


# ----------------------------------------------------------------------------------------------
# molecules, core and assignment to the crystal
# ----------------------------------------------------------------------------------------------
def _unwrap_mol(X, box):
    inv = np.linalg.inv(box)
    d = X - X[0]
    f = d @ inv
    f -= np.round(f)
    return X[0] + f @ box


def split_molecules(topo, elements, box):
    """Atom index arrays of the molecules: by residue when there is more than one, otherwise by bonds."""
    if topo.get("resid") is not None and len(set(np.asarray(topo["resid"]).tolist())) > 1:
        return [idx for _, idx in split_residues({"resid": topo["resid"], "resname": topo.get("resname") or
                                                  ["MOL"] * len(topo["resid"])})]
    from .gaussian_io import COVALENT_RADII
    X = np.asarray(topo["X"], float)
    r = np.array([COVALENT_RADII.get(e, 0.8) for e in elements])
    inv = np.linalg.inv(box)
    n = len(X)
    parent = list(range(n))

    def find(i):
        while parent[i] != i:
            parent[i] = parent[parent[i]]
            i = parent[i]
        return i
    for i in range(n):
        d = X[i + 1:] - X[i]
        f = d @ inv
        f -= np.round(f)
        dist = np.linalg.norm(f @ box, axis=1)
        for j in np.nonzero(dist < 1.15 * (r[i] + r[i + 1:]))[0]:
            a, b = find(i), find(i + 1 + int(j))
            if a != b:
                parent[a] = b
    groups = {}
    for i in range(n):
        groups.setdefault(find(i), []).append(i)
    return [np.array(g) for g in sorted(groups.values(), key=min)]


def box_basis(box, lat, supercell=None, tol=0.03):
    """MD boxes in the reduced GROMACS triclinic form (md-setup, editconf) span the same lattice as the supercell
    diag(sc)·lat but with b' = b + k a, c' = c + l a + m b. Returns (M⁻¹, sc) with M⁻¹·box = the supercell basis
    (rotation-free test on the Gram matrices); identity when the box already is the supercell."""
    import itertools
    box, lat = np.asarray(box, float), np.asarray(lat, float)
    G = box @ box.T
    n = abs(np.linalg.det(box) / np.linalg.det(lat))
    if supercell:
        cands = [tuple(int(x) for x in supercell)]
    else:
        lens = np.linalg.norm(box, axis=1) / np.linalg.norm(lat, axis=1)
        cands = [tuple(int(round(x)) for x in lens)]
        m = int(round(n))
        cands += [(a, b, m // (a * b)) for a in range(1, m + 1) for b in range(1, m + 1)
                  if m % (a * b) == 0 and (a, b, m // (a * b)) not in cands]
    scale = np.trace(G)
    best = None
    for sc in cands:
        if min(sc) < 1:
            continue
        S = np.diag(sc) @ lat
        GS = S @ S.T
        for k, l, mm in itertools.product(range(-3, 4), repeat=3):
            M = np.array([[1, 0, 0], [k, 1, 0], [l, mm, 1]], float)
            err = np.abs(M @ GS @ M.T - G).max() / scale
            if best is None or err < best[0]:
                best = (err, M, sc)
            if err < 1e-9:
                break
        if best[0] < 1e-6:
            break
    if best is None or best[0] > tol:
        return np.eye(3), None
    return np.linalg.inv(best[1]), best[2]


def default_core(symbols, Y):
    """Monomer atom indices of the conjugated core: the largest fused ring system (surrogate.ring_core)."""
    from .surrogate import ring_core
    return list(ring_core(list(symbols), np.asarray(Y, float)))


class ExternalCrystalMD:
    """A flexible-molecule MD trajectory of the crystal, mapped onto rigid molecular frames of the CEDS sites.
    Same interface as rigidmd.RigidCrystalMD for md_couplings / frametlt / stability_check."""

    def __init__(self, ceds, top, traj=None, elements=None, core=None, resname=None, supercell=None, stride=1,
                 skip_ps=0.0, skip_frames=0, dt_frame_fs=None, timestep_fs=None, max_frames=None, progress=None):
        from scipy.optimize import linear_sum_assignment
        self.ceds = ceds
        self.sym = list(ceds.sym)
        Ym = np.asarray(ceds.Y, float)
        self.core = list(core) if core is not None else default_core(self.sym, Ym)
        self.core = [i for i in self.core if self.sym[i] != "H"]
        if len(self.core) < 3:
            raise ValueError("共轭核少于 3 个重原子：请用 --core-atoms 指定")
        self.Yc = Ym[self.core]
        self.lat = np.asarray(ceds.crys["lattice"], float)
        self.nk = len(ceds.frames)
        topo, frames = iter_frames(top, traj, timestep_fs)
        el = topology_elements(topo, elements)
        box0 = np.asarray(topo["box"], float)
        self.Minv, sc_basis = box_basis(box0, self.lat, supercell)
        box0 = self.Minv @ box0
        if supercell is None and sc_basis is not None:
            supercell = sc_basis
        mols = split_molecules(topo, el, box0)
        if resname:
            mols = [m for m in mols if topo.get("resname") and topo["resname"][m[0]] == resname]
        heavy_core = sorted({self.sym[i] for i in self.core})
        mols = [m for m in mols if all(sum(el[a] == e for a in m) >= sum(self.sym[i] == e for i in self.core)
                                       for e in heavy_core)]
        if not mols:
            raise ValueError("轨迹中没有与参考单体的共轭核组成相同的分子 (检查 --type-map / --resname)")
        # --- supercell and the rotation from the MD frame into the crystal frame
        lens = np.linalg.norm(box0, axis=1) / np.linalg.norm(self.lat, axis=1)
        sc = tuple(int(x) for x in supercell) if supercell else tuple(int(round(x)) for x in lens)
        if min(sc) < 1:
            raise ValueError(f"盒子 {np.linalg.norm(box0, axis=1).round(2)} Å 与晶胞不对应")
        target = np.diag(sc) @ self.lat
        H = box0.T @ target
        U, S, Vt = np.linalg.svd(H)
        d = np.sign(np.linalg.det(U @ Vt))
        self.Rmc = U @ np.diag([1, 1, d]) @ Vt                   # x_crystal = x_md @ Rmc
        strain = np.abs(box0 @ self.Rmc - target).max() / np.linalg.norm(target, axis=1).min()
        if strain > 0.06:
            raise ValueError(f"MD 盒子与 {'×'.join(map(str, sc))} 超胞的晶格矢量不一致 (偏差 {100 * strain:.0f}%)：盒子的 "
                             "a、b、c 必须与 CIF 的晶胞轴同序 (由 CIF 超胞建立的起始结构即满足)，或用 "
                             "--traj-supercell 指定")
        self.sc = sc
        na, nb, nc = sc
        self.cells = [(a, b, c) for a in range(na) for b in range(nb) for c in range(nc)]
        self._cell_index = {cl: i for i, cl in enumerate(self.cells)}
        self.N = len(self.cells) * self.nk
        if len(mols) != self.N:
            raise ValueError(f"轨迹中有 {len(mols)} 个分子，{'×'.join(map(str, sc))} 超胞应有 {self.N} 个")
        # --- sites: ideal core atom positions of every (cell, k)
        D = np.diag([1.0, 1.0, -1.0])
        self.mirror_k = [bool(np.linalg.det(np.asarray(ax, float)) < 0) for ax, _ in ceds.frames]
        site_core = [self.Yc @ np.asarray(ax, float).T + np.asarray(o, float) for ax, o in ceds.frames]
        site_cen = np.array([s.mean(0) for s in site_core])          # core centroids (matched with `cen` below)
        inv_lat = np.linalg.inv(self.lat)
        X0 = np.asarray(topo["X"], float) @ self.Rmc
        B0 = box0 @ self.Rmc
        from .surrogate import ring_core
        heavy = [np.array([a for a in m if el[a] != "H"]) for m in mols]
        def axes(x):                                    # principal axes of a ring system (rows, sign-free)
            w, v = np.linalg.eigh(np.cov((x - x.mean(0)).T))
            return v.T[np.argsort(w)]
        site_ax = [axes(s) for s in site_core]
        cen, ax, self.md_core = [], [], []
        for h in heavy:                                 # ring system of each MD molecule: not moved by side chains
            xh = _unwrap_mol(X0[h], B0)
            rc = ring_core([el[a] for a in h], xh) if core is None else list(range(len(h)))
            self.md_core.append(h[rc])
            cen.append(xh[rc].mean(0))
            ax.append(axes(xh[rc]))
        cen = np.array(cen)
        # orientation mismatch (Å-equivalent) between molecule i and site j: the centroids alone can confuse two
        # sites related by a pseudo-centring, e.g. the herringbone pair of pentacene
        mis = np.array([[3.0 * float(np.sum(1.0 - np.abs(np.sum(a * b, axis=1)))) for b in site_ax] for a in ax])
        # the MD origin may be shifted: try the shifts that put molecule 0 on each site, keep the best one
        best = None
        for k in range(self.nk):
            t = site_cen[k] - cen[0]
            f = (cen + t) @ inv_lat
            err, asg = 0.0, []
            for i, fi in enumerate(f):
                dk = [(np.linalg.norm(((fi - site_cen[j] @ inv_lat) - np.round(fi - site_cen[j] @ inv_lat)) @ self.lat)
                       + mis[i, j], j) for j in range(self.nk)]
                e, j = min(dk)
                err += e
                asg.append((j, tuple(int(x) % s for x, s in zip(np.round(fi - site_cen[j] @ inv_lat), sc))))
            if best is None or err < best[0]:
                best = (err, t, asg)
        _, self.t0, asg = best
        idx = [self._cell_index[cl] * self.nk + k for k, cl in asg]
        if len(set(idx)) != self.N:
            raise ValueError("分子与晶格位置的对应不唯一：第一帧离晶体结构太远，或盒子与晶胞的原点、取向不一致")
        self.order = np.argsort(idx)                             # MD molecule of site n = self.order[n]
        self.mol_atoms, self.map_rmsd = [None] * self.N, np.zeros(self.N)
        self.site_k = np.array([k for _ in self.cells for k in range(self.nk)])
        Xs = X0 + self.t0
        for n in range(self.N):
            m = mols[self.order[n]]
            k = self.site_k[n]
            cell = np.array(self.cells[n // self.nk], float)
            ideal = site_core[k] + cell @ self.lat
            xm = _unwrap_mol(Xs[m], B0)
            mc = np.isin(m, self.md_core[self.order[n]])
            # bring the molecule next to its site (periodic image), then shift its ring system onto the site
            sh = ((ideal.mean(0) - xm[mc].mean(0)) @ np.linalg.inv(B0))
            xm = xm + np.round(sh) @ B0
            xm = xm + (ideal.mean(0) - xm[mc].mean(0)) if core is None else xm
            # iterative closest point: match atoms of the same element, fit the ideal core rigidly onto the matched
            # atoms, match again (side chains move the centroid, so a pure distance match can be off by a bond)
            target_pos = ideal.copy()
            pick = np.empty(len(self.core), int)
            for _it in range(8):
                old = pick.copy()
                for e in heavy_core:
                    ci = [c for c, i in enumerate(self.core) if self.sym[i] == e]
                    ai = [a for a in range(len(m)) if el[m[a]] == e and (core is not None or mc[a])]
                    C = np.linalg.norm(target_pos[ci][:, None] - xm[ai][None], axis=-1)
                    r_, c_ = linear_sum_assignment(C)
                    pick[np.array(ci)[r_]] = np.array(ai)[c_]
                Rk, tk, _ = kabsch_batch(xm[pick][None], ideal)
                target_pos = ideal @ Rk[0].T + tk[0]
                if _it and np.array_equal(pick, old):
                    break
            self.mol_atoms[n] = m[pick]
            self.map_rmsd[n] = float(np.sqrt(((xm[pick] - ideal) ** 2).sum(-1).mean()))
            self.map_fit_rmsd = getattr(self, "map_fit_rmsd", np.zeros(self.N))
            self.map_fit_rmsd[n] = float(np.sqrt(((xm[pick] - target_pos) ** 2).sum(-1).mean()))
        self.mol_atoms = np.array(self.mol_atoms)                # (N, n_core) atom indices in the MD file
        self.all_heavy = np.concatenate([[a for a in mols[self.order[n]] if el[a] != "H"] for n in range(self.N)])
        # --- read the frames
        Ydir = np.where(np.array(self.mirror_k)[self.site_k][:, None, None], (self.Yc @ D)[None], self.Yc[None])
        Yref = Ydir                                               # (N, n_core, 3) reference per site
        f_ref = np.array([(np.asarray(ceds.frames[self.site_k[n]][1], float) + np.array(self.cells[n // self.nk]) @ self.lat)
                          for n in range(self.N)]) @ np.linalg.inv(np.diag(sc) @ self.lat)
        Qs, fs, boxes, rms, times = [], [], [], [], []
        s1 = s2 = None
        cnt = 0
        k_frame = -1
        for fr in frames:
            k_frame += 1
            if k_frame < skip_frames or (skip_ps and fr.get("time_ps") is not None and fr["time_ps"] < skip_ps):
                continue
            if (k_frame - skip_frames) % max(1, stride):
                continue
            if max_frames and len(Qs) >= max_frames:
                break
            X = np.asarray(fr["X"], float) @ self.Rmc + self.t0
            B = (self.Minv @ np.asarray(fr["box"], float)) @ self.Rmc
            inv = np.linalg.inv(B)
            P = X[self.mol_atoms]                                      # (N, n_core, 3)
            d = P - P[:, :1]
            fd = d @ inv
            fd -= np.round(fd)
            P = P[:, :1] + fd @ B
            R = np.empty((self.N, 3, 3))
            t = np.empty((self.N, 3))
            rm = np.empty(self.N)
            for mirror in (False, True):
                sel = np.nonzero(np.array(self.mirror_k)[self.site_k] == mirror)[0]
                if len(sel):
                    Rm, tm, rr = kabsch_batch(P[sel], Yref[sel[0]])
                    R[sel] = Rm @ D if mirror else Rm
                    t[sel], rm[sel] = tm, rr
            f = t @ inv
            f -= np.round(f - f_ref)
            Qs.append(R.astype(np.float32))
            fs.append(f)
            boxes.append(B)
            rms.append(rm.astype(np.float32))
            times.append(fr.get("time_ps"))
            # atomic U_eq of all heavy atoms (fractional, unwrapped against the first frame)
            fa = X[self.all_heavy] @ inv
            if s1 is None:
                fa0 = fa.copy()
                s1 = np.zeros_like(fa)
                s2 = np.zeros_like(fa)
            fa -= np.round(fa - fa0)
            xa = fa @ boxes[0]
            xa -= xa.mean(0) - (fa0 @ boxes[0]).mean(0)
            s1 += xa
            s2 += xa * xa
            cnt += 1
            if progress and cnt % 200 == 0:
                progress(f"external trajectory: {cnt} frames read")
        if cnt < 2:
            raise ValueError("轨迹中可用的帧少于 2 帧 (检查 --skip-frames / --skip-ps / --traj-stride)")
        boxes = np.array(boxes)
        self.box_frames = boxes
        self.box = boxes.mean(0)
        self.lat_md = np.linalg.inv(np.diag(sc)) @ self.box
        c = np.array(fs) @ self.box
        self.frames = {"c": c, "Q": np.array(Qs, float), "core_rmsd": np.array(rms, float),
                       "E": np.full(cnt, np.nan), "T_tr": np.full(cnt, np.nan), "T_rot": np.full(cnt, np.nan)}
        tt = [x for x in times if x is not None]
        if dt_frame_fs:
            dtf = float(dt_frame_fs)
        elif len(tt) == cnt and cnt > 1 and tt[-1] > tt[0]:
            dtf = 1000 * (tt[-1] - tt[0]) / (cnt - 1)
        else:
            dtf = float("nan")
        self.frames["dt_frame_fs"] = dtf if math.isfinite(dtf) else 20.0
        self.dt_known = math.isfinite(dtf)
        self.n_frames = cnt
        self.ueq_atomic = float(((s2 / cnt - (s1 / cnt) ** 2).sum(-1) / 3).mean())
        lens_t = np.linalg.norm(boxes, axis=2)
        self.box_rel_std = float((lens_t.std(0) / lens_t.mean(0)).max())
        self.cell_change = (np.linalg.norm(self.box, axis=1) / np.linalg.norm(np.diag(sc) @ self.lat, axis=1) - 1)
        self.n_mol_md = len(mols)
        self.ff_note = "外部 MD 轨迹 (柔性分子)"

    # ---- interface of RigidCrystalMD
    def index(self, cell, k):
        na, nb, nc = self.sc
        return self._cell_index[(cell[0] % na, cell[1] % nb, cell[2] % nc)] * self.nk + k

    def mol_frames(self, c, Q):
        return Q, c

    def u_eq(self, frames, heavy_only=True):
        """U_eq of the fitted cores (heavy atoms placed with the fitted frames), drift removed; comparable with the
        U_eq of the rigid-body MD. ueq_atomic gives the U_eq of all heavy atoms of the flexible molecules."""
        c = frames["c"] - frames["c"].mean(1, keepdims=True)
        X = np.einsum("tnij,aj->tnai", frames["Q"], self.Yc) + c[:, :, None, :]
        u = ((X - X.mean(0)) ** 2).sum(-1).mean(0) / 3.0
        return float(u.mean())

    def summary(self):
        r = self.frames["core_rmsd"]
        return {"n_frames": self.n_frames, "dt_frame_fs": self.frames["dt_frame_fs"], "dt_known": self.dt_known,
                "supercell": self.sc, "n_molecules": self.N, "n_core_atoms": len(self.core),
                "mapping_rmsd_max_A": float(self.map_rmsd.max()), "mapping_fit_rmsd_max_A": float(self.map_fit_rmsd.max()), "core_rmsd_mean_A": float(r.mean()),
                "core_rmsd_p95_A": float(np.percentile(r, 95)), "box_rel_std": self.box_rel_std,
                "cell_change": [float(x) for x in self.cell_change], "U_eq_core": self.u_eq(self.frames),
                "U_eq_atomic": self.ueq_atomic}


def summary_text(md):
    s = md.summary()
    lines = [f"外部轨迹：{s['n_frames']} 帧，帧间隔 {s['dt_frame_fs']:.1f} fs"
             + ("" if s["dt_known"] else " (文件中没有时间，按默认值；相关时间用 --dt-frame 指定)")
             + f"；超胞 {'×'.join(map(str, s['supercell']))} = {s['n_molecules']} 个分子，共轭核 {s['n_core_atoms']} 个重原子",
             f"  第一帧与晶体结构的核原子偏差最大 {s['mapping_rmsd_max_A']:.2f} Å；共轭核形变 (拟合 RMSD) 平均 "
             f"{s['core_rmsd_mean_A']:.3f} Å，95% 分位 {s['core_rmsd_p95_A']:.3f} Å",
             f"  平均晶胞相对 CIF：a {100 * s['cell_change'][0]:+.2f}%，b {100 * s['cell_change'][1]:+.2f}%，"
             f"c {100 * s['cell_change'][2]:+.2f}%；盒长涨落 {100 * s['box_rel_std']:.2f}% (不计入二聚体坐标)",
             f"  U_eq：共轭核 {s['U_eq_core']:.4f} Å²，全部重原子 {s['U_eq_atomic']:.4f} Å²"]
    if s["core_rmsd_mean_A"] > CORE_RMSD_WARN:
        lines.append(f"  [警告] 共轭核形变较大 (平均 {s['core_rmsd_mean_A']:.2f} Å)：刚体耦合曲面不包含核的形变，σ_V 可能偏低；"
                     "分子内振动的贡献需另行估计")
    if s["mapping_fit_rmsd_max_A"] > 0.5:
        lines.append(f"  [警告] 第一帧中有分子的共轭核与参考单体叠合后仍差 {s['mapping_fit_rmsd_max_A']:.2f} Å：原子对应可能有误，"
                     "请检查 --core-atoms，或用接近晶体结构的帧开始")
    return "\n".join(lines)
