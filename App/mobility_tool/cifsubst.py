# -*- coding: utf-8 -*-
"""Isostructural substitution in a crystal (v2.6, command cif-substitute).

Predicting the transport of a molecule that has not been made needs a crystal structure. Here the new molecule is
assumed to pack like a measured parent of the same series: a side group of the parent (everything beyond an acyclic
bond A–B) is cut off and replaced by a new group, symmetric copies are replaced at the same time, and the structure
is relaxed with a van der Waals force field:

  * group geometry from internal coordinates (alkyl Cn, sec/branched alkyl, phenyl, cyclohexyl, phenylalkyl,
    cyclohexylalkyl, tBu …) or an xyz fragment whose dummy atom X marks the parent atom; hydrogens are added at
    ideal positions;
  * conformer search: rotation about the new bond and every rotatable bond of the group, seeds scored in the
    periodic crystal; the best seeds are relaxed;
  * relaxation: group torsions, rigid-body motion of the molecule (not for molecules on a symmetry element) and the
    cell parameters allowed by the space group (symmetry operations stay isometries);
  * energy: pairwise Lennard-Jones (UFF parameters, cutoff 10 Å) between molecules and between group atoms ≥ 4 bonds
    apart inside the molecule, plus an alkane torsion term; no electrostatics;
  * baseline correction: the parent is relaxed with the same model, and the cell error of the model on the parent
    is removed from the new cell (L_new · L_parent,model⁻¹ · L_parent,exp), which cancels most of the force-field bias.

The result is a structure under the isostructural assumption; checks (volume and axis changes, shortest contacts,
growth of the group) say when the assumption is doubtful.
"""
from __future__ import annotations

import math
import re
from pathlib import Path

import numpy as np
from scipy.optimize import minimize
from scipy.spatial import cKDTree

from .crystal import cell_matrix, find_molecules, read_cif
from .i18n import tr_cli as _t
from .substitution import COV, mapping_ops

# messages (English source; Chinese in _cli_i18n_v2.py)
N_SITE = "molecule on a symmetry element: {n} equivalent side group(s) replaced by symmetry"
N_FROZEN = "rigid-body motion frozen (molecule on a symmetry element)"
N_ZP = "{n} molecule(s) not equivalent to the reference (Z' > 1) are kept unchanged"
T_SEED = "  seed {i}/{n}: {e0:12.2f} → {e1:10.2f} kcal/mol (group torsions)"
T_CAND = "  candidate {i}: {e0:10.2f} → {e1:10.2f} kcal/mol (cell + rigid body, {k} steps)"
T_XH = "X–H bonds set to neutron lengths for {n} hydrogen(s) (C–H 1.083 Å)"
T_PARENT = ("parent with the force field: E_latt {e0:.2f} → {e1:.2f} kcal/mol, cell volume {dv:+.1f} % "
            "(removed from the new cells)")
T_NOTE = "  [note] {s}"
T_GROUP = "{g}: {n} side group(s) → {g}, {t} torsion(s) per group, {a} atoms per molecule ({f})"
T_RES = ("  → {cif}: ΔV {dv:+.1f} % (additive estimate {dx:+.1f} %), density {rho:.3f} g/cm³, E_latt {e:.1f} kcal/mol, "
         "shortest contact {c}, confidence {q}")
T_CHECK = "    [check] {m}"
C_DV = "volume per molecule differs by {v:+.0f} % from the additive estimate"
C_AXIS = "a cell length changes by {v:.0f} % (packing probably different)"
C_CONTACT = "short contact {c} (ratio {q:.2f})"
C_INTRA = ("crowded inside the molecule: {c} (ratio {q:.2f}); the parent skeleton is kept rigid, a full optimization "
           "of the molecule is advised")
C_GROW = "new group has {v:.1f}× the heavy atoms of the removed group"
C_ZP = "{n} molecule(s) of the cell (Z' > 1) keep the old group: run again with --ref on them"
C_GAP = "second conformer within {v:.2f} kcal/mol: compare both structures"
def conf_label(c):
    from . import i18n
    from ._cli_i18n_v2 import CONF_ZH
    return CONF_ZH.get(c, c) if i18n.CLI_LANG == "zh" else c

RC = 10.0                                   # LJ cutoff / Å
TORS_ALKANE = (1.740, -0.157, 0.279)        # V1, V2, V3 / kcal mol⁻¹ (C–C–C–C)
K_BEND = 0.02                               # kcal mol⁻¹ deg⁻² for tilting the new bond away from the old direction
BEND_MAX = 15.0                             # degrees
NB = 2                                      # bend variables per side group
MASS = {"H": 1.008, "B": 10.81, "C": 12.011, "N": 14.007, "O": 15.999, "F": 18.998, "Si": 28.085, "P": 30.974,
        "S": 32.06, "Cl": 35.45, "Se": 78.971, "Br": 79.904, "I": 126.904, "Ge": 72.63, "Te": 127.6}
# thresholds of the isostructural checks
WARN_DV = 15.0          # % volume per molecule beyond the volume of the added atoms
WARN_AXIS = 8.0         # % change of one cell length after the baseline correction
WARN_CONTACT = 0.72     # shortest intermolecular distance / sum of vdW radii
WARN_GROW = 2.0         # heavy atoms of the new group / heavy atoms of the removed group
VDW = {"H": 1.20, "C": 1.70, "N": 1.55, "O": 1.52, "F": 1.47, "S": 1.80, "Cl": 1.75, "Br": 1.85, "I": 1.98,
       "B": 1.92, "Si": 2.10, "P": 1.80, "Se": 1.90}
# atomic volumes for the expected volume growth (Å³, increments for molecular crystals)
VOL_INC = {"H": 5.08, "C": 13.87, "N": 11.8, "O": 11.39, "F": 11.17, "Cl": 26.44, "Br": 31.5, "I": 44.6,
           "S": 25.2, "Si": 27.0, "Se": 30.0, "P": 24.0, "B": 17.0}


def _uff():
    from .interaction import UFF
    return UFF


def _unit(v):
    n = np.linalg.norm(v)
    return v / n if n > 1e-12 else v


# ----------------------------------------------------------------------------------------------
# Group library: internal coordinates
# ----------------------------------------------------------------------------------------------
class Group:
    """Heavy atoms from internal coordinates. Reference indices: -3, -2 = parent atoms behind A, -1 = A, 0… = group.
    Each atom: (element, hyb, i_bond, i_angle, i_dih, theta, (var | None, offset)). The bond length is the sum of
    covalent radii (aromatic C–C 1.39 Å). Variables are torsions in degrees; var 0 = rotation about A–group."""

    def __init__(self, name):
        self.name = name
        self.atoms = []
        self.bonds = []
        self.nvar = 0
        self.var_default = []
        self.var_kind = []          # 'attach', 'alkane', 'aryl'
        self.rigid_xyz = None       # for xyz fragments

    def new_var(self, default, kind):
        self.nvar += 1
        self.var_default.append(float(default))
        self.var_kind.append(kind)
        return self.nvar - 1

    def add(self, el, hyb, ib, ia, idh, theta, dih, ring=False):
        self.atoms.append(dict(el=el, hyb=hyb, ib=ib, ia=ia, id=idh, theta=theta, dih=dih, ring=ring))
        k = len(self.atoms) - 1
        if ib >= 0:
            self.bonds.append((ib, k))
        return k

    def heavy(self):
        return len(self.rigid_xyz[0]) if self.rigid_xyz is not None else len(self.atoms)


def _chain(g, start_refs, n, first_var=None, first_off=0.0):
    """n sp3 carbons; start_refs = (i_bond, i_angle, i_dih) for the first; returns index of the last carbon."""
    ib, ia, idh = start_refs
    last = None
    for k in range(n):
        if k == 0 and first_var is not None:
            dih = (first_var, first_off)
        else:
            dih = (g.new_var(180.0, "alkane" if (ia >= 0 or k > 0) else "attach"), 0.0)
        c = g.add("C", "sp3", ib, ia, idh, 112.0, dih)
        ib, ia, idh = c, ib, ia
        last = c
    return last


ALIASES = {"Me": "C1", "Et": "C2", "nPr": "C3", "nBu": "C4", "iPr": "sec:1,1", "4-Hep": "sec:3,3", "3-Pen": "sec:2,2",
           "2EH": "br:2,4", "2BO": "br:4,6", "2HD": "br:6,8", "2OD": "br:8,10", "Bn": "PhC1", "Chx": "Cy6"}


def group_names():
    """names accepted by --group (patterns shown with n)."""
    return ["Cn (n-alkyl, C1…C30)", "sec:a,b (CH(CaH2a+1)(CbH2b+1); 4-Hep = sec:3,3)",
            "br:a,b (CH2–CH(Ca)(Cb); 2EH, 2BO, 2HD, 2OD)", "tBu", "Ph", "PhCn (phenyl-(CH2)n)", "Cy6 (cyclohexyl)",
            "ChxCn (cyclohexyl-(CH2)n)", "file.xyz (dummy atom X = parent atom)"] + \
        [f"{k} = {v}" for k, v in ALIASES.items()]


def build_group(spec):
    s = ALIASES.get(spec.strip(), spec.strip())
    if s.lower().endswith(".xyz") or s.lower().startswith("xyz:"):
        return _xyz_group(s[4:] if s.lower().startswith("xyz:") else s)
    g = Group(spec.strip())
    v0 = g.new_var(180.0, "attach")
    m = re.fullmatch(r"C(\d+)", s)
    if m:
        n = int(m.group(1))
        if not 1 <= n <= 30:
            raise ValueError(f"alkyl length {n} outside 1…30")
        prev = (g.add("C", "sp3", -1, -2, -3, 112.0, (None, 0.0)), -1, -2)
        for k in range(1, n):
            v = v0 if k == 1 else g.new_var(180.0, "alkane")
            c = g.add("C", "sp3", prev[0], prev[1], prev[2], 112.0, (v, 0.0))
            prev = (c, prev[0], prev[1])
        return g
    m = re.fullmatch(r"sec:(\d+),(\d+)", s)
    if m:
        a, b = int(m.group(1)), int(m.group(2))
        c1 = g.add("C", "sp3", -1, -2, -3, 112.0, (None, 0.0))
        _chain(g, (c1, -1, -2), a, first_var=v0, first_off=0.0)
        _chain(g, (c1, -1, -2), b, first_var=v0, first_off=120.0)
        return g
    m = re.fullmatch(r"br:(\d+),(\d+)", s)
    if m:
        a, b = int(m.group(1)), int(m.group(2))
        c1 = g.add("C", "sp3", -1, -2, -3, 112.0, (None, 0.0))
        c2 = g.add("C", "sp3", c1, -1, -2, 112.0, (v0, 0.0))
        vb = g.new_var(180.0, "alkane")
        _chain(g, (c2, c1, -1), a, first_var=vb, first_off=0.0)
        _chain(g, (c2, c1, -1), b, first_var=vb, first_off=120.0)
        return g
    if s == "tBu":
        c1 = g.add("C", "sp3", -1, -2, -3, 109.5, (None, 0.0))
        for off in (0.0, 120.0, 240.0):
            g.add("C", "sp3", c1, -1, -2, 109.5, (v0, off))
        return g
    if s == "Ph":
        c1 = g.add("C", "ar", -1, -2, -3, 120.0, (None, 0.0))
        g.var_kind[v0] = "aryl"
        g.var_default[v0] = 90.0
        _ring_from_attach(g, c1, v0, "ar")
        return g
    if s == "Cy6":
        c1 = g.add("C", "sp3", -1, -2, -3, 111.0, (None, 0.0))
        _ring_from_attach(g, c1, v0, "sp3")
        return g
    m = re.fullmatch(r"(Ph|Chx)C(\d+)", s)
    if m:
        ring, n = m.group(1), int(m.group(2))
        if not 1 <= n <= 12:
            raise ValueError(f"linker length {n} outside 1…12")
        c1 = g.add("C", "sp3", -1, -2, -3, 112.0, (None, 0.0))
        prev, prev2, prev3 = c1, -1, -2
        first = True
        for k in range(n - 1):
            v = v0 if first else g.new_var(180.0, "alkane")
            c = g.add("C", "sp3", prev, prev2, prev3, 112.0, (v, 0.0))
            prev, prev2, prev3 = c, prev, prev2
            first = False
        v = v0 if first else g.new_var(180.0, "alkane")
        hyb = "ar" if ring == "Ph" else "sp3"
        r1 = g.add("C", hyb, prev, prev2, prev3, 112.0, (v, 0.0))
        _ring_from_attach(g, r1, None, hyb, refs=(prev, prev2))
        return g
    raise ValueError(f"unknown group '{spec}'; known: " + "; ".join(group_names()))


def _ring_from_attach(g, c1, var, hyb, refs=(-1, -2)):
    """six-ring with c1 bonded to refs[0]; ring orientation about the bond: var (or a new aryl variable)."""
    ib, ia = refs
    if var is None:
        var = g.new_var(90.0 if hyb == "ar" else 180.0, "aryl")
    if hyb == "ar":
        th, d = 120.0, (180.0, 0.0, 0.0, 0.0)
    else:
        th, d = 111.0, (180.0, 55.0, -55.0, 55.0)
    c2 = g.add("C", hyb, c1, ib, ia, th, (var, 0.0), ring=True)
    c3 = g.add("C", hyb, c2, c1, ib, th, (None, d[0]), ring=True)
    c4 = g.add("C", hyb, c3, c2, c1, th, (None, d[1]), ring=True)
    c5 = g.add("C", hyb, c4, c3, c2, th, (None, d[2]), ring=True)
    c6 = g.add("C", hyb, c5, c4, c3, th, (None, d[3]), ring=True)
    g.bonds.append((c6, c1))
    g.atoms[c1]["ring"] = True


def _xyz_group(path):
    lines = Path(path).read_text().split("\n")
    try:
        n = int(lines[0].split()[0])
        rows = [ln.split() for ln in lines[2:2 + n]]
    except (ValueError, IndexError):
        rows = [ln.split() for ln in lines if len(ln.split()) >= 4]
    el = [r[0] for r in rows]
    X = np.array([[float(v) for v in r[1:4]] for r in rows])
    if el.count("X") != 1:
        raise ValueError(f"{path}: the fragment needs exactly one dummy atom X at the position of the parent atom")
    ix = el.index("X")
    keep = [k for k in range(len(el)) if k != ix]
    d = np.linalg.norm(X[keep] - X[ix], axis=1)
    att = keep[int(np.argmin(d))]
    g = Group(Path(path).stem)
    g.new_var(0.0, "attach")
    order = [att] + [k for k in keep if k != att]
    g.rigid_xyz = ([el[k] for k in order], X[order] - X[ix], X[att] - X[ix])
    return g


def _place(a, b, c, r, theta, phi):
    """atom d with |cd| = r, angle b–c–d = theta, dihedral a–b–c–d = phi (degrees)."""
    bc = _unit(c - b)
    n = np.cross(b - a, bc)
    if np.linalg.norm(n) < 1e-8:
        n = np.cross(bc, [0.0, 0.0, 1.0]) if abs(bc[2]) < 0.9 else np.cross(bc, [0.0, 1.0, 0.0])
    n = _unit(n)
    m = np.cross(n, bc)
    th, ph = math.radians(theta), math.radians(phi)
    d2 = np.array([-r * math.cos(th), r * math.sin(th) * math.cos(ph), r * math.sin(th) * math.sin(ph)])
    return c + d2[0] * bc + d2[1] * m + d2[2] * n


def _bond_len(e1, h1, e2, h2):
    if e1 == "C" and e2 == "C" and h1 == "ar" and h2 == "ar":
        return 1.39
    c1 = 0.73 if (e1 == "C" and h1 == "ar") else COV.get(e1, 0.76)
    c2 = 0.73 if (e2 == "C" and h2 == "ar") else COV.get(e2, 0.76)
    return c1 + c2


def _add_h(el, hyb, X, nbrs):
    """ideal hydrogens for carbon atoms; returns list of (owner, position)."""
    out = []
    for i, (e, h) in enumerate(zip(el, hyb)):
        if e != "C":
            continue
        want = 3 if h == "ar" else 4
        nb = nbrs[i]
        k = want - len(nb)
        if k <= 0:
            continue
        u = [_unit(p - X[i]) for p in nb]
        L = 1.08 if h == "ar" else 1.09
        if k == 1:
            out.append((i, X[i] + L * _unit(-sum(u))))
        elif k == 2:
            b = _unit(-(u[0] + u[1]))
            n = _unit(np.cross(u[0], u[1]))
            a = math.radians(54.75)
            out += [(i, X[i] + L * (math.cos(a) * b + s * math.sin(a) * n)) for s in (1, -1)]
        elif k == 3:
            ax = -u[0]
            ref = nbrs.get(("ref", i))
            perp = np.cross(ax, ref - X[i]) if ref is not None else np.cross(ax, [0.0, 0.0, 1.0])
            if np.linalg.norm(perp) < 1e-6:
                perp = np.cross(ax, [0.0, 1.0, 0.0])
            p1 = _unit(perp)
            p2 = np.cross(ax, p1)
            a = math.radians(180 - 109.47)
            for t in (90.0, 210.0, 330.0):
                tt = math.radians(t)
                d = math.cos(a) * ax + math.sin(a) * (math.cos(tt) * p1 + math.sin(tt) * p2)
                out.append((i, X[i] + L * _unit(d)))
    return out


def realize(g, A, P1, P2, Bdir, el_A, vars_deg):
    """Cartesian heavy atoms + hydrogens of group g at parent atom A (P1, P2 parent atoms behind A; Bdir = unit
    vector of the removed bond). Returns (elements, X, local bonds incl. -1 for A, heavy count)."""
    if g.rigid_xyz is not None:
        el, Xf, att = g.rigid_xyz
        L = _bond_len(el_A, "", el[0], "")
        u0 = _unit(att)
        R = _align(u0, Bdir)
        Y = (Xf - att) @ R.T + A + Bdir * L
        Y = _rot_about(Y, A, Bdir, vars_deg[0])
        bonds = []
        for i in range(len(el)):
            for j in range(i + 1, len(el)):
                if np.linalg.norm(Y[i] - Y[j]) < 1.2 * (COV.get(el[i], 0.8) + COV.get(el[j], 0.8)):
                    bonds.append((i, j))
        bonds.append((-1, 0))
        return el, Y, bonds, len(el)
    pts = {-1: np.asarray(A, float), -2: np.asarray(P1, float), -3: np.asarray(P2, float)}
    els = {-1: el_A, -2: "C", -3: "C"}
    hy = {-1: "", -2: "", -3: ""}
    # attach atom: along the removed bond
    a0 = g.atoms[0]
    L0 = _bond_len(el_A, "", a0["el"], a0["hyb"])
    pts[0] = pts[-1] + Bdir * L0
    els[0], hy[0] = a0["el"], a0["hyb"]
    for k, at in enumerate(g.atoms[1:], start=1):
        var, off = at["dih"]
        phi = off + (vars_deg[var] if var is not None else 0.0)
        r = _bond_len(els[at["ib"]], hy[at["ib"]], at["el"], at["hyb"])
        pts[k] = _place(pts[at["id"]], pts[at["ia"]], pts[at["ib"]], r, at["theta"], phi)
        els[k], hy[k] = at["el"], at["hyb"]
    n = len(g.atoms)
    el = [els[k] for k in range(n)]
    X = np.array([pts[k] for k in range(n)])
    hyb = [hy[k] for k in range(n)]
    nbrs = {i: [] for i in range(n)}
    bonds = list(g.bonds) + [(-1, 0)]
    for i, j in bonds:
        if i >= 0 and j >= 0:
            nbrs[i].append(X[j]); nbrs[j].append(X[i])
        elif i == -1:
            nbrs[j].append(pts[-1])
    for i in range(n):
        at = g.atoms[i]
        nbrs[("ref", i)] = pts[at["ia"]] if i > 0 else pts[-2]
    hs = _add_h(el, hyb, X, nbrs)
    el_all = el + ["H"] * len(hs)
    X_all = np.vstack([X] + [p[None] for _, p in hs]) if hs else X
    bonds_all = bonds + [(o, n + k) for k, (o, _) in enumerate(hs)]
    return el_all, X_all, bonds_all, n


def _align(u, v):
    """rotation matrix taking unit u to unit v."""
    u, v = _unit(u), _unit(v)
    c = float(u @ v)
    w = np.cross(u, v)
    s = np.linalg.norm(w)
    if s < 1e-9:
        if c > 0:
            return np.eye(3)
        p = _unit(np.cross(u, [1.0, 0, 0]) if abs(u[0]) < 0.9 else np.cross(u, [0, 1.0, 0]))
        return 2 * np.outer(p, p) - np.eye(3)
    K = np.array([[0, -w[2], w[1]], [w[2], 0, -w[0]], [-w[1], w[0], 0]]) / s
    a = math.atan2(s, c)
    return np.eye(3) + math.sin(a) * K + (1 - math.cos(a)) * K @ K


def _rot_about(Y, p, ax, deg):
    ax = _unit(ax)
    a = math.radians(deg)
    K = np.array([[0, -ax[2], ax[1]], [ax[2], 0, -ax[0]], [-ax[1], ax[0], 0]])
    R = np.eye(3) + math.sin(a) * K + (1 - math.cos(a)) * K @ K
    return (Y - p) @ R.T + p


def _rotvec(v):
    th = np.linalg.norm(v)
    if th < 1e-12:
        return np.eye(3)
    ax = v / th
    K = np.array([[0, -ax[2], ax[1]], [ax[2], 0, -ax[0]], [-ax[1], ax[0], 0]])
    return np.eye(3) + math.sin(th) * K + (1 - math.cos(th)) * K @ K


# ----------------------------------------------------------------------------------------------
# Molecule graph: cuts, rings, core
# ----------------------------------------------------------------------------------------------
def bond_graph(symbols, X, scale=1.2):
    X = np.asarray(X, float)
    tree = cKDTree(X)
    nb = {i: set() for i in range(len(symbols))}
    for i, j in tree.query_pairs(3.2):
        if np.linalg.norm(X[i] - X[j]) < scale * (COV.get(symbols[i], 0.8) + COV.get(symbols[j], 0.8)):
            nb[i].add(j); nb[j].add(i)
    return nb


def _side(nb, a, b):
    """atoms reachable from b without passing a (b's side of bond a–b)."""
    seen, stack = {b}, [b]
    while stack:
        k = stack.pop()
        for j in nb[k]:
            if j == a and k == b:
                continue
            if j not in seen:
                if j == a:
                    return None                      # ring bond
                seen.add(j); stack.append(j)
    return seen


def ring_systems(nb):
    """fused ring systems (sets of atoms joined by ring bonds)."""
    ring_edges = [(i, j) for i in nb for j in nb[i] if i < j and _side(nb, i, j) is None]
    parent = {}

    def find(x):
        while parent.get(x, x) != x:
            x = parent[x]
        return x
    for i, j in ring_edges:
        parent.setdefault(i, i); parent.setdefault(j, j)
        ri, rj = find(i), find(j)
        if ri != rj:
            parent[ri] = rj
    groups = {}
    for x in parent:
        groups.setdefault(find(x), set()).add(x)
    return sorted(groups.values(), key=len, reverse=True)


def candidate_cuts(symbols, X):
    """acyclic bonds whose far side is smaller than half the molecule: [(A, B, n_atoms, n_heavy, on_core)]."""
    nb = bond_graph(symbols, X)
    rings = ring_systems(nb)
    core = rings[0] if rings else set()
    out = []
    n = len(symbols)
    for a in nb:
        for b in nb[a]:
            if symbols[b] == "H":
                continue
            s = _side(nb, a, b)
            if s is None or len(s) > n / 2 or symbols[a] == "H":
                continue
            heavy = sum(1 for k in s if symbols[k] != "H")
            out.append((a, b, len(s), heavy, a in core))
    return sorted(out, key=lambda c: (not c[4], -c[3], c[0]))


def auto_cuts(symbols, X, min_heavy=2):
    """outermost side groups on the largest ring system (≥ min_heavy heavy atoms)."""
    return [(a, b) for a, b, n, h, core in candidate_cuts(symbols, X) if core and h >= min_heavy]


# ----------------------------------------------------------------------------------------------
# Cell parameters allowed by the symmetry
# ----------------------------------------------------------------------------------------------
def _ops_ok(cell, ops, tol=1e-6):
    L = cell_matrix(*cell)
    Li = np.linalg.inv(L)
    for R, _ in ops:
        Q = Li @ np.asarray(R, float).T @ L
        if np.abs(Q @ Q.T - np.eye(3)).max() > tol:
            return False
    return True


def free_cell_groups(cell, ops):
    """groups of cell parameters (indices into a,b,c,α,β,γ) that can change without breaking the symmetry."""
    cell = list(map(float, cell))
    groups = []
    for grp in ([0], [1], [2], [0, 1], [0, 1, 2], [3], [4], [5]):
        if any(set(grp) >= set(g) for g in groups) or any(set(g) & set(grp) for g in groups):
            continue
        c2 = list(cell)
        for k in grp:
            c2[k] = c2[k] * 1.005 if k < 3 else c2[k] + 0.5
        if _ops_ok(c2, ops):
            groups.append(grp)
    return groups


# ----------------------------------------------------------------------------------------------
# Model: substituted molecule in the crystal
# ----------------------------------------------------------------------------------------------
class SubstModel:
    def __init__(self, crys, mols, ref, cuts, group, relax_cell=True, relax_rigid=True, angles=True):
        self.crys, self.mols, self.ref = crys, mols, ref
        self.L0 = np.asarray(crys["lattice"], float)
        self.cell0 = list(map(float, crys["cell"]))
        self.ops = crys.get("symops") or [(np.eye(3).tolist(), [0, 0, 0])]
        mol = mols[ref]
        self.sym0 = list(mol["symbols"])
        self.X0 = np.asarray(mol["cart"], float)
        self.map = mapping_ops(crys, mols, ref)
        site = [o for o in self.map.get(ref, []) if not np.array_equal(o[3], np.arange(len(self.sym0)))]
        self.site_ops = site
        self.notes = []
        nb = bond_graph(self.sym0, self.X0)
        self.nb0 = nb
        # primary cuts + their site-symmetry images
        prim, images, removed = [], [], set()
        covered = set()
        for a, b in cuts:
            if (a, b) in covered:
                continue
            if b not in nb[a]:
                raise ValueError(f"atoms {a + 1} and {b + 1} are not bonded")
            s = _side(nb, a, b)
            if s is None:
                raise ValueError(f"bond {a + 1}–{b + 1} is in a ring and cannot be cut")
            if a in s:
                raise ValueError(f"bond {a + 1}–{b + 1}: atom {a + 1} lies on the removed side")
            prim.append((a, b))
            covered.add((a, b))
            removed |= s
            for R, t, sh, perm in site:
                ia, ib = int(perm[a]), int(perm[b])
                if (ia, ib) in covered:
                    continue
                covered.add((ia, ib))
                images.append((len(prim) - 1, (R, t, sh)))
                removed |= _side(nb, ia, ib)
        if images:
            self.notes.append(_t(N_SITE).format(n=len(images)))
        self.prim, self.images = prim, images
        self.removed = removed
        self.core = [k for k in range(len(self.sym0)) if k not in removed]
        self.removed_heavy = sum(1 for k in removed if self.sym0[k] != "H")
        self.group = group
        self.removed_xyz_heavy = self.X0[[k for k in removed if self.sym0[k] != "H"]] if removed else np.zeros((0, 3))
        # parent frames for each primary cut
        self.frames = []
        for a, b in prim:
            others = [k for k in nb[a] if k != b]
            if others:
                p1 = others[0]
                o2 = [k for k in nb[p1] if k != a] or [k for k in others[1:]]
                p2 = self.X0[o2[0]] if o2 else self.X0[p1] + np.array([0.0, 0.0, 1.0])
                P1 = self.X0[p1]
            else:
                P1 = self.X0[a] - (self.X0[b] - self.X0[a])
                p2 = P1 + np.array([0.0, 0.0, 1.0])
            self.frames.append((self.X0[a], P1, p2, _unit(self.X0[b] - self.X0[a]), self.sym0[a]))
        # cell parameters
        self.cell_groups = free_cell_groups(self.cell0, self.ops) if relax_cell else []
        if not angles:
            self.cell_groups = [g for g in self.cell_groups if g[0] < 3]
        self.relax_rigid = relax_rigid and not site
        if relax_rigid and site:
            self.notes.append(_t(N_FROZEN))
        # topology of the new molecule (fixed)
        x0 = self._vars0()
        el, X, owner = self._molecule(x0)
        self.el = el
        self.owner = owner                     # -1 core, k = group copy k
        self._topology(x0)
        self.uff = _uff()
        miss = sorted({e for e in el if e not in self.uff})
        if miss:
            raise ValueError(f"no force-field parameters for {', '.join(miss)}")
        xs = np.array([self.uff[e][0] for e in el])
        ds = np.array([self.uff[e][1] for e in el])
        self.xs, self.ds = xs, ds
        self.mass = sum(MASS.get(e, 12.0) for e in el)
        self.nz = len(self.map)
        self.z_total = len(mols)
        if self.nz < len(mols):
            self.notes.append(_t(N_ZP).format(n=len(mols) - self.nz))

    # -- variables: [cell (%, deg)] + [rot (deg) ×3, trans (0.1 Å) ×3] + per primary cut [bend ×2, group torsions] (deg)
    def n_cell(self):
        return len(self.cell_groups)

    def _vars0(self):
        v = [0.0] * len(self.cell_groups) + ([0.0] * 6 if self.relax_rigid else [])
        for _ in self.prim:
            v += [0.0] * NB + list(self.group.var_default)
        return np.array(v, float)

    def split(self, x):
        k = len(self.cell_groups)
        cellv = x[:k]
        rig = x[k:k + 6] if self.relax_rigid else np.zeros(6)
        k += 6 if self.relax_rigid else 0
        tors = []
        for _ in self.prim:
            tors.append(x[k:k + NB + self.group.nvar])
            k += NB + self.group.nvar
        return cellv, rig, tors

    def cell_of(self, cellv):
        c = list(self.cell0)
        for g, v in zip(self.cell_groups, cellv):
            for i in g:
                c[i] = c[i] * (1 + v / 100.0) if i < 3 else c[i] + v
        return c

    def _molecule(self, x):
        """substituted reference molecule at the parent cell (before rigid motion)."""
        _, _, tors = self.split(x)
        el = [self.sym0[k] for k in self.core]
        X = [self.X0[self.core]]
        owner = [-1] * len(self.core)
        self._gblocks = []
        for c, (frame, tv) in enumerate(zip(self.frames, tors)):
            A, P1, P2, Bd, eA = frame
            n1 = _unit(np.cross(Bd, A - P1))
            if np.linalg.norm(n1) < 1e-6:
                n1 = _unit(np.cross(Bd, [0.0, 0.0, 1.0]))
            n2 = np.cross(Bd, n1)
            Bd = _rot_about(_rot_about(Bd[None], np.zeros(3), n1, tv[0]), np.zeros(3), n2, tv[1])[0]
            ge, gx, gb, nh = realize(self.group, A, P1, P2, Bd, eA, tv[NB:])
            start = len(el)
            el += ge
            X.append(gx)
            owner += [c] * len(ge)
            self._gblocks.append((start, len(ge), gb, c))
        Xc = np.vstack(X)
        lat = self.L0
        inv = np.linalg.inv(lat)
        for k, (pc, (R, t, sh)) in enumerate(self.images):
            start, n, gb, _ = self._gblocks[pc]
            img = ((Xc[start:start + n] @ inv) @ np.asarray(R).T + t + sh) @ lat
            s2 = len(el)
            el += el[start:start + n]
            Xc = np.vstack([Xc, img])
            owner += [len(self.prim) + k] * n
            self._gblocks.append((s2, n, gb, len(self.prim) + k))
        return el, Xc, owner

    def _topology(self, x):
        el, X, owner = self._molecule(x)
        n = len(el)
        core_index = {k: i for i, k in enumerate(self.core)}
        adj = {i: set() for i in range(n)}
        for i in range(len(self.core)):
            for j in self.nb0[self.core[i]]:
                if j in core_index:
                    adj[i].add(core_index[j])
        anchors = [core_index[a] for a, _ in self.prim]
        img_anchor = []
        for pc, (R, t, sh) in self.images:
            a = self.prim[pc][0]
            for (R2, t2, sh2, perm) in self.site_ops:
                if np.allclose(R2, R) and np.allclose(t2, t) and np.allclose(sh2, sh):
                    img_anchor.append(core_index[int(perm[a])])
                    break
        for (start, cnt, gb, c) in self._gblocks:
            anc = anchors[c] if c < len(self.prim) else img_anchor[c - len(self.prim)]
            for i, j in gb:
                ii = anc if i == -1 else start + i
                jj = anc if j == -1 else start + j
                adj[ii].add(jj); adj[jj].add(ii)
        # topological distance ≤ 3 from group atoms
        grp = [i for i in range(n) if owner[i] >= 0]
        close = set()
        for s in grp:
            dist = {s: 0}
            frontier = [s]
            for d in range(3):
                nxt = []
                for k in frontier:
                    for j in adj[k]:
                        if j not in dist:
                            dist[j] = d + 1
                            nxt.append(j)
                frontier = nxt
            for j in dist:
                close.add((min(s, j), max(s, j)))
        pairs = [(i, j) for i in grp for j in range(n) if j != i and (min(i, j), max(i, j)) not in close
                 and (owner[j] < 0 or i < j)]
        pairs = sorted(set((min(i, j), max(i, j)) for i, j in pairs))
        self.intra = np.array(pairs, int) if pairs else np.zeros((0, 2), int)
        self.adj = adj

    def structure(self, x):
        """(lattice, list of (symbols, cart) for every molecule in the cell, reference cart)."""
        cellv, rig, _ = self.split(x)
        cell = self.cell_of(cellv)
        L = cell_matrix(*cell)
        el, X, _ = self._molecule(x)
        inv0 = np.linalg.inv(self.L0)
        c0 = self.X0.mean(0)
        cf = c0 @ inv0
        Rm = _rotvec(np.radians(rig[:3]))
        Xr = (X - c0) @ Rm.T + cf @ L + rig[3:] * 0.1
        invL = np.linalg.inv(L)
        mols = []
        for m in range(len(self.mols)):
            if m in self.map:
                R, t, sh, _ = self.map[m][0]
                Xm = ((Xr @ invL) @ np.asarray(R).T + t + sh) @ L
                mols.append((el, Xm))
            else:
                mo = self.mols[m]
                Xo = np.asarray(mo["cart"], float)
                co = Xo.mean(0)
                mols.append((list(mo["symbols"]), Xo - co + (co @ inv0) @ L))
        return L, cell, mols, Xr

    def energy(self, x, parts=False):
        L, cell, mols, Xr = self.structure(x)
        e_inter = lj_lattice(L, mols, self.ref, self.uff)
        e_intra = 0.0
        if len(self.intra):
            el, X, _ = self._molecule(x)
            i, j = self.intra[:, 0], self.intra[:, 1]
            r = np.linalg.norm(X[i] - X[j], axis=1)
            xij = np.sqrt(self.xs[i] * self.xs[j])
            dij = np.sqrt(self.ds[i] * self.ds[j])
            e_intra = float(np.sum(_lj(r, xij, dij)))
        e_tors = 0.0
        _, _, tors = self.split(x)
        ncopy = 1 + len(self.images) / max(1, len(self.prim))
        e_bend = 0.0
        for tv in tors:
            e_bend += K_BEND * float(tv[0] ** 2 + tv[1] ** 2)
            for v, kind in zip(tv[NB:], self.group.var_kind):
                if kind == "alkane":
                    p = math.radians(v)
                    V1, V2, V3 = TORS_ALKANE
                    e_tors += 0.5 * (V1 * (1 + math.cos(p)) + V2 * (1 - math.cos(2 * p)) + V3 * (1 + math.cos(3 * p)))
        e_tors *= ncopy
        e_bend *= ncopy
        tot = 0.5 * e_inter + e_intra + e_tors + e_bend
        if parts:
            return dict(total=tot, lattice=0.5 * e_inter, intra=e_intra, torsion=e_tors, bend=e_bend, cell=cell, L=L,
                        mols=mols)
        return tot


def _lj(r, x, d):
    r = np.maximum(r, 0.6 * x)
    q6 = (x / r) ** 6
    sh = (x / RC) ** 6
    return d * (q6 * q6 - 2 * q6) - d * (sh * sh - 2 * sh)


def lj_lattice(L, mols, ref, uff):
    """Σ LJ between the reference molecule and all other molecules and images within RC (kcal/mol)."""
    el_r, Xr = mols[ref]
    xr = np.array([uff[e][0] for e in el_r])
    dr = np.array([uff[e][1] for e in el_r])
    ext = max(np.linalg.norm(np.asarray(X) - np.asarray(X).mean(0), axis=1).max() for _, X in mols)
    reach = RC + 2 * ext
    vol = abs(np.linalg.det(L))
    widths = [vol / np.linalg.norm(np.cross(L[(k + 1) % 3], L[(k + 2) % 3])) for k in range(3)]
    nrep = [int(math.ceil(reach / w)) for w in widths]
    env_x, env_s, env_d = [], [], []
    cref = Xr.mean(0)
    for m, (el, X) in enumerate(mols):
        X = np.asarray(X)
        xs = np.array([uff[e][0] for e in el])
        ds = np.array([uff[e][1] for e in el])
        cm = X.mean(0)
        for i in range(-nrep[0], nrep[0] + 1):
            for j in range(-nrep[1], nrep[1] + 1):
                for k in range(-nrep[2], nrep[2] + 1):
                    if m == ref and i == 0 and j == 0 and k == 0:
                        continue
                    s = np.array([i, j, k]) @ L
                    if np.linalg.norm(cm + s - cref) > reach:
                        continue
                    env_x.append(X + s); env_s.append(xs); env_d.append(ds)
    if not env_x:
        return 0.0
    E = np.vstack(env_x)
    xs_e = np.concatenate(env_s)
    ds_e = np.concatenate(env_d)
    tree = cKDTree(E)
    lists = tree.query_ball_point(Xr, RC)
    tot = 0.0
    for a, js in enumerate(lists):
        if not js:
            continue
        js = np.asarray(js)
        r = np.linalg.norm(E[js] - Xr[a], axis=1)
        tot += float(np.sum(_lj(r, np.sqrt(xr[a] * xs_e[js]), np.sqrt(dr[a] * ds_e[js]))))
    return tot


def min_contact(L, mols, ref=None):
    """shortest intermolecular distance / sum of vdW radii over all molecules of the cell (and images)."""
    best = (np.inf, np.inf, "")
    refs = range(len(mols)) if ref is None else [ref]
    for r_i in refs:
        el_r, Xr = mols[r_i]
        Xr = np.asarray(Xr)
        cref = Xr.mean(0)
        envx, envs = [], []
        for m, (el, X) in enumerate(mols):
            X = np.asarray(X)
            for s3 in [(i, j, k) for i in (-1, 0, 1) for j in (-1, 0, 1) for k in (-1, 0, 1)]:
                if m == r_i and s3 == (0, 0, 0):
                    continue
                s = np.array(s3) @ L
                if np.linalg.norm(X.mean(0) + s - cref) > 30:
                    continue
                envx.append(X + s); envs += list(el)
        if not envx:
            continue
        E = np.vstack(envx)
        tree = cKDTree(E)
        for a, js in enumerate(tree.query_ball_point(Xr, 4.0)):
            for j in js:
                d = np.linalg.norm(E[j] - Xr[a])
                q = d / (VDW.get(el_r[a], 1.7) + VDW.get(envs[j], 1.7))
                if q < best[1]:
                    best = (d, q, f"{el_r[a]}…{envs[j]} {d:.2f} Å")
    return best


# ----------------------------------------------------------------------------------------------
# Parent baseline (same model, no substitution)
# ----------------------------------------------------------------------------------------------
class ParentModel(SubstModel):
    """parent crystal as rigid molecules + cell, same energy model."""

    def __init__(self, crys, mols, ref, relax_cell=True, relax_rigid=True, angles=True):
        self.crys, self.mols, self.ref = crys, mols, ref
        self.L0 = np.asarray(crys["lattice"], float)
        self.cell0 = list(map(float, crys["cell"]))
        self.ops = crys.get("symops") or [(np.eye(3).tolist(), [0, 0, 0])]
        mol = mols[ref]
        self.sym0 = list(mol["symbols"])
        self.X0 = np.asarray(mol["cart"], float)
        self.map = mapping_ops(crys, mols, ref)
        self.site_ops = [o for o in self.map.get(ref, []) if not np.array_equal(o[3], np.arange(len(self.sym0)))]
        self.prim, self.images, self.core = [], [], list(range(len(self.sym0)))
        self.cell_groups = free_cell_groups(self.cell0, self.ops) if relax_cell else []
        if not angles:
            self.cell_groups = [g for g in self.cell_groups if g[0] < 3]
        self.relax_rigid = relax_rigid and not self.site_ops
        self.group = Group("parent")
        self.uff = _uff()
        self.intra = np.zeros((0, 2), int)
        self.el = self.sym0
        self.mass = sum(MASS.get(e, 12.0) for e in self.sym0)
        self.notes = []

    def _molecule(self, x):
        self._gblocks = []
        return list(self.sym0), self.X0.copy(), [-1] * len(self.sym0)


# ----------------------------------------------------------------------------------------------
# Optimization
# ----------------------------------------------------------------------------------------------
def _bounds(model, cell=True, rigid=True):
    b = []
    for g in model.cell_groups:
        b.append((-15.0, 25.0) if g[0] < 3 else (-8.0, 8.0))
    if not cell:
        b = [(0.0, 0.0)] * len(model.cell_groups)
    if model.relax_rigid:
        b += ([(-20.0, 20.0)] * 3 + [(-15.0, 15.0)] * 3) if rigid else [(0.0, 0.0)] * 6
    for _ in model.prim:
        b += [(-BEND_MAX, BEND_MAX)] * NB + [(None, None)] * model.group.nvar
    return b


def relax(model, x0, cell=True, rigid=True, maxiter=200):
    """L-BFGS-B over the free variables only (finite differences in %, degrees and 0.1 Å)."""
    bnds = _bounds(model, cell, rigid)
    x0 = np.array(x0, float)
    free = []
    for k, (lo, hi) in enumerate(bnds):
        if lo is not None and lo == hi:
            x0[k] = lo
        else:
            free.append(k)
    if not free:
        return x0, float(model.energy(x0)), 0
    free = np.array(free)

    def f(y):
        x = x0.copy()
        x[free] = y
        return model.energy(x)
    res = minimize(f, x0[free], method="L-BFGS-B", bounds=[bnds[k] for k in free],
                   options=dict(maxiter=maxiter, eps=1e-2, ftol=1e-7))
    x = x0.copy()
    x[free] = res.x
    return x, float(res.fun), int(res.nit)


def _mimic_score(model, x):
    """mean distance of the new heavy group atoms to the nearest removed heavy atom (smaller = same direction)."""
    if not len(model.removed_xyz_heavy):
        return 0.0
    el, X, owner = model._molecule(x)
    g = [i for i in range(len(el)) if owner[i] >= 0 and el[i] != "H"]
    if not g:
        return 0.0
    d = np.linalg.norm(X[g][:, None] - model.removed_xyz_heavy[None], axis=-1).min(1)
    return float(np.mean(np.minimum(d, 6.0)))


def conformer_seeds(model, n_random=40, seed=2026):
    """starting torsions: grid over the attach rotation, all-trans / random group torsions, best overlap with the
    removed group."""
    rng = np.random.default_rng(seed)
    base = model._vars0()
    k0 = model.n_cell() + (6 if model.relax_rigid else 0)
    nv = model.group.nvar + NB
    seeds = []
    grid = np.arange(0.0, 360.0, 30.0)
    for phi in grid:
        x = base.copy()
        for c in range(len(model.prim)):
            x[k0 + c * nv + NB] = phi
        seeds.append(x)
    for _ in range(n_random):
        x = base.copy()
        for c in range(len(model.prim)):
            for v in range(model.group.nvar):
                kind = model.group.var_kind[v]
                if kind == "alkane":
                    x[k0 + c * nv + NB + v] = rng.choice([180.0, 180.0, 180.0, 60.0, -60.0]) + rng.normal(0, 10)
                else:
                    x[k0 + c * nv + NB + v] = rng.uniform(0, 360)
        seeds.append(x)
    return seeds


def search(model, n_random=40, n_relax=6, keep=3, maxiter=200, log=None):
    """conformer search + relaxation; returns candidates sorted by energy."""
    seeds = conformer_seeds(model, n_random)
    scored = []
    for x in seeds:
        try:
            e = model.energy(x)
        except FloatingPointError:
            continue
        scored.append((e, _mimic_score(model, x), x))
    if not scored:
        raise RuntimeError("no conformer could be evaluated")
    by_e = sorted(scored, key=lambda t: t[0])[:max(1, n_relax - 1)]
    by_m = min(scored, key=lambda t: t[1])
    starts = by_e + ([by_m] if all(by_m[2] is not s[2] for s in by_e) else [])
    stage1 = []
    for i, (e, _, x) in enumerate(starts):
        x1, e1, _ = relax(model, x, cell=False, rigid=False, maxiter=maxiter)
        stage1.append((e1, x1))
        if log:
            log(_t(T_SEED).format(i=i + 1, n=len(starts), e0=e, e1=e1))
    stage1.sort(key=lambda t: t[0])
    s1 = []
    for e1, x1 in stage1:
        if not any(abs(e1 - e) < 0.05 and _same_conf(model, x1, y) for e, y in s1):
            s1.append((e1, x1))
    stage1 = s1
    out = []
    for i, (e1, x1) in enumerate(stage1[:keep]):
        x2, e2, nit = relax(model, x1, cell=True, rigid=True, maxiter=maxiter)
        out.append(dict(x=x2, energy=e2, iterations=nit))
        if log:
            log(_t(T_CAND).format(i=i + 1, e0=e1, e1=e2, k=nit))
    out.sort(key=lambda c: c["energy"])
    uniq = []
    for c in out:
        if any(abs(c["energy"] - u["energy"]) < 0.05 and _same_conf(model, c["x"], u["x"]) for u in uniq):
            continue
        uniq.append(c)
    return uniq


def _same_conf(model, x1, x2, tol=0.3):
    """same structure up to permutation of identical atoms (methyl, phenyl flips) and same cell."""
    c1, _, _ = model.split(x1)
    c2, _, _ = model.split(x2)
    if len(c1) and np.abs(np.asarray(c1) - np.asarray(c2)).max() > 0.5:
        return False
    el, X1, ow = model._molecule(x1)
    _, X2, _ = model._molecule(x2)
    g = np.array([i for i in range(len(el)) if ow[i] >= 0])
    if not len(g):
        return True
    for e in set(el[i] for i in g):
        idx = np.array([i for i in g if el[i] == e])
        d, _ = cKDTree(X2[idx]).query(X1[idx])
        if d.max() > tol:
            return False
    return True


# ----------------------------------------------------------------------------------------------
# Results
# ----------------------------------------------------------------------------------------------
def volume(cell):
    return abs(np.linalg.det(cell_matrix(*cell)))


def density(mass_per_mol, z, cell):
    return mass_per_mol * z / volume(cell) * 1.66054


def corrected_lattice(L_new, L_par_model, L_par_exp):
    """remove the model's cell error on the parent: L_new · L_par,model⁻¹ · L_par,exp."""
    return L_new @ np.linalg.inv(L_par_model) @ L_par_exp


def lattice_to_cell(L):
    a, b, c = (np.linalg.norm(L[k]) for k in range(3))
    al = math.degrees(math.acos(np.clip(L[1] @ L[2] / (b * c), -1, 1)))
    be = math.degrees(math.acos(np.clip(L[0] @ L[2] / (a * c), -1, 1)))
    ga = math.degrees(math.acos(np.clip(L[0] @ L[1] / (a * b), -1, 1)))
    return [a, b, c, al, be, ga]


def remap(mols, L_old, L_new):
    """rigid molecules, fractional centroids kept."""
    inv = np.linalg.inv(L_old)
    out = []
    for el, X in mols:
        X = np.asarray(X)
        c = X.mean(0)
        out.append((el, X - c + (c @ inv) @ L_new))
    return out


def write_cif(path, cell, L, mols, title):
    inv = np.linalg.inv(L)
    a, b, c, al, be, ga = cell
    lines = [f"data_{re.sub(r'[^A-Za-z0-9_]', '_', title)}", f"_cell_length_a {a:.5f}", f"_cell_length_b {b:.5f}",
             f"_cell_length_c {c:.5f}", f"_cell_angle_alpha {al:.4f}", f"_cell_angle_beta {be:.4f}",
             f"_cell_angle_gamma {ga:.4f}", "_symmetry_space_group_name_H-M 'P 1'", "loop_",
             "_symmetry_equiv_pos_as_xyz", "'x, y, z'", "loop_", "_atom_site_label", "_atom_site_type_symbol",
             "_atom_site_fract_x", "_atom_site_fract_y", "_atom_site_fract_z"]
    n = 0
    for el, X in mols:
        for s, f in zip(el, np.asarray(X) @ inv):
            n += 1
            lines.append(f"{s}{n} {s} {f[0] % 1:.6f} {f[1] % 1:.6f} {f[2] % 1:.6f}")
    Path(path).write_text("\n".join(lines) + "\n")


def formula(el):
    from collections import Counter
    c = Counter(el)
    keys = (["C", "H"] if "C" in c else []) + sorted(k for k in c if k not in ("C", "H"))
    return "".join(f"{k}{c[k] if c[k] > 1 else ''}" for k in keys if k in c)


def expected_volume_change(removed_el, added_el):
    return sum(VOL_INC.get(e, 15.0) for e in added_el) - sum(VOL_INC.get(e, 15.0) for e in removed_el)


def checks(r):
    """isostructural plausibility; returns (level, [messages])."""
    msg = []
    if abs(r["dV_excess_pct"]) > WARN_DV:
        msg.append(_t(C_DV).format(v=r["dV_excess_pct"]))
    ax = max(abs(v) for v in r["axis_change_pct"])
    if ax > WARN_AXIS:
        msg.append(_t(C_AXIS).format(v=ax))
    if r["contact_ratio"] < WARN_CONTACT:
        msg.append(_t(C_CONTACT).format(c=r["contact"], q=r["contact_ratio"]))
    if r.get("intra_ratio", 1.0) < 0.65:
        msg.append(_t(C_INTRA).format(c=r["intra_contact"], q=r["intra_ratio"]))
    if r.get("unchanged", 0):
        msg.append(_t(C_ZP).format(n=r["unchanged"]))
    if r["grow"] > WARN_GROW:
        msg.append(_t(C_GROW).format(v=r["grow"]))
    if r.get("gap_kcal") is not None and r["gap_kcal"] < 0.5 and r.get("n_candidates", 1) > 1:
        msg.append(_t(C_GAP).format(v=r["gap_kcal"]))
    level = "high" if not msg else ("low" if len(msg) >= 2 or ax > 2 * WARN_AXIS or r["contact_ratio"] < 0.65
                                    or r.get("unchanged", 0) else "medium")
    return level, msg


XH = {"C": 1.083, "N": 1.009, "O": 0.983, "B": 1.19, "Si": 1.48, "S": 1.34}


def normalize_h(mols):
    """X-ray hydrogens (C–H ≈ 0.95 Å) moved along the bond to neutron distances (C–H 1.083 Å …), the same for every
    molecule, so the symmetry is kept and parent and new groups are described alike. Returns the number moved."""
    n = 0
    for m in mols:
        sym = m["symbols"]
        X = np.asarray(m["cart"], float).copy()
        nb = bond_graph(sym, X, scale=1.3)
        for i, e in enumerate(sym):
            if e != "H" or len(nb[i]) != 1:
                continue
            j = next(iter(nb[i]))
            L = XH.get(sym[j])
            if L is None:
                continue
            d = X[i] - X[j]
            if abs(np.linalg.norm(d) - L) > 0.01:
                X[i] = X[j] + _unit(d) * L
                n += 1
        m["cart"] = X
        m["centroid"] = X.mean(0)
    return n


def run(cif, cuts, groups, ref=1, outdir=".", name="", n_random=40, n_relax=6, keep=3, maxiter=200,
        relax_cell=True, angles=True, baseline=True, log=print):
    """full workflow for one or several groups; returns the JSON report."""
    crys = read_cif(cif)
    mols = find_molecules(crys)
    nh = normalize_h(mols)
    if nh:
        log(_t(T_XH).format(n=nh))
    r0 = ref - 1
    if not 0 <= r0 < len(mols):
        raise ValueError(f"reference molecule {ref} outside 1…{len(mols)}")
    sym, X = mols[r0]["symbols"], np.asarray(mols[r0]["cart"])
    if cuts == "auto":
        cuts = auto_cuts(sym, X)
        if not cuts:
            raise ValueError("no side group found on the largest ring system; give --cut A-B")
    out = Path(outdir)
    out.mkdir(parents=True, exist_ok=True)
    stem = name or Path(cif).stem
    L_exp = np.asarray(crys["lattice"], float)
    rep = dict(cif=str(cif), parent_cell=list(map(float, crys["cell"])), spacegroup=crys.get("spacegroup", ""),
               z=len(mols), ref=ref, cuts=[[a + 1, b + 1] for a, b in cuts], warnings=list(crys.get("warnings", [])),
               results=[])
    # parent baseline
    pm = ParentModel(crys, mols, r0, relax_cell=relax_cell, angles=angles)
    e_par_exp = pm.energy(pm._vars0())
    rep["cell_groups"] = ["+".join("abcαβγ"[i] for i in g) for g in pm.cell_groups]
    if baseline and relax_cell:
        xp, e_par, _ = relax(pm, pm._vars0(), maxiter=maxiter)
        Lp, cellp, molsp, _ = pm.structure(xp)
        rep["parent_model_cell"] = cellp
        rep["parent_model_dV_pct"] = 100 * (volume(cellp) / volume(rep["parent_cell"]) - 1)
        log(_t(T_PARENT).format(e0=e_par_exp, e1=e_par, dv=rep["parent_model_dV_pct"]))
    else:
        Lp, e_par = L_exp, e_par_exp
    rep["parent_E_latt"] = e_par
    rep["parent_density"] = density(pm.mass, len(mols), rep["parent_cell"])
    for spec in groups:
        g = build_group(spec)
        model = SubstModel(crys, mols, r0, cuts, g, relax_cell=relax_cell, angles=angles)
        for nt in model.notes:
            log(_t(T_NOTE).format(s=nt))
        log(_t(T_GROUP).format(g=spec, n=len(model.prim) + len(model.images), t=g.nvar, a=len(model.el),
                              f=formula(model.el)))
        cands = search(model, n_random=n_random, n_relax=n_relax, keep=keep, maxiter=maxiter, log=log)
        best = cands[0]
        parts = model.energy(best["x"], parts=True)
        L_new, cell_new, mols_new = parts["L"], parts["cell"], parts["mols"]
        if baseline and relax_cell:
            L_c = corrected_lattice(L_new, Lp, L_exp)
            cell_c = lattice_to_cell(L_c)
            mols_c = remap(mols_new, L_new, L_c)
        else:
            L_c, cell_c, mols_c = L_new, cell_new, mols_new
        d, q, txt = min_contact(L_c, mols_c, ref=r0)
        qi, txti = intra_contact(model, best["x"])
        safe = re.sub(r"[^A-Za-z0-9_+-]", "_", spec)
        cif_out = out / f"{stem}_{safe}.cif"
        write_cif(cif_out, cell_c, L_c, mols_c, f"{stem}_{safe}")
        cif_ff = out / f"{stem}_{safe}_ff.cif"
        write_cif(cif_ff, cell_new, L_new, mols_new, f"{stem}_{safe}_ff")
        alt = []
        for k, c in enumerate(cands[1:], start=2):
            if c["energy"] - best["energy"] < 1.0:
                pa = model.energy(c["x"], parts=True)
                La = corrected_lattice(pa["L"], Lp, L_exp) if (baseline and relax_cell) else pa["L"]
                pth = out / f"{stem}_{safe}_conf{k}.cif"
                write_cif(pth, lattice_to_cell(La), La, remap(pa["mols"], pa["L"], La), f"{stem}_{safe}_conf{k}")
                alt.append(str(pth))
        removed_el = [model.sym0[k] for k in model.removed]
        added_el = [e for e, o in zip(model.el, model.owner) if o >= 0]
        v_par = volume(rep["parent_cell"]) / len(mols)
        v_new = volume(cell_c) / len(mols)
        v_add = v_par + expected_volume_change(removed_el, added_el)
        res = dict(group=spec, formula=formula(model.el), n_atoms=len(model.el), torsions=g.nvar,
                   cell=cell_c, cell_model=cell_new, volume_per_mol=v_new, volume_parent=v_par,
                   dV_pct=100 * (v_new / v_par - 1), dV_excess_pct=100 * (v_new / v_add - 1),
                   axis_change_pct=[100 * (cell_c[k] / rep["parent_cell"][k] - 1) for k in range(3)],
                   intra_contact=txti, intra_ratio=qi, unchanged=len(mols) - model.nz,
                   density=density(model.mass, len(mols), cell_c), E_latt=parts["lattice"], E_intra=parts["intra"],
                   E_tors=parts["torsion"], E_total=parts["total"], contact=txt, contact_ratio=q,
                   grow=(sum(1 for e in added_el if e != "H") / max(1, len(model.prim) + len(model.images)))
                   / max(1, model.removed_heavy / max(1, len(model.prim) + len(model.images))),
                   n_candidates=len(cands), candidates=[c["energy"] for c in cands],
                   gap_kcal=(cands[1]["energy"] - best["energy"]) if len(cands) > 1 else None,
                   cif=str(cif_out), cif_model=str(cif_ff), alternatives=alt, notes=model.notes)
        res["confidence"], res["checks"] = checks(res)
        rep["results"].append(res)
        log(_t(T_RES).format(cif=cif_out.name, dv=res["dV_pct"], dx=res["dV_excess_pct"], rho=res["density"],
                             e=res["E_latt"], c=txt, q=conf_label(res["confidence"])))
        for m in res["checks"]:
            log(_t(T_CHECK).format(m=m))
    return rep


def intra_contact(model, x):
    """shortest distance between a new group atom and another atom of the same molecule ≥ 4 bonds away."""
    if not len(model.intra):
        return 1.0, ""
    el, X, _ = model._molecule(x)
    i, j = model.intra[:, 0], model.intra[:, 1]
    r = np.linalg.norm(X[i] - X[j], axis=1)
    q = r / np.array([VDW.get(el[a], 1.7) + VDW.get(el[b], 1.7) for a, b in zip(i, j)])
    k = int(np.argmin(q))
    return float(q[k]), f"{el[i[k]]}…{el[j[k]]} {r[k]:.2f} Å"


def summary_csv(rep, path):
    import csv
    with open(path, "w", newline="", encoding="utf-8") as f:
        w = csv.writer(f)
        w.writerow(["group", "formula", "a", "b", "c", "alpha", "beta", "gamma", "dV_pct", "dV_excess_pct",
                    "density_g_cm3", "E_latt_kcal_mol", "contact_ratio", "confidence", "cif"])
        for r in rep["results"]:
            w.writerow([r["group"], r["formula"]] + [f"{v:.4f}" for v in r["cell"]] +
                       [f"{r['dV_pct']:.2f}", f"{r['dV_excess_pct']:.2f}", f"{r['density']:.4f}",
                        f"{r['E_latt']:.2f}", f"{r['contact_ratio']:.3f}", r["confidence"], r["cif"]])
