"""Force field of one organic molecule from its optimized structure, without an external topology program (ff-build).

Idea (Mobilis's own recipe): the structure already knows its equilibrium bond lengths and angles. So
    bonds, angles   b0, θ0 taken from the optimized geometry; force constants from a small table by bond class
                    (aromatic, single, double, triple, X–H) and angle centre
    torsions        one term per rotatable or conjugated central bond, the barrier shared over all i-j-k-l paths:
                    aromatic ring bonds and C=C hold the plane (n = 2), aryl–aryl and aryl–N bonds are soft (n = 2),
                    sp3 bonds n = 3; refine the important ones with torsion-gen / torsion-fit
    impropers       planar sp2 centres (aromatic C/N, C=O, C=C)
    Lennard-Jones   general amber-type atom types from the bond graph (ca, ha, c3, hc, nh, nb, na, os, ss …);
                    combination rule 2, 1–4 scaling 0.5 / 0.8333 (the [ defaults ] Mobilis writes into topol.top)
    charges         Gasteiger–Marsili equalisation (fast, no quantum chemistry), symmetry-averaged; give --charges
                    (Gaussian ESP output or an 'element x y z q' table) for production work, as in ff-charges
The result is an .itp (with [ atomtypes ]) and a .gro of the molecule in the same atom order, ready for bulk-setup,
film-setup and md-setup. Good enough for amorphous packing and density; torsions that set the conformer
distribution (biphenyl, triarylamine) should be fitted to DFT scans before quantitative work.
"""
import json
import os

import numpy as np

from .gaussian_io import COVALENT_RADII
from .mdsetup import MASS

KCAL = 4.184
# R*/2 (Å), ε (kcal/mol): general amber-type van der Waals parameters
LJ = {"ca": (1.9080, 0.0860), "c3": (1.9080, 0.1094), "c2": (1.9080, 0.0860), "c": (1.9080, 0.0860),
      "c1": (1.9080, 0.2100), "ha": (1.4590, 0.0150), "hc": (1.4870, 0.0157), "hn": (0.6000, 0.0157),
      "ho": (0.3000, 0.0047), "hx": (1.4590, 0.0150), "nh": (1.8240, 0.1700), "nb": (1.8240, 0.1700),
      "na": (1.8240, 0.1700), "n": (1.8240, 0.1700), "n3": (1.8240, 0.1700), "n1": (1.8240, 0.1700),
      "o": (1.6612, 0.2100), "os": (1.6837, 0.1700), "oh": (1.7210, 0.2104), "ss": (2.0000, 0.2500),
      "s": (2.0000, 0.2500), "f": (1.7500, 0.0610), "cl": (1.9480, 0.2650), "br": (2.0200, 0.4200),
      "i": (2.1500, 0.5000), "p5": (2.1000, 0.2000), "b": (2.0400, 0.1800), "si": (2.2000, 0.3200)}
# Gasteiger–Marsili a, b, c
PEOE = {("H", 0): (7.17, 6.24, -0.56), ("C", 3): (7.98, 9.18, 1.88), ("C", 2): (8.79, 9.32, 1.51),
        ("C", 1): (10.39, 9.45, 0.73), ("N", 3): (11.54, 10.82, 1.36), ("N", 2): (12.87, 11.15, 0.85),
        ("N", 1): (15.68, 11.70, -0.27), ("O", 3): (14.18, 12.92, 1.39), ("O", 2): (17.07, 13.79, 0.47),
        ("F", 0): (14.66, 13.85, 2.31), ("Cl", 0): (11.00, 9.69, 1.35), ("Br", 0): (10.08, 8.47, 1.16),
        ("I", 0): (9.90, 7.96, 0.96), ("S", 3): (10.14, 9.13, 1.38), ("S", 2): (10.88, 9.49, 1.33),
        ("B", 2): (5.98, 6.82, 1.61), ("Si", 3): (7.30, 6.56, 0.66), ("P", 3): (8.90, 8.24, 0.96)}


# ---------------------------------------------------------------------------------------------- perception
def bonds_of(sym, X, scale=1.2):
    from .mdsetup import crystal_bonds
    return sorted(tuple(sorted(b)) for b in crystal_bonds(sym, X, scale))


def _angle(a, b, c):
    u, v = a - b, c - b
    return float(np.degrees(np.arccos(np.clip(u @ v / np.linalg.norm(u) / np.linalg.norm(v), -1, 1))))


def _dihedral(p0, p1, p2, p3):
    b0, b1, b2 = p0 - p1, p2 - p1, p3 - p2
    b1n = b1 / np.linalg.norm(b1)
    v = b0 - (b0 @ b1n) * b1n
    w = b2 - (b2 @ b1n) * b1n
    return float(np.degrees(np.arctan2(np.cross(b1n, v) @ w, v @ w)))


def perceive(sym, X):
    """Bond graph, rings, aromatic atoms / bonds, hybridisation (by neighbour count and planarity) and types."""
    import networkx as nx
    X = np.asarray(X, float)
    n = len(sym)
    bonds = bonds_of(sym, X)
    g = nx.Graph()
    g.add_nodes_from(range(n))
    g.add_edges_from(bonds)
    nb = [sorted(g.neighbors(i)) for i in range(n)]
    planar = np.zeros(n, bool)
    for i in range(n):
        if len(nb[i]) == 3:
            s = sum(_angle(X[a], X[i], X[b]) for k, a in enumerate(nb[i]) for b in nb[i][k + 1:])
            planar[i] = s > 350.0
        elif len(nb[i]) == 2 and sym[i] in ("C", "N"):
            planar[i] = True
    rings = [r for r in nx.minimum_cycle_basis(g) if len(r) in (5, 6, 7)]
    arom_atoms, arom_bonds, ring_of = set(), set(), {}
    for r in rings:
        ok = all((sym[a] in ("C", "N", "B") and planar[a]) or (sym[a] in ("O", "S") and len(r) == 5)
                 for a in r)
        if ok:
            # ring plane: all atoms within 0.25 Å of the best plane
            P = X[list(r)] - X[list(r)].mean(0)
            ok = np.linalg.svd(P)[1][-1] / np.sqrt(len(r)) < 0.25
        if not ok:
            continue
        arom_atoms |= set(r)
        rs = set(r)
        for a in r:
            ring_of.setdefault(a, []).append(rs)
            for b in nb[a]:
                if b in rs:
                    arom_bonds.add(tuple(sorted((a, b))))
    hyb = []
    for i, e in enumerate(sym):
        k = len(nb[i])
        if e == "C":
            hyb.append(3 if k == 4 else 2 if k == 3 else 1)
        elif e == "N":
            hyb.append(1 if k == 1 else 2 if (k == 2 or planar[i] or i in arom_atoms) else 3)
        elif e in ("O", "S"):
            hyb.append(2 if k == 1 or i in arom_atoms else 3)
        elif e == "B":
            hyb.append(2)
        elif e in ("Si", "P"):
            hyb.append(3)
        else:
            hyb.append(0)
    types = []
    for i, e in enumerate(sym):
        k = len(nb[i])
        if e == "C":
            if i in arom_atoms:
                t = "ca"
            elif k == 4:
                t = "c3"
            elif k == 3:
                t = "c" if any(sym[j] in ("O", "S") and len(nb[j]) == 1 for j in nb[i]) else "c2"
            else:
                t = "c1"
        elif e == "H":
            j = nb[i][0] if nb[i] else None
            if j is None:
                t = "hx"
            elif sym[j] == "C":
                t = "ha" if (j in arom_atoms or len(nb[j]) < 4) else "hc"
            elif sym[j] == "N":
                t = "hn"
            elif sym[j] == "O":
                t = "ho"
            else:
                t = "hx"
        elif e == "N":
            if k == 1:
                t = "n1"
            elif i in arom_atoms:
                t = "na" if k == 3 else "nb"
            elif k == 3 and any(sym[j] == "C" and any(sym[m] == "O" and len(nb[m]) == 1 for m in nb[j])
                                for j in nb[i]):
                t = "n"
            elif k == 3 and any(j in arom_atoms or hyb[j] == 2 for j in nb[i]):
                t = "nh"
            else:
                t = "n3"
        elif e == "O":
            t = "o" if k == 1 else ("oh" if any(sym[j] == "H" for j in nb[i]) else "os")
        elif e == "S":
            t = "s" if k == 1 else "ss"
        elif e == "P":
            t = "p5"
        else:
            t = e.lower()
        if t not in LJ:
            raise ValueError(f"atom {i + 1} ({e}): no van der Waals parameters for type {t}")
        types.append(t)
    return {"bonds": bonds, "nb": nb, "graph": g, "arom_atoms": arom_atoms, "arom_bonds": arom_bonds,
            "hyb": hyb, "types": types, "planar": planar, "ring_of": ring_of}


# ---------------------------------------------------------------------------------------------- terms
def _bond_class(sym, X, i, j, per):
    if (i, j) in per["arom_bonds"] or (j, i) in per["arom_bonds"]:
        return "aromatic"
    if "H" in (sym[i], sym[j]):
        return "xh"
    d = np.linalg.norm(X[i] - X[j])
    pair = tuple(sorted((sym[i], sym[j])))
    if pair == ("C", "C"):
        return "triple" if d < 1.26 else "double" if d < 1.37 and per["hyb"][i] == per["hyb"][j] == 2 \
            and not (i in per["arom_atoms"] and j in per["arom_atoms"]) else "single"
    if pair in (("C", "O"), ("C", "S")) and min(len(per["nb"][i]), len(per["nb"][j])) == 1:
        return "double"
    if pair == ("C", "N") and d < 1.20:
        return "triple"
    return "single"


KB = {"aromatic": 478.0, "double": 570.0, "triple": 900.0}        # kcal mol⁻¹ Å⁻² (amber convention, V = K(r−r0)²)
KB_SINGLE = {("C", "C"): 320.0, ("C", "N"): 420.0, ("C", "O"): 380.0, ("C", "S"): 237.0, ("C", "F"): 363.0,
             ("C", "Cl"): 279.0, ("Br", "C"): 240.0, ("C", "I"): 200.0, ("B", "C"): 300.0, ("C", "Si"): 200.0,
             ("N", "N"): 400.0, ("N", "O"): 380.0, ("O", "S"): 300.0, ("C", "P"): 220.0}
KB_XH = {"C": 340.0, "N": 410.0, "O": 370.0, "S": 270.0, "B": 300.0, "Si": 200.0}
KTH = {"C": 65.0, "N": 66.0, "O": 68.0, "S": 62.0}                  # kcal mol⁻¹ rad⁻², angle centre


def _torsion_class(sym, per, j, k):
    """(total barrier PK in kcal/mol shared over the paths, multiplicity n, phase °) of central bond j–k."""
    hj, hk = per["hyb"][j], per["hyb"][k]
    tj, tk = per["types"][j], per["types"][k]
    same_ring = any(k in r for r in per["ring_of"].get(j, []))
    if same_ring:
        return 14.5, 2, 180.0                       # aromatic ring bond
    if hj == 3 or hk == 3:
        return 1.4, 3, 0.0                          # sp3: three-fold, weak
    if tj == "ca" and tk == "ca":
        return 4.0, 2, 180.0                        # aryl–aryl (biphenyl-like): soft, refine with torsion-fit
    if {tj, tk} & {"nh", "na"}:
        return 4.2, 2, 180.0                        # aryl–amine
    if {tj, tk} & {"os", "ss", "oh"}:
        return 1.8, 2, 180.0
    if {tj, tk} == {"c", "n"}:
        return 10.0, 2, 180.0                       # amide
    if "c" in (tj, tk):
        return 4.0, 2, 180.0                        # carbonyl–aryl
    if tj == "c2" and tk == "c2" and hj == hk == 2:
        return 26.6, 2, 180.0                       # C=C (geometry decides single/double: use the bond class)
    return 1.0, 2, 180.0


def build_terms(sym, X, per):
    X = np.asarray(X, float)
    nb = per["nb"]
    bonds = []
    for i, j in per["bonds"]:
        c = _bond_class(sym, X, i, j, per)
        if c == "xh":
            K = KB_XH.get(sym[j] if sym[i] == "H" else sym[i], 330.0)
        elif c in KB:
            K = KB[c]
        else:
            K = KB_SINGLE.get(tuple(sorted((sym[i], sym[j]))), 300.0)
        bonds.append((i, j, float(np.linalg.norm(X[i] - X[j])) / 10, 2 * K * KCAL * 100, c))
    angles = []
    for b in range(len(sym)):
        for x, a in enumerate(nb[b]):
            for c in nb[b][x + 1:]:
                K = 50.0 if "H" in (sym[a], sym[c]) else KTH.get(sym[b], 60.0)
                angles.append((a, b, c, _angle(X[a], X[b], X[c]), 2 * K * KCAL))
    dihedrals = []
    bc = {(i, j): _bond_class(sym, X, i, j, per) for i, j in per["bonds"]}
    for j, k in per["bonds"]:
        if len(nb[j]) < 2 or len(nb[k]) < 2:
            continue
        pk, n, ph = _torsion_class(sym, per, j, k)
        if bc[(j, k)] == "single" and per["types"][j] == "c2" and per["types"][k] == "c2":
            pk = 4.0                                 # conjugated single bond between two C=C
        if bc[(j, k)] == "triple":
            continue
        paths = [(i, l) for i in nb[j] if i != k for l in nb[k] if l != j]
        for i, l in paths:
            dihedrals.append((i, j, k, l, ph, pk / len(paths) * KCAL, n))
    impropers = []
    for c in range(len(sym)):
        if len(nb[c]) != 3 or not per["planar"][c]:
            continue
        t = per["types"][c]
        if t not in ("ca", "c", "c2", "na", "nb", "n") and not (t == "nh" and False):
            continue
        a, b, d = nb[c]
        K = 10.5 if t == "c" else 1.1
        impropers.append((a, b, c, d, 180.0, K * KCAL, 2))
    pairs = sorted({tuple(sorted((i, l))) for i, _, _, l, *_ in dihedrals if i != l}
                   - {tuple(sorted(b)) for b in per["bonds"]}
                   - {tuple(sorted((a, c))) for a, _, c, *_ in angles})
    return {"bonds": bonds, "angles": angles, "dihedrals": dihedrals, "impropers": impropers, "pairs": pairs}


# ---------------------------------------------------------------------------------------------- charges
def match_table(sym, X, tsym, tX, tol=0.05):
    """perm with table atom perm[i] ↔ reference atom i: same coordinates first (within tol Å, keeps the atom
    identity of symmetric molecules), else superposition matching."""
    from scipy.optimize import linear_sum_assignment
    sym, tsym = [s.capitalize() for s in sym], [s.capitalize() for s in tsym]
    X, tX = np.asarray(X, float), np.asarray(tX, float)
    if sorted(sym) == sorted(tsym):
        perm = np.zeros(len(sym), int)
        worst = 0.0
        for e in set(sym):
            i = np.array([k for k, s in enumerate(sym) if s == e])
            j = np.array([k for k, s in enumerate(tsym) if s == e])
            Dm = np.linalg.norm(X[i][:, None] - tX[j][None], axis=-1)
            r, c = linear_sum_assignment(Dm)
            perm[i[r]] = j[c]
            worst = max(worst, float(Dm[r, c].max()))
        if worst < tol:
            return perm
    from .polar import match_atoms
    return match_atoms(sym, X, tsym, tX)[0]


def gasteiger(sym, per, total=0.0, n_iter=6):
    hyb = per["hyb"]
    par = []
    for i, e in enumerate(sym):
        key = (e, 0) if e in ("H", "F", "Cl", "Br", "I") else (e, hyb[i] if hyb[i] else 3)
        if key not in PEOE:
            key = next((k for k in PEOE if k[0] == e), None)
        par.append(PEOE[key] if key else (8.0, 9.0, 1.5))
    par = np.array(par)
    chi_plus = np.where(np.array(sym) == "H", 20.02, par.sum(1))
    q = np.zeros(len(sym))
    for it in range(n_iter):
        chi = par[:, 0] + par[:, 1] * q + par[:, 2] * q ** 2
        dq = np.zeros_like(q)
        for i, j in per["bonds"]:
            if chi[j] > chi[i]:
                t = (chi[j] - chi[i]) / chi_plus[i]
            else:
                t = (chi[j] - chi[i]) / chi_plus[j]
            dq[i] += t
            dq[j] -= t
        q += dq * 0.5 ** (it + 1)
    q += (total - q.sum()) / len(q)
    return q


def symmetrize(sym, per, q):
    from .ffcharges import equivalence_classes
    q = np.array(q, float)
    for cl in equivalence_classes(list(sym), [tuple(b) for b in per["bonds"]]):
        if len(cl) > 1:
            q[list(cl)] = q[list(cl)].mean()
    return q


# ---------------------------------------------------------------------------------------------- output
def atom_names(sym):
    return [f"{e}{i + 1}" for i, e in enumerate(sym)]


def write_itp(path, name, sym, per, terms, q, note=""):
    types = per["types"]
    names = atom_names(sym)
    L = [f"; Mobilis ff-build: {name}", f"; {note}" if note else ";",
         "; bonded terms from the optimized geometry, amber-type van der Waals, comb-rule 2, fudge 0.5/0.8333", "",
         "[ atomtypes ]", "; name  at.num  mass  charge ptype  sigma(nm)  epsilon(kJ/mol)"]
    from .mdsetup import MASS as M
    Z = {"H": 1, "B": 5, "C": 6, "N": 7, "O": 8, "F": 9, "Si": 14, "P": 15, "S": 16, "Cl": 17, "Br": 35, "I": 53}
    for t in sorted(set(types)):
        e = sym[types.index(t)]
        r, eps = LJ[t]
        sig = 2 * r * 2 ** (-1 / 6) / 10
        L.append(f"{t:<6s}{Z.get(e, 0):4d}{M[e]:10.4f}  0.0000  A  {sig:.6e}  {eps * KCAL:.6e}")
    L += ["", "[ moleculetype ]", f"{name}  3", "", "[ atoms ]",
          ";  nr  type  resnr  res  atom  cgnr  charge  mass"]
    for i, e in enumerate(sym):
        L.append(f"{i + 1:6d}  {types[i]:<5s}{1:5d}  {name[:5]:<5s} {names[i]:<6s}{i + 1:6d} {q[i]:10.6f} {M[e]:10.4f}")
    L += ["", "[ bonds ]", ";  ai  aj  funct  b0(nm)  kb(kJ/mol/nm2)"]
    L += [f"{i + 1:6d}{j + 1:6d}  1  {b0:.5f}  {kb:.1f}   ; {c}" for i, j, b0, kb, c in terms["bonds"]]
    L += ["", "[ pairs ]"] + [f"{i + 1:6d}{j + 1:6d}  1" for i, j in terms["pairs"]]
    L += ["", "[ angles ]", ";  ai  aj  ak  funct  theta0  k"]
    L += [f"{a + 1:6d}{b + 1:6d}{c + 1:6d}  1  {th:8.3f}  {k:8.3f}" for a, b, c, th, k in terms["angles"]]
    L += ["", "[ dihedrals ]", "; proper, funct 9: phase  k(kJ/mol)  n"]
    L += [f"{i + 1:6d}{j + 1:6d}{k + 1:6d}{l + 1:6d}  9  {ph:6.1f}  {kk:8.4f}  {n}"
          for i, j, k, l, ph, kk, n in terms["dihedrals"]]
    L += ["", "[ dihedrals ]", "; improper, funct 4 (centre third)"]
    L += [f"{a + 1:6d}{b + 1:6d}{c + 1:6d}{d + 1:6d}  4  {ph:6.1f}  {kk:8.4f}  {n}"
          for a, b, c, d, ph, kk, n in terms["impropers"]]
    with open(path, "w", encoding="utf-8") as fh:
        fh.write("\n".join(L) + "\n")


def write_gro(path, name, sym, X):
    names = atom_names(sym)
    X = np.asarray(X, float) / 10
    X = X - X.min(0) + 0.5
    box = X.max(0) + 0.5
    L = [f"{name} (Mobilis ff-build)", f"{len(sym):5d}"]
    for i, x in enumerate(X):
        L.append(f"{1:5d}{name[:5]:<5s}{names[i]:>5s}{(i + 1) % 100000:5d}{x[0]:8.3f}{x[1]:8.3f}{x[2]:8.3f}")
    L.append(f"{box[0]:10.5f}{box[1]:10.5f}{box[2]:10.5f}")
    with open(path, "w") as fh:
        fh.write("\n".join(L) + "\n")


def build(structure, name=None, charges=None, kind="auto", scale=1.0, total=0.0, outdir=".", symmetrize_q=True):
    from .bench import molecule_from_file
    sym, X = molecule_from_file(structure)
    sym = [s.capitalize() for s in sym]
    X = np.asarray(X, float)
    miss = sorted({e for e in sym if e not in MASS})
    if miss:
        raise ValueError(f"no mass for {miss}")
    name = (name or os.path.splitext(os.path.basename(structure))[0]).replace(" ", "_")[:8] or "MOL"
    per = perceive(sym, X)
    terms = build_terms(sym, X, per)
    if charges:
        from . import ffcharges as FC
        csym, cX, cq, lab, _ = FC.read_charge_source(charges, kind)
        if len(cq) != len(sym):
            raise ValueError(f"{charges}: {len(cq)} charges for {len(sym)} atoms")
        perm = match_table(sym, X, csym, cX)
        q = np.asarray(cq, float)[perm] * scale
        q += (total - q.sum()) / len(q)
        qsrc = f"{lab} charges from {os.path.basename(charges)}"
    else:
        q = gasteiger(sym, per, total)
        qsrc = "Gasteiger–Marsili charges (fast estimate; use --charges with an ESP output for production)"
    if symmetrize_q:
        q = symmetrize(sym, per, q)
    os.makedirs(outdir, exist_ok=True)
    itp = os.path.join(outdir, f"{name}.itp")
    gro = os.path.join(outdir, f"{name}.gro")
    write_itp(itp, name, sym, per, terms, q, qsrc)
    write_gro(gro, name, sym, X)
    from .ffcharges import dipole_D
    cnt = {}
    for t in per["types"]:
        cnt[t] = cnt.get(t, 0) + 1
    rot = sorted({(min(j, k), max(j, k)) for _, j, k, _, ph, kk, n in terms["dihedrals"]
                  if not any(k in r for r in per["ring_of"].get(j, []))})
    soft = [(j + 1, k + 1, per["types"][j], per["types"][k]) for j, k in rot
            if len(per["nb"][j]) > 1 and len(per["nb"][k]) > 1
            and not ("H" in (sym[j], sym[k]))]
    info = {"name": name, "atoms": len(sym), "itp": itp, "gro": gro, "types": cnt,
            "bonds": len(terms["bonds"]), "angles": len(terms["angles"]), "dihedrals": len(terms["dihedrals"]),
            "impropers": len(terms["impropers"]), "pairs": len(terms["pairs"]), "aromatic_atoms": len(per["arom_atoms"]),
            "charges": qsrc, "total_charge": float(q.sum()), "dipole_D": float(np.linalg.norm(dipole_D(q, X))),
            "torsions_to_fit": [{"bond": [a, b], "types": [ta, tb]} for a, b, ta, tb in soft]}
    with open(os.path.join(outdir, f"{name}_ffbuild.json"), "w") as fh:
        json.dump(info, fh, indent=1)
    return info
