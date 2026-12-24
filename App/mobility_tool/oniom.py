"""QM/MM (ONIOM) clusters cut from the crystal: the molecule in its crystal environment.

build_cluster(cif)  central molecule + every molecule with an atom within `radius` of it (whole molecules, in the
                    atom order of the reference monomer, so that per-atom charges of the monomer apply to all)
write_gjf(...)      Gaussian ONIOM input: high layer = central molecule (QM), low layer = environment (UFF, frozen);
                    with per-atom charges (e.g. RESP from Multiwfn) the QM region is electrostatically embedded
                    (ONIOM(QM:UFF)=EmbedCharge), otherwise mechanical embedding.

After opt + freq of S0, S1 and T1 in the cluster, Pair.from_fchk(..., atoms=range(n_qm)) takes the QM block of
the Hessian (environment fixed), so tvcf / tadf / spectrum give the rates and spectra in the crystal.
"""
import os

import numpy as np

from .gaussian_io import COVALENT_RADII


def uff_types(symbols, coords):
    """UFF atom types from connectivity (organic emitters: B, C, N, O, S, F, Cl, Br, H)."""
    x = np.asarray(coords, float)
    rad = np.array([COVALENT_RADII.get(s, 1.5) for s in symbols])
    d = np.linalg.norm(x[:, None] - x[None], axis=-1)
    bond = (d < 1.2 * (rad[:, None] + rad[None])) & (d > 0.1)
    nb = bond.sum(1)
    out = []
    for i, s in enumerate(symbols):
        k = int(nb[i])
        nbr = [symbols[j] for j in np.where(bond[i])[0]]
        if s == "H":
            t = "H_"
        elif s == "C":
            t = {4: "C_3", 3: "C_R", 2: "C_1"}.get(k, "C_R")
        elif s == "N":
            t = {1: "N_1", 2: "N_R", 3: "N_R", 4: "N_3"}.get(k, "N_R")
        elif s == "B":
            t = "B_2" if k <= 3 else "B_3"
        elif s == "O":
            t = "O_2" if k == 1 else ("O_R" if any(n == "C" for n in nbr) and k == 2 else "O_3")
        elif s == "S":
            t = "S_3+6" if k >= 4 else ("S_3+4" if k == 3 else "S_3+2")
        elif s in ("F", "Cl", "Br", "I"):
            t = s + "_"
        elif s == "Si":
            t = "Si3"
        elif s == "P":
            t = "P_3+3"
        else:
            t = s + ("_" if len(s) == 1 else "")
        out.append(t)
    return out


def build_cluster(ceds, radius=8.0, ref=0):
    """[(symbols, coords)] with the central molecule first; molecules from the CEDS frames (reference atom order)."""
    lat = np.asarray(ceds.crys["lattice"], float)
    Y = np.asarray(ceds.Y, float)
    frames = [(np.asarray(ax, float), np.asarray(c, float)) for ax, c in ceds.frames]
    ax0, c0 = frames[ref]
    X0 = c0 + Y @ ax0.T
    rmax = np.linalg.norm(Y, axis=1).max()
    reach = radius + 2 * rmax
    nmax = [int(np.ceil(reach / np.linalg.norm(lat[k]))) + 1 for k in range(3)]
    mols = [X0]
    for m, (ax, c) in enumerate(frames):
        for a in range(-nmax[0], nmax[0] + 1):
            for b in range(-nmax[1], nmax[1] + 1):
                for cc in range(-nmax[2], nmax[2] + 1):
                    if m == ref and a == b == cc == 0:
                        continue
                    t = a * lat[0] + b * lat[1] + cc * lat[2]
                    if np.linalg.norm(c + t - c0) > reach:
                        continue
                    X = c + t + Y @ ax.T
                    dmin = np.linalg.norm(X[:, None] - X0[None], axis=-1).min()
                    if dmin <= radius:
                        mols.append(X)
    return [(list(ceds.sym), X) for X in mols]


def write_gjf(path, cluster, route=None, charges=None, nproc=16, mem="48GB", title="ONIOM cluster",
              charge=0, mult=1, chk=None):
    """ONIOM input: central molecule high layer (not frozen), environment low layer, frozen (−1)."""
    emb = charges is not None
    route = route or ("#p opt freq td(nstates=5,root=1) oniom(b3lyp/6-31g(d):uff)" + ("=embedcharge" if emb else "")
                      + " nosymm")
    q = np.zeros(len(cluster[0][0])) if charges is None else np.asarray(charges, float)
    if len(q) != len(cluster[0][0]):
        raise ValueError(f"{len(q)} charges for a molecule of {len(cluster[0][0])} atoms")
    name = os.path.splitext(os.path.basename(path))[0]
    lines = [f"%chk={chk or name}.chk", f"%nprocshared={nproc}", f"%mem={mem}", route, "", title, ""]
    # charge / multiplicity: real system, high layer model system (both the same for a neutral environment)
    lines.append(f"{charge} {mult} {charge} {mult}")
    for k, (sym, X) in enumerate(cluster):
        types = uff_types(sym, X)
        for s, t, qq, (x, y, z) in zip(sym, types, q, X):
            layer, frz = ("H", 0) if k == 0 else ("L", -1)
            lines.append(f" {s}-{t}-{qq:.4f} {frz:3d} {x:13.6f} {y:13.6f} {z:13.6f} {layer}")
    os.makedirs(os.path.dirname(os.path.abspath(path)), exist_ok=True)
    with open(path, "w", newline="\r\n") as fh:
        fh.write("\n".join(lines) + "\n\n")
    return {"n_qm": len(cluster[0][0]), "n_mol": len(cluster), "n_atoms": sum(len(s) for s, _ in cluster),
            "embedding": "electrostatic" if emb else "mechanical"}


def read_charges(path, n=None):
    """Per-atom charges: Multiwfn .chg (element x y z q), or one number (or 'element q') per line."""
    out = []
    for line in open(path, encoding="utf-8", errors="ignore"):
        p = line.split()
        if not p:
            continue
        try:
            out.append(float(p[-1]))
        except ValueError:
            continue
    if n is not None and len(out) != n:
        raise ValueError(f"{path}: {len(out)} charges, the molecule has {n} atoms")
    return out
