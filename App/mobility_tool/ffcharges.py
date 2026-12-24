# -*- coding: utf-8 -*-
"""Force-field charges from a quantum-chemical calculation, written into an existing itp.

Sources: Gaussian output (ESP fit pop=mk / chelpg, CM5 from pop=hirshfeld, Mulliken), or a table / xyz-like file with
element x y z q per atom (output of an atomic-charge partitioning program, e.g. DDEC6 net atomic charges). The atoms
are matched to the itp by bond-graph isomorphism (elements and bonds), so the order of the calculation does not
matter. Symmetry-equivalent atoms (same element and the same environment after iterative refinement of the graph)
get the average charge; a uniform shift makes the total an integer (or --total); --scale multiplies all charges
(e.g. 1.2 for gas-phase CM5 in condensed phases, or < 1 for ESP charges of polarizable environments).
The dipole of the new charges at the QM geometry is compared with the QM dipole."""
import re
from pathlib import Path

import numpy as np

E_A_TO_D = 4.80320


def read_charge_source(path, kind="auto"):
    """(symbols, X / Å, q, label, QM dipole / D or None)."""
    from .gaussian_io import read_geometry
    p = Path(path)
    text = p.read_text(encoding="utf-8", errors="replace")
    if "Gaussian" in text[:5000] or "SCF Done" in text:
        atoms = read_geometry(path)
        sym = [a[0] for a in atoms]
        X = np.array([a[1:] for a in atoms], float)
        q, lab = _gaussian_charges(text, kind)
        if len(q) != len(sym):
            raise ValueError(f"{p.name}: {len(q)} charges for {len(sym)} atoms")
        dip = None
        m = list(re.finditer(r"Dipole moment \(field-independent basis, Debye\):\s*\n\s*X=\s*(\S+)\s+Y=\s*(\S+)\s+Z=\s*(\S+)",
                             text))
        if m:
            dip = np.array([float(m[-1].group(i)) for i in (1, 2, 3)])
        return sym, X, q, lab, dip
    sym, X, q = [], [], []
    for ln in text.splitlines():
        t = ln.replace(",", " ").split()
        if len(t) >= 5 and re.match(r"^[A-Za-z]{1,2}$", t[0]):
            try:
                vals = [float(v) for v in t[1:5]]
            except ValueError:
                continue
            sym.append(t[0].capitalize()); X.append(vals[:3]); q.append(vals[3])
    if len(sym) < 2:
        raise ValueError(f"{p.name}: no 'element x y z q' lines and not a Gaussian output")
    return sym, np.array(X), np.array(q), "table", None


def _gaussian_charges(text, kind):
    order = {"auto": ("esp", "cm5", "mulliken"), "esp": ("esp",), "cm5": ("cm5",), "mulliken": ("mulliken",)}[kind]
    for k in order:
        if k == "esp":
            heads = ("ESP charges:", "Charges from ESP fit")
        elif k == "mulliken":
            heads = ("Mulliken charges:", "Mulliken atomic charges:")
        else:
            heads = ("Hirshfeld charges, spin densities, dipoles, and CM5 charges",)
        for h in heads:
            idx = [m.end() for m in re.finditer(re.escape(h), text)]
            if not idx:
                continue
            q = []
            lines = text[idx[-1]:].splitlines()[1:]
            for ln in lines:
                t = ln.split()
                if k == "cm5":
                    if len(t) >= 8 and t[0].isdigit():
                        q.append(float(t[7]))
                    elif t and t[0] == "Q-H":
                        continue
                    elif q:
                        break
                elif len(t) >= 3 and t[0].isdigit():
                    q.append(float(t[2]))
                elif q:
                    break
            if q:
                return np.array(q), k.upper() if k != "mulliken" else "Mulliken"
    raise ValueError(f"no {kind} charges in the Gaussian output (pop=mk for ESP, pop=hirshfeld for CM5)")


def equivalence_classes(elements, bonds, n_iter=None):
    """Atoms with the same element and the same bonded environment (iterative label refinement of the graph)."""
    n = len(elements)
    nb = [[] for _ in range(n)]
    for i, j in bonds:
        nb[i].append(j); nb[j].append(i)
    lab = list(elements)
    for _ in range(n_iter or n):
        new = [lab[i] + "|" + ",".join(sorted(lab[j] for j in nb[i])) for i in range(n)]
        uniq = {s: k for k, s in enumerate(sorted(set(new)))}
        new = [str(uniq[s]) for s in new]
        if len(set(new)) == len(set(lab)):
            lab = new
            break
        lab = new
    cls = {}
    for i, s in enumerate(lab):
        cls.setdefault(s, []).append(i)
    return list(cls.values())


def assign(itp, sym, X, q, symmetrize=True, scale=1.0, total=None):
    """Charges in itp order. Returns (q_itp, info)."""
    from .mdsetup import match_order
    perm = match_order(itp, sym, X)                   # source atom perm[k] ↔ itp atom k
    qi = np.asarray(q, float)[perm] * scale
    Xi = np.asarray(X, float)[perm]
    classes = equivalence_classes(itp["elements"], itp["bonds"]) if symmetrize else [[k] for k in range(len(qi))]
    spread = 0.0
    for c in classes:
        if len(c) > 1:
            spread = max(spread, float(np.ptp(qi[c])))
            qi[c] = qi[c].mean()
    tgt = round(float(qi.sum())) if total is None else float(total)
    shift = (tgt - qi.sum()) / len(qi)
    qi = qi + shift
    qi = np.round(qi, 6)
    qi[np.argmax(np.abs(qi))] += tgt - qi.sum()        # exact total after rounding
    return qi, {"classes": sum(1 for c in classes if len(c) > 1), "max_spread": spread, "shift": float(shift),
                "total": float(qi.sum()), "X_itp": Xi}


def dipole_D(q, X):
    c = X.mean(0)
    return np.asarray(q) @ (X - c) * E_A_TO_D


def write_itp(src, dst, q):
    """Copy the itp, replacing the charge column of [ atoms ] (comments after ';' are kept)."""
    out, sec, k = [], None, 0
    for raw in Path(src).read_text(encoding="utf-8", errors="ignore").splitlines():
        line, _, com = raw.partition(";")
        m = re.match(r"\s*\[\s*(\w+)\s*\]", line)
        if m:
            sec = m.group(1).lower()
        t = line.split()
        if sec == "atoms" and not m and len(t) >= 7 and not line.strip().startswith("#"):
            t[6] = f"{q[k]:.6f}"
            k += 1
            raw = (f"{t[0]:>6s} {t[1]:>10s} {t[2]:>6s} {t[3]:>6s} {t[4]:>6s} {t[5]:>6s} {t[6]:>11s} "
                   + " ".join(f"{x:>10s}" for x in t[7:])).rstrip() + (f" ;{com}" if com else "")
        out.append(raw)
    if k != len(q):
        raise ValueError(f"{Path(src).name}: {k} atoms with a charge column, {len(q)} charges")
    Path(dst).write_text("\n".join(out) + "\n", encoding="utf-8")
