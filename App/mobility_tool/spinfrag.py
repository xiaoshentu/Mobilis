# -*- coding: utf-8 -*-
"""Where the extra charge of an ion sits: spin populations summed over fragments.

Source: an open-shell fchk (Löwdin and Mulliken populations of the spin density) or an output with printed atomic
spin populations. The spin density of a doublet integrates to 1, so the fragment sum is the share of the unpaired
electron; negative populations (spin polarization) can make single shares slightly larger than 1 or negative.

Fragments: NAME=atoms, or automatic. Automatic: bonds between rings (edges outside every ring) are cut; the ring system
with boron, else the largest one, is the core, each group of atoms attached to it a substituent (groups with fewer than
five heavy atoms stay with the core). In addition the molecule is cut in two halves across its long axis, which shows
a one-sided ion also when the whole molecule is one fused core.

    localization index  N_eff = (Σ|s|)² / Σ s²   over the fragments (1: on one fragment)
"""
import re

import numpy as np

from ._mrtadf_text import msg

_R = {"H": 0.31, "B": 0.84, "C": 0.76, "N": 0.71, "O": 0.66, "F": 0.57, "Si": 1.11, "P": 1.07, "S": 1.05, "Cl": 1.02,
      "Se": 1.20, "Br": 1.20, "I": 1.39, "Ir": 1.41, "Pt": 1.36}


def _table(text, heads):
    """Last table 'n Sym [:] charge spin' after one of the header lines."""
    for head in heads:
        k = text.upper().rfind(head)
        if k < 0:
            continue
        sym, spin = [], []
        for ln in text[k:].splitlines()[1:]:
            m = re.match(r"\s*\d+\s+([A-Z][a-z]?)\s*:?\s+(-?\d+\.\d+)\s+(-?\d+\.\d+)\s*$", ln)
            if m:
                sym.append(m.group(1))
                spin.append(float(m.group(3)))
            elif spin:
                break
        if spin:
            return sym, np.array(spin)
    return None


def read_spins(path):
    """(symbols, coordinates Å, {"loewdin": spins, "mulliken": spins}, multiplicity)."""
    if str(path).lower().endswith((".fchk", ".fch")):
        from .wavefunction import Wavefunction
        w = Wavefunction(path)
        if w.mult == 1 and not w.open_shell:
            raise ValueError(msg("s_closed", path=path))
        S = w.overlap()
        Pa, Pb = w.densities()
        D = Pa - Pb
        n = len(w.Z)
        mul, low = np.zeros(n), np.zeros(n)
        np.add.at(mul, w.atom_of_bf, np.einsum("ij,ji->i", D, S))
        v, U = np.linalg.eigh(0.5 * (S + S.T))
        X = (U * np.sqrt(np.clip(v, 0, None))) @ U.T
        np.add.at(low, w.atom_of_bf, np.einsum("ij,ji->i", X @ D, X))
        return w.symbols, w.coords * 0.529177210903, {"loewdin": low, "mulliken": mul}, w.mult
    text = open(path, encoding="utf-8", errors="ignore").read()
    pops = {}
    t = _table(text, ["LOEWDIN ATOMIC CHARGES AND SPIN POPULATIONS", "LOEWDIN ATOMIC CHARGES AND SPIN DENSITIES"])
    if t:
        pops["loewdin"] = t[1]
    u = _table(text, ["MULLIKEN ATOMIC CHARGES AND SPIN POPULATIONS", "MULLIKEN CHARGES AND SPIN DENSITIES:",
                      "MULLIKEN ATOMIC CHARGES AND SPIN DENSITIES"])
    if u:
        pops["mulliken"] = u[1]
    if not pops:
        raise ValueError(msg("s_none", path=path))
    sym = (t or u)[0]
    k = text.rfind("CARTESIAN COORDINATES (ANGSTROEM)")
    if k >= 0:
        xyz = []
        for ln in text[k:].splitlines()[2:]:
            p = ln.split()
            if len(p) != 4:
                break
            xyz.append([float(x) for x in p[1:]])
    else:
        from .gaussian_io import read_geometry
        xyz = [a[1:4] for a in read_geometry(path)]
    m = re.findall(r"Multiplicity\s*(?:Mult\s*\.*|=)\s*(\d+)", text)
    if len(xyz) != len(sym):
        raise ValueError(msg("s_geom", path=path))
    return sym, np.array(xyz, float), pops, int(m[-1]) if m else 2


def _graph(sym, X):
    r = np.array([_R.get(s, 1.2) for s in sym])
    d = np.linalg.norm(X[:, None] - X[None], axis=-1)
    A = (d < 1.25 * (r[:, None] + r[None])) & (d > 0.1)
    return [list(np.nonzero(a)[0]) for a in A]


def _bridges(nb):
    """Edges that belong to no ring (iterative depth-first search)."""
    n = len(nb)
    num, low, out, t = [-1] * n, [0] * n, set(), 0
    for s in range(n):
        if num[s] >= 0:
            continue
        stack = [(s, -1, iter(nb[s]))]
        num[s] = low[s] = t
        t += 1
        while stack:
            v, par, it = stack[-1]
            for w in it:
                if w == par:
                    continue
                if num[w] < 0:
                    num[w] = low[w] = t
                    t += 1
                    stack.append((w, v, iter(nb[w])))
                    break
                low[v] = min(low[v], num[w])
            else:
                stack.pop()
                if par >= 0:
                    low[par] = min(low[par], low[v])
                    if low[v] > num[par]:
                        out.add((min(v, par), max(v, par)))
    return out


def _components(nodes, nb, cut=()):
    seen, out = set(), []
    nodes = set(nodes)
    for s in sorted(nodes):
        if s in seen:
            continue
        comp, todo = [], [s]
        seen.add(s)
        while todo:
            v = todo.pop()
            comp.append(v)
            for w in nb[v]:
                if w in nodes and w not in seen and (min(v, w), max(v, w)) not in cut:
                    seen.add(w)
                    todo.append(w)
        out.append(sorted(comp))
    return out


def auto_fragments(sym, X, min_heavy=5):
    """{"core": atoms, "R1": atoms, …} (0-based)."""
    nb = _graph(sym, X)
    rings = _components(range(len(sym)), nb, _bridges(nb))
    mid = X.mean(0)
    score = lambda c: (any(sym[i] == "B" for i in c), sum(sym[i] != "H" for i in c),  # noqa: E731
                       -round(float(np.linalg.norm(X[c].mean(0) - mid)), 3))
    core = set(max(rings, key=score))
    rest = _components([i for i in range(len(sym)) if i not in core], nb)
    big = []
    for c in rest:
        if sum(sym[i] != "H" for i in c) < min_heavy:
            core |= set(c)
        else:
            big.append(c)
    x = _long_axis(X)
    big.sort(key=lambda c: x[c].mean())
    return {"core": sorted(core), **{f"R{k}": c for k, c in enumerate(big, 1)}}


def _long_axis(X):
    Y = X - X.mean(0)
    return Y @ np.linalg.svd(Y, full_matrices=False)[2][0]


def analyse(path, frag=None):
    sym, X, pops, mult = read_spins(path)
    if frag:
        from .ctnumber import parse_fragments
        F = parse_fragments(frag, len(sym))
    else:
        F = auto_fragments(sym, X)
    x = _long_axis(X)
    half = {"half A": [i for i in range(len(sym)) if x[i] < 0], "half B": [i for i in range(len(sym)) if x[i] >= 0]}
    out = {"path": str(path), "multiplicity": mult, "n_atoms": len(sym),
           "fragments": {k: [i + 1 for i in v] for k, v in F.items()}, "populations": {}}
    for scheme, s in pops.items():
        tot = float(s.sum())
        ns = float(max(mult - 1, 1))
        share = {k: float(s[v].sum()) / ns for k, v in F.items()}
        halves = {k: float(s[v].sum()) / ns for k, v in half.items()}
        a = np.abs(list(share.values()))
        top = np.argsort(-np.abs(s))[:8]
        out["populations"][scheme] = {"total": tot, "share": share, "halves": halves,
                                      "N_eff": float(a.sum() ** 2 / (a ** 2).sum()) if a.any() else None,
                                      "top_atoms": [[f"{sym[i]}{i + 1}", float(s[i])] for i in top]}
    return out


def fig_shares(rows, path):
    """rows: [(label, analyse result)]: stacked shares per ion."""
    import matplotlib
    from matplotlib.figure import Figure
    from .dhmethods import COLORS, INK, rc, save
    names = list(dict.fromkeys(k for _, r in rows for k in r["fragments"]))
    with matplotlib.rc_context(rc()):
        fig = Figure(figsize=(max(3.2, 0.62 * len(rows) + 1.6), 3.0))
        ax = fig.subplots()
        for k, (lab, r) in enumerate(rows):
            p = r["populations"].get("loewdin") or r["populations"]["mulliken"]
            up = dn = 0.0
            for j, n in enumerate(names):
                v = p["share"].get(n, 0.0)
                b = up if v >= 0 else dn
                ax.bar(k, v, 0.58, bottom=b, color=COLORS[j % len(COLORS)], edgecolor="white", lw=0.8,
                       label=n if k == 0 else None)
                if abs(v) >= 0.08:
                    ax.text(k, b + v / 2, f"{v:.2f}", ha="center", va="center", fontsize=7,
                            color=INK if j % len(COLORS) == 3 else "white")
                up, dn = (up + v, dn) if v >= 0 else (up, dn + v)
        ax.axhline(0, color=INK, lw=0.8)
        ax.set_xlim(-0.8, max(len(rows), 3) - 0.2)
        ax.set_xticks(range(len(rows)), [x for x, _ in rows], rotation=30, ha="right")
        ax.tick_params(axis="x", length=0)
        ax.set_ylabel("Share of the unpaired electron")
        ax.legend(frameon=False, fontsize=7, loc="upper left", bbox_to_anchor=(1.0, 1.0))
        return save(fig, path)
