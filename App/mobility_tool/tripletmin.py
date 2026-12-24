# -*- coding: utf-8 -*-
"""Which of two triplet minima is T1? One minimum comes from an unrestricted (UKS) optimization of the triplet ground
state, the other from a TD optimization of triplet root n. They can be different states (local triplet, H→L
triplet), and their total energies belong to different methods: UKS(T1) and TD energies must not be subtracted.

Decision: single points of one method at both geometries (--sp: same functional, with ground-state energy and triplets),
E_T(g) = [E0(g) − E0(ref)] + ω_T1(g). The lower geometry holds the adiabatic T1 of that method. Without the single
points the geometries and characters are compared and no energy decision is made.

Also reported: RMSD of the two structures (after superposition; heavy atoms and all atoms), the character of the
followed root at every step of the TD optimization and its overlap with the first step, ⟨S²⟩ of the UKS triplet, and
whether the optimizations converged."""
import re

import numpy as np

from . import statetrack as ST
from ._mrtadf_text import msg
from .dhmethods import label, pick_hl, read_set
from .orcaio import HARTREE_EV


def _opt(path):
    """Last geometry, SCF energy, ⟨S²⟩ and convergence of an optimization output."""
    t = open(path, encoding="utf-8", errors="ignore").read()
    orca = "O   R   C   A" in t[:20000]
    if orca:
        k = t.rfind("CARTESIAN COORDINATES (ANGSTROEM)")
        atoms = []
        for ln in t[k:].splitlines()[2:]:
            p = ln.split()
            if len(p) != 4:
                break
            atoms.append((p[0], *(float(x) for x in p[1:])))
        e = re.findall(r"FINAL SINGLE POINT ENERGY\s+(-?[\d.]+)", t)
        s2 = re.findall(r"Expectation value of <S\*\*2>\s*:\s*([\d.]+)", t)
        conv = "THE OPTIMIZATION HAS CONVERGED" in t
        ne = len(e)
    else:
        from .gaussian_io import read_log_geometry
        atoms = read_log_geometry(path)
        e = re.findall(r"SCF Done:\s+E\(\S+\)\s*=\s*(-?[\d.]+)", t)
        s2 = re.findall(r"S\*\*2 before annihilation\s+([\d.]+)", t)
        conv = "Stationary point found" in t
        ne = len(e)
    return {"path": str(path), "atoms": [tuple(a[:4]) for a in atoms], "E_Eh": float(e[-1]) if e else None,
            "S2": float(s2[-1]) if s2 else None, "converged": conv, "steps": ne}


def rmsd(a, b):
    """(heavy atoms, all atoms) in Å after superposition on the respective set."""
    if [x[0] for x in a] != [x[0] for x in b]:
        raise ValueError(msg("m_atoms"))
    A, B = np.array([x[1:4] for x in a], float), np.array([x[1:4] for x in b], float)
    out = []
    for sel in ([i for i, x in enumerate(a) if x[0] != "H"], list(range(len(a)))):
        P, Q = A[sel] - A[sel].mean(0), B[sel] - B[sel].mean(0)
        U, _, V = np.linalg.svd(Q.T @ P)
        U[:, -1] *= np.sign(np.linalg.det(U @ V))
        out.append(float(np.sqrt(((Q @ (U @ V) - P) ** 2).sum(1).mean())))
    return tuple(out)


def track_steps(path):
    """Character of the followed root at every step of a TD optimization, with the overlap with the first step."""
    try:
        steps = ST.read_steps(path)
    except ValueError:
        return []
    out = []
    ref = None
    for k, s in enumerate(steps):
        n = s["followed"] or (out[-1]["root"] if out else 1)
        st = s["states"][min(n, len(s["states"])) - 1]
        ref = ref or st
        out.append({"step": k, "root": n, "E_eV": st["E_eV"], "label": ST.label(st, s["n_alpha"]),
                    "overlap_first": ST.overlap(ref, st)})
    return out


def compare(name, uks, td, sp_uks="", sp_td=""):
    a, b = _opt(uks), _opt(td)
    h, al = rmsd(a["atoms"], b["atoms"])
    tr = track_steps(td)
    out = {"molecule": name, "uks": {k: v for k, v in a.items() if k != "atoms"},
           "td": {k: v for k, v in b.items() if k != "atoms"}, "rmsd_heavy_A": h, "rmsd_all_A": al, "track": tr,
           "warnings": []}
    for key, x in (("UKS", a), ("TD", b)):
        if not x["converged"]:
            out["warnings"].append(msg("m_conv", which=key))
    if a["S2"] is not None and abs(a["S2"] - 2.0) > 0.1:
        out["warnings"].append(msg("m_s2", s2=f"{a['S2']:.2f}"))
    if tr and min(x["overlap_first"] for x in tr) < 0.5:
        k = next(x["step"] for x in tr if x["overlap_first"] < 0.5)
        out["warnings"].append(msg("m_flip", step=k))
    if sp_uks and sp_td:
        s = {"uks": read_set(sp_uks), "td": read_set(sp_td)}
        if any(x["E0_Eh"] is None or not x["T"] for x in s.values()):
            raise ValueError(msg("m_sp"))
        e0 = min(x["E0_Eh"] for x in s.values())
        pts = {}
        for g, x in s.items():
            de = (x["E0_Eh"] - e0) * HARTREE_EV
            hl, note = pick_hl(x["T"])
            pts[g] = {"dE0": de, "T1": de + x["T"][0]["E"], "label": x["T"][0]["label"], "wHL": x["T"][0]["wHL"],
                      "levels": [[t["n"], de + t["E"], t["label"]] for t in x["T"][:4]],
                      "HL": None if hl is None else {"state": f"T{hl['n']}", "E": de + hl["E"], "note": note}}
        out["points"] = pts
        d = pts["td"]["T1"] - pts["uks"]["T1"]
        out["dE_td_minus_uks_eV"] = d
        out["lower"] = "uks" if d >= 0 else "td"
        out["same_minimum"] = bool(h < 0.02 and abs(d) < 0.01)
        if s["uks"]["source"] != s["td"]["source"]:
            out["warnings"].append(msg("m_mixed"))
        if abs(d) < 0.02 and not out["same_minimum"]:
            out["warnings"].append(msg("m_close", d=f"{1000 * abs(d):.0f}"))
    return out


def fig_minima(rows, path):
    """Schematic double well per molecule: local triplet left, H→L triplet right, energy difference from the single
    points. Depths are computed, the curves are drawn."""
    import matplotlib
    from matplotlib.figure import Figure
    from .dhmethods import COLORS, INK, SOFT, rc, save
    rows = [r for r in rows if "points" in r]
    if not rows:
        return None
    with matplotlib.rc_context(rc()):
        fig = Figure(figsize=(2.5 * len(rows), 2.7))
        axs = np.atleast_1d(fig.subplots(1, len(rows), squeeze=False)).ravel()
        for ax, r in zip(axs, rows):
            p = r["points"]
            w = {g: p[g]["wHL"] or 0.0 for g in p}
            right = max(w, key=w.get)
            left = "td" if right == "uks" else "uks"
            e0 = min(p[left]["T1"], p[right]["T1"])
            E = [p[left]["T1"] - e0, p[right]["T1"] - e0]
            top = max(E) + 0.30
            x = np.linspace(-1.8, 1.8, 400)
            for c, e, col in ((-0.85, E[0], COLORS[1]), (0.85, E[1], COLORS[0])):
                y = e + 0.55 * (x - c) ** 2
                m = y <= top
                ax.plot(x[m], y[m], color=col, lw=2)
            for c, e, g, ha in ((-0.85, E[0], left, "center"), (0.85, E[1], right, "center")):
                ax.text(c, -0.03, f"{p[g]['label']}\n{'UKS' if g == 'uks' else 'TD'} geometry\n{e:+.2f} eV", ha=ha, va="top",
                        fontsize=6.5, color=INK)
            hi = int(np.argmax(E))
            xa = (-0.85, 0.85)[hi]
            lo = E[1 - hi]
            ax.plot([-0.85 if hi else 0.85, xa], [lo, lo], color=SOFT, lw=0.7, ls=":")
            if E[hi] - lo > 0.005:
                ax.annotate("", (xa, E[hi]), (xa, lo), arrowprops=dict(arrowstyle="<->", lw=0.8, color=INK, shrinkA=0,
                                                                     shrinkB=0))
            ax.set_ylim(-0.24, top)
            ax.set_yticks([v for v in np.arange(0, top, 0.1)])
            ax.spines["left"].set_bounds(0, top)
            ax.set_title(r["molecule"], fontsize=9)
            ax.set_xticks([])
            for s in ("top", "right", "bottom"):
                ax.spines[s].set_visible(False)
        axs[0].set_ylabel("Relative energy / eV")
        fig.text(0.5, 0.0, "curves schematic, minima computed", ha="center", va="top", fontsize=6.5, color=SOFT)
        fig.tight_layout()
        return save(fig, path)
