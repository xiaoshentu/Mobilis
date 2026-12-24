# -*- coding: utf-8 -*-
"""Four-panel figure of the charge-carrier properties of a series from one table: reorganization energies, ionization
energy and electron affinity, one-sidedness of the ions, polarizability. Missing columns leave their panel out."""
import csv
import os

import numpy as np

from ._mrtadf_text import msg

COLS = ("molecule", "lambda_h_eV", "lambda_e_eV", "IP_eV", "EA_eV", "cation_side1", "cation_side2", "anion_side1",
        "anion_side2", "alpha_A3")


def template(path):
    if os.path.exists(path):
        raise ValueError(msg("cp_exists", path=path))
    with open(path, "w", newline="", encoding="utf-8-sig") as fh:
        csv.writer(fh).writerow(COLS)
    return path


def read(path):
    with open(path, encoding="utf-8-sig", newline="") as fh:
        rows = [r for r in csv.DictReader(fh) if (r.get("molecule") or "").strip()]
    if not rows:
        raise ValueError(msg("cp_empty", cols=", ".join(COLS)))
    out = []
    for r in rows:
        x = {"molecule": r["molecule"].strip()}
        for c in COLS[1:]:
            v = (r.get(c) or "").strip()
            x[c] = float(v) if v else np.nan
        out.append(x)
    return out


def figure(rows, path):
    import matplotlib
    from matplotlib.figure import Figure
    from .dhmethods import COLORS, INK, rc, save
    names = [r["molecule"] for r in rows]
    x = np.arange(len(rows))
    has = lambda *c: any(np.isfinite(r[k]) for r in rows for k in c)  # noqa: E731
    col = lambda c: np.array([r[c] for r in rows], float)  # noqa: E731
    panels = [p for p, c in (("lam", ("lambda_h_eV", "lambda_e_eV")), ("ip", ("IP_eV", "EA_eV")),
                             ("ion", COLS[5:9]), ("alpha", ("alpha_A3",))) if has(*c)]
    if not panels:
        raise ValueError(msg("cp_empty", cols=", ".join(COLS)))
    nc = 2 if len(panels) > 1 else 1
    nr = -(-len(panels) // nc)
    with matplotlib.rc_context(rc()):
        fig = Figure(figsize=(max(3.2, 0.36 * len(rows) + 1.4) * nc, 2.6 * nr))
        axs = np.atleast_1d(fig.subplots(nr, nc, squeeze=False)).ravel()
        leg = dict(frameon=False, fontsize=7, ncol=2, loc="lower center", bbox_to_anchor=(0.5, 1.0))
        for k, (ax, p) in enumerate(zip(axs, panels)):
            if p == "lam":
                ax.bar(x - 0.19, 1000 * col("lambda_h_eV"), 0.35, color=COLORS[0], label="hole")
                ax.bar(x + 0.19, 1000 * col("lambda_e_eV"), 0.35, color=COLORS[1], label="electron")
                ax.set_ylabel("λ / meV")
                ax.legend(**leg)
            elif p == "ip":
                for c, cl, lb in (("IP_eV", COLORS[0], "−IP"), ("EA_eV", COLORS[1], "−EA")):
                    y = -col(c)
                    ax.hlines(y, x - 0.32, x + 0.32, color=cl, lw=2.4, label=lb)
                    for xi, yi in zip(x, y):
                        if np.isfinite(yi):
                            ax.annotate(f"{yi:.2f}", (xi, yi), xytext=(0, 2), textcoords="offset points", ha="center", va="bottom", fontsize=6)
                ax.set_ylabel("Energy / eV")
                ax.margins(y=0.15)
                ax.legend(**leg)
            elif p == "ion":
                for c1, c2, dx, cl, lb in (("cation_side1", "cation_side2", -0.19, COLORS[0], "cation"),
                                           ("anion_side1", "anion_side2", 0.19, COLORS[1], "anion")):
                    a, b = np.nan_to_num(col(c1)), np.nan_to_num(col(c2))
                    hi, lo = np.maximum(a, b), np.minimum(a, b)
                    ax.bar(x + dx, hi, 0.35, color=cl, label=f"{lb}, larger side")
                    ax.bar(x + dx, lo, 0.35, bottom=hi, color=cl, alpha=0.4, edgecolor="white", lw=0.8,
                           label=f"{lb}, other side")
                ax.set_ylabel("Share of the spin")
                ax.legend(**leg)
            else:
                ax.bar(x, col("alpha_A3"), 0.55, color=COLORS[2])
                ax.set_ylabel("Polarizability / Å$^3$")
            ax.set_xticks(x, names, rotation=40, ha="right")
            ax.tick_params(axis="x", length=0)
            ax.text(-0.12, 1.04, f"({'abcd'[k]})", transform=ax.transAxes, fontsize=10, fontweight="bold", ha="right",
                    color=INK)
        for ax in axs[len(panels):]:
            ax.set_visible(False)
        fig.tight_layout()
        return save(fig, path)
