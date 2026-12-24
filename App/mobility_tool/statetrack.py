# -*- coding: utf-8 -*-
"""Excited-state tracking: which state is which along an excited-state optimization, a scan or a series of frames.

An excited-state optimization follows "root n" by its energy order. When two states cross, root n changes character
(root flipping): the optimization silently continues on the wrong surface and the S1 / T1 geometry, Stokes shift,
λ and rates derived from it are wrong. Here every set of excited states (each step of an optimization, or each of
several outputs in order) is compared with the previous one through the overlap of the excitation vectors

    O_ab = |Σ_ia c^a_ia c^b_ia| / (‖c^a‖ ‖c^b‖)          (configurations i→a printed in the output)

States are matched step to step by the assignment that maximizes Σ O (Hungarian algorithm), which gives continuous
"diabatic" state labels across crossings. The root being optimized ("This state for optimization") is compared with
the label it had at the start; a change of label is a root flip. For each flip the step before it and the root that
continues the original state are reported, and a restart input with TD(root=m) can be written from that geometry.

The selection rules (select_state) pick the state of interest in one set: lowest, the lowest bright state (f ≥ f_min),
the brightest, by multiplicity, by the largest overlap with a reference state (for example the bright state at the
Franck–Condon geometry), or by the charge-transfer number between fragments (ct-number) when an fchk is given.
Only the configurations printed in the output (|c| ≥ 0.1 in Gaussian) enter the overlap; the overlap is normalized
on them, which is accurate when the printed configurations carry most of the weight (reported as 'printed weight').
"""
import json
import re
from pathlib import Path

import numpy as np

HEAD = re.compile(r"Excited State\s+(\d+):\s+(\S+)\s+(-?\d+\.\d+)\s+eV\s+(-?\d+\.\d+)\s+nm\s+f=\s*(-?\d+\.\d+)"
                  r"(?:\s+<S\*\*2>=\s*(-?\d+\.\d+))?")
CONF = re.compile(r"^\s+(\d+[AB]?)\s*(->|<-)\s*(\d+[AB]?)\s+(-?\d+\.\d+)\s*$")
OPT_MARK = "This state for optimization"
ALPHA = re.compile(r"(\d+)\s+alpha electrons\s+(\d+)\s+beta electrons")
GEOM = re.compile(r"(?:Standard|Input) orientation:.*?-{5,}\n.*?-{5,}\n(.*?)\n\s*-{5,}", re.S)


# ---------------------------------------------------------------------------------------------- reading
def _parse_sets(text):
    """[(state list, followed root or None, text offset of the set)] for every set of excited states in text."""
    sets, cur, followed, start = [], [], None, 0
    last = None
    for m in re.finditer(r"[^\n]*\n?", text):
        line = m.group(0).rstrip("\n")
        h = HEAD.search(line)
        if h:
            n = int(h.group(1))
            if n == 1 and cur:
                sets.append((cur, followed, start))
                cur, followed = [], None
            if n == 1:
                start = m.start()
            mult = h.group(2).split("-")[0]
            last = {"n": n, "mult": mult, "E_eV": float(h.group(3)), "nm": float(h.group(4)),
                    "f": float(h.group(5)), "S2": float(h.group(6)) if h.group(6) else None, "conf": {}}
            cur.append(last)
            continue
        if last is not None:
            c = CONF.match(line)
            if c:
                if c.group(2) == "->":                  # de-excitations (<-) are left out
                    key = (c.group(1), c.group(3))
                    last["conf"][key] = last["conf"].get(key, 0.0) + float(c.group(4))
                continue
            if OPT_MARK in line:
                followed = last["n"]
                continue
            if line.strip() == "" or line.lstrip().startswith(("Excited State", "SavETr", "Total Energy", "Copying")):
                continue
            last = None
    if cur:
        sets.append((cur, followed, start))
    return sets


def read_steps(paths):
    """Sets of excited states in order: every set in every file (an optimization gives one per step).
    Returns [{"file", "index", "states", "followed", "geometry", "n_alpha"}]."""
    if isinstance(paths, (str, Path)):
        paths = [paths]
    out = []
    for p in paths:
        text = Path(p).read_text(errors="ignore")
        na = ALPHA.search(text)
        geoms = [(g.start(), g.group(1)) for g in GEOM.finditer(text)]
        for k, (states, followed, pos) in enumerate(_parse_sets(text)):
            g = [b for s, b in geoms if s < pos]
            out.append({"file": str(p), "index": k, "states": states, "followed": followed,
                        "geometry": _atoms(g[-1]) if g else None, "n_alpha": int(na.group(1)) if na else None})
    if not out:
        raise ValueError("no excited states found (Gaussian TD output expected)")
    return out


def _atoms(block):
    from .gaussian_io import ELEMENTS
    atoms = []
    for line in block.splitlines():
        p = line.split()
        if len(p) >= 6:
            atoms.append((ELEMENTS[int(p[1])], float(p[3]), float(p[4]), float(p[5])))
    return atoms


# ---------------------------------------------------------------------------------------------- overlaps
def overlap(a, b):
    """|⟨a|b⟩| of two states from their printed configurations (normalized on the printed part)."""
    ca, cb = a["conf"], b["conf"]
    na = np.sqrt(sum(v * v for v in ca.values()))
    nb = np.sqrt(sum(v * v for v in cb.values()))
    if na == 0 or nb == 0:
        return 0.0
    return float(abs(sum(v * cb.get(k, 0.0) for k, v in ca.items())) / (na * nb))


def overlap_matrix(A, B):
    return np.array([[overlap(a, b) if a["mult"] == b["mult"] else 0.0 for b in B] for a in A])


def printed_weight(state):
    """Σ 2c² of the printed configurations (closed shell): ≈ 1 when the overlap is reliable."""
    w = sum(v * v for v in state["conf"].values())
    unrestricted = any(k[0].endswith(("A", "B")) for k in state["conf"])
    return float(w if unrestricted else 2 * w)


def label(state, n_alpha=None):
    """Dominant configuration as H-k → L+m (or orbital numbers when the HOMO is unknown)."""
    if not state["conf"]:
        return ""
    (i, a), c = max(state["conf"].items(), key=lambda kv: abs(kv[1]))

    def nm(o, occ):
        num = int(re.sub(r"\D", "", o))
        if n_alpha is None:
            return str(num)
        d = num - n_alpha if occ else num - n_alpha - 1
        base = "H" if occ else "L"
        return base if d == 0 else f"{base}{d:+d}"
    return f"{nm(i, True)}→{nm(a, False)} ({2 * c * c * 100:.0f}%)"


# ---------------------------------------------------------------------------------------------- tracking
def track(steps, root=None, min_overlap=0.5):
    """Diabatic labels across the steps and root-flip detection.

    root: the root followed at the first step (default: the one marked in the output, else 1).
    Returns {"labels": [[label of root n at step k]], "followed": [root per step], "target": label being followed,
             "flips": [{step, root, should_be, overlap, prev_step}], "overlaps": [min matched overlap per step]}."""
    from scipy.optimize import linear_sum_assignment
    n0 = len(steps[0]["states"])
    labels = [list(range(1, n0 + 1))]
    weak = [1.0]
    for k in range(1, len(steps)):
        A, B = steps[k - 1]["states"], steps[k]["states"]
        O = overlap_matrix(A, B)
        r, c = linear_sum_assignment(-O)
        lab = [None] * len(B)
        nxt = max(max(x for x in labels[-1] if x is not None), 0) + 1
        for i, j in zip(r, c):
            if O[i, j] >= min_overlap * 0.5:
                lab[j] = labels[-1][i]
        for j in range(len(B)):
            if lab[j] is None:                               # a state that came in from above the computed window
                lab[j] = nxt
                nxt += 1
        labels.append(lab)
        weak.append(float(min((O[i, j] for i, j in zip(r, c)), default=1.0)))
    first = root or steps[0]["followed"] or 1
    followed = [s["followed"] or (first if k == 0 else None) for k, s in enumerate(steps)]
    for k in range(1, len(followed)):                       # a set without the marker: same root as before
        if followed[k] is None:
            followed[k] = followed[k - 1]
    target = labels[0][first - 1]
    flips = []
    for k in range(1, len(steps)):
        f = followed[k]
        if f is None or f > len(labels[k]):
            continue
        if labels[k][f - 1] != target and labels[k - 1][min(followed[k - 1], len(labels[k - 1])) - 1] == target:
            should = labels[k].index(target) + 1 if target in labels[k] else None
            O = overlap_matrix(steps[k - 1]["states"], steps[k]["states"])
            ov = float(O[followed[k - 1] - 1, should - 1]) if should else 0.0
            flips.append({"step": k, "root": f, "should_be": should, "overlap": ov, "prev_step": k - 1,
                          "file": steps[k]["file"]})
    return {"labels": labels, "followed": followed, "target": target, "flips": flips, "overlaps": weak}


# ---------------------------------------------------------------------------------------------- selection
def select_state(states, rule="lowest", f_min=0.05, mult=None, ref=None, ct=None):
    """Number of the state chosen by rule in one set of states.

    rule: lowest | bright (lowest with f ≥ f_min) | brightest | match (largest overlap with the state dict ref) |
          ct (largest CT number, needs ct = {n: CT number}) | le (smallest CT number). mult: Singlet / Triplet /
          Doublet … restricts the candidates first."""
    cand = [s for s in states if mult is None or s["mult"].lower().startswith(mult.lower()[:3])]
    if not cand:
        raise ValueError(f"the output has no states of multiplicity {mult}")
    if rule == "lowest":
        return min(cand, key=lambda s: s["E_eV"])["n"]
    if rule == "bright":
        b = [s for s in cand if s["f"] >= f_min]
        if not b:
            raise ValueError(f"no state with f ≥ {f_min}")
        return min(b, key=lambda s: s["E_eV"])["n"]
    if rule == "brightest":
        return max(cand, key=lambda s: s["f"])["n"]
    if rule == "match":
        if ref is None:
            raise ValueError("rule match needs a reference state (--ref FILE:N)")
        return max(cand, key=lambda s: overlap(s, ref))["n"]
    if rule in ("ct", "le"):
        if not ct:
            raise ValueError("rules ct / le need the CT numbers (--fchk and --frag)")
        pool = [s for s in cand if s["n"] in ct]
        key = (lambda s: ct[s["n"]])
        return (max if rule == "ct" else min)(pool, key=key)["n"]
    raise ValueError("rule: lowest, bright, brightest, match, ct or le")


def reference_state(spec):
    """'file.log:N' (last set of the file) → state dict."""
    path, _, n = str(spec).rpartition(":")
    if not path or not n.isdigit():
        raise ValueError("reference state: FILE:N, e.g. fc_td.log:2")
    steps = read_steps(path)
    st = [s for s in steps[-1]["states"] if s["n"] == int(n)]
    if not st:
        raise ValueError(f"state {n} is not in the last set of {path}")
    return st[0]


# ---------------------------------------------------------------------------------------------- output
def restart_input(step, root, route_hint, out, charge=0, mult=1, title="restart on the tracked state"):
    """Gaussian input from the geometry of a step with TD(root=…) set to root."""
    if not step["geometry"]:
        raise ValueError("no geometry stored for this step")
    route = route_hint or "#p TD(nstates=6,root=1) B3LYP/6-31G(d) opt"
    if re.search(r"root\s*=\s*\d+", route, re.I):
        route = re.sub(r"(root\s*=\s*)\d+", lambda m: f"{m.group(1)}{root}", route, flags=re.I)
    elif re.search(r"\btd\s*\(", route, re.I):
        route = re.sub(r"(\btd\s*\()", lambda m: f"{m.group(1)}root={root},", route, flags=re.I)
    else:
        route = re.sub(r"(?i)\btd\b", f"TD(root={root})", route)
    lines = [route, "", title, "", f"{charge} {mult}"]
    lines += [f"{s:2s} {x:14.8f} {y:14.8f} {z:14.8f}" for s, x, y, z in step["geometry"]]
    Path(out).write_text("\n".join(lines) + "\n\n")
    return route


def route_of(path):
    from .gaussian_io import split_log_steps
    steps = split_log_steps(Path(path).read_text(errors="ignore"))
    return steps[0][0] if steps else ""


def table(steps, tr):
    rows = []
    for k, s in enumerate(steps):
        for st in s["states"]:
            rows.append({"step": k, "file": Path(s["file"]).name, "root": st["n"], "label": tr["labels"][k][st["n"] - 1],
                         "mult": st["mult"], "E_eV": st["E_eV"], "f": st["f"],
                         "followed": int(tr["followed"][k] == st["n"]), "config": label(st, s["n_alpha"]),
                         "printed_weight": round(printed_weight(st), 3)})
    return rows


def write_csv(path, rows):
    import csv
    with open(path, "w", newline="", encoding="utf-8") as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0]))
        w.writeheader()
        w.writerows(rows)


def plot(path, steps, tr):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    fig, ax = plt.subplots(figsize=(6.4, 4.2))
    labs = sorted({x for row in tr["labels"] for x in row})
    cmap = plt.get_cmap("tab10")
    for li, L in enumerate(labs):
        xs, ys = [], []
        for k, s in enumerate(steps):
            if L in tr["labels"][k]:
                xs.append(k)
                ys.append(s["states"][tr["labels"][k].index(L)]["E_eV"])
        ax.plot(xs, ys, "-o", ms=3, lw=1.6 if L == tr["target"] else 0.9, color=cmap(li % 10),
                label=f"state {L}" + (" (followed)" if L == tr["target"] else ""))
    fx = list(range(len(steps)))
    fy = [s["states"][tr["followed"][k] - 1]["E_eV"] if tr["followed"][k] else np.nan for k, s in enumerate(steps)]
    ax.plot(fx, fy, "k--", lw=0.8, label="optimized root")
    for fl in tr["flips"]:
        ax.axvline(fl["step"] - 0.5, color="red", lw=0.8, ls=":")
        ax.annotate("root flip", (fl["step"] - 0.5, ax.get_ylim()[1]), color="red", fontsize=8, ha="center",
                    va="top")
    ax.set_xlabel("step")
    ax.set_ylabel("excitation energy (eV)")
    ax.legend(fontsize=7, frameon=False)
    fig.tight_layout()
    fig.savefig(path, dpi=200)
    plt.close(fig)


def plot_overlap(path, steps, tr, ref):
    """Energies along the steps, every state coloured by |overlap| with one reference state; the optimized root is
    joined by a dashed line."""
    import matplotlib
    from matplotlib.colors import LinearSegmentedColormap
    from matplotlib.figure import Figure
    from .dhmethods import INK, SOFT, rc, save
    cmap = LinearSegmentedColormap.from_list("ov", ["#cce3fd", "#84b9f3", "#257de0", "#0e3d7e"])
    with matplotlib.rc_context(rc()):
        fig = Figure(figsize=(4.6, 3.1))
        ax = fig.subplots()
        x, y, c = [], [], []
        for k, s in enumerate(steps):
            for st in s["states"]:
                x.append(k)
                y.append(st["E_eV"])
                c.append(overlap(ref, st) if st["mult"] == ref["mult"] else 0.0)
        fy = [s["states"][f - 1]["E_eV"] if f and f <= len(s["states"]) else np.nan
              for s, f in zip(steps, tr["followed"])]
        ax.plot(range(len(steps)), fy, color=SOFT, lw=1.0, ls="--", zorder=1, label="optimized root")
        sc = ax.scatter(x, y, c=c, cmap=cmap, vmin=0, vmax=1, s=26, zorder=3, edgecolors="white", linewidths=0.5)
        for k, fl in enumerate(tr["flips"]):
            ax.axvline(fl["step"] - 0.5, color=INK, lw=0.8, ls=":", label="root flip" if k == 0 else None)
        fig.colorbar(sc, ax=ax, label="|overlap| with the reference state")
        ax.xaxis.get_major_locator().set_params(integer=True)
        ax.set_xlabel("Optimization step")
        ax.set_ylabel("Excitation energy / eV")
        ax.legend(frameon=False, fontsize=7, loc="upper center", bbox_to_anchor=(0.5, -0.2), ncol=2)
        return save(fig, path)


def write_json(path, obj):
    Path(path).write_text(json.dumps(obj, indent=1, ensure_ascii=False, default=float), encoding="utf-8")
