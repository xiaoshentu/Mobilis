# -*- coding: utf-8 -*-
"""OLED energy-level diagram and simple stack checks: injection steps between neighbouring layers (vacuum-level
alignment), charge trapping on the emitter, triplet confinement.

Levels are positive energies below vacuum: HOMO ≈ solid-state IP, LUMO ≈ solid-state EA, work functions of the
electrodes; T1 (and S1) as excitation energies. Charge-generation layers (HAT-CN, MoO3: deep LUMO) pass holes through
their LUMO; the steps electrode → first layer use Schottky–Mott (vacuum-level) alignment, which ignores interface
dipoles and Fermi-level pinning, so they are listed but not judged.
TYPICAL holds frequently quoted values for common materials; reported values differ by 0.2–0.3 eV between methods
(UPS / IPES / CV / optical gap) and papers. Use --levels with your own referenced table for anything quantitative.
"""
import csv
import json
import re

TYPICAL = {
    "ITO": {"role": "anode", "wf": 4.8},
    "HAT-CN": {"role": "HIL", "homo": 9.5, "lumo": 5.7, "cgl": True},
    "MoO3": {"role": "HIL", "homo": 9.7, "lumo": 6.7, "cgl": True},
    "NPB": {"role": "HTL", "homo": 5.4, "lumo": 2.3, "t1": 2.29},
    "TAPC": {"role": "HTL", "homo": 5.5, "lumo": 2.0, "t1": 2.87},
    "TCTA": {"role": "HTL", "homo": 5.7, "lumo": 2.4, "t1": 2.79},
    "mCP": {"role": "host", "homo": 5.9, "lumo": 2.4, "t1": 2.90},
    "CBP": {"role": "host", "homo": 6.0, "lumo": 2.9, "t1": 2.56},
    "mCBP": {"role": "host", "homo": 6.0, "lumo": 2.4, "t1": 2.84},
    "DPEPO": {"role": "host", "homo": 6.1, "lumo": 2.0, "t1": 3.0},
    "TSPO1": {"role": "HBL", "homo": 6.8, "lumo": 2.5, "t1": 3.36},
    "TPBi": {"role": "ETL", "homo": 6.2, "lumo": 2.7, "t1": 2.74},
    "TmPyPB": {"role": "ETL", "homo": 6.7, "lumo": 2.7, "t1": 2.78},
    "Bphen": {"role": "ETL", "homo": 6.4, "lumo": 3.0, "t1": 2.5},
    "B3PYMPM": {"role": "ETL", "homo": 7.0, "lumo": 3.2, "t1": 2.75},
    "LiF/Al": {"role": "cathode", "wf": 2.8},
    "Liq/Al": {"role": "cathode", "wf": 2.8},
    "Mg:Ag": {"role": "cathode", "wf": 3.7},
    "Al": {"role": "cathode", "wf": 4.3},
    "Ag": {"role": "cathode", "wf": 4.3},
}


def read_levels(path):
    """User table: JSON {name: {homo, lumo, t1, s1, wf, role, cgl}} or CSV with a header name,homo,lumo,t1,…"""
    if path.lower().endswith(".json"):
        return json.load(open(path, encoding="utf-8"))
    out = {}
    with open(path, encoding="utf-8-sig") as fh:
        for row in csv.DictReader(fh):
            name = row.pop("name").strip()
            d = {}
            for k, v in row.items():
                if v is None or not str(v).strip():
                    continue
                k = k.strip().lower()
                d[k] = v.strip() if k == "role" else (str(v).strip().lower() in ("1", "true", "yes") if k == "cgl"
                                                       else float(v))
            out[name] = d
    return out


def parse_stack(text, db, emitter=None):
    """'ITO | HAT-CN | TAPC | EML(mCP:emitter) | TPBi | LiF/Al' → list of layer dicts. emitter: levels of the guest
    (and of a host not in the table), keyed by name."""
    emitter = emitter or {}
    look = {k.lower(): (k, v) for k, v in db.items()}
    look.update({k.lower(): (k, v) for k, v in emitter.items()})
    layers = []
    for part in [p.strip() for p in text.split("|") if p.strip()]:
        m = re.match(r"^EML\s*\(\s*([^:)]+)\s*(?::\s*([^)]+))?\)$", part, re.I)
        if m:
            host, guest = m.group(1).strip(), (m.group(2) or "").strip() or None
            if host.lower() not in look:
                raise ValueError(f"no levels for '{host}' (give --levels or --host-*)")
            hn, hv = look[host.lower()]
            L = {"name": hn, "role": "EML", **{k: v for k, v in hv.items() if k != "role"}}
            if guest:
                if guest.lower() not in look:
                    raise ValueError(f"no levels for the emitter '{guest}' (give --emitter-*)")
                gn, gv = look[guest.lower()]
                L["guest"] = {"name": gn, **gv}
            layers.append(L)
            continue
        if part.lower() not in look:
            raise ValueError(f"no levels for '{part}' (built-in: {', '.join(db)}; or give --levels)")
        n, v = look[part.lower()]
        layers.append({"name": n, **v})
    if not any(L["role"] == "EML" for L in layers):
        raise ValueError("the stack needs one EML(host[:emitter]) layer")
    return layers


def _hole(L):
    if "wf" in L and "homo" not in L:
        return L["wf"]
    return L["lumo"] if L.get("cgl") else L.get("homo")


def _elec(L):
    if "wf" in L and "lumo" not in L:
        return L["wf"]
    return L.get("lumo")


def analyze(layers, barrier_warn=0.3, trap_warn=0.3, t1_margin=0.1):
    """Steps for holes (anode → EML) and electrons (cathode → EML), traps on the emitter, triplet confinement."""
    k = next(i for i, L in enumerate(layers) if L["role"] == "EML")
    eml = layers[k]
    notes, holes, elecs = [], [], []
    for i in range(k):
        a, b = layers[i], layers[i + 1]
        ha, hb = _hole(a), _hole(b)
        if ha is None or hb is None:
            continue
        step = hb - ha
        contact = "wf" in a and "homo" not in a
        holes.append({"from": a["name"], "to": b["name"], "step_eV": step, "electrode": contact,
                      "charge_generation": bool(a.get("cgl") or b.get("cgl"))})
        if step > barrier_warn and not contact and not (a.get("cgl") or b.get("cgl")):
            notes.append(f"hole step {a['name']} → {b['name']}: {step:.2f} eV")
    for i in range(len(layers) - 1, k, -1):
        a, b = layers[i], layers[i - 1]
        ea, eb = _elec(a), _elec(b)
        if ea is None or eb is None:
            continue
        step = ea - eb
        contact = "wf" in a and "lumo" not in a
        elecs.append({"from": a["name"], "to": b["name"], "step_eV": step, "electrode": contact})
        if step > barrier_warn and not contact:
            notes.append(f"electron step {a['name']} → {b['name']}: {step:.2f} eV")
    g = eml.get("guest")
    out = {"eml": eml["name"], "holes": holes, "electrons": elecs}
    if g:
        if "homo" in g and "homo" in eml:
            out["hole_trap_eV"] = eml["homo"] - g["homo"]
            if out["hole_trap_eV"] > trap_warn:
                notes.append(f"hole trap on {g['name']}: {out['hole_trap_eV']:.2f} eV")
        if "lumo" in g and "lumo" in eml:
            out["electron_trap_eV"] = g["lumo"] - eml["lumo"]
            if out["electron_trap_eV"] > trap_warn:
                notes.append(f"electron trap on {g['name']}: {out['electron_trap_eV']:.2f} eV")
    t1e = (g or {}).get("t1", eml.get("t1"))
    if t1e is not None:
        conf = []
        if g and "t1" in eml and "t1" in g:
            conf.append({"layer": eml["name"] + " (host)", "dT1_eV": eml["t1"] - g["t1"]})
        for j in (k - 1, k + 1):
            if 0 <= j < len(layers) and "t1" in layers[j]:
                conf.append({"layer": layers[j]["name"], "dT1_eV": layers[j]["t1"] - t1e})
        out["triplet_confinement"] = conf
        for c in conf:
            if c["dT1_eV"] < t1_margin:
                notes.append(f"T1 of {c['layer']} only {c['dT1_eV']:+.2f} eV above the emitter T1")
    out["notes"] = notes
    return out


def plot(layers, path, title=""):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.patches as patches
    import matplotlib.pyplot as plt
    n = len(layers)
    fig, ax = plt.subplots(figsize=(max(5.5, 1.05 * n + 1), 4.2))
    w, ys = 0.72, []
    for i, L in enumerate(layers):
        x0 = i - w / 2
        if "wf" in L and "homo" not in L:
            y = -L["wf"]
            ys.append(y)
            ax.plot([x0, x0 + w], [y, y], color="0.15", lw=2.5)
            ax.text(i, y + 0.08, f"{L['wf']:.1f}", ha="center", va="bottom", fontsize=7)
            continue
        if "homo" not in L or "lumo" not in L:
            continue
        yh, yl = -L["homo"], -L["lumo"]
        ys += [yh, yl]
        eml = L["role"] == "EML"
        ax.add_patch(patches.Rectangle((x0, yh), w, yl - yh, lw=1.1, ec="#c0392b" if eml else "#3b6fb6",
                                       fc="#fdebd0" if eml else "#e8f1fa"))
        ax.text(i, yl + 0.06, f"{L['lumo']:.2f}", ha="center", va="bottom", fontsize=6.5, color="#1f4e8c")
        ax.text(i, yh - 0.06, f"{L['homo']:.2f}", ha="center", va="top", fontsize=6.5, color="#8e2b2b")
        if "t1" in L:
            ax.text(i, (yh + yl) / 2 + (0.35 if L.get("guest") else 0), f"T1 {L['t1']:.2f}", ha="center",
                    va="center", fontsize=6, color="#1b5e20")
        g = L.get("guest")
        if g and "homo" in g and "lumo" in g:
            gh, gl = -g["homo"], -g["lumo"]
            ys += [gh, gl]
            ax.add_patch(patches.Rectangle((i - w * 0.28, gh), w * 0.56, gl - gh, lw=1.0, ls="--", ec="#7b241c",
                                           fc="#f5b7b1", alpha=0.7))
            ax.text(i, (gh + gl) / 2 - (0.2 if "t1" in L else 0), g["name"] + (f"\nT1 {g['t1']:.2f}" if "t1" in g else ""),
                    ha="center", va="center", fontsize=6, color="#641e16")
    ax.set_xlim(-0.6, n - 0.4)
    if ys:
        ax.set_ylim(min(ys) - 0.5, max(ys) + 0.5)
    ax.set_xticks(range(n))
    ax.set_xticklabels([L["name"] + (f":{L['guest']['name']}" if L.get("guest") else "") for L in layers],
                       rotation=30, ha="right", fontsize=7.5)
    ax.set_ylabel("energy vs. vacuum / eV")
    if title:
        ax.set_title(title, fontsize=9)
    fig.tight_layout()
    fig.savefig(path, dpi=300)
    plt.close(fig)
