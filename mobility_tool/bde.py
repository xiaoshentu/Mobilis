# -*- coding: utf-8 -*-
"""Bond dissociation energies (BDE) of acyclic single bonds in the ground state, the excited states and the ions:
the energetic side of OLED degradation (homolysis from S1 / T1, from hot excitons after triplet–triplet annihilation,
and from polarons, e.g. after triplet–polaron annihilation).

Bonds: bridges of the bond graph (covalent radii × 1.2) between heavy atoms (X–H on request); cutting one gives two
fragments. Fragments equal by topology (Weisfeiler–Lehman hash of the fragment with its radical atom) are computed
once and the bonds that give the same pair are grouped (multiplicity).
    BDE(S0)  = E(A•) + E(B•) − E(M)                   (homolysis of the closed-shell neutral)
    BDE(S1)  = BDE(S0) − E_ad(S1),  BDE(T1) = BDE(S0) − E_ad(T1)      (fragments in their ground states)
    BDE(M⁺) = min[E(A⁺) + E(B•), E(A•) + E(B⁺)] − E(M⁺)              (likewise M⁻ with the anions)
Margins: BDE(S0) − 2E(T1) (hot exciton after TTA), BDE(M±) − E(T1) (hot polaron after triplet–polaron
annihilation); a negative margin means the bond can break with the energy that process releases.
Energies: electronic (SCF / TD) or, when every output of the set has a frequency calculation, enthalpies (298 K).
The fragment jobs use the method and basis of the parent; every job is an independent gjf (no --Link1--).
"""
import hashlib
import json
import os
import re

import numpy as np

EH_EV = 27.211386245988

COV = {"H": 0.31, "B": 0.84, "C": 0.76, "N": 0.71, "O": 0.66, "F": 0.57, "Si": 1.11, "P": 1.07, "S": 1.05,
       "Cl": 1.02, "Ge": 1.20, "As": 1.19, "Se": 1.20, "Br": 1.20, "I": 1.39, "Ir": 1.41, "Pt": 1.36, "Cu": 1.32,
       "Au": 1.36, "Al": 1.21, "Zn": 1.22, "Sn": 1.39, "Te": 1.38}
Z = {"H": 1, "B": 5, "C": 6, "N": 7, "O": 8, "F": 9, "Si": 14, "P": 15, "S": 16, "Cl": 17, "Ge": 32, "As": 33,
     "Se": 34, "Br": 35, "I": 53, "Ir": 77, "Pt": 78, "Cu": 29, "Au": 79, "Al": 13, "Zn": 30, "Sn": 50, "Te": 52}
# ground-state multiplicities of single atoms: (neutral, cation, anion); a bare proton has no electrons
ATOM_MULT = {"H": (2, None, 1), "F": (2, 3, 1), "Cl": (2, 3, 1), "Br": (2, 3, 1), "I": (2, 3, 1),
             "O": (3, 4, 2), "S": (3, 4, 2), "N": (4, 3, 3), "C": (3, 2, 4)}


def bond_graph(sym, X, scale=1.2):
    X = np.asarray(X, float)
    r = np.array([COV.get(s, 0.8) for s in sym])
    d = np.linalg.norm(X[:, None] - X[None], axis=-1)
    adj = {i: [] for i in range(len(sym))}
    for i in range(len(sym)):
        for j in range(i + 1, len(sym)):
            if 0.4 < d[i, j] <= scale * (r[i] + r[j]):
                adj[i].append(j)
                adj[j].append(i)
    return adj


def bridges(adj):
    """Edges whose removal splits the graph (Tarjan, iterative)."""
    disc, low, out, t = {}, {}, [], 0
    for root in adj:
        if root in disc:
            continue
        disc[root] = low[root] = t
        t += 1
        stack = [(root, -1, iter(adj[root]))]
        while stack:
            u, parent, it = stack[-1]
            nxt = next(it, None)
            if nxt is None:
                stack.pop()
                if stack:
                    p = stack[-1][0]
                    low[p] = min(low[p], low[u])
                    if low[u] > disc[p]:
                        out.append((min(u, p), max(u, p)))
                continue
            if nxt == parent:
                continue
            if nxt in disc:
                low[u] = min(low[u], disc[nxt])
            else:
                disc[nxt] = low[nxt] = t
                t += 1
                stack.append((nxt, u, iter(adj[nxt])))
    return sorted(out)


def split(adj, edge):
    u0, v0 = edge
    parts = []
    for start in (u0, v0):
        seen, st = {start}, [start]
        while st:
            c = st.pop()
            for nb in adj[c]:
                if {c, nb} == {u0, v0} or nb in seen:
                    continue
                seen.add(nb)
                st.append(nb)
        parts.append(sorted(seen))
    return parts


def frag_hash(sym, adj, atoms, radical, n_iter=4):
    """Weisfeiler–Lehman hash of a fragment, the radical atom marked (topological equivalence)."""
    aset = set(atoms)
    lab = {i: sym[i] + ("*" if i == radical else "") for i in atoms}
    for _ in range(n_iter):
        lab = {i: hashlib.sha1((lab[i] + "(" + ",".join(sorted(lab[j] for j in adj[i] if j in aset)) + ")")
                               .encode()).hexdigest()[:12] for i in atoms}
    return hashlib.sha1("|".join(sorted(lab.values())).encode()).hexdigest()[:16]


def _mults(sym_frag):
    """(neutral radical, cation, anion) multiplicities of a fragment cut from a closed-shell molecule."""
    if len(sym_frag) == 1 and sym_frag[0] in ATOM_MULT:
        return ATOM_MULT[sym_frag[0]]
    return 2, 1, 1


def generate(sym, X, outdir, name="mol", states=("cation", "anion"), with_h=False, method="b3lyp", nproc=32,
             mem="40GB", freq=True, charge=0, mult=1):
    """Fragment inputs, manifest and a Windows run script. Returns the manifest."""
    from .bench import method_route
    from .jobs import write_windows_bat
    if charge != 0 or mult != 1:
        raise ValueError("the parent must be a neutral closed-shell molecule (charge 0, multiplicity 1)")
    nel = sum(Z.get(s, 0) for s in sym)
    if any(s not in Z for s in sym):
        raise ValueError("unsupported element in the structure: " + ", ".join(sorted({s for s in sym if s not in Z})))
    if nel % 2:
        raise ValueError("odd number of electrons: the parent is not a closed-shell molecule")
    X = np.asarray(X, float)
    adj = bond_graph(sym, X)
    m = method_route(method)
    um = "u" + m if not m.lower().startswith(("u", "r")) else m
    os.makedirs(outdir, exist_ok=True)
    frags, bonds = {}, {}
    for u, v in bridges(adj):
        if not with_h and "H" in (sym[u], sym[v]):
            continue
        A, B = split(adj, (u, v))
        ha, hb = frag_hash(sym, adj, A, u), frag_hash(sym, adj, B, v)
        for h, at, rad in ((ha, A, u), (hb, B, v)):
            if h not in frags:
                frags[h] = {"id": f"F{len(frags) + 1:02d}", "atoms": [int(i) for i in at], "radical_atom": int(rad),
                            "formula": _formula([sym[i] for i in at])}
        key = tuple(sorted((ha, hb)))
        lab = f"{sym[u]}{u + 1}-{sym[v]}{v + 1}"
        if key not in bonds:
            bonds[key] = {"id": f"B{len(bonds) + 1:02d}", "atoms": [u + 1, v + 1], "label": lab,
                          "frag_a": frags[ha]["id"], "frag_b": frags[hb]["id"], "multiplicity": 1, "equivalent": [lab]}
        else:
            bonds[key]["multiplicity"] += 1
            bonds[key]["equivalent"].append(lab)
    if not bonds:
        raise ValueError("no acyclic single bond to cut (all bonds in rings" + ("" if with_h else ", X–H left out") + ")")
    tags = [("rad", 0, 0)] + [(t, q, k) for t, q, k in (("cat", 1, 1), ("ani", -1, 2))
                               if {"cat": "cation", "ani": "anion"}[t] in states]
    stems = []
    opt = "opt=(maxcycles=300)" + (" freq" if freq else "")
    for f in frags.values():
        fs = [sym[i] for i in f["atoms"]]
        mults = _mults(fs)
        f["mult"] = {}
        for tag, q, k in tags:
            mlt = mults[k]
            if mlt is None:                       # H⁺: no electrons, E = 0
                f["mult"][tag] = None
                continue
            f["mult"][tag] = mlt
            stem = f"{name}_{f['id']}_{tag}"
            route = f"#p {opt if len(fs) > 1 else ''} {um if mlt > 1 else m} nosymm".replace("  ", " ")
            if len(fs) == 1 and freq:
                route = f"#p {um if mlt > 1 else m}"      # a single atom: energy only
            L = [f"%nprocshared={nproc}", f"%mem={mem}", route, "", f"{name} {f['id']} {tag} ({f['formula']})", "",
                 f"{q} {mlt}"]
            L += [f" {sym[i]:<2s} {X[i, 0]:14.8f} {X[i, 1]:14.8f} {X[i, 2]:14.8f}" for i in f["atoms"]]
            with open(os.path.join(outdir, stem + ".gjf"), "w", newline="\r\n") as fh:
                fh.write("\n".join(L) + "\n\n")
            stems.append(stem)
    write_windows_bat(outdir, stems, fchk_stems=[], name="run_bde.bat")
    man = {"name": name, "method": m, "freq": freq, "states": sorted(states), "with_h": with_h,
           "fragments": list(frags.values()), "bonds": list(bonds.values()), "jobs": [s + ".gjf" for s in stems],
           "n_atoms": len(sym)}
    json.dump(man, open(os.path.join(outdir, "bde_manifest.json"), "w", encoding="utf-8"), indent=1)
    return man


def _formula(sym):
    from collections import Counter
    c = Counter(sym)
    keys = (["C"] if "C" in c else []) + (["H"] if "H" in c else []) + sorted(k for k in c if k not in ("C", "H"))
    return "".join(k + (str(c[k]) if c[k] > 1 else "") for k in keys)


def read_energy(path, enthalpy=False):
    """Last electronic energy (TD total energy if present, else SCF; ORCA: FINAL SINGLE POINT ENERGY) or, with
    enthalpy, the sum of electronic and thermal enthalpies (Gaussian) / total enthalpy (ORCA). Hartree."""
    text = open(path, encoding="utf-8", errors="ignore").read()
    if enthalpy:
        m = re.findall(r"Sum of electronic and thermal Enthalpies=\s+(-?\d+\.\d+)", text) or \
            re.findall(r"Total [Ee]nthalpy\s+\.\.\.\s+(-?\d+\.\d+)\s+Eh", text)
        if not m:
            raise ValueError(f"{path}: no enthalpy (no frequency calculation)")
        return float(m[-1])
    m = re.findall(r"Total Energy, E\(TD-HF/TD-DFT\)\s*=\s*(-?\d+\.\d+)", text) or \
        re.findall(r"SCF Done:\s+E\([^)]+\)\s*=\s*(-?\d+\.\d+)", text) or \
        re.findall(r"FINAL SINGLE POINT ENERGY\s+(-?\d+\.\d+)", text)
    if not m:
        raise ValueError(f"{path}: no energy found")
    return float(m[-1])


def has_enthalpy(path):
    text = open(path, encoding="utf-8", errors="ignore").read()
    return bool(re.search(r"Sum of electronic and thermal Enthalpies=|Total [Ee]nthalpy\s+\.\.\.", text))


def _out(folder, stem):
    for ext in (".out", ".log"):
        p = os.path.join(folder, stem + ext)
        if os.path.exists(p):
            return p
    return None


def analyze(folder, s0, cation=None, anion=None, s1=None, t1=None, e_s1=None, e_t1=None, energy="auto"):
    """BDEs of every bond of the manifest. s0, cation, anion, s1, t1: outputs of the parent (opt / opt+freq);
    e_s1 / e_t1: adiabatic energies in eV instead of s1 / t1. energy: 'electronic', 'enthalpy' or 'auto'
    (enthalpies when every output has a frequency calculation). Returns (rows, info)."""
    man = json.load(open(os.path.join(folder, "bde_manifest.json"), encoding="utf-8"))
    name = man["name"]
    files = {}
    for f in man["fragments"]:
        for tag, mlt in f["mult"].items():
            if mlt is None:
                continue
            p = _out(folder, f"{name}_{f['id']}_{tag}")
            if p:
                files[(f["id"], tag)] = p
    parents = {"s0": s0, "cation": cation, "anion": anion, "s1": s1, "t1": t1}
    used = [p for p in list(files.values()) + [v for v in parents.values() if v]]
    if energy == "auto":
        multi = [p for p in used if not _single_atom_output(p, man, folder)]
        energy = "enthalpy" if multi and all(has_enthalpy(p) for p in multi) else "electronic"
    H = energy == "enthalpy"
    E = {}
    for k, p in files.items():
        f = next(x for x in man["fragments"] if x["id"] == k[0])
        single = len(f["atoms"]) == 1
        E[k] = read_energy(p, H and not single) + (_atom_thermal(p) if H and single else 0.0)
    for f in man["fragments"]:
        for tag, mlt in f["mult"].items():
            if mlt is None:
                E[(f["id"], tag)] = 0.0                 # bare proton
    Ep = {k: read_energy(v, H) for k, v in parents.items() if v}
    if e_s1 is None and "s1" in Ep:
        e_s1 = (Ep["s1"] - Ep["s0"]) * EH_EV
    if e_t1 is None and "t1" in Ep:
        e_t1 = (Ep["t1"] - Ep["s0"]) * EH_EV
    rows, missing = [], set()
    for b in man["bonds"]:
        fa, fb = b["frag_a"], b["frag_b"]
        if (fa, "rad") not in E or (fb, "rad") not in E:
            missing.update(x for x in ((fa, "rad"), (fb, "rad")) if x not in E)
            continue
        r = {"bond": b["id"], "label": b["label"], "multiplicity": b["multiplicity"], "equivalent": b["equivalent"],
             "BDE_S0_eV": (E[(fa, "rad")] + E[(fb, "rad")] - Ep["s0"]) * EH_EV}
        r["BDE_S1_eV"] = r["BDE_S0_eV"] - e_s1 if e_s1 is not None else None
        r["BDE_T1_eV"] = r["BDE_S0_eV"] - e_t1 if e_t1 is not None else None
        for st, tag, key in (("cation", "cat", "BDE_cation_eV"), ("anion", "ani", "BDE_anion_eV")):
            r[key], r[key.replace("_eV", "_charge_on")] = None, None
            if st in Ep and (fa, tag) in E and (fb, tag) in E:
                ca = (E[(fa, tag)] + E[(fb, "rad")] - Ep[st]) * EH_EV
                cb = (E[(fa, "rad")] + E[(fb, tag)] - Ep[st]) * EH_EV
                r[key], r[key.replace("_eV", "_charge_on")] = (ca, fa) if ca <= cb else (cb, fb)
            elif st in Ep:
                missing.update(x for x in ((fa, tag), (fb, tag)) if x not in E)
        r["margin_TTA_eV"] = r["BDE_S0_eV"] - 2 * e_t1 if e_t1 is not None else None
        r["margin_TPA_cation_eV"] = r["BDE_cation_eV"] - e_t1 if (r["BDE_cation_eV"] is not None and e_t1 is not None) else None
        r["margin_TPA_anion_eV"] = r["BDE_anion_eV"] - e_t1 if (r["BDE_anion_eV"] is not None and e_t1 is not None) else None
        rows.append(r)

    def weakest(r):
        return min(v for v in (r["BDE_S0_eV"], r["BDE_T1_eV"], r["BDE_cation_eV"], r["BDE_anion_eV"]) if v is not None)
    rows.sort(key=weakest)
    info = {"energy": energy, "E_S1_eV": e_s1, "E_T1_eV": e_t1, "missing": sorted(f"{a}_{b}" for a, b in missing),
            "method": man["method"], "n_fragments": len(man["fragments"])}
    return rows, info


def _single_atom_output(path, man, folder):
    stem = os.path.splitext(os.path.basename(path))[0]
    for f in man["fragments"]:
        if len(f["atoms"]) == 1 and stem.startswith(f"{man['name']}_{f['id']}_"):
            return True
    return False


def _atom_thermal(path):
    """Thermal enthalpy of an atom at 298.15 K: (5/2) k_B T (translation + pV), in hartree."""
    return 2.5 * 8.617333262e-5 * 298.15 / EH_EV


def plot(rows, info, path, title=""):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    rows = rows[:20]
    x = np.arange(len(rows))
    fig, ax = plt.subplots(figsize=(max(5.0, 0.7 * len(rows) + 2), 3.6))
    w = 0.26
    ax.bar(x - w, [r["BDE_S0_eV"] for r in rows], w, color="#3b6fb6", label="S0")
    if any(r["BDE_cation_eV"] is not None for r in rows):
        ax.bar(x, [r["BDE_cation_eV"] if r["BDE_cation_eV"] is not None else np.nan for r in rows], w,
               color="#e9a03b", label="M⁺")
    if any(r["BDE_anion_eV"] is not None for r in rows):
        ax.bar(x + w, [r["BDE_anion_eV"] if r["BDE_anion_eV"] is not None else np.nan for r in rows], w,
               color="#2a9d8f", label="M⁻")
    if info.get("E_T1_eV") is not None:
        t = info["E_T1_eV"]
        ax.axhline(t, color="#d1495b", ls="--", lw=1, label=f"E(T1) {t:.2f} eV")
        ax.axhline(2 * t, color="#6a4c93", ls=":", lw=1.2, label=f"2E(T1) {2 * t:.2f} eV")
    ax.set_xticks(x)
    ax.set_xticklabels([f"{r['label']} ×{r['multiplicity']}" for r in rows], rotation=35, ha="right", fontsize=7)
    ax.set_ylabel(f"BDE / eV ({info['energy']})")
    ax.legend(fontsize=7, frameon=False)
    if title:
        ax.set_title(title, fontsize=9)
    fig.tight_layout()
    fig.savefig(path, dpi=300)
    plt.close(fig)
