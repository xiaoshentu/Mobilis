# -*- coding: utf-8 -*-
"""Several excited-state methods for the same molecules side by side, with the states identified by their character.

Input: a table (or a folder) with, per molecule and method, the single points at the S0, S1 and T1 geometries. For
each set the adiabatic energies of dh-energies (definition B) are computed twice:

    by energy order     T1, T2, T3 = first, second, third triplet at every geometry (dh-energies)
    by character        the configurations i → a are written relative to the frontier orbitals (H−k → L+m). The H→L
                        triplet is the triplet with the largest H→L weight at each geometry; the other triplets are
                        followed from the S1 to the T1 geometry by the overlap of their configuration weights

        O(a, b) = Σ |c_a(H−k→L+m)| |c_b(H−k→L+m)| / (‖c_a‖ ‖c_b‖)

    (|c| because orbital phases differ between runs). The (D) correction reorders states, so the lowest triplet and
    the H→L triplet can be different states, and T2 at one geometry can be T3 at the other.

ΔE_ST = E(S1) − E(T): with the lowest triplet and with the H→L triplet. For every pair of methods the difference of
ΔE_ST is averaged over the molecules (mean, standard deviation, range): a small deviation means that the two methods
differ by a constant. Against experiment: mean error, MAE, and the standard deviation of the error (what is left after
a constant shift). A molecule whose gap is negative with some methods only is listed: the sign is not established.

A method can serve as the reference (STEOM, ADC(2), CC2 …, also as a table 'S1 2.84'): the vertical energies at the
common geometry are compared with it.
"""
import csv
import json
import os
import re

import numpy as np

from . import dhenergies as DH
from ._mrtadf_text import msg

GEOMS = ("S0", "S1", "T1")
COLUMNS = ("molecule", "method", "basis", "s0", "s1", "t1", "dest_calc", "dest_exp", "k_exp", "soc", "series", "note")
HL_MIN = 0.30                                    # H→L weight below which the assignment is called uncertain
HL_GAP = 0.10                                    # second triplet within this weight: the character is shared


# ---------------------------------------------------------------------------------------------- one output
def _rel(conf, homo):
    out = {}
    for (i, a), c in conf.items():
        k = (homo - i, a - homo - 1)
        out[k] = out.get(k, 0.0) + c
    return out


def label(conf):
    """Leading transition with its weight, e.g. 'H→L 72%'."""
    if not conf:
        return ""
    n = sum(c * c for c in conf.values())
    (k, m), c = max(conf.items(), key=lambda kv: abs(kv[1]))
    nm = ("H" if k == 0 else f"H−{k}") + "→" + ("L" if m == 0 else f"L+{m}")
    return f"{nm} {100 * c * c / max(n, 1.0):.0f}%"


def _gaussian_homo(text):
    m = re.findall(r"(\d+)\s+alpha electrons\s+(\d+)\s+beta electrons", text)
    return int(m[-1][0]) - 1 if m and m[-1][0] == m[-1][1] else None


def _table_labels(text):
    """Character given in a table: 'T2 3.10 HL'."""
    out = {}
    for line in text.splitlines():
        p = [x for x in re.split(r"[,\s;\t]+", line.strip()) if x]
        if len(p) >= 3 and re.fullmatch(r"[STst]\d+", p[0]) and re.fullmatch(r"H(-|→|->)?L", p[2], re.I):
            out[p[0].upper()] = True
    return out


def read_set(path):
    """One single point: {"E0_Eh", "S": [state], "T": [state], "source", "corrected", "warnings", "path"}; state =
    {"n", "E", "conf": {(k, m): c} relative to HOMO / LUMO or {}, "wHL": H→L weight or None, "label"}."""
    text = open(path, encoding="utf-8", errors="ignore").read()
    out = {"path": str(path), "S": [], "T": []}
    if "STEOM-CCSD RESULTS" in text:
        from .hlenergy import read_states
        st = read_states(path)
        out.update(E0_Eh=None, source="STEOM", corrected=None, warnings=[])
        for m in ("S", "T"):
            out[m] = [{"n": k, "E": e, "conf": {}, "wHL": None, "label": ""} for k, e in enumerate(st[m], 1)]
        return out
    try:
        p = DH.read_point(path)
    except ValueError:                           # a table without E0: vertical energies only
        from .hlenergy import _table
        st = _table(text)
        if not st["S"] and not st["T"]:
            raise
        p = {"E0_Eh": None, "S": st["S"], "T": st["T"], "source": "table", "corrected": None, "warnings": []}
    out.update({k: p[k] for k in ("E0_Eh", "source", "corrected", "warnings")})
    confs, given = {}, {}
    if p["source"] == "table":
        given = _table_labels(text)
    else:
        from .statematch import read_states
        st = read_states(path)
        homo = _gaussian_homo(text)
        if st["program"] == "orca":
            from .orcaio import _homo
            homo = _homo(text)
        if homo is not None:
            confs = {(m, s["n"]): _rel(s["conf"], homo) for m in ("S", "T") for s in st[m]}
    for m in ("S", "T"):
        for k, e in enumerate(p[m], 1):
            c = confs.get((m, k), {})
            n = sum(v * v for v in c.values())
            f = 2.0 if n and n < 0.6 and p["source"] == "TD-DFT" else 1.0      # Gaussian: Σc² = ½
            c = {key: v * np.sqrt(f) for key, v in c.items()}
            w = c.get((0, 0), 0.0) ** 2 if c else (1.0 if given.get(f"{m}{k}") else (0.0 if given else None))
            out[m].append({"n": k, "E": float(e), "conf": c, "wHL": w,
                           "label": label(c) if c else ("H→L" if given.get(f"{m}{k}") else "")})
    return out


def pick_hl(states):
    """(state, note) with the largest H→L weight; (None, '') without configurations."""
    if not states or all(s["wHL"] is None for s in states):
        return None, ""
    o = sorted(states, key=lambda s: -(s["wHL"] or 0.0))
    best = o[0]
    if (best["wHL"] or 0.0) < HL_MIN:
        return best, "weak"
    if len(o) > 1 and best["wHL"] - (o[1]["wHL"] or 0.0) < HL_GAP:
        return best, "shared"
    return best, ""


def conf_overlap(a, b):
    na = np.sqrt(sum(v * v for v in a.values()))
    nb = np.sqrt(sum(v * v for v in b.values()))
    if na == 0 or nb == 0:
        return 0.0
    return float(sum(abs(v) * abs(b.get(k, 0.0)) for k, v in a.items()) / (na * nb))


# ---------------------------------------------------------------------------------------------- one molecule, one method
def adiabatic(sets, n_triplets=3, match=None):
    """sets: {"S0": read_set, "S1": …, "T1": …}. match: optional {triplet number at the T1 geometry: triplet number at
    the S1 geometry} from wavefunction overlaps (state-match). Adds to DH.combine (energy order) the record
    "character": {"HL": {...}, "tracked": [...]}."""
    pts = {g: {**s, "S": [x["E"] for x in s["S"]], "T": [x["E"] for x in s["T"]]} for g, s in sets.items()}
    zero = "S0" if "S0" in sets else "S1"              # without S0: ΔE_ST is defined, the energies count from E0(S1 geometry)
    if zero == "S1":
        pts["S0"] = {**pts["S1"], "S": [], "T": [], "warnings": []}
    res = DH.combine(pts, n_triplets, "B")
    res["zero"] = zero
    if zero == "S1":
        res["dEST_vertical_S0"] = None
        res["geometries"].pop("S0")
        res["warnings"] = [w for w in res["warnings"] if "below the S0 minimum" not in w]
        for k in [k for k in res if k.startswith("compare_")]:
            res[k].pop("S0", None)
    e00 = sets[zero]["E0_Eh"]
    de = {g: (s["E0_Eh"] - e00) * DH.HARTREE_EV for g, s in sets.items()}
    ex = [g for g in ("S1", "T1") if g in sets]
    out = {"levels": {g: {"dE0": de[g], "states": [
        {"state": f"{m}{x['n']}", "E": de[g] + x["E"], "label": x["label"], "wHL": x["wHL"]}
        for m in ("S", "T") for x in sets[g][m]]} for g in sets}}
    # H→L triplet
    cand, notes = {}, {}
    for g in sets:
        t, note = pick_hl(sets[g]["T"])
        if t is not None:
            cand[g] = (de[g] + t["E"], t)
            notes[g] = note
    if any(g in cand for g in ex):
        g = min((g for g in ex if g in cand), key=lambda g: cand[g][0])
        out["HL"] = {"E": cand[g][0], "from": g, "state": {k: f"T{v[1]['n']}" for k, v in cand.items()},
                     "E_at": {k: v[0] for k, v in cand.items()}, "weight": {k: v[1]["wHL"] for k, v in cand.items()},
                     "note": {k: v for k, v in notes.items() if v and k != "S0"},
                     "dEST": res["E_S1"] - cand[g][0], "is_lowest": all(cand[k][1]["n"] == 1 for k in ex if k in cand)}
        s1 = {g: sets[g]["S"][0]["wHL"] for g in ex if sets[g]["S"]}
        out["HL"]["S1_weight"] = s1
    # every triplet followed between the two geometries
    if len(ex) == 2 and all(any(x["conf"] for x in sets[g]["T"]) for g in ex):
        from scipy.optimize import linear_sum_assignment
        A, B = sets["S1"]["T"], sets["T1"]["T"]
        O = np.array([[conf_overlap(a["conf"], b["conf"]) for b in B] for a in A])
        if match:
            W = np.array([[1.0 if match.get(b["n"]) == a["n"] else 0.0 for b in B] for a in A])
            r, c = linear_sum_assignment(-(10 * W + O))
        else:
            r, c = linear_sum_assignment(-O)
        tr = []
        for i, j in zip(r, c):
            ea, eb = de["S1"] + A[i]["E"], de["T1"] + B[j]["E"]
            low = "S1" if ea <= eb else "T1"
            tr.append({"E": min(ea, eb), "from": low, "at": {"S1": f"T{A[i]['n']}", "T1": f"T{B[j]['n']}"},
                       "E_at": {"S1": ea, "T1": eb}, "overlap": float(O[i, j]),
                       "label": (A[i] if low == "S1" else B[j])["label"],
                       "wHL": (A[i] if low == "S1" else B[j])["wHL"]})
        tr.sort(key=lambda x: x["E"])
        out["tracked"] = tr
        out["tracked_by"] = "wavefunctions" if match else "configurations"
    res["character"] = out
    return res


def energies_by_character(res):
    """{"E_S1", "E_T1", …, "E_T_HL"}: adiabatic triplets followed by character, ordered by energy (tadf --energies)."""
    tr = res["character"].get("tracked")
    if not tr:
        raise ValueError(msg("no_tracking"))
    out = {"E_S1": res["E_S1"]}
    for k, x in enumerate(tr[:3], 1):
        out[f"E_T{k}"] = x["E"]
    if "HL" in res["character"]:
        out["E_T_HL"] = res["character"]["HL"]["E"]
    out["dEST"] = out["E_S1"] - out["E_T1"]
    out["energy_kind"] = "electronic adiabatic"
    out["method"] = "definition B, triplets followed by character between the S1 and T1 geometries"
    out["source"] = res["source"]
    out["details"] = res
    return out


# ---------------------------------------------------------------------------------------------- input table
def functional(path):
    """'functional/basis' of an output from its input echo ('' when not recognised)."""
    text = open(path, encoding="utf-8", errors="ignore").read(400000)
    keys = " ".join(re.findall(r"^\|\s*\d+>\s*!(.*)$", text, re.M))
    if keys:
        fun = bas = ""
        for t in keys.split():
            u = t.upper()
            if not bas and re.match(r"(DEF2-|MA-DEF2|CC-P|AUG-CC|6-31)", u) and "/" not in u:
                bas = t
            elif not fun and re.match(r"(SOS-|SCS-|RS-|DSD|REVDSD|STEOM|BT-PNO)?.*(PLYP|PBE|P86|P95|PP86|QIDH|B97|LYP|"
                                      r"ADC|CC2|CCSD|M06|0DH)", u) and "/" not in u and not u.startswith("DEF2"):
                fun = t
        return "/".join(x for x in (fun, bas) if x)
    m = re.search(r"^\s*#[^\n]*?\b([A-Za-z0-9\-()]+/[A-Za-z0-9\-+(),*]+)", text, re.M)
    return m.group(1) if m else ""


_GEOM = re.compile(r"^(?P<mol>.+?)[_\-. ](?:\d+[_\-])?(?P<g>S0|S1|T1)[_\-]?(?:geom|opt|min|geo)?(?:[_\-. ]|$)", re.I)


def _names(path):
    """(molecule, geometry) from the file name, else from the input name echoed in the output."""
    cand = [os.path.splitext(os.path.basename(path))[0]]
    head = open(path, encoding="utf-8", errors="ignore").read(100000)
    cand += [os.path.splitext(x.strip())[0] for x in re.findall(r"^\s*NAME\s*=\s*(.+)$", head, re.M)[:1]]
    for c in cand:
        m = _GEOM.match(c)
        if m:
            return m.group("mol"), m.group("g").upper()
    return None, None


def scan_folder(folder):
    """Rows of the table found in a folder: files named <molecule>_<S0|S1|T1>geom_… with excited states. Spin–orbit
    outputs (SOCME block) are attached to the molecule as soc."""
    rows, socs, skipped = {}, {}, []
    for root, _, files in os.walk(folder):
        for f in sorted(files):
            p = os.path.join(root, f)
            if os.path.splitext(f)[1].lower() not in (".out", ".log", "") or os.path.getsize(p) < 200:
                continue
            text = open(p, encoding="utf-8", errors="ignore").read()
            if not re.search(r"EXCITED STATES|STEOM-CCSD RESULTS|Excited State\s+1:", text):
                continue
            mol, g = _names(p)
            if "SOCME BETWEEN TRIPLETS AND SINGLETS" in text:
                socs[(mol, g, p)] = p
                continue
            if mol is None:
                skipped.append(p)
                continue
            key = (mol, functional(p) or "?")
            row = rows.setdefault(key, {"molecule": key[0], "method": key[1]})
            if g.lower() in row:
                skipped.append(p)
                continue
            row[g.lower()] = p
    for (mol, g, p) in socs:
        for (m, _), row in rows.items():
            if mol and (mol == m or mol.startswith(m + "_")) and (g == "S1" or "soc" not in row):
                row["soc"] = p
    funs = [(m, f.split("/")[0]) for m, f in rows]
    for (m, f), row in rows.items():                       # basis in its own column unless it distinguishes two sets
        if len(set(funs)) == len(funs) and "/" in f:
            row["method"], row["basis"] = f.split("/", 1)
    order = lambda k: (k[0], bool(re.match(r"S[CO]S-", k[1], re.I)), k[1])  # noqa: E731  (spin-scaled methods second)
    return [rows[k] for k in sorted(rows, key=order)], skipped


def read_table(path):
    base = os.path.dirname(os.path.abspath(path))
    rows = []
    with open(path, encoding="utf-8-sig", newline="") as fh:
        head = fh.readline()
        fh.seek(0)
        rd = csv.DictReader(fh, delimiter=";" if head.count(";") > head.count(",") else ("\t" if "\t" in head else ","))
        names = {(c or "").strip().lower(): c for c in rd.fieldnames or []}
        if "molecule" not in names or "method" not in names:
            raise ValueError(msg("table_columns", path=path, cols=", ".join(COLUMNS)))
        for k, r in enumerate(rd, 2):
            row = {c: (r.get(names[c]) or "").strip() for c in COLUMNS if c in names}
            if not row["molecule"] or row["molecule"].startswith("#"):
                continue
            for c in ("s0", "s1", "t1", "soc"):
                if row.get(c):
                    q = row[c] if os.path.isabs(row[c]) else os.path.join(base, row[c])
                    if not os.path.exists(q):
                        raise ValueError(msg("table_file", path=path, line=k, col=c, file=row[c]))
                    row[c] = q
            rows.append(row)
    if not rows:
        raise ValueError(msg("table_empty", path=path))
    return rows


def write_table(path, rows):
    base = os.path.dirname(os.path.abspath(path))
    with open(path, "w", newline="", encoding="utf-8-sig") as fh:
        w = csv.writer(fh)
        w.writerow(COLUMNS)
        for r in rows:
            v = []
            for c in COLUMNS:
                x = r.get(c, "")
                if x and c in ("s0", "s1", "t1", "soc"):
                    try:
                        x = os.path.relpath(x, base).replace("\\", "/")
                    except ValueError:
                        pass
                v.append(x)
            w.writerow(v)
    return path


# ---------------------------------------------------------------------------------------------- comparison
def _stat(x):
    x = np.asarray(x, float)
    return {"n": int(x.size), "mean": float(x.mean()), "sd": float(x.std(ddof=1)) if x.size > 1 else None,
            "min": float(x.min()), "max": float(x.max()), "mae": float(np.abs(x).mean())}


def compare(rows, n_triplets=3, reference="", average=True):
    """Full comparison of a table. Returns {"methods", "molecules": {name: {"methods": {m: res}, "dest_exp", …}},
    "pairs", "errors", "inversion", "reference"}; energies in eV."""
    methods, mols = [], {}
    for r in rows:
        if r["method"] not in methods:
            methods.append(r["method"])
        M = mols.setdefault(r["molecule"], {"methods": {}, "vertical": {}})
        for c in ("dest_exp", "k_exp"):
            if r.get(c):
                M[c] = float(r[c])
        for c in ("soc", "series", "note"):
            if r.get(c):
                M[c] = r[c]
        M.setdefault("basis", {})[r["method"]] = r.get("basis") or (r["method"].split("/", 1) + [""])[1]
        sets = {g: read_set(r[g.lower()]) for g in GEOMS if r.get(g.lower())}
        if not sets and r.get("dest_calc"):                # tabulated ΔE_ST (eV), no outputs
            if r["method"] in M["methods"] or r["method"] in M.setdefault("given", {}):
                raise ValueError(msg("twice", mol=r["molecule"], method=r["method"]))
            M["given"][r["method"]] = float(r["dest_calc"])
            continue
        if not sets:
            raise ValueError(msg("no_files", mol=r["molecule"], method=r["method"]))
        M.setdefault("files", {})[r["method"]] = {g: os.path.abspath(r[g.lower()]) for g in sets}
        if r["method"] in M["methods"] or r["method"] in M["vertical"]:
            raise ValueError(msg("twice", mol=r["molecule"], method=r["method"]))
        M["vertical"][r["method"]] = {g: {f"{m}{x['n']}": x["E"] for m in ("S", "T") for x in s[m]}
                                      for g, s in sets.items()}
        if (("S0" in sets and len(sets) > 1) or ("S1" in sets and "T1" in sets)) and all(s["E0_Eh"] is not None for s in sets.values()):
            M["methods"][r["method"]] = adiabatic(sets, n_triplets)
    out = {"methods": methods, "molecules": mols, "pairs": {}, "errors": {}, "inversion": {}, "kinds": {}}
    for kind in ("lowest", "HL"):
        gap = {n: {m: gap_of(x, kind) for m, x in M["methods"].items() if gap_of(x, kind) is not None}
               for n, M in mols.items()}
        if kind == "lowest":
            for n, M in mols.items():
                gap[n].update({m: v for m, v in M.get("given", {}).items() if m not in gap[n]})
        out["kinds"][kind] = gap
        for i, a in enumerate(methods):
            for b in methods[i + 1:]:
                d = {n: g[a] - g[b] for n, g in gap.items() if a in g and b in g}
                if d:
                    out["pairs"].setdefault(kind, []).append({"a": a, "b": b, "by_molecule": d, **_stat(list(d.values()))})
        adia = [m for m in methods if m != reference and any(m in g for g in gap.values())]
        entries = [(m, {n: g[m] for n, g in gap.items() if m in g}) for m in adia]
        if average and len(adia) > 1:
            entries.append(("average", {n: float(np.mean([g[m] for m in adia])) for n, g in gap.items()
                                        if all(m in g for m in adia)}))
        for m, g in entries:
            e = {n: v - mols[n]["dest_exp"] for n, v in g.items() if "dest_exp" in mols[n]}
            if e:
                out["errors"].setdefault(kind, []).append({"method": m, "by_molecule": e, **_stat(list(e.values()))})
        for n, g in gap.items():
            g = {m: v for m, v in g.items() if m != reference}
            neg = [m for m, v in g.items() if v < 0]
            if g:
                out["inversion"].setdefault(kind, {})[n] = {
                    "negative": neg, "positive": [m for m in g if m not in neg],
                    "status": "all" if len(neg) == len(g) else ("some" if neg else "none")}
    out["basis_mixed"] = _basis_mixed(methods, mols)
    if reference:
        if reference not in methods:
            raise ValueError(msg("no_reference", ref=reference, have=", ".join(methods)))
        ref = {}
        for m in methods:
            if m == reference:
                continue
            dev = {}
            for n, M in mols.items():
                a, b = M["vertical"].get(m), M["vertical"].get(reference)
                if not a or not b:
                    continue
                g = next((g for g in GEOMS if g in a and g in b), None)
                if g is None:
                    continue
                d = {s: a[g][s] - b[g][s] for s in ("S1", "T1", "T2") if s in a[g] and s in b[g]}
                if "S1" in d and "T1" in d:
                    d["dEST"] = d["S1"] - d["T1"]
                dev[n] = {"geometry": g, **d}
            if dev:
                ref[m] = {"by_molecule": dev, **{s: _stat([v[s] for v in dev.values() if s in v])
                                                 for s in ("S1", "T1", "T2", "dEST") if any(s in v for v in dev.values())}}
        out["reference"] = {"method": reference, "deviations": ref}
    return out


def _basis_mixed(methods, mols):
    """{method: {basis: [molecules]}} when the basis sets differ between methods or molecules, else {}."""
    use = {}
    for n, M in mols.items():
        for m, b in M["basis"].items():
            if b:
                use.setdefault(m, {}).setdefault(b, []).append(n)
    return use if len({b.lower() for u in use.values() for b in u}) > 1 else {}


def basis_text(use):
    return "; ".join(f"{m}: " + ", ".join(f"{b} ({', '.join(n)})" for b, n in u.items()) for m, u in use.items())


def gap_of(res, kind):
    """ΔE_ST of one record with the lowest ('lowest': the energy order of dh-energies) or the H→L triplet ('HL')."""
    if kind == "lowest":
        return res["dEST"]
    hl = res["character"].get("HL")
    if not hl or hl["note"].get(hl["from"]) == "weak":       # no triplet has a leading H→L character: no such gap
        return None
    return hl["dEST"]


def table_rows(cmp_):
    """Flat rows for the CSV (eV)."""
    out = []
    for n, M in cmp_["molecules"].items():
        for m, x in M["methods"].items():
            hl = x["character"].get("HL") or {}
            tr = x["character"].get("tracked") or []
            r = {"molecule": n, "method": m, "E_S1_eV": x["E_S1"], "E_T1_eV": x["E_T1"],
                 "E_T2_eV": x.get("E_T2"), "E_T3_eV": x.get("E_T3"), "dEST_lowest_eV": x["dEST"],
                 "E_T_HL_eV": hl.get("E"), "HL_is_lowest": hl.get("is_lowest"), "dEST_HL_eV": gap_of(x, "HL"),
                 "HL_state": "/".join(f"{g}:{s}" for g, s in (hl.get("state") or {}).items()),
                 "HL_note": "/".join(f"{g}:{s}" for g, s in (hl.get("note") or {}).items()),
                 "E_T2_tracked_eV": tr[1]["E"] if len(tr) > 1 else None, "dEST_vertical_S0_eV": x["dEST_vertical_S0"],
                 "dEST_exp_eV": M.get("dest_exp"), "basis": M.get("basis", {}).get(m)}
            out.append(r)
        for m, v in M.get("given", {}).items():
            out.append({**dict.fromkeys(("molecule", "method", "E_S1_eV", "E_T1_eV", "E_T2_eV", "E_T3_eV", "dEST_lowest_eV",
                                         "E_T_HL_eV", "HL_is_lowest", "dEST_HL_eV", "HL_state", "HL_note", "E_T2_tracked_eV",
                                         "dEST_vertical_S0_eV", "dEST_exp_eV", "basis")),
                        "molecule": n, "method": m, "dEST_lowest_eV": v, "HL_note": "tabulated",
                        "dEST_exp_eV": M.get("dest_exp"), "basis": M.get("basis", {}).get(m)})
    return out


def write_csv(path, rows):
    with open(path, "w", newline="", encoding="utf-8-sig") as fh:
        w = csv.writer(fh)
        w.writerow(list(rows[0]))
        for r in rows:
            w.writerow([f"{v:.4f}" if isinstance(v, float) else ("" if v is None else v) for v in r.values()])
    return path


def write_json(path, obj):
    with open(path, "w", encoding="utf-8") as fh:
        json.dump(obj, fh, indent=1, ensure_ascii=False, default=float)
    return path


def markdown(cmp_):
    """Summary tables in the interface language."""
    f = lambda v: "—" if v is None else f"{1000 * v:+.0f}"  # noqa: E731
    L = ["## " + msg("md_gaps"), "", msg("md_gaps_head"), "|---|---|---|---|---|---|---|---|"]
    for n, M in cmp_["molecules"].items():
        for m, x in M["methods"].items():
            hl = x["character"].get("HL")
            st = "—"
            if hl:
                st = "/".join(hl["state"][g] for g in ("S1", "T1") if g in hl["state"])
                if hl["note"]:
                    st += " " + msg("hl_uncertain" if gap_of(x, "HL") is not None else "hl_weak", w=f"{100 * hl['weight'][hl['from']]:.0f}")
            q = "*" if x.get("zero") == "S1" else ""
            L.append(f"| {n} | {m} | {x['E_S1']:.3f}{q} | {x['E_T1']:.3f}{q} | {f(x['dEST'])} | {f(gap_of(x, 'HL'))}"
                     f" | {st} | {f(M.get('dest_exp'))} |")
        for m, v in M.get("given", {}).items():
            L.append(f"| {n} | {m}† | — | — | {f(v)} | — | — | {f(M.get('dest_exp'))} |")
    if any(M.get("given") for M in cmp_["molecules"].values()):
        L += ["", msg("given")]
    if cmp_.get("basis_mixed"):
        L += ["", msg("basis_mixed", b=basis_text(cmp_["basis_mixed"]))]
    if any(x.get("zero") == "S1" for M in cmp_["molecules"].values() for x in M["methods"].values()):
        L += ["", msg("no_s0")]
    for kind in ("lowest", "HL"):
        P, E = cmp_["pairs"].get(kind), cmp_["errors"].get(kind)
        if P:
            L += ["", "## " + msg("md_pairs", kind=msg("kind_" + kind)), "", msg("md_pairs_head"), "|---|---|---|---|---|"]
            L += [f"| {p['a']} − {p['b']} | {p['n']} | {f(p['mean'])} | {f(p['sd']).lstrip('+')} | {f(p['min'])} … {f(p['max'])} |"
                  for p in P]
        if E:
            L += ["", "## " + msg("md_err", kind=msg("kind_" + kind)), "", msg("md_err_head"), "|---|---|---|---|---|"]
            L += [f"| {msg('average') if e['method'] == 'average' else e['method']} | {e['n']} | {f(e['mean'])} | "
                  f"{1000 * e['mae']:.0f} | {f(e['sd']).lstrip('+')} |" for e in E]
    some = {n: v for n, v in cmp_["inversion"].get("lowest", {}).items() if v["status"] != "none"}
    if some:
        L += ["", "## " + msg("md_inv"), ""]
        for n, v in some.items():
            key = "inv_all" if v["status"] == "all" else "inv_some"
            t = msg(key, mol=n, neg=", ".join(v["negative"]), pos=", ".join(v["positive"]))
            x = cmp_["molecules"][n].get("dest_exp")
            if x is not None and x > 0:
                t += msg("inv_exp", exp=f"{1000 * x:+.0f}")
            L.append("- " + t)
    R = cmp_.get("reference")
    if R:
        L += ["", "## " + msg("md_ref", ref=R["method"]), "", msg("md_ref_head"), "|---|---|---|---|---|---|"]
        for m, d in R["deviations"].items():
            for n, v in d["by_molecule"].items():
                L.append(f"| {n} | {m} | {v['geometry']} | {f(v.get('S1'))} | {f(v.get('T1'))} | {f(v.get('dEST'))} |")
            L.append(f"| **{msg('mean')}** | {m} | | " + " | ".join(f(d[s]["mean"]) if s in d else "—"
                                                                   for s in ("S1", "T1", "dEST")) + " |")
    return "\n".join(L) + "\n"


# ---------------------------------------------------------------------------------------------- figures
COLORS = ["#257de0", "#f47230", "#00b894", "#f2a600", "#6a4ce2", "#ec4647"]
INK, SOFT, GRID = "#191919", "#666666", "#e4e4e4"
MARK = ["o", "s", "^", "D", "v", "P"]


def rc():
    from .plots import STYLE
    return {**STYLE, "font.size": 9, "axes.linewidth": 0.9, "xtick.direction": "out", "ytick.direction": "out",
            "text.color": INK, "axes.labelcolor": INK, "axes.edgecolor": INK, "xtick.color": INK, "ytick.color": INK,
            "pdf.fonttype": 42}


def save(fig, path, dpi=400):
    """PNG for viewing and a vector PDF for the journal."""
    fig.savefig(path, dpi=dpi, bbox_inches="tight", facecolor="white")
    fig.savefig(os.path.splitext(path)[0] + ".pdf", bbox_inches="tight", facecolor="white")
    return path


def fig_gaps(cmp_, path, kind="lowest", note=""):
    """Computed against measured ΔE_ST with the diagonal; MAE in the legend. Returns None without measured values."""
    import matplotlib
    from matplotlib.figure import Figure
    E = cmp_["errors"].get(kind)
    if not E:
        return None
    with matplotlib.rc_context(rc()):
        fig = Figure(figsize=(3.5, 3.4))
        ax = fig.subplots()
        xs, ys = [], []
        solid = [e for e in E if e["method"] != "average"]
        for k, e in enumerate(E):
            x = [1000 * cmp_["molecules"][n]["dest_exp"] for n in e["by_molecule"]]
            y = [xi + 1000 * v for xi, v in zip(x, e["by_molecule"].values())]
            avg = e["method"] == "average"
            ax.plot(x, y, "D" if avg else MARK[k % len(MARK)], ms=6, ls="none", mew=1.2 if avg else 0.8,
                    mfc="white" if avg else COLORS[k % len(COLORS)], mec=INK if avg else "white", zorder=4 if avg else 3,
                    label=("average" if avg else e["method"]) + f" (MAE {1000 * e['mae']:.0f} meV)")
            xs += x
            ys += y
        for n in {n for e in E for n in e["by_molecule"]}:         # the methods of one molecule joined, name on top
            x = 1000 * cmp_["molecules"][n]["dest_exp"]
            y = [x + 1000 * e["by_molecule"][n] for e in solid if n in e["by_molecule"]]
            if not y:
                continue
            ax.plot([x, x], [min(y), max(y)], color=SOFT, lw=0.7, zorder=1)
            ax.annotate(n, (x, max(y)), xytext=(0, 6), textcoords="offset points", ha="center", fontsize=7, color=SOFT)
        lo, hi = min(xs + ys + [0]), max(xs + ys + [0])
        pad = 0.10 * (hi - lo) + 10
        xl = (min(xs) - 0.5 * pad - 10, max(xs) + 0.5 * pad + 10)
        ax.plot([lo - pad, hi + pad], [lo - pad, hi + pad], color=INK, lw=0.9, ls="--", zorder=0)
        ax.axhline(0, color=GRID, lw=0.9, zorder=0)
        ax.set_xlim(*xl)
        ax.set_ylim(lo - pad, hi + 1.4 * pad)
        ax.set_xlabel("Measured ΔE$_{ST}$ / meV")
        ax.set_ylabel("Calculated ΔE$_{ST}$ / meV")
        ax.legend(frameon=False, fontsize=7, loc="upper center", bbox_to_anchor=(0.5, -0.17), ncol=1)
        foot = [note] if note else []
        if cmp_.get("basis_mixed"):
            foot.append("Basis sets differ. " + basis_text(cmp_["basis_mixed"]))
        if foot:
            import textwrap
            ax.text(0.5, -0.30 - 0.055 * len(E), "\n".join(q for t in foot for q in textwrap.wrap(t, 66)),
                    transform=ax.transAxes, ha="center", va="top", fontsize=5.8, color=SOFT)
        return save(fig, path)


def fig_levels(cmp_, path, molecules=None, n_triplets=3):
    """Per molecule the S1 and T1 geometries: S1 and T1 … Tn of up to two methods (first solid, second dashed) with
    the leading transition."""
    import matplotlib
    from matplotlib.figure import Figure
    names = [n for n, M in cmp_["molecules"].items() if M["methods"] and (not molecules or n in molecules)]
    if not names:
        return None
    ms = [m for m in cmp_["methods"] if any(m in cmp_["molecules"][n]["methods"] for n in names)][:2]
    nc = min(len(names), 3)
    nr = -(-len(names) // nc)
    if any(x.get("zero") == "S1" for n in names for x in cmp_["molecules"][n]["methods"].values()):
        import copy                                        # one zero for all methods: the ground state at the S1 geometry
        cmp_ = copy.deepcopy(cmp_)
        for n in names:
            for x in cmp_["molecules"][n]["methods"].values():
                z = x["character"]["levels"].get("S1", {"dE0": 0.0})["dE0"]
                for g in x["character"]["levels"].values():
                    for q in g["states"]:
                        q["E"] -= z
    with matplotlib.rc_context(rc()):
        fig = Figure(figsize=((4.3 if len(ms) == 2 else 3.6) * nc, 3.3 * nr))
        axs = np.atleast_1d(fig.subplots(nr, nc, squeeze=False)).ravel()
        for ax, n in zip(axs, names):
            allE = []
            for im, m in enumerate(ms):
                x = cmp_["molecules"][n]["methods"].get(m)
                if x is None:
                    continue
                for ig, g in enumerate(("S1", "T1")):
                    lv = x["character"]["levels"].get(g)
                    if not lv:
                        continue
                    left = len(ms) == 2 and im == 0                     # two methods: marks side by side, labels outside
                    x0 = ig * (1.9 if len(ms) == 2 else 1.55) + (0.62 + 0.27 * im if len(ms) == 2 else 0.0)
                    items = [s for s in lv["states"] if s["state"] == "S1" or (s["state"][0] == "T" and
                                                                               int(s["state"][1:]) <= n_triplets)]
                    ys = _spread([s["E"] for s in items], 0.045 * _span(cmp_, n, ms, n_triplets))
                    for s, yt in zip(items, ys):
                        col = COLORS[0] if s["state"][0] == "S" else COLORS[1]
                        ax.plot([x0, x0 + 0.24], [s["E"]] * 2, color=col, lw=2, ls="-" if im == 0 else (0, (2.2, 1.2)),
                                solid_capstyle="butt")
                        xa, xb = (x0, x0 - 0.05) if left else (x0 + 0.24, x0 + 0.29)
                        ax.plot([xa, xb], [s["E"], yt], color=SOFT, lw=0.5)
                        ax.text(xb + (-0.01 if left else 0.01), yt, f"{s['state']} {s['label']}", fontsize=5.4, va="center",
                                ha="right" if left else "left", color=INK)
                        allE.append(s["E"])
            if allE:
                sp = max(max(allE) - min(allE), 0.1)
                ax.set_ylim(min(allE) - 0.08 * sp, max(allE) + 0.08 * sp)
            ax.set_xlim(-0.08, 3.6 if len(ms) == 2 else 3.0)
            ax.set_xticks([0.875, 2.775] if len(ms) == 2 else [0.45, 2.0], ["S$_1$ geometry", "T$_1$ geometry"])
            ax.tick_params(axis="x", length=0)
            ax.set_title(n, fontsize=9, loc="left")
            for sp_ in ("top", "right", "bottom"):
                ax.spines[sp_].set_visible(False)
        for k, ax in enumerate(axs):
            if k >= len(names):
                ax.set_visible(False)
            elif k % nc == 0:
                rel = any(x.get("zero") == "S1" for n in names for x in cmp_["molecules"][n]["methods"].values())
                ax.set_ylabel("Energy above S$_0$ at the S$_1$ geometry / eV" if rel else "Energy above S$_0$ minimum / eV")
        from matplotlib.lines import Line2D
        h = [Line2D([], [], color=COLORS[0], lw=2, label="singlet"), Line2D([], [], color=COLORS[1], lw=2, label="triplet")]
        h += [Line2D([], [], color=INK, lw=1.6, ls="-" if i == 0 else (0, (2.2, 1.2)), label=m) for i, m in enumerate(ms)]
        fig.tight_layout()
        fig.legend(handles=h, loc="upper center", bbox_to_anchor=(0.5, 0.0), ncol=4, frameon=False, fontsize=7.5)
        return save(fig, path)


def _span(cmp_, n, ms, nt):
    e = [s["E"] for m in ms if m in cmp_["molecules"][n]["methods"]
         for g in ("S1", "T1") for s in cmp_["molecules"][n]["methods"][m]["character"]["levels"].get(g, {"states": []})["states"]
         if s["state"] == "S1" or (s["state"][0] == "T" and int(s["state"][1:]) <= nt)]
    return max(max(e) - min(e), 0.1) if e else 0.1


def _spread(y, d):
    """Label heights at least d apart, close to y (order kept)."""
    o = np.argsort(y)
    z = np.array(y, float)[o]
    for _ in range(200):
        moved = False
        for i in range(len(z) - 1):
            g = z[i + 1] - z[i]
            if g < d - 1e-9:
                z[i] -= (d - g) / 2
                z[i + 1] += (d - g) / 2
                moved = True
        if not moved:
            break
    out = np.empty(len(z))
    out[o] = z
    return out


# ---------------------------------------------------------------------------------------------- (D) decomposition
TERMS = ("v_ext", "v_int", "v3", "u")
TERM_LABEL = {"v_ext": "v(ext)", "v_int": "v(int)", "v3": "v(3)", "u": "u"}


def decompose(items, triplet="lowest"):
    """items: [(name, output)]. S1 and one triplet per molecule (lowest after the correction, or the H→L triplet):
    terms, (D), and the singlet − triplet differences (eV)."""
    from .orcaio import read_d_decomposition
    out = []
    for name, path in items:
        d = read_d_decomposition(path)
        if not d["S"] or not d["T"]:
            raise ValueError(msg("need_st", path=path))
        homo = d["homo"]
        for m in ("S", "T"):
            for x in d[m]:
                c = _rel(x["conf"], homo) if homo is not None else {}
                x["label"], x["wHL"] = label(c), (c.get((0, 0), 0.0) ** 2 if c else None)
                x["conf"] = None
        s, t, note = d["S"][0], d["T"][0], ""
        if triplet == "HL":
            t2, note = pick_hl(d["T"])
            t = t2 or t
        if not s["terms"] or not t["terms"]:
            raise ValueError(msg("no_terms", path=path))
        # lowest triplet before the correction, for the change caused by (D)
        t0 = min(d["T"], key=lambda x: x["E_TDA"])
        s0 = min(d["S"], key=lambda x: x["E_TDA"])
        out.append({"molecule": name, "path": str(path), "S": s, "T": t, "note": note, "scaling": d["scaling"],
                    "states": {"S": d["S"], "T": d["T"]}, "dEST_TDA": s0["E_TDA"] - t0["E_TDA"],
                    "dEST": d["S"][0]["E"] - d["T"][0]["E"], "dEST_pair_TDA": s["E_TDA"] - t["E_TDA"],
                    "dEST_pair": s["E"] - t["E"], "dD": s["D"] - t["D"],
                    "dterms": {k: s["terms"][k] - t["terms"][k] for k in TERMS}, "warnings": d["warnings"]})
    return out


def decomp_rows(dec):
    rows = []
    for r in dec:
        for m in ("S", "T"):
            for x in r["states"][m]:
                rows.append({"molecule": r["molecule"], "state": f"{m}{x['n']}", "tda_root": x["root"],
                             "character": x["label"], "E_TDA_eV": x["E_TDA"], "D_eV": x["D"], "E_eV": x["E"],
                             **{k + "_eV": x["terms"].get(k) for k in TERMS}})
    return rows


def fig_decomp(dec, path):
    """Stacked terms of the (D) correction, S1 and the triplet side by side; the net (D) as a black marker with its
    value."""
    import matplotlib
    from matplotlib.figure import Figure
    col = {"v_ext": COLORS[0], "v_int": COLORS[1], "v3": COLORS[3], "u": COLORS[2]}
    with matplotlib.rc_context(rc()):
        fig = Figure(figsize=(max(3.4, 1.35 * len(dec) + 1.0), 3.4))
        ax = fig.subplots()
        ticks, labs = [], []
        for k, r in enumerate(dec):
            for j, m in enumerate(("S", "T")):
                x = k * 1.2 + (j - 0.5) * 0.46
                up = dn = 0.0
                for t in TERMS:
                    v = r[m]["terms"][t]
                    b = up if v >= 0 else dn
                    ax.bar(x, v, 0.40, bottom=b, color=col[t], edgecolor="white", lw=0.8, zorder=2,
                           label=TERM_LABEL[t] if k == 0 and j == 0 else None)
                    if v >= 0:
                        up += v
                    else:
                        dn += v
                ax.plot([x], [r[m]["D"]], "D", ms=5, color=INK, mec="white", mew=0.8, zorder=4,
                        label="net (D)" if k == 0 and j == 0 else None)
                ax.text(x, up + 0.05, f"{r[m]['D']:+.2f}", ha="center", va="bottom", fontsize=7)
                ticks.append(x)
                labs.append(f"{m}$_{{{r[m]['n']}}}$")
            ax.text(k * 1.2, -0.13, r["molecule"], transform=ax.get_xaxis_transform(), ha="center", va="top", fontsize=8)
        ax.axhline(0, color=INK, lw=0.8, zorder=3)
        lo, hi = ax.get_ylim()
        ax.set_ylim(lo, hi + 0.06 * (hi - lo))
        ax.set_xticks(ticks, labs)
        ax.tick_params(axis="x", length=0)
        ax.set_ylabel("Contribution to the (D) correction / eV")
        ax.legend(frameon=False, fontsize=7, ncol=5, loc="upper center", bbox_to_anchor=(0.5, -0.2), columnspacing=1.0,
                  handletextpad=0.4)
        return save(fig, path)
