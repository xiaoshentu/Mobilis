"""Rule-based screening and ranking of a set of molecules (screen).

Input: a table with one row per molecule (csv; column names case-insensitive), and/or JSON outputs of ct-number,
multipole and omega-read collected from folders and merged by molecule name (the file name up to the first '_' or
'.', or --name-regex). Recognised columns (eV unless noted): IE, EA (gas phase or PCM), IE_solid, EA_solid,
S1, T1, T2 …, CT_S1, CT_T1, CT_T2 …, f_S1, dipole (D), Qpi (theta_normal, D·Å), omega.

Derived quantities:
    dEST = S1 − T1
    EL_eV = S1 − δ (--el-shift δ; Lin 2021 calibrate δ = E_S1 − E_EL,max = 0.266 eV on CzDBA), EL_nm = 1239.84 / EL_eV
    tn_ok: a triplet Tn (n ≥ 1) with |S1 − Tn| < window and |CT_S1 − CT_Tn| > dCT (--tn-window, --tn-dct)

Rules: --rule 'IE<=6.2' 'dEST<0.1' 'dipole<2' … (operators < <= > >=; ==1 for flags such as tn_ok). A molecule
passes when every rule whose quantity is known holds; unknown quantities are reported (--strict: unknown fails).

Presets:
    tadf-single-layer   Lin et al., Front. Chem. 9, 800027 (2021): IE ≤ 6.2 and EA ≥ 2.0 (PCM ε = 3), ΔEST < 0.1,
                        tn_ok (0.1 eV, ΔCT 0.5), dipole < 2 D (centrosymmetric design; the threshold is a choice)
    trap-free-film      Kotadiya et al., Nat. Mater. 18, 1182 (2019): solid-state IE ≤ 6.0, EA ≥ 3.6 eV
                        (window in which water / oxygen do not trap carriers)"""
import csv
import glob
import json
import os
import re

import numpy as np

PRESETS = {
    "tadf-single-layer": ["IE<=6.2", "EA>=2.0", "dEST<0.1", "tn_ok==1", "dipole<2"],
    "trap-free-film": ["IE_solid<=6.0", "EA_solid>=3.6"],
}
_RULE = re.compile(r"^\s*([A-Za-z_][\w]*)\s*(<=|>=|==|<|>)\s*(-?[\d.]+(?:[eE][-+]?\d+)?)\s*$")
_ALIASES = {"ip": "ie", "ie_gas": "ie", "ea_gas": "ea", "ip_solid": "ie_solid", "mu": "dipole", "dipole_d": "dipole",
            "theta_normal_da": "qpi", "q_pi": "qpi", "es1": "s1", "et1": "t1", "s1_ev": "s1", "t1_ev": "t1",
            "dest_ev": "dest"}


def parse_rule(s):
    m = _RULE.match(s)
    if not m:
        raise ValueError(f"invalid rule {s!r}: expected quantity<value (operators < <= > >= ==)")
    return m.group(1).lower(), m.group(2), float(m.group(3))


def _key(k):
    k = k.strip().lower()
    return _ALIASES.get(k, k)


def read_table(path):
    rows = {}
    with open(path, encoding="utf-8-sig") as fh:
        for r in csv.DictReader(fh):
            d = {}
            name = None
            for k, v in r.items():
                if k is None:
                    continue
                kk = _key(k)
                if kk in ("name", "molecule", "system", "id"):
                    name = (v or "").strip()
                    continue
                try:
                    d[kk] = float(v)
                except (TypeError, ValueError):
                    if v not in (None, ""):
                        d[kk] = v
            if not name:
                name = f"#{len(rows) + 1}"
            rows.setdefault(name, {}).update(d)
    return rows


def _name(path, regex=None):
    b = os.path.basename(path)
    if regex:
        m = re.search(regex, b)
        if m:
            return m.group(1) if m.groups() else m.group(0)
    return re.split(r"[_.]", b, 1)[0]


def collect(folders, regex=None):
    """Values from ct-number (*ct*.json), multipole (*multipole*.json) and omega-read (omega_tuning.json) outputs."""
    rows = {}
    for d in folders:
        files = glob.glob(os.path.join(d, "**", "*.json"), recursive=True) if os.path.isdir(d) else [d]
        for f in files:
            try:
                j = json.load(open(f, encoding="utf-8"))
            except (ValueError, OSError, UnicodeDecodeError):
                continue
            if not isinstance(j, dict):
                continue
            nm = _name(f, regex)
            r = rows.setdefault(nm, {})
            if "states" in j and isinstance(j["states"], list) and j["states"] and "CT" in j["states"][0]:
                for s in j["states"]:
                    lab = s.get("label", "").lower()
                    if lab:
                        r[lab] = s["E_eV"]
                        r["ct_" + lab] = s["CT"]
                        if lab == "s1":
                            r["f_s1"] = s.get("f")
            elif "dipole_D" in j:
                r["dipole"] = j["dipole_D"]
                if "theta_normal_DA" in j:
                    r["qpi"] = j["theta_normal_DA"]
            elif "best" in j and "rows" in j and isinstance(j.get("best"), dict):
                r["omega"] = j["best"].get("omega")
                ok = [x for x in j["rows"] if x.get("complete")]
                if ok:
                    k = int(np.argmin([abs(x["omega"] - j["best"]["omega"]) for x in ok]))
                    r.setdefault("ie", ok[k]["IP_eV"])
                    r.setdefault("ea", ok[k]["EA_eV"])
    return rows


def derive(r, el_shift=None, window=0.1, dct=0.5):
    if "s1" in r and "t1" in r and "dest" not in r:
        r["dest"] = r["s1"] - r["t1"]
    if el_shift is not None and "s1" in r:
        r["el_ev"] = r["s1"] - el_shift
        r["el_nm"] = 1239.84198 / r["el_ev"] if r["el_ev"] > 0 else float("nan")
    if "s1" in r and "ct_s1" in r:
        ok = None
        for k in sorted(r):
            m = re.fullmatch(r"t(\d+)", k)
            if not m or ("ct_" + k) not in r:
                continue
            if abs(r["s1"] - r[k]) < window:
                hit = abs(r["ct_s1"] - r["ct_" + k]) > dct
                ok = bool(ok) or hit
            elif ok is None:
                ok = False
        if ok is not None:
            r["tn_ok"] = 1.0 if ok else 0.0
    return r


def apply_rules(rows, rules, strict=False):
    out = []
    for name, r in rows.items():
        failed, unknown = [], []
        for q, op, v in rules:
            x = r.get(q)
            if x is None or (isinstance(x, float) and np.isnan(x)) or isinstance(x, str):
                unknown.append(q)
                continue
            ok = {"<": x < v, "<=": x <= v, ">": x > v, ">=": x >= v, "==": abs(x - v) < 1e-9}[op]
            if not ok:
                failed.append(f"{q}{op}{v:g} ({x:.3g})")
        passed = not failed and not (strict and unknown)
        out.append({"name": name, "pass": passed, "failed": failed, "unknown": unknown, "values": r})
    return out


def rank(results, key=None, descending=False):
    def k(x):
        v = x["values"].get(key) if key else None
        return (not x["pass"], len(x["failed"]),
                (-v if descending else v) if isinstance(v, (int, float)) else float("inf"), x["name"])
    return sorted(results, key=k)


def write_csv(results, path):
    cols = sorted({c for r in results for c in r["values"]})
    with open(path, "w", newline="", encoding="utf-8") as fh:
        w = csv.writer(fh)
        w.writerow(["name", "pass", "failed", "unknown"] + cols)
        for r in results:
            w.writerow([r["name"], int(r["pass"]), "; ".join(r["failed"]), "; ".join(r["unknown"])] +
                       [("" if r["values"].get(c) is None else r["values"][c]) for c in cols])
    return path


def figure(results, out):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    pts = [(r["values"]["s1"], r["values"]["dest"], r["pass"]) for r in results
           if isinstance(r["values"].get("s1"), float) and isinstance(r["values"].get("dest"), float)]
    if not pts:
        return None
    a = np.array([(p[0], p[1]) for p in pts])
    ok = np.array([p[2] for p in pts])
    fig, ax = plt.subplots(figsize=(4.2, 3.3))
    ax.scatter(a[~ok, 0], a[~ok, 1], s=10, color="0.7", label="fail")
    ax.scatter(a[ok, 0], a[ok, 1], s=14, color="#C8423B", label="pass")
    ax.set_xlabel("E(S1) / eV")
    ax.set_ylabel("ΔE_ST / eV")
    ax.legend(frameon=False, fontsize=7)
    for sp in ("top", "right"):
        ax.spines[sp].set_visible(False)
    fig.tight_layout()
    fig.savefig(out, dpi=300, facecolor="white")
    plt.close(fig)
    return out
