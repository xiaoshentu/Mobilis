# -*- coding: utf-8 -*-
"""ORCA as a complete data source for the photophysics chain.

    read_excited(path)        TDA / TD-DFT / CIS singlets and triplets of the last excited-state calculation:
                              energies, configurations i → a with their amplitudes c (ORCA prints "(c= …)" for TDA
                              and CIS), and, for double hybrids or CIS(D), the (D)-corrected excitation energies
    read_soc_full(path)       ⟨S_m|H_SO|T_n⟩ of a DOSOC calculation: complex Cartesian components (Z, X, Y) and the
                              root-sum-square √Σ|·|² used in the rates
    write_soc_table(...)      the couplings as a plain table read by tadf --soc-file / ht-read (optionally relabelled
                              by a state-match map)
    ground_energy(path)       last FINAL SINGLE POINT ENERGY (for double hybrids the total ground-state energy with the
                              MP2-type term)
    zpe_from_hessian(path)    zero-point energy ½Σħω from any Hessian file Mobilis reads (ORCA .hess, Gaussian fchk or
                              freq log)

The (D) correction. A double-hybrid TDA calculation first solves the TDA problem with the hybrid part and then adds a
perturbative doubles correction to every root. The corrected energies are recognised in two layouts:
(1) a table after a header that mentions the doubles / (D) correction with, per root, the uncorrected energy, the
correction and the corrected energy (the row is accepted only when uncorrected + correction = corrected within the
print precision and the uncorrected value is one of the roots); (2) the state list printed a second time after such a
header with other energies. If no correction is found the plain TDA energies are returned with a warning, so a
hybrid run is never mistaken for a double-hybrid one.
"""
import os
import re

import numpy as np

HARTREE_EV = 27.211386245988
AU_CM = 219474.6313705
_NUM = r"[-+]?(?:\d+\.\d*|\.\d+|\d+)(?:[EeDd][-+]?\d+)?"
_STATE = re.compile(r"^\s*STATE\s+(\d+):\s+E=\s*(-?[\d.]+)\s+au\s+(-?[\d.]+)\s+eV")
_CONF = re.compile(r"^\s*(\d+)([ab]?)\s*->\s*(\d+)([ab]?)\s*:\s*([-\d.Ee+]+)(?:\s*\(c=\s*([-\d.Ee+]+)\s*\))?")
_BLOCK = re.compile(r"(TD-DFT/TDA|TD-DFT|CIS|RPA)[ -]?EXCITED STATES\s*\((SINGLETS|TRIPLETS)\)|"
                    r"(TD-DFT/TDA|TD-DFT|CIS)-EXCITED STATES\s*\((SINGLETS|TRIPLETS)\)", re.I)
_D_HEAD = re.compile(r"\(D\)|DOUBLES\s+CORR|DOUBLE[- ]HYBRID|CIS\(D\)", re.I)
DH_FUNCTIONALS = ("B2PLYP", "B2GP-PLYP", "B2GPPLYP", "DSD-", "PWPB95", "PBE0-DH", "PBE0-2", "WB2PLYP", "WB2GP-PLYP",
                  "WB88PP86", "WPBEPP86", "SCS-PBE-QIDH", "SOS-PBE-QIDH", "PBE-QIDH", "RSX-QIDH", "RSX-0DH",
                  "B2K-PLYP", "B2T-PLYP", "MPW2PLYP", "SCS-WB2", "SOS-WB2", "SCS-B2", "SOS-B2", "SCS-PBE0-2",
                  "REVDSD", "DSDPBEP86", "RI-CIS(D)")


def _f(x):
    return float(x.replace("D", "E").replace("d", "e"))


# ---------------------------------------------------------------------------------------------- excited states
def _parse_lists(lines):
    """All state lists: [(line index, 'S'|'T', [{n, E_au, E_eV, conf{(i, a): c}, weight{(i, a): w}, signed}])]."""
    out = []
    i = 0
    n = len(lines)
    while i < n:
        m = _BLOCK.search(lines[i])
        if not m:
            i += 1
            continue
        mult = "T" if "TRIPLET" in lines[i].upper() else "S"
        start = i
        i += 1
        states, cur = [], None
        while i < n:
            ln = lines[i]
            s = _STATE.match(ln)
            if s:
                cur = {"n": int(s.group(1)), "E_au": float(s.group(2)), "E_eV": float(s.group(3)), "conf": {},
                       "weight": {}, "signed": True}
                if "Mult 3" in ln and mult == "S":
                    cur["mult_line"] = 3
                states.append(cur)
                i += 1
                continue
            c = _CONF.match(ln)
            if c and cur is not None:
                key = (int(c.group(1)), int(c.group(3)))
                w = _f(c.group(5))
                cur["weight"][key] = cur["weight"].get(key, 0.0) + w
                if c.group(6) is not None:
                    cur["conf"][key] = cur["conf"].get(key, 0.0) + _f(c.group(6))
                else:
                    cur["conf"][key] = float(np.sqrt(max(w, 0.0)))
                    cur["signed"] = False
                i += 1
                continue
            st_ = ln.strip()
            if not st_ or st_.startswith(("-", "*", "Sym")) or st_.lower().startswith(("the weight", "note")):
                if _BLOCK.search(ln):
                    break
                i += 1
                continue
            if states or i - start > 12:
                break
            i += 1
        if states:
            # ORCA 6 numbers the triplet roots after the singlets (STATE 11… for nroots 10): count each list from 1 and
            # keep ORCA's number (the SOCME table and gradients use 1…nroots)
            first = min(st["n"] for st in states)
            for st in states:
                st["n_orca"] = st["n"]
                st["n"] = st["n"] - first + 1
            out.append((start, mult, states))
    return out


# "Contributions to the SCS/SOS-CIS(D) correction(s) (in eV)" for the spin-scaled functionals and "Contributions to the
# (D) correction(s) (in eV)" for the others (wB2GP-PLYP, B2PLYP …)
_D_CONTRIB = re.compile(r"Contributions to the\s+(?:\S+\s*)?\(D\)\s+correction|Contributions to the .*CIS\(D\) correction",
                        re.I)
_D_COLS = {"v(ext)": "v_ext", "v(int)": "v_int", "v(3)": "v3", "triples": "triples", "u": "u"}
_D_UNSC = re.compile(r"^\s*(?:scs|sos|\(d\)|d|os|ss)?\s*(\d+)((?:\s+-?\d*\.\d+){10})\s*$", re.I)


def _d_mult(lines, h):
    """Multiplicity of the (D) table at line h: the state list printed after it, else the header above it."""
    for ln in lines[h:h + 400]:
        m = _BLOCK.search(ln)
        if m:
            return "T" if "TRIPLET" in ln.upper() else "S"
        if ln is not lines[h] and _D_CONTRIB.search(ln):
            break
    for ln in lines[max(0, h - 400):h][::-1]:
        u = ln.upper()
        if "DOUBLES CORRECTION" in u or "ENTERING TRIPLET" in u:
            return "T" if "TRIPLET" in u else "S"
    return "S"


def _d_records(lines):
    """{('S'|'T', TDA root from 1): {"final", "init", "total" (eV), "terms": {v_ext, v_int, v3, u} (eV)}} of the last (D)
    table of each multiplicity. The columns are taken from the header line. The title says eV for every functional, but the
    spin-scaled ones (SCS/SOS) print the four terms in hartree and the others (wB2GP-PLYP …) in eV: the unit is
    decided for the whole table by v(ext) + v(int) + v(3) + u = Total. The triplets are numbered from 0 or after the
    singlets (5 … 9): the roots are counted from the first row."""
    out = {}
    for h, ln in enumerate(lines):
        if not _D_CONTRIB.search(ln):
            continue
        mult = _d_mult(lines, h)
        rows, cols, unscaled = {}, [], {}
        for k, row in enumerate(lines[h + 1:h + 300]):
            v = row.split()
            if v and v[0].upper() == "STATE" and not rows:
                cols = [_D_COLS.get(x.lower()) for x in v[4:]]
                continue
            if len(v) >= 4 and re.fullmatch(r"\d+", v[0]):
                try:
                    x = [float(y) for y in v[1:]]
                except ValueError:
                    break
                rec = {"final": x[0], "init": x[1], "total": x[2], "terms": {}}
                if cols and len(cols) == len(x) - 3:
                    t = {c: y for c, y in zip(cols, x[3:]) if c}
                    need = [t.get(c) for c in ("v_ext", "v_int", "v3", "u")]
                    if None not in need:
                        rec["terms"] = dict(zip(("v_ext", "v_int", "v3", "u"), need))
                rows[(mult, int(v[0]) + 1)] = rec
            elif rows:
                break
        if not rows:
            continue
        first = min(n for _, n in rows)
        rows = {(mult, n - first + 1): r for (_, n), r in rows.items()}
        full = [r for r in rows.values() if r["terms"]]
        miss = {f: sum(abs(f * sum(r["terms"].values()) - r["total"]) for r in full) for f in (1.0, HARTREE_EV)}
        f = min(miss, key=miss.get)
        for r in full:
            r["terms"] = {c: f * y for c, y in r["terms"].items()}
            r["residual"] = sum(r["terms"].values()) - r["total"]
            r["unit"] = "eV" if f == 1.0 else "Eh"
        for row in lines[h + 1 + k:h + 1 + k + len(rows) + 12]:
            if _BLOCK.search(row):
                break
            m = _D_UNSC.match(row)
            if m:
                unscaled[len(unscaled) + 1] = [HARTREE_EV * float(y) for y in m.group(2).split()]
        for n, u in unscaled.items():
            if (mult, n) in rows and len(unscaled) == len(rows):
                names = ("XE_ss", "XE_os", "XI_ss", "XI_os", "V3_ss", "V3_os", "T_ss", "T_os", "U_ss", "U_os")
                rows[(mult, n)]["unscaled"] = dict(zip(names, u))
        for key in [key for key in out if key[0] == mult]:
            del out[key]
        out.update(rows)
    return out


def _d_contrib(lines):
    """{('S'|'T', root from 1): (final, initial, correction)} of the (D) tables (eV)."""
    return {k: (r["final"], r["init"], r["total"]) for k, r in _d_records(lines).items()}


def read_d_decomposition(path):
    """(D) correction of every state split into its terms (eV). Returns {"S": [...], "T": [...], "scaling": {...},
    "warnings": [...]}; each record: {"n" (after ordering by the corrected energy), "root" (TDA root), "E", "E_TDA",
    "D", "terms": {"v_ext", "v_int", "v3", "u"}, "unscaled": {...}, "conf"}."""
    r = read_excited(path)
    lines = open(path, encoding="utf-8", errors="ignore").read().splitlines()
    rec = _d_records(lines)
    if not rec:
        raise ValueError(f"{path}: no (D) correction table (double hybrid TDA)")
    out = {"S": [], "T": [], "warnings": [], "scaling": {}, "path": str(path), "homo": r.get("homo"),
           "unit_printed": next((x["unit"] for x in rec.values() if "unit" in x), None)}
    for m in ("S", "T"):
        for st in r[m]:
            root = st.get("root", st["n"])
            x = rec.get((m, root))
            if x is None:
                continue
            out[m].append({"n": st["n"], "root": root, "E": st["E_eV"], "E_TDA": x["init"], "D": x["total"],
                           "terms": x["terms"], "unscaled": x.get("unscaled"), "conf": st["conf"]})
            if x["terms"] and abs(x["residual"]) > 0.01:
                out["warnings"].append(f"{m}{st['n']}: sum of terms - (D) = {1000 * x['residual']:.0f} meV")
    for k, ln in enumerate(lines):
        if re.match(r"\s*CTss\s+CTos\s+CUss\s+CUos", ln) and k + 1 < len(lines):
            v = lines[k + 1].split()
            if len(v) == 4:
                out["scaling"] = dict(zip(("CTss", "CTos", "CUss", "CUos"), (float(y) for y in v)))
    return out


def _d_tables(lines, base):
    """(D)-corrected energies {('S'|'T', n): eV} from correction tables, checked against the uncorrected roots."""
    found = {}
    ref = {(m, s["n"]): s["E_eV"] for m, lst in base.items() for s in lst}
    ref_au = {(m, s["n"]): s["E_au"] for m, lst in base.items() for s in lst}
    alias = {(m, s["n"]): {s["n"], s.get("n_orca", s["n"])} for m, lst in base.items() for s in lst}
    heads = [k for k, ln in enumerate(lines) if _D_HEAD.search(ln)]
    for h in heads:
        mult_ctx = None
        for ln in lines[h:h + 400]:
            u = ln.upper()
            if "TRIPLET" in u and not re.search(_NUM, ln):
                mult_ctx = "T"
            elif "SINGLET" in u and not re.search(_NUM, ln):
                mult_ctx = "S"
            vals = [x for x in re.findall(_NUM, ln)]
            if len(vals) < 3:
                continue
            first = vals[0]
            nums = [_f(v) for v in vals]
            root = int(first) if re.fullmatch(r"\d+", first) else None
            hit = None
            for unit, table in (("eV", ref), ("au", ref_au)):
                tol = 2e-3 if unit == "eV" else 1e-4
                for j in range(len(nums) - 2):
                    x, y, z = nums[j], nums[j + 1], nums[j + 2]
                    if abs(x + y - z) > tol or abs(y) < 1e-12:
                        continue
                    cands = [k for k, v in table.items() if abs(v - x) <= tol and (mult_ctx is None or k[0] == mult_ctx)
                             and (root is None or root in alias.get(k, {k[1]}))]
                    if len(cands) == 1:
                        hit = (cands[0], z * (HARTREE_EV if unit == "au" else 1.0))
                        break
                if hit:
                    break
            if hit and hit[0] not in found:
                found[hit[0]] = hit[1]
    return found


def read_excited(path):
    """Last excited-state calculation of an ORCA output.
    Returns {"S": [states], "T": [states], "E_S": [eV], "E_T": [eV] (corrected when available), "corrected": bool,
    "double_hybrid": bool, "warnings": [...], "E0_Eh": ground-state energy or None, "program": "orca"}."""
    text = open(path, encoding="utf-8", errors="ignore").read()
    lines = text.splitlines()
    lists = _parse_lists(lines)
    if not lists:
        raise ValueError(f"{path}: no ORCA excited-state lists ('STATE n: E= …' under 'EXCITED STATES (SINGLETS)' "
                         "or '(TRIPLETS)')")
    # the last calculation: the last singlet list and the last triplet list that follows the last-but-one singlet list
    last = {}
    for pos, mult, st in lists:
        last.setdefault(mult, []).append((pos, st))
    base = {m: v[0][1] for m, v in last.items()}             # first printing of each list (TDA energies)
    second = {m: v[-1][1] for m, v in last.items() if len(v) > 1}
    # an optimization prints one set per step: keep the last set of the run, and as "first" the set of that step
    if any(len(v) > 2 for v in last.values()):
        base = {m: v[-1][1] for m, v in last.items()}
        second = {}
    upper = text.upper()
    dh_kw = [k for k in DH_FUNCTIONALS if k in upper[:200000]]
    dh = bool(dh_kw) or bool(re.search(r"DCORR\s+[1-4]", upper))
    warnings = []
    E = {m: [s["E_eV"] for s in sorted(base.get(m, []), key=lambda s: s["n"])] for m in ("S", "T")}
    corrected = False
    contrib = _d_contrib(lines)
    corr = {} if contrib else _d_tables(lines, base)
    if contrib:
        # ORCA prints the state list with the corrected energies (Final) in the order of the TDA roots
        for m in ("S", "T"):
            for st in base.get(m, []):
                rec = contrib.get((m, st["n"]))
                if rec is None:
                    continue
                fin, ini, tot = rec
                if abs(fin - st["E_eV"]) > 2e-3:
                    warnings.append(f"(D) table and state list differ for {m}{st['n']}: {fin:.3f} vs {st['E_eV']:.3f} eV")
                st["E_TDA_eV"] = ini
                st["dD_eV"] = tot
                # the state list holds the corrected energy with more digits (au) than the table (3 decimals, eV)
                eau = st["E_au"] * HARTREE_EV
                st["E_eV"] = eau if abs(eau - fin) < 2e-3 else fin
        corrected = all((m, st["n"]) in contrib for m in ("S", "T") for st in base.get(m, []))
        if not corrected:
            warnings.append("(D) corrections are missing for some roots")
            corrected = True
        E = {m: [st["E_eV"] for st in sorted(base.get(m, []), key=lambda x: x["n"])] for m in ("S", "T")}
    elif corr:
        for m in ("S", "T"):
            for k, s in enumerate(sorted(base.get(m, []), key=lambda s: s["n"])):
                if (m, s["n"]) in corr:
                    E[m][k] = corr[(m, s["n"])]
        corrected = True
        missing = [f"{m}{s['n']}" for m in ("S", "T") for s in base.get(m, []) if (m, s["n"]) not in corr]
        if missing:
            warnings.append("no (D) correction found for " + ", ".join(missing) + " (TDA value kept)")
    elif second and any(re.search(_D_HEAD, ln) for ln in lines):
        same = all(len(second[m]) == len(base[m]) for m in second)
        if same:
            for m in second:
                E[m] = [s["E_eV"] for s in sorted(second[m], key=lambda s: s["n"])]
            corrected = True
            warnings.append("(D)-corrected energies taken from the second state list after the doubles header")
    if dh and not corrected:
        warnings.append("double-hybrid functional detected but no (D)-corrected energies were recognised: the TDA "
                        "energies are used. Please check the output (or give the corrected energies as a table "
                        "'S1 2.84')")
    if not dh and not corrected:
        warnings.append("no double-hybrid (D) correction in this output: plain TDA / TD-DFT energies")
    st = {m: sorted(base.get(m, []), key=lambda s: s["n"]) for m in ("S", "T")}
    for m in ("S", "T"):
        for k, x in enumerate(st[m]):
            if k < len(E[m]):
                x["E_eV"] = E[m][k]
        order = sorted(range(len(st[m])), key=lambda k: st[m][k]["E_eV"])
        if order != list(range(len(order))):
            moved = [f"{m}{j + 1} = root {st[m][k]['n']}" for j, k in enumerate(order) if k != j]
            warnings.append(f"after the (D) correction the {'singlet' if m == 'S' else 'triplet'} order differs from "
                            "the TDA roots; states are relabelled by energy: " + ", ".join(moved))
            st[m] = [st[m][k] for k in order]
            for j, x in enumerate(st[m], 1):
                x["root"] = x["n"]
                x["n"] = j
            E[m] = [x["E_eV"] for x in st[m]]
    if st["S"] and not all(s["signed"] for s in st["S"] + st["T"]):
        warnings.append("amplitudes without sign (RPA / TD-DFT prints weights only): use TDA (tda true) for signed "
                        "state overlaps")
    e0, e0_note = ground_energy_info(path, text, {"E_S": E["S"], "E_T": E["T"]})
    return {"S": st["S"], "T": st["T"], "E_S": E["S"], "E_T": E["T"], "corrected": corrected, "double_hybrid": dh,
            "functional_hint": dh_kw[:1], "warnings": warnings,
            "E0_Eh": e0, "E0_note": e0_note, "iroot": _iroot(text),
            "homo": _homo(text), "program": "orca", "path": str(path)}


def _homo(text):
    """0-based index of the HOMO of a closed-shell ORCA run (Number of Electrons), or None."""
    m = re.findall(r"^\s*Number of Electrons\s+NEL\s+\.+\s+(\d+)", text, re.M)
    return int(m[-1]) // 2 - 1 if m and int(m[-1]) % 2 == 0 else None


def _iroot(text):
    """(root, 'S'|'T') of an ORCA excited-state gradient / optimization (iroot in the input echo), or None."""
    echo = "\n".join(re.findall(r"^\|\s*\d+>(.*)$", text, re.M))
    m = re.search(r"\biroot\s+(\d+)", echo, re.I)
    if not m:
        return None
    trip = re.search(r"\birootmult\s+triplet", echo, re.I)
    return int(m.group(1)), ("T" if trip else "S")


def ground_energy_info(path, text=None, excited=None):
    """(ground-state total energy / Eh, note). ORCA:
    - a TD-DFT / TDA run ends with 'CIS/TD-DFT TOTAL ENERGY' (E(SCF), DE(CIS) of the followed root, E(tot)); when the
      'FINAL SINGLE POINT ENERGY' equals that E(tot) it is the excited-state energy, and DE(CIS) is removed (keeping any
      dispersion term that FINAL holds);
    - double hybrid: E(SCF) holds no MP2-type term, the ground state is 'MP2 TOTAL ENERGY' (E(SCF) + scaled MP2
      correlation, the reference of the (D)-corrected excitations); its difference to E(SCF) is added;
    - otherwise FINAL (with iroot from an older output: the root's excitation energy is subtracted).
    Gaussian: last 'SCF Done'."""
    text = text if text is not None else open(path, encoding="utf-8", errors="ignore").read()
    if "O   R   C   A" in text[:20000] or "FINAL SINGLE POINT ENERGY" in text:
        fin = re.findall(r"FINAL SINGLE POINT ENERGY\s+(-?[\d.]+)", text)
        if not fin:
            return None, "no FINAL SINGLE POINT ENERGY"
        e = float(fin[-1])
        blk = list(re.finditer(r"^\s*E\(SCF\)\s*=\s*(-?[\d.]+)\s*Eh\s*\n\s*DE\(CIS\)\s*=\s*(-?[\d.]+)\s*Eh\s*"
                               r"\(Root\s+(\d+)\)\s*\n[-\s]*\n?\s*E\(tot\)\s*=\s*(-?[\d.]+)", text, re.M))
        mp2 = re.findall(r"MP2 TOTAL ENERGY:\s*(-?[\d.]+)", text)
        if blk:
            escf, de, root, etot = float(blk[-1].group(1)), float(blk[-1].group(2)), int(blk[-1].group(3)), \
                float(blk[-1].group(4))
            if abs(etot - e) < 1e-6:
                e -= de
                note = f"FINAL SINGLE POINT ENERGY is the energy of excited root {root}: its excitation removed"
                if mp2:
                    e += float(mp2[-1]) - escf
                    note += "; double hybrid: ground state = MP2 TOTAL ENERGY (with the scaled MP2 term)"
                return e, note
            if mp2 and abs(float(mp2[-1]) - e) > 1e-6 and abs(escf - e) < 1e-6:
                return float(mp2[-1]), "double hybrid: ground state = MP2 TOTAL ENERGY"
            return e, "FINAL SINGLE POINT ENERGY (ground state)"
        ir = _iroot(text)
        if ir and excited:
            n, m = ir
            lst = excited.get("E_" + m) or []
            if 1 <= n <= len(lst):
                e -= lst[n - 1] / HARTREE_EV
                return e, f"iroot {n}: excitation energy removed from FINAL SINGLE POINT ENERGY"
        return e, "FINAL SINGLE POINT ENERGY"
    g = re.findall(r"SCF Done:\s+E\(\S+\)\s*=\s*(-?[\d.]+)", text)
    return (float(g[-1]), "SCF Done") if g else (None, "no SCF energy")


def ground_energy(path, text=None, excited=None):
    """Ground-state total energy (Eh); see ground_energy_info."""
    return ground_energy_info(path, text, excited)[0]


# ---------------------------------------------------------------------------------------------- SOC
def read_soc_full(path):
    """{(singlet, triplet): {"rss": cm⁻¹, "components": [ReZ, ImZ, ReX, ImX, ReY, ImY]}} from ORCA DOSOC (last
    SOCME block of the file)."""
    text = open(path, encoding="utf-8", errors="ignore").read()
    blocks = [m.end() for m in re.finditer(r"CALCULATED SOCME BETWEEN TRIPLETS AND SINGLETS", text)]
    if not blocks:
        raise ValueError(f"{path}: no SOC matrix elements found (run ORCA TDA with DOSOC)")
    out = {}
    started = False
    for line in text[blocks[-1]:].splitlines()[1:]:
        vals = re.findall(_NUM, line)
        if len(vals) >= 8 and "(" in line:
            started = True
            t, s = int(vals[0]), int(vals[1])
            comp = [_f(v) for v in vals[2:8]]
            dec = max((len(v.split(".")[1]) if "." in v else 0) for v in vals[2:8])
            out[(f"S{s}", f"T{t}")] = {"rss": float(np.sqrt(sum(c * c for c in comp))), "components": comp,
                                       "resolution": 10.0 ** -dec}
        elif started and line.strip() and not line.strip().startswith("-"):
            break
    if not out:
        raise ValueError(f"{path}: the SOCME block has no rows")
    return out


def soc_precision(table, keys=(("S1", "T1"), ("S0", "T1"), ("S1", "T2"), ("S1", "T3"))):
    """Couplings whose printed value is not much larger than the print resolution (ORCA prints the SOCME table with
    two decimals, cm⁻¹). Returns [(singlet, triplet, value, upper bound, relative error or None)]: the rounding error
    of the root-sum-square is at most ½·resolution·√6."""
    out = []
    for s, t in keys:
        rec = table.get((s, t))
        if not rec or "resolution" not in rec:
            continue
        err = 0.5 * rec["resolution"] * np.sqrt(6.0)
        if rec["rss"] < 10 * err:
            out.append((s, t, rec["rss"], rec["rss"] + err, err / rec["rss"] if rec["rss"] > 0 else None))
    return out


def soc_vector(rec):
    """Complex 3-vector (Z, X, Y) of one coupling record, or None when only magnitudes are known."""
    c = rec.get("components")
    if not c or len(c) < 6:
        return None
    return np.array([c[0] + 1j * c[1], c[2] + 1j * c[3], c[4] + 1j * c[5]])


def write_soc_table(table, path, rename=None, energies=None):
    """Plain table 'singlet,triplet,rss_cm-1,ReZ,ImZ,ReX,ImX,ReY,ImY' (tadf --soc-file, ht-read). rename: {old label:
    new label} from a state-match map (states of this calculation → reference labels)."""
    rename = rename or {}
    rows = []
    for (s, t), rec in table.items():
        s2, t2 = rename.get(s, s), rename.get(t, t)
        rows.append((s2, t2, rec))
    rows.sort(key=lambda r: (int(r[0][1:]), int(r[1][1:])))
    with open(path, "w", encoding="utf-8") as fh:
        fh.write("singlet,triplet,rss_cm-1,ReZ,ImZ,ReX,ImX,ReY,ImY\n")
        for s, t, rec in rows:
            c = rec.get("components") or [float("nan")] * 6
            fh.write(f"{s},{t},{rec['rss']:.6g}," + ",".join(f"{v:.6g}" for v in c) + "\n")
        if energies:
            fh.write("# excitation energies at this geometry / eV: "
                     + " ".join(f"{k}={v:.4f}" for k, v in energies.items()) + "\n")
    return rows


def soc_report(table, keys=(("S0", "T1"), ("S1", "T1"), ("S1", "T2"), ("S1", "T3"), ("S2", "T1"))):
    out = []
    for s, t in keys:
        rec = table.get((s, t))
        if rec is not None:
            out.append((s, t, rec["rss"]))
    return out


# ---------------------------------------------------------------------------------------------- ZPE
def zpe_from_hessian(path):
    """Zero-point energy (eV) ½Σħω of the real vibrational modes of a Hessian file (ORCA .hess, Gaussian fchk / log);
    also returns the number of imaginary modes."""
    from .decomposition import normal_modes
    from .gaussian_io import read_fchk_hessian
    d = read_fchk_hessian(path)
    freq = np.asarray(normal_modes(d["hessian"], d["masses"], d["coords"])[0], float)
    real = freq[freq > 0]
    return {"ZPE_eV": float(0.5 * real.sum() / 8065.543937), "n_imag": int((freq < 0).sum()),
            "n_modes": int(len(freq)), "lowest_cm": float(freq.min()) if len(freq) else None}


def hess_check(path):
    """What a Hessian file provides for spectrum / tadf / tvcf: atoms, modes, imaginary modes, energy and its source."""
    from .gaussian_io import read_fchk_hessian
    d = read_fchk_hessian(path)
    z = zpe_from_hessian(path)
    src = None
    if path.lower().endswith(".hess"):
        out = os.path.splitext(path)[0] + ".out"
        src = os.path.basename(out) if os.path.exists(out) else ("$act_energy" if d.get("energy") is not None else None)
    return {"n_atoms": len(d["symbols"]), "energy_Eh": d.get("energy"), "energy_source": src, **z}
