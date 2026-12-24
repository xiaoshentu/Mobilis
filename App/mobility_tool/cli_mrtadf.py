# -*- coding: utf-8 -*-
"""Multi-resonance TADF tools: comparison of excited-state methods (dh-energies --methods), (D) correction by terms
(dh-decomp), input check (dh-check), triplet minima (triplet-minima), spin shares of ions (spin-frag), ranking tests
(risc-rank --methods / --shift), carrier figure (carrier-fig)."""
import os

from ._mrtadf_text import msg


def _w(path, text):
    with open(path, "w", encoding="utf-8") as fh:
        fh.write(text)
    return path


def run_record(prefix, a, inputs=()):
    """<prefix>_run.json: command, all parameters, version and checksums of the inputs, to reproduce a figure."""
    import hashlib
    import shlex
    from . import __version__
    from .dhmethods import write_json
    par = {k: v for k, v in vars(a).items() if k not in ("func", "_argv") and not callable(v)}
    names = list(inputs)

    def walk(v):
        for x in v if isinstance(v, (list, tuple)) else [v]:
            if isinstance(x, (list, tuple)):
                walk(x)
            elif isinstance(x, str) and x:
                names.extend(y for y in (x, x.partition("=")[2]) if y and os.path.isfile(y))
    walk([v for k, v in par.items() if k != "out"])
    sums = {}
    for f in dict.fromkeys(names):
        h = hashlib.sha256()
        with open(f, "rb") as fh:
            for b in iter(lambda: fh.read(1 << 20), b""):
                h.update(b)
        sums[f] = h.hexdigest()
    argv = getattr(a, "_argv", None)
    return write_json(prefix + "_run.json", {"run_record": 1, "version": __version__, "folder": os.getcwd(),
                                             "command": "python -m mobility_tool " + shlex.join(argv) if argv else None,
                                             "parameters": par, "inputs_sha256": sums})


def _table_files(rows):
    return [r[c] for r in rows for c in ("s0", "s1", "t1", "soc") if r.get(c)]


def _pairs(items):
    out = {}
    for it in items or []:
        k, _, v = it.partition("=")
        out[k.strip()] = v.strip()
    return out


# ---------------------------------------------------------------------------------------------- dh-energies --methods
def run_methods(a):
    from . import dhmethods as M
    pre = os.path.splitext(a.out)[0] if a.out and a.out != "energies.json" else "dh_methods"
    if os.path.isdir(a.methods):
        rows, skipped = M.scan_folder(a.methods)
        if not rows:
            raise ValueError(msg("folder_none", path=a.methods))
        t = M.write_table(pre + "_table.csv", rows)
        print(msg("folder_found", path=a.methods, n=len(rows), out=t))
        if skipped:
            print(msg("folder_skip", files=", ".join(os.path.basename(x) for x in skipped[:8])))
    else:
        rows = M.read_table(a.methods)
    c = M.compare(rows, a.n_triplets, a.reference)
    md = M.markdown(c)
    P = c["pairs"].get("lowest")
    if P:
        md += "\n" + msg("sd_note", n=max(p["n"] for p in P)) + "\n"
    print(md)
    files = [M.write_json(pre + ".json", c), _w(pre + ".md", md)]
    tab = M.table_rows(c)
    if tab:
        files.append(M.write_csv(pre + ".csv", tab))
    if a.figure:
        for kind, tag in (("lowest", ""), ("HL", "_HL")):
            f = M.fig_gaps(c, f"{pre}_gap{tag}.png", kind, a.figure_note)
            if f:
                files.append(f)
        if not c["errors"]:
            print(msg("fig_noexp"))
        f = M.fig_levels(c, pre + "_levels.png", n_triplets=a.n_triplets)
        if f:
            files.append(f)
    files.append(run_record(pre, a, _table_files(rows)))
    print(msg("written", files=", ".join(files)))


def character_record(a, n_triplets):
    """Character analysis of the single-molecule mode of dh-energies; None without configurations."""
    from . import dhmethods as M
    sets = {g: M.read_set(f) for g, f in (("S0", a.at_s0), ("S1", a.at_s1), ("T1", a.at_t1)) if f}
    if not any(x["wHL"] is not None for s in sets.values() for x in s["T"]):
        return None
    match = None
    if getattr(a, "wfn_s1", "") and getattr(a, "wfn_t1", ""):
        from .statematch import match as wf_match
        r = wf_match(a.wfn_s1, a.at_s1, a.wfn_t1, a.at_t1, mults=("T",))
        match = {int(b[1:]): int(x[1:]) for b, x in r["map_B_to_A"].items() if b[0] == "T"}
    return M.adiabatic(sets, n_triplets, match)


def print_character(res):
    ch = res["character"]
    print(msg("ch_title"))
    hl = ch.get("HL")
    if hl:
        gs = [g for g in ("S0", "S1", "T1") if g in hl["state"]]
        print(msg("ch_hl", e=f"{hl['E']:.3f}", g=hl["from"], st="/".join(f"{g}:{hl['state'][g]}" for g in gs),
                  w="/".join(f"{hl['weight'][g]:.2f}" for g in gs), d=f"{1000 * hl['dEST']:.0f}"))
        print(msg("ch_lowest" if hl["is_lowest"] else "ch_notlowest"))
        for g, n in hl["note"].items():
            print(msg("ch_" + n, g=g))
    for k, t in enumerate((ch.get("tracked") or [])[:4], 1):
        print(msg("ch_track", k=k, e=f"{t['E']:.3f}", lab=t["label"], a=t["at"]["S1"], b=t["at"]["T1"],
                  o=f"{t['overlap']:.2f}", f=msg("ch_low") if t["overlap"] < 0.6 else ""))


# ---------------------------------------------------------------------------------------------- dh-decomp
def cmd_dh_decomp(a):
    from . import dhmethods as M
    items = []
    for x in a.files:
        if os.path.isdir(x) or (x.lower().endswith(".csv") and os.path.exists(x)):
            rows = M.scan_folder(x)[0] if os.path.isdir(x) else M.read_table(x)
            many = len({r["method"] for r in rows}) > 1
            items += [(r["molecule"] + (f" {r['method']}" if many else ""), r[a.geometry.lower()]) for r in rows
                      if r.get(a.geometry.lower())]
            continue
        n, _, f = x.partition("=")
        if not f or os.path.exists(x):
            f = x
            n = M._names(x)[0] or os.path.splitext(os.path.basename(x))[0]
        items.append((n, f))
    if not items:
        raise ValueError(msg("folder_none", path=" ".join(a.files)))
    d = M.decompose(items, a.triplet)
    print(msg("dd_title"))
    print("  " + msg("dd_head"))
    for r in d:
        for m in ("S", "T"):
            for x in r["states"][m][:a.n_states]:
                print(f"  {r['molecule']} | {m}{x['n']} | {x['label'] or '—'} | {x['E_TDA']:.3f} | {x['D']:+.3f} | "
                      f"{x['E']:.3f} | " + " | ".join(f"{x['terms'][t]:+.3f}" for t in M.TERMS))
    for r in d:
        t = r["dterms"]
        print(msg("dd_diff", mol=r["molecule"], a=f"{1000 * r['dEST_TDA']:+.0f}", b=f"{1000 * r['dEST']:+.0f}",
                  s=f"S{r['S']['n']}", t=f"T{r['T']['n']}", d=f"{r['dD']:+.3f}", v1=f"{t['v_ext']:+.3f}",
                  v2=f"{t['v_int']:+.3f}", v3=f"{t['v3']:+.3f}", u=f"{t['u']:+.3f}"))
        if r["dEST_TDA"] > 0 > r["dEST"]:
            print(msg("dd_sign", mol=r["molecule"]))
        if r["scaling"]:
            print(msg("dd_scale", mol=r["molecule"], s=", ".join(f"{k} {v:g}" for k, v in r["scaling"].items())))
        if r["note"]:
            print(msg("ch_" + r["note"], g=r["molecule"]))
        for w in r["warnings"]:
            print(f"  {r['molecule']}: {w}")
    files = [M.write_json(a.out + ".json", {"molecules": d, "triplet": a.triplet}),
             M.write_csv(a.out + ".csv", M.decomp_rows(d)), M.fig_decomp(d, a.out + ".png"),
             run_record(a.out, a, [f for _, f in items])]
    print(msg("written", files=", ".join(files)))


# ---------------------------------------------------------------------------------------------- dh-check
def cmd_dh_check(a):
    from . import dhcheck as C
    from .dhmethods import write_json
    ref = C.reference_from_output(a.ref_output) if a.ref_output else None
    res = [C.check(p, a.scratch, ref) for p in C.collect(a.inputs)]
    same = {}
    for r in res:
        same.setdefault(open(r["file"], "rb").read(), []).append(r["file"])
    for r in res:
        print(r["file"])
        if "iajb_GB" in r and r["functional"]:
            p = C.parse_input(r["file"])
            print(msg("c_size", f=r["functional"], b=r["basis"], o=r["n_o"], v=r["n_v"], n=r["nbf"], g=f"{r['iajb_GB']:.0f}",
                      h=f"{r['hours']:.1f}", p=p["nprocs"], r=r["ref"]))
            if p["maxcore"]:
                print(msg("c_ram", m=p["maxcore"], p=p["nprocs"], t=f"{r['ram_GB']:.0f}"))
        for lev, t in r["issues"]:
            print(f"  [{msg('c_err' if lev == 'error' else 'c_warn')}] {t}")
        if not r["issues"]:
            print(msg("c_ok"))
    for f in same.values():
        if len(f) > 1:
            print(msg("c_same", n=len(f), files=", ".join(f)))
    t = C.totals(res)
    print(msg("c_total", n=t["n"], e=t["errors"], h=f"{t['hours']:.1f}", g=f"{t['largest_GB']:.0f}"))
    if a.out:
        print(msg("written", files=write_json(a.out, {"dh_check": res, "total": t})))


# ---------------------------------------------------------------------------------------------- triplet-minima
def cmd_triplet_minima(a):
    from . import tripletmin as T
    from .dhmethods import write_json
    rows = []
    items = list(a.mol or [])
    if a.table:
        import csv
        base = os.path.dirname(os.path.abspath(a.table))
        with open(a.table, encoding="utf-8-sig", newline="") as fh:
            for q in csv.DictReader(fh):
                v = [(q.get(c) or "").strip() for c in ("molecule", "uks", "td", "sp_uks", "sp_td")]
                if v[0]:
                    items.append([v[0]] + [os.path.join(base, x) for x in v[1:] if x])
    if not items:
        raise ValueError(msg("m_args"))
    for it in items:
        if len(it) not in (3, 5):
            raise ValueError(msg("m_args"))
        r = T.compare(*it)
        rows.append(r)
        print(msg("m_head", mol=r["molecule"], h=f"{r['rmsd_heavy_A']:.3f}", a=f"{r['rmsd_all_A']:.3f}"))
        tr = r["track"]
        if tr:
            print(msg("m_track", n=len(tr), r=tr[-1]["root"], a=tr[0]["label"], b=tr[-1]["label"],
                      o=f"{min(x['overlap_first'] for x in tr):.2f}"))
        if "points" in r:
            for g, lab in (("uks", "UKS"), ("td", "TD")):
                p = r["points"][g]
                h = p["HL"]
                print(msg("m_pt", g=lab, e=f"{p['T1']:.3f}", lab=p["label"] or "—",
                          hl=f"{h['state']} {h['E']:.3f} eV" if h else "—"))
            if r["same_minimum"]:
                print(msg("m_same"))
            else:
                print(msg("m_true", g=r["lower"].upper(), d=f"{1000 * abs(r['dE_td_minus_uks_eV']):.0f}"))
        else:
            print(msg("m_nosp"))
        for w in r["warnings"]:
            print("  [" + msg("c_warn") + "] " + w)
    files = [write_json(a.out + ".json", {"triplet_minima": rows})]
    files.append(run_record(a.out, a, [x for it in items for x in it[1:]]))
    f = T.fig_minima(rows, a.out + ".png")
    print(msg("written", files=", ".join(files + ([f] if f else []))))


# ---------------------------------------------------------------------------------------------- spin-frag
def cmd_spin_frag(a):
    from . import spinfrag as S
    from .dhmethods import write_csv, write_json
    rows = []
    for x in a.files:
        lab, _, f = x.partition("=")
        if not f or os.path.exists(x):
            lab, f = os.path.splitext(os.path.basename(x))[0], x
        rows.append((lab, S.analyse(f, a.frag)))
    tab = []
    last = None
    for lab, r in rows:
        if r["fragments"] != last:
            last = r["fragments"]
            print(msg("s_frag", f="; ".join(f"{k} = {_ranges(v)}" for k, v in last.items())))
        for sch, p in r["populations"].items():
            print(msg("s_row", lab=lab, sch={"loewdin": "Löwdin", "mulliken": "Mulliken"}[sch],
                      sh=", ".join(f"{k} {v:.2f}" for k, v in p["share"].items()), a=f"{p['halves']['half A']:.2f}",
                      b=f"{p['halves']['half B']:.2f}", n=f"{p['N_eff']:.2f}" if p["N_eff"] else "—"))
            tab.append({"ion": lab, "scheme": sch, "total_spin": p["total"], "half_A": p["halves"]["half A"],
                        "half_B": p["halves"]["half B"], "N_eff": p["N_eff"],
                        "shares": "; ".join(f"{k}={v:.3f}" for k, v in p["share"].items())})
            if abs(p["total"] - (r["multiplicity"] - 1)) > 0.05:
                print(msg("s_sum", t=f"{p['total']:.2f}", m=r["multiplicity"]))
        P = list(r["populations"].values())
        if len(P) == 2:
            d = max(abs(P[0]["share"][k] - P[1]["share"][k]) for k in P[0]["share"])
            if d > 0.05:
                print(msg("s_diff", d=f"{d:.2f}"))
    files = [write_json(a.out + ".json", {"spin_frag": [{"label": k, **r} for k, r in rows]}), write_csv(a.out + ".csv", tab),
             S.fig_shares(rows, a.out + ".png"), run_record(a.out, a)]
    print(msg("written", files=", ".join(files)))


def _ranges(v):
    out, s = [], None
    for i, x in enumerate(v):
        if s is None:
            s = x
        if i + 1 == len(v) or v[i + 1] != x + 1:
            out.append(str(s) if s == x else f"{s}-{x}")
            s = None
    return ",".join(out)


# ---------------------------------------------------------------------------------------------- risc-rank additions
def rank_methods(a):
    """risc-rank --methods: every functional of the comparison JSON ranked, then the sensitivity tests."""
    import json
    from . import riscrank as RR
    from . import riscsets as R
    js = json.load(open(a.methods, encoding="utf-8"))
    ex = _pairs(a.exclude)
    sets, kexp, notes = R.sets_from_methods(js, _pairs(a.soc), a.triplets, set(ex), a.series)
    kexp.update({k: float(v) for k, v in _pairs(a.k_exp).items()})
    for n in notes:
        print(n)
    out, txt = {"sets": {}}, ""
    for m, mols in sets.items():
        res = RR.analyse([x for x in mols if not x["excluded"]], kexp, tuple(a.lam), a.temperature)
        out["sets"][m] = res
        t = RR.markdown(res, m)
        txt += t + "\n"
        print(t)
    if not sets:
        raise ValueError(msg("r_three", n=0))
    return sets, kexp, ex, out, txt


def rank_tests(a, sets, kexp, ex, out, txt):
    """Shift / random-error scan and figures for one or several sets; writes the files of risc-rank."""
    import numpy as np
    from . import riscsets as R
    from .dhmethods import write_json
    o = a.out or "risc_rank"
    lo, hi, st = (list(a.shift) + [0.05])[:3] if a.shift else (0.0, 0.3, 0.05)
    shifts = np.round(np.arange(lo, hi + st / 2, st), 6)
    sc = None
    n = min(sum(m["name"] in kexp and not m.get("excluded") for m in s) for s in sets.values())
    files = []
    if n >= 3:
        sc = R.scan(sets, kexp, shifts, tuple(a.lam), a.temperature, a.noise)
        t = R.markdown(sc)
        if ex:
            t += "\n" + msg("rs_excl", x="; ".join(k + (f" ({v})" if v else "") for k, v in ex.items())) + "\n"
        print(t)
        txt += "\n" + t
        out["sensitivity"] = sc
    elif a.shift:
        raise ValueError(msg("r_three", n=n))
    if a.figure:
        if sc:
            files.append(R.fig_shift(sc, o + "_shift.png"))
        if kexp:
            files.append(R.fig_rank(sets, kexp, sc, o + "_order.png", ex))
        files.append(R.fig_channels(sets, sorted(a.lam)[len(a.lam) // 2], a.temperature, o + "_channels.png"))
    files += [write_json(o + ".json", out), _w(o + ".md", txt), run_record(o, a)]
    print(msg("written", files=", ".join(files)))


# ---------------------------------------------------------------------------------------------- carrier-fig
def cmd_carrier_fig(a):
    from . import carrierpanel as P
    if a.template:
        print(msg("cp_template", out=P.template(a.table)))
        return
    f = P.figure(P.read(a.table), a.out)
    print(msg("written", files=f + ", " + run_record(os.path.splitext(a.out)[0], a)))


def add_parsers(sub):
    p = sub.add_parser("dh-decomp", help="Double-hybrid (D) correction split into v(ext), v(int), v(3) and u for "
                       "singlets and triplets, with the singlet − triplet difference: where an inverted gap comes from")
    p.add_argument("files", nargs="+", help="ORCA double-hybrid TDA outputs with triplets, NAME=file or file; "
                   "or the CSV table / the folder of dh-energies --methods").gui_kind = "file"
    p.add_argument("--geometry", choices=["S0", "S1", "T1"], default="S1", help="with a table or folder: geometry of the "
                   "outputs to split")
    p.add_argument("--triplet", choices=["lowest", "HL"], default="lowest", help="triplet compared with S1: the lowest one, "
                   "or the one with the largest HOMO→LUMO weight")
    p.add_argument("--n-states", type=int, default=5, help="states listed per multiplicity")
    p.add_argument("--out", default="dh_decomp", help="prefix of the JSON, CSV and figure (PNG and PDF)")
    p.set_defaults(func=cmd_dh_decomp)

    p = sub.add_parser("dh-check", help="Check double-hybrid excited-state inputs before submission: functional names, "
                       "electrons and multiplicity, size of the (ia|jb) file against the free disk, time estimate, doubled "
                       "extensions, lock and scratch files of earlier runs")
    p.add_argument("inputs", nargs="+", help="ORCA input files (.inp) or folders")
    p.add_argument("--scratch", default="", help="folder where the scratch files are written (default: folder of the input)")
    p.add_argument("--ref-output", default="", help="finished ORCA double-hybrid output of this computer, used to scale the "
                   "time estimate").gui_kind = "file"
    p.add_argument("--out", default="dh_check.json", help="JSON file with the result of the check")
    p.set_defaults(func=cmd_dh_check)

    p = sub.add_parser("triplet-minima", help="Compare two triplet minima (UKS optimization of T1 and TD optimization of a "
                       "triplet root): RMSD, character at every step, and the lower one from single points of one method")
    p.add_argument("--table", default="", help="table file (CSV) with the columns molecule, uks, td, sp_uks, sp_td: all "
                   "molecules at once, instead of --mol")
    p.add_argument("--mol", nargs="+", action="append", default=[], metavar="ITEM", help="NAME UKS_OPT TD_OPT "
                   "[SP_AT_UKS SP_AT_TD]: the two optimization outputs and, for the energy decision, single points of one "
                   "method at both geometries; repeat for each molecule").gui_kind = "text"
    p.add_argument("--out", default="triplet_minima", help="prefix of the JSON and figure")
    p.set_defaults(func=cmd_triplet_minima)

    p = sub.add_parser("spin-frag", help="Share of the unpaired electron of an anion or cation on the core and on each "
                       "substituent (Löwdin and Mulliken spin populations): is the ion localized on one side?")
    p.add_argument("files", nargs="+", help="fchk or output of the ion, LABEL=file or file")
    p.add_argument("--frag", nargs="*", default=None, help="fragments NAME=atoms, e.g. core=1-30 left=31-60 right=61-90 "
                   "(default: ring core and substituents found automatically)")
    p.add_argument("--out", default="spin_frag", help="prefix of the JSON, CSV and figure")
    p.set_defaults(func=cmd_spin_frag)

    p = sub.add_parser("carrier-fig", help="Four-panel figure of the carrier properties of a series: reorganization "
                       "energies, IP and EA, one-sidedness of the ions, polarizability")
    p.add_argument("table", help="CSV with one row per molecule (columns: see --template)")
    p.add_argument("--template", action="store_true", help="write an empty table with all columns to this file")
    p.add_argument("--out", default="carrier_fig.png", help="figure (PNG; a PDF is written next to it)")
    p.set_defaults(func=cmd_carrier_fig)
