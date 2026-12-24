# -*- coding: utf-8 -*-
"""calib (v2.12): calibration centre — map of all predicted properties against measurement and their status."""
from pathlib import Path

from .i18n import tr_cli as _t

T_MAP_HEAD = "Calibration map of Mobilis ({n} properties)"
T_AREA = "\n[{a}]"
T_PROP = "  {p}"
T_PRED = "      predicted by: {c}"
T_CAL = "      compared / calibrated by: {c}"
T_REF = "      measured values built in: {n} materials ({s})"
T_NOREF = "      measured values built in: none"
T_TGT = "      error metric and target: {t} with at least {m} materials"
T_NEED = "      data: {d}"
T_SCAN = "scanned {f}: {n} JSON files read, {e} calibration or comparison results recognised"
T_ROWHEAD = "property|status|error|target|n|refs"
T_ROW = "  {p}  |  {s}  |  {v}  |  {t}  |  {n}  |  {b}"
T_SUM = ("\n{a} of {n} properties calibrated within target, {b} above target, {c} compared only, {d} ready to run, "
         "{e} waiting for measured data")
T_NEXT = "\nnext steps (most useful first):"
T_NEXT_ROW = "  {p}: {x}"
T_WRITTEN = "\noutputs: {j}, {c}, {m}"
T_NOFOLDER = "folder not found: {f}"


def cmd_calib(a):
    from . import calibhub as C
    refs = C.builtin_references()
    props = [p for p in C.PROPS if not a.area or p["area"] == a.area]
    if a.list or not a.folder:
        print(_t(T_MAP_HEAD).format(n=len(props)))
        area = None
        for p in props:
            if p["area"] != area:
                area = p["area"]
                print(_t(T_AREA).format(a=_t(C.AREAS[area])))
            print(_t(T_PROP).format(p=_t(p["name"])))
            print(_t(T_PRED).format(c=", ".join(p["predict"])))
            print(_t(T_CAL).format(c=", ".join(p["calibrate"])))
            r = refs[p["key"]]
            if r["n"]:
                print(_t(T_REF).format(n=r["n"], s="; ".join(f"{s} {k}" for s, k in r["sets"])))
            else:
                print(_t(T_NOREF))
            fake = {"metric": p["metric"], "unit": p["unit"], "target": p["target"]}
            print(_t(T_TGT).format(t=C.fmt_target(fake), m=p["min_n"]))
            print(_t(T_NEED).format(d=_t(p["need"])))
        if not a.folder:
            return
    if not Path(a.folder).is_dir():
        raise SystemExit(_t(T_NOFOLDER).format(f=a.folder))
    entries, nread = C.scan(a.folder)
    print(_t(T_SCAN).format(f=a.folder, n=nread, e=len(entries)))
    rows = [r for r in C.status(entries, refs) if r["key"] in {p["key"] for p in props}]
    print()
    h = _t(T_ROWHEAD).split("|")
    print("  " + "  |  ".join(h))
    for r in rows:
        print(_t(T_ROW).format(p=_t(r["property"]), s=_t(C.STATUS[r["status"]]), v=C.fmt_value(r),
                               t=C.fmt_target(r), n=r["n_used"], b=r["n_builtin"]))
    s = C.summary(rows)
    print(_t(T_SUM).format(a=s["calibrated"], n=s["total"], b=s["above_target"], c=s["compared"], d=s["ready"],
                           e=s["needs_data"]))
    todo = [r for st in ("above_target", "compared", "ready") for r in rows if r["status"] == st and r["next"]]
    if todo:
        print(_t(T_NEXT))
        for r in todo[:6]:
            print(_t(T_NEXT_ROW).format(p=_t(r["property"]), x=r["next"]))
    stem = a.out or str(Path(a.folder) / "calib_status")
    C.write(rows, entries, stem, tr=_t)
    print(_t(T_WRITTEN).format(j=stem + ".json", c=stem + ".csv", m=stem + ".md"))


def add_parsers(sub):
    p = sub.add_parser("calib", help="Calibration centre: map of every predicted property against measurement "
                       "(commands, built-in measured values, error targets, missing data) and, for a project folder, "
                       "the calibration status found in the outputs of crystal-bench, ml-calib, theta-calib, tg-calib, "
                       "bench-ref, bench-run, risc-rank and exp-compare")
    p.add_argument("folder", nargs="?", default="", help="project folder to scan for calibration results (without "
                   "it only the map is printed)")
    p.add_argument("--list", action="store_true", help="print the calibration map also when a folder is scanned")
    p.add_argument("--area", default="", choices=("", "transport", "film", "optics", "device"),
                   help="only this area")
    p.add_argument("--out", default="", help="prefix of the JSON, CSV and Markdown report (default "
                   "<folder>/calib_status)")
    p.set_defaults(func=cmd_calib)
