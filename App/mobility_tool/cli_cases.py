"""Command `case`: built-in example cases (v1.98.0; v1.98.1: paths untranslated, the case folder found from the
current folder) — list, copy to a working folder, run the built-in steps, compare
the results with measured values."""
import os
import sys

from . import cases as C


def _title(c):
    from . import i18n
    return c.get("title_en") if i18n.CLI_LANG == "en" and c.get("title_en") else c.get("title", c["key"])


def _lang():
    from . import i18n
    return i18n.CLI_LANG


def _raw(text):
    """Print without the interface translation (command lines and texts already in the interface language)."""
    out = sys.stdout
    out = getattr(out, "_s", out)
    out.write(text + "\n")
    out.flush()


def _stitle(s):
    return s.get("title_en") if _lang() == "en" and s.get("title_en") else s["title"]


def _t(zh, en):
    """Text of the v2.26.2 additions in the interface language (printed with _raw, not through the table)."""
    return en if _lang() == "en" else zh


def _track_title(c, t):
    info = c.get("tracks", {}).get(t, {})
    return (info.get("title_en") if _lang() == "en" else info.get("title")) or t


def _print_steps(c, track=None):
    tier_label = {"builtin": "built-in", "md": "needs GROMACS", "qc": "needs Gaussian"}
    last = None
    for i, s in enumerate(C.steps(c, track=track), 1):
        if len(C.tracks(c)) > 1 and C.track_of(s) != last:
            last = C.track_of(s)
            _raw(f" {_t('—— ', '-- ')}{_track_title(c, last)}")
        t = tier_label.get(s.get("tier"), s.get("tier", ""))
        mins = f", about {s['minutes']} min" if s.get("minutes") else ""
        print(f"  {i:>2d}. [{t}{mins}]", end=" ")
        _raw(_stitle(s) + (_t("  [结果待补]", "  [results pending]") if s.get("pending") else ""))
        _raw(f"      {C.command_line(s, _lang())}")
        if s.get("tier") != "builtin" and s.get("bundled"):
            print("      bundled result:", end=" ")
            _raw(s.get("bundled_en") if _lang() == "en" and s.get("bundled_en") else s["bundled"])


def _here(key):
    """'.' when the current folder is a working copy of case key (it holds that case.json), else ''."""
    p = os.path.join(os.getcwd(), "case.json")
    if not os.path.isfile(p):
        return ""
    try:
        import json
        with open(p, encoding="utf-8") as fh:
            return "." if str(json.load(fh).get("key", "")).lower() == str(key).lower() else ""
    except (OSError, ValueError):
        return ""


def cmd_case(a):
    if a.action == "list" or not a.name:
        keys = C.available()
        if not keys:
            raise SystemExit("no example cases are installed")
        print("Built-in example cases:")
        for k in keys:
            c = C.load(k)
            _raw(f"  {k:<8s} {_title(c)}")
            print("           tutorial: ", end="")
            _raw(c.get("tutorial", ""))
        print("Open one: python -m mobility_tool case open <name>")
        return
    c = C.load(a.name)
    track = getattr(a, "track", "") or ""
    if track and track != "all" and track not in C.tracks(c):
        raise SystemExit(f"{c['key']}: no track {track} (tracks: {', '.join(C.tracks(c))})")
    if a.action == "info":
        _raw(f"{c['key']}: {_title(c)}")
        for t in C.tracks(c):
            if track in ("", "all", t) and c.get("tracks", {}).get(t):
                info = c["tracks"][t]
                _raw(f"  {_track_title(c, t)}: " + ((info.get("note_en") if _lang() == "en" else info.get("note")) or ""))
        _print_steps(c, track or None)
        ens = c.get("ensemble")
        if ens:
            done = sum(1 for m in ens.get("morphologies", []) if m.get("status") == "done")
            _raw(_t(f"  独立形貌：{done}/{len(ens.get('morphologies', []))} 个完成", f"  independent morphologies: {done}/"
                    f"{len(ens.get('morphologies', []))} done") + (_t(f"，预计 {ens['expected']}", f", expected {ens['expected']}")
                                                                 if ens.get("status") == "pending" and ens.get("expected") else ""))
        return
    if a.action == "open":
        dest = C.copy_case(a.name, a.to or None, overwrite=a.force)
        print(f"Example case {c['key']} copied to: ", end="")
        _raw(os.path.abspath(dest))
        print("  tutorial: ", end="")
        _raw(c.get("tutorial", ""))
        print("Steps (run them in this folder; the built-in ones all at once with 'case run'):")
        _print_steps(c)
        print(f"Next: cd {dest} && python -m mobility_tool case run {c['key']} --dir .")
        return
    folder = a.dir or _here(c["key"]) or c.get("folder") or a.name
    if a.action == "run":
        if not os.path.isdir(folder):
            raise SystemExit(f"{folder}: folder not found (copy the case first: case open {c['key']})")
        todo = C.steps(c, "builtin", track=track or "demo")
        if a.only:
            want = {x.strip() for x in a.only.split(",") if x.strip()}
            todo = [s for s in C.steps(c, "builtin") if s["key"] in want]
            if not todo:
                raise SystemExit(f"no built-in step named {a.only}; steps: "
                                 + ", ".join(s["key"] for s in C.steps(c, "builtin")))
        failed = []
        for i, s in enumerate(todo, 1):
            miss = C.missing_inputs(s, folder)
            if miss:
                print(f"[{i}/{len(todo)}] {s['key']}: skipped, missing input {', '.join(miss)}")
                failed.append(s["key"])
                continue
            _raw(f"[{i}/{len(todo)}] {s['key']}: {C.command_line(s, _lang())}")
            rc, dt = C.run_step(s, folder, lang=_lang(), log=(None if a.quiet else (lambda ln: _raw("    " + ln))))
            print(f"[{i}/{len(todo)}] {s['key']}: {'done' if rc == 0 else 'failed'} in {dt:.0f} s")
            if rc != 0:
                failed.append(s["key"])
                if not a.keep_going:
                    break
        if failed:
            raise SystemExit(f"steps not completed: {', '.join(failed)}")
        print(f"All built-in steps finished. Compare with experiment: python -m mobility_tool case compare "
              f"{c['key']} --dir {folder}", end="")
        _raw(f" --track {track}" if track and track != "demo" else "")
        return
    if a.action == "compare":
        tr = "demo" if track in ("", "all") else track
        rows = C.compare(a.name, folder if os.path.isdir(folder) else None, use_reference=a.reference, track=tr)
        if not rows:
            raise SystemExit("no results to compare yet (run the steps first, or use --reference)")
        used_ref = all(r["source"] == "bundled reference" for r in rows)
        print(f"{c['key']}: calculation vs measurement (bench-ref exp4)"
              + ("  [bundled reference results of this release]" if used_ref else f"  [results in {folder}]"))
        if len(C.tracks(c)) > 1:
            _raw("  " + _track_title(c, tr))
        units = C.compare_spec(c, tr).get("units", {})
        for r in rows:
            q = r["quantity"]
            if q.startswith("log10_"):
                mine = f"{10 ** r['mobilis']:.2e}"
                exp = "—" if r["exp"] is None else f"{10 ** r['exp']:.2e}"
                cmpx = f"calc/exp = {r['factor']:.2g}" if "factor" in r else ""
            else:
                mine = f"{r['mobilis']:.3g}"
                exp = "—" if r["exp"] is None else f"{r['exp']:.3g}"
                cmpx = f"calc − exp = {r['diff']:+.3g}" if "diff" in r else ""
            if r.get("exp_range"):
                lo, hi = r["exp_range"]
                if q.startswith("log10_"):
                    lo, hi = 10 ** lo, 10 ** hi
                exp += f" ({lo:.3g}–{hi:.3g})"
            print(f"  {q:<11s} {units.get(q, ''):<9s} calc {mine:<10s} exp {exp:<20s} {cmpx}")
            if r["source"] != "bundled reference":
                print(f"              from {r['source']}")
        miss = [q for q in C.compare_spec(c, tr).get("quantities", {}) if q not in {r["quantity"] for r in rows}]
        if miss and not used_ref:
            _raw(_t("  还没有结果：", "  no result yet: ") + ", ".join(miss) + _t(f" (先运行 case run {c['key']}",
                 f" (run case run {c['key']}") + (f" --track {tr}" if tr != "demo" else "") + ")")
        note = C.compare_spec(c, tr).get("note_en" if _lang() == "en" else "note")
        if note:
            _raw("  " + note)
        if a.out:
            p = C.write_results_csv(a.name, rows, a.out + ".csv", track=tr)
            print(f"Written: {p} (for bench-ref --dataset exp4 --results {p})")
        return
    raise SystemExit(f"unknown action {a.action}")


def add_parsers(sub):
    p = sub.add_parser("case", help="Built-in example cases with real molecules: copy the input files, run the "
                       "built-in steps, compare the results with measured values")
    p.add_argument("action", choices=("list", "info", "open", "run", "compare"),
                   help="list: the cases; info: the steps; open: copy a case into a working folder; run: the built-in "
                        "steps in that folder; compare: results vs measured values")
    p.add_argument("name", nargs="?", default="", help="case name, e.g. mcp")
    p.add_argument("--to", default="", help="open: target folder (default: the case's folder name in the current "
                   "folder)")
    p.add_argument("--force", action="store_true", help="open: refresh the bundled files of an existing folder")
    p.add_argument("--dir", default="", help="run / compare: the working folder of the case (default: the current "
                   "folder when it is a copy of the case, else the case's folder name)")
    p.add_argument("--only", default="", help="run: only these steps (comma-separated step names)")
    p.add_argument("--keep-going", action="store_true", help="run: continue after a failed step")
    p.add_argument("--quiet", action="store_true", help="run: do not print the output of the steps")
    p.add_argument("--reference", action="store_true", help="compare: use the bundled reference results")
    p.add_argument("--out", default="", help="compare: also write the results as a csv for bench-ref")
    p.add_argument("--track", default="", choices=("", "demo", "formal", "all"),
                   help="info / run / compare: demo (fast teaching route, default for run and compare), formal "
                        "(production inputs, compared at the measuring conditions) or all")
    p.set_defaults(func=cmd_case)


if __name__ == "__main__":
    sys.exit("run as: python -m mobility_tool case ...")
