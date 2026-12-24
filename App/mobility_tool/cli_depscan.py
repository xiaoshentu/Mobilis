# -*- coding: utf-8 -*-
"""dep-scan (v2.10): substrate-temperature scan of coarse-grained vapour deposition in one directory."""
import os


def _cfg_from_args(a):
    from . import depscan as DS
    tg_exp = DS.read_tg(a.tg_exp) if a.tg_exp else (DS.read_tg(a.tg_aa, a.tg_calib) if a.tg_aa else None)
    if a.tg_aa and not a.tg_exp:
        if not a.tg_calib:
            raise SystemExit("--tg-aa needs --tg-calib (tg-calib JSON) to predict the measured Tg")
        print(f"Tg predicted from the all-atom Tg with {a.tg_calib}: {tg_exp:.0f} K")
    box = [float(x) for x in a.box.replace(",", " ").split()]
    return {"cg_itp": a.cg_itp, "mapping": a.mapping, "nonbond": a.nonbond, "aa_itp": a.aa_itp, "aa_geom": a.aa_geom,
            "library": a.library, "ff_top": a.ff_top, "tg_exp": tg_exp, "tg_cg": DS.read_tg(a.tg_cg),
            "T_sub": a.T_sub, "seeds": a.seeds, "seed": a.seed, "n": a.n,
            "box": box * 2 if len(box) == 1 else box, "per_cycle": a.per_cycle, "cycle_ps": a.cycle_ps,
            "final_ps": a.final_ps, "T_mol": a.T_mol, "v_dep": a.v_dep, "grid": a.grid, "new_cool_ps": a.new_cool_ps,
            "speedup": a.speedup, "polar": a.polar, "td": a.td, "e0": a.e0, "wavelength": a.wavelength,
            "charges": a.charges, "eps": a.eps, "fit_atoms": a.fit_atoms, "trim_nm": a.trim, "exp": a.exp,
            "max_mol": a.max_mol}


def _print_status(cfg, rows):
    print(f"{cfg.get('name', '')}: Tg {float(cfg['tg_exp']):.0f} K (CG model {float(cfg['tg_cg']):.0f} K), "
          f"{cfg['seeds']} seeds per temperature")
    print("    T_sub/K  T/Tg   T_CG/K  deposited  back-mapped  molecules       analysed")
    for r in rows:
        an = ",".join(k for k, v in r["analysed"].items() if v) or "—"
        print(f"  {r['T_sub']:8.1f}  {r['T_rel']:.3f}  {r['T_cg']:7.1f}  {r['deposited']:4d}/{r['seeds']:<4d}  "
              f"{r['backmapped']:6d}/{r['seeds']:<5d} {r['molecules']:6d}/{r['molecules_total']:<7d}  {an}")


def cmd_dep_scan(a):
    from . import depscan as DS
    root = a.dir
    if a.action == "setup":
        cfg = _cfg_from_args(a)
        missing = [(n, how) for n, ok, how in DS.prerequisites(cfg) if not ok]
        if missing:
            print("inputs still missing (how to get them):")
            for n, how in missing:
                print(f"  - {n}: {how}")
            raise SystemExit("dep-scan setup needs these inputs first")
        cfg = DS.setup(root, cfg)
        print(f"substrate-temperature scan of {cfg['name']} in {root}: {len(cfg['jobs'])} temperatures × "
              f"{cfg['seeds']} seeds = {len(cfg['jobs']) * cfg['seeds']} coarse-grained films")
        for j in cfg["jobs"]:
            print(f"  {j['tag']}: T_sub {j['T_sub']:g} K = {j['T_rel']:.3f} Tg → T_CG {j['T_cg']:g} K")
        print(f"  each film: {cfg['n']} molecules, grid insertion, two thermostats (new molecules from "
              f"{cfg['T_mol']:g} K), {cfg['cycle_ps']:g} ps per batch of {cfg['per_cycle']}")
        print(f"next: run_all.sh / run_all.bat (or dep-scan run {root}); on a cluster submit jobs/submit_slurm.sh or "
              "jobs/submit_pbs.sh and run run_all.sh once more afterwards (analysis and report)")
        return
    if a.action == "status":
        cfg, rows = DS.status(root)
        _print_status(cfg, rows)
        for n, ok, how in DS.prerequisites(cfg):
            if not ok:
                print(f"  missing: {n} ({how})")
        return
    if a.action == "scripts":
        cfg = DS.load(root)
        names = DS.write_scripts(root, cfg)
        print(f"{len(names)} film scripts in {root}/jobs, array scripts submit_slurm.sh / submit_pbs.sh, run_all.sh / "
              ".bat")
        return
    if a.action == "run":
        stages = tuple(s.strip() for s in a.stages.replace(";", ",").split(",") if s.strip()) or DS.STAGES
        bad = [s for s in stages if s not in DS.STAGES]
        if bad:
            raise SystemExit("--stages: deposit, backmap, analyse")
        rows = DS.run(root, a.only or None, stages, a.gmx, a.nt, force=a.force, partial=a.partial)
        _print_status(DS.load(root), rows)
        return
    if a.action == "report":
        rep, base = DS.report(root, a.exp or None, a.out or None)
        rows = rep["rows"]
        print(f"{rep['name']}: substrate-temperature scan, Tg {rep['Tg_exp_K']:.0f} K, mean ± standard deviation "
              f"over the seeds")
        print("    T_sub/K  T/Tg    S_z              Δn                Θ                GSP / mV nm⁻¹")

        def f(r, k, d):
            v, s = r.get(k), r.get(k + "_sd")
            return "—".ljust(16) if v is None else (f"{v:+.{d}f}" + (f" ± {s:.{d}f}" if s else "")).ljust(16)
        for r in rows:
            print(f"  {r['T_sub_K']:8.1f}  {r['T_over_Tg']:.3f}  {f(r, 'S_z', 3)} {f(r, 'dn', 4)}  "
                  f"{f(r, 'theta', 3)} {f(r, 'gsp_mV_nm', 1)}")
        m = rep.get("rate_model")
        if m:
            print(f"rate model S(T): S_f {m['S_f']:+.3f}, S_u {m['S_u']:+.3f}, ΔU {m['dU_eV']:.3f} eV (rms {m['rms']:.3f})")
            best = max(rows, key=lambda r: abs(r["S_z"]) if r.get("S_z") is not None else -1)
            if best.get("S_z") is not None:
                print(f"  strongest order at T_sub = {best['T_sub_K']:g} K ({best['T_over_Tg']:.2f} Tg): S_z "
                      f"{best['S_z']:+.3f}")
        elif rep.get("rate_model_error"):
            print("[note] rate model not fitted: " + rep["rate_model_error"])
        else:
            print("[note] the rate model needs S_z at three or more temperatures")
        for c in rep.get("comparison", []):
            print(f"  measured {c['quantity']} at {c['T_sub_K']:g} K: calc {c['calc']:+.3f}, exp {c['exp']:+.3f} "
                  f"(difference {c['diff']:+.3f})" + (f" [{c['source']}]" if c.get("source") else ""))
        print(f"Written: {base}.json, {base}.csv, {base}.png")
        return
    raise SystemExit("action: setup, run, scripts, status or report")


def add_parsers(sub):
    p = sub.add_parser("dep-scan", help="Substrate-temperature scan of vapour-deposited films in one directory: "
                       "coarse-grained deposition at the same T/Tg for several T_sub and seeds → back-mapping → S_z, "
                       "Δn, Θ, surface potential (mean ± standard deviation) → rate model and one report figure")
    p.add_argument("action", choices=["setup", "run", "scripts", "status", "report"],
                   help="setup: write the scan; run: everything still missing (resumable); scripts: cluster job "
                        "scripts; status: progress; report: table, rate model and figure")
    p.add_argument("dir", help="scan directory")
    g = p.add_argument_group("molecule and models (setup)")
    g.add_argument("--cg-itp", default="", help="CG itp of cg-bonded (or the _lj.itp of cg-lj)")
    g.add_argument("--mapping", default="", help="_mapping.json of cg-map")
    g.add_argument("--nonbond", default="", help="nonbond_params.itp of cg-lj or cg-ibi")
    g.add_argument("--aa-itp", default="", help="all-atom itp of the molecule (back-mapping, charges for the surface "
                   "potential)")
    g.add_argument("--aa-geom", default="", help="all-atom geometry in the itp atom order")
    g.add_argument("--library", nargs="*", default=[], help="all-atom MD frames as conformer library for the "
                   "back-mapping (recommended for flexible molecules)")
    g.add_argument("--ff-top", default="", help="all-atom topol.top with [ defaults ] / [ atomtypes ] when the itp "
                   "has none")
    g.add_argument("--tg-exp", default="", help="measured Tg (K, suffix C for °C)")
    g.add_argument("--tg-aa", default="", help="instead of --tg-exp for a new molecule: all-atom Tg (K or tg-fit "
                   "JSON), calibrated with --tg-calib")
    g.add_argument("--tg-calib", default="", help="tg-calib JSON for --tg-aa")
    g.add_argument("--tg-cg", default="", help="Tg of the CG model (K or tg-fit JSON)")
    g = p.add_argument_group("deposition (setup)")
    g.add_argument("--T-sub", default="", help="experimental substrate temperatures / K, e.g. 280,300,320, or "
                   "fractions of Tg, e.g. 0.75Tg,0.85Tg (default 0.75–0.95 Tg in five steps)")
    g.add_argument("--seeds", type=int, default=3, help="independent films per temperature")
    g.add_argument("--seed", type=int, default=1, help="first random seed")
    g.add_argument("--n", type=int, default=600, help="molecules per film")
    g.add_argument("--box", default="10", help="lateral box / nm (one value: square)")
    g.add_argument("--per-cycle", type=int, default=4, help="molecules per batch")
    g.add_argument("--cycle-ps", type=float, default=2000.0, help="CG time per batch / ps (surface relaxation time; "
                   "check that S_z no longer changes with it)")
    g.add_argument("--final-ps", type=float, default=2000.0, help="relaxation of the finished film / ps")
    g.add_argument("--T-mol", type=float, default=None, help="temperature of new molecules / K (default 1.25 × Tg "
                   "of the CG model)")
    g.add_argument("--new-cool-ps", type=float, default=None, help="cooling time of a new batch / ps (default: "
                   "--cycle-ps)")
    g.add_argument("--v-dep", type=float, default=0.1, help="approach velocity / nm ps⁻¹")
    g.add_argument("--grid", type=int, default=4, help="insertion grid (columns per side)")
    g.add_argument("--speedup", type=float, default=None, help="CG time-scale factor of cg-speedup (reported only)")
    g = p.add_argument_group("analysis")
    g.add_argument("--polar", default="", help="Gaussian polar output: Δn with per-molecule Thole polarizabilities")
    g.add_argument("--td", default="", help="Gaussian TD output: Θ of the S1 transition dipole and Δn at "
                   "--wavelength")
    g.add_argument("--e0", type=float, default=None, help="instead of --td: oscillator energy / eV for Δn at "
                   "--wavelength")
    g.add_argument("--wavelength", type=float, default=620.0, help="wavelength of Δn / nm")
    g.add_argument("--charges", default="", help="charges for the surface potential (default: --aa-itp)")
    g.add_argument("--eps", type=float, default=3.0, help="electronic permittivity screening the surface potential")
    g.add_argument("--fit-atoms", default="", help="rigid core for Θ (atom numbers, e.g. 1-24)")
    g.add_argument("--trim", type=float, default=1.0, help="surface layers left out at the bottom and top / nm")
    g.add_argument("--max-mol", type=int, default=0, help="Δn: at most this many molecules per frame (0: all)")
    g.add_argument("--exp", default="", help="measured values: CSV with T_sub_K and any of S_z, dn, gsp_mV_nm, theta "
                   "(source column optional)")
    g = p.add_argument_group("run")
    g.add_argument("--only", default="", help="run: one temperature or one film, e.g. T300 or T300/seed_01")
    g.add_argument("--stages", default="deposit,backmap,analyse", help="run: stages, comma separated")
    g.add_argument("--partial", action="store_true", help="run: analyse a temperature before all its films are "
                   "back-mapped")
    g.add_argument("--force", action="store_true", help="run: redo the analysis")
    g.add_argument("--gmx", default="gmx", help="GROMACS command")
    g.add_argument("--nt", type=int, default=8, help="threads of mdrun")
    g.add_argument("--out", default="", help="report: prefix of the report files (default DIR/depscan_report)")
    p.set_defaults(func=cmd_dep_scan)
