# -*- coding: utf-8 -*-
"""Substrate-temperature scan of vapour-deposited films in one directory (dep-scan).

For a molecule with a coarse-grained model (cg-map → cg-bonded → cg-lj / cg-ibi) and its all-atom force field:
for every experimental substrate temperature T_sub the coarse-grained deposition runs at the same T/Tg
(T_CG = T_sub · Tg_CG / Tg_exp), with several seeds, grid insertion and two thermostats; every film is mapped back to
atoms and relaxed; then per temperature the order parameter S_z, the refractive-index anisotropy Δn (per-molecule
Thole, tensor Clausius–Mossotti), the transition-dipole orientation Θ and the surface-potential slope, all as
mean ± standard deviation over the seeds; finally S(T) is fitted with the rate model and one figure shows
everything against T_sub/Tg (with measured values when a table is given).

Layout:  DIR/scan.json (recipe and inputs), DIR/T300/seed_01 … (film-setup --seeds directories, back-mapped film in
seed_xx/backmap), DIR/T300/order.json, refractive.json, gsp.json, theta.json, DIR/jobs/ (one script per film and
cluster array scripts), DIR/depscan_report.json / .csv / .png.

Stages (each can be repeated; finished work is skipped, so an interrupted scan simply continues):
  setup   write the recipe and all film directories
  run     deposit → back-map → analyse (everything still missing; --only T300/seed_01 for one film, --stages to limit)
  scripts one shell script per film plus array scripts for SLURM and PBS
  status  what is finished
  report  table, rate-model fit and figure
"""
import csv
import glob
import json
import os

import numpy as np

STAGES = ("deposit", "backmap", "analyse")


# ------------------------------------------------------------------------------------------------ inputs
def read_tg(value, calib=None):
    """Tg / K from a number (suffix C for °C) or a JSON of tg-fit (preferred method); with calib (tg-calib JSON) the
    value is the computed all-atom Tg and the calibrated (experiment-like) Tg is returned."""
    if value in (None, ""):
        return None
    s = str(value).strip()
    if s.lower().endswith(".json"):
        d = json.load(open(s, encoding="utf-8"))
        if "Tg_K" in d:
            tg = float(d["Tg_K"])
        else:
            m = d.get("methods", {})
            f = m.get(d.get("preferred", "r2")) or m.get("r2") or m.get("two-line") or m.get("hyperbola")
            if not f:
                raise ValueError(f"{s}: no Tg in this file (tg-fit JSON expected)")
            tg = float(f["Tg_K"])
    elif s.upper().endswith("C"):
        tg = float(s[:-1]) + 273.15
    else:
        tg = float(s.rstrip("Kk"))
    if calib:
        c = json.load(open(calib, encoding="utf-8"))
        tg = float(c["a"]) + float(c["b"]) * tg
    return tg


def temperatures(spec, tg_exp):
    """Experimental substrate temperatures / K: a list "280,300,320" or fractions of Tg "0.7Tg,0.8Tg"; default
    0.75, 0.80, 0.85, 0.90, 0.95 Tg."""
    if not spec:
        return [float(round(f * tg_exp)) for f in (0.75, 0.80, 0.85, 0.90, 0.95)]
    out = []
    for x in str(spec).replace(",", " ").split():
        out.append(float(round(float(x[:-2]) * tg_exp)) if x.lower().endswith("tg") else float(x))
    return sorted(out)


def tag(T):
    return f"T{T:.0f}" if abs(T - round(T)) < 0.05 else f"T{T:.1f}".replace(".", "p")


def prerequisites(cfg):
    """[(item, ok, how to get it)] for the inputs of a scan."""
    def ok(p):
        return bool(p) and os.path.isfile(p)
    return [
        ("all-atom force field (itp)", ok(cfg.get("aa_itp")), "ff-build or your own itp (residue atom order = geometry)"),
        ("all-atom geometry", ok(cfg.get("aa_geom")), "optimized structure in the itp atom order"),
        ("CG mapping (_mapping.json)", ok(cfg.get("mapping")), "cg-map <structure> --gro <all-atom bulk frames>"),
        ("CG itp", ok(cfg.get("cg_itp")), "cg-bonded --mapping … --gro <mapped frames>"),
        ("CG non-bonded parameters", ok(cfg.get("nonbond")) or not cfg.get("nonbond"),
         "cg-lj (recommended) or cg-ibi → nonbond_params.itp"),
        ("measured or predicted Tg", bool(cfg.get("tg_exp")), "--tg-exp, or --tg-aa with --tg-calib (bulk-run → "
                                                              "tg-fit → tg-calib)"),
        ("Tg of the CG model", bool(cfg.get("tg_cg")), "bulk cooling run of the CG model → tg-fit"),
        ("polarizability (Δn)", ok(cfg.get("polar")) or not cfg.get("polar"), "Gaussian polar job of the molecule"),
        ("TD output (Θ, Δn at the wavelength)", ok(cfg.get("td")) or not cfg.get("td"), "Gaussian TD job"),
    ]


# ------------------------------------------------------------------------------------------------ setup
def setup(root, cfg):
    """Write scan.json and the seeds directories of every temperature. cfg: see cli_depscan."""
    from . import film as FM
    from .cgfilm import matched_T
    os.makedirs(root, exist_ok=True)
    for k in ("cg_itp", "mapping", "nonbond", "aa_itp", "aa_geom", "ff_top", "polar", "td", "charges", "exp"):
        if cfg.get(k):
            cfg[k] = os.path.abspath(cfg[k])
    cfg["library"] = [os.path.abspath(p) for x in cfg.get("library", []) for p in (sorted(glob.glob(x)) or [x])]
    miss = [n for n, good, _ in prerequisites(cfg) if not good]
    if miss:
        raise ValueError("missing inputs: " + "; ".join(miss) + " (dep-scan status lists how to get them)")
    tg_exp, tg_cg = float(cfg["tg_exp"]), float(cfg["tg_cg"])
    cfg["T_sub"] = temperatures(cfg.get("T_sub"), tg_exp)
    if not cfg.get("T_mol"):
        cfg["T_mol"] = round(1.25 * tg_cg, 1)
    jobs = []
    for T in cfg["T_sub"]:
        Tcg = round(matched_T(T, tg_exp, tg_cg), 1)
        d = os.path.join(root, tag(T))
        if not os.path.isfile(os.path.join(d, "seeds.json")):
            FM.setup_seeds(d, cfg["seeds"], seed=cfg.get("seed", 1), guest=(cfg["cg_itp"], cfg["mapping"]), hosts=[],
                           wt=0.0, n_total=cfg["n"], box_xy=tuple(cfg["box"]), per_cycle=cfg["per_cycle"],
                           cycle_ps=cfg["cycle_ps"], T_sub=Tcg, T_mol=max(cfg["T_mol"], Tcg), v_dep=cfg["v_dep"],
                           final_ps=cfg["final_ps"], cg=True, nonbond=cfg.get("nonbond") or None,
                           speedup=cfg.get("speedup"), insert_mode="grid", grid=cfg["grid"], thermostats=2,
                           new_cool_ps=cfg.get("new_cool_ps"))
        jobs.append({"tag": tag(T), "T_sub": T, "T_rel": T / tg_exp, "T_cg": Tcg})
    cfg["jobs"] = jobs
    name = json.load(open(os.path.join(root, jobs[0]["tag"], "seed_01", "film.json")))["names"][0]
    cfg["name"] = name
    save(root, cfg)
    write_scripts(root, cfg)
    return cfg


def save(root, cfg):
    with open(os.path.join(root, "scan.json"), "w", encoding="utf-8") as fh:
        json.dump(cfg, fh, indent=1, ensure_ascii=False)


def load(root):
    p = os.path.join(root, "scan.json")
    if not os.path.isfile(p):
        raise ValueError(f"{root}: no scan.json (run dep-scan setup first)")
    return json.load(open(p, encoding="utf-8"))


def seed_list(root, cfg, only=None):
    """[(job, seed directory)] (only: 'T300' or 'T300/seed_01')."""
    out = []
    for j in cfg["jobs"]:
        for d in json.load(open(os.path.join(root, j["tag"], "seeds.json")))["dirs"]:
            key = f"{j['tag']}/{d}"
            if only and only not in (j["tag"], key):
                continue
            out.append((j, os.path.join(root, j["tag"], d)))
    return out


# ------------------------------------------------------------------------------------------------ status
def seed_state(d):
    rec = json.load(open(os.path.join(d, "film.json")))
    dep = rec.get("status") == "finished"
    bm = os.path.isfile(os.path.join(d, "backmap", "relax.gro"))
    return {"deposited": dep, "cycle": rec.get("done", 0), "n_total": max(len(rec.get("sequence", [])), rec["n_total"]),
            "backmapped": bm}


def status(root):
    cfg = load(root)
    rows = []
    for j in cfg["jobs"]:
        seeds = [seed_state(d) for jj, d in seed_list(root, cfg, j["tag"])]
        an = {k: os.path.isfile(os.path.join(root, j["tag"], k + ".json")) for k in ("order", "refractive", "gsp",
                                                                                     "theta")}
        rows.append({**j, "seeds": len(seeds), "deposited": sum(s["deposited"] for s in seeds),
                     "backmapped": sum(s["backmapped"] for s in seeds), "molecules": sum(s["cycle"] for s in seeds),
                     "molecules_total": sum(s["n_total"] for s in seeds), "analysed": an})
    return cfg, rows


# ------------------------------------------------------------------------------------------------ run
def _cli(args, echo):
    from .cli import main
    echo("  > mobility " + " ".join(str(x) for x in args))
    main([str(x) for x in args])


def backmap(cfg, d, gmx, nt, echo=print, run_md=True, T=None):
    """cg-backmap of one finished CG film into seed/backmap (relaxed at T, default the experimental T_sub)."""
    name = cfg["name"]
    spec = f"{name}={cfg['mapping']},{cfg['aa_itp']}" + (f",{cfg['aa_geom']}" if cfg.get("aa_geom") else "")
    args = ["cg-backmap", os.path.join(d, "final_frames.gro"), "--species", spec, "--out", os.path.join(d, "backmap"),
            "--temp", T or cfg.get("T_relax") or 300.0, "--gmx", gmx, "--nt", nt]
    if cfg.get("library"):
        args += ["--library"] + list(cfg["library"])
    if cfg.get("ff_top"):
        args += ["--ff-top", cfg["ff_top"]]
    if run_md:
        args.append("--run")
    _cli(args, echo)


def analyse(root, cfg, job, echo=print, force=False):
    """order, refractive --thole, gsp and Θ of one temperature over its back-mapped seeds."""
    d = os.path.join(root, job["tag"])
    name = cfg["name"]
    done = []
    tb = str(cfg.get("trim_nm", 1.0))
    if force or not os.path.isfile(os.path.join(d, "order.json")):
        _cli(["order", d, "--resname", name, "--trim-bottom", tb, "--trim-top", tb, "--T", job["T_sub"],
              "--out", os.path.join(d, "order")], echo)
        done.append("order")
    if cfg.get("polar") and (force or not os.path.isfile(os.path.join(d, "refractive.json"))):
        args = ["refractive", "--polar", cfg["polar"], "--film", d, "--thole", "--resname", name, "--trim", tb,
                "--wavelength", cfg.get("wavelength", 620.0), "--out", os.path.join(d, "refractive")]
        if cfg.get("td"):
            args += ["--td", cfg["td"]]
        elif cfg.get("e0"):
            args += ["--e0", cfg["e0"]]
        if cfg.get("max_mol"):
            args += ["--max-mol", cfg["max_mol"]]
        _cli(args, echo)
        done.append("refractive")
    if (cfg.get("charges") or cfg.get("aa_itp")) and (force or not os.path.isfile(os.path.join(d, "gsp.json"))):
        _cli(["gsp", d, "--charges", f"{name}={cfg.get('charges') or cfg['aa_itp']}", "--trim", 10 * float(tb),
              "--eps", cfg.get("eps", 3.0), "--out", os.path.join(d, "gsp")], echo)
        done.append("gsp")
    if cfg.get("td") and (force or not os.path.isfile(os.path.join(d, "theta.json"))):
        th = theta_seeds(root, cfg, job, echo)
        if th:
            done.append("theta")
    return done


def theta_seeds(root, cfg, job, echo=print):
    """Θ of the S1 transition dipole in every back-mapped seed, mean ± standard deviation → theta.json."""
    from . import orientation as OR
    from . import seedagg as SA
    from .filmorder import parse_atoms
    sym, X, mu, _ = OR.read_tdm_log(cfg["td"], 1)
    per = []
    for _, sd in seed_list(root, cfg, job["tag"]):
        f = SA.frames_of(sd, SA.PREFER[:2])
        if not f:
            continue
        r = OR.film_theta(f, sym, X, mu, cfg["name"], frames=None, z_window=None,
                          fit_atoms=parse_atoms(cfg.get("fit_atoms", ""), len(sym)), max_rmsd=cfg.get("max_rmsd", 1.5))
        per.append({"label": os.path.basename(sd), "theta": r["theta"], "S": r["S"], "n": r["n_molecules"]})
    if not per:
        return None
    agg = SA.aggregate(per, ("theta", "S"))
    res = {"theta": agg["theta"]["mean"], "theta_sd": agg["theta"]["sd"], "S": agg["S"]["mean"], "seeds": per,
           "aggregate": agg}
    with open(os.path.join(root, job["tag"], "theta.json"), "w", encoding="utf-8") as fh:
        json.dump(res, fh, indent=1)
    echo(f"  Θ = {SA.fmt(agg['theta'])} ({job['tag']})")
    return res


def run(root, only=None, stages=STAGES, gmx="gmx", nt=8, echo=print, force=False, partial=False):
    """Everything still missing, in order. Returns the status rows afterwards."""
    from . import film as FM
    cfg = load(root)
    todo = seed_list(root, cfg, only)
    for j, d in todo:
        st = seed_state(d)
        if "deposit" in stages and not st["deposited"]:
            echo(f"{j['tag']}/{os.path.basename(d)}: deposition at T_CG = {j['T_cg']:g} K "
                 f"(T_sub {j['T_sub']:g} K)")
            FM.run(d, gmx, nt, echo=echo)
            st = seed_state(d)
        if "backmap" in stages and st["deposited"] and not st["backmapped"]:
            echo(f"{j['tag']}/{os.path.basename(d)}: back-mapping to atoms and relaxation")
            backmap(cfg, d, gmx, nt, echo, T=j["T_sub"])
    if "analyse" in stages:
        for j in cfg["jobs"]:
            if only and not only.startswith(j["tag"]):
                continue
            seeds = [seed_state(d) for _, d in seed_list(root, cfg, j["tag"])]
            nb = sum(s["backmapped"] for s in seeds)
            if nb == 0 or (nb < len(seeds) and not partial):
                echo(f"{j['tag']}: {nb}/{len(seeds)} films back-mapped, analysis waits (--partial analyses the "
                     "finished ones)")
                continue
            echo(f"{j['tag']}: analysis of {nb} films")
            analyse(root, cfg, j, echo, force)
    return status(root)[1]


# ------------------------------------------------------------------------------------------------ scripts
def write_scripts(root, cfg):
    """jobs/<T>_<seed>.sh (deposit + back-map one film), run_all.sh / .bat, submit_slurm.sh, submit_pbs.sh."""
    jd = os.path.join(root, "jobs")
    os.makedirs(jd, exist_ok=True)
    keys = [f"{j['tag']}/{os.path.basename(d)}" for j, d in seed_list(root, cfg)]
    names = []
    for k in keys:
        fn = k.replace("/", "_") + ".sh"
        names.append(fn)
        with open(os.path.join(jd, fn), "w", newline="\n") as fh:
            fh.write("#!/bin/bash\n# Mobilis dep-scan: deposition and back-mapping of one film (resumable)\n"
                     "cd \"$(dirname \"$0\")/..\"\n"
                     f"python -m mobility_tool dep-scan run . --only {k} --stages deposit,backmap "
                     "--gmx ${GMX:-gmx} --nt ${NT:-8}\n")
    with open(os.path.join(jd, "joblist.txt"), "w", newline="\n") as fh:
        fh.write("\n".join(names) + "\n")
    with open(os.path.join(root, "run_all.sh"), "w", newline="\n") as fh:
        fh.write("#!/bin/bash\ncd \"$(dirname \"$0\")\"\npython -m mobility_tool dep-scan run . --gmx ${GMX:-gmx} "
                 "--nt ${NT:-8}\npython -m mobility_tool dep-scan report .\n")
    bat = ["@echo off", "cd /d %~dp0", "if not defined GMX set GMX=gmx", "if not defined NT set NT=8",
           "python -m mobility_tool dep-scan run . --gmx %GMX% --nt %NT%", "python -m mobility_tool dep-scan report .",
           "pause"]
    with open(os.path.join(root, "run_all.bat"), "wb") as fh:
        fh.write(("\r\n".join(bat) + "\r\n").encode("utf-8"))
    n = len(names)
    with open(os.path.join(jd, "submit_slurm.sh"), "w", newline="\n") as fh:
        fh.write("#!/bin/bash\n#SBATCH --job-name=depscan\n#SBATCH --array=1-%d\n#SBATCH --cpus-per-task=8\n"
                 "#SBATCH --time=7-00:00:00\n# submit from this folder: sbatch submit_slurm.sh; afterwards:\n"
                 "#   python -m mobility_tool dep-scan run .. --stages analyse && python -m mobility_tool dep-scan "
                 "report ..\ncd \"$SLURM_SUBMIT_DIR\"\nexport NT=${SLURM_CPUS_PER_TASK:-8}\n"
                 "bash \"$(sed -n \"${SLURM_ARRAY_TASK_ID}p\" joblist.txt)\"\n" % n)
    with open(os.path.join(jd, "submit_pbs.sh"), "w", newline="\n") as fh:
        fh.write("#!/bin/bash\n#PBS -N depscan\n#PBS -J 1-%d\n#PBS -l select=1:ncpus=8\n#PBS -l walltime=168:00:00\n"
                 "cd \"$PBS_O_WORKDIR\"\nexport NT=8\nbash \"$(sed -n \"${PBS_ARRAY_INDEX}p\" joblist.txt)\"\n" % n)
    return names


# ------------------------------------------------------------------------------------------------ report
def _get(d, key):
    v = d.get(key)
    return float(v) if isinstance(v, (int, float)) else None


def collect(root):
    """Rows per temperature with mean and standard deviation of every analysed quantity."""
    cfg = load(root)
    rows = []
    for j in cfg["jobs"]:
        d = os.path.join(root, j["tag"])
        row = {"tag": j["tag"], "T_sub_K": j["T_sub"], "T_over_Tg": j["T_rel"], "T_cg_K": j["T_cg"]}
        for fn, pairs in (("order", (("S_z", "S_normal"), ("S_long", "S_long"))),
                          ("refractive", (("dn", "birefringence"), ("n_o", "n_o"), ("n_e", "n_e"))),
                          ("gsp", (("gsp_mV_nm", "slope_mV_nm"),)), ("theta", (("theta", "theta"),))):
            p = os.path.join(d, fn + ".json")
            if not os.path.isfile(p):
                continue
            r = json.load(open(p, encoding="utf-8"))
            for out, key in pairs:
                row[out] = _get(r, key)
                row[out + "_sd"] = _get(r, key + "_sd")
            row[fn + "_seeds"] = r.get("n_seeds", len(r.get("seeds", [])) or 1)
        rows.append(row)
    return cfg, rows


def read_exp(path):
    """Measured values: CSV with T_sub_K (or T_sub_C) and any of S_z, dn, gsp_mV_nm, theta (more rows per T allowed)."""
    out = []
    with open(path, encoding="utf-8-sig") as fh:
        for r in csv.DictReader(fh):
            r = {k.strip(): (v or "").strip() for k, v in r.items() if k}
            T = float(r["T_sub_K"]) if r.get("T_sub_K") else float(r["T_sub_C"]) + 273.15
            out.append({"T_sub_K": T, **{k: float(r[k]) for k in ("S_z", "dn", "gsp_mV_nm", "theta") if r.get(k)},
                        "source": r.get("source", "")})
    return out


def report(root, exp=None, out=None):
    """depscan_report.json / .csv / .png. Returns the report dictionary."""
    from . import filmorder as FO
    cfg, rows = collect(root)
    tg = float(cfg["tg_exp"])
    rep = {"name": cfg.get("name"), "Tg_exp_K": tg, "Tg_cg_K": cfg["tg_cg"], "rows": rows, "seeds": cfg["seeds"]}
    pts = [(r["T_sub_K"], r["S_z"]) for r in rows if r.get("S_z") is not None]
    if len(pts) >= 3:
        T, S = np.array(pts).T
        try:
            fit = FO.fit_rate_model(T, S)
            rep["rate_model"] = fit
            TT = np.linspace(min(T) - 10, max(T) + 10, 60)
            rep["rate_model_curve"] = {"T_K": TT.tolist(), "S": [float(x) for x in FO.predict(fit, TT)]}
        except (ValueError, RuntimeError, np.linalg.LinAlgError) as e:
            rep["rate_model_error"] = str(e)
    exp = exp or cfg.get("exp")
    if exp:
        rep["exp"] = read_exp(exp)
        rep["comparison"] = compare(rows, rep["exp"])
    base = out or os.path.join(root, "depscan_report")
    keys = ["tag", "T_sub_K", "T_over_Tg", "T_cg_K", "S_z", "S_z_sd", "S_long", "S_long_sd", "dn", "dn_sd", "n_o",
            "n_e", "theta", "theta_sd", "gsp_mV_nm", "gsp_mV_nm_sd"]
    with open(base + ".csv", "w", newline="", encoding="utf-8-sig") as fh:
        w = csv.writer(fh)
        w.writerow(keys)
        for r in rows:
            w.writerow(["" if r.get(k) is None else (f"{r[k]:.5g}" if isinstance(r[k], float) else r[k]) for k in keys])
    with open(base + ".json", "w", encoding="utf-8") as fh:
        json.dump(rep, fh, indent=1, default=float)
    figure(rep, base + ".png")
    return rep, base


def compare(rows, exp):
    """Computed vs measured at the measured temperatures (computed values interpolated linearly in T)."""
    out = []
    for key in ("S_z", "dn", "gsp_mV_nm", "theta"):
        cal = [(r["T_sub_K"], r[key]) for r in rows if r.get(key) is not None]
        if len(cal) < 1:
            continue
        cal.sort()
        for e in exp:
            if key not in e:
                continue
            T = e["T_sub_K"]
            if len(cal) == 1:
                v = cal[0][1] if abs(cal[0][0] - T) < 1 else None
            elif cal[0][0] - 1 <= T <= cal[-1][0] + 1:
                v = float(np.interp(T, *zip(*cal)))
            else:
                v = None
            if v is not None:
                out.append({"quantity": key, "T_sub_K": T, "calc": v, "exp": e[key], "diff": v - e[key],
                            "source": e.get("source", "")})
    return out


def figure(rep, path):
    from matplotlib.figure import Figure
    rows = rep["rows"]
    panels = [(k, lab) for k, lab in (("S_z", r"$S_z$ (plane normal)"), ("dn", r"$\Delta n = n_e - n_o$"),
                                       ("theta", r"$\Theta$ (transition dipole)"),
                                       ("gsp_mV_nm", r"GSP slope / mV nm$^{-1}$"))
              if any(r.get(k) is not None for r in rows)]
    if not panels:
        panels = [("S_z", r"$S_z$ (plane normal)")]
    fig = Figure(figsize=(3.2 * len(panels), 3.0))
    axs = fig.subplots(1, len(panels), squeeze=False)[0]
    tg = rep["Tg_exp_K"]
    for ax, (k, lab) in zip(axs, panels):
        pts = [(r["T_over_Tg"], r[k], r.get(k + "_sd") or 0.0) for r in rows if r.get(k) is not None]
        if pts:
            x, y, e = map(np.array, zip(*pts))
            ax.errorbar(x, y, yerr=e, fmt="o-", color="#2E6DB5", ms=4, capsize=3, lw=1, label="calc.")
        if k == "S_z" and rep.get("rate_model_curve"):
            c = rep["rate_model_curve"]
            ax.plot(np.array(c["T_K"]) / tg, c["S"], "--", color="#C8423B", lw=1, label="rate model")
        ex = [(e["T_sub_K"] / tg, e[k]) for e in rep.get("exp", []) if k in e]
        if ex:
            xe, ye = zip(*ex)
            ax.plot(xe, ye, "ks", ms=4, mfc="none", label="exp.")
        ax.axhline(0.667 if k == "theta" else 0.0, color="0.7", lw=0.6)
        ax.set_xlabel(r"$T_\mathrm{sub}/T_g$")
        ax.set_ylabel(lab)
        if pts or ex:
            ax.legend(frameon=False, fontsize=7)
    fig.suptitle(f"{rep.get('name') or ''}  (Tg {tg:.0f} K)", fontsize=9)
    fig.tight_layout()
    fig.savefig(path, dpi=200)
    return path
