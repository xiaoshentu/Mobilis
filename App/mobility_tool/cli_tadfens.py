# -*- coding: utf-8 -*-
"""v2.12: excited states on film snapshots (tadf-snap), rates averaged over the ΔE_ST / SOC distribution with the
non-exponential delayed fluorescence (tadf-ens), and the MR-TADF / INVEST reference set with k_RISC calibration
(photo-bench)."""
import json
import os

ENS_NOTE = {
    "no_soc": "表中没有 SOC 列：所有构型用同一个 SOC (--soc)，只考虑 ΔE_ST 的分布",
    "one_frame": "每个分子只有一帧：全部涨落按静态处理 (非单指数程度的上限)；同一分子取多帧可以把快涨落平均掉",
}


def cmd_tadf_snap(a):
    from . import tadfsnap as TS
    if a.read:
        rows = TS.collect(a.read)
        out = a.out or os.path.join(a.read, "snapshots_states.csv")
        n = TS.write_table(rows, out, "emb")
        st = TS.summary(rows)
        for kind, lab in (("emb", "嵌入 (点电荷环境)"), ("gas", "气相 (同一几何)")):
            s = st.get(kind)
            if not s:
                continue
            soc = (f"，SOC(S1,T1) 平均 {s['soc_mean_cm']:.3g} cm⁻¹ (变异系数 {s['soc_cv']:.2f})"
                   if s["soc_mean_cm"] is not None else "，没有 SOC")
            print(f"{lab}：{s['n']} 个构型，ΔE_ST = {1000 * s['gap_mean_eV']:.0f} ± {1000 * s['gap_sigma_eV']:.0f} meV "
                  f"(σ(S1) {1000 * s['S1_sigma_eV']:.0f}，σ(T1) {1000 * s['T1_sigma_eV']:.0f} meV){soc}")
            if s["soc_printed_zero"]:
                print(f"  注意：{s['soc_printed_zero']} 个构型的 ⟨S1|H_SO|T1⟩ 打印为 0 (ORCA 只打印两位小数)：这些构型的"
                      "直接 RISC 按 0 计，真实值小于 0.01 cm⁻¹；MR 分子的 RISC 主要经 T2，请保留 T2 列")
        env = st.get("environment")
        if env:
            print(f"环境部分 (嵌入 − 气相，同一几何)：平均 {1000 * env['shift_mean_eV']:+.0f} meV，σ "
                  f"{1000 * env['sigma_eV']:.0f} meV；构象部分即气相的 σ")
        print(f"已写出 {out} ({n} 行)；下一步：tadf-ens {out}")
        if a.json:
            json.dump(st, open(a.json, "w", encoding="utf-8"), indent=1)
        return
    if not a.gro or not a.species or not a.res:
        raise SystemExit("生成作业需要 --gro、--species 与 --res (或用 --read 读取结果)")
    from .cli import _parse_species, _z_period
    from .morphology import read_gro
    species = _parse_species(a.species)
    frames = []
    for g in a.gro:
        fr = read_gro(g)
        frames += fr[-a.frames:] if a.frames else fr
    picks = TS.pick(frames, species, a.res, a.n_mol, a.every)
    outdir = a.export or "tadf_snap"
    n = TS.export(outdir, frames, species, picks, a.program, a.level, a.nroots, a.nproc, a.maxcore, a.mem, a.embed,
                  a.gas, _z_period(a.z_period))
    nm = len({k for _, k in picks})
    nf = len({f for f, _ in picks})
    print(f"已写出 {n} 个快照作业 ({nm} 个 {a.res} 分子 × {nf} 帧；{a.program}：TDA"
          + ("+ SOC" if a.program == "orca" else "，无 SOC") + f"，{a.level})：{outdir}")
    if a.embed:
        print(f"  嵌入：半径 {a.embed:g} Å 内主体与客体分子的中性 ESP 电荷作点电荷 (与 site-conf --embed 相同)"
              + ("；另写气相作业，用于分开构象与环境的贡献" if a.gas else ""))
    print(f"  运行：{os.path.join(outdir, 'run_snapshots.sh')} 或 run_snapshots.bat (可续算)；算完后："
          f"tadf-snap --read {outdir}")
    print("  同一分子取多帧：帧间 (ps–ns) 的快涨落在一次 RISC (μs) 内被平均，分子之间的差别才是静态无序")


def cmd_tadf_ens(a):
    from . import tadfens as E
    from .disorder import load as dload
    if a.table.lower().startswith("sigma:"):
        data = E.from_sigma(a.table.split(":", 1)[1], a.samples)
    elif a.table.lower().endswith(".json"):
        sh = dload(a.table, res=a.res)
        import numpy as np
        g0 = a.gap_mean if a.gap_mean is not None else 0.1
        data = {"site": np.arange(len(sh), dtype=float), "gap": g0 + sh[:, 0] - sh[:, 1]}
    else:
        data = E.read_table(a.table)
    if a.gap_mean is not None:
        data["gap"] = data["gap"] - data["gap"].mean() + a.gap_mean
    if a.soc is not None and "V" not in data:
        import numpy as np
        data["V"] = np.full(len(data["gap"]), a.soc)
    if a.soc_scale != 1.0 and "V" in data:
        data["V"] = data["V"] * a.soc_scale
    nominal = E.load_nominal(a.nominal, a.temp) if a.nominal else None
    lam = a.lam if a.lam is not None else (nominal.get("lambda") if nominal and nominal.get("lambda") else 0.15)
    rep, cur = E.ensemble(data, a.temp, lam, a.kr, a.k_ic, a.k_t, nominal, a.frames_as,
                          "S1" if a.excitation == "optical" else (0.25, 0.75))
    print(f"{rep['n_config']} 个构型，{rep['n_molecules']} 个分子 (每个 {rep['frames_per_molecule']:.1f} 帧)；T = "
          f"{a.temp:.0f} K，λ = {1000 * lam:.0f} meV，" + ("速率按 tadf 结果缩放" if nominal else "Marcus 速率"))
    sd = f"，静态 {1000 * rep['gap_sigma_static_eV']:.0f} / 动态 {1000 * rep['gap_sigma_dynamic_eV']:.0f} meV" \
        if rep.get("gap_sigma_dynamic_eV") is not None else ""
    print(f"  ΔE_ST = {1000 * rep['gap_mean_eV']:.0f} ± {1000 * rep['gap_sigma_eV']:.0f} meV{sd}；SOC 均方根 "
          f"{rep['soc_rms_cm']:.3g} cm⁻¹" + (f"，ΔE_ST 与 SOC 相关系数 {rep['corr_gap_soc']:+.2f}"
                                           if rep.get("corr_gap_soc") is not None else ""))
    print(f"  k_RISC：按平均 ΔE_ST 代入 {rep['k_RISC_at_mean']:.3g}；各分子平均 {rep['k_RISC_mean']:.3g} "
          f"(中位数 {rep['k_RISC_median']:.3g}，几何平均 {rep['k_RISC_geomean']:.3g}) s⁻¹；平均速率 / 代入值 = "
          f"{rep['jensen_ratio']:.2f}")
    if rep.get("k_RISC_gauss_analytic"):
        print(f"  高斯分布解析值 ⟨k_RISC⟩ = {rep['k_RISC_gauss_analytic']:.3g} s⁻¹ (无序相当于在 4λk_BT 之外再加 2σ² 的展宽)")
    if rep["k_RISC_T2_share"] > 0.01:
        print(f"  经 T2 的 RISC 占 {100 * rep['k_RISC_T2_share']:.0f}%")
    pc = rep["k_RISC_percentiles"]
    print(f"  各分子 k_RISC 68% 区间 {pc[1]:.3g}–{pc[3]:.3g}，95% 区间 {pc[0]:.3g}–{pc[4]:.3g} s⁻¹")
    print(f"  瞬态 PL ({'光激发' if a.excitation == 'optical' else '电激发 25/75'})：τ_瞬时 {rep['tau_prompt_s'] * 1e9:.3g} ns，"
          f"τ_延迟 {rep['tau_delayed_s'] * 1e6:.3g} μs (平均参数的单一分子 {rep['tau_delayed_single_s'] * 1e6:.3g} μs)，"
          f"PLQY {rep['PLQY_total']:.2f} (延迟 {rep['PLQY_delayed']:.2f})")
    if rep.get("k_RISC_app"):
        print(f"  按实验方法从瞬态提取：k_RISC {rep['k_RISC_app']:.3g}，k_ISC {rep['k_ISC_app']:.3g} s⁻¹")
    k = rep.get("kww")
    if k:
        print(f"  延迟部分拉伸指数：β = {k['beta']:.2f}，τ_K = {k['tau_K_s'] * 1e6:.3g} μs，⟨τ⟩ = "
              f"{k['tau_mean_s'] * 1e6:.3g} μs (rms log {k['rms_log']:.2f})" + ("；β < 0.9：明显非单指数，"
              "实验上用双指数拟合得到的 k_RISC 取决于拟合窗口" if k["beta"] < 0.9 else ""))
    for n in rep["notes"]:
        print("  注意：" + ENS_NOTE.get(n, n))
    cmp_ = None
    if a.exp_trpl:
        from .expspec import load_decay
        dec = load_decay(a.exp_trpl, a.time_unit or None)
        cmp_ = E.compare_trpl(cur["t_s"], cur["I"], dec, rep.get("kww", {}).get("t0_s") if rep.get("kww") else None)
        ke, kc = cmp_.get("kww_exp"), cmp_.get("kww_calc")
        if ke:
            print(f"  实测 TRPL ({os.path.basename(dec['path'])})：β = {ke['beta']:.2f}，⟨τ⟩ = "
                  f"{ke['tau_mean_s'] * 1e6:.3g} μs" + (f"；计算 β = {kc['beta']:.2f}，⟨τ⟩ = {kc['tau_mean_s'] * 1e6:.3g} μs"
                                                     if kc else ""))
        if "rms_log10" in cmp_:
            print(f"  共同时间窗 ({cmp_['n_points']} 点)：rms log10(实测/计算) = {cmp_['rms_log10']:.2f}，平均偏差 "
                  f"{cmp_['bias_log10']:+.2f}")
        rep["trpl_compare"] = {k_: v for k_, v in cmp_.items() if k_ not in ("t_exp_s", "I_exp_norm")}
        if ke and kc:                                   # calibration centre: delayed lifetime as a factor
            import math
            lr = math.log10(kc["tau_mean_s"] / ke["tau_mean_s"])
            rep["metrics"] = [{"group": "decay", "quantity": "tau_delayed_mean", "calc": kc["tau_mean_s"],
                               "exp": ke["tau_mean_s"], "calc_minus_exp": None, "log10_ratio": lr,
                               "factor": 10 ** abs(lr), "unit": "×"},
                              {"group": "decay", "quantity": "beta", "calc": kc["beta"], "exp": ke["beta"],
                               "calc_minus_exp": kc["beta"] - ke["beta"], "unit": "beta"}]
    stem = a.out or "tadf_ens"
    E.write_curve(stem + "_transient.csv", cur["t_s"], cur["I"], cur["I_single"])
    E.plot(stem + ".png", rep, cur, cmp_)
    with open(stem + ".json", "w", encoding="utf-8") as fh:
        json.dump(rep, fh, indent=1, default=float, ensure_ascii=False)
    print(f"已写出 {stem}.json、{stem}_transient.csv、{stem}.png")


def cmd_photo_bench(a):
    from . import photobench as P
    ref = P.load_reference(grades=a.grades, cls=None if a.cls == "all" else a.cls)
    c = P.counts(ref)
    print(f"光物理参考集：{c['rows']} 条 ({c['molecules']} 个分子，{c['articles']} 篇文献；A 级 {c['grade_A']} 条，"
          f"倒置能隙 {c['INVEST']} 条)；各量条数：k_RISC {c['k_risc']}、FWHM {c['fwhm_meV']}、峰位 {c['peak_nm']}、"
          f"ΔE_ST {c['dEST_eV']}、延迟寿命 {c['tau_d_us']}、k_r {c['k_r']}")
    if a.list or a.write:
        print(f"  {'分子 [主体]':<34s} {'类':<6s} {'峰/nm':>6s} {'FWHM':>9s} {'ΔE_ST':>7s} {'τ_d/μs':>8s} {'k_r':>8s} "
              f"{'k_RISC':>8s} 级 来源")
        def fm(v, f):
            return "—" if v is None else format(v, f)
        for r in ref:
            print(f"  {P.label(r)[:34]:<34s} {r['class']:<6s} {fm(r['peak_nm'], '.0f'):>6s} "
                  f"{fm(r['fwhm_meV'], '.0f'):>5s} meV {fm(r['dEST_eV'], '+.3f'):>7s} {fm(r['tau_d_us'], '.3g'):>8s} "
                  f"{fm(r['k_r'], '.2g'):>8s} {fm(r['k_risc'], '.2g'):>8s} {r['grade']}  {r['source']}")
        if a.write:
            P.write_reference(ref, a.write)
            print(f"已写出 {a.write}")
        if not (a.calc or a.calibrate or a.predict):
            return
    calc = P.read_calc(a.calc) if a.calc else None
    if calc:
        pairs = P.match(ref, calc)
        if not pairs:
            raise SystemExit(P.NO_CALC.format(p=a.calc))
        cmp_ = P.compare(pairs)
        if a.out or not (a.calibrate or a.predict):
            vs = P.metrics(pairs)
            vp = (a.out or "photo_bench") + "_vs_exp.json"
            with open(vp, "w", encoding="utf-8") as fh:
                json.dump({"metrics": vs, "summary": {k: {x: y for x, y in v.items() if x != "rows"}
                                                      for k, v in cmp_.items()}}, fh, indent=1, ensure_ascii=False)
            print(f"已写出 {vp}")
        print(f"\n计算对实验 ({len(pairs)} 对)：")
        for q, s in cmp_.items():
            if s["kind"] == "log" or s["kind"] == "ratio":
                print(f"  {s['label']:<6s} n={s['n']:<3d} 平均 log10(计算/实验) {s['mean']:+.2f}，MAE {s['mae']:.2f} "
                      f"(倍数 {10 ** s['mae']:.2f})，3 倍以内 {s['within3']:.0%}")
            else:
                print(f"  {s['label']:<6s} n={s['n']:<3d} 平均偏差 {1000 * s['mean']:+.0f} meV，MAE {1000 * s['mae']:.0f} meV")
    if a.calibrate or a.predict:
        base = "calc" if calc else "marcus"
        new = P.read_new(a.predict) if a.predict else None
        feats = [f.strip() for f in a.features.split(",") if f.strip()] if a.features else None
        rows, feats = P.build_table(ref, base, calc, new, a.soc, a.lam, a.temp, feats)
        if base == "marcus":
            print(f"\n物理基线：由实测 ΔE_ST 的 Marcus k_RISC (SOC {a.soc:g} cm⁻¹，λ {1000 * a.lam:.0f} meV，所有分子相同)"
                  "：半经验基线，用于在还没有计算结果时检验校准流程；正式使用请给 --calc (tadf / tadf-ens 的 k_RISC)")
        rep = P.calibrate(rows, feats, coverage=a.coverage, log=lambda m: None)
        print(f"\nk_RISC 校准：{rep['n_train']} 条实测值，描述符 {', '.join(feats)}；留一法 (log10 k_RISC)：")
        for k, r in rep["models"].items():
            m = r["loo"]
            print(f"  {k:<7s} MAE {m['mae']:.2f} (倍数 {10 ** m['mae']:.2f})，RMSE {m['rmse']:.2f}，Spearman "
                  f"{m['spearman']:.2f}，3 倍以内 {m['within3']:.0%}，区间覆盖 {r['loo_coverage']:.0%}")
        print(f"  选用 {rep['selected']}：{rep['models'][rep['selected']]['formula'].replace('μ', 'k')}")
        for p in rep["predictions"]:
            lo = f"{p['lo']:.2g}" if p["lo"] else "—"
            hi = f"{p['hi']:.2g}" if p["hi"] else "—"
            print(f"  预测 {p['name']}：物理 {p['mu_phys']:.3g} → 校准 {p['mu_pred']:.3g} s⁻¹ "
                  f"[{lo}, {hi}] ({rep['coverage']:.0%} 区间)")
        stem = a.out or "photo_bench"
        rep["quantity"] = "k_RISC"
        rep["baseline_kind"] = base
        model = rep.pop("_model")
        rep["model"] = model
        with open(stem + ".json", "w", encoding="utf-8") as fh:
            json.dump(rep, fh, indent=1, default=float, ensure_ascii=False)
        P.plot(rep, stem + "_parity.png")
        print(f"已写出 {stem}.json、{stem}_parity.png")


def add_parsers(sub):
    p = sub.add_parser("tadf-snap", help="Excited states of the emitters on MD snapshots of a host–guest film: "
                       "embedded TDA + SOC jobs (point charges of the environment) per molecule and frame, then "
                       "the table of S1, T1, T2, SOC for tadf-ens")
    p.add_argument("--gro", nargs="+", default=[], help="MD frames (multi-frame .gro) of the doped film")
    p.add_argument("--species", nargs="+", default=[], help="RES=folder for every residue (as site-disorder: geometry "
                   "and neutral ESP charges)")
    p.add_argument("--res", default="", help="residue name of the emitter")
    p.add_argument("--frames", type=int, default=0, help="use the last N frames (0: all)")
    p.add_argument("--every", type=int, default=1, help="every n-th frame")
    p.add_argument("--n-mol", type=int, default=0, help="number of emitter molecules (random, the same in every "
                   "frame; 0: all)")
    p.add_argument("--program", choices=["orca", "gaussian"], default="orca", help="program of the jobs (orca: TDA "
                   "with DOSOC; gaussian: energies only)")
    p.add_argument("--level", default="wB97X-D3 def2-SVP RIJCOSX def2/J", help="method line of the jobs")
    p.add_argument("--nroots", type=int, default=6, help="singlet and triplet roots")
    p.add_argument("--embed", type=float, default=15.0, help="radius of the point-charge environment / Å (0: gas "
                   "phase only)")
    p.add_argument("--gas", action="store_true", help="also the same geometry without point charges (conformational "
                   "part vs environment part)")
    p.add_argument("--z-period", default="", help="film periodicity in z, as site-disorder")
    p.add_argument("--nproc", type=int, default=8, help="processors per job")
    p.add_argument("--maxcore", type=int, default=3000, help="ORCA memory per core / MB")
    p.add_argument("--mem", default="8GB", help="Gaussian memory")
    p.add_argument("--export", default="", help="folder of the jobs (default tadf_snap)")
    p.add_argument("--read", default="", help="read the finished jobs of this folder → table")
    p.add_argument("--out", default="", help="table to write with --read (default <folder>/snapshots_states.csv)")
    p.add_argument("--json", default="", help="statistics as JSON (with --read)")
    p.set_defaults(func=cmd_tadf_snap)

    p = sub.add_parser("tadf-ens", help="Rates of an emitter in a disordered film: k_RISC averaged over the "
                       "distribution of ΔE_ST and SOC (not the rate at the mean gap), ensemble transient PL, stretched "
                       "exponential of the delayed fluorescence, comparison with measured TRPL")
    p.add_argument("table", help="table of tadf-snap (site, frame, S1, T1, T2, soc_s1t1, soc_s1t2, fosc), any table with "
                   "dEST (+ soc) columns, a film-sites JSON, or sigma:mean=0.12,gap=0.03,soc=0.5,soc_rel=0.3")
    p.add_argument("--nominal", default="", help="tadf JSON of the same emitter: its rates are scaled per "
                   "configuration (keeps the full vibronic calculation); otherwise Marcus rates")
    p.add_argument("--gap-mean", type=float, default=None, help="replace the mean ΔE_ST by this value / eV (e.g. "
                   "the adiabatic value of dh-energies) and keep the spread")
    p.add_argument("--lam", type=float, default=None, help="S1↔T1 reorganization energy / eV (default: from "
                   "--nominal, else 0.15)")
    p.add_argument("--soc", type=float, default=None, help="S1–T1 SOC / cm⁻¹ for tables without a SOC column")
    p.add_argument("--soc-scale", type=float, default=1.0, help="scale every SOC (e.g. a level-of-theory correction)")
    p.add_argument("--kr", type=float, default=1e8, help="S1 radiative rate / s⁻¹ (scaled per molecule by f·E² "
                   "when the table has fosc)")
    p.add_argument("--k-ic", type=float, default=0.0, help="S1 non-radiative rate / s⁻¹")
    p.add_argument("--k-t", type=float, default=0.0, help="T1 decay to S0 (phosphorescence + non-radiative) / s⁻¹")
    p.add_argument("--temp", type=float, default=300.0, help="temperature / K")
    p.add_argument("--frames-as", choices=["auto", "static", "dynamic"], default="auto",
                   help="auto: frames of one molecule are averaged (fast exchange), molecules form the static "
                        "ensemble; static: every row is its own molecule; dynamic: everything averaged")
    p.add_argument("--excitation", choices=["optical", "electrical"], default="optical",
                   help="optical (S1) or electrical (25 %% S1, 75 %% T1)")
    p.add_argument("--samples", type=int, default=2000, help="molecules drawn for sigma:")
    p.add_argument("--res", default=None, help="residue of the emitter in a film-sites JSON")
    p.add_argument("--exp-trpl", default="", help="measured transient PL (time, counts) to compare with")
    p.add_argument("--time-unit", default="", help="time unit of --exp-trpl when the header does not say (ns, us, ms)")
    p.add_argument("--out", default="", help="prefix of the outputs (default tadf_ens)")
    p.set_defaults(func=cmd_tadf_ens)

    p = sub.add_parser("photo-bench", help="Measured photophysics of MR-TADF and inverted-gap emitters (peak, FWHM, "
                       "k_r, k_RISC, delayed lifetime with article, host, temperature and grade); computed vs "
                       "measured, and k_RISC calibration with intervals for new emitters")
    p.add_argument("--list", action="store_true", help="list the reference values with their sources")
    p.add_argument("--write", default="", help="write the reference set as CSV")
    p.add_argument("--class", dest="cls", choices=["all", "MR", "INVEST"], default="all", help="emitter class")
    p.add_argument("--grades", default="AB", help="grades to use (A, AB)")
    p.add_argument("--calc", default="", help="computed values: CSV name[,host],k_risc,k_r,tau_d_us,peak_nm,fwhm_nm,"
                   "dEST_eV")
    p.add_argument("--calibrate", action="store_true", help="learn the systematic error of k_RISC (leave-one-out, "
                   "intervals); without --calc a Marcus baseline from the measured ΔE_ST is used")
    p.add_argument("--predict", default="", help="new emitters: CSV name,k_risc (computed) or dEST_eV, medium, "
                   "host_heavy")
    p.add_argument("--features", default="", help="descriptors (default dEST_eV,film,host_heavy)")
    p.add_argument("--soc", type=float, default=0.5, help="SOC of the Marcus baseline / cm⁻¹")
    p.add_argument("--lam", type=float, default=0.15, help="λ of the Marcus baseline / eV")
    p.add_argument("--temp", type=float, default=300.0, help="temperature of the Marcus baseline when the row has "
                   "none / K")
    p.add_argument("--coverage", type=float, default=0.8, help="nominal coverage of the intervals")
    p.add_argument("--out", default="", help="prefix of the outputs (default photo_bench)")
    p.set_defaults(func=cmd_photo_bench)
