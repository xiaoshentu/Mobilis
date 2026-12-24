"""命令行入口:  python -m mobility_tool <子命令> ..."""
import argparse
import os
import re
import sys

import numpy as np
import json
from pathlib import Path

from .adf import generate_adf_inputs, read_adf_transfer_integrals
from .crystal import find_dimers, find_molecules, read_cif
from .decomposition import decompose_reorg, export_decomposition_csv
from .gaussian_fcht import export_fcht, generate_fcht_inputs, read_fcht_log
from .ipea import ENERGY_KEYS, format_ip_ea, frontier_orbitals, ip_ea_from_energies
from .plots import figure_hr_duschinsky, figure_reorg_decomposition
from .mobility import compute_mobility, mobility_from_config, pathway_count
from .workflow import collect_group_couplings, prepare_dimer_jobs
from .reorganization import analyze_reorg, generate_reorg_inputs
from .transfer_integral import calc_transfer_integrals, generate_ti_inputs


def _common_gauss(p):
    p.add_argument("--method", default="B3LYP", help="泛函/方法 (默认 B3LYP)")
    p.add_argument("--basis", default="6-31G(d)", help="基组 (默认 6-31G(d))")
    p.add_argument("--nproc", type=int, default=8)
    p.add_argument("--mem", default="8GB")
    p.add_argument("--extra", default="", help='额外关键词, 如 "em=gd3bj"')
    p.add_argument("--program", default="g16", help="运行脚本中的高斯命令 (g16/g09)")


def _print_warnings(ws):
    for w in ws:
        print(f"  [警告] {w}")


def cmd_reorg_gen(a):
    carriers = {"hole": ["hole"], "electron": ["electron"], "both": ["hole", "electron"]}[a.carrier]
    m = generate_reorg_inputs(a.geom, a.outdir, a.name, a.method, a.basis, carriers, a.charge, a.mult,
                              a.ion_mult, a.nproc, a.mem, not a.no_freq, a.extra, a.program,
                              a.sp_method, a.sp_basis, a.solvent, a.ecp_basis)
    print(f"已在 {a.outdir} 生成: " + ", ".join(f"{s}.gjf" for s in m["files"]) + " 以及 run_reorg.sh")


def cmd_reorg_analyze(a):
    from . import quality
    qc = quality.begin(a)
    res = analyze_reorg(a.dir)
    print(f"\n重组能结果  {res['name']}  ({res['level']})")
    _print_warnings(res["warnings"])
    for carrier, r in res["results"].items():
        cn = "空穴" if carrier == "hole" else "电子"
        print(f"\n  {cn}:  λ1 = {r['lambda1_eV']:.4f} eV   λ2 = {r['lambda2_eV']:.4f} eV   "
              f"λ = {r['lambda_eV']:.4f} eV ({r['lambda_eV'] * 1000:.1f} meV)")
        for k, v in r.items():
            if k.startswith(("IP", "EA")):
                print(f"        {k} = {v:.4f}")
    if not res["results"]:
        print("  没有得到完整的四点能量，请检查计算是否完成。")
    print("\n" + format_ip_ea(res["ip_ea"], res["orbitals"]))
    if a.json:
        Path(a.json).write_text(json.dumps(res, indent=2, ensure_ascii=False), encoding="utf-8")
        print(f"\n结果已写入 {a.json}")
    quality.finish(a, qc, res)


def cmd_ti_gen(a):
    stems = generate_ti_inputs(a.outdir, a.dimer, a.na, a.mono_a, a.mono_b, a.name, a.method, a.basis,
                               a.charge, a.mult, a.nproc, a.mem, a.extra, a.program)
    print(f"已在 {a.outdir} 生成: " + ", ".join(f"{s}.gjf" for s in stems) + " 以及 run_ti.sh")


def cmd_ti_calc(a):
    if a.prefix:
        fa, fb, fab = (f"{a.prefix}_{s}.fchk" for s in ("A", "B", "AB"))
    else:
        fa, fb, fab = a.a, a.b, a.ab
    res = calc_transfer_integrals(fa, fb, fab, [o.strip() for o in a.orbitals.split(",")])
    print(f"\n转移积分 (二聚体投影法)  A={fa}  B={fb}  AB={fab}")
    _print_warnings(res["warnings"])
    print(f"  {'轨道':<8}{'J_eff/meV':>12}{'J_raw/meV':>12}{'S_AB':>12}{'e_A/eV':>11}{'e_B/eV':>11}")
    for lab, r in res["results"].items():
        print(f"  {lab:<8}{r['J_eff_meV']:12.3f}{r['J_raw_meV']:12.3f}{r['S_AB']:12.5f}"
              f"{r['e_A_eV']:11.4f}{r['e_B_eV']:11.4f}")
    print("  (空穴传输用 HOMO, 电子传输用 LUMO)")
    if a.json:
        Path(a.json).write_text(json.dumps(res, indent=2, ensure_ascii=False))
        print(f"结果已写入 {a.json}")


def _print_mobility(res):
    print(f"\nT = {res['temperature_K']:.2f} K   λ = {res['lambda_eV']:.4f} eV   n = {res['dimension']}")
    print(f"  {'路径':<10}{'r/Å':>9}{'J/meV':>10}{'数目':>6}{'k/s^-1':>13}{'P':>9}")
    for p in res["pathways"]:
        print(f"  {p['name']:<10}{p['r_A']:9.3f}{p['J_meV']:10.3f}{p['count']:6d}"
              f"{p['k_s-1']:13.4e}{p['P']:9.4f}")
    if res.get("rate") == "marcus-lz":
        print(f"  Landau–Zener 统一速率 (ω_eff = {res['omega_eff_cm-1']:.0f} cm⁻¹)：")
        print(f"  {'路径':<10}{'2J/λ':>8}{'κ_el':>8}{'势垒/meV':>10}{'k/k_Marcus':>12}")
        for p in res["pathways"]:
            print(f"  {p['name']:<10}{p['two_J_over_lambda']:8.3f}{p['kappa_el']:8.3f}{p['barrier_meV']:10.1f}"
                  f"{p['k_over_Marcus']:12.3f}" + ("  无势垒" if p["barrierless"] else ""))
        if res["barrierless_paths"]:
            print(f"  [警告] 路径 {', '.join(res['barrierless_paths'])} 的 2J ≥ λ 或绝热势垒为零：电荷离域，"
                  f"跳跃模型不适用，请用 tlt / frame-tlt")
    print(f"  扩散系数 D = {res['D_cm2_s']:.4e} cm^2/s   [无规行走 D = Σ k r²/2n]")
    print(f"  迁移率   μ = {res['mobility_cm2_Vs']:.4f} cm^2/(V·s)")
    if "mobility_Marcus_cm2_Vs" in res:
        print(f"  (对比) 非绝热 Marcus：μ = {res['mobility_Marcus_cm2_Vs']:.4f} cm^2/(V·s)")
    if "mobility_DG_cm2_Vs" in res:
        print(f"  (对比) Deng–Goddard 式 D = Σ r²kP/2n：μ = {res['mobility_DG_cm2_Vs']:.4f} cm^2/(V·s)，"
              f"偏小 {res['mobility_cm2_Vs'] / max(res['mobility_DG_cm2_Vs'], 1e-300):.1f} 倍")
    if "mobility_principal_cm2_Vs" in res:
        w = res["mobility_principal_cm2_Vs"]
        print(f"  迁移率张量主值 = {w[0]:.4f}, {w[1]:.4f}, {w[2]:.4f} cm^2/(V·s)  "
              f"平均 {res['mobility_tensor_average_cm2_Vs']:.4f}")


def _omega_eff(a):
    """--omega-eff, or the λ-weighted rms frequency of the reorg-decomp mode files (--modes); None for --rate marcus."""
    if getattr(a, "rate", "marcus") != "marcus-lz":
        return None
    if getattr(a, "omega_eff", None):
        return float(a.omega_eff)
    if getattr(a, "modes", None):
        from .mobility import omega_eff_from_modes
        from .tunneling import modes_from_files
        w = omega_eff_from_modes(modes_from_files(a.modes))
        print(f"反应坐标有效频率 ω_eff = {w:.0f} cm⁻¹ (由模式文件 λ 加权)")
        return w
    raise SystemExit("--rate marcus-lz 需要 --omega-eff (cm⁻¹) 或 --modes (reorg-decomp 写出的模式文件)")


T_TABLE_DIM = "angle-resolved table {t}: {d}D (columns {c})"
T_LEGACY = ("note: '{old}' is superseded by '{new}'. It still runs and stays available, but new work should use "
            "the new command.")


def _table_dim(path):
    """2 for a (name, d, theta, Ve, Vh) table, 3 for (name, x, y, z, Ve, Vh, count)."""
    import csv as _csv
    with open(path, encoding="utf-8-sig") as fh:
        head = {k.strip().lower() for k in next(_csv.reader(fh), [])}
    if {"x", "y", "z"} <= head:
        return 3, "x, y, z"
    if head & {"theta", "θ", "d", "r"}:
        return 2, "d, theta"
    from . import i18n
    raise SystemExit(i18n.tr_cli("--table: need the columns d, theta (2D) or x, y, z (3D) besides Ve / Vh"))


def _legacy(func, old, new):
    def run(a):
        from . import i18n
        print(i18n.tr_cli(T_LEGACY).format(old=old, new=new))
        return func(a)
    run.__name__ = getattr(func, "__name__", "run")
    return run


def cmd_mobility(a):
    from . import quality
    qc = quality.begin(a)
    if getattr(a, "config", None):
        if a.path or a.dimers or a.table:
            raise ValueError("--config / --path / --dimers / --table: mutually exclusive")
        cfg = json.loads(Path(a.config).read_text(encoding="utf-8-sig"))
        if not isinstance(cfg, dict):
            raise ValueError("QC: config JSON")
        a.rate = a.rate or cfg.get("rate", "marcus")
        if a.rate != "marcus-lz" and (a.omega_eff is not None or a.modes):
            raise ValueError("--omega-eff / --modes: --rate marcus-lz")
        if a.omega_eff is None and not a.modes:
            a.omega_eff = cfg.get("omega_eff_cm")
    else:
        a.rate = a.rate or "marcus"
        if a.dim is None:
            a.dim = 3
    if getattr(a, "table", None):                    # v2.13.1: mobility2d / mobility3d merged into mobility --table
        from . import i18n
        if getattr(a, "qc_out", ""):
            raise ValueError("--qc-out: --config / --path / --dimers")
        dim, cols = _table_dim(a.table)
        print(i18n.tr_cli(T_TABLE_DIM).format(t=a.table, d=dim, c=cols))
        if a.temp is None:
            a.temp = 300.0
        if a.model is None:
            a.model = "tensor"
        return cmd_mobility2d(a) if dim == 2 else cmd_mobility3d(a)
    if a.temp is None and not a.config:
        a.temp = 298.15
    om = _omega_eff(a)
    if a.dimers:
        if a.lam is None:
            raise SystemExit("使用 --dimers 时需要 --lam")
        from .crystal import mobility_pathways_from_dimers
        coup, errors = collect_group_couplings(a.dimers, a.program)
        for g, e in errors.items():
            print(f"  [警告] G{g}: {e}")
        key = "hole" if a.carrier == "hole" else "electron"
        paths = mobility_pathways_from_dimers(Path(a.dimers) / "dimers.json",
                                              {g: abs(v[key]) for g, v in coup.items() if v.get(key) is not None})
        info = json.loads((Path(a.dimers) / "dimers.json").read_text(encoding="utf-8"))
        ops = info.get("point_ops")
        if a.cif:
            from .crystal import point_ops_cart, read_cif
            ops = point_ops_cart(read_cif(a.cif))
        if not ops:
            print("  [提示] dimers.json 中没有晶体点群 (v1.21.2 以前导出)；每个晶胞多于两个分子时请加 --cif 以对称化张量")
        results = [compute_mobility(a.lam, paths, a.temp, a.dim, point_ops=ops, rate=a.rate, omega_cm=om)]
    elif a.config:
        if a.temp is not None:
            cfg["temperatures"] = [a.temp]
        for key, val in (("lambda_eV", a.lam), ("dimension", a.dim), ("rate", a.rate), ("omega_eff_cm", om)):
            if val is not None:
                cfg[key] = val
        qc.config(cfg)
        if qc.data["status"] == "error":
            quality.finish(a, qc)
        results = mobility_from_config(cfg)
    else:
        if a.lam is None or not a.path:
            raise SystemExit("请提供 --config，或同时提供 --lam 和至少一个 --path r,J_meV[,count]")
        paths = []
        for i, s in enumerate(a.path):
            v = [float(x) for x in s.split(",")]
            if len(v) not in (2, 3):
                raise ValueError("--path r,J_meV[,count]")
            paths.append({"name": f"P{i + 1}", "r": v[0], "J_meV": v[1], "count": pathway_count(v[2]) if len(v) > 2 else 1})
        qc.config(dict(lambda_eV=a.lam, pathways=paths, temperature=a.temp, dimension=a.dim,
                       rate=a.rate, omega_eff_cm=om))
        if qc.data["status"] == "error":
            quality.finish(a, qc)
        results = [compute_mobility(a.lam, paths, a.temp, a.dim, rate=a.rate, omega_cm=om)]
    qc.data["parameters"]["effective"] = [{k: row.get(k) for k in
        ("temperature_K", "lambda_eV", "dimension", "rate", "omega_eff_cm-1")} for row in results]
    quality.finish(a, qc, results)
    for r in results:
        _print_mobility(r)
    if a.json:
        Path(a.json).write_text(json.dumps(results, indent=2, ensure_ascii=False))
        print(f"\n结果已写入 {a.json}")


def cmd_decomp(a):
    res = decompose_reorg(a.neutral, a.ion, a.bond_scale)
    print("\n重组能分解 (谐振近似, meV)        简正模式     内坐标    RMSD/Å")
    for key, lab in (("neutral", "λ1 (中性态势能面)"), ("ion", "λ2 (离子态势能面)")):
        r = res[key]
        print(f"  {lab:<22}{r['lambda_normal_modes_meV']:12.2f}{r['lambda_internal_meV']:11.2f}{r['rmsd_A']:10.4f}")
        if r["n_imaginary"]:
            print(f"  [警告] 存在 {r['n_imaginary']} 个虚频")
        for w in r.get("warnings", []):
            print(f"  [警告] {lab}: {w}")
    print(f"  {'合计':<22}{res['lambda_total_normal_modes_meV']:12.2f}{res['lambda_total_internal_meV']:11.2f}")
    rms = max(res["neutral"]["rmsd_A"], res["ion"]["rmsd_A"])
    if rms > 0.5 or res["lambda_total_normal_modes_meV"] > 2000:
        print(f"  [警告] 两个极小点结构相差 {rms:.2f} Å (RMSD)：离子优化到了另一个构象 (环转动或翻转)，谐振分解在这里不成立，"
              "λ 没有意义。请从中性结构出发重新优化离子 (geom=check 读的是中性态的 chk)，或用 reorg-gen 四点法的单点能")
    for key, lab in (("neutral", "λ1"), ("ion", "λ2")):
        r = res[key]
        print(f"\n{lab} 按内坐标类型: " + ", ".join(f"{k} {v:.2f}" for k, v in r["internal_by_type_meV"].items()))
        print(f"{lab} 贡献最大的 {a.top} 个振动模式:\n   频率/cm-1    黄昆因子S    λ_i/meV")
        for m in sorted(r["modes"], key=lambda m: -m["lambda_meV"])[:a.top]:
            print(f"   {m['freq_cm-1']:9.1f}{m['S']:13.4f}{m['lambda_meV']:11.3f}")
        print(f"{lab} 贡献最大的 {a.top} 个内坐标:")
        for x in sorted(r["internal"], key=lambda x: -abs(x["lambda_meV"]))[:a.top]:
            print(f"   {x['type']:<9}{x['atoms']:<14}{x['elements']:<12}Δ={x['delta']:+9.4f}  {x['lambda_meV']:9.3f}")
    if a.csv:
        files = export_decomposition_csv(res, a.csv)
        print(f"\n已导出 {len(files)} 个 CSV 到 {a.csv}")


def cmd_adf_gen(a):
    r = generate_adf_inputs(a.outdir, a.dimer, a.na, a.mono_a, a.mono_b, a.name, a.functional, a.basis,
                            a.style, a.quality)
    print(f"已生成 {r['script']}\n计算完成后读取: {r['result_file']}")


def cmd_adf_read(a):
    res = read_adf_transfer_integrals(a.file)
    print(f"\n{'通道':<28}{'V/meV':>11}{'J/meV':>11}{'S':>10}{'e1/eV':>10}{'e2/eV':>10}")
    for ch, r in res.items():
        print(f"{ch:<28}{r.get('V_meV', float('nan')):11.3f}{r.get('J_meV', float('nan')):11.3f}"
              f"{r.get('S', float('nan')):10.5f}{r.get('e1_eV', float('nan')):10.4f}{r.get('e2_eV', float('nan')):10.4f}")


def cmd_crystal(a):
    crys = read_cif(a.cif)
    for w in crys["warnings"]:
        print(f"  [警告] {w}")
    mols = find_molecules(crys)
    print(f"晶胞内 {len(mols)} 个分子，原子数 {[len(m['symbols']) for m in mols]}")
    res = find_dimers(crys, mols, ref=a.ref - 1, cutoff=a.cutoff,
                      criterion="centroid" if a.centroid else "atom")
    print(f"近邻 {len(res['dimers'])} 个，等价组 {len(res['groups'])} 个")
    for g in res["groups"]:
        d = g["members"][0]
        print(f"  G{g['id']:<3} 数目 {len(g['members'])}  质心距 {d['r_centroid']:7.3f} Å  最短原子距 {d['d_min']:6.3f} Å")
    if a.outdir:
        if a.program == "gaussian":
            st = dict(method=a.method, basis=a.basis, nproc=a.nproc, mem=a.mem)
        else:
            st = dict(functional=a.method, basis=a.basis)
        prepare_dimer_jobs(res, a.outdir, program=a.program, **st)
        print(f"已在 {a.outdir} 导出二聚体与 {a.program} 输入；计算后用 mobility --dimers {a.outdir} 计算迁移率")


def cmd_ipea(a):
    from . import ipea as IE
    if a.compare or a.eom_ip or a.eom_ea:
        _ipea_compare(a, IE)
        return
    if a.dir:
        from .reorganization import analyze_reorg
        r = analyze_reorg(a.dir)
        _print_warnings(r["warnings"])
        energies, orb = r["energies_Ha"], r["orbitals"]
    else:
        energies = {k: v for (k, _), v in zip(ENERGY_KEYS, a.energies or []) if v is not None}
        orb = None
    if a.orbitals:
        orb = frontier_orbitals(a.orbitals)
    print(format_ip_ea(ip_ea_from_energies(energies), orb))


def _ipea_compare(a, IE):
    """Several levels side by side (ΔSCF folders of reorg-gen, EOM-CCSD outputs), optionally against a reference."""
    from .reorganization import analyze_reorg
    levels = []
    items = list(a.compare or [])
    if a.dir:
        items.insert(0, "dir=" + a.dir)
    for it in items:
        lab, path = it.split("=", 1) if "=" in it else (os.path.basename(os.path.normpath(it)), it)
        report = analyze_reorg(path)
        _print_warnings(report["warnings"])
        res = ip_ea_from_energies(report["energies_Ha"])
        levels.append((lab, {k: v["eV"] for k, v in res.items()}))
    if a.eom_ip or a.eom_ea:
        e = IE.eom_ip_ea(a.eom_ip, a.eom_ea, a.eom_ea_sign)
        lab = e.get("IP_method") or e.get("EA_method")
        levels.append((lab, {k: e[k] for k in ("IP_v", "EA_v") if k in e}))
        if "IP_roots_eV" in e:
            print(f"{e['IP_method']}: {len(e['IP_roots_eV'])} roots, lowest {e['IP_v']:.3f} eV = vertical IP")
        if "EA_roots_eV" in e:
            print(f"{e['EA_method']}: {len(e['EA_roots_eV'])} roots, root used {e['EA_root_eV']:+.3f} eV → vertical "
                  f"EA = {e['EA_v']:.3f} eV (--eom-ea-sign {a.eom_ea_sign})")
    ref = None
    if a.ref:
        ref = {k.strip(): float(v) for k, v in (x.split("=") for x in a.ref.split(","))}
        ref = {"IP": ref.get("IP"), "EA": ref.get("EA")}
    rows = IE.compare_levels(levels, ref)
    print(IE.compare_text(rows, ref))
    if a.out:
        IE.write_compare_csv(rows, a.out)
        print("Written: " + a.out)


def cmd_hirshfeld(a):
    """Hirshfeld surfaces of molecules in their crystals (promolecular densities): d_norm, fingerprints, contacts,
    publication panels; several CIFs give one multi-row figure as well."""
    from . import crystenv as CE
    items = []
    for k, cif in enumerate(a.cif):
        items.append(_hirshfeld_one(a, cif, CE, len(a.cif) > 1))
    if len(items) > 1:
        out = a.panel or os.path.join(os.path.dirname(os.path.abspath(a.cif[0])), "hirshfeld_panel.png")
        files = CE.hirshfeld_panel(items, out, cmap=a.fp_cmap, dpi=a.dpi, neighbours=not a.no_neighbours)
        print(f"多分子组图 (每行：表面 | 接触百分比 | 指纹图)：{', '.join(files)}")


def _hirshfeld_one(a, cif, CE, many):
    from .crysprep import formula
    cl, info = CE.hirshfeld_cluster(cif, a.radius)
    hs = CE.hirshfeld_surface(cl, spacing=a.spacing)
    solv = np.array([formula(cl[k][0]) != info["host"] for k in hs["env_mol"]])
    solv_pct = 100 * hs["varea"][solv].sum() / hs["varea"].sum()
    stem = (a.out + "_" + os.path.splitext(os.path.basename(cif))[0]) if (a.out and many) else \
        (a.out or os.path.splitext(cif)[0] + "_hirshfeld")
    name = os.path.splitext(os.path.basename(cif))[0]
    print(f"{cif}: 中心分子 {len(cl[0][0])} 个原子，周围 {len(cl) - 1} 个分子")
    print(f"  Hirshfeld 表面积 {hs['area_A2']:.1f} Å²，体积 {hs['volume_A3']:.1f} Å³；"
          f"d_norm 最小 {hs['dnorm_min']:.3f}，d_norm < 0 (短于范德华半径和) 的面积 {hs['n_red_area_A2']:.1f} Å²")
    s_in, i_in, s_out, d = hs["closest_contact"]
    print(f"  最近接触：{s_in}{i_in}···{s_out}，d_i + d_e = {d:.2f} Å")
    print("  接触类型占表面积的百分比：")
    for k, v in hs["contacts_percent"].items():
        if v >= 0.1:
            print(f"    {k:<8s} {v:5.1f} %")
    if info["solvent"]:
        print(f"  溶剂分子 ({', '.join(info['solvent'])}) 占表面接触的 {solv_pct:.1f} %：晶体堆积受溶剂影响，"
              "不一定代表薄膜中的堆积")
    cc = hs["contacts_percent"].get("C···C", 0.0)
    print(f"  C···C (π–π 堆积) {cc:.1f} %" + ("：存在明显 π–π 堆积" if cc > 8 else "：π–π 堆积很少"))
    CE.hirshfeld_figure(hs, stem + "_overview.png", color=a.color, title=name, dpi=min(a.dpi, 300))
    files = CE.hirshfeld_paper(hs, stem, name, cmap=a.fp_cmap, dpi=a.dpi, neighbours=not a.no_neighbours)
    files += CE.write_surface_files(hs, stem)
    with open(stem + "_contacts.csv", "w", encoding="utf-8") as fh:
        fh.write("contact,percent\n" + "".join(f"{k},{v:.2f}\n" for k, v in hs["contacts_percent"].items()))
    print(f"已写出 {os.path.basename(stem)}_overview.png、{', '.join(os.path.basename(f) for f in files)}、"
          f"{os.path.basename(stem)}_contacts.csv (条形图与指纹图另有 PDF / SVG 矢量图)")
    return name, hs


def cmd_embed_gen(a):
    """TD-DFT of the molecule in the crystal field (CHELPG background charges) against the gas phase."""
    from . import crystenv as CE
    meta_p = os.path.join(a.out, "embed.json")
    if a.cif and not os.path.exists(meta_p) or a.cif and a.restart:
        info = CE.write_stage1(a.cif, a.out, a.radius, a.level_opt, a.nproc, a.mem)
        print(f"{a.cif}: 中心分子 {info['n_atoms']} 个原子，{a.radius:g} Å 内的环境 {info['n_env']} 个分子 "
              f"({info['n_env_atoms']} 个原子)")
        print(f"第 1 步：已写出 {info['stem']}_01_optH.gjf (只优化 H，重原子固定在晶体位置；再算 CHELPG 电荷)")
        if not a.charges:
            print(f"  算完后把 {info['stem']}_01_optH.log 放回 {a.out}，再运行：mobilis embed-gen --out {a.out}")
            return
    if not os.path.exists(meta_p):
        raise SystemExit("先用 --cif 生成第 1 步")
    import json
    meta = json.load(open(meta_p, encoding="utf-8"))
    stem = meta["stem"]
    cry, gas = CE.find_logs(a.out, stem, "02_crystal_td"), CE.find_logs(a.out, stem, "03_gas_td")
    if cry and gas and not a.restart:
        rows, dEST = CE.compare_td(cry, gas)
        print(f"晶体场 (背景电荷) 与气相的激发能 (同一几何、同一方法)：")
        print(f"  {'态':<4s} {'晶体 / eV':>10s} {'气相 / eV':>10s} {'位移 / meV':>11s} {'f 晶体':>8s} {'f 气相':>8s}")
        for r in rows:
            print(f"  {r['state']:<4s} {r['E_crystal']:10.3f} {r['E_gas']:10.3f} {r['shift_meV']:11.0f} "
                  f"{r['f_crystal']:8.4f} {r['f_gas']:8.4f}")
        if dEST:
            print(f"  ΔE(S1–T1)：晶体 {dEST[0]:.3f} eV，气相 {dEST[1]:.3f} eV")
        print("  晶体场的 fchk 可直接用于 hole-electron / orbital-fig (环境不在波函数中)")
        return
    log = CE.find_logs(a.out, stem, "01_optH")
    q = None
    if a.charges:
        from .oniom import read_charges
        q = read_charges(a.charges)
    if log is None and q is None:
        raise SystemExit(f"{a.out} 中没有 {stem}_01_optH.log；或用 --charges 直接给出单体电荷")
    info = CE.write_stage2(a.out, log, q, a.nstates, a.level, a.radius if a.radius != 6.0 else None)
    print(f"第 2 步：{info['n_env']} 个环境分子 → {info['n_charges']} 个背景电荷 (单分子电荷和 {info['sum_q']:+.3f})；"
          f"{info['note']}")
    print(f"已写出 {stem}_02_crystal_td.gjf (晶体场) 与 {stem}_03_gas_td.gjf (气相，同一几何)、{stem}_cluster.xyz")
    print(f"  算完后把两个 log 放回 {a.out}，再运行：mobilis embed-gen --out {a.out}  → 激发能位移")


def cmd_orbital_fig(a):
    import os
    from . import orbplot as OP
    from .wavefunction import Wavefunction
    w = Wavefunction(a.fchk)
    stem = os.path.splitext(a.fchk)[0]
    out = a.out or stem + "_orbitals.png"
    if a.studio:
        from .studio import frontier
        frontier(w,out,.035 if a.iso is None else a.iso,a.width,a.transparent,a.spin,spacing=a.spacing)
        print(out)
        return
    orbs = [x.strip() for x in a.orbitals.split(",") if x.strip()]
    info = OP.orbital_figure(w, out, orbs, a.iso, a.iso_frac, a.spacing, a.scheme, style=a.style,
                             levels=not a.no_levels, cube_prefix=stem if a.cubes else None, dpi=a.dpi)
    for lab, e, iso in zip(info["orbitals"], info["energies_eV"], info["isovalues"]):
        print(f"{lab:<8s} {e:8.3f} eV   等值 {iso:.4f}")
    if "gap_eV" in info:
        print(f"HOMO–LUMO 能隙 {info['gap_eV']:.3f} eV；|φ_H| 与 |φ_L| 的重叠 {info['overlap_abs']:.3f}，"
              f"|φ|² 质心距离 {info['centroid_distance_A']:.2f} Å")
    if a.cubes:
        cubes = [f"{stem}_{lab}.cub" for lab in info["orbitals"]]
        iso = float(np.mean(info["isovalues"]))
        OP.write_vmd(stem + "_orbitals.vmd", cubes, iso)
        OP.write_pml(stem + "_orbitals.pml", cubes, iso)
        print(f"已写出 cube 文件与 {stem}_orbitals.vmd (VMD: source)、{stem}_orbitals.pml (PyMOL: run)")
    print(f"已写出 {out}")


def cmd_hole_electron(a):
    import os
    from . import orbplot as OP
    from .wavefunction import Wavefunction, write_cube
    w = Wavefunction(a.fchk)
    res, ch, ce = OP.hole_electron(w, a.log, a.state, a.spacing)
    mult = res["multiplicity"].split("-")[0]
    print(f"Excited State {a.state} ({mult}, {res['E_eV']:.3f} eV)：{res['n_configs']} 个组态，打印出的权重 "
          f"{res['weight_printed']:.3f}")
    print(f"  Sr = {res['Sr']:.3f}，Sm = {res['Sm']:.3f}，D = {res['D_A']:.2f} Å，H = {res['H_A']:.2f} Å，t = {res['t_A']:.2f} Å，"
          f"Δσ = {res['delta_sigma_A']:.2f} Å")
    print(f"  性质：{OP.classify(res)}")
    if res["weight_printed"] < 0.45:
        print("  [注意] 输出只列出系数 > 0.1 的组态；需要完整组态时在 TD 计算中加 iop(9/40=4)")
    stem = os.path.splitext(a.log)[0]
    out = a.out or f"{stem}_S{a.state}_hole_electron.png"
    OP.hole_electron_figure(w, res, ch, ce, out)
    if a.cubes:
        write_cube(f"{stem}_S{a.state}_hole.cub", ch)
        write_cube(f"{stem}_S{a.state}_electron.cub", ce)
    print(f"已写出 {out}")


def cmd_geom_diff(a):
    import os
    from . import orbplot as OP
    from .bench import molecule_from_file
    sym, X0 = molecule_from_file(a.ref)
    for f in a.others:
        s2, X = molecule_from_file(f)
        if [x.capitalize() for x in s2] != [x.capitalize() for x in sym]:
            raise SystemExit(f"{f}: 原子顺序或元素与 {a.ref} 不同")
        gc = OP.geometry_change(sym, X0, X, not a.all_atoms_fit)
        lab = f"{os.path.basename(f)} vs {os.path.basename(a.ref)}"
        print(f"{lab}: RMSD {gc['rmsd_all']:.3f} Å (重原子 {gc['rmsd_heavy']:.3f} Å)，最大位移 {gc['max_disp']:.3f} Å "
              f"({sym[gc['max_atom']]}{gc['max_atom'] + 1})")
        for i, j, si, sj, b0, b1, db in gc["bonds"][:a.top]:
            print(f"    {si}{i + 1}–{sj}{j + 1}: {b0:.3f} → {b1:.3f} Å ({db:+.3f})")
        if a.out:
            p = f"{a.out}_{os.path.splitext(os.path.basename(f))[0]}.png"
            OP.geometry_figure(sym, X0, gc, p, lab)
            print(f"    已写出 {p}")


def cmd_orbitals(a):
    for k, v in frontier_orbitals(a.file).items():
        print(f"{k:<16}{v:10.4f} eV")


def cmd_fcht_gen(a):
    import json as _json
    man = _json.loads((Path(a.dir) / "reorg_manifest.json").read_text())
    carriers = [c for c, ion in (("hole", "cation"), ("electron", "anion")) if f"{man['name']}_{ion}" in man["files"]]
    jobs = generate_fcht_inputs(a.dir, man["name"], carriers, a.nproc, a.mem, a.clear_low_freq)
    print("已生成: " + ", ".join(j["stem"] + ".gjf" for j in jobs) + "  以及 run_fcht.sh / run_fcht.bat")


def cmd_fcht_read(a):
    r = read_fcht_log(a.log, a.freq_block)
    for w in r["warnings"]:
        print(f"  [警告] {w}")
    print(f"{'No.':>4}{'频率/cm-1':>12}{'黄昆因子S':>13}{'λi/kJ·mol-1':>14}{'λi/meV':>10}")
    for m in r["modes"]:
        print(f"{m['mode']:4d}{m['freq_cm-1']:12.2f}{m['S']:13.5f}{m['lambda_kJ/mol']:14.4f}{m['lambda_meV']:10.3f}")
    print(f"内重组能 Σλi = {r['lambda_kJ/mol']:.4f} kJ/mol = {r['lambda_meV'] / 1000:.5f} eV")
    if a.out:
        stem = Path(a.log).stem
        files = export_fcht(r, a.out, stem)
        f = [m["freq_cm-1"] for m in r["modes"]]
        figure_hr_duschinsky(f, [m["S"] for m in r["modes"]], r["duschinsky"], Path(a.out) / f"{stem}_HR_Duschinsky.png")
        figure_reorg_decomposition(f, [m["lambda_meV"] for m in r["modes"]], Path(a.out) / f"{stem}_decomposition.png",
                                   fwhm=20)
        print(f"已导出 {len(files)} 个数据文件和 2 张 300 dpi 图到 {a.out}")


def cmd_mobility2d(a):
    import csv as _csv
    from .mobility import angular_mobility_2d
    rows = list(_csv.DictReader(open(a.table, encoding="utf-8-sig")))
    norm = lambda d: {k.strip().lower(): v for k, v in d.items() if k}  # noqa: E731
    paths = []
    for r in map(norm, rows):
        get = lambda *ks: next((r[k] for k in ks if k in r and r[k] not in ("", None)), None)  # noqa: E731
        paths.append({"name": get("name", "pathway") or f"P{len(paths) + 1}", "r": float(get("r", "d")),
                      "theta": float(get("theta", "θ", "Θ") or 0), "gamma": float(get("gamma", "γ") or 0),
                      "Ve": float(get("ve")) / a.scale if get("ve") else None,
                      "Vh": float(get("vh")) / a.scale if get("vh") else None, "count": pathway_count(get("count") or 1)})
    systems = []
    for key, lam, lab in (("Ve", a.lam_e, "电子"), ("Vh", a.lam_h, "空穴")):
        if lam is None or not any(p[key] is not None for p in paths):
            continue
        r = angular_mobility_2d(lam, [p for p in paths if p[key] is not None], a.temp, key, model=a.model)
        print(f"\n{lab} (λ={lam} eV, T={a.temp} K)")
        print(f"{'路径':<8}{'r/Å':>9}{'θ/°':>10}{'W/s-1':>13}{'P':>9}")
        for q in r["pathways"]:
            print(f"{q['name']:<8}{q['r_A']:9.3f}{q['theta_deg']:10.3f}{q['W_s-1']:13.4e}{q['P']:9.4f}")
        print(f"μmax = {r['mu_max']:.4g} cm²/Vs (φ={r['phi_max_deg']:.1f}°), μmin = {r['mu_min']:.4g}, "
              f"各向异性 {r['anisotropy']:.3g}")
        systems.append((key, r))
    if a.plot and systems:
        from .plots import figure_angular
        d = {"label": a.label, "phi": systems[0][1]["phi"]}
        for key, r in systems:
            d["mu_e" if key == "Ve" else "mu_h"] = r["mu"]
            d["lam_e" if key == "Ve" else "lam_h"] = r["lambda_eV"]
        figure_angular([d], a.plot)
        print(f"图已保存 {a.plot}")


def cmd_mobility3d(a):
    """三维各向异性迁移率：CSV (name, x, y, z, Ve, Vh, count)。"""
    import csv as _csv
    from .mobility import crystal_direction, mobility_3d
    from .plots import E_COLOR, H_COLOR, figure_mobility_3d, mobility_3d_html
    rows = list(_csv.DictReader(open(a.table, encoding="utf-8-sig")))
    norm = lambda d: {k.strip().lower(): v for k, v in d.items() if k}  # noqa: E731
    paths = []
    for r in map(norm, rows):
        g = lambda k: r.get(k) if r.get(k) not in ("", None) else None  # noqa: E731
        paths.append({"name": g("name") or f"P{len(paths) + 1}", "vector": [float(r["x"]), float(r["y"]), float(r["z"])],
                      "Ve": float(g("ve")) / a.scale if g("ve") else None, "Vh": float(g("vh")) / a.scale if g("vh") else None,
                      "count": pathway_count(g("count") or 1)})
    lat = None
    if a.cif:
        from .crystal import read_cif
        lat = read_cif(a.cif)["lattice"]
    systems = []
    for key, lam, lab, col in (("Ve", a.lam_e, "电子", E_COLOR), ("Vh", a.lam_h, "空穴", H_COLOR)):
        if lam is None or not any(p[key] is not None for p in paths):
            continue
        r = mobility_3d(lam, [p for p in paths if p[key] is not None], a.temp, key, a.model)
        print(f"\n{lab} (λ = {lam} eV, T = {a.temp} K, {a.model})：主值 " + " / ".join(f"{v:.4g}" for v in r["principal"])
              + f" cm²/Vs，各向异性 {r['anisotropy']:.3g}")
        for k, (v, d) in enumerate(zip(r["principal"], r["axes"])):
            line = f"  μ{k + 1} = {v:9.4g}  ({d[0]:+.3f}, {d[1]:+.3f}, {d[2]:+.3f})"
            if lat is not None:
                f, ang = crystal_direction(d, lat)
                line += f"  ≈ [{f[0]:.2f} {f[1]:.2f} {f[2]:.2f}]"
            print(line)
        systems.append({"label": f"{lab} (λ = {lam * 1000:.0f} meV)", "res": r, "color": col})
    if a.plot and systems:
        figure_mobility_3d(systems, a.plot, lat, a.plane)
        h = str(Path(a.plot).with_suffix(".html"))
        mobility_3d_html(h, systems, lat, a.plane, title=a.label or "三维各向异性迁移率")
        print(f"图已保存 {a.plot} 与 {Path(h).name} (浏览器中可旋转)")


def cmd_excited_gen(a):
    from .photophys import generate_excited_inputs
    st = generate_excited_inputs(a.geom, a.outdir, a.name, a.method, a.basis, a.sp_basis, a.solvent, a.nstates,
                                 a.charge, a.mult, a.nproc, a.mem)
    print("已生成: " + ", ".join(f"{x}.gjf" for x in st) + "（按 S0→S1→T1 顺序运行）")


def cmd_excited_read(a):
    from .photophys import analyze_excited
    r = analyze_excited(a.dir, a.name)
    for w in r["warnings"]:
        print(f"  [警告] {w}")
    for t in r["table"]:
        cfg = "; ".join(f"{x}({p:.1f}%)" for x, p in t["configs"])
        print(f"{t['kind']:<16}{t['transition']:<8}{t['E_eV']:8.3f} eV{t['nm']:9.2f} nm  f={t['f']:.4f}  {cfg}")
    for k in ("stokes_shift_eV", "rmsd_S0_S1", "rmsd_S0_T1"):
        if k in r:
            print(f"{k} = {r[k]:.3f}")


def cmd_rmsd(a):
    from .photophys import rmsd
    from .gaussian_io import read_geometry
    r = rmsd(read_geometry(a.a), read_geometry(a.b), a.heavy)
    print(f"RMSD = {r['rmsd']:.4f} Å")


def cmd_orbcomp(a):
    from .orbcomp import format_composition, orbital_composition, parse_ranges
    from .gaussian_io import read_fchk
    frags = None
    if a.frag:
        n = read_fchk(a.fchk)["Number of atoms"]
        frags = {f.split(":")[0]: parse_ranges(f.split(":")[1], n) for f in a.frag}
    print(format_composition(orbital_composition(a.fchk, frags, a.orbitals.split(","), a.method)))


def cmd_run(a):
    import threading
    from .jobs import JobQueue, find_gaussian, path_problems
    info = find_gaussian(a.gaussian)
    if not info:
        raise SystemExit("没有找到高斯程序，请用 --gaussian 指定 g16.exe 路径")
    for pr in path_problems(a.dir):
        print(f"[警告] {pr}")
    gj = sorted(Path(a.dir).glob(a.pattern))
    done = threading.Event()
    q = JobQueue(info, gj, a.scratch or str(Path(a.dir) / "scratch"),
                 lambda g, st, m: print(f"{Path(g).name:<40}{st:<10}{(m.splitlines() or [''])[0][:80]}"),
                 lambda r: done.set())
    q.start()
    done.wait()


def _gui(a):
    from . import gui
    if a.lang:
        cfg = gui.load_config()
        cfg["lang"] = a.lang
        gui.save_config(cfg)
    gui.main()


def cmd_eht_ti(a):
    from .eht import eht_from_file
    r = eht_from_file(a.dimer, a.na, a.mono_a, a.mono_b,
                      orbitals=[o.strip() for o in a.orbitals.split(",")], pi=a.pi)
    for w in r["warnings"]:
        print(f"  [警告] {w}")
    print(f"软件内 EHT ({r['nbf']} 个基函数)")
    for lab, q in r["results"].items():
        if isinstance(q, dict):
            print(f"  {lab:<9} J_eff = {q['J_eff_meV']:10.3f} meV   S = {q['S_AB']:.5f}")
    print(f"  ESD: 空穴 {r['results']['ESD_hole_meV']:.3f} meV, 电子 {r['results']['ESD_electron_meV']:.3f} meV")


def cmd_compare_ti(a):
    from .ticompare import compare_dir, format_rows, statistics
    rows = compare_dir(a.dir)
    print(format_rows(rows))
    for ref in ("Gaussian", "ADF"):
        for car, q in statistics(rows, ref=ref).items():
            print(f"EHT vs {ref} ({car}, n={q['n']}): r={q['pearson_r']:.3f}, k={q['scale_k']:.3f}, "
                  f"标定后相对偏差 {q['mean_rel_err_after_scaling'] * 100:.1f}%")
    if a.csv:
        from .benchpanel import write_ticompare_csv
        write_ticompare_csv(rows, a.csv)
        print("已写出", a.csv)


def cmd_bench_summary(a):
    """Benchmark / diagnostics summary of a study folder: 2×2 figure and error table."""
    from .benchpanel import export, summary_text
    out = a.out or str(Path(a.folder) / "mobilis_benchmark")
    data, rows = export(a.folder, out, extra=a.files)
    print(summary_text(data))
    print("已写出", out + ".png", out + "_errors.csv")



def _eht_scale(a, coup):
    """--eht-scale of tlt / kmc: scale the EHT couplings (shared factors, see ehtscale.py)."""
    from . import ehtscale as ES
    try:
        k = ES.parse(getattr(a, "eht_scale", "1"))
    except ValueError as e:
        raise SystemExit(str(e))
    if not ES.is_unit(k):
        ES.apply(coup, k)
        print(f"  couplings: {ES.label(k)}")
    return k

def cmd_kmc(a):
    from . import quality
    qc = quality.begin(a)
    for key in ("lam", "temp", "cutoff", "steps", "walkers", "supercell"):
        if not quality.valid(getattr(a, key), True):
            qc.add("INPUT", key, getattr(a, key), True)
    if a.walkers < 2 or not quality.valid(a.sigma) or not quality.valid(a.lam_out):
        qc.add("INPUT", "walkers/sigma/lam_out", [a.walkers, a.sigma, a.lam_out], True)
    if qc.data["status"] == "error":
        quality.finish(a, qc)
    from .crystal import find_molecules, read_cif
    from .kmc import graph_from_crystal, run_kmc
    from .workflow import eht_couplings_for_crystal
    crys = read_cif(a.cif)
    mols = find_molecules(crys)
    res0, coup = eht_couplings_for_crystal(crys, mols, a.cutoff, pi=a.pi, all_refs=True)
    _eht_scale(a, coup)
    if res0.get("eht_warnings"):
        qc.add("WARN", "EHT", res0["eht_warnings"])
    for w in res0.get("eht_warnings", []):
        print(f"  [警告] {w}")
    lam = a.lam
    g = graph_from_crystal(crys, mols, coup, a.cutoff, carrier=a.carrier)
    qc.metric("edges", len(g["edges"]))
    if g["missing_groups"] or g["unmatched_dimers"] or not g["edges"]:
        qc.add("GRAPH", "edges", [g["missing_groups"], g["unmatched_dimers"]], True)
        quality.finish(a, qc)
    if a.rate in ("marcus", "marcus-lz"):
        j = max(abs(edge[3]) for edge in g["edges"])
        qc.regime(a.carrier, 2*j/(a.lam+a.lam_out), j/(a.temp*quality.KB_EV))
    fgr = None
    if a.rate == "fgr":
        from .tunneling import FGRRate, modes_from_files
        if not a.modes:
            raise SystemExit("--rate fgr 需要 --modes (reorg-decomp 写出的 neutral 与 ion 模式文件)")
        fgr = FGRRate(modes_from_files(a.modes), a.temp, lam_cl=a.lam_out, classical_below_cm=a.classical_below)
        sm = fgr.summary()
        print(f"量子核隧穿速率：λ = {1000 * sm['lambda_eV']:.0f} meV (量子 {1000 * sm['lambda_quantum_eV']:.0f}，"
              f"经典 {1000 * sm['lambda_classical_eV']:.0f})，{sm['n_quantum_modes']} 个量子模，"
              f"ΔG = 0 时 k/k_Marcus = {sm['ratio_to_marcus_dG0']:.3f}")
    r = run_kmc(g, lam, a.temp, method=a.rate, lam_out=a.lam_out, hw=a.hw, carrier=a.carrier, sigma=a.sigma,
                supercell=a.supercell, field=[float(x) for x in a.field.split()], walkers=a.walkers, steps=a.steps,
                fgr=fgr, omega_cm=_omega_eff(a), seed=a.seed)
    qc.metric("actual_hops", r["hops"])
    qc.metric("estimator", r["estimator"])
    quality.finish(a, qc, r)
    if a.json:
        Path(a.json).write_text(json.dumps(quality.clean(r), indent=2, allow_nan=False), encoding="utf-8")
    print(f"KMC ({a.carrier}, {a.rate}, EHT 转移积分, 位点 {r['n_sites']}, 跳跃 {r['hops']:,})")
    print("迁移率主值 / cm²V⁻¹s⁻¹: " + ", ".join(f"{w:.4g}" for w in r["mu_principal"]) +
          f"   平均 {r['mu_avg']:.4g} ± {r['mu_avg_err']:.2g}")
    if "mu_field_cm2_Vs" in r:
        print(f"场迁移率 {r['mu_field_cm2_Vs']:.4g} ± {r['mu_field_err']:.2g}")


def cmd_tunneling(a):
    """Quantum-nuclear-tunneling hopping (tunneling.FGRRate) against Marcus and MLJ; optional crystal mobility."""
    import csv as _csv
    from .compare import mlj_from_modes
    from .kmc import rate_jortner
    from .tunneling import FGRRate, modes_from_files, tensor
    modes = modes_from_files(a.modes)
    temps = [float(x) for x in str(a.temps).replace(";", ",").split(",") if x.strip()]
    rows_m = [{"freq_cm-1": f, "lambda_meV": f * 1.239841984e-4 * s * 1000} for f, s in modes]
    hw, f_low = mlj_from_modes([rows_m])
    lam_tot = sum(f * 1.239841984e-4 * s for f, s in modes) + a.lam_out
    print(f"{len(modes)} 个模式，λ_内 = {1000 * (lam_tot - a.lam_out):.1f} meV，λ_外 = {1000 * a.lam_out:.1f} meV；"
          f"MLJ 有效模 ħω = {1000 * hw:.0f} meV (低于 1000 cm⁻¹ 的模式占 λ 的 {100 * f_low:.0f}%，按经典处理)")
    graph = None
    if a.cif:
        from .crystal import find_molecules, read_cif
        from .kmc import graph_from_crystal, run_kmc
        from .compare import marcus_tensor
        from .workflow import eht_couplings_for_crystal
        crys = read_cif(a.cif)
        mols = find_molecules(crys)
        _, coup = eht_couplings_for_crystal(crys, mols, a.cutoff, pi=a.pi, all_refs=True)
        graph = graph_from_crystal(crys, mols, coup, a.cutoff, carrier=a.carrier)
    head = f"{'T/K':>6}{'k_FGR/k_Marcus':>16}{'k_MLJ/k_Marcus':>16}"
    if graph:
        head += f"{'μ_FGR':>10}{'μ_Marcus':>10}" + (f"{'μ_KMC':>10}" if a.kmc else "")
    print(head)
    out = []
    for T in temps:
        fgr = FGRRate(modes, T, lam_cl=a.lam_out, classical_below_cm=a.classical_below)
        km = float(fgr.marcus(1.0))
        r_mlj = rate_jortner(1.0, (1 - f_low) * (lam_tot - a.lam_out), f_low * (lam_tot - a.lam_out) + a.lam_out,
                             0.0, T, hw) / km
        row = {"T_K": T, "lambda_eV": fgr.lam, "k_fgr_over_marcus": fgr.summary()["ratio_to_marcus_dG0"],
               "k_mlj_over_marcus": float(r_mlj), "k_fgr_per_meV2_s": float(fgr.k_over_v2(0.0)) * 1e-6}
        line = f"{T:6.0f}{row['k_fgr_over_marcus']:16.3f}{row['k_mlj_over_marcus']:16.3f}"
        if graph:
            mf = np.linalg.eigvalsh(tensor(graph, fgr))[::-1]
            mm = np.linalg.eigvalsh(marcus_tensor(graph, fgr.lam, T))[::-1]
            row.update(mu_fgr=float(mf[0]), mu_fgr_2=float(mf[1]), mu_marcus=float(mm[0]), mu_marcus_2=float(mm[1]))
            line += f"{mf[0]:10.3g}{mm[0]:10.3g}"
            if a.kmc:
                r = run_kmc(graph, fgr.lam, T, method="fgr", fgr=fgr, carrier=a.carrier, sigma=a.sigma)
                row.update(mu_kmc=float(r["mu_principal"][0]), mu_kmc_err=float(r["mu_avg_err"]))
                line += f"{r['mu_principal'][0]:10.3g}"
        print(line)
        out.append(row)
    if graph:
        print("μ：最大主值 / cm² V⁻¹ s⁻¹ (EHT 转移积分，零场无规行走张量；Marcus 与 FGR 用相同的 λ)")
    if a.out:
        with open(a.out, "w", newline="", encoding="utf-8-sig") as fh:
            w = _csv.DictWriter(fh, fieldnames=list(out[0].keys()))
            w.writeheader()
            w.writerows(out)
        print(f"已写出 {a.out}")


def cmd_isotope(a):
    """Isotope effect on the FGR (quantum nuclear tunneling) hopping rate: masses changed, Hessians re-diagonalized."""
    import csv as _csv
    import json as _json
    import os as _os
    from . import isotope as ISO
    temps = [float(x) for x in str(a.temps).replace(";", ",").split(",") if x.strip()]
    dT = None if a.decompose_t <= 0 else a.decompose_t
    res = ISO.isotope_effect(a.neutral, a.ion, a.sub, temps, a.lam_out, a.classical_below, not a.no_match, dT)
    nat = res["natural"]
    print(f"同位素效应 (量子核隧穿 FGR 速率；换质量后重新对角化 Hessian，位移 Δx 与力常数不变)：{len(res['symbols'])} 个原子，"
          f"λ1 = {nat['lambda1_meV']:.1f} meV，λ2 = {nat['lambda2_meV']:.1f} meV，λ_外 = {1000 * a.lam_out:.1f} meV，"
          f"λ 加权平均频率 {nat['omega_lambda_cm']:.0f} cm⁻¹")
    graph = None
    if a.cif:
        from .crystal import find_molecules, read_cif
        from .kmc import graph_from_crystal
        from .workflow import eht_couplings_for_crystal
        crys = read_cif(a.cif)
        mols = find_molecules(crys)
        _, coup = eht_couplings_for_crystal(crys, mols, a.cutoff, pi=a.pi, all_refs=True)
        graph = graph_from_crystal(crys, mols, coup, a.cutoff, carrier=a.carrier)
    table = []
    for e in res["isotopologues"]:
        print(f"\n取代 {e['spec']}：{e['n_substituted']} 个原子；λ1 = {e['lambda1_meV']:.1f} meV，λ2 = {e['lambda2_meV']:.1f} meV "
              f"(与天然丰度相同：谐振近似下 λ 与质量无关)；λ 加权平均频率 {nat['omega_lambda_cm']:.0f} → "
              f"{e['omega_lambda_cm']:.0f} cm⁻¹")
        print(f"{'T/K':>7}{'k(取代)/k(天然)':>18}{'μ(天然)/μ(取代)':>18}{'同位素效应/%':>14}{'Marcus':>9}")
        for r in e["rows"]:
            print(f"{r['T_K']:7.0f}{r['k_ratio_iso_over_natural']:18.4f}{r['mu_ratio_natural_over_iso']:18.4f}"
                  f"{r['isotope_effect_percent']:14.2f}{r['marcus_ratio']:9.3f}")
            table.append({"spec": e["spec"], **r})
        c = e.get("contributions")
        if c:
            print(f"  逐模贡献 (T = {c['T_K']:.0f} K)：把天然分子的一个模式换成取代分子中与之重叠最大的模式，其余不变，"
                  f"Δln k 之和 {c['sum_dln_k']:.4f}，完整计算 {c['exact_dln_k']:.4f}")
            print(f"  {'势能面':<8}{'ω/cm⁻¹':>9}{'ω′/cm⁻¹':>10}{'λ/meV':>8}{'λ′/meV':>8}{'重叠':>6}{'Δln k':>9}")
            for r in c["rows"][:a.top]:
                surf = "中性" if r["surface"] == "neutral" else "离子"
                flag = "  (强混合)" if r["overlap"] < 0.8 else ""
                print(f"  {surf:<8}{r['freq_cm-1']:9.0f}{r['freq_iso_cm-1']:10.0f}{r['lambda_meV']:8.2f}"
                      f"{r['lambda_iso_meV']:8.2f}{r['overlap']:6.2f}{r['dln_k']:9.4f}{flag}")
            if c["exact_dln_k"] and abs(c["sum_dln_k"] / c["exact_dln_k"] - 1) > 0.3:
                print("  逐模贡献之和与完整计算相差 30% 以上：模式之间混合或非线性较强，逐模数值只作定性参考")
    if graph:
        from .tunneling import FGRRate, tensor
        ref_modes = ISO.mode_list({"neutral": nat["modes_neutral"], "ion": nat["modes_ion"]})
        print("\n晶体迁移率 (EHT 转移积分，零场无规行走张量最大主值 / cm² V⁻¹ s⁻¹；J 与质量无关)：")
        for T in temps:
            fgr = FGRRate(ref_modes, T, lam_cl=a.lam_out, classical_below_cm=a.classical_below)
            mu = float(np.linalg.eigvalsh(tensor(graph, fgr))[-1])
            parts = [f"天然 {mu:.3g}"]
            for e in res["isotopologues"]:
                r = next(x for x in e["rows"] if x["T_K"] == T)
                parts.append(f"{e['spec']} {mu * r['k_ratio_iso_over_natural']:.3g}")
                for row in table:
                    if row["spec"] == e["spec"] and row["T_K"] == T:
                        row["mu_natural"] = mu
                        row["mu_iso"] = mu * r["k_ratio_iso_over_natural"]
            print(f"  T = {T:.0f} K：" + "，".join(parts))
    print("\n说明：Marcus 速率只依赖 λ，没有同位素效应；FGR 用位移谐振子 (不含频率变化与 Duschinsky 转动)，"
          "忽略零点振动对晶格与转移积分的影响")
    if a.out:
        keys = list(dict.fromkeys(k for row in table for k in row))
        with open(a.out, "w", newline="", encoding="utf-8-sig") as fh:
            w = _csv.DictWriter(fh, fieldnames=keys)
            w.writeheader()
            w.writerows(table)
        print(f"已写出 {a.out}")
    if a.json:
        with open(a.json, "w", encoding="utf-8") as fh:
            _json.dump(res, fh, ensure_ascii=False, indent=1)
        print(f"已写出 {a.json}")
    if a.write_modes:
        _os.makedirs(a.write_modes, exist_ok=True)
        for e in res["isotopologues"]:
            stem = _os.path.join(a.write_modes, "iso_" + ISO.safe_name(e["spec"]))
            ISO.write_modes_csv(e["modes_neutral"], stem + "_neutral_modes.csv")
            ISO.write_modes_csv(e["modes_ion"], stem + "_ion_modes.csv")
        print(f"已写出取代分子的模式文件到 {a.write_modes} (可直接用于 tunneling --modes 与 kmc --rate fgr)")


def _tvcf_pair(initial, final, modes, floor_cm):
    from .tvcf import Pair
    if modes:
        from .gaussian_fcht import read_hr_table
        m = read_hr_table(modes)["modes"]
        ok = [r for r in m if r["freq_cm-1"] > 0 and r["S"] >= 0]
        return Pair.displaced([max(r["freq_cm-1"], floor_cm) for r in ok], [r["S"] for r in ok])
    if not (initial and final):
        raise SystemExit("需要 --initial 与 --final 两个 fchk 文件，或 --modes 黄昆因子表")
    return Pair.from_fchk(initial, final, floor_cm=floor_cm)


def _tvcf_couplings(a, pair):
    """Couplings of the tvcf command from its options (None where not given)."""
    from .tvcf import ht_from_au, mu_from_fosc, read_mode_table
    mu = None
    if a.mu:
        mu = np.array([float(x) for x in a.mu.replace(";", ",").split(",") if x.strip()])
        if a.mu_debye:
            from .tvcf import DEBYE_AU
            mu = mu * DEBYE_AU
    elif a.fosc is not None:
        mu = mu_from_fosc(a.fosc, a.e_vert or a.de_used)
    ht_mu = ht_from_au(pair, read_mode_table(a.ht_dipole, 3)) if a.ht_dipole else None
    nac = None
    if a.nac:
        from .socnac import read_nac
        nac = pair.project_cartesian(read_nac(a.nac, len(getattr(pair, "masses", [])) or None))
    elif a.nac_modes:
        nac = ht_from_au(pair, read_mode_table(a.nac_modes, 1)[:, 0])
    ht_soc = ht_from_au(pair, read_mode_table(a.ht_soc, 1)[:, 0]) if a.ht_soc else None
    for name, v in (("--ht-dipole", ht_mu), ("--nac-modes", nac), ("--ht-soc", ht_soc)):
        if v is not None and len(v) != pair.n:
            raise SystemExit(f"{name}: {len(v)} 个模式，体系有 {pair.n} 个")
    return mu, ht_mu, nac, a.soc, ht_soc


def _tvcf_header(pair, dE):
    print(f"{pair.n} 个振动模式；ΔE (绝热) = {dE:.4f} eV；λ (末态面) = {1000 * pair.lambda_f():.1f} meV，"
          f"λ (初态面) = {1000 * pair.lambda_i():.1f} meV；Duschinsky 矩阵非对角元最大 "
          f"{np.abs(pair.J - np.diag(np.diag(pair.J))).max():.3f}")
    for w in pair.warnings:
        print("注意：" + w)


def cmd_tvcf(a):
    """Excited-state decay rates from thermal vibration correlation functions (tvcf.py)."""
    import csv as _csv
    from .tvcf import decay_rates
    pair = _tvcf_pair(a.initial, a.final, a.modes, a.floor_cm)
    dE = a.de if a.de is not None else getattr(pair, "dE_fchk", None)
    if dE is None:
        raise SystemExit("请用 --de 给出绝热能隙 (eV，初态减末态)")
    a.de_used = dE
    mu, ht_mu, nac, soc, ht_soc = _tvcf_couplings(a, pair)
    if mu is None and nac is None and soc is None:
        raise SystemExit("至少给出一种耦合：--mu / --fosc (辐射)、--nac / --nac-modes (内转换) 或 --soc (系间窜越)")
    _tvcf_header(pair, dE)
    temps = [float(x) for x in str(a.temps).replace(";", ",").split(",") if x.strip()]
    rows = []
    for T in temps:
        r = decay_rates(pair, T, dE, mu, ht_mu, nac, soc, ht_soc, 1 / 3 if a.triplet_initial else 1.0, a.n_refr,
                        a.damping_fs)
        parts = [f"T = {T:.0f} K"]
        if mu is not None:
            parts.append(f"k_r = {r['k_r']:.3e} s⁻¹" + (f" (FC {r['k_r_FC']:.3e})" if ht_mu is not None else "") +
                         f"，发射峰 {r['peak_nm']:.0f} nm")
        if nac is not None:
            parts.append(f"k_IC = {r['k_IC']:.3e} s⁻¹")
        if soc is not None:
            parts.append(f"k_ISC = {r['k_ISC']:.3e} s⁻¹" + (f" (FC {r['k_ISC_FC']:.3e})" if ht_soc is not None else ""))
        print("；".join(parts))
        rows.append(r)
    if a.out:
        keys = [k for k in ("T", "dE_eV", "k_r", "k_r_FC", "peak_nm", "k_IC", "k_ISC", "k_ISC_FC", "k_FC_per_eV2")
                if k in rows[0]]
        with open(a.out + "_rates.csv", "w", newline="", encoding="utf-8-sig") as fh:
            w = _csv.writer(fh)
            w.writerow(keys)
            for r in rows:
                w.writerow([r[k] for k in keys])
        files = [a.out + "_rates.csv"]
        if mu is not None:
            with open(a.out + "_spectrum.csv", "w", newline="", encoding="utf-8-sig") as fh:
                w = _csv.writer(fh)
                w.writerow(["E_eV", "wavelength_nm"] + [f"I_{r['T']:.0f}K" for r in rows])
                for k, e in enumerate(rows[0]["E_eV"]):
                    w.writerow([f"{e:.5f}", f"{1239.841984 / e:.2f}"] + [f"{r['spectrum'][k]:.6e}" for r in rows])
            files.append(a.out + "_spectrum.csv")
        print("已写出 " + "、".join(files))


def cmd_tadf(a):
    """S1/T1(/T2/T3…) kinetics of a (TADF) emitter: k_r, k_IC, k_ISC, k_RISC, k_nr(T1), k_p by TVCF, then lifetimes
    and PLQY; with higher triplets the multistate kinetics and the rates an experiment would extract from them."""
    from . import quality
    qc = quality.begin(a)
    import json as _json
    from .tvcf import DEBYE_AU, Emitter
    f = DEBYE_AU if a.mu_debye else 1.0
    table = {}
    if a.soc_file:
        from .socnac import read_soc, soc_summary, soc_value
        table = read_soc(a.soc_file)
        print(f"SOC ({os.path.basename(a.soc_file)}): {soc_summary(table)} cm⁻¹")

    def pick(val, s, t):
        if val is not None:
            return val
        return soc_value(table, s, t) if table else None
    energy_source = None
    if a.energies:
        en = json.load(open(a.energies, encoding="utf-8"))
        energy_source = en.get("source") or ("high-level" if "corr_S1" in en else None)
        if energy_source and energy_source.startswith("mixed"):
            energy_source = None
        a.e_s1 = a.e_s1 if a.e_s1 is not None else en["E_S1"]
        a.e_t1 = a.e_t1 if a.e_t1 is not None else en["E_T1"]
        if a.e_t2 is None and "E_T2" in en and (a.soc_t2 is not None or a.soc_file):
            a.e_t2 = en["E_T2"]
        if a.e_t3 is None and "E_T3" in en and (a.soc_t3 is not None or a.soc_file):
            a.e_t3 = en["E_T3"]
        print(f"能量 ({os.path.basename(a.energies)})：S1 {a.e_s1:.3f}，T1 {a.e_t1:.3f}"
              + (f"，T2 {a.e_t2:.3f}" if a.e_t2 is not None else "") + (f"，T3 {a.e_t3:.3f}" if a.e_t3 is not None else "")
              + " eV")
    soc = pick(a.soc, "S1", "T1")
    if soc is None:
        raise SystemExit("需要 S1–T1 的 SOC：--soc 或 --soc-file")
    soc_t1s0 = pick(a.soc_t1s0, "S0", "T1") or 0.0
    trip = []
    for n, fchk, e, v in (("T2", a.t2, a.e_t2, a.soc_t2), ("T3", a.t3, a.e_t3, a.soc_t3)):
        if fchk or e is not None:
            if e is None and not fchk:
                continue
            sv = pick(v, "S1", n)
            if sv is None:
                raise SystemExit(f"需要 S1–{n} 的 SOC：--soc-{n.lower()} 或 --soc-file 中的 S1 {n}")
            trip.append({"name": n, "fchk": fchk or None, "e": e, "soc": sv})
    if any(t["fchk"] and t["e"] is None for t in trip):
        from .tvcf import Pair
        for t in trip:
            if t["e"] is None:
                t["e"] = Pair.from_fchk(t["fchk"], a.s0).dE_fchk
    em = Emitter(a.s0, a.s1, a.t1, soc, a.fosc, a.e_vert, (a.mu_s1 or 0.0) * f, (a.mu_t1 or 0.0) * f, soc_t1s0,
                 a.nac or None, a.e_s1, a.e_t1, a.n_refr, a.floor_cm, a.damping_fs, triplets=trip, k_tt=a.k_tt,
                 ht_mu=a.ht_dipole or None, ht_soc=a.ht_soc or None, ht_sv=a.ht_sv or None,
                 sv_samples=a.sv_samples, atoms=range(a.qm_atoms) if a.qm_atoms else None,
                 freeze_below=a.freeze_below, curvilinear=a.curvilinear, env=_env_cage(a),
                 duschinsky=a.duschinsky, balance=getattr(a, "balance", "auto"))
    sm = em.summary()
    print(f"S1 = {sm['E_S1_eV']:.3f} eV, T1 = {sm['E_T1_eV']:.3f} eV, ΔE_ST = {1000 * sm['dE_ST_eV']:.0f} meV; "
          f"λ(S1→S0) = {1000 * sm['lambda_S1S0_eV']:.0f} meV, λ(S1→T1) = {1000 * sm['lambda_S1T1_eV']:.0f} meV, "
          f"λ(T1→S0) = {1000 * sm['lambda_T1S0_eV']:.0f} meV")
    for t in em.triplets:
        print(f"{t['name']} = {t['e']:.3f} eV (S1 − {t['name']} = {1000 * (em.e_s1 - t['e']):.0f} meV), "
              f"SOC(S1,{t['name']}) = {t['soc']:.3g} cm⁻¹, " + ("自身的 fchk" if t["pair"] else "使用 T1 的势能面"))
    if em.triplets:
        print(f"三重态之间的内转换 T(n+1) → T(n)：{a.k_tt:.1e} s⁻¹ (反向按细致平衡)")
    if em.e_s1 < em.e_t1:
        print(f"倒置能隙 ΔE_ST = {1000 * (em.e_s1 - em.e_t1):.0f} meV (S1 < T1)："
              + ("RISC 放热，取自关联函数；ISC 吸热，按细致平衡" if em.balance != "off" else "ISC、RISC 均直接由关联函数计算 (--balance off)"))
    if em.ht_sv is not None:
        print("经 T2 的二阶自旋–振动耦合：" + {"fixed": "相对符号已由波函数重叠确定，结果为确定值",
                                             "global": "各模相对符号已确定，与直接耦合的整体相对符号未知 (只有 SOC 模长)：给出两种符号",
                                             "random": f"相对符号未知，取 {a.sv_samples} 组随机符号的平均与范围"}[em.sv_mode])
    for w in em.warnings:
        print("注意：" + w)
    res = []
    temps = [float(x) for x in str(a.temps).replace(";", ",").split(",") if x.strip()]
    exp_t = None
    if getattr(a, "exp_temp", ""):
        from . import tempcmp as TC
        exp_t = TC.read_exp_temp(a.exp_temp)
        temps = sorted(set(temps) | set(float(t) for t in exp_t["T"]))
        print(f"变温实验 ({os.path.basename(a.exp_temp)})：{len(exp_t['T'])} 个温度，"
              f"{', '.join(TC.LABEL[k] for k in exp_t if k != 'T')}")
    for T in temps:
        r = em.rates(T)
        r["T_K"] = T
        print(f"T = {T:.0f} K: k_r = {r['k_r_S1']:.2e}, k_IC = {r['k_IC_S1']:.2e}, k_ISC = {r['k_ISC']:.2e}, "
              f"k_RISC = {r['k_RISC']:.2e}, k_p = {r['k_p_T1']:.2e}, k_nr(T1) = {r['k_nr_T1']:.2e} s⁻¹")
        if "k_ISC_range" in r:
            print(f"        HT + 自旋–振动 (二阶，经 T2)：k_ISC = {r['k_ISC']:.2e} ({r['k_ISC_range'][0]:.2e}–"
                  f"{r['k_ISC_range'][1]:.2e})，k_RISC = {r['k_RISC']:.2e} ({r['k_RISC_range'][0]:.2e}–"
                  f"{r['k_RISC_range'][1]:.2e}) s⁻¹；FC：k_ISC {r['k_ISC_FC']:.2e}，k_RISC {r['k_RISC_FC']:.2e}；"
                  f"范围来自 {r['sv_samples']} 组随机相对符号")
        elif "k_ISC_FC" in r:
            print(f"        Herzberg–Teller：k_ISC = {r['k_ISC']:.2e} (FC {r['k_ISC_FC']:.2e})，"
                  f"k_RISC = {r['k_RISC']:.2e} (FC {r['k_RISC_FC']:.2e}) s⁻¹")
        if "k_r_S1_FC" in r and r["k_r_S1_FC"]:
            print(f"        Herzberg–Teller：k_r = {r['k_r_S1']:.2e} (FC {r['k_r_S1_FC']:.2e}) s⁻¹")
        if "multistate" in r:
            ms = r["multistate"]
            for t in em.triplets:
                n = t["name"]
                print(f"        S1 → {n}: k_ISC = {r[f'k_ISC_S1{n}']:.2e}, {n} → S1: k_RISC = {r[f'k_RISC_{n}S1']:.2e} s⁻¹")
            share = "，".join(f"{k} {100 * v:.0f}%" for k, v in sorted(ms["RISC_share"].items()))
            print(f"        多态动力学：τ_瞬时 = {ms['tau_prompt_s'] * 1e9:.3g} ns，τ_延迟 = {ms['tau_delayed_s'] * 1e6:.3g} μs，"
                  f"PLQY = {ms['PLQY_total']:.3f} (瞬时 {ms['PLQY_prompt']:.3f}，延迟 {ms['PLQY_delayed']:.3f})")
            print(f"        RISC 通量：{share}；三重态预平衡 k_RISC = {ms['k_RISC_eq']:.2e} s⁻¹")
            if "k_RISC_app" in ms:
                print(f"        按实验方法 (τ、Φ 两态模型) 提取：k_r = {ms['k_r_app']:.2e}，k_ISC = {ms['k_ISC_app']:.2e}，"
                      f"k_RISC = {ms['k_RISC_app']:.2e} s⁻¹")
        else:
            print(f"        τ_瞬时 = {r['tau_prompt_s'] * 1e9:.3g} ns，τ_延迟 = {r['tau_delayed_s'] * 1e6:.3g} μs，"
                  f"PLQY = {r['PLQY_total']:.3f} (瞬时 {r['PLQY_prompt']:.3f}，延迟 {r['PLQY_delayed']:.3f})")
        if r["peak_nm"]:
            print(f"        S1 发射峰 {r['peak_nm']:.0f} nm")
        bl = r.get("balance") or {}
        if bl.get("uphill"):
            print(f"        细致平衡：{bl['uphill']} (吸热方向) = {bl['uphill_from_detailed_balance']:.3e} s⁻¹ "
                  f"(关联函数直接积分 {bl['uphill_from_correlation_function']:.3e})；平衡 P(T1)/P(S1) = {bl['K_eq_T1_S1']:.3g}")
        for w in r.get("warnings", []):
            print("        注意：" + w)
        if "levels_order" in r and r["levels_order"][0] != "T1":
            print("        能级顺序 (由低到高)：" + " < ".join(r["levels_order"]))
        if abs(em.e_s1 - em.e_t1) < 0.1 or em.e_s1 < em.e_t1:
            from . import invest as IV
            dg = IV.diagnose(em, r, T, energy_source)
            r["invest"] = dg
            lab = {"inverted": "倒置能隙", "near-degenerate": "近简并", "normal": "常规"}[dg["regime"]]
            print(f"        倒置能隙诊断 ({lab}，ΔE_ST/k_BT = {dg['dE_ST_over_kT']:.1f})：光激发延迟发光份额 "
                  f"{100 * dg['delayed_share_optical']:.1f}%；电激发 (25% S + 75% T) 内量子产率 {dg['Phi_EL_internal']:.3f}，"
                  f"三重态收集效率 {dg['eta_triplet_harvest']:.3f}，三重态寿命 {dg['tau_triplet_s'] * 1e6:.3g} μs")
            ea_r, ea_i = dg["Ea_RISC_marcus_eV"], dg["Ea_ISC_marcus_eV"]
            if ea_r is not None:
                print(f"        Marcus 活化能估计 (λ(S1↔T1) = {1000 * dg['lambda_S1T1_eV']:.0f} meV)：RISC "
                      f"{1000 * ea_r:.0f} meV，ISC {1000 * ea_i:.0f} meV" + ("；RISC 处于 Marcus 反转区" if dg["marcus_inverted_RISC"]
                                                                       else ""))
            if dg["pre_equilibrium"]:
                print(f"        S1/T1 预平衡：衰减时间 ≈ {dg['tau_equilibrium_s'] * 1e9:.3g} ns")
            for k in dg["notes"]:
                print("        · " + IV.NOTES_ZH[k])
        if a.unc_gap or a.unc_soc or (a.unc_ktt and em.triplets):
            ktt = tuple(float(x) for x in a.unc_ktt.split(",")) if a.unc_ktt else None
            u = em.uncertainty(T, a.unc_samples, a.unc_gap, a.unc_soc, ktt, a.unc_tn, nominal=r)
            print(f"        不确定度 ({a.unc_samples} 次抽样；ΔE_ST ± {1000 * a.unc_gap:.0f} meV，SOC × e^(±{a.unc_soc:g})"
                  + (f"，Tn − T1 ± {1000 * a.unc_tn:.0f} meV，k_TT {ktt[0]:.0e}–{ktt[1]:.0e}" if em.triplets and ktt else "")
                  + ")：中位数 [68% 区间] (95% 区间)")
            for key, lab, f in (("k_ISC", "k_ISC", 1), ("k_RISC", "k_RISC (T1→S1)", 1), ("k_RISC_app", "k_RISC (实验提取)", 1),
                                ("k_ISC_app", "k_ISC (实验提取)", 1), ("tau_prompt_s", "τ_瞬时 / ns", 1e9),
                                ("tau_delayed_s", "τ_延迟 / μs", 1e6), ("PLQY_total", "PLQY", 1)):
                if key in u:
                    v = [x * f for x in u[key]]
                    print(f"          {lab:<18s} {v[2]:.3g} [{v[1]:.3g}–{v[3]:.3g}] ({v[0]:.3g}–{v[4]:.3g})")
            r["uncertainty"] = u
        if a.disorder:
            from . import disorder as DS
            sh = DS.load(a.disorder, a.disorder_samples, a.disorder_res, a.t2_shift, a.disorder_center)
            dz = em.disorder(T, sh, nominal=r)
            ms = r.get("multistate") or {}
            print(f"        静态无序 ({dz['n_sites']} 个位点；σ(S1) {1000 * dz['sigma_S1_eV']:.0f}，σ(T1) "
                  f"{1000 * dz['sigma_T1_eV']:.0f}，σ(T2) {1000 * dz['sigma_T2_eV']:.0f} meV；ΔE_ST {1000 * dz['gap_mean_eV']:.0f} ± "
                  f"{1000 * dz['gap_sigma_eV']:.0f} meV)：系综瞬态，瞬时、延迟部分分别按实验方法分析")
            for key, lab, f in (("tau_prompt_s", "τ_瞬时 / ns", 1e9), ("tau_delayed_s", "τ_延迟 / μs", 1e6),
                                ("k_ISC_app", "k_ISC (实验提取)", 1), ("k_RISC_app", "k_RISC (实验提取)", 1),
                                ("PLQY_total", "PLQY", 1)):
                one = ms.get(key, r.get(key))
                if dz.get(key) is not None:
                    print(f"          {lab:<18s} 系综 {dz[key] * f:.3g}" + (f"   (单一位点 {one * f:.3g})" if one else ""))
            if dz.get("k_RISC_app_range"):
                lo_, hi_ = dz["k_RISC_app_range"]
                print(f"          延迟衰减非单指数 (拟合 rms log {dz['fit_rms_log_delayed']:.2f})：τ_延迟 按强度平均 "
                      f"{dz['tau_delayed_int_s'] * 1e6:.3g} μs、按初始衰减 {dz['tau_delayed_amp_s'] * 1e6:.3g} μs → "
                      f"k_RISC (实验提取) {lo_:.3g}–{hi_:.3g} s⁻¹ (取决于实验的拟合窗口)")
            pc = dz["k_RISC_site_percentiles"]
            print(f"          各位点 k_RISC：中位数 {pc[2]:.3g}，68% {pc[1]:.3g}–{pc[3]:.3g}，平均 {dz['mean_of_site_k_RISC']:.3g} s⁻¹")
            if dz.get("soc_cv") is not None:
                print(f"          SOC 逐位点变化 (变异系数 {dz['soc_cv']:.2f}，平均 ⟨V²⟩ 保持为单分子值)")
            kw = dz.get("kww")
            if kw:
                print(f"          延迟部分拉伸指数：β = {kw['beta']:.2f}，⟨τ⟩ = {kw['tau_mean_s'] * 1e6:.3g} μs "
                      "(可与实测 TRPL 的拉伸指数拟合直接比较；tadf-ens --exp-trpl 给出逐点对比)")
            tr_ = dz.pop("transient", None)
            if tr_ and a.out:
                tp_ = os.path.splitext(a.out)[0] + f"_disorder_{T:.0f}K_transient.csv"
                with open(tp_, "w", encoding="utf-8") as fh_:
                    fh_.write("t_ns,I\n" + "".join(f"{t_ * 1e9:.6g},{i_:.6g}\n" for t_, i_ in zip(tr_["t_s"], tr_["I"])))
                print(f"          已写出 {tp_}")
            r["disorder"] = dz
        res.append({k: v for k, v in r.items() if k not in ("E_eV", "spectrum")})
        if a.ablate:
            from . import ablation as AB
            exp = {kv.split("=")[0].strip(): float(kv.split("=")[1]) for kv in a.exp.split(",") if "=" in kv}
            rows = AB.run(em, T, exp or None)
            print(f"        消融分析 (T = {T:.0f} K)：逐项关闭后的速率；倍数 = k_RISC / 完整模型")
            print(f"        {'模型':<28s} {'ΔE_ST/meV':>9} {'k_r':>9} {'k_ISC':>9} {'k_RISC':>9} {'倍数':>7} {'τ_d/μs':>8} "
                  f"{'PLQY':>5}" + ("  rms log10(计算/实验)" if exp else ""))
            for x in rows:
                print(f"        {x['label']:<28s} {1000 * x['dE_ST_eV']:9.0f} {x['k_r_S1']:9.2e} {x['k_ISC']:9.2e} "
                      f"{x['k_RISC_obs']:9.2e} {x['ratio_k_RISC']:7.2f} {x['tau_delayed_s'] * 1e6:8.3g} "
                      f"{x['PLQY_total']:5.2f}" + (f"  {x['rms_log_err']:.2f}" if exp and x.get("rms_log_err") is not None
                                                  else ""))
            res[-1]["ablation"] = rows
    tcmp = None
    if exp_t is not None:
        tcmp = TC.compare(res, exp_t)
        print("计算与变温实验 (Arrhenius 拟合 ln k = ln A − E_a / k_B T)：")
        for k, r in tcmp.items():
            if k == "plqy":
                continue
            ea_e, ea_c = r.get("arrhenius_exp"), r.get("arrhenius_calc")
            print(f"  {TC.LABEL[k]:<7s} E_a：实验 {ea_e['Ea_meV']:.0f} meV (R² {ea_e['r2']:.2f})，" if ea_e else
                  f"  {TC.LABEL[k]:<7s} E_a：实验 —，", end="")
            print(f"计算 {ea_c['Ea_meV']:.0f} meV" if ea_c else "计算 —", end="")
            print(f"；rms log10(计算/实验) = {r['rms_log10']:.2f}" if "rms_log10" in r else "")
        figp = (os.path.splitext(a.out)[0] if a.out else "tadf") + "_arrhenius.png"
        if TC.figure(tcmp, figp, os.path.basename(a.s1)):
            print(f"已写出 {figp}")
    qc.metric("temperatures_K", temps)
    quality.finish(a, qc, res)
    if a.out:
        with open(a.out, "w", encoding="utf-8") as fh:
            _json.dump({**sm, "SOC_cm-1": soc, "SOC_T1S0_cm-1": soc_t1s0, "k_TT_s-1": a.k_tt if em.triplets else None,
                        "results": res, "temperature_comparison": tcmp}, fh, indent=1, default=float)
        print(f"已写出 {a.out}")


def cmd_spectrum(a):
    """Vibronic absorption / fluorescence / phosphorescence spectra: peak, FWHM, Stokes shift, comparison with
    measured spectra (CSV + PNG)."""
    from . import spectra as SP
    from .tvcf import DEBYE_AU, Pair, ht_from_au, mu_from_fosc, _mode_table
    exps = {}
    for name, path in (("absorption", a.exp_abs), ("fluorescence", a.exp_fl), ("phosphorescence", a.exp_phos)):
        if path:
            exps[name] = SP.read_spectrum(path)
    ht = None
    if a.ht_dipole:
        pr = Pair.from_fchk(a.s1, a.s0, floor_cm=a.floor_cm)
        ht = ht_from_au(pr, _mode_table(a.ht_dipole, pr.n, 3))
    mu = None
    if a.fosc is not None:
        ev = a.e_vert or a.e_s1 or Pair.from_fchk(a.s1, a.s0).dE_fchk
        mu = mu_from_fosc(a.fosc, ev)
    elif a.mu is not None:
        mu = a.mu * (DEBYE_AU if a.mu_debye else 1.0)
    if ht is not None and mu is None:
        raise SystemExit("--ht-dipole 需要 --fosc 或 --mu (HT 项相对于 FC 项的大小)")
    rows = []
    prefix = a.out or "spectrum"
    env = _env_cage(a)
    for T in [float(x) for x in str(a.temps).replace(";", ",").split(",") if x.strip()]:
        b = SP.emitter_spectra(a.s0, a.s1, a.t1 or None, T, a.e_s1, a.e_t1, mu, ht, a.damping_fs, a.broaden,
                               a.floor_cm, atoms=range(a.qm_atoms) if a.qm_atoms else None,
                               freeze_below=a.freeze_below, curvilinear=a.curvilinear, env=env,
                               duschinsky=a.duschinsky)
        print(f"T = {T:g} K (E00(S1) = {b['E00_S1_eV']:.3f} eV" + (f"，展宽 FWHM {a.broaden:g} meV" if a.broaden else "") + ")")
        bands = {k: v for k, v in b.items() if k in ("absorption", "fluorescence", "phosphorescence")}
        summ = {}
        for name, (E, I) in bands.items():
            sm = SP.summarize(E, I)
            summ[name] = sm
            line = (f"  {name:<16s} 峰 {sm['peak_nm']:.1f} nm ({sm['peak_eV']:.3f} eV)，FWHM {sm['fwhm_nm']:.1f} nm / "
                    f"{sm['fwhm_meV']:.0f} meV")
            if name in exps:
                c = SP.compare(E, I, *exps[name], shift=a.shift)
                line += (f"；实验 峰 {c['exp']['peak_nm']:.1f} nm，FWHM {c['exp']['fwhm_nm']:.1f} nm / "
                         f"{c['exp']['fwhm_meV']:.0f} meV → Δ峰 {c['d_peak_nm']:+.1f} nm ({c['d_peak_meV']:+.0f} meV)，"
                         f"ΔFWHM {c['d_fwhm_nm']:+.1f} nm，形状重叠 {c['overlap']:.3f}"
                         + (f" (计算谱平移 {c['shift_meV']:+.0f} meV)" if a.shift else ""))
                summ[name]["compare"] = c
            print(line)
            if name != "absorption":
                shp = SP.band_shape(E, I)
                summ[name]["shape"] = shp
                shs = [f"{'低能侧肩峰' if k == 'low' else '高能侧肩峰'} {v['height']:.2f} (距峰 {v['offset_meV']:.0f} meV)"
                       for k, v in shp["shoulders"].items() if v]
                print(f"      主峰宽度 {shp['main_peak_fwhm_meV']:.0f} meV"
                      + (" (肩峰一侧用另一侧的半宽镜像)" if shp["main_peak_mirrored_side"] else "")
                      + f"；0.55 / 0.45 高度处的宽度 {shp['fwhm_055_meV']:.0f} / {shp['fwhm_045_meV']:.0f} meV"
                      + ("；" + "，".join(shs) if shs else ""))
                for w in shp["warnings"]:
                    print(f"      [提示] {w}")
                lf = b.get("low_frequency", {}).get(name)
                if lf:
                    summ[name]["low_frequency"] = lf
                    print(f"      低频模 (< {lf['cut_cm-1']:.0f} cm⁻¹)：λ {lf['lambda_low_meV']:.0f} / {lf['lambda_meV']:.0f} meV；"
                          f"它们使每条振动峰 (含 0-0 峰) 展宽约 {lf['fwhm_gauss_low_meV']:.0f} meV (位移振子估计)")
                    if lf["soft_modes"]:
                        print("      S > 0.5 的软模：" + "，".join(f"{m['freq_cm-1']:.0f} cm⁻¹ S {m['S']:.2f}"
                                                         for m in lf["soft_modes"][:6])
                              + " (大振幅扭转，对简谐近似与环境敏感)")
        if "absorption" in summ and "fluorescence" in summ:
            st = summ["absorption"]["peak_eV"] - summ["fluorescence"]["peak_eV"]
            print(f"  Stokes 位移 {1000 * st:.0f} meV ({summ['fluorescence']['peak_nm'] - summ['absorption']['peak_nm']:.1f} nm)")
        tag = f"{prefix}_{T:g}K"
        with open(tag + ".csv", "w", encoding="utf-8") as fh:
            names = list(bands)
            fh.write("E_eV," + ",".join(names) + "\n")
            grid = np.linspace(min(E.min() for E, _ in bands.values()), max(E.max() for E, _ in bands.values()), 3000)
            cols = [np.interp(grid, E, I, left=0, right=0) for E, I in bands.values()]
            for k, e in enumerate(grid):
                fh.write(f"{e:.5f}," + ",".join(f"{c[k]:.6e}" for c in cols) + "\n")
        import matplotlib
        matplotlib.use("Agg")
        import matplotlib.pyplot as plt
        fig, ax = plt.subplots(figsize=(5, 3.4))
        if a.shift:
            for name in exps:
                if name in summ:
                    d = summ[name]["compare"]["shift_meV"] / 1000
                    E, I = bands[name]
                    bands[name] = (E + d, I)
        SP.plot(ax, bands, exps, unit=a.unit)
        ax.set_title(f"{os.path.basename(prefix)}  {T:g} K", fontsize=9)
        fig.tight_layout()
        fig.savefig(tag + ".png", dpi=300)
        plt.close(fig)
        print(f"  已写出 {tag}.csv、{tag}.png")
        rows.append({"T": T, **{k: {kk: vv for kk, vv in v.items()} for k, v in summ.items()}})
    with open(prefix + "_summary.json", "w", encoding="utf-8") as fh:
        json.dump(rows, fh, indent=1, default=float)


def cmd_ht_gen(a):
    """Displaced-geometry Gaussian inputs for Herzberg–Teller derivatives (dipole or SOC)."""
    from . import htderiv as H
    man = H.write_jobs(a.fchk, a.out, a.kind, a.modes, a.top, a.step or None, a.route or None, a.nproc, a.mem, a.charge,
                       a.mult, a.fmin, a.fmax or None, a.temp, program=getattr(a, "program", "gaussian"),
                       overlap=getattr(a, "overlap", False), nroots=getattr(a, "nroots", 10))
    n = len(man["jobs"])
    print(f"{a.fchk}: {man['n_modes']} 个简正模，选 {n} 个 ({a.modes}"
          + (f"，按核平面外位移 × 热振幅排序取前 {a.top}" if a.modes == "auto" and a.kind == "soc" else "") + ")")
    print("  模: " + ", ".join(f"{j['mode']} ({j['freq_cm']:.0f})" for j in man["jobs"]))
    if man.get("program") == "orca":
        print(f"已写出 {2 * n + 1} 个 ORCA 输入 (TDA + DOSOC)、run_ht.sh / run_ht.bat 与 manifest.json 到 {a.out}")
    else:
        print(f"已写出 {2 * n + 1} 个 Gaussian 输入、run_ht.bat 与 manifest.json 到 {a.out}")
    print(f"路由：{man['route']}")
    if a.kind == "soc" and man.get("program") != "orca":
        print("每个作业算完后用 PySOC 得到 SOC (run_ht.bat 中已写好)；也可以把 ORCA 或表格结果存为 作业名_soc.csv")
    if man.get("overlap"):
        print("已保留波函数 (fchk / Molden) 与更多组态系数：ht-read --overlap 会用态重叠确定 T1–T2 振动耦合的符号")
    print(f"全部算完后运行：python -m mobility_tool ht-read {a.out}")


def cmd_ht_read(a):
    """dμ/dQ or dSOC/dQ from the finished displaced-geometry jobs → table for tvcf / tadf / spectrum."""
    from . import htderiv as H
    res = H.read_jobs(a.dir, a.state, tuple(x.strip() for x in a.pair.split(",")), getattr(a, "overlap", False),
                      getattr(a, "overlap_method", "wf"))
    out = a.out or os.path.join(a.dir, f"ht_{res['kind']}.csv")
    H.write_table(res, out)
    man = json.load(open(os.path.join(a.dir, "manifest.json"), encoding="utf-8"))
    st = H.ht_strength(res, man["fchk"], a.temp)
    unit = "a.u." if res["kind"] == "dipole" else "cm⁻¹"
    v0 = np.linalg.norm(res["v0"]) if res["kind"] == "dipole" else res["v0"]
    print(f"参考结构：|{'μ' if res['kind'] == 'dipole' else 'SOC'}0| = {v0:.4g} {unit}；"
          f"{len(res['rows'])} 个模的热 HT 项 Σ g²⟨Q²⟩ = {st['HT_sq']:.3g} ({unit})²，与 |V0|² 之比 {st['ratio']:.3g} ({a.temp:g} K)")
    for k, f, c in st["modes"][:10]:
        print(f"  模 {k:4d}  {f:7.1f} cm⁻¹  g²⟨Q²⟩ = {c:.3g}  ({100 * c / max(st['HT_sq'], 1e-300):.0f}%)")
    if res["kind"] == "dipole":
        bad = [r for r in res["rows"] if r["nonlinearity"] > 0.3]
        if bad:
            print(f"注意：{len(bad)} 个模的 ±δ 差别非线性 (> 30%)，可减小 --step 重算：" + ", ".join(str(r['mode']) for r in bad[:10]))
    print(f"已写出 {out} (用于 tadf / tvcf / spectrum 的 --ht-{'dipole' if res['kind'] == 'dipole' else 'soc'})")
    if res.get("magnetic_values") is not None:
        mp = os.path.join(os.path.dirname(out) or ".", "ht_magnetic.csv")
        H.write_magnetic_table(res, mp)
        print(f"Wrote {mp}: Herzberg–Teller derivatives of the transition magnetic dipole (for chiral --ht-magnetic)")
    if res.get("lambda_T1T2") is not None:
        svp = os.path.join(os.path.dirname(out) or ".", "ht_sv.csv")
        H.write_sv_table(res, svp)
        lam = res["lambda_T1T2"]
        top = np.argsort(-lam)[:5]
        print(f"T1–T2 振动耦合 (线性振动耦合模型，T2−T1 = {1000 * res['T1T2_gap_eV']:.0f} meV)：λ 最大的模 (eV / √amu·a0) "
              + ", ".join(f"{k + 1} ({lam[k]:.3g})" for k in top if lam[k] > 0))
        if res.get("SOC_S1T2"):
            print(f"⟨S1|H_SO|T2⟩ = {res['SOC_S1T2']:.3g} cm⁻¹ → 自旋–振动耦合表 {svp} (tadf --ht-sv)")
        if res.get("phase_rows") is not None:
            rows = res["phase_rows"]
            print(f"态重叠相位 ({len(rows)} 个模)：λ 带符号 (eV / √amu·a0)，与能量法 (等曲率假设) 的模长对比：")
            for r_ in sorted(rows, key=lambda x: -abs(x["lambda_signed"]))[:8]:
                print(f"  模 {r_['mode']:4d} {r_['freq_cm']:7.1f} cm⁻¹  λ = {r_['lambda_signed']:+.4g}  (能量法 |λ| "
                      f"{r_['lambda_energy']:.4g})")
            if res.get("phase_missing"):
                print(f"注意：{len(res['phase_missing'])} 个作业缺少波函数文件，这些模的 λ 记为 0：" + res["phase_missing"][0])
            coh = res.get("coherence")
            if coh is not None:
                print(f"⟨S1|H_SO|T2⟩ 与 ⟨S1|H_SO|T1⟩ 的相干因子 {coh:+.3f}：平行部分与直接耦合干涉，垂直部分单独相加 → 二阶耦合为确定值")
            else:
                print("SOC 文件只有模长 (无复数分量)：各模之间的相对符号已确定，与直接耦合的整体符号未知，tadf 给出两种符号的结果")
        else:
            print("参考结构的 SOC 文件中没有 S1–T2，无法写出自旋–振动耦合 (只写出了 λ)")


def cmd_hl_gen(a):
    """ORCA input for STEOM-DLPNO-CCSD (or bt-PNO-STEOM-CCSD) singlet and triplet excitation energies."""
    from .hlenergy import write_orca_input
    p = write_orca_input(a.geom, a.out, a.method, a.nroots, a.nproc, a.maxcore, a.charge, a.mult, a.solvent or None)
    print(f"已写出 {p} ({a.method}，单重态与三重态各 {a.nroots} 个根)；在同一结构上做一次 Gaussian TD (50-50) 作为 DFT 垂直能量，")
    print("然后运行 hl-energies --dft-vert <Gaussian 输出> --hl-vert <ORCA 输出> --s0 S0.fchk --s1 S1.fchk --t1 T1.fchk")


def cmd_hl_energies(a):
    """Adiabatic S1/T1/T2/T3 energies with the vertical correction of a higher-level method."""
    from .hlenergy import composite
    from .tvcf import Pair
    e_s1 = a.e_s1 if a.e_s1 is not None else Pair.from_fchk(a.s1, a.s0).dE_fchk
    e_t1 = a.e_t1 if a.e_t1 is not None else Pair.from_fchk(a.t1, a.s0).dE_fchk
    r = composite(a.dft_vert, a.hl_vert, e_s1, e_t1, a.n_triplets)
    print(f"DFT 绝热：S1 {e_s1:.3f} eV，T1 {e_t1:.3f} eV，ΔE_ST {1000 * r['dEST_DFT_adiab']:.0f} meV")
    print(f"垂直 ΔE_ST：DFT {1000 * r['dEST_DFT_vert']:.0f} meV，高精度 {1000 * r['dEST_HL_vert']:.0f} meV；"
          f"校正 S1 {1000 * r['corr_S1']:+.0f} meV，T1 {1000 * r['corr_T1']:+.0f} meV")
    print(f"校正后绝热：S1 {r['E_S1']:.3f} eV，T1 {r['E_T1']:.3f} eV"
          + "".join(f"，T{n} {r[f'E_T{n}']:.3f} eV" for n in range(2, a.n_triplets + 1) if f"E_T{n}" in r)
          + f"；ΔE_ST {1000 * r['dEST']:.0f} meV")
    with open(a.out, "w", encoding="utf-8") as fh:
        json.dump(r, fh, indent=1)
    print(f"已写出 {a.out} (tadf --energies {a.out})")


def cmd_aggregate(a):
    """Vibronic exciton spectra of the crystal (Holstein, one-particle approximation): Davydov splitting, H/J
    character, 0–0/0–1 ratios, coherence number, FWHM of absorption and emission, with dilution (doped films) and
    static or dynamic disorder."""
    from . import aggregate as AG
    from . import exciton as EX
    from .ceds import CEDS
    from .crystal import find_molecules, read_cif
    from .spectra import summarize
    crys = read_cif(a.cif)
    ce = CEDS(crys, find_molecules(crys), cutoff=a.cutoff)
    Y = np.asarray(ce.Y, float)
    if a.charges and a.charges.lower() != "indo":
        sym, q = EX.read_gaussian_transition_charges(a.charges, n_atoms=len(ce.sym))
        src = os.path.basename(a.charges)
    else:
        r = EX.indo_cis(ce.sym, Y, n_states=4, n_occ=a.active, n_virt=a.active)
        k = next((i for i, st in enumerate(r["states"]) if st["f"] >= 0.05), 0)
        q = r["states"][k]["q"]
        src = f"INDO/S–CIS S{k + 1}"
    q = EX.neutralize(q)
    if a.mu:
        q = EX.rescale(q, Y, a.mu)
    f_scr = a.screening if a.screening is not None else (1.0 / a.n_refr ** 2 if a.n_refr else 1.0)
    # effective vibronic mode
    if a.s0 and a.s1:
        from .tvcf import Pair
        pr = Pair.from_fchk(a.s1, a.s0)
        em = AG.effective_mode(pr, a.cut_cm, a.temp)
        w0, S = em["omega_eV"], em["S"]
        e00 = a.e00 if a.e00 else pr.dE_fchk
        sig = a.sigma / 1000 if a.sigma else max(em["sigma_low_eV"], 0.005)
        print(f"有效振动模 (> {a.cut_cm:g} cm⁻¹)：ħω0 = {1000 * w0:.0f} meV ({w0 * 8065.54:.0f} cm⁻¹)，S = {S:.3f}；"
              f"低频模 λ = {1000 * em['lambda_low_eV']:.0f} meV，谱线高斯宽度 σ = {1000 * sig:.1f} meV")
    else:
        w0, S = a.omega / 1000, a.hr
        e00 = a.e00 or 3.0
        sig = (a.sigma or 20.0) / 1000
    nmol = len(ce.frames)
    rows = EX.lattice_couplings(ce, Y, q, f_scr, r_max=a.r_max)
    wd, _ = EX.davydov(rows, nmol)
    print(f"{a.cif}: 跃迁电荷 {src}，|μ| = {np.linalg.norm(q @ Y) * EX.DEBYE:.2f} D，屏蔽 {f_scr:.3f}；"
          f"k = 0 激子带 " + ", ".join(f"{x:.1f}" for x in wd) + " meV"
          + (f"，Davydov 劈裂 {wd[-1] - wd[0]:.1f} meV" if nmol > 1 else ""))
    md_stats = None
    sc = tuple(int(x) for x in a.supercell.replace(",", " ").split())
    if a.md_ps:
        from .rigidmd import DEFAULTS, RigidCrystalMD, run_temperature
        md = RigidCrystalMD(ce.crys, ce.frames, (ce.sym, ce.Y), sc)
        fr = run_temperature(md, a.temp, dict(DEFAULTS, equil_ps=a.md_equil, prod_ps=a.md_ps))
        md_stats = EX.md_coupling_stats(ce, md, fr, Y, q, f_scr)
        print(f"刚体 MD {a.md_ps:g} ps：接触二聚体激子耦合的 σ_V 最大 {max(v['std'] for v in md_stats.values()):.2f} meV")
    E = np.linspace(e00 - 0.25 - 4 * w0, e00 + 4 * w0 + 0.25, 3000)
    rng = np.random.default_rng(a.seed)
    J0, u, pos = AG.crystal_aggregate(ce, Y, q, sc, f_scr, a.r_max)
    agg0 = AG.Aggregate(J0, u, e00, w0, S, a.vmax)
    mono = agg0.monomer_reference(E, sig, a.temp)
    ms_a, ms_e = summarize(E, mono["absorption"]), summarize(E, mono["emission"])
    r_mono = mono["I00"] / mono["I0nu"][0]
    print(f"单体：吸收 FWHM {ms_a['fwhm_meV']:.0f} meV，发射峰 {ms_e['peak_nm']:.1f} nm，FWHM {ms_e['fwhm_nm']:.1f} nm / "
          f"{ms_e['fwhm_meV']:.0f} meV，I00/I01 = {r_mono:.3f}")
    concs = [float(x) for x in a.conc.replace(";", ",").split(",") if x.strip()]
    results = []
    lines = {"monomer": (mono["absorption"], mono["emission"])}
    for c in concs:
        A = np.zeros_like(E)
        I = np.zeros_like(E)
        i00 = i01 = 0.0
        nsite = nused = 0
        nrep = a.realizations if (c < 1 or a.sigma_static or md_stats) else 1
        for _ in range(nrep):
            J = J0 if md_stats is None else AG.crystal_aggregate(ce, Y, q, sc, f_scr, a.r_max, md_stats, rng)[0]
            occ = rng.random(len(J)) < c if c < 1 else None
            if occ is not None and not occ.any():
                continue
            eps = rng.normal(0, a.sigma_static / 1000, len(J)) if a.sigma_static else None
            sp = AG.Aggregate(J, u, e00, w0, S, a.vmax).spectra(E, sig, a.temp, occ, eps)
            A += sp["absorption"]
            I += sp["emission"]
            i00 += sp["I00"]
            i01 += sp["I0nu"][0]
            nsite += sp["n_sites"]
            nused += 1
        sa, se = summarize(E, A), summarize(E, I)
        ratio = i00 / i01 if i01 else float("nan")
        ncoh = i00 / nused / mono["I00"] if nused else float("nan")      # 0–0 emission of one exciton vs one molecule
        kind = "J 型 (0–0 增强)" if ratio > 1.05 * r_mono else ("H 型 (0–0 减弱)" if ratio < 0.95 * r_mono else "弱耦合")
        print(f"c = {c:g}：吸收峰 {sa['peak_nm']:.1f} nm，FWHM {sa['fwhm_meV']:.0f} meV；发射峰 {se['peak_nm']:.1f} nm，"
              f"FWHM {se['fwhm_nm']:.1f} nm / {se['fwhm_meV']:.0f} meV；I00/I01 = {ratio:.3f} (单体 {r_mono:.3f})，"
              f"0–0 发射为单体的 {ncoh:.2f} 倍 (相干数) → {kind}")
        results.append({"conc": c, "absorption": sa, "emission": se, "I00_I01": ratio, "N_coh": ncoh,
                        "character": kind})
        lines[f"c={c:g}"] = (A, I)
    if a.out:
        import matplotlib
        matplotlib.use("Agg")
        import matplotlib.pyplot as plt
        from .spectra import to_nm
        fig, axs = plt.subplots(1, 2, figsize=(8, 3.2))
        for name, (A, I) in lines.items():
            for ax, y in zip(axs, (A, I)):
                x, yy = to_nm(E, y)
                ax.plot(x, yy, lw=1.4 if name != "monomer" else 1.0, ls="--" if name == "monomer" else "-", label=name)
        axs[0].set_title("absorption", fontsize=9)
        axs[1].set_title("emission", fontsize=9)
        for ax in axs:
            ax.set_xlabel("wavelength / nm")
            ax.legend(fontsize=7, frameon=False)
        fig.tight_layout()
        fig.savefig(os.path.splitext(a.out)[0] + ".png", dpi=300)
        with open(a.out, "w", encoding="utf-8") as fh:
            json.dump({"cif": a.cif, "davydov_meV": [float(x) for x in wd], "omega_eV": w0, "S": S, "e00": e00,
                       "sigma_eV": sig, "monomer": {"absorption": ms_a, "emission": ms_e, "I00_I01": r_mono},
                       "results": results}, fh, indent=1, default=float)
        print(f"已写出 {a.out} 与 {os.path.splitext(a.out)[0]}.png")


def cmd_oniom_gen(a):
    """ONIOM cluster (molecule in its crystal environment) for S0 / S1 / T1 optimizations and frequencies."""
    from .ceds import CEDS
    from .crystal import find_molecules, read_cif
    from .oniom import build_cluster, read_charges, write_gjf
    crys = read_cif(a.cif)
    ce = CEDS(crys, [m for m in find_molecules(crys) if len(m["symbols"]) > 0.5 * max(len(x["symbols"]) for x in
                                                                                       find_molecules(crys))])
    cl = build_cluster(ce, a.radius)
    q = read_charges(a.charges, len(ce.sym)) if a.charges else None
    lv = a.level
    jobs = {"S0": f"#p opt freq oniom({lv}:uff){'=embedcharge' if q is not None else ''} nosymm",
            "S1": f"#p opt freq td(nstates=5,root=1) oniom({lv}:uff){'=embedcharge' if q is not None else ''} nosymm",
            "T1": f"#p opt freq td(triplets,nstates=5,root=1) oniom({lv}:uff){'=embedcharge' if q is not None else ''} "
                  "nosymm"}
    os.makedirs(a.out, exist_ok=True)
    stem = os.path.splitext(os.path.basename(a.cif))[0]
    for st, route in jobs.items():
        info = write_gjf(os.path.join(a.out, f"{stem}_oniom_{st}.gjf"), cl, route, q, a.nproc, a.mem,
                         f"{stem} {st} in the crystal (ONIOM, {a.radius:g} A shell)")
    print(f"{a.cif}: 中心分子 {info['n_qm']} 个原子 (QM)，环境 {info['n_mol'] - 1} 个分子 (UFF，冻结)，共 {info['n_atoms']} 个原子；"
          f"{'静电嵌入 (RESP 等电荷)' if q is not None else '机械嵌入 (无电荷；用 --charges 给出单体电荷可改为静电嵌入)'}")
    print(f"已写出 S0/S1/T1 三个 ONIOM 输入到 {a.out}；算完 formchk 后：tadf / spectrum ... --qm-atoms {info['n_qm']}")


def cmd_modes(a):
    """Mode-resolved diagnostics of one transition: λ per mode, large-amplitude low-frequency modes, Duschinsky
    purity, leave-one-out rates; Cartesian against curvilinear displacements."""
    from . import modediag as MD
    from .tvcf import Pair
    p = Pair.from_fchk(a.initial, a.final, floor_cm=a.floor_cm, curvilinear=a.curvilinear, duschinsky=a.duschinsky)
    for w in p.warnings:
        print(w)
    dE = a.de if a.de is not None else p.dE_fchk
    nac = None
    if a.nac:
        from .socnac import read_nac
        nac = p.project_cartesian(read_nac(a.nac, len(p.masses)))
    r = MD.diagnose(p, a.temp, dE, nac, a.top, a.low_cm, a.damping_fs)
    pc = Pair.from_fchk(a.initial, a.final, floor_cm=a.floor_cm, curvilinear=True)
    print(f"{p.n} 个模，ΔE = {dE:.3f} eV，λ = {r['lambda_total_meV']:.0f} meV (其中 < {a.low_cm:g} cm⁻¹："
          f"{r['lambda_low_meV']:.0f} meV)；内坐标位移给出 λ = {1000 * pc.lambda_f():.0f} meV")
    risky = [m for m in r["modes"] if m["large_amplitude"]]
    if risky:
        print("大振幅低频模 (ω < 150 cm⁻¹ 且 S > 0.5，谐振近似最弱)：" + ", ".join(
            f"{m['mode']} ({m['freq_cm']:.0f} cm⁻¹, S {m['S']:.2f})" for m in risky[:10]))
    lab = "k_IC" if nac is not None else "FC 速率"
    print(f"{lab} = {r['rate']:.3e}；逐一去掉一个模的位移" + ("与 NAC" if nac is not None else "") + " 后：")
    for m in r["leave_one_out"][:a.top]:
        print(f"  模 {m['mode']:4d} {m['freq_cm']:7.1f} cm⁻¹  S {m['S']:.3f}  → {m['rate_without']:.3e} "
              f"({m['ratio']:.2f} 倍)")
    if a.out:
        import csv as _csv
        with open(a.out, "w", newline="", encoding="utf-8") as fh:
            w = _csv.DictWriter(fh, fieldnames=list(r["modes"][0]))
            w.writeheader()
            w.writerows(r["modes"])
        print(f"已写出 {a.out}")


def cmd_cif_clean(a):
    import json
    from . import crysprep as CP
    rep = CP.clean(a.cif, a.out or None, a.probe)
    print(CP.report_text(rep))
    if a.json:
        with open(a.json, "w", encoding="utf-8") as fh:
            json.dump(rep, fh, ensure_ascii=False, indent=1, default=float)
        print(f"已写出 {a.json}")


def cmd_batch2_gen(a):
    from . import batch2 as B2
    only = [x.strip().zfill(2) for x in a.only.replace(",", " ").split()] if a.only else None
    rep = B2.generate(a.root, a.molecules, a.nstates, a.overwrite, only)
    for n, r in rep.items():
        print(f"{n}: 写出 {len(r['written'])} 个" + (f"，跳过已有 {len(r['skipped'])} 个" if r["skipped"] else ""))
        for x in r["notes"]:
            print("  " + x)
    print(f"已写出 run_pysoc.bat 与 README_batch2.md ({a.root})；用第一批的 run_g16_windows.bat 运行新作业")


def _singlet_fractions(text):
    vals = [float(x) for x in str(text or "").replace(";", ",").split(",") if x.strip()]
    for v in vals:
        if not 0.0 < v <= 1.0:
            raise SystemExit(f"--singlet-fraction 必须在 0 与 1 之间：{v:g}")
    return vals


def cmd_outcouple(a):
    import json
    import os
    from . import outcoupling as OC
    text = open(a.stack, encoding="utf-8").read() if os.path.isfile(a.stack) else a.stack
    files = {}
    for x in a.nk:
        k, _, f = x.partition("=")
        files[k] = OC.read_nk(f)
    theta = a.theta
    if theta is None and a.theta_json:
        theta = json.load(open(a.theta_json, encoding="utf-8"))["theta"]
    theta = 2 / 3 if theta is None else theta
    spec = OC.read_spectrum_nm(a.spectrum) if a.spectrum else None
    if spec is None and a.lam is None:
        raise SystemExit("outcouple 需要 --lam 或 --spectrum")
    zf = tuple(float(x) for x in a.z.replace(",", " ").split())
    rates = OC.rates_from_tadf(a.tadf) if a.tadf else None
    sfs = _singlet_fractions(a.singlet_fraction)
    sf0 = sfs[0] if sfs else 0.25

    def chi_of(sf):
        # without --tadf: --singlet-fraction marks a fluorescent emitter (only singlets emit, χ = singlet fraction)
        return 1.0 if (rates or not sfs) else sf

    def one(th, sf=None):
        sf = sf0 if sf is None else sf
        o = OC.device(text, spec, a.lam, th, zf, files, a.plqy if a.plqy is not None else 1.0)
        return o, OC.eqe(o, rates, a.plqy, chi=chi_of(sf), gamma=a.gamma, singlet_fraction=sf)
    o, e = one(theta)
    print("器件: " + " / ".join(o["stack"]))
    print(f"Θ = {theta:.3f}；波长 {min(o['lambda_nm']):.0f}–{max(o['lambda_nm']):.0f} nm；发光位置 {a.z}")
    print(f"Purcell 因子 F = {o['F']:.3f}")
    print(f"能量去向: 出射到空气 {100 * o['air']:.1f}%，衬底模 {100 * o['substrate']:.1f}%，"
          f"波导模与吸收 {100 * o['waveguide_absorption']:.1f}%，表面等离激元/倏逝 {100 * o['evanescent_spp']:.1f}%")
    print(f"η_out = {100 * o['eta_out']:.1f}%")
    if rates:
        print(f"TADF 动力学 (k_r × F)：η_激子 = {100 * e['eta_exc']:.1f}%，PLQY {100 * e['PLQY_free']:.1f}% → 腔中 "
              f"{100 * e['PLQY_cavity']:.1f}%；单重态比例 {sf0:g}")
    else:
        print(f"q_eff = {100 * e['q_eff']:.1f}% (PLQY {100 * e['PLQY_free']:.1f}%，χ = {e['chi']:g}"
              + ("，荧光发光体：只有单重态发光" if sfs else "") + ")")
    print(f"EQE (γ = {a.gamma:g}) = {100 * e['EQE']:.1f}%" +
          (f"；实验 EQE_max {a.exp_eqe:.1f}%" if a.exp_eqe is not None else ""))
    res = {"name": a.name, "exp_eqe": a.exp_eqe, "theta": theta, "optics": {k: v for k, v in o.items()}, "eqe": e}
    if sfs:
        res["emitter"] = "tadf" if rates else "fluorescent"
    if len(sfs) > 1:
        print(f"{'单重态比例':>10} {'η_激子/%' if rates else 'χ·q_eff/%':>10} {'EQE/%':>7}")
        res["scan_singlet_fraction"] = []
        for sf in sfs:
            _, ee = one(theta, sf)
            ex = ee["eta_exc"] if rates else ee["chi"] * ee["q_eff"]
            res["scan_singlet_fraction"].append({"singlet_fraction": sf, "eta_exc": ex, "EQE": ee["EQE"]})
            print(f"{sf:10.3f} {100 * ex:10.1f} {100 * ee['EQE']:7.1f}")
        print("单重态比例：自旋统计 0.25；小分子 OLED 的实验值一般在 0.25 附近或略低，明显高于 0.25 的报道主要来自共轭聚合物")
    if a.scan_theta:
        print(f"{'Θ':>6} {'η_out/%':>8} {'EQE/%':>7}")
        res["scan"] = []
        for th in (0.6, 0.67, 0.7, 0.75, 0.8, 0.85, 0.9, 0.95, 1.0):
            oo, ee = one(th)
            res["scan"].append({"theta": th, "eta_out": oo["eta_out"], "EQE": ee["EQE"], "F": oo["F"]})
            print(f"{th:6.2f} {100 * oo['eta_out']:8.1f} {100 * ee['EQE']:7.1f}")
    if a.plot:
        _outcouple_plot(text, spec, a.lam, theta, zf, files, o, a.plot)
        print(f"已写出 {a.plot}")
    if a.out:
        with open(a.out, "w", encoding="utf-8") as fh:
            json.dump(res, fh, indent=1, default=float)
        print(f"已写出 {a.out}")


def _outcouple_plot(text, spec, lam, theta, zf, files, o, path):
    import numpy as np
    from matplotlib.figure import Figure
    from . import outcoupling as OC
    stack, eml = OC.parse_stack(text)
    L = float(np.average(o["lambda_nm"])) if spec is not None else lam
    r = OC.dipole_power(stack, eml, L, zf[len(zf) // 2], theta, files)
    fig = Figure(figsize=(9, 3.6))
    ax = fig.subplots(1, 2)
    m = r["u"] < min(r["u"].max(), 1.6)
    ax[0].semilogy(r["u"][m], np.clip(r["K"][m], 1e-4, None), color="#3b6fb6")
    for x, lab in ((r["u_air"], "air"), (r["u_glass"], "glass"), (1.0, "EML")):
        ax[0].axvline(x, color="0.6", ls="--", lw=0.8)
        ax[0].text(x, ax[0].get_ylim()[1], lab, fontsize=7, ha="right", va="top", rotation=90)
    ax[0].set_xlabel("u = k∥ / k_EML")
    ax[0].set_ylabel("K(u)")
    ax[0].set_title(f"λ = {L:.0f} nm, Θ = {theta:.2f}", fontsize=9)
    keys = [("air", "air"), ("substrate", "substrate"), ("waveguide_absorption", "waveguide\n+ absorption"),
            ("evanescent_spp", "SPP /\nevanescent")]
    ax[1].bar(range(4), [100 * o[k] for k, _ in keys], color=["#2a9d8f", "#e9c46a", "#f4a261", "#d1495b"])
    ax[1].set_xticks(range(4), [l for _, l in keys], fontsize=8)
    ax[1].set_ylabel("% of emitted power")
    fig.tight_layout()
    fig.savefig(path, dpi=200)


def cmd_theta(a):
    import json
    from . import orientation as OR
    if a.S is not None and not (a.film or a.cif):
        th = OR.theta_from_S(a.S)
        print(f"S = {a.S:.3f} → Θ = {th:.3f}")
        res = {"theta": th, "S": a.S}
    else:
        if not a.log:
            raise SystemExit("theta 需要 --log (TD 计算的 log：跃迁偶极与几何)")
        sym, X, mu, f = OR.read_tdm_log(a.log, a.state)
        print(f"跃迁偶极 S{a.state} (au): {mu[0]:.4f} {mu[1]:.4f} {mu[2]:.4f}，|μ| = {np.linalg.norm(mu):.3f}，f = {f:.4f}")
        if a.film:
            zw = None if a.zmin is None and a.zmax is None else (a.zmin if a.zmin is not None else -1e9,
                                                                 a.zmax if a.zmax is not None else 1e9)
            from .filmorder import parse_atoms
            r = OR.film_theta(a.film, sym, X, mu, a.resname or None, frames=None, z_window=zw,
                              fit_atoms=parse_atoms(a.fit_atoms, len(sym)), max_rmsd=a.max_rmsd)
            print(f"薄膜: {r['n_molecules']} 个发光分子 × {r['n_frames']} 帧，Θ = {r['theta']:.3f} ± {r['theta_sem']:.3f}，"
                  f"S = {r['S']:.3f}")
            for z, t, n in r.get("profile", []):
                print(f"  z ≈ {z / 10:6.2f} nm: Θ = {t:.3f} ({n})")
            res = {k: v for k, v in r.items() if k not in ("cos2", "z")}
        elif a.cif:
            if a.hkl:
                hkl = tuple(int(x) for x in (a.hkl.replace(",", " ").split() if ("," in a.hkl or " " in a.hkl)
                                             else list(a.hkl)))
                r = OR.crystal_theta(a.cif, sym, X, mu, hkl)
                print(f"晶面 ({''.join(map(str, hkl))}) 平行于衬底：Θ = {r['theta']:.3f} (S = {r['S']:.3f}，"
                      f"{r['n_molecules']} 个分子)")
                res = {k: v for k, v in r.items() if k != "cos2"}
            else:
                rows = OR.scan_facets(a.cif, sym, X, mu)
                print("晶面 (hkl) 平行于衬底时的 Θ：")
                for v, t in rows:
                    print(f"  ({' '.join(map(str, v))})  Θ = {t:.3f}")
                res = {"theta": rows[0][1], "hkl": rows[0][0], "scan": [(list(v), t) for v, t in rows]}
        else:
            raise SystemExit("theta 需要 --film、--cif 或 --S")
    if a.out:
        with open(a.out, "w", encoding="utf-8") as fh:
            json.dump(res, fh, indent=1, default=float)
        print(f"已写出 {a.out}")


def cmd_film_setup(a):
    from . import film as FM
    if len(a.host_itp) != len(a.host_geom):
        raise SystemExit("--host-itp 与 --host-geom 的个数必须相同")
    ratio = [float(x) for x in a.host_ratio.replace(",", " ").split()] if a.host_ratio else None
    box = tuple(float(x) for x in a.box.replace(",", " ").split())
    if len(box) == 1:
        box = (box[0], box[0])                      # one value: square box
    if len(box) != 2:
        raise SystemExit("--box needs one value (square) or two (x,y) / nm")
    if (a.tg_exp is None) != (a.tg_model is None):
        raise SystemExit("--tg-exp needs --tg-model (both glass temperatures)")
    if a.tg_exp is not None:
        from .cgfilm import matched_T
        t0, f0 = a.T_sub, a.T_final
        a.T_sub = round(matched_T(a.T_sub, a.tg_exp, a.tg_model), 1)
        a.T_final = round(matched_T(a.T_final, a.tg_exp, a.tg_model), 1) if a.T_final is not None else None
        print(f"T/Tg matched to the experiment: T-sub {t0:g} K → {a.T_sub:.0f} K"
              + (f", T-final {f0:g} K → {a.T_final:.0f} K" if f0 is not None else "")
              + f" (Tg {a.tg_exp:g} K → {a.tg_model:g} K)")
    for opt, val in (("--nonbond", a.nonbond), ("--speedup", a.speedup)):
        if val and not a.cg:
            raise SystemExit(opt + " needs --cg")
    kw = dict(guest=(a.guest_itp, a.guest_geom), hosts=list(zip(a.host_itp, a.host_geom)), wt=a.wt / 100,
              n_total=a.n, box_xy=box, per_cycle=a.per_cycle, cycle_ps=a.cycle_ps, T_sub=a.T_sub, T_mol=a.T_mol,
              v_dep=a.v_dep, final_ps=a.final_ps, host_ratio=ratio, T_final=a.T_final, cool_ps=a.cool_ps, cg=a.cg,
              nonbond=a.nonbond or None, dt=a.dt, speedup=a.speedup, insert_mode=a.insert, grid=a.grid,
              thermostats=a.thermostats, new_cool_ps=a.new_cool_ps)
    if a.seeds > 1:
        recs, info = FM.setup_seeds(a.outdir, a.seeds, seed=a.seed, **kw)
        rec = recs[0]
        print(f"{a.seeds} independent films (seeds {info['seeds'][0]}–{info['seeds'][-1]}) in "
              f"{a.outdir}/seed_01 … seed_{a.seeds:02d}; run_seeds.sh / run_seeds.bat runs them one after another")
        print("  order / refractive / gsp take the seeds directory and give mean ± standard deviation")
    else:
        rec = FM.setup(a.outdir, seed=a.seed, **kw)
    if rec.get("insert") == "grid":
        print(f"insertion: each molecule above one of the least filled columns of a {rec['grid']} × {rec['grid']} grid")
    if rec.get("thermostats") == 2:
        print(f"two thermostats: film at {rec['T_sub']:g} K; each new batch cooled from {rec['T_mol']:g} K to "
              f"{rec['T_sub']:g} K in {rec['new_cool_ps']:g} ps")
    if a.cg:
        s = rec.get("speedup")
        print(f"coarse-grained film: dt {rec['dt']:g} ps, no charges"
              + (f", [ nonbond_params ] from {os.path.basename(a.nonbond)}" if a.nonbond else
                 " (no --nonbond: initial LJ guesses of the CG itp)")
              + (f"; time-scale factor {s:g}: one cycle ≈ {rec['cycle_ps'] * s:g} ps of all-atom dynamics" if s
                 else ""))
        print("  after film-run: cg-backmap " + os.path.join(a.outdir, "final_frames.gro")
              + " --species NAME=mapping.json,aa.itp,aa_geometry [--library mapped_aa.gro]")
    ng = rec["sequence"].count(0)
    if not a.host_itp:
        print(f"纯膜：沉积 {rec['n_total']} 个 {rec['names'][0]} 分子 (--wt 不起作用)；每批 {rec['per_cycle']} 个、"
              f"{rec['cycle_ps']:g} ps，共 {-(-rec['n_total'] // rec['per_cycle'])} 批 ≈ "
              f"{rec['n_total'] / rec['per_cycle'] * rec['cycle_ps'] / 1000:.1f} ns")
    else:
        print(f"沉积 {rec['n_total']} 个分子：发光体 {ng} 个 (摩尔分数 {100 * rec['x_guest']:.2f}%，{a.wt:g} wt%)，"
              f"主体 {rec['n_total'] - ng} 个；每批 {rec['per_cycle']} 个、{rec['cycle_ps']:g} ps，共 "
              f"{-(-rec['n_total'] // rec['per_cycle'])} 批 ≈ "
              f"{rec['n_total'] / rec['per_cycle'] * rec['cycle_ps'] / 1000:.1f} ns")
    for f in rec.get("resname_fixed", []):
        print(f"注意：{f['moltype']}.itp 的残基名 {'/'.join(f['from'])} 在薄膜目录的副本中已改为 {f['to']} "
              f"(film-run 按残基名识别分子)")
    for nm, mt in zip(rec["names"], rec["moltypes"]):
        if nm != mt:
            print(f"注意：分子名 (残基名) 取 moleculetype 名去掉作业后缀后的前 5 个字符：{mt} → {nm} (theta 的 --resname 用 {nm})")
    print(f"衬底 {rec['n_sub']} 个冻结的 LJ 碳原子，盒子 {box[0]:g} × {box[1]:g} nm；T = {rec['T_sub']:g} K")
    if rec["cool_ps"] > 0:
        print(f"沉积后在 {rec['cool_ps']:g} ps 内线性降温到 {rec['T_final']:g} K，再弛豫 {rec['final_ps']:g} ps "
              f"(final_frames.gro 只取降温后的帧)")
    print(f"已写出 {a.outdir}: topol.top、itp、deposit.mdp、final.mdp、film.json、run_film.bat / run_film.sh")
    if a.cg:
        print(f"运行: python -m mobility_tool film-run {a.outdir} (可中断，再次运行自动续算)；结束后用 cg-backmap 回到全原子")
        return
    print(f"运行: python -m mobility_tool film-run {a.outdir} (可中断，再次运行自动续算)；结束后：")
    print(f"      python -m mobility_tool theta --log <S1 的 TD log> --film {a.outdir}/final_frames.gro "
          f"--resname {rec['names'][0]} --out theta.json")


def cmd_rolloff(a):
    from . import rolloff as RO
    if a.tadf:
        from .outcoupling import rates_from_tadf
        k = rates_from_tadf(a.tadf)
    elif a.rates:
        k = {kv.split("=")[0].strip(): float(kv.split("=")[1]) for kv in a.rates.split(",") if "=" in kv}
    else:
        raise SystemExit("rolloff 需要 --tadf 或 --rates")
    ktt, kst = a.ktt, a.kst
    pts = [(float(x.split(":")[0]), float(x.split(":")[1])) for x in a.exp.split(",") if ":" in x]
    if len(pts) >= 2:
        pts.sort()
        e0 = a.eqe0 if a.eqe0 is not None else pts[0][1]
        ft = RO.fit(k, [p[0] for p in pts], [p[1] / e0 for p in pts], a.d, a.F)
        ktt, kst = ft["k_tt"], ft["k_st"]
        print(f"由实验点拟合：k_TT = {ktt:.2e}，k_ST = {kst:.2e} cm³ s⁻¹ (相对 EQE 的均方根偏差 {ft['rms']:.3f})")
    c = RO.curve(k, None, a.d, a.F, ktt, kst)
    j90, j50 = RO.j_at(c, 0.9), RO.j_at(c, 0.5)
    print(f"低电流下每个激子发出的光子数 η_激子 = {100 * c['eta_exc0']:.1f}%；稳态三重态寿命 τ_T = {c['tau_T_s'] * 1e6:.3g} μs")
    print(f"k_TT = {ktt:.1e}，k_ST = {kst:.1e} cm³ s⁻¹，复合区宽度 {a.d:g} nm")
    print("J90 = " + (f"{j90:.3g}" if j90 else "> 1000") + " mA cm⁻²，J50 = " + (f"{j50:.3g}" if j50 else "> 1000")
          + " mA cm⁻² (EQE 降到 90%、50% 时的电流密度)")
    print(f"{'J/mA cm⁻²':>10} {'EQE/EQE0':>9}" + (f" {'EQE/%':>7}" if a.eqe0 else "") + f" {'T/cm⁻³':>10}")
    for j, r, t in list(zip(c["J_mA_cm2"], c["rel"], c["T"]))[::10]:
        print(f"{j:10.3g} {r:9.3f}" + (f" {a.eqe0 * r:7.1f}" if a.eqe0 else "") + f" {t:10.2e}")
    if a.out:
        import csv
        with open(a.out, "w", newline="") as fh:
            w = csv.writer(fh)
            w.writerow(["J_mA_cm2", "EQE_rel", "S_cm-3", "T_cm-3"])
            for row in zip(c["J_mA_cm2"], c["rel"], c["S"], c["T"]):
                w.writerow([f"{x:.5g}" for x in row])
        print(f"已写出 {a.out}")
    if a.plot:
        from matplotlib.figure import Figure
        fig = Figure(figsize=(4.6, 3.4))
        ax = fig.subplots()
        sc = a.eqe0 or (pts[0][1] if pts else 1.0)
        ax.semilogx(c["J_mA_cm2"], sc * c["rel"], color="#3b6fb6", label="model")
        if pts:
            ax.plot([p[0] for p in pts], [p[1] for p in pts], "ko", ms=4, label="exp.")
        ax.set_xlabel("J / mA cm⁻²")
        ax.set_ylabel("EQE / %" if (a.eqe0 or pts) else "EQE / EQE(0)")
        ax.legend(frameon=False, fontsize=8)
        fig.tight_layout()
        fig.savefig(a.plot, dpi=200)
        print(f"已写出 {a.plot}")


def cmd_eqe_series(a):
    import glob
    from . import series as SR
    paths = [p for x in a.json for p in (sorted(glob.glob(x)) or [x])]
    sf = None
    if a.singlet_fraction:
        sf = _singlet_fractions(a.singlet_fraction)[0]
    rows, corr = SR.eqe_rows(paths, singlet_fraction=sf)
    if sf is not None:
        n_ok = sum(1 for r in rows if r.get("singlet_fraction") == sf)
        print(f"单重态比例 {sf:g}：{n_ok} / {len(rows)} 个发光体重新计算了 η_激子"
              + ("" if n_ok == len(rows) else "；其余的 JSON 没有 TADF 速率，也不是荧光发光体 (用 v1.70 及以后的 outcouple "
                 "带 --tadf 或 --singlet-fraction 重新生成)，保持原值"))
    csvp, mdp = SR.eqe_write(rows, corr, a.out)
    png = SR.eqe_plot(rows, a.out + ".png")
    if a.waterfall:
        png += ", " + SR.waterfall_plot(paths, a.out + "_waterfall.png")
        from .cli_mrtadf import run_record
        png += ", " + run_record(a.out, a, paths)
    print(open(mdp, encoding="utf-8").read())
    print(f"已写出 {csvp}, {mdp}, {png}")


def cmd_shape(a):
    from . import orientation as OR
    from .film import read_geometry
    rows = []
    print(f"{'文件':<28s} {'L1/Å':>6} {'L2/Å':>6} {'L3/Å':>6} {'长宽比':>6} {'离面/Å':>7} {'μ∠长轴/°':>9} {'μ∠平面/°':>9} "
          f"{'Θ_平躺':>7}")
    for f in a.files:
        mu = None
        try:
            sym, X, mu, _ = OR.read_tdm_log(f, a.state)
        except (ValueError, UnicodeDecodeError):
            sym, X = read_geometry(f)
        d = OR.shape(sym, X, mu)
        d["file"] = os.path.basename(f)
        rows.append(d)
        print(f"{d['file'][:28]:<28s} {d['L1']:6.1f} {d['L2']:6.1f} {d['L3']:6.1f} {d['aspect']:6.2f} {d['rms_plane']:7.2f} "
              + (f"{d['angle_long_deg']:9.1f} {d['angle_plane_deg']:9.1f} {d['theta_flat']:7.3f}" if mu is not None
                 else f"{'–':>9} {'–':>9} {'–':>7}"))
    if a.out:
        import csv
        keys = ["file", "L1", "L2", "L3", "aspect", "disc", "flatness", "rms_plane", "angle_long_deg",
                "angle_plane_deg", "theta_flat", "theta_long"]
        with open(a.out, "w", newline="", encoding="utf-8-sig") as fh:
            w = csv.writer(fh)
            w.writerow(keys)
            for d in rows:
                w.writerow([d.get(k, "") if not isinstance(d.get(k), float) else f"{d[k]:.4g}" for k in keys])
        print(f"已写出 {a.out}")


def cmd_film_run(a):
    from . import film as FM
    import shlex
    _md_run(lambda: FM.run(a.dir, a.gmx, a.nt, a.cycles, mdrun_args=shlex.split(a.mdrun_args or "", posix=True),
                           test=not a.no_speed_test, max_hours=a.max_hours))


def _md_run(fun):
    """A run that is too slow or was stopped ends with its message, not with a traceback."""
    from .mdguard import SlowRun, Stopped
    try:
        fun()
    except (SlowRun, Stopped) as e:
        raise SystemExit(str(e))


def _nt_arg(text):
    import argparse
    from .mdguard import nt_arg
    try:
        return nt_arg(text)
    except ValueError:
        raise argparse.ArgumentTypeError("a number of threads or auto")


def _md_options(p):
    p.add_argument("--nt", type=_nt_arg, default="auto", help="threads for mdrun; auto: a speed test of about 40 s "
                                                                "chooses the count (at most 64 on Windows)")
    p.add_argument("--max-hours", type=float, default=168.0, help="stop after the speed test when the rest of the run "
                                                                  "would take longer than this many hours (0: no limit)")
    p.add_argument("--no-speed-test", action="store_true", help="start without the speed test (needs a number in --nt); "
                                                                "the slow-down guard is off as well")


def cmd_job_pack(a):
    from . import jobpack as JP
    try:
        JP.pack(a.out, a.name, a.md or (), a.gaussian or (), a.command or (), a.frames, a.frame_ps, a.nt, a.max_hours, a.zip)
    except (ValueError, OSError) as e:
        raise SystemExit(str(e))


def cmd_job_run(a):
    from . import jobpack as JP
    try:
        r = JP.Runner(a.folder, a.gmx or None, a.gaussian_dir or None, a.nt, a.max_hours, not a.no_speed_test,
                      echo=lambda s: print(s, flush=True))
        code = r.run(a.check, [x.strip() for x in a.only.split(",") if x.strip()])
    except (ValueError, OSError) as e:
        raise SystemExit(str(e))
    if code:
        raise SystemExit(code)


FD_FRAME = "帧"
FD_VOID6 = "，> 0.6 nm："


def cmd_bulk_setup(a):
    from . import bulk as BK
    if len(a.itp) != len(a.geom):
        raise SystemExit("--itp 与 --geom 的个数必须相同")
    counts = [int(x) for x in a.n.replace(",", " ").split()]
    if len(counts) == 1 and len(a.itp) > 1:
        raise SystemExit("--n：每个分子给一个个数，例如 --n 90,10")
    rec = BK.setup(a.outdir, list(zip(a.itp, a.geom)), counts, a.T, a.T_melt, a.rho0, a.melt_ps, a.cool_ps,
                   a.prod_ps, seed=a.seed)
    tot = sum(counts)
    ns = (0.05 + 2 * rec["melt_ps"] + rec["cool_ps"] + rec["prod_ps"]) / 1000
    print("体相参照：" + "、".join(f"{c} 个 {n}" for n, c in zip(rec["names"], counts))
          + f"，初始盒子 {rec['box0_nm']:.2f} nm (ρ₀ = {rec['rho0']:g} g/cm³)")
    print(f"流程：EM → {rec['T_melt']:g} K NVT → 1000 bar 压缩 → 1 bar 熔体 → 降温至 {rec['T']:g} K "
          f"→ {rec['T']:g} K NPT，共 {ns:.1f} ns")
    print("MD 中的残基名 (site-disorder 等命令的 --species 用这个名字)：" + "、".join(rec["names"]))
    print(f"已写出 {a.outdir}: bulk_init.gro、topol.top、itp、6 个 mdp、bulk.json、run_bulk.bat / run_bulk.sh")
    print(f"运行: python -m mobility_tool bulk-run {a.outdir} --gmx <gmx> --nt <线程数> (可中断，再次运行自动续算)")
    _ = tot


def cmd_bulk_run(a):
    from . import bulk as BK
    import shlex
    _md_run(lambda: BK.run(a.dir, a.gmx, a.nt, mdrun_args=shlex.split(a.mdrun_args or "", posix=True),
                           test=not a.no_speed_test, max_hours=a.max_hours))


def cmd_film_density(a):
    from . import bulk as BK
    r = BK.film_density(a.gro, sub=a.sub, dz=a.dz, margin=a.margin, frame=a.frame)
    ref = None
    if a.bulk:
        b = json.load(open(a.bulk))
        if "density_g_cm3" not in b:
            raise SystemExit(f"{a.bulk} 还没有体相密度 (bulk-run 尚未完成)")
        ref = b["density_g_cm3"]
        r["bulk_density_g_cm3"] = ref
        r["ratio_to_bulk"] = r["density_interior_g_cm3"] / ref
    print(f"{a.gro}: {FD_FRAME} {r['frame'] + 1} / {r['frames']}，盒子 {r['box_nm'][0]:g} × {r['box_nm'][1]:g} nm，"
          f"膜面 (99% 原子) 在衬底上 {r['film_top_nm']:.2f} nm")
    print(f"  {'z / nm':>10}{'ρ / g cm⁻³':>14}")
    for z, d in r["profile"]:
        print(f"  {z:10.2f}{d:14.3f}")
    lo, hi = r["interior_nm"]
    print(f"膜内 ({lo:.1f}–{hi:.1f} nm)：ρ = {r['density_interior_g_cm3']:.3f} g/cm³；"
          f"离原子 > 0.4 nm 的体积 {100 * r['void_fraction_0.4nm']:.1f}%{FD_VOID6}{100 * r['void_fraction_0.6nm']:.1f}%")
    print(f"最大连通空洞 (离原子 > 0.6 nm)：{r['largest_void_nm3']:.1f} nm³，高 {r['largest_void_height_nm']:.1f} nm；"
          f"贯穿膜内区域的空柱 {100 * r['empty_columns_fraction']:.1f}%")
    if ref:
        print(f"体相参照 ρ = {ref:.3f} g/cm³ → 膜/体相 = {r['ratio_to_bulk']:.3f}")
    if (ref and r["ratio_to_bulk"] < FD_RATIO_MIN) or r["largest_void_nm3"] > FD_VOID_MAX:
        print(FD_VOID_WARN)
    if a.out:
        json.dump(r, open(a.out, "w", encoding="utf-8"), indent=1)
        print(f"已写出 {a.out}")


def _omega_grid(s):
    s = s.strip()
    if ":" in s:
        a, b, h = (float(x) for x in s.split(":"))
        return [round(a + k * h, 4) for k in range(int(round((b - a) / h)) + 1)]
    return [float(x) for x in s.replace(",", " ").split()]


def cmd_omega_gen(a):
    """Inputs for the optimal tuning of ω (IP tuning): N, N−1, N+1 single points over a grid of ω."""
    from . import bench as BN
    from . import omegatune as OT
    sym, X = BN.molecule_from_file(a.geom)
    w = _omega_grid(a.omegas)
    files = OT.write_omega(a.outdir, a.name, sym, X, w, a.functional, a.basis, a.nproc, a.mem, a.solvent or None,
                           a.charge, a.mult, eps=a.eps, eps_inf=a.eps_inf)
    if a.eps:
        print(f"PCM with a generic dielectric ε = {a.eps:g} (screened tuning, as in Lin et al., Front. Chem. 2021)")
    BN.copy_scripts(a.outdir)
    print(f"{a.name}: {len(sym)} 个原子；ω = {', '.join(f'{x:.3f}' for x in w)} bohr⁻¹ ({a.functional}/{a.basis})")
    print(f"已写出 {a.outdir}/{a.name} 中 {len(files)} 个输入 (每个含中性、阳离子、阴离子三个单点) 与 run_g16_windows.bat")
    print(f"  算完后运行：mobilis omega-read {a.outdir}/{a.name}")


def cmd_omega_read(a):
    """J(ω) from the tuning outputs, the optimal ω and the IOp / --method string for the following jobs."""
    import json
    from . import omegatune as OT
    rows = OT.read_omega(a.folder, neutral_charge=a.charge, j_form=a.j_form)
    if not rows:
        raise SystemExit(f"{a.folder}: 没有 *_wNNNN.out / .log")
    print(f"{'ω':>7s} {'IP':>7s} {'EA':>7s} {'J_IP':>7s} {'J_EA':>7s} {'J':>7s}  (eV)")
    for r in rows:
        if r["complete"]:
            print(f"{r['omega']:7.3f} {r['IP_eV']:7.3f} {r['EA_eV']:7.3f} {r['J_IP']:7.3f} {r['J_EA']:7.3f} {r['J']:7.3f}")
        else:
            print(f"{r['omega']:7.3f}  未完成 ({r['file']})")
    best = OT.optimal_omega(rows)
    if not best:
        raise SystemExit("完成的 ω 少于 2 个")
    edge = "" if best["interior"] else "；最小值在网格边缘，请扩大 ω 范围"
    print(f"最优 ω* = {best['omega']:.4f} bohr⁻¹ (J = {best['J']:.3f} eV){edge}")
    iop = OT.omega_iop(best["omega"])
    print(f"  Gaussian：{iop}")
    print(f"  后续作业：mobilis batch1-gen ... --method \"{a.functional}/{a.basis} {iop}\"")
    out = a.out or os.path.join(a.folder, "omega_tuning")
    OT.omega_figure(rows, best, out + ".png", os.path.basename(os.path.normpath(a.folder)))
    with open(out + ".json", "w", encoding="utf-8") as fh:
        json.dump({"rows": rows, "best": best, "iop": iop}, fh, indent=1)
    print(f"已写出 {out}.png、{out}.json")


_ENV_CACHE = {}


def _env_cage(a):
    """EnvCage from --env-cage / --env-modes (None without them); printed once."""
    if getattr(a, "env_cage", None) is None and not getattr(a, "env_modes", ""):
        return None
    from . import envcage as EC
    key = (a.env_cage, a.env_modes, a.env_below)
    if key not in _ENV_CACHE:
        c = EC.EnvCage.from_json(a.env_modes) if a.env_modes else EC.EnvCage.uniform(a.s0, a.env_cage, a.env_below)
        print(f"环境对低频模的束缚：{c.describe()}")
        for r in c.rows[:12]:
            print(f"    S0 模 {r['mode'] + 1:3d}：{r['w_cm']:7.1f} → {r['w_new_cm']:7.1f} cm⁻¹")
        if len(c.rows) > 12:
            print(f"    … 共 {len(c.rows)} 个模")
        _ENV_CACHE[key] = c
    return _ENV_CACHE[key]


def cmd_lowmode_env(a):
    from . import envcage as EC
    from .gaussian_io import read_fchk_hessian
    sym = read_fchk_hessian(a.s0)["symbols"]
    env = EC.samples_from_traj(a.traj, sym, a.res, a.frames)
    ref = EC.samples_from_traj(a.ref, sym, a.ref_res or a.res, a.frames) if a.ref else None
    c = EC.EnvCage.from_md(a.s0, env, ref, a.temp, a.below)
    print(c.describe())
    print(f"{'S0 模':>6} {'ω(DFT)':>9} {'ω_MD 环境':>10}" + (f" {'ω_MD 参考':>10} {'变硬倍数':>8}" if ref is not None else "")
          + f" {'ω 采用':>9}  (cm⁻¹)")
    for r in c.rows:
        print(f"{r['mode'] + 1:6d} {r['w_cm']:9.1f} {r['w_md_env_cm']:10.1f}"
              + (f" {r['w_md_ref_cm']:10.1f} {r['stiffening']:8.2f}" if ref is not None else "") + f" {r['w_new_cm']:9.1f}")
    out = a.out or "lowmode_env.json"
    c.to_json(out)
    print(f"已写出 {out} (tadf / spectrum / emitter-report --env-modes {out})")
    if ref is None:
        print("没有参考轨迹：环境中的有效频率直接取自力场 MD，力场对低频模的误差不能抵消；建议加 --ref (同一力场的气相或稀溶液 MD)")


def cmd_risc_rank(a):
    """Rank the measured k_RISC of a series with computed levels and S1–Tn spin–orbit couplings."""
    from . import riscrank as RR
    from .cli_mrtadf import rank_methods, rank_tests
    if a.methods:
        rank_tests(a, *rank_methods(a))
        return
    if not a.mol:
        from ._mrtadf_text import msg
        raise ValueError(msg("r_need"))
    kexp = {}
    for it in a.k_exp or []:
        n_, v = it.split("=", 1)
        kexp[n_.strip()] = float(v)
    refs = {}
    for it in a.ref or []:
        n_, f_ = it.split("=", 1)
        refs[n_.strip()] = f_.strip()
    mols = []
    for item in a.mol:
        if len(item) not in (2, 3):
            raise SystemExit("--mol 名称 能级文件 [SOC 文件]")
        name, lev = item[0], item[1]
        lv = RR.read_levels(lev, a.triplets)
        src = {"levels": lev}
        if len(item) == 3:
            socf = item[2]
            src["soc"] = item[2]
        elif name in refs:
            socf = refs[name]
            src["soc"] = f"{refs[name]} (参考)"
        else:
            raise SystemExit(f"{name}：没有 SOC (给 SOC 文件，或用 --ref {name}=文件 取参考值)")
        sc = RR.read_socs(socf, a.triplets)
        warns = []
        if os.path.abspath(socf) != os.path.abspath(lev):   # SOC of another calculation: same triplets by number?
            try:
                other = RR.read_levels(socf, 10)
            except (ValueError, OSError):
                other = None
            w = RR.state_match(RR.read_levels(lev, 10), other)
            if w:
                warns.append(w)
        for it in a.set or []:                     # what-if: NAME:T2=3.12 (eV) or NAME:SOC_T2=0.6 (cm⁻¹)
            n_, kv = it.split(":", 1)
            k_, v = kv.split("=", 1)
            if n_.strip() == name:
                if k_.upper().startswith("SOC_"):
                    sc[k_[4:].upper()] = float(v)
                else:
                    lv[k_.upper()] = float(v)
                src.setdefault("set", []).append(kv)
        mols.append({"name": name, "levels": lv, "socs": sc, "source": src, "warnings": warns})
    lams = tuple(a.lam)
    dexp = {}
    for it in a.dest_exp or []:
        n_, v = it.split("=", 1)
        dexp[n_.strip()] = float(v)
    res = RR.analyse(mols, kexp, lams, a.temperature, dexp)
    out = {"calc": res}
    txt = RR.markdown(res, "k_RISC 排序：本文计算")
    if refs:
        rm = [{"name": n_, "levels": RR.read_levels(f_, a.triplets), "socs": RR.read_socs(f_, a.triplets),
               "source": {"levels": f_, "soc": f_}} for n_, f_ in refs.items()]
        out["reference"] = RR.analyse(rm, kexp, lams, a.temperature, dexp)
        txt += "\n" + RR.markdown(out["reference"], "k_RISC 排序：参考值 (--ref)")
    print(txt)
    if any(len(i) == 2 for i in a.mol):
        print("注意：部分分子的 SOC 取自参考值，只有能级是本文计算的")
    if a.set:
        print("假设 (--set)：" + "，".join(a.set))
    print("说明：速率用垂直能级与 Marcus 公式，绝对值只表示数量级；判断的是排序 (Spearman ρ = 1 表示完全一致)")
    o = a.out or "risc_rank"
    if a.shift or a.figure or a.noise:
        from .cli_mrtadf import _pairs
        ex = _pairs(a.exclude)
        for m in mols:
            m["excluded"] = m["name"] in ex
        rank_tests(a, {"calc": mols}, kexp, ex, out, txt)
        return
    RR.write_json(o + ".json", out)
    with open(o + ".md", "w", encoding="utf-8") as fh:
        fh.write(txt)
    print(f"已写出 {o}.json、{o}.md")


def cmd_emitter_report(a):
    from . import emitreport as ER
    exp = ER.read_exp(a.exp)
    rep = ER.run(a.folder, a.name, a.mode, ER.parse_pairs(a.levels), a.t2_gap, ER.parse_pairs(a.soc) or None,
                 a.fosc, a.e_vert, exp, a.temps, a.unc_gap, a.unc_soc, a.unc_tn, a.unc_samples, a.broaden,
                 a.exp_temp, a.out or None, disorder=a.disorder or None, disorder_res=a.disorder_res,
                 t2_shift=a.t2_shift, env_cage=a.env_cage, env_modes=a.env_modes or None, env_below=a.env_below,
                 vib_model=a.vib_model)
    print(open(rep["out"] + ".md", encoding="utf-8").read())
    print(f"已写出 {rep['out']}.json、.md" + ("、.png" if rep.get("figure") else "")
          + f"；tadf 与 spectrum 的输出与日志：{rep['out']}_tadf.*、{rep['out']}_spectrum*")


def cmd_status(a):
    from . import jobstatus as JS
    if a.merge_from:
        cp, sk = JS.merge_outputs(a.merge_from, a.root, dry=a.dry_run)
        head = "将复制" if a.dry_run else "已复制"
        print(f"{head} {len(cp)} 个输出 (连同 fchk) 从 {a.merge_from}" + (f"；{len(sk)} 个不比本地更完整，未复制" if sk else ""))
        for f in cp:
            print(f"  {f}")
    g = JS.scan(a.root, running_min=a.running_min)
    if not g:
        raise SystemExit(f"{a.root}: 没有找到 .gjf / .com / .inp 输入")
    print(JS.table(g))
    c = JS.summary(g)
    print("\n共 " + "，".join(f"{JS.LABEL[k]} {v}" for k, v in c.items() if v))
    h = JS.next_steps(g)
    if h:
        print("\n下一步：")
        for grp, t in h:
            print(f"  [{grp}] {t}")
    out = a.csv or os.path.join(a.root, "job_status.csv")
    JS.write_csv(g, out)
    print(f"\n已写出 {out}")


def cmd_site_charges_gen(a):
    from . import batch2 as B2
    from . import bench as BN
    names = a.molecules or sorted(d for d in os.listdir(a.root) if os.path.isdir(os.path.join(a.root, d))
                                  and os.path.exists(os.path.join(a.root, d, f"{d}_01_S0_optfreq.gjf")))
    for n in names:
        r = B2.write_site_charges(os.path.join(a.root, n), n, a.overwrite)
        print(f"{n}: 写出 {', '.join(r['written']) or '—'}" + (f"；已存在 {', '.join(r['skipped'])}" if r["skipped"] else ""))
    BN.copy_scripts(a.root)
    print("这些作业读取 01 的 chk (S0 结构)，在 01 算完后运行；结果供 film-sites 使用")


def _parse_species(items, multipoles=None, ion_multipoles=None):
    from . import filmexc as FE
    sp = {}
    for it in items:
        res, path = it.split("=", 1)
        sp[res.strip()] = FE.load_species(path.strip())
    for it in multipoles or []:
        if "=" not in it:
            raise SystemExit(f"--multipoles {it}: expected RESNAME=file.punch")
        res, path = it.split("=", 1)
        if res.strip() not in sp:
            raise SystemExit(f"--multipoles {it}: residue {res.strip()} is not among --species")
        FE.attach_multipoles(sp[res.strip()], path.strip())
    for it in ion_multipoles or []:
        m_ = re.fullmatch(r"\s*([^:=\s]+)\s*:\s*(cation|anion)\s*=\s*(.+)", it)
        if not m_:
            raise SystemExit(ION_MP_SYNTAX.format(it=it))
        res, st, path = m_.groups()
        if res not in sp:
            raise SystemExit(f"--ion-multipoles {it}: residue {res} is not among --species")
        try:
            FE.attach_ion_multipoles(sp[res], st, path.strip())
        except (ValueError, FileNotFoundError) as e:
            raise SystemExit(str(e))
    return sp


def _parse_gas(items):
    g = {}
    for it in items or []:
        res, rest = it.split(":", 1)
        g[res.strip()] = {k.strip(): float(v) for k, v in (x.split("=") for x in rest.split(","))}
    return g


def cmd_film_sites(a):
    """Site energies in a doped film: disorder, solid-state levels, trap depths, inhomogeneous broadening."""
    from . import filmexc as FE
    from .morphology import read_gro
    species = _parse_species(a.species, a.multipoles, getattr(a, 'ion_multipoles', None))
    for r, s in species.items():
        print(f"{r}: {s['name']} ({len(s['symbols'])} 个原子)；态：{', '.join(s['dq']) or '—'}")
        for n in s["notes"]:
            print(f"    注意：{n}")
    frames = []
    for g in a.gro:
        fr = read_gro(g)
        frames += fr[-a.frames:] if a.frames else fr
    targets = {r: (None if r == a.guest else a.sample_hosts) for r in species}
    recs = FE.film_sites(frames, species, targets, a.radius,
                         on_progress=(None if a.quiet else (lambda m: print("  " + m, flush=True))),
                         r_pol=a.r_pol or None, r_dd=a.r_dd or None)
    gas = _parse_gas(a.gas)
    sm = FE.summarize(recs, gas)
    print(f"\n{len(frames)} 帧，团簇半径 {a.radius:g} Å (x, y 周期)：能量变化 ΔE = 薄膜中 − 气相 (eV)，平均值 ± σ")
    for r, d in sm.items():
        line = f"  {r:<6s} n = {d['n']:3d}  " + "  ".join(
            f"{st} {d[st]['mean']:+.3f} ± {d[st]['sigma']:.3f}" for st in FE.STATES if st in d)
        print(line)
        lv = [f"{k.replace('_solid', '')} {v:.2f}" for k, v in d.items() if k.endswith("_solid")]
        if lv:
            print("         固态能级 (eV)：" + "，".join(lv))
    if a.guest in sm and "S1" in sm[a.guest]:
        s = sm[a.guest]["S1"]["sigma"]
        print(f"发光分子 {a.guest} 的 S1 能量无序 σ = {1000 * s:.0f} meV → 非均匀展宽 FWHM = {sm[a.guest]['FWHM_inh_meV']:.0f} meV")
        if a.spectrum:
            E, I, J, w0, w1 = FE.broaden(a.spectrum, s)
            print(f"  计算光谱 {os.path.basename(a.spectrum)}：FWHM {1000 * w0:.0f} → {1000 * w1:.0f} meV (卷积后)")
            sm[a.guest]["FWHM_spectrum_meV"] = [1000 * w0, 1000 * w1]
    hosts = [r for r in species if r != a.guest]
    tr = FE.trap_depths(sm, a.guest, hosts)
    for h, d in tr.items():
        if d:
            print(f"  {a.guest} 在 {h} 中的陷阱深度 (eV，> 0 为陷阱)：" + "，".join(f"{k} {v:+.2f}" for k, v in d.items()))
    out = a.out or "film_sites"
    FE.write_json(out + ".json", {"records": recs, "summary": sm, "traps": tr, "radius": a.radius,
                                  "gro": a.gro, "guest": a.guest})
    _film_sites_plot(recs, sm, out + ".png")
    print(f"已写出 {out}.json、{out}.png")


GEOM_MEDIAN = "：与参考结构叠合的 RMSD 中位数 "
GEOM_MAX = " Å，最大 "
GEOM_FRAC = " Å；RMSD > 0.5 Å 的分子占 "
GEOM_USE = "% → 几何 "
GEOM_BAD_QM = " 的构象与参考结构差别大，刚性叠合会与近邻原子重叠 (位点能、J 可错到 eV 量级)；用 --geometry auto 或 md"
GEOM_FLEX = " 构象柔性大，改用 MD 坐标 (λ_out 中会含力场分子内振动的贡献)"
TOF_FAIL = "TOF 计算失败 (先检查 λ_out 与位点能是否合理)："
FD_RATIO_MIN = 0.9
FD_VOID_MAX = 1.0
FD_VOID_WARN = ("注意：膜内有大空洞或密度明显低于体相 (膜/体相 < 0.9 或连通空洞 > 1 nm³)：不宜直接用于输运计算。"
                "可在沉积温度下继续退火 (film-run 的 final 阶段加长，或单独 NVT) 后再看，或降低沉积速率重新沉积")
CONF_EMB_TXT = "  另有嵌入单点 ({st})：半径 {r:g} Å 内邻居的中性 ESP 电荷作点电荷 (Gaussian charge 关键词；静电嵌入，无极化)"
CONF_R2_MIN = 0.5
CONF_WIDE = 0.02               # eV, width of the bootstrap interval of the static conformational σ
CONF_WIDE_NOTE = "    注意：区间宽于 20 meV，构象 σ 尚未确定；先增加分子 (--extend-molecules)，再决定是否把构象项加入迁移率"
CONF_R2_LOW = "，EHT 能级与 DFT 的 IP/EA 相关性弱，构象项不可靠 (增加 --n-conf，或检查构象是否有断键)"
KMC_NO_LAM = ("--lambda-json 中没有 {car} 的重组能 (需要 film-lambda 写出的 JSON，含 kmc 一节)；或用 --lam 直接给出")
KMC_AUTO_ND = "  (有效占据位点数 < 20，已自动做非色散区外推；--no-auto-range 可关闭)"
ION_MP_SYNTAX = "--ion-multipoles {it}：格式为 RES:cation=文件.punch 或 RES:anion=文件.punch"
CONF_RLX_NONE = "--conf-source relax：没有算完的局部弛豫单点 (导出时加 --relax 并算完 *_rlx 作业)"
CONF_EXT_BOTH = "--extend-frames 与 --extend-molecules 不能同时用"
CONF_RLX_TXT = ("  另有局部弛豫 (*_rlx)：中性分子优化键长键角、可转动键的二面角冻结在 MD 值，离子在弛豫后的几何上算单点；"
                "去掉力场键长噪声，用 --conf-source relax 读取")
CONF_ENV_NEED_SITES = "--conf-source env 需要 --sites (site-disorder 的位点 CSV，与单点同一薄膜、同样的帧)"
CONF_ENV_NONE = ("--conf-source env：没有可用的嵌入单点 (导出时加 --embed 15 并算完 *_emb 作业)，或位点 CSV 中没有这些分子"
                 " (--sites 要与导出时同样的 --gro、--frames、--species)")
CONF_SAME_OUT = "--out 不能与 --sites 同名 (会覆盖 site-disorder 的位点 CSV)"
CPL_ORB_MISMATCH = "--pairs 的 CSV 用 {n_csv} 个前线轨道，--orbitals 为 {n}：导出或校准时两者要相同 (先用 --orbitals {n} 重算近邻对)"
CPL_MULTI = "J = √(ΣJ_ij²/n²)，每个分子 {n} 个前线轨道 (对轨道组内的任意混合不变)；J ≥ 0，⟨J⟩²/⟨J²⟩ 与单轨道结果不可比，速率只用 ⟨J²⟩"
CPL_XY = " Å，x、y 周期)，J 来源："
CPL_XYZ = " Å，x、y、z 周期)，J 来源："
CPL_Z_MISMATCH = "读入的近邻对与 --z-period 不一致 (CSV 中有无跨 z 周期的近邻对)：导出二聚体时 --z-period 要与写出 CSV 时相同"
LAMBDA_OUT_MAX = 1.0          # eV; organic solids: 0.01–0.3 eV
LAMBDA_OUT_BAD = ("注意：λ_out 或 σ_dyn 不合理 (有机固体 λ_out 通常 0.01–0.3 eV，σ_dyn < 0.1 eV)：位点能有离群值，"
                  "常见原因是柔性分子用了 --geometry qm (刚性叠合与近邻重叠)；用 --geometry auto 重算 site-disorder")


Z_AUTO_TXT = "z 周期 (auto，按交界接触)：L = "
Z_AUTO_CONTACTS = " Å；交界接触 / 膜内平面接触 = "
Z_AUTO_DMIN = "；交界最短重原子距离 "
Z_AUTO_FEW = "注意：叠层交界的接触明显少于膜内 (< 70%)，z 方向输运 (μ_zz、TOF) 会被交界限制；可加厚膜、调 --trim-z，或用体相盒子 (--z-period box) 对照"


def _print_z_auto(reps):
    """Summary of the automatic stacking period over the frames."""
    reps = [r for r in reps if r.get("method") == "contacts"]
    if not reps:
        return
    L = np.array([r["L_A"] for r in reps])
    ni = np.array([r["n_interface"] for r in reps], float)
    nr = np.array([max(r["n_bulk_plane"], 1) for r in reps], float)
    dm = [r["dmin_interface_A"] for r in reps if r["dmin_interface_A"] is not None]
    print(f"{Z_AUTO_TXT}{L.mean():.1f} ± {L.std():.1f}{Z_AUTO_CONTACTS}{ni.mean():.1f} / {nr.mean():.1f}"
          + (f"{Z_AUTO_DMIN}{min(dm):.2f} Å" if dm else ""))
    if (ni / nr).mean() < 0.7:
        print(Z_AUTO_FEW)


def _print_geometry_report(rep, geometry):
    """Which residues use the superposed reference (qm) and which the MD coordinates (md)."""
    for res, r in sorted(rep.items()):
        g = r["geometry"]
        print(f"{res}{GEOM_MEDIAN}{r['rmsd_median_A']:.2f}{GEOM_MAX}{r['rmsd_max_A']:.2f}{GEOM_FRAC}"
              f"{100 * r['frac_above']:.0f}{GEOM_USE}{g}")
        if g == "qm" and r["frac_above"] > 0.1:
            print(f"注意：{res}{GEOM_BAD_QM}")
        if g == "md" and geometry == "auto":
            print(f"注意：{res}{GEOM_FLEX}")


def cmd_dma(a):
    """Distributed multipoles from a Gaussian fchk (algorithm of GDMA 2.3) → GDMA punch file."""
    import os
    from . import dma as DM
    out = a.out or os.path.splitext(os.path.basename(a.fchk))[0] + ".punch"
    jobs = a.jobs if a.jobs > 0 else max(1, min(os.cpu_count() or 1, 61))
    try:
        res = DM.dma(a.fchk, a.limit, a.limit_h, a.radius, a.radius_h, a.switch, a.density, jobs=jobs,
                     log=lambda s: print("  " + s, flush=True))
    except (ValueError, KeyError) as e:
        raise SystemExit(f"dma：{e}")
    DM.write_punch(res, out, os.path.basename(a.fchk))
    q = res["Q"][:, 0]
    au2d = 2.541746
    print(f"{len(q)} 个位点 (原子)，秩上限 {a.limit} (H {min(a.limit_h, a.limit)})；交换值 {a.switch:g}；"
          f"半径 {a.radius:g} Å (H {a.radius_h:g} Å)；用时 {res['seconds']:.0f} s")
    print(f"总电荷 {res['total_charge']:+.5f} e；偶极 {np.linalg.norm(res['dipole_au']) * au2d:.4f} D"
          + (f" (fchk 中的偶极 {np.linalg.norm(res['dipole_fchk_au']) * au2d:.4f} D)"
             if res["dipole_fchk_au"] is not None else ""))
    for el in sorted(set(res["symbols"])):
        v = q[[s == el for s in res["symbols"]]]
        print(f"  {el}：{len(v)} 个，电荷 {v.min():+.4f} … {v.max():+.4f} e (平均 {v.mean():+.4f})")
    print(f"已写出 {out} (GDMA punch：电荷、偶极、四极及更高秩，原子单位；位置 Å)")
    print(f"  下一步：site-disorder … --multipoles RES={out} (RES 为 MD 中的残基名；只用到四极)")
    print("  引用：A. J. Stone, J. Chem. Theory Comput. 1, 1128 (2005)")


def cmd_site_disorder(a):
    """Energetic disorder of a film: polarizable site energies of every molecule, σ (static / dynamic), C(r)."""
    from . import sitedisorder as SD
    from .morphology import read_gro
    species = _parse_species(a.species, a.multipoles, getattr(a, 'ion_multipoles', None))
    for r, s in species.items():
        print(f"{r}: {s['name']} ({len(s['symbols'])} 个原子)；态：{', '.join(s['dq']) or '—'}")
        for n in s["notes"]:
            print(f"    注意：{n}")
    frames = []
    for g in a.gro:
        fr = read_gro(g)
        frames += fr[-a.frames:] if a.frames else fr
    res = set(a.res) if a.res else None
    ginfo = {}
    recs, boxes = SD.film_all_sites(frames, species, res, a.radius, tuple(a.states), a.mode, a.max_sites,
                                    on_progress=(None if a.quiet else (lambda m: print("  " + m, flush=True))),
                                    geometry=a.geometry, r_pol=a.r_pol or None, r_dd=a.r_dd or None,
                                    z_period=_z_period(a.z_period), trim=a.trim_z, n_jobs=a.jobs, info=ginfo)
    _print_geometry_report(ginfo.get("geometry_report", {}), a.geometry)
    _print_z_auto(ginfo.get("z_auto", []))
    if not recs:
        raise SystemExit("没有可计算的分子 (检查 --res 与 --states)")
    model = "电荷 + Thole 诱导" if a.mode == "full" else "仅永久电荷"
    if a.mode == "full":
        model += (f"，偶极–偶极截断 {a.r_dd:g} Å" if a.r_dd else "，稠密求解") + (f"，自洽区 {a.r_pol:g} Å" if a.r_pol else "")
    print(f"\n{len(frames)} 帧，{len(recs)} 个位点能 ({model})，团簇半径 {a.radius:g} Å (x, y 周期)"
          + (f"；{ginfo['workers']['effective']} 个进程并行" if ginfo['workers']['effective'] > 1 else ""))
    stats, corr = [], []
    groups = sorted({r["res"] for r in recs})
    for st in a.states:
        if not any(st in r for r in recs):
            continue
        for g in ([None] + groups if len(groups) > 1 else [None]):
            d = SD.disorder_stats(recs, st, g)
            stats.append(d)
            line = f"  {st:<7s} {d['res']:<5s} n = {d['n']:4d}  σ = {1000 * d['sigma_total_eV']:.0f} meV"
            if d.get("sigma_static_eV") is not None:
                line += (f"  (静态 σ {1000 * d['sigma_static_eV']:.0f}，动态 σ {1000 * d['sigma_dyn_eV']:.0f}，"
                         f"{d['frames']} 帧)")
            print(line)
            comp = [f"{k} {1000 * d['sigma_part_' + k + '_eV']:.0f}" for k in ("static", "cross", "pol")
                    if f"sigma_part_{k}_eV" in d]
            if comp and g is None:
                print("          分项宽度 (meV)：" + "，".join(comp) + "  (static 为永久电荷，cross、pol 为诱导)")
        c = SD.spatial_correlation(recs, boxes, st, None, a.r_max, a.dr, a.r_nn or None,
                                   average_frames=(a.static_corr and len(frames) > 1))
        corr.append(c)
        txt = (f"          空间相关：近邻 (r ≤ {c['r_nn_A']:.1f} Å) C = {c['C_nn']:.2f}，"
               f"σ_ΔE = {1000 * c['sigma_dE_nn_eV']:.0f} meV (无相关时 √2σ = {1000 * c['sigma_dE_uncorrelated_eV']:.0f})")
        if c.get("xi_A"):
            txt += f"，相关长度 ξ = {c['xi_A']:.1f} Å"
        print(txt)
        sig = next(d for d in stats if d["state"] == st and d["res"] == "all")
        s_use = sig.get("sigma_static_eV") or sig["sigma_total_eV"]
        g = SD.gdm_ratio(s_use, a.temperature)
        print(f"          GDM：σ/kT = {g['sigma_over_kT']:.2f}，μ/μ∞ = {g['mu_over_mu_inf']:.2e} (零场，{a.temperature:g} K)")
    levels = []
    gas = _parse_gas(a.gas)
    for st in ("cation", "anion"):
        if st not in a.states or not any(st in r for r in recs):
            continue
        for g in ([None] + groups if len(groups) > 1 else [None]):
            levels.append(SD.level_table(recs, st, gas, a.onset_k, g))
    if levels:
        print(f"\nSolid-state levels (shifts of the level: electrostatic = permanent charges, induction = Thole; onset = "
              f"mean ∓ {a.onset_k:g}σ, as compared with UPS / PESA):")
        for d in levels:
            q = "IE" if d["state"] == "cation" else "EA"
            line = f"  {q} {d['res']:<5s} σ = {1000 * d['sigma_eV']:.0f} meV  Δ{q} total {d['shift_total_eV']:+.2f} eV"
            if "shift_elec_eV" in d:
                line += f" (electrostatic {d['shift_elec_eV']:+.2f}, induction {d['shift_ind_eV']:+.2f})"
            if "gas_eV" in d:
                line += f";  gas {d['gas_eV']:.2f} → mean {d['mean_eV']:.2f} → onset {d['onset_eV']:.2f} eV"
            print(line)
        if not gas:
            print("  give --gas RES:IP=…,EA=… for the absolute levels")
    shifts = []
    if a.reference:
        ref_frames = read_gro(a.reference)[-1:]
        ref_recs, _ = SD.film_all_sites(ref_frames, species, res, a.radius, tuple(a.states), a.mode, a.max_sites,
                                        geometry=a.geometry, r_pol=a.r_pol or None, r_dd=a.r_dd or None,
                                        z_period=_z_period(a.z_period), trim=a.trim_z, n_jobs=a.jobs)
        print(f"\n热无序引起的位点能均值偏移 (相对参考结构 {os.path.basename(a.reference)} 的最后一帧，同一模型)：")
        for st in a.states:
            for d in SD.mean_shift(recs, ref_recs, st):
                shifts.append(d)
                err = f" ± {1000 * d['shift_err_eV']:.0f}" if d["shift_err_eV"] is not None else ""
                print(f"  {st:<7s} {d['res']:<5s} Δ⟨E⟩ = {1000 * d['shift_eV']:+.0f}{err} meV  (MD σ "
                      f"{1000 * d['sigma_md_eV']:.0f} meV，参考 σ {1000 * d['sigma_ref_eV']:.0f} meV)")
        if shifts:
            print("  所有位点同时平移不改变单组分薄膜的迁移率；它影响主客体能级差 (陷阱深度)、注入势垒以及与实验 IP / EA 的比较。"
                  "这是微静电模型的极化能偏移，不包含带电分子周围的结构弛豫 (见 film-lambda --charged-sites)")
    out = a.out or "site_disorder"
    SD.write_sites_csv(out + "_sites.csv", recs, list(a.states))
    SD.write_json(out + ".json", {"workers": ginfo["workers"], "geometry": ginfo.get("geometry_report") or {r["res"]: {"geometry": "md"} for r in recs}, "stats": stats, "correlation": corr, "mode": a.mode, "radius": a.radius,
                                  "frames": len(frames), "gro": a.gro, "temperature": a.temperature,
                                  "boxes": [np.asarray(b).tolist() for b in boxes], "levels": levels,
                                  **({"reference": {"gro": a.reference, "mean_shift": shifts}} if a.reference else {})})
    SD.plot(out + ".png", recs, stats, corr, a.temperature)
    print(f"已写出 {out}.json、{out}_sites.csv (各位点坐标与能量，供 KMC 使用)、{out}.png")


def cmd_site_conf(a):
    """Conformational site-energy disorder: EHT frontier levels of every molecule, DFT IP / EA of a few conformers,
    linear map, added to the site energies of site-disorder."""
    from . import filmconf as FCF, conf_sampling as CS
    from pathlib import Path
    from .morphology import read_gro
    probability = getattr(a,"sampling","ranked") != "ranked"
    if getattr(a,"sample_holes",False) and not probability:
        raise ValueError("--sample-holes requires probability sampling")
    if probability and a.relax:
        raise ValueError("probability samples require fixed MD geometries")
    if probability and (not a.export or a.extend_frames or a.extend_molecules or a.calibrate):
        raise ValueError("probability sampling requires a separate new --export directory")
    if getattr(a,"exclude",[]) and not probability:
        raise ValueError("--exclude needs --sampling random or stratified")
    if any(p and (Path(p)/"sampling.json").exists() for p in (a.export,a.calibrate)):
        raise ValueError("protected sample: use sampling-read, not calibration or extension")
    if not np.isfinite(a.sampling_target) or a.sampling_target<=0:
        raise ValueError("positive sampling target required")
    species = _parse_species(a.species)
    frames = []
    for g in a.gro:
        fr = read_gro(g)
        frames += fr[-a.frames:] if a.frames else fr
    levels = FCF.eht_levels(frames, species, set(a.res) if a.res else None,
                            on_progress=(None if a.quiet else (lambda m: print("  " + m, flush=True))))
    if not levels:
        raise SystemExit("没有分子 (检查 --species 与 --res)")
    out = a.out or "site_conf"
    print(f"{len(frames)} 帧，{len({(r['res'], r['mol']) for r in levels})} 个分子：EHT 前线轨道能 (MD 坐标)")
    for res in sorted({r["res"] for r in levels}):
        for k, lab in (("eH", "ε_HOMO"), ("eL", "ε_LUMO")):
            st = FCF.split_static(levels, k, res)
            print(f"  {res} {lab}：σ 总 {1000 * st['sigma_total_eV']:.0f} meV" + (
                f"，静态 {1000 * st['sigma_static_eV']:.0f} (扣除帧数有限的部分 {1000 * st['sigma_static_corr_eV']:.0f})，"
                f"动态 {1000 * st['sigma_dyn_eV']:.0f} meV" if "sigma_static_eV" in st else ""))
    data = {"frames": len(frames), "gro": a.gro}
    if a.export:
        method, basis = a.level.split("/", 1) if a.level else ("B3LYP", "6-31G(d)")
        start = 0
        if a.extend_frames and getattr(a, "extend_molecules", 0):
            raise SystemExit(CONF_EXT_BOTH)
        if a.extend_frames:
            try:
                picks, start = FCF.extend_picks(levels, a.export, a.extend_frames)
            except (ValueError, FileNotFoundError) as e:
                raise SystemExit(str(e))
        elif getattr(a, "extend_molecules", 0):
            try:
                picks, start = FCF.extend_molecules(levels, a.export, a.extend_molecules, a.repeat_frames)
            except (ValueError, FileNotFoundError) as e:
                raise SystemExit(str(e))
        else:
            if probability:
                picks = CS.export_plan(a,levels)
            else:
                print("Ranked calibration includes extremes. Do not infer population width from its spread.")
                picks = FCF.pick_conformers(levels, a.n_conf, a.repeat_frames)
        est = ["neutral"] + (["cation"] if "hole" in a.embed_carriers else []) + \
              (["anion"] if "electron" in a.embed_carriers else [])
        holes = getattr(a,"sample_holes",False)
        if holes:
            est = ["neutral","cation"]
        try:
            n = FCF.export_conformers(a.export, frames, species, picks, method, basis, a.nproc, a.mem, a.embed,
                                      _z_period(a.z_period), est, start, relax=getattr(a, "relax", False), hole_only=holes)
        except ValueError as e:
            raise SystemExit(str(e))
        states = "中性、阳离子" if holes else "中性、阳离子、阴离子"
        print(f"已写出 {n} 个构象的 Gaussian 单点 ({states}，{method}/{basis}，MD 几何)：{a.export}")
        if probability:
            import json as _json
            path = Path(a.export)/"sampling.json"
            meta = _json.loads(path.read_text(encoding="utf8"))
            meta["job_count"] = sum(1 for _ in path.parent.glob("conf_*/*.gjf"))
            meta["picks_sha256"] = CS.digest(path.parent/"conformers.csv")
            path.write_text(_json.dumps(meta,indent=2),encoding="utf8")
            print("Protected sample:",meta["role"],meta["proxy"]["flags"])
        if start and a.extend_frames:
            print(f"  加到已有的导出中：同样的分子，每个分子再加 {a.extend_frames} 帧 (conf_{start:03d} 起)；"
                  "已算完的作业不变")
        elif start:
            print(f"  加到已有的导出中：{len({(p_['res'], p_['mol']) for p_ in picks})} 个新分子 (填补 EHT 分布的空缺)，"
                  f"每个 {a.repeat_frames} 帧 (conf_{start:03d} 起)；已算完的作业不变")
        if getattr(a, "relax", False):
            print(CONF_RLX_TXT)
        if a.embed:
            print(CONF_EMB_TXT.format(r=a.embed, st=", ".join(est)))
        print(f"  Windows：运行 {os.path.join(a.export, 'run_all_conf.bat')} (可续算)；算完后：site-conf ... "
              f"--calibrate {a.export} --sites 前缀_sites.csv" if not probability else f"Run run_all_conf.bat then: sampling-read {a.export}")
    if a.calibrate:
        try:
            confs = FCF.read_conformers(a.calibrate)
            if a.conf_source == "env":
                if not a.sites:
                    raise SystemExit(CONF_ENV_NEED_SITES)
                if not FCF.attach_environment(confs, a.sites):
                    raise SystemExit(CONF_ENV_NONE)
            if a.conf_source == "relax" and not any(c.get("IP_rlx") is not None or c.get("EA_rlx") is not None
                                                    for c in confs):
                raise SystemExit(CONF_RLX_NONE)
            pol = getattr(a, "conf_polarize", False)
            if pol:
                print(f"构象专属电荷的极化修正：每个构象用自己的离子电荷变化 Δq 代替物种平均，在半径 "
                      f"{a.pol_radius:g} Å 的可极化环境中重算 (同一帧、同一分子)…")
                pinfo = FCF.polarize(confs, a.calibrate, frames, species, a.conf_source, a.pol_ref, a.pol_radius,
                                     _z_period(a.z_period),
                                     on_progress=(None if a.quiet else (lambda m: print("  " + m, flush=True))),
                                     r_pol=(a.pol_inner or None))
                _print_conf_polarize(pinfo, a.conf_source)
                data["polarize"] = pinfo
            fits = FCF.calibrate(levels, confs, a.conf_model, a.seed, CONF_R2_MIN, a.conf_source, pol)
        except (ValueError, FileNotFoundError) as e:
            raise SystemExit(str(e))
        data["fits"] = fits
        data["conf_source"] = a.conf_source
        data["conf_polarize"] = bool(getattr(a, "conf_polarize", False))
        if a.conf_source == "relax":
            print("构象项取自局部弛豫的单点 (键长键角已优化，二面角保持 MD 值)")
            for res in fits:
                for k in ("IP", "EA"):
                    g_, r_ = FCF.dft_static(confs, k, res), FCF.dft_static(confs, k + "_rlx", res)
                    if g_ and r_:
                        print(f"  {res} {k}：静态构象 σ MD 几何 {1000 * g_['sigma_static_corr_eV']:.0f} meV → 局部弛豫 "
                              f"{1000 * r_['sigma_static_corr_eV']:.0f} meV；动态 {1000 * g_['sigma_dyn_eV']:.0f} → "
                              f"{1000 * r_['sigma_dyn_eV']:.0f} meV")
                        data.setdefault("relax", {}).setdefault(res, {})[k] = {"md": g_, "relax": r_}
        ck_ = FCF.SOURCES[a.conf_source] + ("_pol" if data["conf_polarize"] else "")
        tgt = getattr(a, "sampling_target", 10.0) / 1000
        for res in fits:
            for k in ("IP", "EA"):
                if k not in fits[res]:
                    continue
                sr = FCF.sampling_report(confs, k + ck_, res, tgt, seed=a.seed)
                if sr:
                    used = [c for c in confs if c["res"]==res and c.get(k+ck_) is not None]
                    try:
                        diag = CS.audit([r for r in levels if r["res"]==res],used,
                                        "eH" if k=="IP" else "eL",seed=a.seed)
                    except (KeyError,ValueError) as exc:
                        diag = {"flags":["unavailable"],"reason":str(exc)}
                    sr["proxy_audit"] = diag
                    sr["precision_only"] = True
                    print("Proxy audit:",diag["flags"],"percentile",diag.get("percentile","NA"))
                    _print_sampling(res, k, sr)
                    data.setdefault("sampling", {}).setdefault(res, {})[k] = sr
        if a.conf_source == "env":
            print("构象项取自环境中的单点：嵌入 DFT 减去 site-disorder 的静电与诱导位移 (同一帧、同一分子)，"
                  "剩下的是薄膜中 (邻居屏蔽后) 的构象变化，不重复计算静电部分")
            for res in fits:
                for k in ("IP", "EA"):
                    g_, e_ = FCF.dft_static(confs, k, res), FCF.dft_static(confs, k + "_env", res)
                    if g_ and e_:
                        rr_ = e_["sigma_static_corr_eV"] / max(g_["sigma_static_corr_eV"], 1e-9)
                        print(f"  {res} {k}：静态构象 σ 气相 {1000 * g_['sigma_static_corr_eV']:.0f} meV → 环境中 "
                              f"{1000 * e_['sigma_static_corr_eV']:.0f} meV (比值 {rr_:.2f})；动态 "
                              f"{1000 * g_['sigma_dyn_eV']:.0f} → {1000 * e_['sigma_dyn_eV']:.0f} meV")
                        data.setdefault("screening", {}).setdefault(res, {})[k] = {
                            "gas": g_, "env": e_, "ratio_static": rr_}
        for res, f in fits.items():
            for k, lab, st in (("IP", "IP 对 −ε_HOMO", "dE_cation"), ("EA", "EA 对 −ε_LUMO", "dE_anion")):
                if k not in f:
                    print(f"  {res} {k}" + ("：没有完成的阳离子单点，不加空穴构象项" if k == "IP"
                                            else "：没有完成的阴离子单点，不加电子构象项"))
                    continue
                d = f[k]
                r2 = "—" if d["R2"] is None else f"{d['R2']:.2f}"
                sp = FCF.split_static(levels, st, res)
                print(f"  {res} {lab}：斜率 {d['b']:.2f}，R² {r2}，残差 {1000 * d['rmse_eV']:.0f} meV (n = {d['n']}；"
                      f"DFT 构象间 σ {1000 * d['sigma_dft_eV']:.0f} meV) → 构象无序 σ 静态 "
                      f"{1000 * sp.get('sigma_static_corr_eV', sp['sigma_total_eV']):.0f} meV，动态 "
                      f"{1000 * sp.get('sigma_dyn_eV', 0):.0f} meV")
                data.setdefault("sigma", {}).setdefault(res, {})[k] = sp
                ds = FCF.dft_static(confs, k, res)
                if ds:
                    print(f"    DFT 直接 ({ds['molecules']} 个分子 × ≥ {ds['frames_min']} 帧)：{k} 的 σ 静态 "
                          f"{1000 * ds['sigma_static_corr_eV']:.0f} meV，动态 {1000 * ds['sigma_dyn_eV']:.0f} meV")
                    data["sigma"][res][k + "_dft"] = ds
                md = f["model"][k]
                if md["kind"] == "none":
                    print(f"    构象项未加入：映射 R² 太低，且没有同一分子多帧的 DFT 静态 σ")
                elif md["kind"] == "combined":
                    print(f"    组合模型：映射 σ {1000 * md['sigma_map_eV']:.0f} meV (分子间斜率 {md['b']:.2f})，映射以外 σ "
                          f"{1000 * md['sigma_rest_eV']:.0f} meV；静态构象 σ {1000 * md['sigma_static_eV']:.0f} meV，自举区间 "
                          f"{1000 * md['sigma_lo_eV']:.0f}–{1000 * md['sigma_hi_eV']:.0f} meV ({md['molecules']} 个分子)")
                    if md["sigma_hi_eV"] - md["sigma_lo_eV"] > CONF_WIDE:
                        print(CONF_WIDE_NOTE)
                elif md["kind"] == "gauss":
                    print(f"    构象项：每个分子取静态偏移 (高斯分布，σ = {1000 * md['sigma_static_eV']:.0f} meV，来自 DFT 直接值；"
                          f"各帧不变)，因为 EHT 能级与 DFT 的相关性弱")
                elif d["R2"] is not None and d["R2"] < CONF_R2_MIN:
                    print("注意：R² = " + f"{d['R2']:.2f}" + CONF_R2_LOW)
        for res in fits:                         # embedded IP / EA (AMS / QuantumPatch-like total site energy)
            for k in ("IP", "EA"):
                ds = FCF.dft_static(confs, k + "_emb", res)
                if ds:
                    print(f"    嵌入 (点电荷) DFT：{k} 的 σ 静态 {1000 * ds['sigma_static_corr_eV']:.0f} meV，"
                          f"动态 {1000 * ds['sigma_dyn_eV']:.0f} meV ({ds['molecules']} 个分子)")
                    data.setdefault("sigma", {}).setdefault(res, {})[k + "_emb_dft"] = ds
                cmp_ = FCF.embed_compare([c for c in confs if c["res"] == res], a.sites, k) if a.sites else None
                if cmp_:
                    print(f"    {k}：嵌入 DFT 与 Mobilis 相加模型 (气相 DFT + site-disorder) 的相关系数 {cmp_['r']:.2f}，"
                          f"σ {1000 * cmp_['sigma_embedded_eV']:.0f} 对 {1000 * cmp_['sigma_model_eV']:.0f} meV "
                          f"(n = {cmp_['n']}，逐帧；嵌入不含极化)")
                    data.setdefault("embed_compare", {}).setdefault(res, {})[k] = cmp_
        if a.sites:
            new = out + "_sites.csv"
            if os.path.abspath(new) == os.path.abspath(a.sites):
                raise SystemExit(CONF_SAME_OUT)
            try:
                n = FCF.apply_to_sites(a.sites, levels, new)
            except ValueError as e:
                raise SystemExit(str(e))
            for st, lab in (("cation", "空穴 (cation)"), ("anion", "电子 (anion)")):
                s0, s1 = FCF.sites_sigma(a.sites, st), FCF.sites_sigma(new, st)
                if s0 is not None:
                    print(f"  {lab}：帧平均位点能 σ {1000 * s0:.0f} → {1000 * s1:.0f} meV (静电 + 构象)")
                    data.setdefault("sites_sigma", {})[st] = [s0, s1]
            print(f"已写出 {new} ({n} 个位点加上构象项；film-kmc 用它，film-lambda 仍用原来的 {a.sites})")
        FCF.plot(out + ".png", confs, fits, levels)
    FCF.write_levels_csv(out + "_conf.csv", levels)
    FCF.write_json(out + ".json", data)
    print(f"已写出 {out}_conf.csv、{out}.json" + (f"、{out}.png" if a.calibrate else ""))


def _print_conf_polarize(info, source):
    """Polarization correction of the conformational term (site-conf --conf-polarize, v2.2)."""
    part = "诱导部分 (嵌入单点已含静电)" if source == "env" else "静电 + 诱导"
    for res, d in info.items():
        for k, x in d.items():
            ref = "构象平均 Δq" if x["ref"] == "mean" else "物种 Δq (与位点 CSV 相同)"
            print(f"  {res} {k}：{x['n']} 个构象 ({x['kind']} 电荷，参照 {ref}；{part})：修正平均 {x['mean_meV']:.0f} meV，"
                  f"构象间 σ {x['sigma_meV']:.0f} meV" + ("" if x["corr_with_conf"] is None else
                                                      f"，与原构象能的相关系数 {x['corr_with_conf']:.2f}"))
            if x.get("static"):
                st = x["static"]
                print(f"    修正后 {k} 的 σ 静态 {1000 * st['sigma_static_corr_eV']:.0f} meV，动态 "
                      f"{1000 * st['sigma_dyn_eV']:.0f} meV")
            if x["kind"] != "ESP":
                print("    注意：输出中没有 ESP 电荷，用的是 Mulliken 电荷 (噪声较大，主要抬高动态部分)；新导出的单点已带 pop=chelpg")


def _print_sampling(res, k, sr):
    """Bootstrap uncertainty of the conformational σ and the number of molecules needed (v2.2)."""
    lab = "静态 σ" if sr["static"] else "σ"
    r2 = "" if sr["R2_lo"] is None else f"；映射 R² 68% 区间 {sr['R2_lo']:.2f}–{sr['R2_hi']:.2f}"
    print(f"  {res} {k} 构象样本：{sr['molecules']} 个分子 / {sr['conformers']} 个构象，{lab} "
          f"{1000 * sr['sigma_eV']:.0f} meV (自举 68% 区间 {1000 * sr['sigma_lo_eV']:.0f}–{1000 * sr['sigma_hi_eV']:.0f}，"
          f"标准误差 {1000 * sr['se_eV']:.0f} meV){r2}")
    if sr.get("proxy_audit",{}).get("flags"):
        print("Precision does not establish representativeness. Check sampling flags before interpreting the width.")
        return
    if sr["molecules_needed"]:
        print(f"    样本不足：标准误差降到 {1000 * sr['target_eV']:.0f} meV 约需 {sr['molecules_needed']} 个分子；"
              f"建议在独立目录按分子随机验证；估计只反映抽样精度")
    else:
        print(f"    仅检查样本内精度，未证明总体代表性：标准误差 ≤ {1000 * sr['target_eV']:.0f} meV")


CAL_QUALITY = {"good": "可靠", "fair": "一般", "poor": "差"}


def _print_calib_advice(lab, ad, n_orb):
    """Quality of the coupling calibration and what to do next (film-couplings --calibrate, v2.1)."""
    if not ad:
        return
    r2 = "—" if ad["R2"] is None else f"{ad['R2']:.2f}"
    print(f"  {lab}校准质量：{CAL_QUALITY[ad['quality']]} (R² {r2}；最小二乘 k = {ad['k']:.2f}，中位数比值 k = {ad['k_median']:.2f})")
    for o in ad["outliers"]:
        print(f"    偏差 > 3 倍的二聚体 pair_{o['pair']:05d}：EHT {o['J_eht_meV']:.2f} meV，DFT {o['J_dft_meV']:.2f} meV "
              f"(校准后 / DFT = {o['ratio']:.2f})")
    if "R2_without_outliers" in ad:
        r2 = ad["R2_without_outliers"]
        print(f"    去掉这些对：k = {ad['k_without_outliers']:.2f}，R² = {'—' if r2 is None else f'{r2:.2f}'}")
    for code in ad["advice"]:
        print("    建议：" + CAL_ADVICE[code].format(n=n_orb + 1))


CAL_ADVICE = {
    "outliers": "拟合由一两个二聚体决定：检查这些对的 DFT 结果 (轨道是否在同一单元上、SCF 是否收敛)；它们的 DFT 值已直接替换",
    "orbitals": "一个前线轨道时拟合差：分子可能有两个弱耦合单元、前线轨道近简并，用 --orbitals {n} 重算近邻对并重新校准",
    "more": "可用的参照对少于 15 个：导出更多二聚体 (--export-dimers … --calib-pairs 30)",
    "uncertain": "校准仍不可靠：耦合的整体比例不确定；被校准的对已用 DFT 值，迁移率请分别用最小二乘 k 与中位数 k 计算并报告范围",
}


def cmd_film_couplings(a):
    full=getattr(a,"full_dft",False)
    if full and (not a.export_dimers or a.engine!="gaussian" or a.max_pairs or a.calibrate or a.pairs or a.pi):
        raise ValueError("--full-dft requires fresh Gaussian --export-dimers without preselection, calibration or pi selection")
    if full and os.path.exists(a.export_dimers):
        raise ValueError("choose a new directory for --full-dft")
    """Transfer integrals of all neighbour pairs of a film over several frames; static and dynamic J disorder."""
    from . import filmcoupling as FC
    from .morphology import read_gro
    species = _parse_species(a.species)
    for r, s in species.items():
        print(f"{r}: {s['name']} ({len(s['symbols'])} 个原子)")
    frames = []
    for g in a.gro:
        fr = read_gro(g)
        frames += fr[-a.frames:] if a.frames else fr
    res = set(a.res) if a.res else None
    if a.pairs:
        recs = FC.read_pairs_csv(a.pairs)
        n_csv = recs[0].get("n_orb", 1) if recs else 1
        if n_csv != a.orbitals and (a.export_dimers or a.calibrate):
            raise SystemExit(CPL_ORB_MISMATCH.format(n_csv=n_csv, n=a.orbitals))
        nmol = [len(_film_mols(fr, species)) for fr in frames]
        info = {"frames": len(frames), "molecules": nmol, "geometry": "(读入)", "cutoff_A": a.cutoff, "warnings": []}
        print(f"读入 {a.pairs}：{len(recs)} 个近邻对")
        if a.export_dimers:                    # cells (z period) and geometry of the run that wrote the CSV
            info["boxes"], info["geometry_report"] = FC.frame_setup(frames, species, _z_period(a.z_period), a.trim_z,
                                                                    a.geometry)
            _print_geometry_report(info["geometry_report"], a.geometry)
    else:
        recs, info = FC.film_couplings(frames, species, res, a.cutoff, a.geometry, a.pi, a.max_pairs,
                                       on_progress=(None if a.quiet else (lambda m: print("  " + m, flush=True))),
                                       z_period=_z_period(a.z_period), trim=a.trim_z, n_orb=a.orbitals)
        _print_z_auto(info.get("z_auto", []))
        if _z_period(a.z_period):
            zl = info["boxes"][0][3][2]
            dz = info["z_interface_dmin_A"]
            print(f"z 方向周期 {zl:.1f} Å；跨周期边界的最短重原子距离 "
                  + ("—" if dz is None else f"{dz:.2f} Å"))
            if dz is not None and dz < 2.5:
                print("注意：叠层交界处原子太近 (< 2.5 Å)，用 --z-period 给出更大的周期，或加大 --trim-z")
        for w in info["warnings"]:
            print(f"注意：{w}")
        _print_geometry_report(info.get("geometry_report", {}), a.geometry)
    if not recs:
        raise SystemExit("没有近邻对 (检查 --cutoff 与 --res)")
    src = "EHT"
    calib = None
    if a.calibrate:
        try:
            ref = FC.read_dimers(a.calibrate, len(recs), a.orbitals)
        except ValueError as e:
            raise SystemExit(str(e))
        calib = FC.calibrate(recs, ref, replace=not a.calib_no_replace)
        src = f"EHT × k (DFT 校准，{max(c['n'] for c in calib.values())} 对)"
        for c, lab in (("hole", "空穴"), ("electron", "电子")):
            d = calib[c]
            r2 = "—" if d["R2"] is None else f"{d['R2']:.3f}"
            print(f"校准 {lab}：k = {d['k']:.3f} (n = {d['n']}，R² = {r2})，|J| 相对误差 "
                  f"{100 * d['rel_err_before']:.0f}% → {100 * d['rel_err_after']:.0f}%")
        advice = FC.calibration_advice(calib, recs, ref, a.orbitals)
        for c, lab in (("hole", "空穴"), ("electron", "电子")):
            _print_calib_advice(lab, advice.get(c), a.orbitals)
        calib["advice"] = advice
    elif a.scale_h is not None or a.scale_e is not None:
        kh = 1.0 if a.scale_h is None else a.scale_h
        ke = 1.0 if a.scale_e is None else a.scale_e
        FC.scale(recs, kh, ke)
        src = f"EHT × k (k_h = {kh:g}，k_e = {ke:g})"
    nf = len({r["frame"] for r in recs})
    zper = any(len(r["image"]) > 2 and r["image"][2] for r in recs)      # from the pairs: also right for --pairs
    print(f"\n{nf} 帧，{len(recs)} 个近邻对 (最短重原子距离 < {info['cutoff_A']:g}"
          + (CPL_XYZ if zper else CPL_XY) + f"{src}")
    if a.pairs and a.export_dimers and bool(_z_period(a.z_period)) != zper:
        raise SystemExit(CPL_Z_MISMATCH)
    if a.orbitals > 1:
        print(CPL_MULTI.format(n=a.orbitals))
    stats, dyn = [], []
    for c, lab in (("hole", "空穴"), ("electron", "电子")):
        st = FC.coupling_stats(recs, c)
        stats.append(st)
        al = st["all"]
        line = (f"  {lab}：rms J = {al['rms_meV']:.1f} meV，|J| 中位数 {al['median_abs_meV']:.2f} meV，"
                f"|J| > 1 meV 的对 {100 * al['frac_above_1meV']:.0f}%")
        print(line)
        if "std_lnJ2" in al:
            t = f"        非对角无序：std(ln J²) = {al['std_lnJ2']:.2f}，GDM Σ = {al['Sigma_GDM']:.2f}"
            if "beta_per_A" in al:
                t += f"；ln|J| 随最短距离衰减 β = {al['beta_per_A']:.2f} Å⁻¹"
            print(t)
        if len(st["types"]) > 1:
            for ty, b in st["types"].items():
                print(f"        {ty:<9s} n = {b['n']:5d}  rms J = {b['rms_meV']:.1f} meV  |J| 中位数 {b['median_abs_meV']:.2f} meV")
        dd = FC.dynamic_disorder(recs, c)
        dyn.append(dd)
        if dd and dd.get("n_pairs"):
            som = dd["median_sigma_over_mean"]
            print(f"        动态无序 ({dd['n_pairs']} 对在全部 {dd['frames']} 帧中都存在，"
                  f"为全部近邻对的 {100 * dd['persistent_frac']:.0f}%)：σ_J/|⟨J⟩| 的中位数 = {('—' if som is None else f'{som:.2f}')}，"
                  f"⟨J⟩²/⟨J²⟩ = {dd['coherence_J2_weighted']:.2f} (按 J² 加权)；"
                  f"速率用 ⟨J²⟩：√⟨J²⟩ = {dd['rms_J_meV']:.1f} meV，√⟨⟨J⟩²⟩ = {dd['rms_meanJ_meV']:.1f} meV")
    co = FC.coordination(recs, info.get("kept") or info["molecules"])
    print(f"  每个分子的近邻 {co['mean']:.1f} ± {co['std']:.1f}，其中空穴 |J| > 1 meV 的 {co['mean_strong']:.1f}；"
          f"没有这样近邻的分子 {100 * co['isolated_frac']:.0f}%")
    out = a.out or "film_couplings"
    if a.export_dimers:
        idx = list(range(len(recs))) if full else FC.pick_calibration(recs, a.calib_pairs)
        adf = a.engine == "adf"
        if adf and a.orbitals > 1:
            raise SystemExit(FC.ADF_MULTI)
        method, basis = (a.level.split("/", 1) if a.level else (("PW91", "TZP") if adf else ("B3LYP", "6-31G(d)")))
        made = FC.export_dimers(a.export_dimers, frames, species, recs, idx, method, basis, a.nproc, a.mem,
                                boxes=info.get("boxes"),
                                qm_res={r for r, g in info.get("geometry_report", {}).items() if g["geometry"] == "qm"},
                                engine=a.engine, adf_style=a.adf_style)
        if full:
            from .reference204 import seal
            seal(a.export_dimers,recs,method,basis,a.orbitals)
            print("Full Gaussian export:",len(made),"pairs. EHT output remains a baseline. Use film-dft-read after all jobs finish.")
        elif adf:
            print(f"已为 {len(made)} 个代表性近邻对 (|J| 从弱到强) 写出 ADF 片段法批处理 ({method}/{basis})：{a.export_dimers}")
            print(f"  在 ADFjobs 中打开 {os.path.join(a.export_dimers, 'batch_adf.run')} 运行 (已完成的步骤跳过，可续算)")
        else:
            print(f"已为 {len(made)} 个代表性近邻对 (|J| 从弱到强) 写出 Gaussian 投影法输入：{a.export_dimers}")
            print(f"  Windows：运行 {os.path.join(a.export_dimers, 'run_all_dimers.bat')} (g16 + formchk，可续算)")
        if not full: print(f"  算完后：film-couplings ... --pairs {out}_pairs.csv --calibrate {a.export_dimers}")
    pcsv = out + "_pairs.csv"
    if a.pairs and os.path.abspath(pcsv) == os.path.abspath(a.pairs):
        pcsv = out + "_calib_pairs.csv"          # never overwrite the uncalibrated input
    FC.write_pairs_csv(pcsv, recs)
    FC.write_json(out + ".json", {"stats": stats, "dynamic": dyn, "coordination": co, "calibration": calib,
                                  "source": src, "info": info, "gro": a.gro})
    FC.plot(out + ".png", recs, stats, dyn)
    print(f"已写出 {pcsv} (各帧近邻对与 J，分子序号与 site-disorder 一致)、{out}.json、{out}.png")


def _film_mols(frame, species):
    from . import filmexc as FE
    return FE.map_film(frame, species)


def _z_period(v):
    """--z-period: none / box / auto / length in Å."""
    v = (v or "none").strip().lower()
    if v in ("none", "box", "auto"):
        return None if v == "none" else v
    return float(v)


def _parse_lam(items):
    """'0.15' (all species) or RES=0.15 ..."""
    if len(items) == 1 and "=" not in items[0]:
        return float(items[0])
    return {k.strip(): float(v) for k, v in (x.split("=", 1) for x in items)}


def _film_cell_area(a, net, what):
    """In-plane cell area of the film network from the site-disorder JSON (SCLC, dilute traps)."""
    import json as _json
    if not net.get("z_periodic"):
        raise SystemExit(f"{what} {FK_ZPER}")
    sj = a.site_json or (a.sites[:-len("_sites.csv")] + ".json" if a.sites.endswith("_sites.csv") else "")
    if not sj or not os.path.exists(sj):
        raise SystemExit(f"{what} {FK_AREA}")
    sjd = _json.load(open(sj, encoding="utf-8"))
    if "boxes" not in sjd:
        raise SystemExit(f"{sj} 不是 site-disorder 的 JSON (没有晶胞信息)：film-couplings 用了同一个 --out 前缀而覆盖了它？"
                         "重算 site-disorder，或给 film-couplings 另一个前缀")
    bx = np.asarray(sjd["boxes"][0], float)
    net["cell_area_A2"] = float(np.linalg.norm(np.cross(bx[0], bx[1])))


FK_ZPER = "需要 z 方向周期的网络：site-disorder 与 film-couplings 都加 --z-period"
FK_AREA = "需要晶胞面积：给出 site-disorder 的 JSON (--site-json)"


def cmd_film_kmc(a):
    """Mobility of a film from computed site energies and couplings: exact zero-field network solution, ablations,
    KMC with field."""
    import json as _json
    from . import filmcoupling as FC
    from . import filmkmc as K
    from . import quality
    qc = quality.begin(a)
    if not quality.valid(a.temperature, True):
        qc.add("INPUT", "temperature_K", a.temperature, True)
        quality.finish(a, qc)
    sites = K.read_sites(a.sites)
    pairs = FC.read_pairs_csv(a.pairs)
    LJ = _json.load(open(a.lambda_json, encoding="utf-8")) if a.lambda_json else None
    from .film_reliability import auto_outer
    LJ = auto_outer(a, LJ)
    if not a.lam and LJ is None:
        raise SystemExit("给出 --lam (内重组能) 或 --lambda-json (film-lambda 的结果)")
    lam_cmd = _parse_lam(a.lam) if a.lam else None
    gas_cmd = _parse_gas(a.gas)
    if (a.trap_fraction or a.trap_conc) and a.trap_depth is None:
        raise SystemExit("--trap-fraction / --trap-conc 需要 --trap-depth (陷阱在态密度中心以下的深度 / eV)")
    if a.trap_fraction and a.trap_conc:
        raise SystemExit("--trap-fraction (显式陷阱格点) 与 --trap-conc (稀陷阱) 只能选一个")
    res_all = sorted({s["res"] for s in sites})
    frames = sorted({s["frame"] for s in sites})
    pf = sorted({p["frame"] for p in pairs})
    if frames != pf:
        print(f"注意：位点 CSV 的帧 {frames} 与近邻对 CSV 的帧 {pf} 不同，只用共同的帧")
        common = sorted(set(frames) & set(pf))
        sites = [s for s in sites if s["frame"] in common]
        pairs = [p for p in pairs if p["frame"] in common]
        frames = common

    def params(car):
        """λ, λ_out, gas-phase levels of one carrier: command line first, then film-lambda JSON."""
        kp = (LJ or {}).get("kmc", {}).get(car, {})
        lam = lam_cmd if lam_cmd is not None else kp.get("lam")
        if lam is None:
            raise SystemExit(KMC_NO_LAM.format(car=car))
        if isinstance(lam, dict):
            miss = [r for r in res_all if r not in lam]
            if miss:
                raise SystemExit(f"缺少重组能 λ：{', '.join(miss)} (--lam RES=值)")
        lo = a.lam_out if a.lam_out is not None else (kp.get("lam_out") if kp.get("lam_out") is not None else 0.0)
        gas = dict(kp.get("gas", {}))
        for r_, d in gas_cmd.items():
            gas.setdefault(r_, {}).update(d)
        if a.rate == "mlj2":
            from .ratemlj2 import merge_split, parse_split
            split = {}                                   # λ2/λ1 of the four-point species in film-lambda, then --lam-split
            for r_, d in ((LJ or {}).get("species") or {}).items():
                x = d.get(car, {}) if isinstance(d, dict) else {}
                l1, l2 = x.get("lambda1_eV"), x.get("lambda2_eV")
                if r_ in res_all and l1 and l2 and l1 > 0 and l2 > 0:
                    split[r_] = l2 / l1
            cmd_split = parse_split(a.lam_split)
            from_json = sorted(set(split) - set(cmd_split))
            split.update(cmd_split)
            if from_json:
                print(f"  {car}: mlj2 λ2/λ1 from --lambda-json: "
                      + ", ".join(f"{r_} {split[r_]:.2f}" for r_ in from_json))
            lam = merge_split(lam, split, res_all, a.hw)
        elif a.lam_split:
            print("[note] --lam-split is used only with --rate mlj2")
        return lam, lo, gas

    def lam_text(lam):
        if not isinstance(lam, dict):
            return f"{lam:g}"
        return "，".join(f"{k} {v:g}" if not isinstance(v, dict) else
                        f"{k} {v['q'] + v.get('cl', 0):.3f} (量子 {v['q']:.3f}，ħω {v.get('hw', a.hw):.3f}；经典 "
                        f"{v.get('cl', 0):.3f})" for k, v in lam.items())
    model = {"mlj": "MLJ", "mlj0": "MLJ (T = 0 形式，不满足细致平衡，仅作对照)",
             "mlj2": "MLJ，各物种中性 / 离子态频率分开 (正反向重组能不同)", "marcus": "Marcus",
             "miller": "Miller–Abrahams"}[a.rate]
    print(f"速率：{model}；T = {a.temperature:g} K；"
          f"帧数 {len(frames)} ({'能量与 J² 按帧平均' if a.frame_mode == 'average' else '逐帧计算'})")
    out = {"rate": a.rate, "hw": a.hw, "T": a.temperature, "carriers": {}, "parameters": {}}
    for car in a.carriers:
        lab = "空穴" if car == "hole" else "电子"
        lam, lam_out, gas = params(car)
        from .film_reliability import audit
        out["parameters"][car] = {"lam": lam, "lam_out": lam_out, "gas": gas,
                                  "audit": audit(a, LJ, car, lam, lam_out)}
        split = isinstance(lam, dict) and any(isinstance(v, dict) for v in lam.values())
        print(f"\n{lab}：λ_int (eV)：{lam_text(lam)}；λ_out = {lam_out:.3f} eV"
              + (f"；ħω = {a.hw:g} eV" if a.rate in ("mlj", "mlj0") and not split else ""))
        if lam_out > LAMBDA_OUT_MAX:
            print(LAMBDA_OUT_BAD)
        if lam_out == 0 and a.rate in ("mlj", "mlj0"):
            print("注意：λ_out = 0 时 MLJ 的经典部分用 0.1 meV 代替 (几乎没有经典热激活)；外重组能 (第 4 步) 算出后用 --lam-out 给出")
        runs = [None] if a.frame_mode == "average" else frames
        rows = []
        for f in runs:
            net = K.build_network(sites, pairs, car, gas, "average" if f is None else "single", f, a.trim)
            if not len(net["i"]):
                raise SystemExit(f"{lab}：没有可用的跳跃 (检查两个 CSV 是否来自同一薄膜与同一 --species)")
            if a.trap_fraction:
                try:
                    net = K.add_trap_sites(net, a.trap_fraction, a.trap_depth, a.trap_width, a.trap_seed)
                except ValueError as e:
                    raise SystemExit(str(e))
            r, edges = K.solve(net, lam, lam_out, a.temperature, a.rate, a.hw)
            r["frame"] = "average" if f is None else f
            r["dropped_pairs"] = net["dropped_pairs"]
            r["trimmed_sites"] = net["trimmed"]
            r["field"] = []
            dirs = ((1, 0, 0), (0, 1, 0)) + (((0, 0, 1),) if net.get("z_periodic") else ())
            v0 = None                               # rates without detailed balance drift without a field
            if a.fields and a.rate not in K.REVERSIBLE:
                v0 = K.drift_velocity(net, *edges, a.temperature)
            for F in a.fields:                      # exact stationary drift along x, y (and z when periodic)
                mm = [K.steady_state_mobility(net, *K.edge_rates(net, lam, lam_out, a.temperature, a.rate, a.hw,
                                                                 tuple(F * np.array(v))), tuple(F * np.array(v)),
                                              T=a.temperature, v0=v0)["mu_field"]
                      for v in dirs]
                fd = {"field_V_cm": F, "mu_x": mm[0], "mu_y": mm[1], "mu": float(np.mean(mm[:2]))}
                if len(mm) == 3:
                    fd["mu_z"] = mm[2]
                r["field"].append(fd)
            if a.temperatures and f is None:          # μ(T) of the frozen film, analysed like experimental data
                r["mu_T"] = K.temperature_scan(net, lam, lam_out, a.temperatures, a.rate, a.hw)
                r["mu_T_fit"] = K.fit_temperature([x["T"] for x in r["mu_T"]], [x["mu_inplane"] for x in r["mu_T"]],
                                                  r["sigma_eV"], [x["n_eff_sites"] for x in r["mu_T"]])
                if net.get("z_periodic"):
                    r["mu_T_fit_zz"] = K.fit_temperature([x["T"] for x in r["mu_T"]], [x["mu_zz"] for x in r["mu_T"]],
                                                         r["sigma_eV"], [x["n_eff_sites"] for x in r["mu_T"]])
            auto_nd = (f is None and not a.nondispersive and not a.no_auto_range and a.rate in K.REVERSIBLE
                       and r["n_eff_sites"] < K.N_EFF_MIN)
            if (a.nondispersive and f is None) or auto_nd:  # large-system limit from raised temperatures
                tg = sorted({a.temperature, *a.temperatures})
                r["nondispersive"] = K.nondispersive_extrapolation(
                    net, lam, lam_out, tg, a.rate, a.hw, tuple(a.nd_temps) if a.nd_temps else K.ND_TEMPS, a.nd_neff)
                r["nondispersive"]["auto"] = bool(auto_nd)
            if f is None:
                r["mu_report"] = K.mobility_report(r, a.temperature)
                if not a.no_error_range:
                    from . import errorrange as ER
                    from .stochnet import lattice_from_pairs
                    r["error_range"] = ER.film(r, net, lattice_from_pairs(sites, pairs), a.temperature,
                                               lambda n_: K.zero_field_mobility(n_, lam, lam_out, a.temperature, a.rate,
                                                                                a.hw)["mu_inplane"])
            if a.kmc:
                r["kmc"] = []
                for F in [0.0] + list(a.fields):
                    Fv = (F, 0.0, 0.0)
                    e2 = K.edge_rates(net, lam, lam_out, a.temperature, a.rate, a.hw, Fv) if F else edges
                    km = K.kmc(net, *e2, a.temperature, a.walkers, a.hops, a.seed, Fv)
                    km["field_V_cm"] = F
                    r["kmc"].append(km)
            if a.tof_thickness and f is None:
                if not net.get("z_periodic"):
                    raise SystemExit("TOF 需要 z 方向周期的网络：site-disorder 与 film-couplings 都加 --z-period")
                from . import filmdevice as FD
                r["tof"] = []
                for L in a.tof_thickness:
                    for F in (a.tof_fields or [1e5]):
                        try:
                            tr = FD.tof(net, L, F, lam, lam_out, a.temperature, a.rate, a.hw, a.tof_depth,
                                        transient_curve=not a.tof_no_transient)
                        except (ValueError, RuntimeError) as e:
                            raise SystemExit(f"{TOF_FAIL}{e}")
                        r["tof"].append(tr)
            if a.trap_conc and f is None:                # dilute traps: trap-limited zero-field mobility
                from . import filmsclc as FS
                _film_cell_area(a, net, "--trap-conc")
                Ns = FS.site_density(net)
                th, ratio = K.trap_factor(net["eps"], a.temperature, a.trap_conc / Ns, a.trap_depth, a.trap_width)
                r["trap_limited"] = {"conc_cm3": a.trap_conc, "site_density_cm3": Ns, "c_t": a.trap_conc / Ns,
                                     "depth_eV": a.trap_depth, "width_eV": a.trap_width, "factor": th,
                                     "Z_trap_over_Z_host": ratio, "mu_inplane": th * r["mu_inplane"]}
                if "mu_zz" in r:
                    r["trap_limited"]["mu_zz"] = th * r["mu_zz"]
            if a.sclc_thickness and f is None:
                from . import filmsclc as FS
                _film_cell_area(a, net, "SCLC")
                V = a.sclc_voltages or list(np.logspace(-1, np.log10(20), 14))
                if not np.isfinite(V).all() or min(V) < 0:
                    raise ValueError("SCLC: finite voltages >= 0 V")
                r["sclc"] = []
                trp = ({"conc_cm3": a.trap_conc, "depth_eV": a.trap_depth, "width_eV": a.trap_width}
                       if a.trap_conc else None)
                fr_ = a.sclc_fracs or None
                if fr_ and max(fr_) >= 1.0:
                    raise SystemExit("--sclc-fracs：占据分数 n/N 必须小于 1")
                for L in a.sclc_thickness:
                    r["sclc"].append(FS.sclc(net, lam, lam_out, a.temperature, L, V, a.eps_r, a.sclc_barrier,
                                             fracs=fr_, model=a.rate, hw=a.hw,
                                             on_progress=(None if not a.verbose else (lambda m_: print("    " + m_))),
                                             traps=trp, rc=a.rc))
            rows.append(r)
        out["carriers"][car] = rows
        mu = np.array([x["mu_inplane"] for x in rows])
        r0 = rows[0]
        print(f"  {r0['sites']} 个位点，{r0['edges']} 个近邻对"
              + (f"，修剪表面 {r0['trimmed_sites']} 个位点" if a.trim else "")
              + (f"；{r0['dropped_pairs']} 对因缺少位点能被略去" if r0["dropped_pairs"] else ""))
        if len(rows) > 1:
            g = float(np.exp(np.mean(np.log(np.maximum(mu, 1e-300)))))
            print(f"  零场迁移率 (面内，精确解)：几何平均 {g:.2e} cm²/Vs，逐帧 {mu.min():.2e} – {mu.max():.2e}")
            out["carriers"][car + "_geomean"] = g
        else:
            print(f"  零场迁移率 (面内，精确解)：μ = {mu[0]:.2e} cm²/Vs "
                  f"(μ_xx {r0['mu_tensor_cm2_Vs'][0][0]:.2e}，μ_yy {r0['mu_tensor_cm2_Vs'][1][1]:.2e})")
        if r0.get("method") == "linear response":
            vd = np.asarray(r0["zero_field_drift_cm_s"], float)
            print(f"  {a.rate} 不满足细致平衡：零场迁移率取定态主方程的线性响应 (±{r0['dF_V_cm']:.0e} V/cm 中心差分)，"
                  f"不是均匀化解；无外场时网络仍有漂移 |v₀| = {np.linalg.norm(vd):.2e} cm/s，有场迁移率已扣除 v₀"
                  + ("；KMC 由扩散系数经 Einstein 关系给出的 μ 对此速率不成立" if a.kmc else ""))
        if r0.get("z_periodic"):
            mz = np.array([x["mu_zz"] for x in rows])
            gz = float(np.exp(np.mean(np.log(np.maximum(mz, 1e-300)))))
            print(f"  垂直膜面 (z 周期)：μ_zz = {gz:.2e} cm²/Vs，μ_zz / μ_面内 = {gz / max(mu.mean(), 1e-300):.2f}"
                  "；各向平均 " + f"{float(np.mean([x['mu_isotropic'] for x in rows])):.2e}")
        print(f"  对照：无能量无序 {r0['mu_no_energy_disorder']:.2e}；能量随机打乱 (同 σ，无空间相关) "
              f"{r0['mu_shuffled']:.2e} ({r0['mu_shuffled_range'][0]:.1e} – {r0['mu_shuffled_range'][1]:.1e})")
        print(f"  σ ({r0['sigma_res']}) = {1000 * r0['sigma_eV']:.0f} meV ({r0['sigma_eV'] / (8.617333262e-5 * a.temperature):.1f} kT)；"
              f"平衡能量 {1000 * r0['eps_eq_eV']:.0f} meV (高斯态密度 −σ²/kT = {1000 * r0['eps_eq_gaussian_eV']:.0f} meV)；"
              f"有效占据位点数 {r0['n_eff_sites']:.0f}")
        if len(r0["occupation_by_res"]) > 1:
            print("  载流子平衡占据：" + "，".join(f"{k} {100 * v:.1f}%" for k, v in r0["occupation_by_res"].items()))
        if r0["n_eff_sites"] < 20:
            print("  注意：平衡占据集中在少数几个深位点 (有限尺寸)，结果取决于这些位点；需要更大的薄膜或更多帧")
        if r0["occupation_largest_cluster"] < 0.9:
            print(f"  注意：最大连通簇只占平衡占据的 {100 * r0['occupation_largest_cluster']:.0f}% (截断或 J 太小，渗流不足)")
        if r0.get("mu_T"):
            zz = "mu_zz" in r0["mu_T"][0]
            print("  μ(T) (零场精确解；薄膜冻结：位点能、J²、λ_out 取 MD 温度的值)：")
            for x in r0["mu_T"]:
                print(f"    T = {x['T']:5.0f} K：μ 面内 {x['mu_inplane']:.2e}" + (f"，μ_zz {x['mu_zz']:.2e}" if zz else "")
                      + f" cm²/Vs；有效占据位点数 {x['n_eff_sites']:.0f}" + ("  (有限尺寸，不参与拟合)" if x["T"] in
                                                                     r0["mu_T_fit"].get("T_excluded_finite_size", []) else ""))
            for key, head in (("mu_T_fit", "    按实验的做法拟合 (面内)：GDM σ = "),
                              ("mu_T_fit_zz", "    按实验的做法拟合 (垂直膜面)：GDM σ = ")):
                ft = r0.get(key)
                if not ft or "sigma_GDM_eV" not in ft:
                    continue
                print(head + f"{1000 * ft['sigma_GDM_eV']:.0f} meV (R² {ft['r2_GDM']:.4f})，"
                      f"相关无序 (CDM) σ = {1000 * ft['sigma_CDM_eV']:.0f} meV；Arrhenius E_a = "
                      f"{1000 * ft['Ea_arrhenius_eV']:.0f} meV (R² {ft['r2_arrhenius']:.4f})"
                      + (f"；三参数 E_a = {1000 * ft['Ea_polaron_eV']:.0f} meV，σ = {1000 * ft['sigma_eff_eV']:.0f} meV"
                         if "Ea_polaron_eV" in ft else "")
                      + f"；计算的态密度宽度 σ = {1000 * r0['sigma_eV']:.0f} meV")
            print("    GDM 系数 (2/3)² 是对 Miller–Abrahams、无相关的高斯无序得到的；有重组能和空间相关时，拟合的 σ 不等于"
                  "态密度宽度。三参数拟合在窄温区内不稳定，只作参考")
            if r0["mu_T_fit"].get("T_excluded_finite_size"):
                print("    低温点的有效占据位点数 < 20：μ 由少数深位点决定 (薄膜太小)，已从拟合中去掉")
        nd = r0.get("nondispersive")
        if nd:
            tmax = max(nd["temps_scanned"])
            if not nd["ok"]:
                print(f"  非色散区外推：到 {tmax:.0f} K，有效占据位点数 ≥ {nd['n_min']:.0f} 的温度不足 3 个，无法外推 "
                      "(σ 太大或薄膜太小；可用 --nd-temps 扩大温度范围)")
            else:
                ti = nd["mu_inplane"]
                print(f"  非色散区外推 (大体系极限；薄膜冻结)：T = {nd['T_fit'][0]:.0f}–{nd['T_fit'][-1]:.0f} K "
                      f"(有效占据位点数 {nd['n_eff_fit'][0]:.0f}–{nd['n_eff_fit'][-1]:.0f}) 拟合 ln μ = a − (2σ/3kT)²："
                      f"σ = {1000 * ti['sigma_GDM_eV']:.0f} meV (R² {ti['r2']:.4f})")
                direct = {f"{x['T']:g}": x for x in r0.get("mu_T", [])}
                direct.setdefault(f"{a.temperature:g}", {"mu_inplane": r0["mu_inplane"], "n_eff_sites": r0["n_eff_sites"],
                                                          **({"mu_zz": r0["mu_zz"]} if "mu_zz" in r0 else {})})
                for t, m_ in ti["mu_extrap"].items():
                    zz = nd.get("mu_zz", {}).get("mu_extrap", {}).get(t)
                    d_ = direct.get(t)
                    print(f"    T = {float(t):5.0f} K：外推 μ 面内 {m_:.2e}" + (f"，μ_zz {zz:.2e}" if zz else "")
                          + " cm²/Vs" + (f"；直接解 {d_['mu_inplane']:.2e} (有效占据位点数 {d_['n_eff_sites']:.0f})"
                                         if d_ else ""))
                if nd["T_fit"][0] > a.temperature + 100:
                    print(f"    注意：外推跨度 {nd['T_fit'][0] - a.temperature:.0f} K (最低拟合温度 {nd['T_fit'][0]:.0f} K，"
                          f"目标 {a.temperature:.0f} K)，依赖 GDM 的 1/T² 形式")
        rep = r0.get("mu_report")
        if rep:
            if nd and nd.get("auto"):
                print(KMC_AUTO_ND)
            if rep["converged"]:
                print(f"  结论：μ = {rep['mu']:.2e} cm²/Vs (有效占据位点数 {rep['n_eff_sites']:.0f}，σ/kT "
                      f"{rep['sigma_kT']:.1f}；尺寸已足够)")
            else:
                print(f"  结论：μ 在 {rep['low']:.2e} – {rep['high']:.2e} cm²/Vs 之间 (直接解 – 非色散外推)"
                      + (f"；μ_zz {rep['low_zz']:.2e} – {rep['high_zz']:.2e}" if "low_zz" in rep else "")
                      + f"；有效占据位点数 {rep['n_eff_sites']:.0f}，σ/kT {rep['sigma_kT']:.1f}：薄膜太小，"
                      "单个数值不收敛，与实验比较时用这个区间" if rep.get("extrapolated") is not None else
                      f"  结论：μ = {rep['mu']:.2e} cm²/Vs，但有效占据位点数只有 {rep['n_eff_sites']:.0f} (σ/kT "
                      f"{rep['sigma_kT']:.1f})，非色散外推也不可用：结果偏低的可能很大，用 film-network 估计大体系极限")
        if r0.get("error_range"):
            from . import errorrange as ER
            ER.show(r0["error_range"], car, bool(a.fields))
        elif not a.no_error_range:
            from ._errorrange_text import msg as _say
            print(_say("frames"))
        if a.trap_fraction:
            print(f"  陷阱格点 (分析选项)：{a.trap_fraction:g} 的分子 (本网络 {int(round(a.trap_fraction * r0['sites']))} 个) "
                  f"在 ⟨ε⟩ − {a.trap_depth:g} eV (宽 {a.trap_width:g} eV)；以上迁移率已包含它们")
        tl = r0.get("trap_limited")
        if tl:
            print(f"  稀陷阱 (分析选项，多重俘获平衡)：{tl['conc_cm3']:.1e} cm⁻³ (每个位点 {tl['c_t']:.1e})，深 "
                  f"{tl['depth_eV']:g} eV (宽 {tl['width_eV']:g} eV)：Z_陷阱/Z_主体 = {tl['Z_trap_over_Z_host']:.2e}，"
                  f"μ × {tl['factor']:.3g} → 面内 {tl['mu_inplane']:.2e} cm²/Vs"
                  + (f"，μ_zz {tl['mu_zz']:.2e}" if "mu_zz" in tl else ""))
        for fd in r0.get("field", []):
            print(f"  F = {fd['field_V_cm']:.1e} V/cm (精确稳态解)：μ = {fd['mu']:.2e} cm²/Vs "
                  f"(沿 x {fd['mu_x']:.2e}，沿 y {fd['mu_y']:.2e}"
                  + (f"；沿 z {fd['mu_z']:.2e}" if "mu_z" in fd else "") + ")")
        if r0.get("tof"):
            print("  TOF (垂直膜面，底部注入、顶部收集；μ = L / F t_tr)：")
            for tr in r0["tof"]:
                f_ = lambda x: "—" if x is None else f"{x:.2e}"  # noqa: E731
                print(f"    L = {tr['thickness_nm']:.0f} nm，F = {tr['field_V_cm']:.1e} V/cm：μ (平均渡越时间) "
                      f"{f_(tr['mu_mean'])}，μ (t½) {f_(tr.get('mu_half'))}，μ (渐近线交点) {f_(tr.get('mu_asym'))} cm²/Vs；"
                      f"σ_t / t̄ = {tr['dispersion']:.2f}")
            fs = sorted({tr["field_V_cm"] for tr in r0["tof"]})
            for L in sorted({tr["thickness_nm"] for tr in r0["tof"]}):
                pts = [(tr["field_V_cm"], tr["mu_mean"]) for tr in r0["tof"] if tr["thickness_nm"] == L and tr["mu_mean"]]
                if len(pts) >= 3:
                    x, y = np.sqrt([p_[0] for p_ in pts]), np.log([p_[1] for p_ in pts])
                    g, c0 = np.polyfit(x, y, 1)
                    print(f"    L = {L:.0f} nm：ln μ = ln μ₀ + γ√F，γ = {g:.2e} (cm/V)^½，μ₀ = {np.exp(c0):.2e} cm²/Vs")
            if len(fs) and any(tr.get("dispersion", 0) > 0.5 for tr in r0["tof"]):
                print("    σ_t / t̄ > 0.5：弥散输运，实验取的渡越时间与提取方法有关 (比较 t½ 与渐近线交点)")
        for sc in r0.get("sclc", []):
            print(f"  SCLC，L = {sc['thickness_nm']:.0f} nm (单载流子器件，欧姆接触：接触费米能级在态密度中心以下 "
                  f"{sc['barrier_eV']:g} eV，n_c = {sc['n_contact_cm3']:.1e} cm⁻³；ε_r = {sc['eps_r']:g}；位点密度 "
                  f"{sc['site_density_cm3']:.2e} cm⁻³)：")
            tab = np.array(sc["mu_table"])
            print("    μ(F, n) (cm²/Vs)，行 n/N = " + "、".join(f"{x:.0e}" for x in sc["fracs"]) + "；列 F = "
                  + "、".join(f"{x:.0e}" for x in sc["fields_V_cm"]) + " V/cm")
            for fr_, row in zip(sc["fracs"], tab):
                print(f"      {fr_:7.0e}  " + "  ".join(f"{x:.2e}" for x in row))
            mg = sc.get("mu_MG")
            print("    按实验方法提取：Mott–Gurney μ = " + ("—" if mg is None else f"{mg:.2e} cm²/Vs (斜率 ≈ 2 的区间)")
                  + (f"；Murgatroyd μ₀ = {sc['mu0_Murgatroyd']:.2e} cm²/Vs，γ = {sc['gamma_Murgatroyd']:.2e} (cm/V)^½"
                     if "mu0_Murgatroyd" in sc else ""))
            if sc.get("traps"):
                t_ = sc["traps"]
                print(f"    含稀陷阱 {t_['conc_cm3']:.1e} cm⁻³ (深 {t_['depth_eV']:g} eV)：陷阱电荷进入泊松方程；单能级陷阱的 "
                      f"Lampert V_TFL ≈ {t_['V_TFL_V']:.2g} V (参考)")
            if sc.get("with_rc"):
                w_ = sc["with_rc"]
                print(f"    串联接触电阻 R_c = {sc['rc_ohm_cm2']:g} Ω cm²，按外加电压 V + J·R_c 提取：Mott–Gurney μ = "
                      + ("—" if w_.get("mu_MG") is None else f"{w_['mu_MG']:.2e} cm²/Vs")
                      + (f"；Murgatroyd μ₀ = {w_['mu0_Murgatroyd']:.2e}" if "mu0_Murgatroyd" in w_ else ""))
            print("    注意：欧姆接触注入的载流子扩散使 Mott–Gurney 拟合偏高 (常数 μ 时约 10–30%)；ε_r 与接触势垒是假设值")
        if r0.get("kmc") and r0["n_eff_sites"] < 20:
            print("  KMC 检查：平衡占据只在少数位点上，少数几次逃逸决定统计，KMC 误差被低估；以精确解为准")
        for km in r0.get("kmc", []):
            if km["field_V_cm"]:
                fd = next(x for x in r0["field"] if x["field_V_cm"] == km["field_V_cm"])
                print(f"  KMC 检查，F = {km['field_V_cm']:.1e} V/cm (沿 x)：μ = {km['mu_field']:.2e} ± {km['mu_err']:.1e} "
                      f"(精确 {fd['mu_x']:.2e})")
            else:
                print(f"  KMC 检查，零场 (MSD 斜率)：μ = {km['mu_inplane']:.2e} ± {km['mu_err']:.1e} cm²/Vs "
                      f"(精确 {r0['mu_inplane']:.2e})")
    qc.data["parameters"]["effective"] = quality.clean(out["parameters"])
    quality.finish(a, qc, out)
    o = a.out or "film_kmc"
    K.write_json(o + ".json", out)
    scs = [(car, sc) for car in a.carriers for sc in out["carriers"][car][0].get("sclc", [])]
    if scs:
        from . import filmsclc as FS
        p1, p2 = FS.write_mu_density(scs, o + "_mu_n.csv")
        print(f"已写出 {p1} (μ 随载流子密度 n 与电场 F 的表，含 Einstein 增强因子 g(n))"
              + (f"、{p2} (最高电压下器件内的 n(x)、F(x)、μ(x))" if p2 else ""))
        print("  μ(n) 来自含位点排斥的平均场主方程：不含载流子间库仑作用、掺杂离子带来的额外无序与态密度展宽；"
              "n/N 超过约 0.05 (重掺杂 10²⁰–10²¹ cm⁻³) 时只作趋势参考")
        import matplotlib
        matplotlib.use("Agg")
        import matplotlib.pyplot as plt
        fig, ax = plt.subplots(figsize=(4.2, 3.2))
        for car, sc in scs:
            V_, J_ = np.array(sc["voltages"]), np.array(sc["J_A_cm2"])
            ax.loglog(V_, J_, "o-", ms=3, label=f"{car} {sc['thickness_nm']:.0f} nm")
            if sc.get("mu_MG"):
                Lc = sc["thickness_nm"] * 1e-7
                ax.loglog(V_, 9 / 8 * sc["eps_r"] * 8.8541878128e-14 * sc["mu_MG"] * V_ ** 2 / Lc ** 3, ":",
                          lw=0.8, color="0.4")
        ax.set_xlabel("V / V")
        ax.set_ylabel("J / A cm⁻²")
        ax.legend(frameon=False, fontsize=6)
        fig.tight_layout()
        fig.savefig(o + "_sclc.png", dpi=200)
        plt.close(fig)
        print(f"已写出 {o}_sclc.png (J–V；点线：Mott–Gurney 拟合)")
    mts = [(car, out["carriers"][car][0]) for car in a.carriers if out["carriers"][car][0].get("mu_T")]
    if mts:
        import matplotlib
        matplotlib.use("Agg")
        import matplotlib.pyplot as plt
        fig, ax = plt.subplots(figsize=(4.2, 3.2))
        for car, r_ in mts:
            T_ = np.array([x["T"] for x in r_["mu_T"]])
            m_ = np.array([x["mu_inplane"] for x in r_["mu_T"]])
            x_ = (1000 / T_) ** 2
            ex = np.isin(T_, r_["mu_T_fit"].get("T_excluded_finite_size", []))
            ln = ax.semilogy(x_[~ex], m_[~ex], "o", ms=4, label=f"{car}")[0]
            if ex.any():
                ax.semilogy(x_[ex], m_[ex], "o", ms=4, mfc="none", color=ln.get_color())
            ft = r_["mu_T_fit"]
            if "sigma_GDM_eV" in ft:
                xx = np.linspace(x_.min(), x_.max(), 50)
                ax.semilogy(xx, ft["mu_inf_GDM"] * np.exp(-(2 * ft["sigma_GDM_eV"] / 3 / (8.617333262e-5 * 1000)) ** 2
                                                          * xx), "-", lw=0.8, color=ln.get_color())
        ax.set_xlabel("(1000 / T)² / K⁻²")
        ax.set_ylabel("μ / cm² V⁻¹ s⁻¹")
        ax.legend(frameon=False, fontsize=6)
        fig.tight_layout()
        fig.savefig(o + "_muT.png", dpi=200)
        plt.close(fig)
        print(f"已写出 {o}_muT.png (ln μ 对 1/T²；实线：GDM 拟合；空心点：有限尺寸，未参与拟合)")
    tofs = [(car, tr) for car in a.carriers for tr in out["carriers"][car][0].get("tof", []) if tr.get("times_s")]
    if tofs:
        import matplotlib
        matplotlib.use("Agg")
        import matplotlib.pyplot as plt
        fig, ax = plt.subplots(figsize=(4.2, 3.2))
        for car, tr in tofs:
            t_ = np.array(tr["times_s"])
            I_ = np.array(tr["current"])
            ok = I_ > 1e-3 * I_.max()
            ax.loglog(t_[ok], I_[ok] / I_.max(), label=f"{car} {tr['thickness_nm']:.0f} nm, {tr['field_V_cm']:.0e} V/cm")
            for key, ls in (("t_half_s", ":"), ("t_asym_s", "--")):
                if tr.get(key):
                    ax.axvline(tr[key], ls=ls, lw=0.6, color="0.5")
        ax.set_xlabel("t / s")
        ax.set_ylabel("I / I_max")
        ax.legend(frameon=False, fontsize=6)
        fig.tight_layout()
        fig.savefig(o + "_tof.png", dpi=200)
        plt.close(fig)
        print(f"已写出 {o}_tof.png (瞬态光电流；虚线：渐近线交点，点线：t½)")
    print(f"已写出 {o}.json")
    print("说明：面内 (x、y 周期) 迁移率；单个载流子、无库仑相互作用。垂直膜面 (z) 与 TOF / SCLC 对应的提取是第 6 步。")


def cmd_film_lambda(a):
    """Reorganization energies for film-kmc: internal per species (batch folders), outer from the MD frames."""
    from . import filmcoupling as FC
    from . import filmkmc as K
    from . import filmlambda as FL
    spec = {}
    for it in a.species:
        r_, path = it.split("=", 1)
        spec[r_.strip()] = path.strip()
    res_l = {}
    print(f"内重组能 (eV)；MLJ 拆分：频率 > {a.cutoff_cm:g} cm⁻¹ 的模式合并为一个量子模式，其余按经典处理")
    for r_, folder in spec.items():
        if not os.path.isdir(folder):
            raise SystemExit(f"{folder}：不是文件夹 (需要批处理文件夹：01、04、05，可选 08–11)")
        d = FL.species_lambda(folder, None, a.cutoff_cm)
        res_l[r_] = d
        for car, lab in (("hole", "空穴"), ("electron", "电子")):
            x = d[car]
            if "lambda_eV" not in x:
                print(f"  {r_} {lab}：—  ({'；'.join(x['notes'])})")
                continue
            meth = "四点法" if x["method"] == "four-point" else "简谐"
            line = (f"  {r_} {lab}：λ = {x['lambda_eV']:.3f} ({meth}；λ1 {x['lambda1_eV']:.3f}，λ2 {x['lambda2_eV']:.3f})")
            if "lambda_harmonic_eV" in x and x["method"] == "four-point":
                line += f"，简谐 {x['lambda_harmonic_eV']:.3f}"
            if "hw_eV" in x:
                line += (f"；量子 {x['q_eV']:.3f} (ħω_eff {x['hw_eV']:.3f} eV)，经典 {x['cl_eV']:.3f} "
                         f"({100 * x['f_classical']:.0f}%)")
            key = "IP_a_eV" if car == "hole" else "EA_a_eV"
            if key in x:
                line += f"；气相绝热 {'IP' if car == 'hole' else 'EA'} {x[key]:.2f} eV"
            print(line)
            for n in x["notes"]:
                print(f"      {n}")
    outer = {}
    if a.sites and a.pairs:
        sites = K.read_sites(a.sites)
        pairs = FC.read_pairs_csv(a.pairs)
        nf = len({s["frame"] for s in sites})
        print(f"\n外重组能：{nf} 帧中能隙 ΔE_ij = E_j − E_i 的涨落，λ_out = ⟨δΔE²⟩/2kT (T = {a.temperature:g} K)")
        if nf < 10:
            print(f"注意：只有 {nf} 帧，方差的相对误差约 {100 * np.sqrt(2 / max(nf - 1, 1)):.0f}%；建议 ≥ 20 帧 (平衡 MD)")
        for car, lab in (("hole", "空穴"), ("electron", "电子")):
            o, v = FL.lambda_out_fluctuation(sites, pairs, car, a.temperature, a.min_frames)
            if not o.get("n_pairs"):
                print(f"  {lab}：没有在 ≥ {a.min_frames} 帧中都有能量的近邻对")
                continue
            outer[car] = o
            print(f"  {lab}：λ_out 中位数 {o['median_eV']:.3f} eV (四分位 {o['q25_eV']:.3f} – {o['q75_eV']:.3f}，"
                  f"{o['n_pairs']} 对)；按对类型：" + "，".join(f"{t} {x:.3f}" for t, x in o["types"].items()))
            if "sigma_dyn_eV" in o:
                print(f"        位点能动态涨落 σ_dyn = {1000 * o['sigma_dyn_eV']:.0f} meV；"
                      f"若相邻位点不相关 λ_out ≈ {o['uncorrelated_estimate_eV']:.3f} eV")
        print("  这些帧应是平衡 MD 的快照；刚性分子的位点能用 site-disorder --geometry qm / auto 计算 (不重复计入分子内振动)")
        bad = [lab for car, lab in (("hole", "空穴"), ("electron", "电子"))
               if car in outer and (outer[car]["median_eV"] > LAMBDA_OUT_MAX or outer[car].get("sigma_dyn_eV", 0) > 0.3)]
        if bad:
            print(LAMBDA_OUT_BAD)
    two = None
    if a.charged_sites:
        if not a.sites or a.charged_mol is None:
            raise SystemExit("--charged-sites 需要 --sites (中性 MD 的位点能) 与 --charged-mol (带电分子的编号)")
        sites_n = K.read_sites(a.sites)
        sites_c = K.read_sites(a.charged_sites)
        try:
            two, rows2 = FL.lambda_out_two_ensembles(sites_n, sites_c, a.charged_mol, a.charged_carrier, a.temperature,
                                                     a.shell, min(a.min_frames, 3))
        except ValueError as e:
            raise SystemExit(str(e))
        lab = "空穴" if a.charged_carrier == "hole" else "电子"
        print(f"\n双系综外重组能 ({lab}，带电分子 {a.charged_mol}，{two.get('frames_charged', 0)} 个带电帧)："
              f"λ_2ens = ⟨ΔE⟩_带电 − ⟨ΔE⟩_中性，与线性响应 λ_LR = ⟨δΔE²⟩_中性/2kT 比较")
        if not two["n_pairs"]:
            print(f"  {a.shell:g} Å 内没有在两组帧中都有能量的近邻")
        else:
            print(f"  {two['n_pairs']} 个近邻 (质心 < {a.shell:g} Å)：λ_2ens 中位数 {two['lambda_2ens_median_eV']:.3f} eV，"
                  f"λ_LR {two['lambda_LR_median_eV']:.3f} eV (带电系综中的涨落给出 {two['lambda_LR_charged_median_eV']:.3f} eV)，"
                  f"比值 {two['ratio_2ens_over_LR']:.2f}")
            print(f"  第一壳层质心距离变化 (带电 − 中性)：{two['shell_distance_change_A']:+.3f} Å")
            for r in sorted(rows2, key=lambda r: r["d_charged_A"])[:8]:
                print(f"    j = {r['j']:<5d} {r['res_j']:<5s} d {r['d_neutral_A']:.2f} → {r['d_charged_A']:.2f} Å  "
                      f"λ_2ens {r['lambda_2ens_eV']:.3f}  λ_LR {r['lambda_LR_eV']:.3f} eV")
            if two["lambda_2ens_median_eV"] < 0:
                print("  λ_2ens < 0：带电帧中环境没有稳定电荷，检查 --charged-mol 的编号与带电 MD 的设置")
            elif two["nonlinear"]:
                print("  两者相差 20% 以上：环境的响应不是线性的 (如带电分子周围第一壳层的收缩)，"
                      "film-kmc 的 λ_out 建议取 λ_2ens 或两者的范围")
            else:
                print("  两者在 20% 以内：线性响应成立，中性 MD 得到的 λ_out 可用")
        two["pairs"] = rows2
    kp = {car: FL.kmc_parameters(res_l, outer, car) for car in ("hole", "electron")}
    o = a.out or "film_lambda"
    FL.write_json(o + ".json", {"species": res_l, "outer": outer, "kmc": kp, "cutoff_cm": a.cutoff_cm,
                                "temperature": a.temperature, **({"two_ensemble": two} if two else {})})
    print(f"已写出 {o}.json (film-kmc --lambda-json {o}.json)")


# experimental-condition presets of film-workflow: (option, value); options given explicitly take precedence
FILM_PRESETS = {
    "tof-typical": [("tof_thickness", [1000.0, 3000.0]), ("tof_fields", [1e5, 3e5, 1e6])],
    "sclc-oled": [("sclc_thickness", [100.0, 200.0]), ("eps_r", 3.0), ("sclc_barrier", 0.2)],
}
FILM_PRESET_DEFAULTS = {"eps_r": 3.0, "sclc_barrier": 0.2}


def apply_film_presets(a):
    """Fill the options of the presets that were not given; returns [(preset, option, value, used)]."""
    log = []
    for name in (a.preset or []):
        for opt, val in FILM_PRESETS[name]:
            cur = getattr(a, opt, None)
            used = cur in (None, [])
            if used:
                setattr(a, opt, val)
            log.append((name, opt, val if used else cur, used))
    for opt, val in FILM_PRESET_DEFAULTS.items():
        if getattr(a, opt, None) is None:
            setattr(a, opt, val)
    if a.preset and a.z_period == "none":
        a.z_period = "auto"
        log.append(("", "z_period", "auto", True))
    return log


def cmd_film_workflow(a):
    """Write run_film.bat: site-disorder → film-couplings → film-lambda → film-kmc for one film (GBK, CRLF)."""
    import shlex
    for name, opt, val, used in apply_film_presets(a):
        v = " ".join(f"{x:g}" for x in val) if isinstance(val, list) else (f"{val:g}" if isinstance(val, float) else val)
        print(f"  预设 {name}：--{opt.replace('_', '-')} {v}" + ("" if used else " (命令行给出，覆盖预设)")
              if name else f"  TOF / SCLC 需要 z 方向周期：--z-period {v}")
    if a.preset:
        print("  预设值是常见实验条件的假设 (典型 TOF 样品 1–10 μm，此处取 1 与 3 μm 以控制计算量；OLED 传输层 100–200 nm，"
              "ε_r = 3.0，接触势垒 0.2 eV)，请按所对照的实验修改")
    os.makedirs(a.outdir, exist_ok=True)
    q = lambda s: '"' + s + '"' if (" " in s and not s.startswith('"')) else s  # noqa: E731
    gro = " ".join(q(g) for g in a.gro)
    sp = " ".join(q(s) for s in a.species)
    lam_sp = " ".join(q(s) for s in (a.lambda_species or a.species))
    z = f" --z-period {a.z_period}" + (f" --trim-z {a.trim_z:g}" if a.trim_z else "") if a.z_period != "none" else ""
    fr = f" --frames {a.frames}" if a.frames else ""
    gas = (" --gas " + " ".join(a.gas)) if a.gas else ""
    o = a.prefix
    ksites = f"{o}_conf_sites.csv" if a.conf_dir else f"{o}_sites.csv"
    kmc = [f"--sites {ksites}", f"--pairs {o}_cpl_pairs.csv", f"--lambda-json {o}_lambda.json", f"--rate {a.rate}",
           ("--lam-split " + " ".join(a.lam_split)) if a.rate == "mlj2" and a.lam_split else "",
           f"--fields {' '.join(f'{x:g}' for x in a.fields)}" if a.fields else ""]
    if a.tof_thickness:
        kmc.append("--tof-thickness " + " ".join(f"{x:g}" for x in a.tof_thickness))
        if a.tof_fields:
            kmc.append("--tof-fields " + " ".join(f"{x:g}" for x in a.tof_fields))
    if a.sclc_thickness:
        kmc.append("--sclc-thickness " + " ".join(f"{x:g}" for x in a.sclc_thickness) + f" --eps-r {a.eps_r:g}"
                   + f" --sclc-barrier {a.sclc_barrier:g}")
    kmc_args = " ".join(x for x in kmc if x) + gas + f" --out {o}_kmc"
    if (a.tof_thickness or a.sclc_thickness) and a.z_period == "none":
        raise SystemExit("TOF / SCLC 需要 z 方向周期：给出 --z-period (box、auto 或周期长度)")
    py = a.python
    orb = f" --orbitals {a.orbitals}" if a.orbitals > 1 else ""
    cal = f" --calibrate {q(a.calib_dir)}" if a.calib_dir else ""
    steps = [
        ("能量无序 site-disorder", f"{o}_sites.csv",
         f"{py} -m mobility_tool site-disorder --gro {gro} --species {sp} --geometry auto --radius {a.radius:g} "
         f"--r-dd {a.r_dd:g}{fr}{z} --jobs {a.jobs} --quiet --out {o}"),
        # own prefix: film-couplings writes <out>.json too, which must not replace the site-disorder JSON (cell size)
        ("近邻转移积分 film-couplings", f"{o}_cpl_pairs.csv",
         f"{py} -m mobility_tool film-couplings --gro {gro} --species {sp}{fr}{z}{orb}{cal} --quiet --out {o}_cpl"),
        ("重组能 film-lambda", f"{o}_lambda.json",
         f"{py} -m mobility_tool film-lambda --species {lam_sp} --sites {o}_sites.csv --pairs {o}_cpl_pairs.csv "
         f"--temperature {a.temperature:g} --out {o}_lambda"),
        ("迁移率 film-kmc", f"{o}_kmc.json",
         f"{py} -m mobility_tool film-kmc {kmc_args} --temperature {a.temperature:g}"),
    ]
    if a.conf_dir:                         # λ_out keeps the electrostatic sites; film-kmc gets the conformational term
        steps.insert(3, ("构象能级无序 site-conf", f"{o}_conf_sites.csv",
                         f"{py} -m mobility_tool site-conf --gro {gro} --species {sp}{fr} --calibrate {q(a.conf_dir)} "
                         f"--sites {o}_sites.csv --conf-model {a.conf_model} --quiet --out {o}_conf"))
    if a.experiment:
        if not a.thickness or not (a.voltages or a.fields):
            raise SystemExit("--experiment 需要 --thickness (nm) 和 --voltages (V) 或 --fields (V/cm)")
        cond = ("--voltages " + " ".join(f"{x:g}" for x in a.voltages) if a.voltages
                else "--fields " + " ".join(f"{x:g}" for x in a.fields))
        split = " --lam-split " + " ".join(a.lam_split) if a.rate == "mlj2" and a.lam_split else ""
        steps.append(("实验条件下的迁移率 film-network", f"{o}_exp_network.json",
                      f"{py} -m mobility_tool film-network --sites {ksites} --pairs {o}_cpl_pairs.csv --lambda-json "
                      f"{o}_lambda.json --rate {a.rate}{split}{gas} --temperature {a.temperature:g} --no-ablation "
                      f"--experiment {a.experiment} --thickness {a.thickness:g} --eps-r {a.eps_r:g} {cond} "
                      f"--carriers hole electron --out {o}_exp_network"))
    steps = [(f"{k + 1}/{len(steps)} {t}", r_, l_) for k, (t, r_, l_) in enumerate(steps)]
    L = ["@echo off", "chcp 936 >nul", "setlocal",
         "rem 薄膜输运一键流程 (Mobilis film-workflow 生成)：能量无序 → 转移积分 → 重组能 → 迁移率",
         "rem 已有结果的步骤自动跳过；要重算某一步，删掉它的结果文件。日志写入 film_workflow.log",
         "cd /d %~dp0",
         f'set "PYTHONPATH={a.mobilis_dir};%PYTHONPATH%"' if a.mobilis_dir else "rem (Mobilis 已安装，不需要 PYTHONPATH)",
         ""]
    for title, res, line in steps:
        # inside "if ( … )" blocks a ")" in echoed text would close the block: titles have no parentheses
        assert "(" not in title and ")" not in title
        L += [f'if exist "{res}" (', f"  echo 跳过 {title}：已有 {res}", ") else (",
              f"  echo 开始 {title}", f"  echo [%date% %time%] {title} >> film_workflow.log",
              f"  {line} >> film_workflow.log 2>&1",
              "  if errorlevel 1 (", f"    echo 失败：{title}，见 film_workflow.log", "    pause", "    exit /b 1", "  )",
              ")", ""]
    L += ["echo 全部完成。结果：" + f"{o}_kmc.json" + (f"、{o}_kmc_tof.png" if a.tof_thickness else "")
          + (f"、{o}_kmc_sclc.png" if a.sclc_thickness else ""), "pause" if not a.nopause else "rem", ""]
    path = os.path.join(a.outdir, "run_film.bat")
    txt = "\r\n".join(L)
    txt.encode("gbk")                                            # every character must exist in GBK
    with open(path, "wb") as fh:
        fh.write(txt.encode("gbk"))
    print(f"已写出 {path}")
    for title, res, line in steps:
        print(f"  {title} → {res}")
    print("把 .gro 与各分子的批处理文件夹放在 run_film.bat 所在目录，或在 --gro、--species 中写绝对路径；然后双击运行。")


def _film_sites_plot(recs, sm, path):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from . import filmexc as FE
    sts = [st for st in FE.STATES if any(st in r for r in recs)]
    if not sts:
        return
    fig, axs = plt.subplots(1, len(sts), figsize=(3.0 * len(sts), 2.6), squeeze=False)
    cols = ["#3C5DA8", "#C8423B", "#4E9F6E", "#D4A23A", "#7B5EA7"]
    for ax, st in zip(axs[0], sts):
        for k, res in enumerate(sm):
            v = [r[st] for r in recs if r["res"] == res and st in r]
            if v:
                ax.hist(v, bins=12, alpha=0.6, color=cols[k % len(cols)], label=f"{res} (σ {1000 * np.std(v):.0f} meV)")
        ax.set_title(st, fontsize=9)
        ax.set_xlabel("ΔE (eV)")
        ax.legend(frameon=False, fontsize=6)
    fig.tight_layout()
    fig.savefig(path, dpi=250, facecolor="white")
    plt.close(fig)


def cmd_film_exciton(a):
    """Exciton hopping between the emitters of a doped film: Förster (S1) and Dexter (T1) couplings, KMC diffusion,
    diffusion lengths and the diffusion-limited annihilation constants."""
    import json as _json
    from . import filmexc as FE
    from .morphology import read_gro
    species = _parse_species(a.species)
    sp = species[a.guest]
    mu = None
    if a.mu_s1:
        if os.path.exists(a.mu_s1):
            from .morphology import kabsch_batch
            from .orientation import read_tdm_log
            s_, X_, mu_, f_ = read_tdm_log(a.mu_s1)
            if list(s_) != list(sp["symbols"]):
                raise SystemExit(f"{a.mu_s1}: 原子顺序与 {sp['name']} 不同")
            Rm, _, rmsd = kabsch_batch(np.asarray(sp["Y"])[None], np.asarray(X_, float))
            mu = Rm[0] @ np.asarray(mu_, float)
            print(f"S1 跃迁偶极 |μ| = {np.linalg.norm(mu):.2f} a.u. (f = {f_:.3f})，转到参考结构 (叠合 RMSD {rmsd[0]:.2f} Å)")
        else:
            mu = np.array([float(x) for x in a.mu_s1.split(",")])
    sites = {}
    if a.sites:
        js = _json.load(open(a.sites, encoding="utf-8"))
        for r in js["records"]:
            if r["res"] == a.guest:
                sites.setdefault(r["frame"], {})[r["mol"]] = {k: r[k] for k in ("S1", "T1") if k in r}
    frames = []
    for g in a.gro:
        fr = read_gro(g)
        frames += fr[-a.frames:] if a.frames else fr
    res = {"S1": [], "T1": []}
    for f, fr in enumerate(frames):
        net = FE.emitter_network(fr, species, a.guest, sites.get(f), mu, a.r_forster, a.r_dexter, a.n_refr, a.de_ct,
                                 a.lam_s, a.lam_t, a.temp)
        if not net["n"]:
            continue
        nS = len(net["edges_S"])
        nT = len(net["edges_T"])
        kS = FE.kmc_diffusion(net["n"], net["edges_S"], walkers=a.walkers) if nS else {"D_cm2_s": 0.0,
                                                                                       "isolated_fraction": 1.0}
        kT = FE.kmc_diffusion(net["n"], net["edges_T"], walkers=a.walkers) if nT else {"D_cm2_s": 0.0,
                                                                                       "isolated_fraction": 1.0}
        VT = [abs(e[3]) for e in net["edges_T"]]
        print(f"帧 {f + 1}: {net['n']} 个发光分子；S1 对 {nS}，T1 (Dexter, ≤ {a.r_dexter:g} Å) 对 {nT}"
              + (f"，|V_T| 中位数 {1e3 * np.median(VT):.3g} meV" if VT else ""))
        res["S1"].append(kS)
        res["T1"].append(kT)
    out = {}
    for st, tau, lab in (("S1", a.tau_s * 1e-9, "单重态"), ("T1", a.tau_t * 1e-6, "三重态")):
        if not res[st]:
            continue
        D = float(np.mean([x["D_cm2_s"] for x in res[st]]))
        iso = float(np.mean([x["isolated_fraction"] for x in res[st]]))
        L = float(np.sqrt(D * tau)) * 1e7 if tau > 0 else float("nan")
        k = FE.annihilation_constant(D, a.capture)
        out[st] = {"D_cm2_s": D, "isolated_fraction": iso, "L_D_nm": L, "k_annih_cm3_s": k, "tau_s": tau}
        print(f"{lab}：D = {D:.2e} cm² s⁻¹，孤立分子 {100 * iso:.0f}%，L_D = √(Dτ) = {L:.2f} nm "
              f"(τ = {tau:.2e} s)，扩散控制湮灭 k = 8πDa = {k:.2e} cm³ s⁻¹ (a = {a.capture:g} nm)")
    if "T1" in out:
        print(f"  rolloff 可用：--ktt {out['T1']['k_annih_cm3_s']:.2e} (只含发光分子之间的 Dexter 跳跃；主体介导和 "
              "Förster 型湮灭未计入)")
    FE.write_json((a.out or "film_exciton") + ".json", {"results": out, "guest": a.guest, "gro": a.gro})
    print(f"已写出 {(a.out or 'film_exciton')}.json")


def cmd_inline_geom(a):
    """Inputs that read a chk (%oldchk + geom=check) rewritten with the geometry from the source output / fchk."""
    from . import chkfree as CF
    if a.source and len(a.inputs) > 1:
        raise SystemExit("--source 只能配一个输入文件")
    n = 0
    for path in a.inputs:
        out = None
        if a.outdir:
            os.makedirs(a.outdir, exist_ok=True)
            out = os.path.join(a.outdir, os.path.basename(path))
        elif not a.in_place:
            b, e = os.path.splitext(path)
            out = b + "_nochk" + e
        try:
            f, rep = CF.inline_geometry(path, out, a.source or None, a.calcfc)
        except ValueError as e:
            print(f"{os.path.basename(path)}：{e}")
            continue
        if f is None:
            print(f"{os.path.basename(path)}：不读 chk，跳过")
            continue
        n += 1
        print(f"{os.path.basename(path)} → {f}：结构取自 {os.path.basename(rep['source'])} ({rep['natoms']} 个原子，"
              f"{rep['newline']})")
        print(f"  {rep['route']}")
        for x in rep["notes"]:
            print(f"  · {x}")
        for w in rep["warnings"]:
            print(f"  [警告] {w}")
    print(f"共写出 {n} 个不需要 chk 的输入")


def cmd_reopt_gen(a):
    """Re-optimization inputs displaced along the imaginary modes of Gaussian opt+freq outputs."""
    from . import reopt as RO
    for path in a.outputs:
        try:
            f, rep = RO.write_reopt(path, None if not a.outdir else None, a.amp, -1.0 if a.reverse else 1.0,
                                    "calcfc" if a.calcfc else "readfc", a.nproc, a.mem)
        except ValueError as e:
            print(f"{path}：{e}")
            continue
        if a.outdir and f:
            os.makedirs(a.outdir, exist_ok=True)
            dst = os.path.join(a.outdir, os.path.basename(f))
            os.replace(f, dst)
            f = dst
        name = os.path.basename(path)
        if rep["kind"] == "minimum":
            print(f"{name}：没有虚频 (最低 {rep['freqs'][0]:.1f} cm⁻¹，点群 {rep['point_group']})，不需要重算")
            continue
        fs = "、".join(f"{v:.1f} ({s_})" for v, s_ in zip(rep["imag"], rep["imag_symmetry"]))
        print(f"{name}：{len(rep['imag'])} 个虚频 {fs} cm⁻¹，点群 {rep['point_group']}")
        if rep["kind"] == "symmetric saddle":
            print("  对称鞍点：优化保持了点群对称性，虚频模式破坏这一对称性 (常见于晶体中位于对称中心的分子)。"
                  "已加 nosymm；用这个结构的后续作业 (离子 04/05、单点 08–12、电荷 17–21，或从它起算的 S1/T1) 也要用新结构重算")
        else:
            print("  平坦模式：默认收敛标准下软扭转没有优化到底；只需重优化这一个结构")
        print(f"  已写出 {f}：{rep['route']}")
        if rep.get("oldchk"):
            print(f"  需要与 {rep['oldchk']} 在同一目录 (只有 fchk 时先 unfchk；chk 已删除时用 --calcfc)")


def cmd_batch1_gen(a):
    from . import bench as BN
    tags = {"S0": "01_S0_optfreq", "S1": "02_S1_optfreq", "T1": "03_T1_optfreq", "CATION": "04_cation_optfreq",
            "ANION": "05_anion_optfreq"}
    jobs = [tags[j.strip().upper()] for j in a.states.replace(",", " ").split()]
    sym, X = BN.molecule_from_file(a.geom)
    from .reopt import symmetry_elements
    ops = symmetry_elements(sym, X)
    nosym = bool(ops) and not a.keep_symmetry
    if a.transport:
        nl = "\n" if a.newline == "lf" else "\r\n"
        files = BN.write_transport(a.outdir, a.name, sym, X, a.nproc, a.mem, a.method, nosym, nl, os.path.basename(a.geom),
                                   xqc=a.xqc)
        print(f"{a.name}：{len(sym)} 个原子；输运用的 {len(files)} 个输入写入 {os.path.join(a.outdir, a.name)}：01 S0；"
              "04/05 离子 (从 01 的结构起算)；08–11 四点法单点；12 极化率；17/20/21 CHELPG 电荷")
        print("  01 以外的作业通过 %oldchk 读前一个作业的 chk：01 算完再交 04/05/08/09/12/17/20/21，04、05 算完再交 10、11 "
              "(同一目录)。结果供 site-disorder、film-lambda 使用")
        if ops:
            print(f"注意：起始结构有对称性 ({', '.join(ops)})" + ("；已加 nosymm" if nosym else "；--keep-symmetry：未加 nosymm"))
        return
    w = BN.write_batch1(a.outdir, a.name, sym, X, jobs, a.nproc, a.mem, os.path.basename(a.geom), a.method,
                        a.solvent or None, nosymm=nosym)
    if ops:
        print(f"注意：起始结构有对称性 ({', '.join(ops)})，例如分子位于晶体的对称中心上。Gaussian 会在优化中保持这一对称性，"
              "结果可能是带虚频的鞍点" + ("；已在所有输入中加 nosymm" if nosym else "；--keep-symmetry：未加 nosymm"))
    BN.copy_scripts(a.outdir)
    from collections import Counter
    c = Counter(sym)
    print(f"{a.name}: {len(sym)} 个原子 ({' '.join(f'{k}{v}' for k, v in sorted(c.items()))})；写出 {', '.join(w)}")
    print(f"  方法：{BN.method_route(a.method)}" + (f"，溶剂 {a.solvent} (PCM)" if a.solvent else ""))
    print(f"已写出 {a.outdir}/{a.name} 以及 run_g16_windows.bat、set_resources.bat")


def cmd_bench_gen(a):
    from . import bench as BN
    extra = dict(x.split("=", 1) for x in a.add)
    rep = BN.bench_gen(a.outdir, a.nproc, a.mem, extra)
    for n, w in rep.items():
        print(f"{n}: {', '.join(w)}")
    print(f"已写出 {a.outdir}: reference.json、README_benchmark.md、run_g16_windows.bat、set_resources.bat")
    print("4CzIPN、DABNA-1、ν-DABNA 的结构请用 --add NAME=结构文件 (CIF / xyz) 加入")


def cmd_bench_run(a):
    import json
    from . import bench as BN
    names = sorted(d for d in os.listdir(a.root) if os.path.isdir(os.path.join(a.root, d)))
    allrows, md = {}, ["| 分子 | 量 | 计算 | 实验 | log10(计算/实验) | 文献 TVCF |", "|---|---|---|---|---|---|"]
    for n in names:
        r, info = BN.run_one(a.root, n, a.T)
        if r is None:
            print(f"{n}: 跳过 ({info})")
            continue
        rows = BN.compare(n, r)
        allrows[n] = {"rows": rows, "info": info}
        print(f"{n}: ΔE_ST = {1000 * info['dE_ST_eV']:.0f} meV，SOC(S1,T1) = {info['soc_S1T1']:.3g} cm⁻¹"
              + (f"，{len(info['triplets'])} 个高三重态" if info["triplets"] else "") + ("，含 NAC" if info["nac"] else ""))
        for x in rows:
            lit = "; ".join(f"{g} {v:.3g}" for g, v in x["published_TVCF"].items())
            lr = f"{x['log10_ratio']:+.2f}" if x["log10_ratio"] is not None else "–"
            print(f"    {x['quantity']:<14s} 计算 {x['calc']:.3g}  实验 {x['exp']:.3g}  log10 比 {lr}" + (f"  文献 {lit}" if lit else ""))
            md.append(f"| {n} | {x['quantity']} | {x['calc']:.3g} | {x['exp']:.3g} | {lr} | {lit or '–'} |")
    lr = [x["log10_ratio"] for v in allrows.values() for x in v["rows"] if x["log10_ratio"] is not None and
          x["quantity"].startswith("k_")]
    if lr:
        print(f"速率的 log10(计算/实验)：平均 {np.mean(lr):+.2f}，均方根 {np.sqrt(np.mean(np.square(lr))):.2f} (n = {len(lr)})")
    if a.out:
        with open(a.out + ".json", "w", encoding="utf-8") as fh:
            json.dump(allrows, fh, ensure_ascii=False, indent=1, default=float)
        with open(a.out + ".md", "w", encoding="utf-8") as fh:
            fh.write("\n".join(md) + "\n")
        print(f"已写出 {a.out}.json、{a.out}.md")


def cmd_series(a):
    import glob
    from . import series as SR
    paths = [p for x in a.json for p in (sorted(glob.glob(x)) or [x])]
    exp = SR.read_exp(a.exp) if a.exp else None
    rows, corr = SR.build(paths, exp)
    csvp, mdp = SR.write(rows, corr, a.out)
    png = SR.plot(rows, a.out + ".png")
    print(open(mdp, encoding="utf-8").read())
    print(f"已写出 {csvp}, {mdp}, {png}")


def cmd_md_setup(a):
    import os
    from . import mdsetup as MS
    itps = [MS.read_itp(p) for p in a.itp]
    sc = tuple(int(x) for x in a.supercell.replace(",", " ").split()) if a.supercell else None
    sys_ = MS.build(a.cif, itps, sc, None, a.rc, a.keep_solvent)
    name = a.name or os.path.splitext(os.path.basename(a.cif))[0]
    name = "".join(ch if ch.isalnum() or ch in "-_" else "_" for ch in name)
    temps = [float(x) for x in a.temps.replace(",", " ").split()]
    MS.write(sys_, a.outdir, name, temps, a.rc, a.nvt_ps, a.npt_ps, a.prod_ps, a.out_fs)
    print(MS.summary_text(sys_, a.outdir, name, temps, a.cif))


def cmd_hopping(a):
    from . import hopping as HP
    lam_h = a.lam_h if a.lam_h is not None else a.lam
    lam_e = a.lam_e if a.lam_e is not None else a.lam
    carriers = ("hole", "electron") if a.carrier == "both" else (a.carrier,)
    lams = {"hole": lam_h, "electron": lam_e}
    if a.model != "fgr" and any(lams[c] is None for c in carriers):
        raise SystemExit("hopping 需要 --lam 或 --lam-h / --lam-e")
    modes = None
    if a.model == "fgr":
        from .tunneling import modes_from_files
        if not a.modes:
            raise SystemExit("--model fgr 需要 --modes")
        modes = modes_from_files(a.modes)
    temps = [float(x) for x in a.temps.replace(",", " ").split()] if a.temps else None
    stats = HP.read_stats(a.stats)
    rows = HP.analyze(a.cif, stats, lam_h if lam_h is not None else 0.2, a.model, carriers, temps, a.hw, a.lam_out,
                      modes, a.classical_below, a.cutoff, a.kmc, lam_by_carrier=lams,
                      f_classical=a.f_classical)
    print(f"{'T/K':>6} {'载流子':>8} {'λ/eV':>7} {'V_max':>7} {'σ_max':>7} {'2V/λ':>6} {'μ_static':>10} {'μ_dynamic':>10} "
          f"{'倍数':>6}" + (f" {'μ_KMC':>10}" if a.kmc else ""))
    for r in rows:
        print(f"{r['T']:6.0f} {r['carrier']:>8} {r['lambda_eV']:7.3f} {r['V_max_meV']:7.1f} {r['sigma_max_meV']:7.1f} "
              f"{r['two_V_over_lambda']:6.2f} {r['mu_static']:10.3g} {r['mu_dyn']:10.3g} {r['enhancement']:6.2f}"
              + (f" {r['mu_kmc']:10.3g}" if a.kmc else ""))
        if r["missing_groups"]:
            print(f"  [注意] 表中缺少这些二聚体组: {r['missing_groups']} (按 V = 0 处理)")
        if not r["regime_ok"]:
            print("  [注意] 2√<V²>/λ ≥ 0.5：已超出跳跃模型的适用范围，请改用 ceds md 的 TLT 迁移率")
    print("μ: 最大主值 / cm² V⁻¹ s⁻¹；μ_static 用 <V>²，μ_dynamic 用 <V>² + σ_V² (快涨落、非 Condon 极限)；"
          f"速率: {a.model}")
    if a.out:
        HP.write_csv(rows, a.out)
        print(f"已写出 {a.out}")


def cmd_optoel(a):
    """Charge transport and photophysics of one crystal: mobilities of holes and electrons, exciton coupling and
    aggregate emission, and the TADF rates, in one table."""
    from . import optoel as OE
    lam_h = a.lam_h if a.lam_h else (OE.reorganization(a.s0, a.cation) if a.cation else None)
    lam_e = a.lam_e if a.lam_e else (OE.reorganization(a.s0, a.anion) if a.anion else None)
    if lam_h is None or lam_e is None:
        raise SystemExit("需要 λ：--cation/--anion 的 freq fchk，或 --lam-h/--lam-e")
    print(f"重组能：λ_h = {1000 * lam_h:.0f} meV，λ_e = {1000 * lam_e:.0f} meV"
          + (" (由中性与离子的 freq fchk，两个势能面之和)" if not (a.lam_h and a.lam_e) else ""))
    tr = OE.crystal_transport(a.cif, lam_h, lam_e, a.temp, a.j_scale, a.cutoff)
    soc_kw = {}
    table = {}
    if a.soc_file:
        from .socnac import read_soc, soc_value
        table = read_soc(a.soc_file)
    soc = a.soc if a.soc is not None else (soc_value(table, "S1", "T1") if table else None)
    if soc is None:
        raise SystemExit("需要 S1–T1 的 SOC：--soc 或 --soc-file")
    trip = []
    if a.e_t2 is not None:
        v = soc_value(table, "S1", "T2") if table else None
        if v is not None:
            trip.append({"name": "T2", "e": a.e_t2, "soc": v})
    en = {}
    if a.energies:
        en = json.load(open(a.energies, encoding="utf-8"))
    ph = OE.photophysics(a.s0, a.s1, a.t1, a.temp, soc=soc, fosc=a.fosc, nac=a.nac or None,
                         soc_t1s0=(soc_value(table, "S0", "T1") or 0.0) if table else 0.0,
                         e_s1=en.get("E_S1"), e_t1=en.get("E_T1"), triplets=trip, **soc_kw)
    ex = OE.crystal_exciton(a.cif, a.s0, a.s1, a.temp) if not a.no_exciton else {"skipped": "--no-exciton"}
    print(f"\n{'':24s}{'空穴':>12s}{'电子':>12s}")
    m = tr["mobility"]
    print(f"{'J_max / meV (EHT×' + format(a.j_scale, 'g') + ')':24s}{tr['J_max_meV']['hole']:12.1f}{tr['J_max_meV']['electron']:12.1f}")
    print(f"{'2|J|/λ':24s}{m['hole']['two_J_over_lambda']:12.2f}{m['electron']['two_J_over_lambda']:12.2f}")
    print(f"{'μ_max (Marcus) / cm²/Vs':24s}{m['hole']['mu_max']:12.3g}{m['electron']['mu_max']:12.3g}")
    print(f"{'输运区间':24s}{m['hole']['regime']:>12s}{m['electron']['regime']:>12s}")
    fl = ph["fluorescence"]
    print(f"\n光物理 ({a.temp:g} K)：ΔE_ST {1000 * ph['dE_ST_eV']:.0f} meV；k_r {ph['k_r_S1']:.2e}，k_IC {ph['k_IC_S1']:.2e}，"
          f"k_ISC {ph['k_ISC']:.2e}，k_RISC {ph['k_RISC']:.2e} s⁻¹" + (f" (实验提取 {ph['k_RISC_app']:.2e})"
                                                                     if ph.get("k_RISC_app") else ""))
    print(f"  τ_延迟 {ph['tau_delayed_s'] * 1e6:.3g} μs，PLQY {ph['PLQY_total']:.3f}；单分子荧光 {fl['peak_nm']:.1f} nm，"
          f"FWHM {fl['fwhm_nm']:.1f} nm / {fl['fwhm_meV']:.0f} meV")
    if "skipped" in ex:
        print(f"激子：{ex['skipped']}")
    else:
        print(f"激子 ({ex['charges']})：Davydov 劈裂 {ex['split_meV']:.1f} meV；晶体 I00/I01 {ex['I00_I01']:.2f} (单体 "
              f"{ex['I00_I01_monomer']:.2f})，相干数 {ex['N_coh']:.2f}；晶体发射 FWHM {ex['emission']['fwhm_meV']:.0f} meV "
              f"(单体 {ex['emission_monomer']['fwhm_meV']:.0f} meV)")
    out = {"cif": a.cif, "T": a.temp, "lambda_h_eV": lam_h, "lambda_e_eV": lam_e, "transport": tr, "photophysics": ph,
           "exciton": ex, "j_scale": a.j_scale}
    if a.out:
        with open(a.out, "w", encoding="utf-8") as fh:
            json.dump(out, fh, indent=1, default=float, ensure_ascii=False)
        print(f"已写出 {a.out}")


def cmd_dp_gen(a):
    """Strained cells for the periodic DFT calculations of deformation-potential theory."""
    from .crystal import read_cif
    from .dp import write_strained
    crys = read_cif(a.cif)
    strains = [float(x) for x in a.strains.replace(";", ",").split(",") if x.strip()]
    files = write_strained(crys, a.out or Path(a.cif).with_suffix("").as_posix() + "_dp", strains,
                           [x.strip() for x in a.axes.split(",") if x.strip()], a.format)
    print(f"已写出 {len(files) - 1} 个应变晶胞 ({a.format}) 和待填写的表格 {files[-1]}")
    print("对每个晶胞做周期性 DFT (固定晶胞、优化原子或固定分数坐标)，在表中填入总能量与价带顶 / 导带底 "
          "(以真空能级或芯能级为参考)，然后运行 dp <表格>")


def cmd_dp(a):
    """Deformation-potential mobilities: C and E1 from the strain table, Bardeen–Shockley, Boltzmann on the TB band."""
    import csv as _csv
    from . import dp
    fits = dp.fit_table(a.table, a.dim, a.size)
    masses = {}
    if a.mass:
        vals = [float(x) for x in a.mass.replace(";", ",").split(",") if x.strip()]
        for k, ax in enumerate(fits):
            masses[ax] = vals[min(k, len(vals) - 1)]
    tb = {}
    if a.cif:
        from .crystal import find_molecules, read_cif
        from .kmc import graph_from_crystal
        from .transport import HB2_ME, effective_mass
        from .workflow import eht_couplings_for_crystal
        crys = read_cif(a.cif)
        mols = find_molecules(crys)
        _, coup = eht_couplings_for_crystal(crys, mols, a.cutoff, pi=a.pi, all_refs=True)
        lat = np.asarray(crys["lattice"], float)
        for car in ("hole", "electron"):
            g = graph_from_crystal(crys, mols, coup, a.cutoff, carrier=car, signed=True)
            em = effective_mass(g, car, lat, 16)
            inv = em["axes"].T @ np.diag([1 / m if np.isfinite(m) and m > 0 else 0.0 for m in em["masses_me"]]) \
                @ em["axes"]
            n = tuple(a.kgrid if (np.linalg.norm(lat[i]) < 30) else 1 for i in range(3))
            E, V, vol = dp.tb_bands(g, lat, car, n)
            tb[car] = {"inv_mass": inv, "E": E, "V": V, "vol": vol, "bandwidth": em["bandwidth_eV"]}
    rows = []
    print(f"{'轴':>4}{'载流子':>10}{'C':>10}{'E1/eV':>9}{'m*/m_e':>9}{'μ_BS':>10}{'μ_BS(TB m*)':>13}{'μ_Boltzmann':>13}")
    for ax, res in fits.items():
        for car, f in res.items():
            if car == "none":
                print(f"{ax:>4}{'—':>8}{f['C']:10.3g}  (表中没有价带顶 / 导带底)")
                continue
            d = np.eye(3)["abc".index(ax)] if ax in "abc" else np.eye(3)[0]
            row = {"axis": ax, "carrier": car, "C": f["C"], "C_unit": f["C_unit"], "E1_eV": f["E1"],
                   "rms_energy_meV": f["rms_energy_meV"], "rms_edge_meV": f["rms_edge_meV"]}
            line = f"{ax:>4}{car:>10}{f["C"]:10.3g}{f["E1"]:9.3f}"
            m = masses.get(ax)
            if m:
                row["mass_given"] = m
                row["mu_BS_given_mass"] = dp.bardeen_shockley(f["C"], f["E1"], m, a.temp, a.dim)
                line += f"{m:9.3g}{row['mu_BS_given_mass']:10.4g}"
            else:
                line += f"{'':9}{'':10}"
            if car in tb and ax in "abc":
                lat = np.asarray(read_cif(a.cif)["lattice"], float)
                u = lat["abc".index(ax)] / np.linalg.norm(lat["abc".index(ax)])
                im = float(u @ tb[car]["inv_mass"] @ u)
                if im > 0:
                    row["mass_TB"] = 1 / im
                    row["mu_BS_TB_mass"] = dp.bardeen_shockley(f["C"], f["E1"], 1 / im, a.temp, a.dim)
                mu_b = dp.boltzmann_dp(tb[car]["E"], tb[car]["V"], tb[car]["vol"], f["C"], f["E1"], a.temp, [u])[0]
                row["mu_boltzmann_TB"] = float(mu_b)
                line += f"{row.get('mu_BS_TB_mass', float('nan')):13.4g}{mu_b:13.4g}"
            print(line)
            rows.append(row)
    print(f"C 的单位：{'GPa' if a.dim == 3 else 'N/m'}；μ / cm² V⁻¹ s⁻¹，T = {a.temp:g} K。")
    _dp_extras(a, fits, rows, tb, dp)
    if tb:
        print("紧束缚能带由 EHT 转移积分得到 (带宽：空穴 "
              f"{1000 * tb['hole']['bandwidth']:.0f} meV，电子 {1000 * tb['electron']['bandwidth']:.0f} meV)；"
              "带宽与 k_BT 相近时能带图像本身不可靠，应与 TLT 结果对照")
    if a.out:
        keys = []
        for r in rows:
            keys += [k for k in r if k not in keys]
        with open(a.out, "w", newline="", encoding="utf-8-sig") as fh:
            w = _csv.DictWriter(fh, fieldnames=keys)
            w.writeheader()
            w.writerows(rows)
        print(f"已写出 {a.out}")


def _dp_extras(a, fits, rows, tb, dp):
    """dp (1.94): misuse checks, Hall factor and Seebeck on the TB band, anisotropic 2D (Lang) mobilities."""
    import math
    for r in rows:
        f = fits[r["axis"]][r["carrier"]]
        for w in dp.checks(f, a.dim):
            print(f"  [warning] axis {r['axis']} {r['carrier']}: {w}")
    if tb:
        from .crystal import read_cif
        lat = np.asarray(read_cif(a.cif)["lattice"], float)
        print(f"Hall factor and Seebeck coefficient (carrier density {a.density:.2g} {'cm⁻³' if a.dim == 3 else 'cm⁻²'}):")
        for r in rows:
            car, ax = r["carrier"], r["axis"]
            if car not in tb or ax not in "abc":
                continue
            u = lat["abc".index(ax)] / np.linalg.norm(lat["abc".index(ax)])
            x = dp.boltzmann_extras(tb[car]["E"], tb[car]["V"], tb[car]["vol"], r["C"], r["E1_eV"], a.temp, u, a.dim,
                                    a.density, car)
            r.update({"r_Hall": x["r_H"], "mu_Hall": x["r_H"] * r["mu_boltzmann_TB"], "Seebeck_uV_K": x["S_uV_K"],
                      "eta_EF": x["eta"]})
            print(f"  {ax:>2} {car:<9} r_H = {x['r_H']:.2f}, μ_Hall = {r['mu_Hall']:.3g} cm²/Vs, "
                  f"S = {x['S_uV_K']:+.0f} μV/K (η = {x['eta']:.1f})"
                  + ("  [degenerate: non-degenerate formula not valid]" if x["note"] else ""))
    if a.dim == 2:
        for car in ("hole", "electron"):
            ra = next((r for r in rows if r["axis"] == "a" and r["carrier"] == car), None)
            rb = next((r for r in rows if r["axis"] == "b" and r["carrier"] == car), None)
            if not ra or not rb:
                continue
            ma, mb = ra.get("mass_given") or ra.get("mass_TB"), rb.get("mass_given") or rb.get("mass_TB")
            if not ma or not mb:
                continue
            mx, my = dp.lang_2d(ra["C"], rb["C"], ra["E1_eV"], rb["E1_eV"], ma, mb, a.temp)
            ra["mu_Lang"], rb["mu_Lang"] = mx, my
            old_x = dp.bardeen_shockley(ra["C"], ra["E1_eV"], ma, a.temp, 2, m_d=math.sqrt(ma * mb))
            old_y = dp.bardeen_shockley(rb["C"], rb["E1_eV"], mb, a.temp, 2, m_d=math.sqrt(ma * mb))
            print(f"anisotropic 2D deformation potential (Lang 2016), {car}: μ_a = {mx:.4g}, μ_b = {my:.4g} cm²/Vs "
                  f"(single-direction formula: {old_x:.4g}, {old_y:.4g}; it ignores scattering by phonons of the "
                  "other direction)")


def cmd_project(a):
    """Project files: new / run / show."""
    from . import project as P
    if a.action not in ("new","show","run","check"):
        from .workbench import action
        return action(a)
    if a.action == "new":
        var = dict(kv.split("=", 1) for kv in a.set)
        d = P.new_project(a.file, a.template, variables=var)
        print(f"已写出项目文件 {a.file} (模板 {a.template}：{d['description']})")
        print("修改其中的 variables (文件名、温度、重组能等)，然后运行：python -m mobility_tool project run " + a.file)
        return
    data = P.load(a.file)
    if a.action == "show":
        print(f"项目 {data.get('name', '')}  ({data.get('written_by', '')}, {data.get('saved', '')})")
        for k, v in data["variables"].items():
            print(f"  ${{{k}}} = {v}")
        status = {}
        try:
            status = json.loads((Path(a.file).resolve().parent / (Path(a.file).name.split(".")[0] +
                                                                  ".status.json")).read_text(encoding="utf-8"))
        except Exception:  # noqa: BLE001
            pass
        for name, argv in P.plan(data):
            st = status.get(name)
            tag = "未运行" if not st else ("完成" if st["returncode"] == 0 else "失败") + f" {st['finished']}"
            print(f"  [{tag}] {name}: mobility_tool {' '.join(argv)}")
        if data.get("gui"):
            print(f"  界面设置 {len(data['gui'])} 项 (界面中 文件 → 打开项目 可恢复)")
        return
    over = dict(kv.split("=", 1) for kv in a.set)
    only = [x for x in a.only.split(",") if x] if a.only else None
    if a.action == "check":
        bad = P.check(a.file, over)
        for name, msg in bad:
            print(f"  [错误] {name}: {msg}")
        print("项目检查通过：全部步骤的参数有效" if not bad else f"项目检查：{len(bad)} 个步骤有错误")
        if bad:
            raise SystemExit(1)
        return
    res = P.run(a.file, only, a.start or None, over, keep_going=a.keep_going)
    bad = [r["name"] for r in res if r["returncode"]]
    print(f"项目运行结束：{len(res) - len(bad)} 步完成" + (f"，失败：{', '.join(bad)}" if bad else ""))
    if bad:
        raise SystemExit(1)


def cmd_strain(a):
    from .crystal import find_molecules, read_cif
    from .workflow import strain_scan
    crys = read_cif(a.cif)
    mols = find_molecules(crys)
    lo, hi, st = (float(x) for x in a.range.split(":"))
    rows = strain_scan(crys, mols, a.axis, list(np.arange(lo, hi + 1e-9, st)), a.lam_e, a.lam_h, a.temp, a.cutoff)
    print(f"{'应变/%':>8}{'Jh,max':>10}{'Je,max':>10}{'μh,max':>10}{'μe,max':>10}")
    for r in rows:
        print(f"{r['strain_percent']:8.2f}{r['J_max_hole']:10.2f}{r['J_max_electron']:10.2f}"
              f"{r['mu_hole_max'] or 0:10.4g}{r['mu_electron_max'] or 0:10.4g}")


def cmd_db(a):
    """Coupling-surface database: add a crystal, list the records, export the dimers of all crystals."""
    from . import database as dbm
    if a.action == "add":
        if not a.key or not a.project:
            raise SystemExit("db add needs a record name and --project")
        try:
            r = dbm.add_record(a.db, a.key, a.project, cif=a.cif, al=a.al, reorg=a.reorg, md_csv=a.md_csv,
                               validation=a.validation, ccdc=a.ccdc, note=a.note, copy_cif=not a.no_cif,
                               overwrite=a.overwrite)
        except (FileExistsError, FileNotFoundError, ValueError) as e:
            raise SystemExit(str(e))
        al = r.get("active_learning", {})
        print(f"已保存 {a.key}：{len(r['dimers']['by_scan'])} 个扫描中的 {r['dimers']['n']} 个 DFT 二聚体"
              + (f"；主动学习 {al['name']}：{al['n_dft_total']} 个二聚体，{al['rounds']} 轮" if al else "")
              + (f"；能量列 {', '.join(r['dimers']['energy_columns'])}" if r['dimers']['energy_columns'] else ""))
        missing = [n for n, v in (("--cif", a.cif), ("--al", a.al), ("--lambda", a.reorg), ("--md-csv", a.md_csv),
                                  ("--validation", a.validation)) if not v]
        if missing:
            print("Not given (the record can be replaced later with --overwrite): " + ", ".join(missing))
        print("记录文件：", os.path.join(a.db, a.key, dbm.RECORD))
    elif a.action == "list":
        print(dbm.summary_table(dbm.summary_rows(a.db)))
    elif a.action == "export":
        out = a.out or os.path.join(a.db, "all_dimers.csv")
        n, k, sp = dbm.export(a.db, out)
        print(f"{k} 个晶体的 {n} 个二聚体已写入 {out}；汇总：{sp}")


def cmd_diagnose(a):
    from . import quality
    qc = quality.begin(a)
    from .diagnose import diagnose, format_report, write_json
    sc = tuple(int(x) for x in a.supercell.replace(",", " ").split()) if a.supercell else None
    try:
        d = diagnose(a.cif, a.lam_h, a.lam_e, T=a.temp, cutoff=a.cutoff, supercell=sc, phonons=not a.no_phonons,
                     uq=a.uq, n_samples=a.uq_samples, lam_rel=a.lam_rel, seed=a.seed,
                     eht_scale=getattr(a, "eht_scale", "bench"))
    except ValueError as e:
        if "--eht-scale" in str(e):
            raise SystemExit(str(e))
        raise
    print(format_report(d))
    quality.finish(a, qc, d)
    if a.json:
        write_json(d, a.json)
        print(f"Written {a.json}")


def _mu_from_md_csv(path, T):
    """μ_e, μ_h at the temperature closest to T from the μ(T) block of a ceds md csv."""
    import csv as _csv
    import io
    text = open(path, encoding="utf-8-sig").read().replace("\r\n", "\n").strip()
    for blk in text.split("\n\n"):
        rows = list(_csv.DictReader(io.StringIO(blk.strip())))
        if rows and "mu_hole" in rows[0] and "mu_electron" in rows[0]:
            r = min(rows, key=lambda x: abs(float(x["T_K"]) - T))
            return float(r["mu_electron"]), float(r["mu_hole"]), float(r["T_K"])
    raise SystemExit(f"{path}: no mobility block (columns T_K, mu_hole, mu_electron)")


def cmd_photocond(a):
    """Photogenerated carriers and photoconductivity under illumination (steady state or pulse)."""
    import numpy as np
    from . import photocond as PC
    if a.md_csv:
        mu_e, mu_h, Tm = _mu_from_md_csv(a.md_csv, a.temp)
        print(f"Mobilities from {a.md_csv} at {Tm:g} K: μe = {mu_e:.3g}, μh = {mu_h:.3g} cm² V⁻¹ s⁻¹")
    else:
        if a.mu_e is None or a.mu_h is None:
            raise SystemExit("photocond needs --mu-e and --mu-h, or --md-csv")
        mu_e, mu_h = a.mu_e, a.mu_h
    if a.eb is not None:
        eb = a.eb
    elif a.et is not None and a.eopt is not None:
        eb = a.et - a.eopt
    else:
        raise SystemExit("photocond needs --eb, or --et and --eopt")
    if eb <= 0:
        raise SystemExit(f"exciton binding energy {eb:.3f} eV must be positive")
    lst = lambda x: [float(v) for v in str(x).replace(",", " ").split()]
    I, F = lst(a.intensity), lst(a.field)
    par = dict(wavelength=a.wavelength, alpha=a.alpha, thickness=a.thickness, refl=a.refl, T=a.temp, mu_e=mu_e,
               mu_h=mu_h, eps_r=a.eps, eb=eb, tau_s=a.tau_s * 1e-12, zeta=a.zeta,
               tau_t=a.tau_trap * 1e-9 if a.tau_trap else None)
    a_nm = PC.capture_radius(eb, a.eps) * 1e9
    kl = PC.langevin(mu_e, mu_h, a.eps) * 1e6
    print(f"E_b = {eb:.3f} eV, ε_r = {a.eps:g}, e–h distance a = {a_nm:.2f} nm, k_L = {kl:.3g} cm³ s⁻¹, "
          f"absorbed fraction {PC.absorbed_fraction(a.alpha, a.thickness, a.refl):.3f}")
    if a_nm < 0.4:
        print("[note] a < 0.4 nm: E_b is larger than a Coulomb-bound pair on neighbouring molecules; check E_t and E_opt")
    rows = []
    print(f"{'I/W cm⁻²':>10s} {'F/V cm⁻¹':>10s} {'η':>10s} {'G/cm⁻³s⁻¹':>11s} {'n/cm⁻³':>10s} {'τ/s':>9s} "
          f"{'Δσ/S cm⁻¹':>11s} {'J/A cm⁻²':>10s}")
    for f in F:
        for i in I:
            r = PC.steady_state(intensity=i, field=f, **par)
            row = {"intensity_Wcm2": i, "field_Vcm": f, "T_K": a.temp, "eta": float(r["eta"]),
                   "k_d_s": float(r["k_d"]), "G_cm3s": float(r["G"]) * 1e-6, "n_cm3": float(r["n"]) * 1e-6,
                   "lifetime_s": float(r["lifetime"]), "dsigma_Scm": float(r["dsigma"]) / 100,
                   "J_Acm2": float(r["J"]) * 1e-4}
            rows.append(row)
            print(f"{i:10.3g} {f:10.3g} {row['eta']:10.3g} {row['G_cm3s']:11.3g} {row['n_cm3']:10.3g} "
                  f"{row['lifetime_s']:9.3g} {row['dsigma_Scm']:11.3g} {row['J_Acm2']:10.3g}")
    if len(I) >= 2:
        print("\nIntensity dependence Δσ ∝ I^k (local exponent between neighbouring intensities; "
              "k = 0.5: bimolecular Langevin recombination, k = 1: monomolecular/trap recombination)")
        for f in F:
            rr = [r for r in rows if r["field_Vcm"] == f]
            ks = [np.log(rr[j + 1]["dsigma_Scm"] / rr[j]["dsigma_Scm"]) / np.log(rr[j + 1]["intensity_Wcm2"] /
                  rr[j]["intensity_Wcm2"]) for j in range(len(rr) - 1) if rr[j + 1]["intensity_Wcm2"] != rr[j]["intensity_Wcm2"]]
            if ks:
                print(f"  F = {f:g} V/cm: k = " + ", ".join(f"{k:.2f}" for k in ks))
                for j, k in enumerate(ks):
                    rr[j + 1]["exponent_k"] = float(k)
        for r in rows:
            r.setdefault("exponent_k", "")
    if a.fluence:
        t = np.logspace(-12, -3, 37)
        ds, n0 = PC.pulse_decay(t, fluence=a.fluence * 1e-6, field=F[0], **par)
        print(f"\nPulse {a.fluence:g} μJ cm⁻² at {F[0]:g} V cm⁻¹: n0 = {n0 * 1e-6:.3g} cm⁻³")
        for tt, d in zip(t[::4], ds[::4]):
            print(f"  t = {tt:9.3g} s   Δσ = {d / 100:.3g} S cm⁻¹")
        if a.out:
            import os
            fp = os.path.splitext(a.out)[0] + "_pulse.csv"
            PC.export_csv([{"t_s": float(x), "dsigma_Scm": float(d) / 100} for x, d in zip(t, ds)], fp)
            print("written", fp)
    if a.out:
        PC.export_csv(rows, a.out)
        print("written", a.out)


def cmd_exciton(a):
    """Singlet-exciton transport of a crystal: transition charges → TrESP couplings → Davydov splitting, Marcus
    hopping rates, diffusion tensor and length, KMC with finite lifetime; optional rigid-body MD for the thermal
    fluctuations of the couplings."""
    import json as _json
    import numpy as np
    from . import exciton as EX
    from .ceds import CEDS
    from .crystal import find_molecules, read_cif
    crys = read_cif(a.cif)
    ce = CEDS(crys, find_molecules(crys), cutoff=a.cutoff)
    nmol = len(ce.frames)
    Y = np.asarray(ce.Y, float)
    print(f"{a.cif}: {nmol} molecules per cell, {len(ce.sym)} atoms per molecule, {len(ce.pairs)} unique contact dimers")
    if a.write_gjf:
        EX.write_tresp_gjf(a.write_gjf, ce.sym, Y, state=a.gauss_state, method=a.method, basis=a.basis)
        print(f"Gaussian input for transition charges written to {a.write_gjf} (molecular frame of this crystal)")
        return
    if a.charges and a.charges.lower() != "indo":
        sym, q = EX.read_gaussian_transition_charges(a.charges, n_atoms=len(ce.sym))
        if [x.upper() for x in sym] != [x.upper() for x in ce.sym]:
            raise SystemExit("atom order of the Gaussian log differs from the molecule of the crystal; generate the input "
                             "with --write-gjf")
        src = f"Gaussian ESP fit of the transition density ({a.charges})"
    else:
        r = EX.indo_cis(ce.sym, Y, n_states=max(4, (a.state or 0) + 1), n_occ=a.active, n_virt=a.active)
        print("INDO/S–CIS singlet states of the monomer (active space "
              f"{r['active'][0]} × {r['active'][1]}):")
        for k, st in enumerate(r["states"]):
            print(f"  S{k + 1}  {st['E_eV']:5.2f} eV  f = {st['f']:.3f}  |μ| = {np.linalg.norm(st['mu_D']):.2f} D  "
                  + ", ".join(st["main"]))
        k = a.state if a.state is not None else next((i for i, st in enumerate(r["states"]) if st["f"] >= 0.05), 0)
        q = r["states"][k]["q"]
        src = f"INDO/S–CIS S{k + 1}"
    q = EX.neutralize(q)
    mu0 = np.linalg.norm(q @ Y) * EX.DEBYE
    if a.mu:
        q = EX.rescale(q, Y, a.mu)
    f_scr = a.screening if a.screening is not None else (1.0 / a.n_refr ** 2 if a.n_refr else 1.0)
    print(f"Transition charges: {src}; |μ| = {mu0:.2f} D" + (f" rescaled to {a.mu:.2f} D" if a.mu else "")
          + f"; screening factor {f_scr:.3f}")
    rows = EX.lattice_couplings(ce, Y, q, f_scr, r_max=a.r_max)
    w, H = EX.davydov(rows, nmol)
    print(f"\nk = 0 exciton band (relative to the monomer, meV): " + ", ".join(f"{x:.1f}" for x in w)
          + (f";  Davydov splitting {w[-1] - w[0]:.1f} meV ({8.0655 * (w[-1] - w[0]):.0f} cm⁻¹)" if nmol > 1 else "")
          + f"  (lattice sum to {a.r_max:g} Å)")
    strong = sorted(rows, key=lambda r_: -abs(r_["V"]))
    seen, show = set(), []
    for r_ in strong:
        key = (round(abs(r_["V"]), 2), round(float(np.linalg.norm(r_["r"])), 2))
        if key in seen:
            continue
        seen.add(key); show.append(r_)
        if len(show) >= a.n_show:
            break
    print(f"{'pair':>14s} {'r / Å':>7s} {'V / meV':>9s}")
    for r_ in show:
        print(f"{r_['i']}→{r_['j']} {str(r_['cell']):>9s} {np.linalg.norm(r_['r']):7.2f} {r_['V']:9.2f}")
    v2, md_stats = None, None
    if a.md_ps:
        from .rigidmd import RigidCrystalMD, run_temperature, DEFAULTS
        sc = tuple(int(x) for x in a.supercell.replace(",", " ").split())
        md = RigidCrystalMD(ce.crys, ce.frames, (ce.sym, ce.Y), sc)
        o = dict(DEFAULTS, equil_ps=a.md_equil, prod_ps=a.md_ps)
        print(f"\nRigid-body MD {sc[0]}×{sc[1]}×{sc[2]} ({md.N} molecules), {a.temp:g} K, {a.md_equil:g} + {a.md_ps:g} ps")
        fr = run_temperature(md, a.temp, o, report=lambda m: print("  " + m, flush=True))
        md_stats = EX.md_coupling_stats(ce, md, fr, Y, q, f_scr)
        v2 = {k: v["mean"] ** 2 + v["std"] ** 2 for k, v in md_stats.items()}
        print(f"{'pair':>14s} {'V0':>8s} {'⟨V⟩':>8s} {'σ_V':>7s} {'σ/|⟨V⟩|':>8s}")
        done = set()
        for (i, j, t), v in sorted(md_stats.items(), key=lambda kv: -abs(kv[1]["V0"])):
            key = (round(abs(v["V0"]), 1),)
            if key in done:
                continue
            done.add(key)
            print(f"{i}→{j} {str(t):>9s} {v['V0']:8.2f} {v['mean']:8.2f} {v['std']:7.2f} "
                  f"{v['std'] / max(abs(v['mean']), 1e-9):8.2f}")
    out = {"cif": a.cif, "charges": src, "mu_D": float(np.linalg.norm(q @ Y) * EX.DEBYE), "screening": f_scr,
           "davydov_meV": [float(x) for x in w], "T": a.temp, "lambda_eV": a.lam, "tau_ns": a.tau}
    print(f"\nMarcus hopping, λ = {a.lam:g} eV, T = {a.temp:g} K, lifetime τ = {a.tau:g} ns")
    for lab, vv in (("static couplings", None), ("with thermal fluctuations ⟨V²⟩", v2)):
        if lab.startswith("with") and vv is None:
            continue
        D = EX.diffusion_tensor(rows, nmol, a.lam, a.temp, v2=vv)
        L = EX.diffusion_length(D, a.tau * 1e-9)
        print(f"  {lab}: D = " + ", ".join(f"{x:.3g}" for x in L["D"]) + " cm² s⁻¹ (principal); "
              f"L = " + ", ".join(f"{x:.1f}" for x in L["L_nm"]) + f" nm; L_3D = {L['L3_nm']:.1f} nm")
        for k, ax in enumerate(L["axes"]):
            frac = np.linalg.solve(np.asarray(ce.crys["lattice"], float).T, ax)
            print(f"     axis {k + 1}: " + " ".join(f"{x:+.2f}" for x in ax) + "  (fractional "
                  + " ".join(f"{x:+.2f}" for x in frac / np.abs(frac).max()) + ")")
        out[("D_static" if vv is None else "D_md")] = {"principal_cm2s": [float(x) for x in L["D"]],
                                                       "L_nm": [float(x) for x in L["L_nm"]], "L3_nm": L["L3_nm"]}
        if a.kmc:
            km = EX.kmc_diffusion(rows, nmol, a.lam, a.temp, a.tau * 1e-9, n_walkers=a.kmc, v2=vv)
            print(f"     KMC ({a.kmc} excitons): ⟨r²⟩^1/2 at decay = {km['L3_nm']:.1f} nm "
                  f"(analytic L_3D {L['L3_nm']:.1f} nm), {km['hops']:.0f} hops per exciton")
            out[("kmc_static" if vv is None else "kmc_md")] = km
    if a.out:
        with open(a.out, "w", encoding="utf-8") as fh:
            _json.dump(out, fh, indent=1, ensure_ascii=False)
        print("written", a.out)


def cmd_tlt(a):
    from .crystal import find_molecules, read_cif
    from .kmc import graph_from_crystal
    from .transport import effective_mass, tlt_mobility
    from .workflow import eht_couplings_for_crystal
    crys = read_cif(a.cif)
    mols = find_molecules(crys)
    res0, coup = eht_couplings_for_crystal(crys, mols, a.cutoff, pi=a.pi, all_refs=True)
    jmax_raw = max((abs(row.get(a.carrier) or 0.0) for row in coup.values()), default=0.0)
    _eht_scale(a, coup)
    for w in res0.get("eht_warnings", []):
        print(f"  [警告] {w}")
    _tlt_regime_check(a, jmax_raw)
    g = graph_from_crystal(crys, mols, coup, a.cutoff, carrier=a.carrier, signed=True)
    from .periodic_layer import select_axes, audit_lines
    keep = select_axes(g) if a.plane == "auto" else tuple("abc".index(x) for x in a.plane)
    L = a.size or max(8, int(round(np.sqrt(600 / g["n_sites"]))))
    sizes = tuple(L if i in keep else 1 for i in range(3))
    r = tlt_mobility(g, a.temp, a.carrier, a.sigma, a.htau / 1000, sizes, keep, a.realizations)
    print(f"TLT ({a.carrier}, σ/|J|={a.sigma}, ħ/τ={a.htau} meV, 平面 {a.plane}): μ 主值 " +
          ", ".join(f"{w:.4g}" for w in r["mu_principal"][:2]) + f" cm²/Vs, L ≈ {r['L_A']:.1f} Å")
    for line in audit_lines([{"T": a.temp, "layer_audit": {a.carrier: r["layer_audit"]}}]):
        print(line)
    if a.local_modes:
        from .localmodes import from_files, text
        jmax = max((abs(e[3]) for e in g["edges"]), default=0.0)
        lc = from_files(a.local_modes, a.temp, a.split_cm, jmax, a.min_cm)
        rl = tlt_mobility(g, a.temp, a.carrier, a.sigma, a.htau / 1000, sizes, keep, a.realizations,
                          sigma_E=lc["sigma_E_eV"], jscale=lc["factor"])
        print(text(lc, a.carrier))
        print(f"TLT {TLT_LOCAL}" + ", ".join(f"{w:.4g}" for w in rl["mu_principal"][:2])
              + f" cm²/Vs, L ≈ {rl['L_A']:.1f} Å " + (f"({rl['mu_principal'][0] / r['mu_principal'][0]:.3f} ×)" if r['mu_principal'][0] else LOCAL_NO_RATIO))
    em = effective_mass(g, a.carrier, crys["lattice"], 16)
    print(f"紧束缚带宽 {em['bandwidth_eV'] * 1000:.1f} meV, 有效质量 " +
          ", ".join("∞" if not np.isfinite(m) else f"{m:.3g}" for m in em["masses_me"]) + " m_e")
    if getattr(a, "optcond", False):
        _tlt_optcond(a, g, sizes, keep)


def _tlt_optcond(a, g, sizes, keep):
    """tlt --optcond: optical conductivity μ(ω) with the TLT Hamiltonians (displaced Drude peak)."""
    import os
    from . import tltmap as TM
    om = np.linspace(0, a.omega_max, 121)
    w, mu = TM.optical_conductivity(g, a.temp, a.carrier, a.sigma, a.htau / 1000, sizes, keep, a.realizations,
                                    omega_meV=om)
    s = TM.optcond_summary(w, mu)
    if s["displaced_drude"]:
        print(f"optical conductivity: displaced Drude peak at {s['peak_THz']:.2f} THz ({s['peak_meV']:.1f} meV, "
              f"{s['peak_cm']:.0f} cm⁻¹), μ(peak)/μ(0) = {s['peak_over_dc']:.2f}: transient localization signature")
    else:
        print("optical conductivity: maximum at ω = 0 (Drude-like within the computed range)")
    pre = a.out or os.path.splitext(a.cif)[0] + f"_optcond_{a.carrier}"
    import json
    with open(pre + ".json", "w", encoding="utf-8") as fh:
        json.dump({"cif": a.cif, "carrier": a.carrier, "sigma": a.sigma, "htau_meV": a.htau, "T": a.temp, **s}, fh,
                  indent=1)
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    fig, ax = plt.subplots(figsize=(5.5, 4))
    ax.plot(s["omega_THz"], s["mu_omega"], "-")
    ax.axvline(s["peak_THz"], color="C3", ls=":")
    ax.set_xlabel("frequency (THz)")
    ax.set_ylabel("Re σ(ω) / ne  (cm² V⁻¹ s⁻¹)")
    ax.set_title(f"{a.carrier}, σ/J = {a.sigma:g}, ħ/τ = {a.htau:g} meV")
    fig.tight_layout()
    fig.savefig(pre + ".png", dpi=150)
    plt.close(fig)
    print(f"written: {pre}.json, {pre}.png")


def _tlt_regime_check(a, jmax_raw_meV):
    """Is TLT justified for this crystal? Same rule as the interface gate (methodgate, v1.69): with --diagnose the
    saved diagnose result, with --lam the diagnose thresholds on 2|J|/λ with the benchmark-scaled EHT J_max (as in
    diagnose). Only a warning: TLT still runs."""
    from . import methodgate as MG
    c = None
    if getattr(a, "diagnose", None):
        import json
        d = json.load(open(a.diagnose, encoding="utf-8"))
        c = d.get("carriers", {}).get(a.carrier)
        if c is None:
            raise ValueError(f"{a.diagnose}: no {a.carrier} result in the diagnose JSON")
    elif getattr(a, "lam", None):
        from . import diagnose as D
        from . import ehtscale as ES
        k = ES.parse(getattr(a, "eht_scale", "1"))          # the same k as the couplings of this run;
        if ES.is_unit(k):                                     # unscaled run: the default k of diagnose
            k = ES.default()
        j = jmax_raw_meV * ES.scalar(k, a.carrier)
        r = 2.0 * j / (a.lam * 1000.0)
        reg = "hopping" if r < D.BAND[0] else ("intermediate" if r < D.BAND[1] else "transient localization")
        c = {"two_J_over_lambda": r, "sigma_rel": None, "regime": reg, "J_max_meV": j}
    if c is None:
        print(TLT_NO_CHECK)
        return None
    st, why = MG.carrier_status(c, "tlt", a.temp)
    if st == MG.OK:
        print(f"  {MG.MARK[st]} TLT: {why}")
    else:
        print(f"  [{TLT_WARN}] {MG.MARK[st]} {why}")
    return st


TLT_NO_CHECK = ("  note: the transport regime was not checked; give --lam (or --diagnose JSON from diagnose --json) to be "
                "warned when the charge is localized and TLT does not apply")
TLT_WARN = "警告"
TLT_LOCAL = "+ 局域振动 (窄化 + σ_E)：μ 主值 "
LOCAL_NO_RATIO = "(μ = 0：没有耦合曲面，检查 --project / 曲面参数)"


def _parse_split(x):
    from .localmodes import parse_split
    return parse_split(x)


def _local_spec(a):
    """--local-modes-hole / --local-modes-electron / --split-cm → localmodes spec (None without mode files)."""
    from .localmodes import count_imaginary
    from .tunneling import modes_from_files
    h, e = getattr(a, "local_modes_hole", None), getattr(a, "local_modes_electron", None)
    if not h and not e:
        return None
    return {"hole": modes_from_files(h) if h else None, "electron": modes_from_files(e) if e else None,
            "split_cm": getattr(a, "split_cm", None), "min_cm": getattr(a, "min_cm", 0.0) or 0.0,
            "n_imag": {"hole": count_imaginary(h) if h else 0, "electron": count_imaginary(e) if e else 0}}


def _print_local(rows):
    """μ with the local intramolecular modes next to the TLT μ, per temperature and carrier."""
    from .localmodes import text
    for c, lab in (("hole", "空穴"), ("electron", "电子")):
        rs = [r for r in rows if f"mu_local_{c}" in r]
        if not rs:
            continue
        print(f"\n{lab} TLT + 局域振动：")
        for r in rs:
            m0, m1 = r[f"mu_{c}"], r[f"mu_local_{c}"]
            ratio = f"({m1 / m0:.3f} ×)" if m0 else LOCAL_NO_RATIO
            print(f"  T = {r['T']:g} K：μ = {m0:.3g} → {m1:.3g} cm²/Vs {ratio}；" + text(r[f"local_{c}"]))


def cmd_vibronic(a):
    from .gaussian_fcht import read_fcht_log
    from .vibronic import emission_spectrum, energy_gap_law
    r = read_fcht_log(a.log)
    f, s = [m["freq_cm-1"] for m in r["modes"]], [m["S"] for m in r["modes"]]
    sp = emission_spectrum(f, s, e_vert=a.ev, T=a.temp, fwhm_ev=a.fwhm)
    eg = energy_gap_law(f, s, sp["E00_eV"])
    print(f"E00 {sp['E00_eV']:.3f} eV, 峰 {sp['peak_nm']:.1f} nm, FWHM {sp['fwhm_cm']:.0f} cm⁻¹, ΣS {sp['S_total']:.3f}")
    print(f"能隙定律: S_M={eg['S_M']:.3f}, ħω_M={eg['hw_M_cm']:.0f} cm⁻¹, γ={eg['gamma']:.2f}, "
          f"k_nr/C²={eg['knr_over_C2']:.3e} s⁻¹eV⁻²")


def cmd_kmc_validate(a):
    from .validation import figure, format_rows, kmc_validation, write_csv
    cr = None
    if a.cif:
        from .workflow import eht_couplings_for_crystal
        crys = read_cif(a.cif)
        mols = find_molecules(crys)
        _, coup = eht_couplings_for_crystal(crys, mols, a.cutoff, all_refs=True)
        cr = (crys, mols, coup, a.cutoff)
    rows = kmc_validation(quick=a.quick, crystal=cr)
    from .i18n import tr_cli
    rows = [(tr_cli(r[0]),) + tuple(r[1:]) for r in rows]
    print(format_rows(rows))
    if a.out:
        write_csv(rows, a.out)
        import matplotlib
        matplotlib.use("Agg")
        figure(rows, str(Path(a.out).with_suffix(".png")))
        print("已写出", a.out, "及对照图")


def _pairs(s):
    out = []
    for part in str(s).replace("，", ";").split(";"):
        v = [float(x) for x in part.replace(",", " ").split()]
        if v:
            out.append(tuple(v[:2]))
    return out


def cmd_scan(a):
    """批量扫描工作流。"""
    from .scanflow import ScanProject, grid_configs
    act = a.action
    if act == "new":
        pr = ScanProject.create(a.project, a.mono, a.name, frame=a.frame)
        r = pr.meta["monomer"]["report"]
        print(f"已新建 {pr.root}: {r['formula']}, 点群 {r['point_group']} ({', '.join(r['ops'])}), 平面性 {r['planarity_A']:.1e} Å，"
              f"分子坐标系 {'共轭主体' if a.frame == 'core' else '全部重原子'}")
        return
    pr = ScanProject(a.project)
    lv = getattr(a, "level", None) or next(iter(pr.meta["levels"]), None)
    if act == "level" and a.engine != "adf":
        lv = pr.add_qc_level(a.engine, method=a.method, basis=a.qc_basis, gfn=a.gfn, nprocs=a.nprocs,
                             maxcore=a.maxcore)
        ld = pr.level_dir(lv)
        print(f"层级 {lv}：参考单体 {ld / 'run_mono.sh'} (Windows: run_mono.bat) → mono.molden.input"
              + ("" if pr.t21(lv).exists() else "  (run it first)"))
        print("  every dimer: calculations of B and AB, coupling by dimer projection on the Molden files; set ORCA_EXE / "
              "XTB_EXE to the full program path if it is not on PATH")
        return
    if act == "level":
        lv = pr.add_level(a.xc, a.basis, a.d3)
        if a.import_t21:
            pr.import_fragment(lv, a.import_t21)
        print(f"层级 {lv}: {pr.level_dir(lv) / 'mono.run'}" + ("" if pr.t21(lv).exists() else "  (请先运行，生成 mono.t21)"))
        if a.mirror:
            pm = pr._write_mono_job(lv, mirror=True)
            print(f"镜像单体 (对映体分子)：{pm}" + ("" if pr.t21(lv, mirror=True).exists() else "  (请先运行，生成 mono_m.t21)"))
    elif act == "grid":
        info = pr.add_scan(a.name, grid_configs({"z": a.z, "dx": a.dx, "dy": a.dy, "gamma": a.gamma, "pitch": a.pitch,
                                                 "roll": a.roll}), lv, clash_min=a.clash, chunk=a.chunk,
                           reduce=not a.no_reduce)
        print(f"{a.name}: 请求 {info['n_requested']}，计算 {info['n_computed']}，对称映射 {info['n_symmetry']}，"
              f"接触筛除 {info['n_clash']}；批处理 {', '.join(info['batches'])}")
    elif act == "valid":
        dx, dy = _pairs(a.dx)[0], _pairs(a.dy)[0]
        bl = []
        if a.interp:
            bl.append({"tag": "interp", "n": a.interp, "z": _pairs(a.zi)[0], "dx": dx, "dy": dy})
        ze = _pairs(a.ze)
        if a.extrap and ze:
            w = [hi - lo for lo, hi in ze]
            k = [int(a.extrap * x / sum(w)) for x in w]
            k[0] += a.extrap - sum(k)
            bl += [{"tag": "extrap", "n": m, "z": zr, "dx": dx, "dy": dy} for zr, m in zip(ze, k) if m]
        info = pr.add_validation(a.name, lv, bl, seed=a.seed, clash_min=a.clash, chunk=a.chunk)
        print(f"{a.name}: {info['n_computed']} 个验证构型；批处理 {', '.join(info['batches'])}")
    elif act == "check":
        bases = []
        for part in a.bases.split(";"):
            v = [float(x) for x in part.replace(",", " ").split()] + [0.0] * 4
            if len(v) > 4:
                bases.append({"z": v[0], "dx": v[1], "dy": v[2], "roll": v[3]})
        info = pr.add_check(a.name, lv, bases)
        print(f"{a.name}: {info['n_computed']} 个对称变体；批处理 {', '.join(info['batches'])}")
    elif act == "clone":
        info = pr.clone(a.name, a.level)
        print(f"{info['name']}: {info['n_computed']} 个构型，层级 {a.level}")
    elif act == "import":
        n = pr.import_scan(a.dir, a.name, a.level)
        print(f"已导入 {n}")
    elif act == "status":
        for r in pr.status_table():
            print(r)
    elif act == "precheck":
        r = pr.precheck(a.name)
        print(f"{a.name}: {r['n_done']} / {r['n_total']} 已完成，待算 {r['n_pending']}，失败 {r['n_failed']}")
        for e in r["errors"]:
            print("[错误]", e)
        for w in r["warnings"]:
            print("[提示]", w)
    elif act == "collect":
        for n in ([a.name] if a.name else pr.scans()):
            recs = pr.collect(n)
            print(f"{n}: {sum(r['state'] == 'done' for r in recs if not r['rep'])} 个构型已解析 → "
                  f"{pr.scan_dir(n) / 'results.csv'}")
    elif act in ("cp", "ti"):
        fn = pr.gaussian_cp if act == "cp" else pr.gaussian_ti
        out, k = fn(a.name, functional=a.functional, basis=a.basis, stride=a.stride)
        print(f"{k} 个构型的 Gaussian 输入: {out}")
    elif act == "report":
        import matplotlib
        matplotlib.use("Agg")
        from .scananalysis import make_report
        lam = {c: v for c, v in (("hole", a.lam_h), ("electron", a.lam_e)) if v is not None} or None
        res = make_report(pr, lam=lam, reorg_dir=a.reorg_dir, T=a.temp, energy=a.energy, z0=a.z0, level=a.level,
                          on_progress=lambda m: print("  …", m))
        print("\n".join(res["summary"]))
        print("报告:", res["html"])
    elif act == "archive":
        path, n = pr.archive(a.out or None, include_outputs=not a.no_outputs)
        print(f"已归档 {n} 个文件: {path}")



def _ceds_eht_scale(a, surf):
    """--eht-scale of ceds: the same factors on every built-in EHT surface (DFT and GP surfaces are not touched)."""
    from . import ehtscale as ES
    try:
        k = ES.parse(getattr(a, "eht_scale", "1"))
    except ValueError as e:
        raise SystemExit(str(e))
    eht = {id(s_): s_ for s_ in (surf or {}).values() if getattr(s_, "source", "") == "eht"}
    for s_ in eht.values():
        s_.k = dict(k)
    if eht and not ES.is_unit(k):
        print(f"  EHT surfaces: {ES.label(k)}")

def cmd_ceds(a):
    """CEDS：晶体局域势 MC → σ_V(T) → TLT μ(T)。"""
    import matplotlib
    matplotlib.use("Agg")
    from .ceds import (CEDS, EHTSurface, PairPotential, cif_ueq, export_csv, summary_table, surfaces_from_project,
                       temperature_series)
    from .crystal import find_molecules, read_cif
    crys = read_cif(a.cif)
    mols = find_molecules(crys)
    proj = None
    if a.project:
        from .scanflow import ScanProject
        proj = ScanProject(a.project)
    mono = (proj.symbols, proj.Y) if proj and sorted(proj.symbols) == sorted(mols[0]["symbols"]) else None
    frame = proj.frame if proj else a.frame
    if a.monomer:
        mono = _read_monomer(a.monomer, frame)
        if sorted(mono[0]) != sorted(mols[0]["symbols"]):
            raise SystemExit(f"--monomer 的组成与晶体中的分子不同")
    ce = CEDS(crys, mols, cutoff=a.cutoff, monomer=mono, potential=PairPotential(scale=a.scale), frame=frame)
    print(f"{len(ce.pairs)} 个唯一二聚体；特征标 {ce.characters}；分子坐标系 {'共轭主体' if frame == 'core' else '全部重原子'}")
    for n_ in ce.notes:
        print("[提示]", n_)
    temps = [float(x) for x in a.temps.replace(",", " ").split()]
    target = a.ueq or (cif_ueq(a.cif) if a.ueq_from_cif else None)
    if target and a.action in ("md", "traj"):
        print(f"[提示] MD 不做 U_eq 校准；晶体学 U_eq = {target:.4f} Å² 只作对照")
    elif target:
        h = ce.calibrate(target, T=temps[-1])
        print(f"势能缩放 {h[0][0]:.3f} → {h[-1][0]:.3f}，U_eq {h[0][1]:.4f} → {h[-1][1]:.4f} Å² (目标 {target:.4f})")
    if a.action == "local":
        if not proj:
            raise SystemExit("生成局域扫描需要 --project")
        if a.md_half:
            from .rigidmd import RigidCrystalMD, load_frames, md_half, run_temperature
            sc = tuple(int(x) for x in a.supercell.replace(",", " ").split())
            md = RigidCrystalMD(ce.crys, ce.frames, mono or (proj.symbols, proj.Y), sc, rc=a.md_rc, r_sw=a.md_rc - 1.0,
                                charges=_md_charges(a, mono or (proj.symbols, proj.Y)))
            if a.traj:
                fr = load_frames(a.traj)
            else:
                print(f"运行 MD 确定扫描范围：T = {temps[-1]:g} K，超胞 {'×'.join(map(str, sc))} ({md.N} 个分子) …", flush=True)
                fr = run_temperature(md, temps[-1], dict(equil_ps=a.md_equil, prod_ps=a.md_prod, dt=a.md_dt,
                                                         every=a.md_every))
                if a.save_traj:
                    import os
                    os.makedirs(a.save_traj, exist_ok=True)
                    md.save(os.path.join(a.save_traj, f"md_{temps[-1]:g}K.npz"), fr)
            mc_half = ce.suggest_half(T=temps[-1])
            half = {g: h for g, h in md_half(ce, md, fr, set(mc_half), k=a.md_k).items()}
            print(f"扫描范围 = ±{a.md_k:g}σ (全晶体 MD)")
        else:
            half = ce.suggest_half(T=temps[-1])
        if a.pairs:
            if a.pairs.strip().lower() == "parallel":
                want = {p["gid"] for p in ce.pairs if p["r_centroid"] < 7.0 and abs(p["center"]["roll"]) < 5.0}
            else:
                want = {int(x) for x in a.pairs.replace(",", " ").split()}
            half = {g: h for g, h in half.items() if g in want}
        print(f"{'组':<4}{'r/Å':>8}{'z':>8}{'Δx':>8}{'Δy':>8}{'φ':>8}")
        for p in ce.pairs:
            q = p["center"]
            print(f"G{p['gid']:<3}{p['r_centroid']:8.3f}{q['z']:8.2f}{q['dx']:8.2f}{q['dy']:8.2f}{q['roll']:8.2f}"
                  + ("   ← 局域扫描" if p["gid"] in half else ""))
        cen = {g: c for g, c in ce.centers().items() if g in half}
        lv = a.level or next(iter(proj.meta["levels"]))
        info = proj.add_local(a.name, lv, cen, n=a.n_local, half=half)
        print(f"局域扫描 {a.name}: {len(half)} 个二聚体，{info['n_computed']} 个构型；批处理 {', '.join(info['batches'])}")
        for g, hh in half.items():
            print(f"  G{g}: " + ", ".join(f"{k} ±{v:.2f}" for k, v in hh.items()))
        return
    if a.action == "snapshots":
        _ceds_snapshots(a, ce, proj, temps, mono)
        return
    if a.action == "al":
        _ceds_al(a, ce, proj, temps, mono)
        return
    if a.g_csv or a.local_csv:
        from .ceds import combined_surfaces, local_surfaces_from_csv, product_surfaces
        prod = (product_surfaces(ce, a.g_csv, a.fdx_csv, a.slip_csv, a.dy_line, a.model, a.gphi_csv or ())
                if a.g_csv else {})
        loc = local_surfaces_from_csv(ce, a.local_csv) if a.local_csv else {}
        surf, why = combined_surfaces(ce, proj if a.source == "project" else None, a.level, prod, a.eht_fallback, loc)
        for g, w in why.items():
            print(f"  G{g}: {w}")
        if a.action == "run" and not a.sigma_only and len(surf) < len([p for p in ce.pairs if p["r_centroid"] < 7.0]):
            print("[提示] 部分近邻二聚体没有曲面 (例如平行二聚体)，TLT 不完整：只输出 σ_V。平行二聚体可用 "
                  "ceds local 生成局域扫描后加 --project 一起使用 (加 --sigma-only 可省略此提示)")
            a.sigma_only = True
        if a.action in ("md", "traj") and len(surf) < len([p for p in ce.pairs if p["r_centroid"] < 7.0]):
            print("[提示] 部分近邻二聚体没有曲面，TLT 只包含有曲面的键 (μ 偏低或方向不完整)；σ_V 不受影响")
    elif a.source == "eht" or not proj:
        s_ = {m: EHTSurface(ce.sym, ce.Y, mirror=m) for m in (False, True)}
        surf = {p["gid"]: s_[bool(p.get("mirror"))] for p in ce.pairs}
    else:
        surf, why = surfaces_from_project(proj, ce, level=a.level, eht_fallback=a.eht_fallback)
        for g, w in why.items():
            print(f"  G{g}: {w}")
    _ceds_eht_scale(a, surf)
    if a.al_surfaces:
        if not proj:
            raise SystemExit("--al-surfaces 需要 --project")
        from .alsurface import ALRun
        run = ALRun(proj, a.al_surfaces)
        if not run.exists:
            raise SystemExit(f"项目中没有主动学习任务 {a.al_surfaces}")
        gp = run.surfaces(ce)
        surf = dict(surf or {})
        surf.update(gp)
        for g, s_ in gp.items():
            print(f"  G{g}: {s_.describe()}")
    if a.action == "md":
        _ceds_md(a, ce, surf, temps, mono)
        return
    if a.action == "traj":
        _ceds_traj(a, ce, surf, temps)
        return
    if a.action == "phonons":
        _ceds_phonons(a, ce, surf, temps, mono)
        return
    if a.action == "validate":
        _ceds_validate(a, ce, proj, surf)
        return
    if a.sigma_only:
        res_T = {}
        for T in temps:
            res_T[T] = ce.run(surf, T, n_samples=a.samples)
            for c in ("hole", "electron"):
                print(f"\n[{c}] T = {T:g} K")
                print(summary_table(ce, res_T[T], c))
        if a.out:
            export_csv(ce, res_T, a.out)
            print("已写出", a.out)
        return
    rows = temperature_series(ce, surf, temps, hbar_tau=a.htau / 1000, n_samples=a.samples, local=_local_spec(a))
    for c in ("hole", "electron"):
        print(f"\n[{c}] T = {temps[-1]:g} K")
        print(summary_table(ce, rows[-1]["res"], c))
    print(f"\n{'T/K':>6}{'mu_h':>10}{'mu_h(s=0)':>11}{'mu_e':>10}{'mu_e(s=0)':>11}")
    for r in rows:
        print(f"{r['T']:6.0f}{r['mu_hole']:10.3g}{r['mu_static_hole']:11.3g}{r['mu_electron']:10.3g}{r['mu_static_electron']:11.3g}")
    from .periodic_layer import audit_lines
    for line in audit_lines(rows):
        print(line)
    _print_local(rows)
    if a.out:
        export_csv(ce, {r["T"]: r["res"] for r in rows}, a.out, rows)
        print("已写出", a.out)


def cmd_polar(a):
    """极化位点能：固态极化能 P±、各独立分子的位点能差、MD 快照的热涨落 σ_E。"""
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    plt.rcParams.update({"font.sans-serif": ["Microsoft YaHei", "SimHei", "PingFang SC", "Noto Sans CJK SC",
                                             "DejaVu Sans"], "axes.unicode_minus": False})
    from . import polar as P
    from .ceds import CEDS
    from .crystal import find_molecules, read_cif
    crys = read_cif(a.cif)
    mols = find_molecules(crys)
    mono = _read_monomer(a.monomer, a.frame) if a.monomer else None
    if mono and sorted(mono[0]) != sorted(mols[0]["symbols"]):
        raise SystemExit("--monomer 的组成与晶体中的分子不同")
    ce = CEDS(crys, mols, cutoff=4.0, monomer=mono, frame=a.frame)
    if a.gjf:
        for f in P.write_charge_inputs(ce.sym, ce.Y, a.gjf, level=a.level or "B3LYP/6-31G(d)"):
            print("已生成", f)
        return
    ch = P.charge_set(ce.sym, ce.Y, a.neutral, a.cation, a.anion)
    _attach_multipoles(P, ch, ce.sym, ce.Y, a.multipoles)
    table = None
    if a.alpha_mean or a.polar_log:
        target = a.alpha_mean or float(np.trace(P.read_polarizability(a.polar_log)) / 3)
        table, s = P.scale_alpha(ce.sym, ce.Y, target)
        print(f"原子极化率缩放 ×{s:.3f}，分子平均极化率 = {target:.1f} Å³")
    radii = [float(x) for x in a.radii.replace(",", " ").split()]
    say = (lambda m: print("  " + m, flush=True)) if not a.quiet else None
    pr = None
    if a.pair or a.pair_only:
        if not 1 <= a.pair_center <= len(ce.frames):
            raise SystemExit(f"--pair-center must be between 1 and {len(ce.frames)}")
        pr = P.pair_energies(crys["lattice"], ce.frames, ce.sym, ce.Y, ch, a.pair_center - 1, a.pair_r, a.pair_dmax,
                             table, max_pairs=a.pair_max, on_progress=say)
        if a.pair_only:
            print(P.pair_text(pr))
            _polar_pair_out(P, pr, a.out, None)
            return
    res = P.site_energies(crys["lattice"], ce.frames, ce.sym, ce.Y, ch, radii, table, on_progress=say)
    md = None
    if a.traj:
        tr = P.load_traj(a.traj)
        chm = P.charge_set(tr["symbols"], tr["Y"], a.neutral, a.cation, a.anion)
        if a.multipoles:
            chm["mp"] = P.multipole_set(tr["symbols"], tr["Y"], a.multipoles)
        md = P.md_site_energies(tr, chm, a.md_frames, a.md_centers, a.md_r, nk=len(ce.frames), alpha_table=table,
                                on_progress=say)
    lv = P.solid_levels(res, a.ip_gas, a.ea_gas)
    print(P.summary_text(res, lv, md))
    if pr:
        print(P.pair_text(pr, lv))
        _polar_pair_out(P, pr, a.out, lv)
    if a.out:
        P.export_csv(res, a.out, md, lv)
        fig, axs = plt.subplots(1, 2 if md else 1, figsize=(10 if md else 5.5, 4.2), squeeze=False)
        P.plot_extrapolation(axs[0, 0], res)
        if md:
            P.plot_md_hist(axs[0, 1], md)
        fig.tight_layout()
        fig.savefig(str(Path(a.out).with_suffix(".png")), dpi=200)
        print("已写出", a.out, "与", Path(a.out).with_suffix(".png").name)


def _attach_multipoles(P, ch, sym, Y, path):
    if not path:
        return
    ch["mp"] = P.multipole_set(sym, Y, path)
    m = ch["mp"]
    print(f"Distributed multipoles (charge + dipole + quadrupole) for the permanent field: {os.path.basename(path)}, "
          f"total charge {m['q_total']:+.3f} e, dipole {m['dipole_D']:.2f} D, atom match RMSD {m['rmsd']:.2f} Å")
    if abs(m["q_total"]) > 0.05:
        print("  note: the multipoles are not those of a neutral molecule")


def _polar_pair_out(P, pr, out, levels):
    if not out:
        return
    import matplotlib.pyplot as plt
    base = Path(out)
    csv_path = base.with_name(base.stem + "_pairs.csv")
    P.export_pairs_csv(pr, str(csv_path), levels)
    fig, ax = plt.subplots(figsize=(5.5, 4.2))
    P.plot_pairs(ax, pr)
    fig.tight_layout()
    png = base.with_name(base.stem + "_pairs.png")
    fig.savefig(str(png), dpi=200)
    plt.close(fig)
    print("Written: " + str(csv_path) + ", " + png.name)


def _element_map(text):
    out = {}
    for item in (text or "").replace(";", ",").split(","):
        if "=" in item:
            k, v = item.split("=", 1)
            out[k.strip()] = v.strip()
    return out


def cmd_cif2gro(a):
    """晶体超胞写成 .gro (GROMACS 起始结构 / 形貌流程测试)。"""
    from .ceds import CEDS
    from .crystal import find_molecules, read_cif
    from .morphology import crystal_frame, write_gro
    crys = read_cif(a.cif)
    mols = find_molecules(crys)
    mono = _read_monomer(a.monomer, a.frame) if a.monomer else None
    ce = CEDS(crys, mols, cutoff=4.0, monomer=mono, frame=a.frame)
    sc = tuple(int(x) for x in a.supercell.replace(",", " ").split())
    fr = crystal_frame(crys["lattice"], ce.frames, ce.sym, ce.Y, sc, a.resname)
    write_gro(a.out, [fr])
    print(f"已写出 {a.out}：{len(fr['X'])} 个原子，{len(fr['X']) // len(ce.sym)} 个分子 (残基名 {a.resname})")


def cmd_morph(a):
    """MD 形貌 (GROMACS) → 映射 → 近邻 → J → 位点能 → KMC。"""
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    plt.rcParams.update({"font.sans-serif": ["Microsoft YaHei", "SimHei", "PingFang SC", "Noto Sans CJK SC",
                                             "DejaVu Sans"], "axes.unicode_minus": False})
    from . import morphology as Mo
    from .polar import charge_set
    say = (lambda m: print("  " + m, flush=True)) if not a.quiet else None
    frames = Mo.read_trajectory(a.gro, a.traj or None, {a.frame})
    if not frames:
        raise SystemExit(f"形貌中没有这一帧 (序号 {a.frame})")
    sym, Y = _read_monomer(a.monomer)
    m = Mo.Morphology(frames[0], sym, Y, a.resname or None, _element_map(a.elements), a.geometry)
    m.neighbors(a.cutoff)
    if a.import_j:
        print(f"读入 {m.import_couplings(a.import_j)} 个转移积分：{a.import_j}")
    elif a.coupling == "eht":
        m.couplings_eht(say)
    elif a.coupling == "zindo":
        m.couplings_zindo(a.zindo_orbitals or None, (a.degeneracy or 0) / 1000, say)
    if a.export_dimers:
        if a.calib_pairs:
            idx = m.calibration_pairs(a.calib_pairs)
        else:
            idx = range(min(len(m.pairs), a.max_pairs)) if a.max_pairs else None
        lvl = (a.level or "B3LYP/6-31G(d)").split("/")
        made = m.export_dimers(a.export_dimers, idx, method=lvl[0], basis=lvl[1] if len(lvl) > 1 else "6-31G(d)")
        print(f"已为 {len(made)} 个近邻对写出 Gaussian 投影法输入：{a.export_dimers}"
              + ("  (按 |J| 分布挑选，用于 --calibrate)" if a.calib_pairs else ""))
    if a.collect_dft:
        print(f"读回 {m.collect_dft(a.collect_dft)} 对 Gaussian 结果 (直接替换这些对的 J)")
    if a.calibrate or a.calibrate_csv:
        ref = m.read_dft(a.calibrate) if a.calibrate else m.read_couplings_csv(a.calibrate_csv)
        print(f"读入 {len(ref)} 对参考转移积分，校准 {m.J_raw_source if getattr(m, 'J_raw', None) is not None else ''}：")
        m.calibrate(ref, replace=not a.calib_no_replace)
        print("  " + m.calibration_text().replace("\n", "\n  "))
    elif a.scale_h is not None or a.scale_e is not None:
        m.calibrate_scale(a.scale_h if a.scale_h is not None else 1.0, a.scale_e if a.scale_e is not None else 1.0)
        print("  " + m.calibration_text().replace("\n", "\n  "))
    if a.site_energy != "none":
        ch = charge_set(sym, Y, a.neutral, a.cation, a.anion)
        if a.multipoles:
            if a.site_energy != "polar":
                raise SystemExit("--multipoles needs --site-energy polar")
            from . import polar as P
            _attach_multipoles(P, ch, sym, Y, a.multipoles)
        m.site_energies(ch, a.site_energy, a.site_r or None, on_progress=say)
    print(m.summary())
    kres = {}
    if getattr(m, "J", None) is not None and (a.lam_h or a.lam_e):
        for car, lam in (("hole", a.lam_h), ("electron", a.lam_e)):
            if not lam:
                continue
            r0 = m.kmc(car, lam, a.temp, 0.0, a.walkers, a.steps, use_energies=False)
            line = f"{'空穴' if car == 'hole' else '电子'} KMC (T = {a.temp:g} K, λ = {lam * 1000:.0f} meV)：只有 J 的无序 μ = {r0['mu_avg']:.3g}"
            if getattr(m, "E", None) is not None:
                r1 = m.kmc(car, lam, a.temp, 0.0, a.walkers, a.steps)
                line += f"；加位点能 μ = {r1['mu_avg']:.3g} ± {3 * r1['err']:.2g}"
                kres[car] = (r0, r1)
                if a.field:
                    rf = m.kmc(car, lam, a.temp, a.field, a.walkers, a.steps)
                    line += f"；场迁移率 ({a.field:g} V/cm) μ = {rf['mu_avg']:.3g}"
            line += " cm²/Vs"
            print(line)
    if a.out:
        files = m.export(a.out)
        fig = plt.figure(figsize=(9.5, 7))
        Mo.plot_overview(fig, m)
        fig.savefig(a.out + ".png", dpi=200)
        print("已写出", ", ".join(Path(f).name for f in files), "与", Path(a.out + ".png").name)


def _crystal_pairs(crys, frames, sym, Y, cutoff=4.0):
    """晶体中的全部不等价近邻对 (按质心距离去重)：[(名称, Xa, Xb)]。"""
    from .morphology import Morphology, crystal_frame
    m = Morphology(crystal_frame(crys["lattice"], frames, sym, Y, (3, 3, 2), "MOL"), sym, Y)
    m.neighbors(cutoff)
    seen, out = set(), []
    for k, (i, j, n, v, dm) in enumerate(m.pairs):
        key = round(float(np.linalg.norm(v)), 2)
        if key in seen:
            continue
        seen.add(key)
        a, b = m.pair_atoms(k)
        out.append((f"crystal_{key:.2f}", a, b))
    return out


def cmd_zindo(a):
    """ZINDO/MOO 转移积分：单个二聚体、检验集输入与结果汇总。"""
    from . import zindo as Z
    deg = (a.degeneracy or 0.0) / 1000
    if a.action == "pair":
        from .gaussian_io import read_geometry
        at = read_geometry(a.dimer)
        n = a.na or len(at) // 2
        sa = [x[0] for x in at[:n]]
        sb = [x[0] for x in at[n:]]
        Xa = np.array([x[1:] for x in at[:n]], float)
        Xb = np.array([x[1:] for x in at[n:]], float)
        moo = Z.MOO(sa, Xa, a.orbitals or None, deg)
        j = moo.coupling_atoms(Xa, Xb, sym_b=sb)
        Xb = moo._ordered(Xb, sb)
        print(f"单体轨道：{moo.source}")
        print(f"ZINDO/MOO        空穴 {1000 * j['hole']:9.3f}  电子 {1000 * j['electron']:9.3f} meV")
        if not a.orbitals:
            jd = Z.dimer_projection(sa, Xa, Xb, deg)
            print(f"二聚体 INDO/S 投影 空穴 {1000 * jd['hole']:9.3f}  电子 {1000 * jd['electron']:9.3f} meV")
        return
    if a.action == "bench-inputs":
        from .ceds import CEDS
        from .crystal import find_molecules, read_cif
        if not a.cif:
            raise SystemExit("bench-inputs 需要 --cif")
        crys = read_cif(a.cif)
        mols = find_molecules(crys)
        mono = _read_monomer(a.monomer, a.frame) if a.monomer else None
        ce = CEDS(crys, mols, cutoff=4.0, monomer=mono, frame=a.frame)
        cases = Z.benchmark_set(ce.sym, ce.Y, _crystal_pairs(crys, ce.frames, ce.sym, ce.Y, a.cutoff))
        names = Z.write_benchmark_inputs(a.out, ce.sym, cases, ce.Y, a.level or "B3LYP/6-31G(d)")
        print(f"已写出 {len(names)} 个检验构型到 {a.out}：{', '.join(names)}")
        print("每个构型：Gaussian ZINDO (zindo_A/B/AB) 与 DFT 投影法 (dft_A/B/AB)；另有参考单体 mono_zindo.gjf。"
              "在 Windows 上运行 run_all.bat，然后用 zindo bench --dir 汇总")
        return
    if a.action == "bench":
        import csv
        import matplotlib
        matplotlib.use("Agg")
        import matplotlib.pyplot as plt
        plt.rcParams.update({"font.sans-serif": ["Microsoft YaHei", "SimHei", "PingFang SC", "Noto Sans CJK SC",
                                                 "DejaVu Sans"], "axes.unicode_minus": False})
        rows = Z.collect_benchmark(a.dir, deg)
        keys = ["case", "r_com_A"] + [f"{k}_{c}" for k, _ in Z.BENCH_COLS for c in ("h", "e")] + ["gauss_orth_dev"]
        out = a.out or str(Path(a.dir) / "zindo_benchmark.csv")
        with open(out, "w", newline="", encoding="utf-8-sig") as fh:
            w = csv.writer(fh)
            w.writerow(keys)
            for r in rows:
                w.writerow([r.get(k, "") if isinstance(r.get(k, ""), str) else
                            (f"{r[k]:.4f}" if k in r and r[k] is not None else "") for k in keys])
        print(f"{'构型':<18}" + "".join(f"{k:>14}" for k, _ in Z.BENCH_COLS) + "   (空穴 J / meV)")
        for r in rows:
            print(f"{r['case']:<18}" + "".join(f"{r[k + '_h']:14.2f}" if r.get(k + "_h") is not None else f"{'—':>14}"
                                                for k, _ in Z.BENCH_COLS))
        fig, axs = plt.subplots(1, 2, figsize=(11.5, 5.6))
        st = Z.plot_benchmark(axs, rows)
        if st:
            print(f"\n相对 {dict(Z.BENCH_COLS)[st[0]['ref']]} 的 |J|：斜率 k 为过原点拟合；相对误差只计 |J_ref| > 20 meV 的对")
        for c in ("h", "e"):
            for s_ in [x for x in st if x["carrier"] == c]:
                print(f"  {Z.CARRIER_LABEL[c]}  {s_['method']:<28} k {s_['slope']:.3f}  R² {s_['R2']:.3f}  "
                      f"MAE {s_['MAE_meV']:5.1f} meV  相对误差 {100 * s_['rel_err']:3.0f}%  "
                      f"(按 k 缩放后 {100 * s_['rel_err_scaled']:3.0f}%)  n = {s_['n']}")
        fig.tight_layout()
        fig.savefig(str(Path(out).with_suffix(".png")), dpi=200)
        print("已写出", out, "与", Path(out).with_suffix(".png").name)


def _read_monomer(path, frame="all"):
    """单体：xyz / gjf / log，或扫描项目的 project.json (其中的 DFT 优化单体)。转到分子坐标系。"""
    import json
    from .surrogate import frame_atoms, molecular_frame
    if str(path).lower().endswith(".json"):
        m = json.load(open(path, encoding="utf-8"))["monomer"]
        sym, X = list(m["symbols"]), np.asarray(m["Y"], float)
    else:
        from .gaussian_io import read_geometry
        atoms = read_geometry(path)
        sym, X = [a_[0] for a_ in atoms], np.array([a_[1:] for a_ in atoms], float)
    Y, _, ax, cen = molecular_frame(sym, X, frame_atoms(sym, X, frame))
    if np.linalg.norm(cen) < 1e-3 and np.allclose(np.abs(ax), np.eye(3), atol=1e-4):
        Y = X.copy()                     # 已在分子坐标系中 (如 project.json / mono_frame.xyz)：原样保留
    return sym, Y


def _md_charges(a, monomer):
    """--md-charges：Gaussian 输出中的原子电荷 (ESP 优先)，按单体原子顺序；未给出时返回 None (用默认力场电荷)。"""
    path = getattr(a, "md_charges", None)
    if not path:
        return None
    from .polar import charges_from_log
    sym, Y = monomer
    q, kind, rmsd = charges_from_log(sym, Y, path)
    print(f"MD 原子电荷：{Path(path).name} 的 {kind} 电荷 ({len(q)} 个原子，与单体对应 RMSD {rmsd:.2f} Å)", flush=True)
    if rmsd > 0.3:
        print("  [注意] 电荷文件的几何与单体差别较大，请确认是同一分子", flush=True)
    return q


def _md_pairs(a, ce):
    if a.pairs.strip():
        if a.pairs.strip().lower() == "parallel":
            return {p["gid"] for p in ce.pairs if p["r_centroid"] < 7.0 and abs(p["center"]["roll"]) < 5.0}
        return {int(x) for x in a.pairs.replace(",", " ").split()}
    return {p["gid"] for p in ce.pairs if p["r_centroid"] < 7.0}


def _ceds_snapshots(a, ce, proj, temps, mono):
    """ceds snapshots：从 MD 轨迹取二聚体构型，写成扫描项目中的 ADF 批处理 (逐帧直接计算 V)。"""
    from .rigidmd import RigidCrystalMD, load_frames, run_temperature, snapshot_configs
    if proj is None:
        raise SystemExit("ceds snapshots 需要 --project")
    if mono is not None and sorted(mono[0]) == sorted(proj.symbols) and not np.allclose(np.asarray(mono[1]), proj.Y):
        print("[提示] --monomer 与扫描项目的单体不同；构型按项目单体生成，MD 用 --monomer 的单体")
    sc = tuple(int(x) for x in a.supercell.replace(",", " ").split())
    md = RigidCrystalMD(ce.crys, ce.frames, mono or (proj.symbols, proj.Y), sc, rc=a.md_rc, r_sw=a.md_rc - 1.0,
                                charges=_md_charges(a, mono or (proj.symbols, proj.Y)))
    T = temps[-1]
    if a.traj:
        fr = load_frames(a.traj)
        if fr["c"].shape[1] != md.N:
            raise SystemExit(f"轨迹中有 {fr['c'].shape[1]} 个分子，与超胞 {sc} ({md.N} 个) 不符")
        src = a.traj
    else:
        print(f"运行 MD：T = {T:g} K，超胞 {'×'.join(map(str, sc))} ({md.N} 个分子)，{a.md_equil:g} + {a.md_prod:g} ps …",
              flush=True)
        fr = run_temperature(md, T, dict(equil_ps=a.md_equil, prod_ps=a.md_prod, dt=a.md_dt, every=a.md_every))
        src = "md"
        if a.save_traj:
            import os
            os.makedirs(a.save_traj, exist_ok=True)
            md.save(os.path.join(a.save_traj, f"md_{T:g}K.npz"), fr)
    gids = _md_pairs(a, ce)
    cfgs = snapshot_configs(ce, md, fr, gids, n_per_pair=a.n_snap)
    lv = a.level or next(iter(proj.meta["levels"]))
    info = proj.add_md_snapshots(a.name, lv, cfgs, info={"T": T, "n_per_pair": a.n_snap, "pairs": sorted(gids),
                                                         "supercell": list(sc), "trajectory": src,
                                                         "n_frames": int(len(fr["c"]))})
    print(f"MD 快照 {a.name}: {len(gids)} 个二聚体 × {a.n_snap} 个构型 = {info['n_computed']} 个 ADF 任务 (层级 {lv})；"
          f"批处理 {', '.join(info['batches'])}")
    print("在 ADFjobs 中运行这些批处理，收集结果后用 ceds validate 与耦合曲面比较")


def _ceds_al(a, ce, proj, temps, mono):
    """ceds al：主动学习耦合曲面。第一次运行：全晶体 MD → 候选池 → 第 1 轮 ADF 批处理；之后每次运行：
    读回已完成的结果，拟合 GP，按 σ_V 的后验不确定度判断收敛，未收敛的近邻对选出下一批写成新一轮。"""
    from .alsurface import CI_INFLATE_DELTA, ALRun, al_report
    if proj is None:
        raise SystemExit("ceds al 需要 --project 与 --name")
    a.al_mu_target_set = getattr(a, "al_mu_target", None) is not None
    if not a.al_mu_target_set:
        a.al_mu_target = 0.01
    run = ALRun(proj, a.name)
    if not run.exists and getattr(a, "al_calib_report", False):
        raise SystemExit(f"项目中没有主动学习任务 {a.name}：--al-calib-report 只用于已有的任务 (检查 --project 与 --name)")
    if not run.exists:
        from .rigidmd import RigidCrystalMD, load_frames, run_temperature, snapshot_configs
        sc = tuple(int(x) for x in a.supercell.replace(",", " ").split())
        md = RigidCrystalMD(ce.crys, ce.frames, mono or (proj.symbols, proj.Y), sc, rc=a.md_rc, r_sw=a.md_rc - 1.0,
                                charges=_md_charges(a, mono or (proj.symbols, proj.Y)))
        T = temps[-1]
        if a.traj:
            fr = load_frames(a.traj)
            if fr["c"].shape[1] != md.N:
                raise SystemExit(f"轨迹中有 {fr['c'].shape[1]} 个分子，与超胞 {sc} ({md.N} 个) 不符")
        else:
            print(f"运行 MD 生成候选构型：T = {T:g} K，超胞 {'×'.join(map(str, sc))} ({md.N} 个分子) …", flush=True)
            fr = run_temperature(md, T, dict(equil_ps=a.md_equil, prod_ps=a.md_prod, dt=a.md_dt, every=a.md_every))
            run.dir.mkdir(parents=True, exist_ok=True)
            md.save(str(run.dir / f"{a.name}_md_{T:g}K.npz"), fr)
        gids = _md_pairs(a, ce)
        cfgs = snapshot_configs(ce, md, fr, gids, n_per_pair=a.al_pool)
        lv = a.level or next(iter(proj.meta["levels"]))
        seeds = [x for x in (a.al_seed or "").replace(",", " ").split() if x]
        for sname in seeds:
            if sname not in proj.meta.get("scans", {}):
                raise SystemExit(f"种子扫描 {sname} 不在项目中 (已有: {', '.join(proj.meta.get('scans', {})) or '无'})")
        info = run.start(ce, cfgs, lv, T, init=a.al_init, batch=a.al_batch, target=a.al_target,
                         info={"supercell": list(sc), "n_frames": int(len(fr["c"]))}, seeds=seeds, abs_floor=a.al_abs,
                         delta=a.al_delta != "off", goal="mu" if a.al_goal == "mu" else "sigma",
                         mu_target=a.al_mu_target, hbar_tau=a.htau / 1000.0)
        print(f"主动学习 {a.name}：{len(gids)} 个近邻对，候选池每对 {a.al_pool} 个 MD 构型；"
              + ("Δ-学习 (EHT 基线 + GP)" if run.delta else "GP (常数均值)")
              + (f"；以迁移率为目标 (μ 的 95% 区间半宽 ≤ {100 * a.al_mu_target:g}%)" if run.goal == "mu" else ""))
        if "seeded" in info:
            print("种子数据 (已算完的构型): " + ", ".join(f"G{g} {n} 个" for g, n in sorted(info["seeded"].items())) + "\n")
            print(al_report(info["rows"]))
            if not info["scan"]:
                print("\n种子数据已足够，全部近邻对已收敛。用这些曲面计算 μ(T)：")
                print(f"  python -m mobility_tool ceds md --cif {a.cif} --project {a.project} --al-surfaces {a.name}")
                return
        print(f"第 1 轮 {info['n']} 个 ADF 任务 → 扫描 {info['scan']}，批处理 {', '.join(info['batches'])}")
        print("在 ADFjobs 中运行这些批处理；算完后再次运行同一条命令，软件会拟合并给出下一轮 (或报告收敛)")
        return
    if a.al_delta in ("on", "off") and run.delta != (a.al_delta == "on"):
        run.set_delta(a.al_delta == "on")
        print(f"已{'开启' if run.delta else '关闭'} Δ-学习 (EHT 基线)；已算的 DFT 数据全部保留，从这一轮起按新曲面拟合与选点\n")
    if a.al_goal in ("sigma", "mu") and (run.goal != a.al_goal or (a.al_goal == "mu" and a.al_mu_target_set)):
        run.set_goal(a.al_goal, a.al_mu_target if a.al_goal == "mu" else None)
        print(f"选点与停止判据改为{'迁移率 μ 的后验区间' if run.goal == 'mu' else '各近邻对 σ_V 的后验区间'}；"
              "已算的 DFT 数据全部保留\n")
    if a.al_calib in ("fixed", "loo") and run.calib != a.al_calib:
        run.set_calib(a.al_calib)
        print("区间校准改为" + ("每个近邻对的留一法残差 (c = 标准化留一残差的均方根，≥ 1)" if a.al_calib == "loo"
                                else f"固定因子 c = {CI_INFLATE_DELTA:g}") + "；已算的 DFT 数据全部保留\n")
    if getattr(a, "al_calib_report", False):
        import json as _json
        from .alsurface import calib_report
        surf = run.surfaces(ce)
        _, thermal = run.pool()
        cr, txt = calib_report(surf, thermal)
        print("\n区间校准检查 (留一法：每次去掉一个 DFT 构型及其对称像)：")
        print(txt)
        fn = str(run.dir / f"{a.name}_calib_report.json")
        with open(fn, "w", encoding="utf-8") as fh:
            _json.dump(cr, fh, indent=1, ensure_ascii=False)
        print(f"已写出 {fn}")
        print("只做了报告：没有写出新一轮，也没有改变主动学习的状态")
        return
    rebuilt = run.rebuild_missing()
    if rebuilt:
        print(f"[提示] 扫描目录 {', '.join(rebuilt)} 不存在 (被删除？)：已按保存的选点重新写出 (构型与编号不变)。"
              "运行其中的批处理，算完后再运行本命令\n")
    try:
        rows, new = run.step(ce, force=a.force)
    except ValueError as e:
        raise SystemExit(str(e))
    if run.delta:
        chk = run.baseline_check(run.records()[0])
        if chk:
            print("EHT 基线与已算 DFT 的相关性：" + "；".join(
                f"G{g} " + "/".join(f"{v['r']:.2f}" for v in cc.values()) for g, cc in sorted(chk.items())))
            bad = [g for g, cc in chk.items() if any(v["r"] < 0.8 for v in cc.values())]
            if bad:
                print(f"[提示] {', '.join(f'G{g}' for g in bad)} 的 EHT 基线相关性低 (r < 0.8)，Δ-学习的优势会变小；"
                      "曲面仍然正确 (GP 学习全部差值)，必要时可用 --al-delta off 对比")
    crit = (f"μ 的 95% 区间半宽 ≤ {100 * run.state.get('mu_target', 0.01):g}%" if run.goal == "mu"
            else f"σ_V 的 95% 区间半宽 ≤ {100 * run.state['target']:.0f}%")
    print(f"主动学习 {a.name}：第 {len(run.state['rounds']) - (1 if new else 0)} 轮结果 (收敛判据：{crit})\n")
    print(al_report(rows))
    if getattr(run, "last_mu", None):
        lm = run.last_mu
        print(f"\nTLT 迁移率 ({run.state['T']:g} K, ħ/τ = {1000 * run.state.get('hbar_tau', 0.005):g} meV，线性化后验)：" + "；".join(
            f"{'空穴' if c == 'hole' else '电子'} {lm['mu'][c]:.3g} cm²/Vs ± {100 * lm['half'][c]:.1f}%" for c in lm["mu"]))
    if new:
        print(f"\n下一轮：{new['n']} 个 ADF 任务 → 扫描 {new['scan']}，批处理 {', '.join(new['batches'])}")
    else:
        n = sum(r["n"] for r in rows)
        print(f"\n全部近邻对已收敛，共 {n} 个 DFT 计算。")
        if a.al_mu_draws > 0:
            print(f"耦合曲面不确定度 → TLT 迁移率 ({run.state['T']:g} K, ħ/τ = {a.htau:g} meV, "
                  f"{a.al_mu_draws} 次后验抽样) …", flush=True)
            ci = run.mu_ci(ce, hbar_tau=a.htau / 1000.0, n_draws=a.al_mu_draws)
            for c, v in ci.items():
                print(f"  {'空穴' if c == 'hole' else '电子'} μ = {v['mu']:.3g} cm²/Vs  (95% 区间 {v['lo']:.3g} – {v['hi']:.3g}，"
                      f"仅含耦合曲面误差)")
        print("用这些曲面计算 μ(T)：")
        print(f"  python -m mobility_tool ceds md --cif {a.cif} --project {a.project} --al-surfaces {a.name}")
    if a.al_budget:
        from .alsurface import budget_report, error_budget
        sE = {}
        for c, x in zip(("hole", "electron"), (a.al_budget_sigma_e or "").replace(",", " ").split()):
            sE[c] = float(x) / 1000.0
        surf = run.surfaces(ce)
        _, thermal = run.pool()
        print(f"\n误差预算 ({run.state['T']:g} K, ħ/τ = {a.htau:g} meV，每项只改变一个因素) …", flush=True)
        b = error_budget(ce, surf, {g: thermal[g] for g in surf}, run.state["T"], a.htau / 1000.0, sigma_E=sE or None,
                         n_boot=a.al_budget, n_seeds=8)
        print(budget_report(b))
        print("± 为 95% 区间相对半宽 (数值误差)；× 为改用该参数 / 模型后 μ 的比值。\n"
              "热运动样本一项对应主动学习的热样本数；ceds md --al-surfaces 用整段轨迹，这一项随样本数约按 1/√N 减小，"
              "TLT 无序实现一项随实现数按 1/√n 减小")


def _ceds_validate(a, ce, proj, surf):
    """ceds validate：MD 快照的直接计算结果与耦合曲面逐点比较。"""
    import os
    from .rigidmd import export_validation_csv, plot_validation, snapshot_validation, validation_table
    if proj is None:
        raise SystemExit("ceds validate 需要 --project 与 --name (MD 快照扫描)")
    recs = [r for r in proj.collect(a.name, write=True) if r.get("state") == "done" and not r.get("rep")]
    if not recs:
        raise SystemExit(f"{a.name} 中还没有算完的构型")
    val = snapshot_validation(ce, recs, surf)
    if not val:
        raise SystemExit("没有同时具有快照数据和耦合曲面的二聚体")
    print(f"MD 快照检验 {a.name}：{len(recs)} 个构型\n")
    print(validation_table(val))
    if a.out:
        export_validation_csv(val, a.out)
        import matplotlib.pyplot as plt
        fig, axes = plt.subplots(1, 2, figsize=(7.2, 3.4))
        plot_validation(axes, val)
        fig.tight_layout()
        png = os.path.splitext(a.out)[0] + ".png"
        fig.savefig(png, dpi=300)
        print("已写出", a.out, "和", png)


def _md_cost_note(ce, surf, md, a):
    """Before the MD: how many EHT-baseline evaluations the coupling statistics will need per temperature, and a time
    estimate from three timed evaluations (Δ-GP surfaces only; fixed scans and plain GP surfaces are fast)."""
    import time
    from . import alsurface
    try:
        n_fr = int(round(a.md_prod * 1000 / a.md_dt)) // max(int(a.md_every), 1)
        ncell = len(md.cells)
        base = []
        for p in ce.pairs:
            sf = surf(p["gid"], p["center"]) if callable(surf) else surf.get(p["gid"])
            b = getattr(sf, "baseline", None)
            if b is not None and hasattr(b, "_one"):
                base.append((b, p["q0"]))
        if not base:
            return
        b, q0 = base[0]
        t0 = time.time()
        for k in range(3):
            b._one(np.asarray(q0, float) + 1e-3 * (k + 1))
        dt = (time.time() - t0) / 3
        n = len(base) * n_fr * ncell
        from .parallel_limits import worker_count
        jobs = worker_count(alsurface.EHT_JOBS)
        print(f"  每次 MD 后的耦合统计：约 {n} 次 EHT 计算 ({len(base)} 个二聚体 × {n_fr} 帧 × {ncell} 个晶胞)，"
              f"每次 {dt * 1000:.0f} ms，{jobs} 个进程约需 {n * dt / jobs / 60:.0f} 分钟 (弱耦合对会跳过，此为上限)")
    except Exception:                                   # the estimate must never stop a run
        return


def _ceds_md(a, ce, surf, temps, mono):
    """ceds md：全晶体刚体 MD → σ_V(T)、τ_c → TLT μ(T)。"""
    import os
    import time
    from .ceds import summary_table
    from .rigidmd import (DEFAULTS, RigidCrystalMD, export_md_csv, md_summary, md_temperature_series,
                          plot_md_mu_T)
    sc = tuple(int(x) for x in a.supercell.replace(",", " ").split())
    md = RigidCrystalMD(ce.crys, ce.frames, mono or (ce.sym, ce.Y), sc, rc=a.md_rc, r_sw=a.md_rc - 1.0,
                                charges=_md_charges(a, mono or (ce.sym, ce.Y)))
    if a.frame_tlt:                                     # check the lattice and the bond mapping before the MD
        from . import frametlt as FT
        try:
            ax = FT.keep_axes(ce, FT.crystal_v0(ce, surf))
            if min(sc[k] for k in ax) < FT.MIN_CELLS:
                raise ValueError(f"--frame-tlt 以 MD 超胞作为 TLT 晶格：--supercell 沿 {' 和 '.join('abc'[k] for k in ax)} "
                                 f"至少需要 {FT.MIN_CELLS} 个晶胞 (建议 12–16)，当前为 {a.supercell}")
            nb = len(FT.bond_types(ce, surf, ax))
        except ValueError as e:
            raise SystemExit(str(e))
        print(f"Frame-resolved TLT: transport plane {''.join('abc'[k] for k in ax)}, {nb} bonds per cell, "
              f"{a.frame_tlt} frames per temperature")
    n_steps = (a.md_equil + a.md_prod) * 1000 / a.md_dt
    print(f"全晶体刚体 MD：超胞 {'×'.join(map(str, sc))} = {md.N} 个分子，{md.n_pairs} 个原子对；{md.ff_note}")
    print(f"  晶格能 (实验结构) {md.lattice_energy():.2f} kcal/mol 每分子；每个温度 {a.md_equil:g} ps 平衡 + "
          f"{a.md_prod:g} ps 采样 (Δt = {a.md_dt:g} fs，{n_steps:.0f} 步)")
    t0 = time.time()
    hts = [float(x) / 1000 for x in a.htau_list.replace(",", " ").split()] if a.htau_list else []
    from .ceds import cif_ueq
    try:
        ueq_ref = a.ueq or cif_ueq(a.cif)
    except Exception:
        ueq_ref = None
    _md_cost_note(ce, surf, md, a)
    traj_dir = a.save_traj or (None if a.no_save_traj else os.path.join(
        os.getcwd(), f"md_traj_{os.path.splitext(os.path.basename(a.cif or 'crystal'))[0]}_{'x'.join(map(str, sc))}"))
    if traj_dir:
        print(f"  trajectories: {traj_dir} (reused when the same run is started again; --rerun-md to force a new MD)")
    rows, _ = md_temperature_series(ce, surf, temps, md=md, equil_ps=a.md_equil, prod_ps=a.md_prod, dt=a.md_dt,
                                    every=a.md_every, hbar_tau=a.htau / 1000, hbar_taus=hts, recenter=not a.raw_geometry,
                                    save_dir=traj_dir, frame_tlt=a.frame_tlt, ueq_ref=ueq_ref,
                                    frame_stride=a.frame_stride or None, reuse_traj=not a.rerun_md, local=_local_spec(a),
                                    on_progress=lambda m: print(f"  {m}  (已用 {time.time() - t0:.0f} s)", flush=True))
    for c in ("hole", "electron"):
        print(f"\n[{c}] T = {temps[-1]:g} K (MD)")
        print(summary_table(ce, rows[-1]["res"], c))
    print(f"\nMD + TLT (ħ/τ = {a.htau:g} meV){'，力场平均结构' if a.raw_geometry else ''}")
    print(md_summary(rows))
    _print_local(rows)
    from .rigidmd import series_check, stability_text
    series_check(rows)
    print("\n晶格稳定性" + ("" if ueq_ref else " (CIF 中没有 U_iso / U_aniso，只检查 U_eq 增长与分子偏移)") + "：")
    for r in rows:
        print("  " + stability_text(r["T"], r["stability"]))
    bad = [r["T"] for r in rows if not r["stability"]["stable"]]
    if bad:
        print(f"[警告] {', '.join(f'{t:g}' for t in bad)} K 的结果来自失稳的晶格，不能用于 μ(T)")
    if hts:
        print("各 ħ/τ 的 μ: " + "; ".join(f"T={r['T']:g}: " + ", ".join(f"{k} {v:.3g}" for k, v in r["mu_tau"].items())
                                          for r in rows))
    if a.frame_tlt:
        from . import frametlt as FT
        for r in rows:
            print(f"\nT = {r['T']:g} K")
            print(FT.report(r["frame_tlt"]))
        if a.out:
            fp = os.path.splitext(a.out)[0] + "_frames.csv"
            FT.export_csv([(r["T"], r["frame_tlt"]) for r in rows], fp)
            print("Frame-resolved TLT written to", fp)
    if a.out:
        export_md_csv(ce, rows, a.out)
        import matplotlib.pyplot as plt
        fig, ax = plt.subplots(figsize=(4.2, 3.4))
        plot_md_mu_T(ax, rows)
        ax.set_title("CEDS: rigid-body crystal MD + TLT", fontsize=9)
        fig.tight_layout()
        png = os.path.splitext(a.out)[0] + ".png"
        fig.savefig(png, dpi=300)
        print("已写出", a.out, "和", png)
    print(f"用时 {time.time() - t0:.0f} s；默认设置 {DEFAULTS}")


def _ceds_traj(a, ce, surf, temps):
    """ceds traj：外部 MD 轨迹 (GROMACS / OpenMM / LAMMPS / AMBER …) → σ_V(T)、τ_c → TLT μ(T)。"""
    import os
    import time
    from . import exttraj
    from .ceds import cif_ueq, summary_table
    from .rigidmd import analyze_frames, export_md_csv, md_summary, plot_md_mu_T, series_check, stability_text
    trajs = [t for t in a.traj.replace(",", " ").split() if t] if a.traj else []
    if not trajs and not a.md_top:
        raise SystemExit("ceds traj 需要 --traj (每个温度一个轨迹) 和/或 --md-top")
    if not trajs:
        trajs = [a.md_top]
    if len(trajs) != len(temps):
        raise SystemExit(f"--traj 给出 {len(trajs)} 个轨迹，--temps 给出 {len(temps)} 个温度：两者须一一对应")
    elements = None
    if a.type_map:
        elements = dict(x.split(":", 1) for x in a.type_map.replace(" ", "").split(",") if x)
    core = [int(x) - 1 for x in a.core_atoms.replace(",", " ").split()] if a.core_atoms else None
    sc = tuple(int(x) for x in a.traj_supercell.replace(",", " ").split()) if a.traj_supercell else None
    hts = [float(x) / 1000 for x in a.htau_list.replace(",", " ").split()] if a.htau_list else []
    try:
        ueq_ref = a.ueq or cif_ueq(a.cif)
    except Exception:
        ueq_ref = None
    t0 = time.time()
    rows = []
    for T, tr in zip(temps, trajs):
        top = a.md_top or tr
        traj = None if os.path.abspath(top) == os.path.abspath(tr) else tr
        print(f"\nT = {T:g} K: {os.path.basename(tr)}" + (f" (拓扑 {os.path.basename(top)})" if traj else ""), flush=True)
        try:
            md = exttraj.ExternalCrystalMD(ce, top, traj, elements=elements, core=core, resname=a.resname or None,
                                           supercell=sc, stride=a.traj_stride, skip_ps=a.skip_ps,
                                           skip_frames=a.skip_frames, dt_frame_fs=a.dt_frame or None,
                                           timestep_fs=a.timestep or None)
        except (ValueError, ImportError) as e:
            raise SystemExit(str(e))
        print(exttraj.summary_text(md))
        if a.frame_tlt:
            from . import frametlt as FT
            ax = FT.keep_axes(ce, FT.crystal_v0(ce, surf))
            if min(md.sc[k] for k in ax) < FT.MIN_CELLS:
                raise SystemExit(f"--frame-tlt 以 MD 盒子作为 TLT 晶格：沿 {' 和 '.join('abc'[k] for k in ax)} 至少需要 "
                                 f"{FT.MIN_CELLS} 个晶胞，当前为 {'×'.join(map(str, md.sc))}")
        rows.append(analyze_frames(ce, md, md.frames, surf, T, hbar_tau=a.htau / 1000, hbar_taus=hts,
                                   recenter=not a.raw_geometry, frame_tlt=a.frame_tlt,
                                   frame_stride=a.frame_stride or None, ueq_ref=ueq_ref, local=_local_spec(a),
                                   on_progress=lambda m: print(f"  {m}  (已用 {time.time() - t0:.0f} s)", flush=True)))
    for c in ("hole", "electron"):
        print(f"\n[{c}] T = {temps[-1]:g} K (外部 MD)")
        print(summary_table(ce, rows[-1]["res"], c))
    print(f"\n外部 MD + TLT (ħ/τ = {a.htau:g} meV){'，力场平均结构' if a.raw_geometry else ''}")
    print(md_summary(rows))
    _print_local(rows)
    series_check(rows)
    print("\n晶格稳定性" + ("" if ueq_ref else " (CIF 中没有 U_iso / U_aniso，只检查 U_eq 增长与分子偏移)") + "：")
    for r in rows:
        print("  " + stability_text(r["T"], r["stability"]))
    if hts:
        print("各 ħ/τ 的 μ: " + "; ".join(f"T={r['T']:g}: " + ", ".join(f"{k} {v:.3g}" for k, v in r["mu_tau"].items())
                                          for r in rows))
    if a.frame_tlt:
        from . import frametlt as FT
        for r in rows:
            print(f"\nT = {r['T']:g} K")
            print(FT.report(r["frame_tlt"]))
        if a.out:
            fp = os.path.splitext(a.out)[0] + "_frames.csv"
            FT.export_csv([(r["T"], r["frame_tlt"]) for r in rows], fp)
            print("Frame-resolved TLT written to", fp)
    if a.out:
        export_md_csv(ce, rows, a.out)
        import matplotlib.pyplot as plt
        fig, ax = plt.subplots(figsize=(4.2, 3.4))
        plot_md_mu_T(ax, rows)
        ax.set_title("CEDS: external MD + TLT", fontsize=9)
        fig.tight_layout()
        png = os.path.splitext(a.out)[0] + ".png"
        fig.savefig(png, dpi=300)
        print("已写出", a.out, "和", png)
    print(f"用时 {time.time() - t0:.0f} s")


def _ceds_phonons(a, ce, surf, temps, mono):
    """ceds phonons：刚体晶格动力学 → 各声子支对 σ_V 与 TLT 迁移率的贡献 (杀手声子)。"""
    import os
    import time
    from . import phonons as PH
    from .rigidmd import RigidCrystalMD
    sc = tuple(int(x) for x in a.supercell.replace(",", " ").split())
    md = RigidCrystalMD(ce.crys, ce.frames, mono or (ce.sym, ce.Y), sc, rc=a.md_rc, r_sw=a.md_rc - 1.0,
                        charges=_md_charges(a, mono or (ce.sym, ce.Y)))
    t0 = time.time()
    if not a.ph_external:
        print(f"刚体晶格动力学：超胞 {'×'.join(map(str, sc))} = {md.N} 个分子 (q 网格 {len(md.cells)} 点)；{md.ff_note}")
    if a.ph_external:
        ext = PH.read_phonopy_yaml(a.ph_external, a.ph_structure or None)
        lat = PH.external_lattice(md, ce, ext, length_unit=a.ph_length_unit, phase=a.ph_phase)
        inf = lat.info
        low = lat.mode["freq_cm"] < 200.0
        print(f"外部声子 {Path(a.ph_external).name}：{inf['n_q']} 个 q 点 × {inf['n_branch']} 支；长度单位 {inf['length_unit']}；"
              f"与 CIF 的原子对应最大偏差 {inf['map_dev_A']:.2f} Å，晶格矢量长度比 "
              f"{', '.join(f'{x:.3f}' for x in inf['lattice_ratio'])}")
        print(f"  200 cm⁻¹ 以下的模平均刚体成分 {inf['rigid_fraction'][low].mean():.0%} (分子内形变对耦合的影响不计)")
        ig = int(np.argmin(np.linalg.norm(lat.mode["q"] - np.round(lat.mode["q"]), axis=1)))
        fg = np.sort(lat.mode["freq_cm"][ig])
        print(f"  Γ 点最低频率 (cm⁻¹): {', '.join(f'{x:.1f}' for x in fg[3:15])} …")
        if (lat.mode["freq_cm"] < -1.0).any():
            print(f"[提示] 外部声子有 {(lat.mode['freq_cm'] < -1.0).sum()} 个虚频模，不计入")
    else:
        lat = PH.RigidLattice(md)
        r = lat.relax()
        print(f"  固定晶胞刚体弛豫：E {r['E0']:.2f} → {r['E']:.2f} kcal/mol 每分子，质心最大位移 {r['shift_max_A']:.3f} Å，"
              f"最大转角 {r['rot_max_deg']:.2f}°")
        lat.force_constants()
        lat.modes()
        print(f"  Γ 点频率 (cm⁻¹): {', '.join(f'{x:.1f}' for x in lat.mode['freq_cm'][0][3:])}  (已用 {time.time() - t0:.0f} s)")
    jac = PH.pair_jacobians(lat, ce)
    grad = PH.surface_gradient(ce, surf)
    gamma_only = PH.gamma_subset(lat) if a.ph_gamma else None
    base = os.path.splitext(a.out)[0] if a.out else ""
    for T in temps:
        mc = PH.mode_couplings(lat, ce, surf, T=T, quantum=a.ph_quantum, jac=jac, grad=grad)
        mob = None
        if not a.sigma_only:
            mob = {c: PH.mobility_contributions(ce, mc, c, hbar_tau=None if a.ph_htau_auto else a.htau / 1000,
                                                n_real=a.ph_real) for c in ("hole", "electron")}
        print(f"\n========== T = {T:g} K ==========")
        print(PH.summary_text(mc, mob))
        if gamma_only is not None:
            mg = PH.mode_couplings(gamma_only, ce, surf, T=T, quantum=a.ph_quantum, jac=jac, grad=grad)
            print("\n-- 只用 Γ 点 (常见的单胞做法，对照) --")
            for c in ("hole", "electron"):
                print(f"[{c}] " + ", ".join(f"G{g} σ = {d[c]['sigma']:.2f}" for g, d in sorted(mg["pairs"].items())
                                          if d[c]["sigma"] > 0.5))
                cs = PH.character_shares(mg, c)
                print("    σ² 运动分布: " + ", ".join(f"{PH.CHAR_LABEL[k]} {v:.0%}" for k, v in cs.items()))
        if base:
            tag = f"_{T:g}K" if len(temps) > 1 else ""
            PH.export_csv(mc, f"{base}{tag}.csv", mob)
            import matplotlib
            matplotlib.use("Agg")
            import matplotlib.pyplot as plt
            for c in ("hole", "electron"):
                fig, axs = plt.subplots(1, 2 if mob else 1, figsize=(9 if mob else 4.5, 3.4), squeeze=False)
                PH.plot_spectrum(axs[0], mc, mob[c] if mob else None, carrier=c)
                axs[0, 0].set_title(f"{c}, {T:g} K", fontsize=9)
                fig.tight_layout()
                fig.savefig(f"{base}{tag}_{c}.png", dpi=300)
                plt.close(fig)
            print(f"已写出 {base}{tag}.csv 与 {base}{tag}_hole/electron.png")
    print(f"用时 {time.time() - t0:.0f} s")


def _fill_missing_help(parser, cmd=""):
    from ._cli_i18n import OPTION_HELP
    for act in parser._actions:
        if isinstance(act, argparse._SubParsersAction):
            if cmd and not act.help:
                act.help = OPTION_HELP.get(act.dest)
            for name, sp in act.choices.items():
                _fill_missing_help(sp, name)
        elif not act.help and not isinstance(act, argparse._HelpAction):
            key = act.option_strings[-1] if act.option_strings else act.dest
            act.help = OPTION_HELP.get(f"{cmd} {key}") or OPTION_HELP.get(key)


def _translate_parser(parser):
    from .i18n import tr_cli
    if parser.description:
        parser.description = tr_cli(parser.description)
    for act in parser._actions:
        if act.help and act.help is not argparse.SUPPRESS:
            act.help = tr_cli(act.help)
        if isinstance(act, argparse._VersionAction) and act.version:
            act.version = tr_cli(act.version)
        if isinstance(act, argparse._SubParsersAction):
            for ca in act._choices_actions:
                if ca.help:
                    ca.help = tr_cli(ca.help)
            for sp in act.choices.values():
                _translate_parser(sp)


from .ehtscale import HELP as _ES_HELP
from .ehtscale import HELP_DIAGNOSE as _ES_HELP_DIAG


def build_parser():
    """The full argparse parser (also used by the GUI command panel)."""
    from . import __affiliation__, __author__, __version__
    from . import i18n
    ap = argparse.ArgumentParser(prog="mobility_tool", description="Mobilis 迁跃 — 有机半导体电荷输运与光物理计算平台")
    ap.add_argument("--version", action="version",
                    version=f"Mobilis {__version__}  (开发者: {__author__}, {__affiliation__})")
    sub = ap.add_subparsers(dest="cmd", required=True)

    from . import quality
    from . import validate_uq
    validate_uq.register(sub)
    p = sub.add_parser("qc", help="科学计算质量检查与结果追踪")
    p.add_argument("input", help="迁移率配置或结果 JSON 文件")
    p.add_argument("--strict", action="store_true", help="发现复核项时也返回非零退出码")
    p.add_argument("--qc-out", default="", help="质控报告前缀（生成 .qc.json 和 .qc.html）")
    p.set_defaults(func=quality.command)

    p = sub.add_parser("reorg-gen", help="生成四点法重组能高斯输入")
    p.add_argument("geom", help="结构文件 (xyz / gjf / log / pdb)")
    p.add_argument("-o", "--outdir", default="reorg")
    p.add_argument("--name")
    p.add_argument("--carrier", choices=["hole", "electron", "both"], default="both")
    p.add_argument("--charge", type=int, default=0)
    p.add_argument("--mult", type=int, default=1)
    p.add_argument("--ion-mult", type=int, default=None, help="离子态多重度 (默认 2)")
    p.add_argument("--no-freq", action="store_true", help="优化时不做频率计算")
    p.add_argument("--sp-method", help="单点能量用的泛函 (默认同优化)")
    p.add_argument("--sp-basis", help="单点能量用的基组, 如 6-311G(2d,2p)")
    p.add_argument("--solvent", default="", help="PCM 溶剂, 如 dichloromethane")
    p.add_argument("--ecp-basis", default="SDD", help="重原子赝势基组 (Pople 基组 + Ir 等时自动 GenECP)")
    _common_gauss(p)
    p.set_defaults(func=cmd_reorg_gen)

    p = sub.add_parser("reorg-analyze", help="解析高斯输出得到重组能")
    p.add_argument("dir", help="reorg-gen 生成的目录 (含 log 文件)")
    p.add_argument("--json", help="把结果保存为 json")
    p.add_argument("--qc-out", default="", help="质控报告前缀（生成 .qc.json 和 .qc.html）")
    p.set_defaults(func=cmd_reorg_analyze)

    p = sub.add_parser("ti-gen", help="生成转移积分高斯输入 (A, B, AB)")
    p.add_argument("--dimer", help="二聚体结构文件, 前 na 个原子为单体 A")
    p.add_argument("--na", type=int, help="单体 A 的原子数")
    p.add_argument("--mono-a", help="单体 A 结构文件 (与 --mono-b 一起使用)")
    p.add_argument("--mono-b", help="单体 B 结构文件")
    p.add_argument("-o", "--outdir", default="ti")
    p.add_argument("--name", default="dimer")
    p.add_argument("--charge", type=int, default=0)
    p.add_argument("--mult", type=int, default=1)
    _common_gauss(p)
    p.set_defaults(func=cmd_ti_gen)

    p = sub.add_parser("ti-calc", help="由 fchk 计算转移积分")
    p.add_argument("--prefix", help="例如 ti/dimer → 读取 ti/dimer_A/B/AB.fchk")
    p.add_argument("-a", help="单体 A 的 fchk")
    p.add_argument("-b", help="单体 B 的 fchk")
    p.add_argument("-ab", help="二聚体的 fchk")
    p.add_argument("--orbitals", default="HOMO,LUMO", help="如 HOMO-1,HOMO,LUMO,LUMO+1")
    p.add_argument("--json")
    p.set_defaults(func=cmd_ti_calc)

    p = sub.add_parser("mobility", help="Marcus 理论计算迁移率")
    p.add_argument("--config", help="json 配置文件 (见 examples/mobility_config.json)")
    p.add_argument("--lam", type=float, help="重组能 / eV")
    p.add_argument("--path", action="append", help="跳跃路径 'r(Å),J(meV)[,数目]', 可重复")
    p.add_argument("--temp", type=float, default=None, help="temperature / K (default 298.15; 300 with --table)")
    p.add_argument("--dim", type=int, default=None)
    p.add_argument("--dimers", help="crystal 子命令导出的目录 (自动读取各组 J)")
    p.add_argument("--table", help="angle-resolved mobility from a CSV table: columns name, d, theta, Ve, Vh → 2D; "
                   "name, x, y, z, Ve, Vh, count → 3D (replaces mobility2d / mobility3d)")
    p.add_argument("--lam-e", type=float, help="--table: electron reorganization energy / eV")
    p.add_argument("--lam-h", type=float, help="--table: hole reorganization energy / eV")
    p.add_argument("--scale", type=float, default=1.0, help="表中 V 的单位换算到 eV 的除数 (meV 用 1000)")
    p.add_argument("--model", choices=["tensor", "wen"], default=None,
                   help="--table: tensor (random-walk tensor, default) or wen (published formula, for comparison)")
    p.add_argument("--plane", default="xy", help="画出截面的传输平面 (xy / xz / yz)")
    p.add_argument("--plot", help="--table: figure file (2D polar plot or 3D surface with an .html of the same name)")
    p.add_argument("--label", default="")
    p.add_argument("--program", choices=["gaussian", "adf"], default="gaussian")
    p.add_argument("--carrier", choices=["hole", "electron"], default="hole")
    p.add_argument("--cif", help="--dimers：从这个 CIF 取晶体点群对称化张量 (旧的 dimers.json 没有记录点群时)")
    p.add_argument("--rate", choices=["marcus", "marcus-lz"], default=None,
                   help="hopping rate: marcus (non-adiabatic) or marcus-lz (Landau–Zener transmission with the "
                        "adiabatic barrier; non-adiabatic to adiabatic)")
    p.add_argument("--omega-eff", type=float,
                   help="--rate marcus-lz: effective frequency of the reaction coordinate / cm⁻¹")
    p.add_argument("--modes", nargs="+", default=[],
                   help="--rate marcus-lz: reorg-decomp mode files; ω_eff = λ-weighted rms frequency")
    p.add_argument("--json")
    p.add_argument("--qc-out", default="", help="质控报告前缀（生成 .qc.json 和 .qc.html）")
    p.set_defaults(func=cmd_mobility)

    p = sub.add_parser("reorg-decomp", help="重组能分解: 振动模式(黄昆因子)/内坐标/原子")
    p.add_argument("neutral", help="中性分子 freq 计算的 fchk")
    p.add_argument("ion", help="离子 freq 计算的 fchk")
    p.add_argument("--bond-scale", type=float, default=1.2)
    p.add_argument("--top", type=int, default=10)
    p.add_argument("--csv", help="导出 CSV 的目录")
    p.set_defaults(func=cmd_decomp)

    p = sub.add_parser("adf-gen", help="生成 ADF 片段法转移积分输入")
    p.add_argument("--dimer")
    p.add_argument("--na", type=int)
    p.add_argument("--mono-a")
    p.add_argument("--mono-b")
    p.add_argument("-o", "--outdir", default="adf_ti")
    p.add_argument("--name", default="dimer")
    p.add_argument("--functional", default="PW91")
    p.add_argument("--basis", default="TZP")
    p.add_argument("--style", choices=["ams", "classic"], default="ams", help="ams: AMS2020+; classic: ADF2019-")
    p.add_argument("--quality", default="Good")
    p.set_defaults(func=cmd_adf_gen)

    p = sub.add_parser("adf-read", help="读取 ADF 转移积分 (adf.rkf / TAPE21 / dmpkf 文本)")
    p.add_argument("file")
    p.set_defaults(func=cmd_adf_read)

    p = sub.add_parser("crystal", help="从 CIF 搜索近邻二聚体并批量生成输入")
    p.add_argument("cif")
    p.add_argument("--ref", type=int, default=1, help="参考分子序号 (从 1 开始)")
    p.add_argument("--cutoff", type=float, default=4.0)
    p.add_argument("--centroid", action="store_true", help="用质心距离判据 (默认最短原子间距)")
    p.add_argument("-o", "--outdir")
    p.add_argument("--program", choices=["gaussian", "adf"], default="gaussian")
    p.add_argument("--method", default="B3LYP", help="Gaussian 方法或 ADF 泛函")
    p.add_argument("--basis", default="6-31G(d)")
    p.add_argument("--nproc", type=int, default=8)
    p.add_argument("--mem", default="8GB")
    p.set_defaults(func=cmd_crystal)

    p = sub.add_parser("ipea", help="计算 IP/EA/HEP/EEP/重组能")
    p.add_argument("--dir", help="reorg-gen 生成并已算完的目录")
    p.add_argument("--energies", type=float, nargs=7, metavar="E",
                   help="手动给 7 个能量(Hartree): E0(N) E+(C) E-(A) E+(N) E-(N) E0(C) E0(A)")
    p.add_argument("--orbitals", help="读取 HOMO/LUMO 的 fchk 或 log")
    p.add_argument("--compare", nargs="*", metavar="LABEL=DIR",
                   help="compare several levels: finished reorg-gen folders, e.g. B3LYP=ip_b3lyp wB97XD=ip_wb97xd")
    p.add_argument("--eom-ip", help="ORCA IP-EOM-CCSD output (lowest root = vertical IP)")
    p.add_argument("--eom-ea", help="ORCA EA-EOM-CCSD output")
    p.add_argument("--eom-ea-sign", choices=["attach", "affinity"], default="attach",
                   help="attach: the EA-EOM root is E(N+1) − E(N), EA = −root; affinity: the root is the EA itself")
    p.add_argument("--ref", help="reference values for the deviations, e.g. IP=7.10,EA=0.45 (experiment or EOM)")
    p.add_argument("--out", default="", help="CSV of the comparison table")
    p.set_defaults(func=cmd_ipea)

    p = sub.add_parser("orbitals", help="从 fchk/log 读取 HOMO/LUMO")
    p.add_argument("file")
    p.set_defaults(func=cmd_orbitals)

    p = sub.add_parser("hirshfeld", help="Hirshfeld surface of the molecule in its crystal from free-atom densities: "
                       "d_norm map (red = contacts shorter than the vdW sum), 2D fingerprint plots, contact percentages "
                       "(C···H, H···H, C···C π–π ...), area, volume")
    p.add_argument("cif", nargs="+", help="crystal structures (CIF); several give a multi-row figure as well")
    p.add_argument("--radius", type=float, default=6.0, help="environment: molecules with an atom within this distance "
                   "of the central molecule / Å")
    p.add_argument("--spacing", type=float, default=0.2, help="grid spacing / Å")
    p.add_argument("--color", choices=["dnorm", "rho"], default="dnorm", help="surface colouring: d_norm or "
                   "promolecular density")
    p.add_argument("--fp-cmap", default="viridis", help="colour map of the fingerprint plots (viridis, rainbow, "
                   "turbo, jet ...)")
    p.add_argument("--no-neighbours", action="store_true", help="surface without the surrounding molecules")
    p.add_argument("--dpi", type=int, default=600, help="resolution")
    p.add_argument("--panel", default="", help="file of the multi-molecule figure (default: hirshfeld_panel.png)")
    p.add_argument("--out", default="", help="prefix of the output files (default: <cif>_hirshfeld)")
    p.set_defaults(func=cmd_hirshfeld)

    p = sub.add_parser("embed-gen", help="Excitation energies in the crystal field: the central molecule with the "
                       "environment as CHELPG point charges (Gaussian `charge`), against the gas phase at the same "
                       "geometry; three steps, run again with --out after each Gaussian job")
    p.add_argument("--cif", default="", help="Crystal structure (first step)")
    p.add_argument("--out", required=True, help="folder for the inputs and outputs")
    p.add_argument("--radius", type=float, default=6.0, help="environment: molecules with an atom within this distance "
                   "of the central molecule / Å")
    p.add_argument("--charges", default="", help="per-atom charges of the monomer (Multiwfn .chg or one value per "
                   "line, crystal atom order) instead of the CHELPG step")
    p.add_argument("--level-opt", default="B3LYP/6-31G(d) em=GD3BJ", help="method for the H optimization and CHELPG")
    p.add_argument("--level", default="B3LYP/6-31G(d)", help="method of the TD calculations")
    p.add_argument("--nstates", type=int, default=10, help="singlets and triplets (td=50-50)")
    p.add_argument("--nproc", type=int, default=16)
    p.add_argument("--mem", default="16GB")
    p.add_argument("--restart", action="store_true", help="write the inputs of the current step again")
    p.set_defaults(func=cmd_embed_gen)

    p = sub.add_parser("orbital-fig", help="Publication figure of frontier orbitals: smooth isosurfaces (refined grid, "
                                           "gradient normals), common view with the molecular plane facing the "
                                           "viewer, energy levels, HOMO/LUMO overlap and centroid distance; cubes, "
                                           "VMD and PyMOL scripts")
    p.add_argument("fchk", help="formatted checkpoint (S0, S1 or T1)")
    p.add_argument("--orbitals", default="HOMO,LUMO", help="e.g. HOMO-1,HOMO,LUMO,LUMO+1 or orbital numbers")
    p.add_argument("--iso", type=float, default=None, help="isovalue (default: encloses --iso-frac of |ψ|²)")
    p.add_argument("--iso-frac", type=float, default=0.80, help="fraction of |ψ|² inside the isosurface")
    p.add_argument("--spacing", type=float, default=0.20, help="grid spacing / Å before the 2× cubic refinement")
    p.add_argument("--scheme", choices=["blue-red", "teal-orange", "purple-gold", "vmd"], default="blue-red",
                   help="colours of the two phases")
    p.add_argument("--style", choices=["stick", "ballstick", "wireframe"], default="stick", help="molecule style")
    p.add_argument("--no-levels", action="store_true", help="without the energy-level panel")
    p.add_argument("--cubes", action="store_true", help="also write the cubes and VMD / PyMOL scripts")
    p.add_argument("--dpi", type=int, default=300, help="resolution")
    p.add_argument("--out", default="", help="PNG / PDF / SVG (default: <fchk>_orbitals.png)")
    p.add_argument("--studio",action="store_true",help="Matched red/blue HOMO and LUMO plates, PNG only, fixed 600 dpi. Uses iso, spacing, width, transparent and spin.")
    p.add_argument("--width",type=int,default=2200,help="Studio panel width in pixels")
    p.add_argument("--transparent",action="store_true",help="Studio transparent background")
    p.add_argument("--spin",choices=["alpha","beta"],default="alpha",help="Studio spin channel")
    p.set_defaults(func=cmd_orbital_fig)

    p = sub.add_parser("hole-electron", help="Hole–electron analysis of an excited state from a Gaussian TD output "
                                             "and its fchk: Sr, D, H, t, Δσ (LE / short-range CT / CT) and a figure")
    p.add_argument("fchk", help="fchk of the job (same geometry and orbitals as the TD output)")
    p.add_argument("log", help="Gaussian TD output")
    p.add_argument("--state", type=int, default=1, help="excited state")
    p.add_argument("--spacing", type=float, default=0.25, help="grid spacing / Å")
    p.add_argument("--out", default="", help="PNG of the hole (blue) and electron (green) densities")
    p.add_argument("--cubes", action="store_true", help="also write hole / electron cubes")
    p.set_defaults(func=cmd_hole_electron)

    p = sub.add_parser("geom-diff", help="Geometry change between states (S0/S1/T1, cation/anion): RMSD after the "
                                         "fit, per-atom displacement, largest bond-length changes; figure")
    p.add_argument("ref", help="reference structure (fchk / log / xyz / gjf), e.g. S0")
    p.add_argument("others", nargs="+", help="structures to compare, e.g. S1 T1")
    p.add_argument("--all-atoms-fit", action="store_true", help="fit on all atoms (default: heavy atoms)")
    p.add_argument("--top", type=int, default=8, help="largest bond-length changes to list")
    p.add_argument("--out", default="", help="prefix of the PNG figures")
    p.set_defaults(func=cmd_geom_diff)

    p = sub.add_parser("fcht-gen", help="在重组能目录生成 Gaussian FCHT (黄昆因子/Duschinsky) 输入")
    p.add_argument("dir")
    p.add_argument("--nproc", type=int, default=8)
    p.add_argument("--mem", default="8GB")
    p.add_argument("--clear-low-freq", type=float, help="RedDim=ClearLowFreq 的值, 如 100")
    p.set_defaults(func=cmd_fcht_gen)

    p = sub.add_parser("fcht-read", help="解析 FCHT 输出: 重组能分解/黄昆因子/Duschinsky 矩阵")
    p.add_argument("log")
    p.add_argument("--freq-block", type=int, default=0, help="与黄昆因子配对的频率组 (默认 0)")
    p.add_argument("-o", "--out", help="导出 csv / Origin 数据和插图的目录")
    p.set_defaults(func=cmd_fcht_read)

    p = sub.add_parser("mobility2d", help="二维角分辨迁移率: 读取 CSV 表 (name,d,theta,Ve,Vh)")
    p.add_argument("table")
    p.add_argument("--lam-e", type=float)
    p.add_argument("--lam-h", type=float)
    p.add_argument("--temp", type=float, default=300)
    p.add_argument("--scale", type=float, default=1.0, help="表中 V 的单位换算到 eV 的除数 (meV 用 1000)")
    p.add_argument("--plot", help="保存极坐标图的文件名")
    p.add_argument("--model", choices=["tensor", "wen"], default="tensor",
                   help="tensor: 修正式 (无规行走张量的投影，默认)；wen: Wen 原式 (含跳跃概率 P，系统性偏低，仅供与文献对比)")
    p.add_argument("--label", default="")
    p.set_defaults(func=cmd_mobility2d)

    p = sub.add_parser("mobility3d", help="三维各向异性迁移率: 读取 CSV 表 (name,x,y,z,Ve,Vh,count)")
    p.add_argument("table")
    p.add_argument("--lam-e", type=float)
    p.add_argument("--lam-h", type=float)
    p.add_argument("--temp", type=float, default=300)
    p.add_argument("--scale", type=float, default=1.0, help="表中 V 的单位换算到 eV 的除数 (meV 用 1000)")
    p.add_argument("--model", choices=["wen", "tensor"], default="tensor",
                   help="wen: Wen 公式的三维推广 (与二维图一致)；tensor: 无规行走迁移率张量")
    p.add_argument("--cif", help="晶体 (画出晶轴 a、b、c，并给出主轴的晶体学方向)")
    p.add_argument("--plane", default="xy", help="画出截面的传输平面 (xy / xz / yz)")
    p.add_argument("--plot", help="保存三维图的文件名 (同时写出同名 .html)")
    p.add_argument("--label", default="")
    p.set_defaults(func=cmd_mobility3d)

    p = sub.add_parser("excited-gen", help="生成 S0/S1/T1 优化与 TD 单点输入")
    p.add_argument("geom")
    p.add_argument("-o", "--outdir", default="excited")
    p.add_argument("--name")
    p.add_argument("--method", default="B3LYP")
    p.add_argument("--basis", default="6-311G(d,p)")
    p.add_argument("--sp-basis", default="def2-TZVP")
    p.add_argument("--solvent", default="")
    p.add_argument("--nstates", type=int, default=10)
    p.add_argument("--charge", type=int, default=0)
    p.add_argument("--mult", type=int, default=1)
    p.add_argument("--nproc", type=int, default=8)
    p.add_argument("--mem", default="8GB")
    p.set_defaults(func=cmd_excited_gen)

    p = sub.add_parser("excited-read", help="读取吸收/荧光/磷光、Stokes 位移、RMSD")
    p.add_argument("dir")
    p.add_argument("name")
    p.set_defaults(func=cmd_excited_read)

    p = sub.add_parser("rmsd", help="两个结构叠合后的 RMSD")
    p.add_argument("a")
    p.add_argument("b")
    p.add_argument("--heavy", action="store_true")
    p.set_defaults(func=cmd_rmsd)

    p = sub.add_parser("orbcomp", help="轨道片段组成 (SCPA/Mulliken)")
    p.add_argument("fchk")
    p.add_argument("--frag", action="append", help='如 "Ir:1" 或 "L1:2-30"，可重复；不给则自动划分')
    p.add_argument("--orbitals", default="HOMO-1,HOMO,LUMO,LUMO+1")
    p.add_argument("--method", choices=["scpa", "mulliken"], default="scpa")
    p.set_defaults(func=cmd_orbcomp)

    p = sub.add_parser("run", help="在本机依次运行目录中的高斯任务并 formchk")
    p.add_argument("dir")
    p.add_argument("--gaussian", help="g16.exe 路径或所在目录")
    p.add_argument("--scratch")
    p.add_argument("--pattern", default="*.gjf")
    p.set_defaults(func=cmd_run)

    p = sub.add_parser("eht-ti", help="软件内 EHT 计算转移积分 (无需外部程序)")
    p.add_argument("--dimer")
    p.add_argument("--na", type=int)
    p.add_argument("--mono-a")
    p.add_argument("--mono-b")
    p.add_argument("--orbitals", default="HOMO,LUMO")
    p.add_argument("--pi", action="store_true", help="用最高占据 / 最低空的 π 轨道代替 HOMO/LUMO (氮杂芳烃等孤对 σ 轨道落在 HOMO 附近时)")
    p.set_defaults(func=cmd_eht_ti)

    p = sub.add_parser("compare-ti", help="对比 EHT / Gaussian / ADF 三种方法的转移积分")
    p.add_argument("dir", help="含 dimers.json 的二聚体目录")
    p.add_argument("--csv", default="", help="写出对比表 CSV (基准/诊断面板读取)")
    p.set_defaults(func=cmd_compare_ti)

    p = sub.add_parser("bench-summary", help="基准/诊断汇总：EHT 对比 DFT、σ_V 后验、KMC 对比精确解、输运区间 (2×2 图 + 误差表)")
    p.add_argument("folder", help="项目或结果文件夹 (自动查找 diagnose JSON、compare-ti CSV、ceds al 状态文件、kmc-validate CSV)")
    p.add_argument("--files", nargs="*", default=[], help="另外加入的结果文件")
    p.add_argument("--out", default="", help="输出前缀 (默认 文件夹/mobilis_benchmark)")
    p.set_defaults(func=cmd_bench_summary)

    p = sub.add_parser("kmc", help="CIF → EHT 转移积分 → 晶体近邻图 KMC")
    p.add_argument("cif")
    p.add_argument("--lam", type=float, required=True, help="内重组能 / eV")
    p.add_argument("--carrier", choices=["hole", "electron"], default="hole")
    p.add_argument("--rate", choices=["marcus", "jortner", "fgr", "marcus-lz"], default="marcus")
    p.add_argument("--modes", nargs="+", default=[],
                   help="--rate fgr: mode files of reorg-decomp (<prefix>_neutral_modes.csv and <prefix>_ion_modes.csv)")
    p.add_argument("--omega-eff", type=float,
                   help="--rate marcus-lz: effective frequency of the reaction coordinate / cm⁻¹")
    p.add_argument("--classical-below", type=float, default=0.0,
                   help="--rate fgr: treat modes below this frequency / cm⁻¹ classically (default 0: all quantum)")
    p.add_argument("--lam-out", type=float, default=0.0)
    p.add_argument("--hw", type=float, default=0.2)
    p.add_argument("--sigma", type=float, default=0.0)
    p.add_argument("--supercell", type=int, default=4)
    p.add_argument("--field", default="0 0 0", help="V/cm, 如 '1e4 0 0'")
    p.add_argument("--temp", type=float, default=300)
    p.add_argument("--cutoff", type=float, default=4.0)
    p.add_argument("--walkers", type=int, default=2000)
    p.add_argument("--steps", type=int, default=3000)
    p.add_argument("--pi", action="store_true", help="用最高占据 / 最低空的 π 轨道代替 HOMO/LUMO (氮杂芳烃等孤对 σ 轨道落在 HOMO 附近时)")
    p.add_argument("--eht-scale", default="1", help=_ES_HELP)
    p.add_argument("--seed", type=int, default=1, help="KMC 随机种子")
    p.add_argument("--json", help="KMC 结果 JSON 文件")
    p.add_argument("--qc-out", default="", help="质控报告前缀（生成 .qc.json 和 .qc.html）")
    p.set_defaults(func=cmd_kmc)

    p = sub.add_parser("tunneling", help="Hopping with quantum nuclear tunneling over all intramolecular modes "
                       "(Fermi golden rule): rate against Marcus and MLJ versus temperature, and with --cif the "
                       "mobility tensor and KMC")
    p.add_argument("--modes", nargs="+", required=True,
                   help="mode files of reorg-decomp: <prefix>_neutral_modes.csv and <prefix>_ion_modes.csv")
    p.add_argument("--temps", default="100,150,200,250,300", help="temperatures / K, e.g. 100,200,300")
    p.add_argument("--lam-out", type=float, default=0.0, help="classical (outer-sphere) reorganization energy / eV")
    p.add_argument("--classical-below", type=float, default=0.0,
                   help="treat modes below this frequency / cm⁻¹ classically (default 0: all quantum)")
    p.add_argument("--cif", default="", help="crystal: mobility tensor with EHT couplings (FGR and Marcus, same λ)")
    p.add_argument("--carrier", choices=["hole", "electron"], default="hole")
    p.add_argument("--cutoff", type=float, default=4.0)
    p.add_argument("--kmc", action="store_true", help="--cif: also run KMC with the FGR rates (checks the tensor)")
    p.add_argument("--sigma", type=float, default=0.0, help="--kmc: Gaussian site-energy disorder / eV")
    p.add_argument("--pi", action="store_true", help="use the highest occupied / lowest unoccupied π orbitals")
    p.add_argument("--out", default="", help="write the table to this csv file")
    p.set_defaults(func=cmd_tunneling)

    p = sub.add_parser("isotope", help="Isotope effect on hopping with quantum nuclear tunneling: masses changed "
                       "(D, 13C, 15N, ... or chosen atoms), Hessians re-diagonalized, k_FGR and mobility ratios "
                       "versus temperature and the contribution of each mode")
    p.add_argument("neutral", help="frequency calculation of the neutral molecule (fchk, Gaussian log or ORCA hess)")
    p.add_argument("ion", help="frequency calculation of the ion (same atom order)")
    p.add_argument("--sub", nargs="+", default=["D"],
                   help="substitutions, e.g. D 13C D@alkyl D@aromatic D@N 13C@1,3,7-12 X@5=2.5 D@alkyl+13C "
                        "(several are compared)")
    p.add_argument("--temps", default="100,150,200,250,300", help="temperatures / K, e.g. 100,200,300")
    p.add_argument("--lam-out", type=float, default=0.0, help="classical (outer-sphere) reorganization energy / eV")
    p.add_argument("--classical-below", type=float, default=0.0,
                   help="treat modes below this frequency / cm⁻¹ classically (default 0: all quantum)")
    p.add_argument("--decompose-t", type=float, default=300.0,
                   help="temperature / K of the mode-by-mode contribution table (0: skip)")
    p.add_argument("--top", type=int, default=8, help="rows of the mode contribution table")
    p.add_argument("--no-match", action="store_true", help="do not reorder equivalent atoms of the ion")
    p.add_argument("--cif", default="", help="crystal: mobility tensor with EHT couplings (FGR and Marcus, same λ)")
    p.add_argument("--carrier", choices=["hole", "electron"], default="hole")
    p.add_argument("--cutoff", type=float, default=4.0)
    p.add_argument("--pi", action="store_true", help="use the highest occupied / lowest unoccupied π orbitals")
    p.add_argument("--out", default="", help="write the table to this csv file")
    p.add_argument("--json", default="", help="write all results (modes of every isotopologue) to this JSON file")
    p.add_argument("--write-modes", default="", help="folder for the mode files of the isotopologues "
                   "(input of tunneling --modes)")
    p.set_defaults(func=cmd_isotope)

    p = sub.add_parser("tvcf", help="Excited-state decay rates from thermal vibration correlation functions "
                       "(harmonic, frequency changes and Duschinsky rotation): radiative rate and emission spectrum "
                       "(FC and Herzberg–Teller), internal conversion (non-adiabatic coupling) and intersystem "
                       "crossing (spin–orbit coupling)")
    p.add_argument("--initial", default="", help="freq fchk of the initial state (e.g. S1 or T1)")
    p.add_argument("--final", default="", help="freq fchk of the final state (e.g. S0, or T1 for ISC)")
    p.add_argument("--modes", default="", help="instead of fchk files: table of frequencies and Huang–Rhys factors "
                   "(displaced oscillators, same frequencies in both states)")
    p.add_argument("--de", type=float, help="adiabatic energy gap E_initial − E_final / eV (default: from the fchk "
                   "total energies)")
    p.add_argument("--temps", default="300", help="temperatures / K, e.g. 77,300")
    p.add_argument("--mu", default="", help="transition dipole (a.u., e·a0): |μ| or μx,μy,μz → radiative rate")
    p.add_argument("--mu-debye", action="store_true", help="--mu (and --mu-s1 / --mu-t1) are in debye")
    p.add_argument("--fosc", type=float, help="oscillator strength instead of --mu (with --e-vert)")
    p.add_argument("--e-vert", type=float, help="vertical energy / eV belonging to --fosc (default: --de)")
    p.add_argument("--ht-dipole", default="", help="Herzberg–Teller: table 'mode, dμx, dμy, dμz' (a.u. per √amu·a0, "
                   "initial-state normal modes in increasing frequency)")
    p.add_argument("--nac", default="", help="non-adiabatic coupling ⟨Φ_f|∂Φ_i/∂R⟩ at the initial geometry, one row "
                   "per atom (bohr⁻¹; ORCA output or any table) → internal conversion")
    p.add_argument("--nac-modes", default="", help="non-adiabatic coupling per initial-state mode, table 'mode, "
                   "value' (a.u. per √amu·a0)")
    p.add_argument("--soc", type=float, help="spin–orbit coupling / cm⁻¹ (root of the sum of |⟨S|H_SO|T_m⟩|² over the "
                   "triplet sublevels) → intersystem crossing")
    p.add_argument("--ht-soc", default="", help="spin-vibronic (HT) part of the SOC: table 'mode, dSOC' (cm⁻¹ per "
                   "√amu·a0)")
    p.add_argument("--triplet-initial", action="store_true", help="the initial state is the triplet (T → S): "
                   "average over its three sublevels (factor 1/3)")
    p.add_argument("--n-refr", type=float, default=1.0, help="refractive index of the medium (k_r ∝ n²)")
    p.add_argument("--floor-cm", type=float, default=0.0, help="raise frequencies below this value / cm⁻¹ to it")
    p.add_argument("--damping-fs", type=float, default=500.0, help="Gaussian damping time / fs (Gaussian "
                   "broadening σ ≈ 0.93 eV·fs / τ)")
    p.add_argument("--out", default="", help="prefix of the output files (<prefix>_rates.csv, <prefix>_spectrum.csv)")
    p.set_defaults(func=cmd_tvcf)

    p = sub.add_parser("tadf", help="S1/T1 kinetics of an emitter (TADF or conventional) from three freq fchk files: "
                       "k_r, k_IC, k_ISC, k_RISC and the T1 decay by TVCF, then lifetimes and quantum yields")
    p.add_argument("--s0", required=True, help="freq fchk of S0")
    p.add_argument("--s1", required=True, help="freq fchk of S1 (TD-DFT opt + freq)")
    p.add_argument("--t1", required=True, help="freq fchk of T1")
    p.add_argument("--e-s1", type=float, help="adiabatic S1 energy above S0 / eV (default: from the fchk files)")
    p.add_argument("--e-t1", type=float, help="adiabatic T1 energy above S0 / eV (default: from the fchk files)")
    p.add_argument("--fosc", type=float, help="S1 → S0 oscillator strength")
    p.add_argument("--e-vert", type=float, help="vertical S1 energy / eV belonging to --fosc (default: --e-s1)")
    p.add_argument("--mu-s1", type=float, help="instead of --fosc: |μ(S1→S0)| / a.u.")
    p.add_argument("--mu-t1", type=float, help="|μ(T1→S0)| / a.u. from SOC-TDDFT → phosphorescence rate")
    p.add_argument("--mu-debye", action="store_true", help="--mu-s1 / --mu-t1 are in debye")
    p.add_argument("--soc", type=float, default=None, help="S1–T1 spin–orbit coupling / cm⁻¹ (or from --soc-file)")
    p.add_argument("--soc-t1s0", type=float, default=None, help="T1–S0 spin–orbit coupling / cm⁻¹ → non-radiative "
                   "T1 decay (or from --soc-file)")
    p.add_argument("--soc-file", default="", help="spin–orbit couplings from PySOC (Gaussian; table or -c CSV), ORCA "
                   "(SOCME block) or a table 'S1, T2, value': S1–T1, S0–T1, S1–T2, S1–T3 are taken from it")
    p.add_argument("--t2", default="", help="freq fchk of T2 (optional: without it the T1 surface is used at the "
                   "energy --e-t2)")
    p.add_argument("--t3", default="", help="freq fchk of T3 (optional, as --t2)")
    p.add_argument("--e-t2", type=float, default=None, help="adiabatic T2 energy above S0 / eV → T2 in the kinetics")
    p.add_argument("--e-t3", type=float, default=None, help="adiabatic T3 energy above S0 / eV → T3 in the kinetics")
    p.add_argument("--soc-t2", type=float, default=None, help="S1–T2 spin–orbit coupling / cm⁻¹ (or from --soc-file)")
    p.add_argument("--soc-t3", type=float, default=None, help="S1–T3 spin–orbit coupling / cm⁻¹ (or from --soc-file)")
    p.add_argument("--ht-dipole", default="", help="Herzberg–Teller dμ/dQ along the S1 modes (table of ht-read: "
                   "'mode, dμx, dμy, dμz', a.u. per √amu·a0) → k_r and the spectrum")
    p.add_argument("--ht-soc", default="", help="Herzberg–Teller dSOC(S1,T1)/dQ along the S1 modes (table of ht-read: "
                   "'mode, dSOC', cm⁻¹ per √amu·a0) → k_ISC and k_RISC")
    p.add_argument("--qm-atoms", type=int, default=0, help="cluster (ONIOM) fchk files: the first N atoms are the "
                   "molecule; its Hessian block with the environment fixed is used (oniom-gen)")
    p.add_argument("--unc-gap", type=float, default=0.0, help="uncertainty of ΔE_ST / eV (standard deviation) → "
                   "intervals of the rates, lifetimes and PLQY")
    p.add_argument("--unc-soc", type=float, default=0.0, help="relative uncertainty of every SOC (lognormal σ, e.g. 0.3)")
    p.add_argument("--unc-tn", type=float, default=0.05, help="uncertainty of Tn − T1 / eV")
    p.add_argument("--unc-ktt", default="", help="range of k_TT / s⁻¹ for the uncertainty, e.g. 1e10,1e12")
    p.add_argument("--unc-samples", type=int, default=1000, help="Monte Carlo samples of the uncertainty")
    p.add_argument("--freeze-below", type=float, default=0.0, help="set the displacements of modes below this frequency "
                   "/ cm⁻¹ to zero (low-frequency torsions hindered in the solid)")
    p.add_argument("--curvilinear", action="store_true", help="displacement between the minima in internal coordinates "
                   "(large torsions of peripheral groups without the rectilinear artefact)")
    p.add_argument("--duschinsky", choices=["full", "none"], default="full", help="full: rectilinear Duschinsky rotation; none: modes paired by maximum overlap, no mixing (frequency changes kept). Use none together with --curvilinear for emitters with soft aryl torsions (spurious broadening otherwise)")
    p.add_argument("--env-cage", type=float, default=None, help="environment cage: ω_env / cm⁻¹ added in quadrature to "
                   "the S0 modes below --env-below, restraint centred at the S0 minimum (hindered low modes in a film)")
    p.add_argument("--env-modes", default="", help="environment restraint per S0 mode from lowmode-env (JSON)")
    p.add_argument("--env-below", type=float, default=200.0, help="cutoff of the caged S0 modes / cm⁻¹ (--env-cage)")
    p.add_argument("--energies", default="", help="adiabatic energies from hl-energies (JSON): E_S1, E_T1, E_T2, E_T3 "
                   "(explicit --e-* options take precedence)")
    p.add_argument("--ht-sv", default="", help="second-order spin-vibronic S1–T1 coupling via T2 along the S1 modes "
                   "(table of ht-read: 'mode, dV_sv', cm⁻¹ per √amu·a0)")
    p.add_argument("--sv-samples", type=int, default=8, help="random relative signs of the spin-vibronic terms "
                   "(mean and range are reported)")
    p.add_argument("--k-tt", type=float, default=1e11, help="internal conversion T(n+1) → T(n) / s⁻¹ (the upward rate "
                   "follows from detailed balance)")
    p.add_argument("--nac", default="", help="S1–S0 non-adiabatic coupling at the S1 geometry → internal conversion: "
                   "Gaussian log or fchk of TD(NAC) / a TD freq job, ORCA output, or a table (bohr⁻¹, one row per "
                   "atom)")
    p.add_argument("--temps", default="300")
    p.add_argument("--n-refr", type=float, default=1.0, help="refractive index of the medium (k_r ∝ n²)")
    p.add_argument("--floor-cm", type=float, default=0.0, help="raise frequencies below this value / cm⁻¹ to it")
    p.add_argument("--damping-fs", type=float, default=500.0, help="Gaussian damping time / fs")
    p.add_argument("--out", default="", help="write the results to this JSON file")
    p.add_argument("--ablate", action="store_true",
                   help="ablation: switch off Duschinsky mixing, HT, spin-vibronic coupling, T2/T3 and the energy "
                        "correction in turn and list the change of the rates")
    p.add_argument("--exp", default="", help="measured values for --ablate, e.g. k_RISC=1.0e5,k_r_S1=1.5e8,"
                                             "tau_delayed_s=2.4e-5 → log10(calc/exp) per model")
    p.add_argument("--exp-temp", default="", help="measured temperature series (CSV: T, then k_RISC, k_ISC, k_r, "
                   "tau_d / μs, tau_p / ns, PLQY): rates are also computed at these temperatures, Arrhenius activation "
                   "energies calc. vs exp. and a figure")
    p.add_argument("--disorder", default="", help="static disorder of the levels → ensemble transient and rates as "
                   "measured: film-sites JSON, a table (dS1, dT1, dT2 [, soc] per site, e.g. TD energies of MD snapshots or tadf-snap) or "
                   "sigma:S1=0.05,T1=0.045,T2=0.03,rho=0.9 (eV)")
    p.add_argument("--disorder-samples", type=int, default=2000, help="sites drawn for sigma:")
    p.add_argument("--disorder-res", default=None, help="residue of the emitter in the film-sites JSON")
    p.add_argument("--t2-shift", choices=("none", "t1", "s1"), default="none", help="T2 shift with film-sites "
                   "(no T2 charges): none (local MR state), or that of T1 / S1")
    p.add_argument("--disorder-center", action="store_true", help="keep only the spread of the shifts (levels that "
                   "already refer to the film, e.g. measured), not the mean film − gas shift")
    p.add_argument("--balance", choices=["auto", "on", "off"], default="auto", help="detailed balance between ISC and "
                   "RISC: the exothermic direction from the correlation function, the endothermic one from detailed "
                   "balance (auto: only for an inverted gap S1 < T1; on: always; off: both from correlation functions)")
    p.add_argument("--qc-out", default="", help="质控报告前缀（生成 .qc.json 和 .qc.html）")
    p.set_defaults(func=cmd_tadf)

    p = sub.add_parser("spectrum", help="Vibronic absorption, fluorescence and phosphorescence spectra from freq fchk "
                       "files (TVCF, Duschinsky, optional Herzberg–Teller): peak, FWHM, Stokes shift and comparison with "
                       "measured spectra")
    p.add_argument("--s0", required=True, help="freq fchk of S0")
    p.add_argument("--s1", required=True, help="freq fchk of S1")
    p.add_argument("--t1", default="", help="freq fchk of T1 → phosphorescence")
    p.add_argument("--e-s1", type=float, help="adiabatic S1 energy / eV (default: from the fchk files)")
    p.add_argument("--e-t1", type=float, help="adiabatic T1 energy / eV (default: from the fchk files)")
    p.add_argument("--fosc", type=float, help="oscillator strength (only needed with --ht-dipole)")
    p.add_argument("--e-vert", type=float, help="vertical energy / eV belonging to --fosc")
    p.add_argument("--mu", type=float, help="instead of --fosc: |μ(S1→S0)| / a.u.")
    p.add_argument("--mu-debye", action="store_true", help="--mu is in debye")
    p.add_argument("--ht-dipole", default="", help="dμ/dQ along the S1 modes (table of ht-read)")
    p.add_argument("--temps", default="300")
    p.add_argument("--broaden", type=float, default=0.0, help="additional Gaussian broadening, FWHM / meV "
                   "(inhomogeneous: solvent, film)")
    p.add_argument("--damping-fs", type=float, default=500.0, help="Gaussian damping time / fs (homogeneous width)")
    p.add_argument("--floor-cm", type=float, default=0.0, help="raise frequencies below this value / cm⁻¹ to it")
    p.add_argument("--exp-abs", default="", help="measured absorption spectrum (two columns: nm or eV, intensity)")
    p.add_argument("--exp-fl", default="", help="measured fluorescence (PL) spectrum")
    p.add_argument("--exp-phos", default="", help="measured phosphorescence spectrum")
    p.add_argument("--qm-atoms", type=int, default=0, help="cluster (ONIOM) fchk files: the first N atoms are the molecule")
    p.add_argument("--freeze-below", type=float, default=0.0, help="set the displacements of modes below this frequency "
                   "/ cm⁻¹ to zero")
    p.add_argument("--curvilinear", action="store_true", help="displacement between the minima in internal coordinates")
    p.add_argument("--duschinsky", choices=["full", "none"], default="full", help="full: rectilinear Duschinsky rotation; none: modes paired by maximum overlap, no mixing (frequency changes kept). Use none together with --curvilinear for emitters with soft aryl torsions (spurious broadening otherwise)")
    p.add_argument("--env-cage", type=float, default=None, help="environment cage: ω_env / cm⁻¹ added in quadrature to "
                   "the S0 modes below --env-below, restraint centred at the S0 minimum (hindered low modes in a film)")
    p.add_argument("--env-modes", default="", help="environment restraint per S0 mode from lowmode-env (JSON)")
    p.add_argument("--env-below", type=float, default=200.0, help="cutoff of the caged S0 modes / cm⁻¹ (--env-cage)")
    p.add_argument("--shift", action="store_true", help="move each calculated band onto the measured peak before the "
                   "shapes are compared and plotted")
    p.add_argument("--unit", choices=["nm", "eV"], default="nm", help="x axis of the figure")
    p.add_argument("--out", default="", help="prefix of the output files (<prefix>_<T>K.csv / .png, _summary.json)")
    p.set_defaults(func=cmd_spectrum)

    p = sub.add_parser("ht-gen", help="Gaussian inputs displaced along normal modes for Herzberg–Teller derivatives "
                       "of the transition dipole or of the SOC")
    p.add_argument("--fchk", required=True, help="freq fchk of the initial state (S1 for emission and ISC)")
    p.add_argument("--kind", choices=["soc", "dipole"], default="soc", help="soc: derivatives of the SOC (with PySOC); "
                   "dipole: derivatives of the transition dipole")
    p.add_argument("--modes", default="auto", help="auto, all, or mode numbers (1-based, increasing frequency), "
                   "e.g. 1-20,35")
    p.add_argument("--top", type=int, default=40, help="auto: number of modes (soc: largest out-of-plane core "
                   "displacement × thermal amplitude; dipole: lowest frequencies)")
    p.add_argument("--step", type=float, default=0.0, help="displacement in dimensionless units of each mode "
                   "(default 1 for dipole, 0.5 for soc)")
    p.add_argument("--fmin", type=float, default=0.0, help="only modes above this frequency / cm⁻¹")
    p.add_argument("--fmax", type=float, default=0.0, help="only modes below this frequency / cm⁻¹")
    p.add_argument("--temp", type=float, default=300.0, help="temperature of the thermal amplitudes / K")
    p.add_argument("--route", default="", help="Gaussian route line (default: TD-B3LYP-D3(BJ)/6-31G(d), nosymm; "
                   "soc: 50-50 with 6d 10f gfinput for PySOC)")
    p.add_argument("--nproc", type=int, default=16)
    p.add_argument("--mem", default="48GB")
    p.add_argument("--charge", type=int, default=0)
    p.add_argument("--mult", type=int, default=1)
    p.add_argument("--out", required=True, help="folder for the inputs")
    p.add_argument("--program", choices=["gaussian", "orca"], default="gaussian", help="program of the displaced "
                   "jobs (orca: TDA with DOSOC, --kind soc)")
    p.add_argument("--overlap", action="store_true", help="also keep what state-overlap phases need (Gaussian: more "
                   "CI coefficients and fchk files; ORCA: amplitudes down to 1e-4 and Molden files) → ht-read --overlap")
    p.add_argument("--nroots", type=int, default=10, help="ORCA: roots of each multiplicity")
    p.set_defaults(func=cmd_ht_gen)

    p = sub.add_parser("ht-read", help="Herzberg–Teller derivatives from the finished jobs of ht-gen → table for "
                       "tadf / tvcf / spectrum")
    p.add_argument("dir", help="folder written by ht-gen (with manifest.json)")
    p.add_argument("--state", type=int, default=1, help="dipole: excited state of the transition dipole")
    p.add_argument("--pair", default="S1,T1", help="soc: singlet and triplet, e.g. S1,T1 or S1,T2")
    p.add_argument("--temp", type=float, default=300.0)
    p.add_argument("--out", default="", help="table to write (default <dir>/ht_<kind>.csv)")
    p.add_argument("--overlap", action="store_true", help="signs of the T1–T2 vibronic couplings from wavefunction "
                   "overlaps with the reference job (jobs of ht-gen --overlap) → spin-vibronic table with fixed signs")
    p.add_argument("--overlap-method", choices=["wf", "tden"], default="wf", help="state overlap used with --overlap")
    p.set_defaults(func=cmd_ht_read)

    p = sub.add_parser("hl-gen", help="ORCA input for STEOM-DLPNO-CCSD singlet and triplet excitation energies at one "
                       "geometry (energies for the mixed-level scheme of hl-energies)")
    p.add_argument("--geom", required=True, help="fchk, xyz, gjf or pdb file with the geometry (usually S0, S1 or T1)")
    p.add_argument("--method", choices=["steom", "bt-steom"], default="steom")
    p.add_argument("--nroots", type=int, default=5, help="excited states of each multiplicity")
    p.add_argument("--nproc", type=int, default=16)
    p.add_argument("--maxcore", type=int, default=4000, help="memory per core / MB")
    p.add_argument("--charge", type=int, default=0)
    p.add_argument("--mult", type=int, default=1)
    p.add_argument("--solvent", default="", help="implicit solvent (ORCA CPCM), e.g. toluene")
    p.add_argument("--out", required=True, help="ORCA input file to write")
    p.set_defaults(func=cmd_hl_gen)

    p = sub.add_parser("hl-energies", help="Adiabatic S1, T1, T2, T3 energies: DFT adiabatic energies corrected by the "
                       "difference of high-level and DFT vertical energies at one geometry")
    p.add_argument("--dft-vert", required=True, help="DFT vertical energies (Gaussian TD 50-50 output or table)")
    p.add_argument("--hl-vert", required=True, help="high-level vertical energies at the same geometry (ORCA STEOM / "
                   "TDDFT output, or a table 'S1 2.84', e.g. from SCS-CC2)")
    p.add_argument("--s0", default="", help="freq fchk of S0 (for the DFT adiabatic energies)")
    p.add_argument("--s1", default="", help="freq fchk of S1")
    p.add_argument("--t1", default="", help="freq fchk of T1")
    p.add_argument("--e-s1", type=float, help="DFT adiabatic S1 energy / eV instead of the fchk files")
    p.add_argument("--e-t1", type=float, help="DFT adiabatic T1 energy / eV instead of the fchk files")
    p.add_argument("--n-triplets", type=int, default=3, help="number of triplets in the output (T1 … Tn)")
    p.add_argument("--out", default="energies.json")
    p.set_defaults(func=cmd_hl_energies)

    p = sub.add_parser("aggregate", help="Vibronic exciton spectra of the crystal (Holstein model, one-particle "
                       "approximation): Davydov splitting, H/J character, 0–0/0–1 ratio, FWHM, dilution and disorder")
    p.add_argument("--cif", required=True)
    p.add_argument("--cutoff", type=float, default=4.0, help="contact distance for the dimers / Å")
    p.add_argument("--charges", default="indo", help="'indo' or a Gaussian log with transition charges (as exciton)")
    p.add_argument("--active", type=int, default=12, help="INDO/S–CIS active space (occupied and virtual orbitals)")
    p.add_argument("--mu", type=float, help="rescale the transition charges to this transition dipole / D")
    p.add_argument("--screening", type=float, help="screening factor of the Coulomb coupling")
    p.add_argument("--n-refr", type=float, help="refractive index; screening = 1/n² unless --screening is given")
    p.add_argument("--s0", default="", help="freq fchk of S0 (effective mode, S and E00 from S0/S1)")
    p.add_argument("--s1", default="", help="freq fchk of S1")
    p.add_argument("--cut-cm", type=float, default=800.0, help="modes above this frequency form the effective mode")
    p.add_argument("--omega", type=float, default=170.0, help="without fchk files: effective mode / meV")
    p.add_argument("--hr", type=float, default=1.0, help="without fchk files: Huang–Rhys factor of the effective mode")
    p.add_argument("--e00", type=float, default=0.0, help="0–0 energy of the monomer / eV (default from the fchk files)")
    p.add_argument("--sigma", type=float, default=0.0, help="Gaussian width of each line / meV (default: from the "
                   "low-frequency modes)")
    p.add_argument("--vmax", type=int, default=4, help="vibrational quanta of the effective mode")
    p.add_argument("--supercell", default="4,4,2", help="periodic supercell of the exciton Hamiltonian")
    p.add_argument("--r-max", type=float, default=25.0, help="range of the couplings / Å")
    p.add_argument("--conc", default="1", help="fractions of occupied sites (emitter concentration), e.g. 1,0.3,0.05")
    p.add_argument("--sigma-static", type=float, default=0.0, help="static site-energy disorder σ / meV")
    p.add_argument("--realizations", type=int, default=10, help="disorder / dilution realizations")
    p.add_argument("--md-ps", type=float, default=0.0, help="rigid-body MD for the dynamic disorder of the couplings / ps")
    p.add_argument("--md-equil", type=float, default=3.0, help="MD equilibration / ps")
    p.add_argument("--temp", type=float, default=300.0)
    p.add_argument("--seed", type=int, default=1, help="random seed of the realizations")
    p.add_argument("--out", default="", help="JSON (and PNG) to write")
    p.set_defaults(func=cmd_aggregate)

    p = sub.add_parser("oniom-gen", help="ONIOM (QM:UFF) clusters from the CIF: the molecule in its crystal environment "
                       "for S0/S1/T1 optimizations and frequencies (rates and spectra in the solid with --qm-atoms)")
    p.add_argument("--cif", required=True)
    p.add_argument("--radius", type=float, default=5.0, help="environment: molecules with an atom within this distance "
                   "of the central molecule / Å")
    p.add_argument("--charges", default="", help="per-atom charges of the monomer in the atom order of the crystal "
                   "molecule (Multiwfn .chg or one value per line) → electrostatic embedding")
    p.add_argument("--level", default="b3lyp/6-31g(d)", help="QM method/basis of the high layer")
    p.add_argument("--nproc", type=int, default=16)
    p.add_argument("--mem", default="48GB")
    p.add_argument("--out", required=True, help="folder for the inputs")
    p.set_defaults(func=cmd_oniom_gen)

    p = sub.add_parser("modes", help="Mode-resolved diagnostics of one transition: λ per mode, large-amplitude "
                       "low-frequency modes, Duschinsky purity, leave-one-out rates, Cartesian vs curvilinear λ")
    p.add_argument("--initial", required=True, help="freq fchk of the initial state")
    p.add_argument("--final", required=True, help="freq fchk of the final state")
    p.add_argument("--nac", default="", help="non-adiabatic coupling (as tadf --nac) → k_IC instead of the FC rate")
    p.add_argument("--de", type=float, help="adiabatic gap / eV (default from the fchk files)")
    p.add_argument("--temp", type=float, default=300.0)
    p.add_argument("--top", type=int, default=8, help="candidate modes for the leave-one-out rates")
    p.add_argument("--low-cm", type=float, default=400.0, help="low-frequency range for the candidates / cm⁻¹")
    p.add_argument("--floor-cm", type=float, default=0.0, help="raise frequencies below this value / cm⁻¹ to it")
    p.add_argument("--damping-fs", type=float, default=500.0, help="Gaussian damping time / fs")
    p.add_argument("--curvilinear", action="store_true", help="displacements in internal coordinates")
    p.add_argument("--duschinsky", choices=["full", "none"], default="full", help="full: rectilinear Duschinsky "
                   "rotation; none: modes paired by maximum overlap, no mixing")
    p.add_argument("--out", default="", help="CSV of the per-mode table")
    p.set_defaults(func=cmd_modes)

    p = sub.add_parser("optoel", help="Charge transport and photophysics of one crystal in one run: hole/electron "
                       "mobilities, exciton coupling and aggregate emission, TADF rates and emission FWHM")
    p.add_argument("--cif", required=True)
    p.add_argument("--s0", required=True, help="freq fchk of S0")
    p.add_argument("--s1", required=True, help="freq fchk of S1")
    p.add_argument("--t1", required=True, help="freq fchk of T1")
    p.add_argument("--cation", default="", help="freq fchk of the cation → λ_h")
    p.add_argument("--anion", default="", help="freq fchk of the anion → λ_e")
    p.add_argument("--lam-h", type=float, default=0.0, help="λ_h / eV instead of --cation")
    p.add_argument("--lam-e", type=float, default=0.0, help="λ_e / eV instead of --anion")
    p.add_argument("--fosc", type=float, help="S1 → S0 oscillator strength")
    p.add_argument("--soc", type=float, default=None, help="S1–T1 SOC / cm⁻¹")
    p.add_argument("--soc-file", default="", help="SOC from PySOC / ORCA / table (as tadf)")
    p.add_argument("--nac", default="", help="S1–S0 NAC (as tadf)")
    p.add_argument("--e-t2", type=float, default=None, help="adiabatic T2 energy / eV (with --soc-file)")
    p.add_argument("--energies", default="", help="adiabatic energies from hl-energies (JSON)")
    p.add_argument("--j-scale", type=float, default=1.0, help="factor on the EHT couplings (e.g. from a DFT calibration)")
    p.add_argument("--cutoff", type=float, default=4.0)
    p.add_argument("--temp", type=float, default=300.0)
    p.add_argument("--no-exciton", action="store_true", help="skip the exciton couplings and aggregate spectrum")
    p.add_argument("--out", default="", help="JSON with all results")
    p.set_defaults(func=cmd_optoel)

    p = sub.add_parser("hopping", help="Hopping mobility with dynamic coupling disorder: rates with <V²> = <V>² + σ_V² "
                                       "from ceds mc / md / traj (Marcus, MLJ or FGR), zero-field tensor on the "
                                       "crystal graph, static vs dynamic, optional KMC check")
    p.add_argument("--cif", required=True, help="Crystal structure (CIF)")
    p.add_argument("--stats", required=True,
                   help="ceds mc / md / traj result csv (<V>, σ_V per group and T) or a table: group, hole, electron, "
                        "sigma_hole, sigma_electron (meV)")
    p.add_argument("--lam", type=float, help="reorganization energy / eV (both carriers)")
    p.add_argument("--lam-h", type=float, help="λ of holes / eV")
    p.add_argument("--lam-e", type=float, help="λ of electrons / eV")
    p.add_argument("--model", choices=["marcus", "mlj", "fgr"], default="marcus", help="rate expression")
    p.add_argument("--hw", type=float, default=0.17, help="MLJ effective mode / eV")
    p.add_argument("--f-classical", type=float, default=0.3,
                   help="MLJ: fraction of λ from low-frequency modes, treated classically (default 0.3)")
    p.add_argument("--lam-out", type=float, default=0.0, help="classical (outer-sphere) λ / eV, added to λ")
    p.add_argument("--modes", nargs="+", help="FGR: mode files of reorg-decomp (<prefix>_neutral_modes.csv, "
                                              "<prefix>_ion_modes.csv)")
    p.add_argument("--classical-below", type=float, default=0.0, help="FGR: modes below this / cm⁻¹ classical")
    p.add_argument("--temps", default="", help="Temperatures / K (default: those of --stats; 300 for a table)")
    p.add_argument("--carrier", choices=["hole", "electron", "both"], default="both")
    p.add_argument("--cutoff", type=float, default=4.0, help="Neighbour criterion: shortest atom-atom distance / Å "
                                                             "(as in ceds)")
    p.add_argument("--kmc", action="store_true", help="independent KMC check of the tensor")
    p.add_argument("--out", default="", help="csv of μ_static, μ_dynamic per T and carrier")
    p.set_defaults(func=cmd_hopping)

    p = sub.add_parser("cif-clean", help="Solvates: split the cell into host and solvent molecules, report SQUEEZE / "
                                         "solvent-mask voids (solvent molecules per host), solvent-accessible void "
                                         "of the host lattice, write the desolvated P1 CIF")
    p.add_argument("cif", help="Crystal structure (CIF)")
    p.add_argument("--out", default="", help="desolvated CIF (P1, host molecules only)")
    p.add_argument("--probe", type=float, default=1.2, help="probe radius / Å for the void (default 1.2, as PLATON)")
    p.add_argument("--json", default="", help="report as JSON")
    p.set_defaults(func=cmd_cif_clean)

    p = sub.add_parser("md-setup", help="GROMACS crystal MD from the CIF and Sobtop itp/top: atom order matched by "
                                        "bond graph, supercell, triclinic box, topol.top, EM/NVT/NPT/production mdp "
                                        "per temperature, run_md.bat / run_md.sh; frames for ceds traj")
    p.add_argument("--cif", required=True, help="Crystal structure (CIF)")
    p.add_argument("--itp", nargs="+", required=True,
                   help="Sobtop .itp / .top of the molecule (and of the solvent with --keep-solvent)")
    p.add_argument("--outdir", default="md", help="output directory")
    p.add_argument("--name", default="", help="system name (default: the CIF name)")
    p.add_argument("--supercell", default="", help="na,nb,nc (default: every box width ≥ 2 (r_c + 0.15 nm))")
    p.add_argument("--rc", type=float, default=1.2, help="cut-off / nm")
    p.add_argument("--temps", default="300", help="Temperatures / K, e.g. 100,150,200,250,300")
    p.add_argument("--nvt-ps", type=float, default=20, help="NVT equilibration / ps")
    p.add_argument("--npt-ps", type=float, default=200, help="NPT lattice equilibration / ps")
    p.add_argument("--prod-ps", type=float, default=50, help="production / ps (frames every --out-fs)")
    p.add_argument("--out-fs", type=float, default=5, help="frame interval of the production run / fs")
    p.add_argument("--keep-solvent", action="store_true", help="keep the explicit solvent molecules (needs their itp)")
    p.set_defaults(func=cmd_md_setup)

    p = sub.add_parser("batch2-gen", help="Second batch of Gaussian / ORCA jobs from the first (per molecule folder): "
                                          "PySOC TD at the S1 and T1 minima, four-point single points, polarizability, "
                                          "ORCA S1–S0 NACME; run_pysoc.bat")
    p.add_argument("root", help="folder of batch 1 (one sub-folder per molecule with NAME_01_S0_optfreq.gjf …)")
    p.add_argument("--molecules", nargs="+", help="only these molecule folders")
    p.add_argument("--nstates", type=int, default=10, help="TD states of the SOC jobs")
    p.add_argument("--overwrite", action="store_true", help="rewrite existing batch-2 inputs")
    p.add_argument("--only", default="", help="only these jobs, e.g. 06,07,13 (SOC and NAC)")
    p.set_defaults(func=cmd_batch2_gen)

    p = sub.add_parser("lowmode-env", help="Low-frequency modes in the environment from MD: variance of the S0 mode "
                       "coordinates of the molecule in a film (and in a reference run of the free molecule) → stiffer "
                       "caged modes for tadf / spectrum (--env-modes)")
    p.add_argument("--s0", required=True, help="freq fchk of S0 (atom order of the trajectories)")
    p.add_argument("--traj", nargs="+", required=True, help="MD of the molecule in its environment: .gro (all copies of "
                   "residue --res) or multi-frame .xyz")
    p.add_argument("--res", default=None, help="residue name of the molecule in the .gro files")
    p.add_argument("--ref", nargs="*", default=None, help="reference MD of the free molecule with the same force field "
                   "(gas phase or dilute solution): cancels the force-field error")
    p.add_argument("--ref-res", default=None, help="residue name in the reference .gro (default --res)")
    p.add_argument("--frames", type=int, default=0, help="last N frames of each file (0 = all)")
    p.add_argument("--temp", type=float, default=300.0, help="temperature of the MD / K")
    p.add_argument("--below", type=float, default=200.0, help="S0 modes below this frequency / cm⁻¹ are caged")
    p.add_argument("--out", default="", help="JSON for --env-modes (default lowmode_env.json)")
    p.set_defaults(func=cmd_lowmode_env)

    p = sub.add_parser("risc-rank", help="Does a set of computed levels and S1–Tn spin–orbit couplings rank the "
                       "measured k_RISC of a series correctly? Marcus rate per triplet channel (pre-equilibrated "
                       "triplets), λ scanned, Spearman ρ against experiment and against simple descriptors")
    p.add_argument("--mol", nargs="+", action="append", default=[], metavar="ITEM",
                   help="NAME LEVELS [SOC]: levels from a Gaussian TD(50-50) / ORCA TDDFT / STEOM output or a table "
                   "('S1 2.90'); SOC from ORCA (DOSOC), PySOC or a table ('S1, T2, 1.50'); repeat for each molecule")
    p.add_argument("--k-exp", nargs="*", help="measured k_RISC / s⁻¹, NAME=value")
    p.add_argument("--dest-exp", nargs="*", help="measured ΔE_ST / eV, NAME=value: ranked as a further descriptor "
                   "(does the measured gap alone order k_RISC?)")
    p.add_argument("--ref", nargs="*", help="reference levels and SOC of the literature, NAME=table file; ranked as "
                   "a second set, and used for the SOC of molecules given without one")
    p.add_argument("--lam", nargs="+", type=float, default=[0.05, 0.1, 0.2],
                   help="reorganization energies / eV of the S1 ↔ Tn conversion to scan")
    p.add_argument("--triplets", type=int, default=3, help="triplets taken into account")
    p.add_argument("--set", nargs="*", help="what-if values of the computed set: NAME:T2=3.12 (level / eV) or "
                   "NAME:SOC_T2=0.6 (cm⁻¹), e.g. a T2 placed where the 77 K phosphorescence puts it")
    p.add_argument("--temperature", type=float, default=300.0, help="temperature / K")
    p.add_argument("--methods", default="", help="JSON of dh-energies --methods instead of --mol: every functional is "
                   "ranked, triplets by character, SOC assigned to them by the overlap of the configurations")
    p.add_argument("--soc", nargs="*", help="with --methods: SOC outputs NAME=file (default: column soc of the table)")
    p.add_argument("--series", default="", help="with --methods: only the molecules of this series (column series)")
    p.add_argument("--exclude", nargs="*", help="molecules shown but not counted in ρ, NAME=reason")
    p.add_argument("--shift", nargs="+", type=float, default=None, metavar="EV", help="shift E(S1) of all molecules from "
                   "MIN to MAX in steps (default 0 0.3 0.05) and follow ρ")
    p.add_argument("--noise", type=float, default=0.0, help="random error of E(S1) / eV, independent for every molecule: "
                   "distribution of ρ (Monte Carlo)")
    p.add_argument("--figure", action="store_true", help="figures: ρ against the shift, measured k_RISC against ΔE_ST, "
                   "shares of the T1, T2, T3 channels")
    p.add_argument("--out", default="", help="prefix of the outputs (default risc_rank)")
    p.set_defaults(func=cmd_risc_rank)

    p = sub.add_parser("emitter-report", help="One emitter from its batch folder: tadf (rates, multistate kinetics, "
                       "uncertainty) and spectrum with the best energies found (STEOM-corrected, else measured S1/T1, "
                       "else TD-DFT), SOC from ORCA job 15 or given, NAC from job 13; table against experiment, figure")
    p.add_argument("folder", help="molecule folder (NAME_01_S0_optfreq.fchk …)")
    p.add_argument("--name", default=None, help="molecule name (default: the folder name)")
    p.add_argument("--mode", choices=("auto", "steom", "exp", "td"), default="auto",
                   help="source of the energies (auto: STEOM if finished, else --levels, else TD-DFT)")
    p.add_argument("--levels", default="", help="measured adiabatic levels / eV, e.g. S1=2.67,T1=2.51 (T2=… optional)")
    p.add_argument("--t2-gap", type=float, default=None, help="T2 − S1 / eV with --levels (default: vertical TD "
                   "energies of job 06)")
    p.add_argument("--soc", default="", help="SOC / cm⁻¹ when ORCA job 15 is not finished, e.g. S1T1=0.27,S1T2=1.7")
    p.add_argument("--fosc", type=float, default=None, help="S1 → S0 oscillator strength (default: STEOM, else TD)")
    p.add_argument("--e-vert", type=float, default=None, help="vertical energy / eV belonging to --fosc")
    p.add_argument("--exp", default="", help="measured values or a file: k_r, k_ISC, k_RISC (s⁻¹), tau_p_ns, "
                   "tau_d_us, PLQY, peak_nm, fwhm_nm, fwhm_meV, e.g. k_r=5.5e7,k_RISC=1.1e5")
    p.add_argument("--temps", default="300", help="temperatures / K (the report uses 300 K)")
    p.add_argument("--unc-gap", type=float, default=None, help="σ of the energy gaps / eV (default 0.05 STEOM, 0.03 "
                   "measured, 0.1 TD)")
    p.add_argument("--unc-soc", type=float, default=0.3, help="relative σ of the SOC (lognormal)")
    p.add_argument("--unc-tn", type=float, default=0.05, help="σ of Tn − T1 / eV")
    p.add_argument("--unc-samples", type=int, default=200, help="Monte Carlo samples")
    p.add_argument("--broaden", type=float, default=None, help="extra Gaussian broadening of the spectrum, FWHM / meV")
    p.add_argument("--exp-temp", default="", help="variable-temperature data (as tadf --exp-temp)")
    p.add_argument("--disorder", default="", help="static disorder in the film (as tadf --disorder): film-sites JSON, "
                   "table or sigma:…; the rates then come from the ensemble transient, the spectrum gets the "
                   "inhomogeneous broadening")
    p.add_argument("--disorder-res", default=None, help="residue of the emitter in the film-sites JSON")
    p.add_argument("--t2-shift", choices=("none", "t1", "s1"), default="none", help="T2 shift with film-sites")
    p.add_argument("--env-cage", type=float, default=None, help="environment cage ω_env / cm⁻¹ on the low S0 modes "
                   "(as tadf --env-cage)")
    p.add_argument("--env-modes", default="", help="environment restraint per S0 mode from lowmode-env (JSON)")
    p.add_argument("--env-below", type=float, default=200.0, help="cutoff of the caged S0 modes / cm⁻¹ (--env-cage)")
    p.add_argument("--out", default="", help="prefix of the report (default <folder>/<name>_report)")
    p.add_argument("--vib-model", choices=["full", "mr"], default="full", help="full: Cartesian displacements and "
                   "rectilinear Duschinsky rotation; mr: curvilinear displacements without Duschinsky rotation "
                   "(recommended for emitters with soft aryl torsions)")
    p.set_defaults(func=cmd_emitter_report)

    p = sub.add_parser("status", help="State of all Gaussian / ORCA jobs of a folder: done, imaginary frequencies, "
                       "error (with the reason), running, stopped, not started; missing fchk; next steps; merging the "
                       "outputs of a second computer")
    p.add_argument("root", help="job folder (batch layout with one sub-folder per molecule, or a folder of inputs)")
    p.add_argument("--merge-from", default="", help="copy of the job folder from another computer: finished outputs "
                   "(and their fchk) that are more complete than the local ones are copied in first")
    p.add_argument("--dry-run", action="store_true", help="with --merge-from: only list what would be copied")
    p.add_argument("--running-min", type=float, default=30.0, help="an unfinished output written to within this "
                   "many minutes counts as running")
    p.add_argument("--csv", default="", help="table file (default <root>/job_status.csv)")
    p.set_defaults(func=cmd_status)

    p = sub.add_parser("site-charges-gen", help="Gaussian inputs 17–21: CHELPG charges of S0, S1, T1 (relaxed "
                       "densities), cation and anion at the S0 minimum for the site energies of film-sites")
    p.add_argument("root", help="folder of the molecule folders (batch1-gen layout)")
    p.add_argument("--molecules", nargs="+", help="only these molecule folders")
    p.add_argument("--overwrite", action="store_true", help="rewrite existing inputs 17–21")
    p.set_defaults(func=cmd_site_charges_gen)

    p = sub.add_parser("film-sites", help="Doped film (MD .gro): energy of every molecule in its environment "
                       "(charges + Thole induction): S1, T1, cation, anion; energetic disorder σ, solid-state levels, "
                       "trap depths of the emitter, inhomogeneous broadening of the emission")
    p.add_argument("--gro", nargs="+", required=True, help="film structure(s), e.g. the frames of film-run")
    p.add_argument("--species", nargs="+", required=True, help="RESNAME=molecule folder (batch layout: 01 geometry, "
                   "17–21 charges, 12 polarizability) or RESNAME=structure file")
    p.add_argument("--multipoles", nargs="*", metavar="RES=FILE", help="distributed multipoles of the neutral molecule "
                   "per residue (GDMA punch, e.g. TMBT=tmbt.punch): charge, dipole and quadrupole in the permanent field; "
                   "or the MD itp (RES=mol.itp): its force-field charges replace the neutral charges")
    p.add_argument("--ion-multipoles", nargs="*", metavar="RES:STATE=FILE",
                   help="distributed multipoles of the ions (e.g. TAPC:cation=TAPC_cation.punch): the charge change "
                   "and the dipole and quadrupole changes of the ion in the permanent field; needs --multipoles of the "
                   "neutral molecule (same charge model)")
    p.add_argument("--guest", required=True, help="residue name of the emitter")
    p.add_argument("--sample-hosts", type=int, default=10, help="host molecules sampled per frame")
    p.add_argument("--frames", type=int, default=0, help="last N frames of each .gro (0 = all)")
    p.add_argument("--radius", type=float, default=20.0, help="cluster radius / Å")
    p.add_argument("--r-dd", type=float, default=0.0, help="dipole–dipole cutoff / Å (sparse solver, ~10× faster at "
                   "10 Å; 0 = dense, exact absolute levels)")
    p.add_argument("--r-pol", type=float, default=0.0, help="radius / Å of the self-consistent zone (0 = whole cluster)")
    p.add_argument("--gas", nargs="*", help="gas-phase values, e.g. GST:IP=6.0,EA=0.3,S1=2.70,T1=2.61")
    p.add_argument("--spectrum", default="", help="calculated emitter spectrum (spectrum CSV) to broaden")
    p.add_argument("--quiet", action="store_true")
    p.add_argument("--out", default="", help="prefix of the JSON and PNG (default film_sites)")
    p.set_defaults(func=cmd_film_sites)

    p = sub.add_parser("dma", help="Distributed multipole analysis of a Gaussian fchk (the algorithm of Stone's GDMA "
                       "2.3, validated against its reference outputs): atom-centred charges, dipoles, quadrupoles … "
                       "written as a GDMA punch file for site-disorder / film-sites / polar --multipoles")
    p.add_argument("fchk", help="formatted checkpoint of the neutral molecule (formchk), e.g. NAME_01_S0_optfreq.fchk")
    p.add_argument("--out", default="", help="punch file (default: name of the fchk with .punch)")
    p.add_argument("--limit", type=int, default=4, help="highest rank at the heavy atoms (GDMA Limit)")
    p.add_argument("--limit-h", type=int, default=1, help="highest rank at hydrogen atoms; the higher ranks go to the "
                   "nearest heavy atom (GDMA Limit 1 H)")
    p.add_argument("--radius", type=float, default=0.65, help="site radius / Å of the heavy atoms (GDMA default)")
    p.add_argument("--radius-h", type=float, default=0.325, help="site radius / Å of hydrogen atoms (GDMA default)")
    p.add_argument("--switch", type=float, default=4.0, help="overlap densities with an exponent sum above this value "
                   "are treated analytically (original DMA), the others on Becke-partitioned grids; 0: original DMA "
                   "only (GDMA Switch)")
    p.add_argument("--density", default="SCF", help="density in the fchk (Total SCF Density; e.g. CC, MP2)")
    p.add_argument("--jobs", type=int, default=0, help="worker processes for the grid part (0: all cores, at most 61)")
    p.set_defaults(func=cmd_dma)

    p = sub.add_parser("site-disorder", help="Energetic disorder of a film (MD .gro): site energies of every "
                       "molecule with charges + Thole induction, σ split into static and dynamic parts, spatial "
                       "correlation C(r), width of neighbour energy differences; per-site CSV for KMC")
    p.add_argument("--gro", nargs="+", required=True, help="film structure(s); several frames give σ_static/σ_dyn")
    p.add_argument("--species", nargs="+", required=True, help="as in film-sites")
    p.add_argument("--multipoles", nargs="*", metavar="RES=FILE", help="distributed multipoles of the neutral molecule "
                   "per residue (GDMA punch, e.g. TMBT=tmbt.punch): charge, dipole and quadrupole in the permanent field; "
                   "or the MD itp (RES=mol.itp): its force-field charges replace the neutral charges")
    p.add_argument("--ion-multipoles", nargs="*", metavar="RES:STATE=FILE",
                   help="distributed multipoles of the ions (e.g. TAPC:cation=TAPC_cation.punch): the charge change "
                   "and the dipole and quadrupole changes of the ion in the permanent field; needs --multipoles of the "
                   "neutral molecule (same charge model)")
    p.add_argument("--res", nargs="*", help="residues to evaluate (default: all)")
    p.add_argument("--states", nargs="+", default=["cation", "anion"], choices=("cation", "anion", "S1", "T1"),
                   help="states whose site energies are computed (cation = hole, anion = electron)")
    p.add_argument("--mode", choices=("full", "static"), default="full",
                   help="full: charges + Thole induction; static: permanent charges only (fast)")
    p.add_argument("--max-sites", type=int, default=0, help="molecules sampled per frame (0 = all)")
    p.add_argument("--geometry", choices=("auto", "md", "qm"), default="auto", help="auto: qm for rigid molecules, md "
                   "for flexible ones (RMSD to the reference > 0.5 Å); md: MD coordinates; qm: reference geometry "
                   "superposed onto each molecule (λ_out without force-field vibrations)")
    p.add_argument("--r-dd", type=float, default=10.0, help="dipole–dipole cutoff / Å of the sparse solver (0 = dense, "
                   "exact; 10 Å: ~10× faster, site-energy differences within ~3 meV)")
    p.add_argument("--r-pol", type=float, default=0.0, help="radius / Å of the self-consistent zone; beyond it "
                   "first-order screened induction up to --radius (0 = whole cluster)")
    p.add_argument("--z-period", default="none", help="z periodicity: none (slab), box (3D-periodic MD box), auto "
                   "(stack the film: thickness + mean spacing) or a period in Å; same value in site-disorder and "
                   "film-couplings")
    p.add_argument("--trim-z", type=float, default=0.0, help="drop molecules within this distance (Å) of the top and "
                   "bottom of the film (before stacking); same value in site-disorder and film-couplings")
    p.add_argument("--frames", type=int, default=0, help="last N frames of each .gro (0 = all)")
    p.add_argument("--radius", type=float, default=20.0, help="cluster radius / Å")
    p.add_argument("--jobs", type=int, default=1, help="worker processes (molecules of all frames shared out; same "
                   "result as 1). Windows cap 61. Set MOBILIS_MAX_WORKERS for a lower limit")
    p.add_argument("--r-max", type=float, default=30.0, help="largest distance of C(r) / Å")
    p.add_argument("--dr", type=float, default=1.0, help="bin width of C(r) / Å")
    p.add_argument("--r-nn", type=float, default=0.0, help="neighbour cutoff / Å (0 = first minimum of g(r))")
    p.add_argument("--static-corr", action="store_true", help="correlate frame-averaged energies (static disorder)")
    p.add_argument("--reference", default="", help="reference structure (.gro, last frame; e.g. minimized crystal or "
                   "0 K film with the same molecules): shift of the mean site energy of the MD frames against it")
    p.add_argument("--temperature", type=float, default=300.0, help="temperature of the GDM estimate / K")
    p.add_argument("--gas", nargs="*", help="gas-phase IP / EA for the solid-state levels, e.g. CBP:IP=7.10,EA=0.45")
    p.add_argument("--onset-k", type=float, default=2.0, help="onset of the solid-state IE / EA = mean ∓ k·σ (Mondal "
                   "2021: k = 2)")
    p.add_argument("--quiet", action="store_true")
    p.add_argument("--out", default="", help="prefix of the outputs (default site_disorder)")
    p.set_defaults(func=cmd_site_disorder)

    p = sub.add_parser("site-conf", help="Conformational site-energy disorder of a film: EHT HOMO / LUMO of every "
                       "molecule, DFT IP / EA of a few MD conformers (Gaussian single points), linear map, added to "
                       "the site energies of site-disorder")
    p.add_argument("--gro", nargs="+", required=True, help="same .gro as site-disorder")
    p.add_argument("--species", nargs="+", required=True, help="as in site-disorder")
    p.add_argument("--res", nargs="*", help="residues (default: all)")
    p.add_argument("--frames", type=int, default=0, help="last N frames of each .gro (0 = all; same as site-disorder)")
    p.add_argument("--export", default="", help="write Gaussian single points of --n-conf conformers to this folder")
    p.add_argument("--sample-holes",action="store_true",help="probability export: only neutral/cation pairs")
    p.add_argument("--sampling",choices=["ranked","random","stratified"],default="ranked",
                   help="ranked for calibration, probability samples for sampling-read")
    p.add_argument("--exclude",action="append",default=[],help="prior conformers.csv, exclude entire molecules")
    p.add_argument("--strata",type=int,default=4,help="HOMO rank strata for stratified sampling")
    p.add_argument("--n-conf", type=int, default=12, help="molecules (or conformers) per species, spread over the EHT HOMO range")
    p.add_argument("--extend-frames", type=int, default=0,
                   help="with --export of an existing conformer folder: add this many frames per molecule (the same "
                   "molecules, frames not yet used, spread over the trajectory) as new conf_xxx folders; finished "
                   "jobs are kept. Use the same --gro, --species, --frames and --level as for the first export")
    p.add_argument("--extend-molecules", type=int, default=0,
                   help="with --export of an existing conformer folder: add this many new molecules per species, "
                   "chosen where the EHT HOMO distribution has the largest gaps, each in --repeat-frames frames")
    p.add_argument("--repeat-frames", type=int, default=4,
                   help="frames per molecule (1: single conformers); several frames give the static DFT disorder directly")
    p.add_argument("--relax", action="store_true",
                   help="also export a partial relaxation: neutral optimized with the torsions of the rotatable bonds "
                   "frozen at the MD values, ions at that geometry (*_rlx jobs; removes force-field bond-length noise)")
    p.add_argument("--level", default="", help="method/basis of the single points (default B3LYP/6-31G(d))")
    p.add_argument("--nproc", type=int, default=8, help="%%nprocshared of the single points")
    p.add_argument("--mem", default="8GB", help="%%mem of the single points")
    p.add_argument("--embed", type=float, default=0.0,
                   help="also write embedded single points: neutral ESP charges of all molecules within this distance "
                   "/ Å (e.g. 15) as point charges")
    p.add_argument("--embed-carriers", nargs="+", choices=["hole", "electron"], default=["hole", "electron"],
                   help="embedded jobs: hole (neutral + cation), electron (neutral + anion)")
    p.add_argument("--z-period", default="none", help="none or box (bulk glass): periodic images along z for --embed")
    p.add_argument("--calibrate", default="", help="folder of finished single points: fit IP / EA against the EHT levels")
    p.add_argument("--conf-model", choices=["auto", "map", "gauss", "combined"], default="auto",
                   help="conformational term: map (linear EHT → DFT map), gauss (per-molecule static offsets with the "
                   "static σ of the DFT conformers), auto (gauss when the map has R² < 0.5), combined (optional: map "
                   "between molecules plus an offset for the part it misses, with a bootstrap interval; wants 12 or more "
                   "molecules)")
    p.add_argument("--seed", type=int, default=0, help="--conf-model gauss or combined: random seed")
    p.add_argument("--conf-source", choices=["gas", "env", "relax"], default="gas",
                   help="conformational term from gas-phase single points (gas), from the embedded single points "
                   "minus the site-disorder shift of the same molecule (env: the term as it acts inside the film; "
                   "needs --embed jobs and --sites) or from the partially relaxed single points (relax: --relax jobs)")
    p.add_argument("--conf-polarize", action="store_true",
                   help="add the conformer-specific charge redistribution of the ion in the polarizable film: Δq of "
                   "each conformer (from its outputs) instead of one Δq per species, Thole induction as site-disorder")
    p.add_argument("--pol-ref", choices=["mean", "species"], default="mean",
                   help="--conf-polarize reference Δq: mean of the conformers (same charge model) or the species Δq "
                   "of site-disorder")
    p.add_argument("--pol-radius", type=float, default=20.0, help="--conf-polarize: cluster radius / Å")
    p.add_argument("--pol-inner", type=float, default=14.0,
                   help="--conf-polarize: molecules within this distance / Å carry induced dipoles (self-consistent); "
                   "the others polarize to first order (0 = whole cluster, slow)")
    p.add_argument("--sampling-target", type=float, default=10.0,
                   help="target standard error (meV) of the conformational σ: the report says how many molecules "
                   "it needs")
    p.add_argument("--sites", default="", help="_sites.csv of site-disorder: write <out>_sites.csv with the "
                   "conformational term added")
    p.add_argument("--quiet", action="store_true")
    p.add_argument("--out", default="", help="output prefix")
    p.set_defaults(func=cmd_site_conf)

    p = sub.add_parser("film-couplings", help="Transfer integrals of all neighbouring molecules of a film (MD .gro, "
                       "hosts and guests): EHT on every frame, J distribution per pair type, distance decay, "
                       "off-diagonal disorder Σ, dynamic disorder of J (σ_J/⟨J⟩, ⟨J⟩²/⟨J²⟩), DFT calibration; "
                       "pair CSV for KMC")
    p.add_argument("--gro", nargs="+", required=True, help="film structure(s); several frames give the dynamic disorder")
    p.add_argument("--species", nargs="+", required=True, help="as in film-sites")
    p.add_argument("--res", nargs="*", help="residues whose pairs are computed (default: all)")
    p.add_argument("--frames", type=int, default=0, help="last N frames of each .gro (0 = all)")
    p.add_argument("--cutoff", type=float, default=4.0, help="neighbour criterion: shortest heavy-atom distance / Å")
    p.add_argument("--geometry", choices=("auto", "qm", "md"), default="auto",
                   help="auto: qm for rigid molecules, md for flexible ones (RMSD to the reference > 0.5 Å); qm: "
                   "superposed reference geometry (packing only); md: MD coordinates (needs H atoms)")
    p.add_argument("--pi", action="store_true", help="use the highest occupied / lowest empty π orbitals")
    p.add_argument("--orbitals", type=int, default=1,
                   help="frontier orbitals per molecule: J = √(ΣJ_ij²/n²) over HOMO…HOMO-(n-1) (LUMO…LUMO+(n-1)); "
                   "2 for molecules with two weakly coupled chromophores (TAPC)")
    p.add_argument("--max-pairs", type=int, default=0, help="pairs sampled per frame (0 = all)")
    p.add_argument("--z-period", default="none", help="z periodicity: none (slab), box (3D-periodic MD box), auto "
                   "(stack the film: thickness + mean spacing) or a period in Å; same value in site-disorder and "
                   "film-couplings")
    p.add_argument("--trim-z", type=float, default=0.0, help="drop molecules within this distance (Å) of the top and "
                   "bottom of the film (before stacking); same value in site-disorder and film-couplings")
    p.add_argument("--pairs", default="", help="read the pairs CSV of an earlier run instead of computing")
    p.add_argument("--export-dimers", default="", help="folder for Gaussian projection inputs of representative pairs")
    p.add_argument("--full-dft",action="store_true",help="export every enumerated Gaussian pair to a new directory and seal inputs")
    p.add_argument("--calib-pairs", type=int, default=20, help="number of pairs for --export-dimers")
    p.add_argument("--level", default="", help="method/basis of the dimer inputs (default B3LYP/6-31G(d); "
                   "ADF: PW91/TZP)")
    p.add_argument("--engine", choices=["gaussian", "adf"], default="gaussian",
                   help="reference couplings of --export-dimers: gaussian (projection method) or adf (fragment method)")
    p.add_argument("--adf-style", choices=["ams", "classic"], default="ams", help="ams: AMS2020+; classic: ADF2019-")
    p.add_argument("--nproc", type=int, default=8, help="%%nprocshared of the dimer inputs")
    p.add_argument("--mem", default="8GB", help="%%mem of the dimer inputs")
    p.add_argument("--calibrate", default="", help="folder of finished dimer jobs: J_DFT ≈ k·J_EHT per carrier")
    p.add_argument("--calib-no-replace", action="store_true", help="use k·J_EHT also for the reference pairs")
    p.add_argument("--scale-h", type=float, default=None, help="manual hole scale factor k")
    p.add_argument("--scale-e", type=float, default=None, help="manual electron scale factor k")
    p.add_argument("--quiet", action="store_true")
    p.add_argument("--out", default="", help="prefix of the outputs (default film_couplings)")
    p.set_defaults(func=cmd_film_couplings)

    p = sub.add_parser("film-kmc", help="Mobility of a film from computed site energies (site-disorder) and "
                       "couplings (film-couplings): MLJ / Marcus / Miller–Abrahams rates, exact zero-field solution "
                       "of the periodic network, ablations (no energetic disorder, no spatial correlation), KMC with "
                       "field")
    p.add_argument("--sites", required=True, help="_sites.csv of site-disorder (cation and/or anion energies)")
    p.add_argument("--pairs", required=True, help="_pairs.csv of film-couplings (same film and --species)")
    p.add_argument("--lam", nargs="+", help="internal reorganization energy / eV: one value, or RES=value per "
                   "species (λ of a pair = mean of the two); overrides --lambda-json")
    p.add_argument("--lambda-json", default="", help="film-lambda JSON: λ_int split into quantum / classical parts "
                   "per species, λ_out, gas-phase IP / EA")
    p.add_argument("--outer-auto", action="store_true", help="Use equilibrium rigid QM sites to estimate outer lambda from contacts. Requires --lam")
    p.add_argument("--outer-temperature", type=float, default=300.0, help="Temperature of the equilibrium MD used by --outer-auto / K, independent of the transport temperature")
    p.add_argument("--lam-out", type=float, default=None, help="outer-sphere reorganization energy / eV "
                   "(default: from --lambda-json, else 0)")
    p.add_argument("--rate", choices=("mlj", "mlj2", "mlj0", "marcus", "miller"), default="mlj", help="hopping-rate model "
                   "(mlj0: the T = 0 Jortner form of the literature, violates detailed balance; for comparison only)")
    p.add_argument("--lam-split", nargs="*", default=[], help="with --rate mlj2: the two halves of the four-point "
                   "reorganization energy per species, RES=λ1,λ2 (eV; λ1 neutral, λ2 ion relaxation); species not "
                   "listed take the four-point λ1, λ2 of --lambda-json, else λ1 = λ2")
    p.add_argument("--hw", type=float, default=0.2, help="effective quantum mode of MLJ / eV")
    p.add_argument("--gas", nargs="*", help="gas-phase levels when hosts and guests are mixed, e.g. "
                   "HST:IP=6.1,EA=1.9 GST:IP=5.6,EA=2.6")
    p.add_argument("--carriers", nargs="+", choices=("hole", "electron"), default=["hole", "electron"],
                   help="carriers to compute")
    p.add_argument("--temperatures", nargs="*", type=float, default=[], help="μ(T): temperatures / K for the exact "
                   "zero-field mobility of the frozen film, fitted like experiments (GDM / correlated σ, Arrhenius E_a), "
                   "e.g. 200 225 250 275 300 325 350")
    p.add_argument("--nondispersive", action="store_true",
                   help="also extrapolate the mobility of the non-dispersive (large-system) limit: the frozen film is "
                   "solved at 300–1000 K, the lowest five temperatures with at least --nd-neff effectively occupied "
                   "sites are fitted with ln μ = a − (2σ/3kT)² and extrapolated to --temperature and --temperatures "
                   "(Lukyanov and Andrienko 2010; Mondal et al. 2021). For films in which few sites are effectively "
                   "occupied at room temperature")
    p.add_argument("--nd-neff", type=float, default=20.0,
                   help="--nondispersive: effective number of occupied sites from which a temperature counts as "
                   "non-dispersive")
    p.add_argument("--nd-temps", nargs="+", type=float, default=None,
                   help="--nondispersive: temperatures / K of the scan (default 300 350 … 1000)")
    p.add_argument("--frame-mode", choices=("average", "each"), default="average",
                   help="average: ⟨E⟩ per molecule and ⟨J²⟩ per pair over the frames; each: every frame separately")
    p.add_argument("--trim", type=float, default=0.0, help="drop molecules within this distance (Å) of the film surfaces")
    p.add_argument("--temperature", type=float, default=300.0, help="temperature / K")
    p.add_argument("--fields", nargs="*", type=float, default=[], help="fields (V/cm) for the exact stationary "
                   "mobility along x and y, e.g. 1e4 1e5 3e5")
    p.add_argument("--kmc", action="store_true", help="also run KMC (zero field and --fields) as a check")
    p.add_argument("--tof-thickness", nargs="*", type=float, default=[], help="TOF across the film: device "
                   "thicknesses / nm (needs a z-periodic network: --z-period in site-disorder and film-couplings)")
    p.add_argument("--tof-fields", nargs="*", type=float, default=[], help="TOF fields / V cm⁻¹ (default 1e5)")
    p.add_argument("--tof-depth", type=float, default=10.0, help="depth of the injection layer / Å")
    p.add_argument("--tof-no-transient", action="store_true", help="only the first-passage moments (fast; no I(t))")
    p.add_argument("--sclc-thickness", nargs="*", type=float, default=[], help="SCLC single-carrier devices: thicknesses "
                   "/ nm (μ(F, n) from the mean-field master equation, drift–diffusion J–V, Mott–Gurney / Murgatroyd "
                   "extraction; needs a z-periodic network)")
    p.add_argument("--sclc-voltages", nargs="*", type=float, default=[], help="voltages / V (default 0.1–20, 14 points)")
    p.add_argument("--sclc-fracs", nargs="*", type=float, default=[], help="occupation fractions n/N of the μ(F, n) "
                   "table (default 1e-6 1e-5 1e-4 1e-3 1e-2 5e-2); the table is also written to <out>_mu_n.csv")
    p.add_argument("--eps-r", type=float, default=3.0, help="relative permittivity of the film (assumed)")
    p.add_argument("--sclc-barrier", type=float, default=0.2, help="contact Fermi level below the centre of the DOS / eV")
    p.add_argument("--trap-fraction", type=float, default=0.0,
                   help="analysis: this fraction of the molecules becomes trap sites (impurities) at ⟨ε⟩ − "
                        "--trap-depth; the network is solved with them (needs ≥ 1 trap site)")
    p.add_argument("--trap-conc", type=float, default=0.0,
                   help="analysis: dilute extrinsic traps / cm⁻³ (e.g. 1e16) in equilibrium with the network: "
                        "trap-limited zero-field μ and the trap charge in the SCLC device (needs --site-json and a "
                        "z-periodic network)")
    p.add_argument("--trap-depth", type=float, default=None, help="trap depth below the centre of the DOS / eV")
    p.add_argument("--trap-width", type=float, default=0.0, help="Gaussian width of the trap levels / eV")
    p.add_argument("--trap-seed", type=int, default=1, help="random choice of the trap sites (--trap-fraction)")
    p.add_argument("--rc", type=float, default=0.0,
                   help="SCLC: series contact resistance / Ω cm²; J–V and the extraction also on V + J·R_c")
    p.add_argument("--site-json", default="", help="site-disorder JSON (cell size for the site density; default: next "
                   "to --sites)")
    p.add_argument("--verbose", action="store_true", help="print the progress of the μ(F, n) table")
    p.add_argument("--walkers", type=int, default=1000, help="KMC carriers")
    p.add_argument("--hops", type=int, default=5000, help="KMC hops per carrier")
    p.add_argument("--seed", type=int, default=1, help="random seed")
    from .cli_advanced import ERROR_RANGE_HELP
    p.add_argument("--no-error-range", action="store_true", help=ERROR_RANGE_HELP)
    p.add_argument("--no-auto-range", action="store_true",
                   help="do not run the non-dispersive extrapolation automatically when fewer than 20 sites are "
                   "effectively occupied (by default the result is then reported as a range, direct – extrapolated)")
    p.add_argument("--out", default="", help="prefix of the JSON (default film_kmc)")
    p.add_argument("--qc-out", default="", help="质控报告前缀（生成 .qc.json 和 .qc.html）")
    p.set_defaults(func=cmd_film_kmc)

    p = sub.add_parser("film-lambda", help="Reorganization energies for film-kmc: internal λ per species from the "
                       "batch folders (four-point with 08–11, else harmonic from 01 and 04 / 05), split into a quantum "
                       "mode and a classical part for MLJ, gas-phase IP / EA; outer λ from the fluctuation of the "
                       "energy gap of neighbouring molecules over MD frames")
    p.add_argument("--species", nargs="+", required=True, help="RESNAME=batch folder (as in film-sites)")
    p.add_argument("--sites", default="", help="site-disorder _sites.csv of equilibrium MD frames (for λ_out)")
    p.add_argument("--pairs", default="", help="film-couplings _pairs.csv of the same frames (for λ_out)")
    p.add_argument("--cutoff-cm", type=float, default=1000.0, help="modes above this frequency (cm⁻¹) form the "
                   "quantum mode of MLJ")
    p.add_argument("--min-frames", type=int, default=5, help="frames a pair must be present in for λ_out")
    p.add_argument("--temperature", type=float, default=300.0, help="temperature of the MD / K")
    p.add_argument("--charged-sites", default="", help="site-disorder _sites.csv of MD frames in which one molecule "
                   "carries the charge (same molecule numbering as --sites): two-ensemble λ_out and first-shell "
                   "distances, compared with linear response")
    p.add_argument("--charged-mol", type=int, default=None, help="number of the charged molecule (column mol)")
    p.add_argument("--charged-carrier", choices=["hole", "electron"], default="hole",
                   help="charge of the charged MD (hole: cation, electron: anion)")
    p.add_argument("--shell", type=float, default=8.0, help="neighbours of the charged molecule: centroid distance / Å")
    p.add_argument("--out", default="", help="prefix of the JSON (default film_lambda)")
    p.set_defaults(func=cmd_film_lambda)

    p = sub.add_parser("film-workflow", help="Write run_film.bat (Windows, GBK): site-disorder → film-couplings → "
                       "film-lambda → film-kmc for one film; finished steps are skipped")
    p.add_argument("--gro", nargs="+", required=True, help="film structure(s) (equilibrium MD frames)")
    p.add_argument("--species", nargs="+", required=True, help="RESNAME=batch folder, as in film-sites")
    p.add_argument("--lambda-species", nargs="*", help="batch folders for film-lambda if different from --species")
    p.add_argument("--outdir", default=".", help="folder for run_film.bat")
    p.add_argument("--prefix", default="film", help="prefix of all result files")
    p.add_argument("--frames", type=int, default=0, help="last N frames of each .gro (0 = all)")
    p.add_argument("--z-period", default="none", help="none, box, auto or a period in Å (needed for TOF / SCLC)")
    p.add_argument("--trim-z", type=float, default=0.0, help="drop molecules within this distance (Å) of the surfaces")
    p.add_argument("--radius", type=float, default=20.0, help="cluster radius of the site energies / Å")
    p.add_argument("--r-dd", type=float, default=10.0, help="dipole–dipole cutoff of the sparse solver / Å")
    p.add_argument("--jobs", type=int, default=1, help="worker processes of site-disorder (about the number of "
                   "physical cores of the machine that runs the batch file)")
    p.add_argument("--gas", nargs="*", help="gas-phase levels (default: from film-lambda), e.g. HST:IP=6.1,EA=1.8")
    p.add_argument("--rate", choices=("mlj", "mlj2", "marcus", "miller"), default="mlj", help="hopping-rate model "
                   "(mlj2: neutral and ion frequencies per species from the λ1, λ2 of film-lambda)")
    p.add_argument("--lam-split", nargs="*", default=[], help="with --rate mlj2: RES=λ1,λ2 per species instead of the "
                   "values of film-lambda")
    p.add_argument("--fields", nargs="*", type=float, default=[1e5], help="fields of the exact in-plane mobility / V cm⁻¹")
    p.add_argument("--tof-thickness", nargs="*", type=float, default=[], help="TOF device thicknesses / nm")
    p.add_argument("--tof-fields", nargs="*", type=float, default=[], help="TOF fields / V cm⁻¹")
    p.add_argument("--sclc-thickness", nargs="*", type=float, default=[], help="SCLC device thicknesses / nm")
    p.add_argument("--eps-r", type=float, default=None, help="relative permittivity for SCLC (assumed; default 3.0)")
    p.add_argument("--sclc-barrier", type=float, default=None, help="contact barrier for SCLC / eV (assumed; default 0.2)")
    p.add_argument("--preset", nargs="*", choices=sorted(FILM_PRESETS), default=[],
                   help="experimental conditions: tof-typical (TOF 1 and 3 μm, 1e5–1e6 V/cm), sclc-oled (SCLC 100 and "
                        "200 nm, ε_r 3.0, barrier 0.2 eV); options given explicitly take precedence")
    p.add_argument("--temperature", type=float, default=300.0, help="temperature / K")
    p.add_argument("--python", default="python", help="Python command on the Windows machine")
    p.add_argument("--mobilis-dir", default="", help="folder of Mobilis if it is not installed (sets PYTHONPATH)")
    p.add_argument("--orbitals", type=int, default=1, help="frontier orbitals per molecule of film-couplings "
                   "(2 for two-chromophore molecules such as TAPC)")
    p.add_argument("--calib-dir", default="", help="finished dimer jobs of film-couplings --export-dimers: calibrate "
                   "the couplings in step 2")
    p.add_argument("--conf-dir", default="", help="finished single points of site-conf --export: add the "
                   "conformational site-energy disorder (extra step; film-kmc uses <prefix>_conf_sites.csv)")
    p.add_argument("--conf-model", choices=["auto", "map", "gauss", "combined"], default="auto",
                   help="with --conf-dir: model of the conformational term, see site-conf")
    p.add_argument("--experiment", choices=("", "tof", "sclc"), default="",
                   help="extra step film-network: mobility of large networks at the field and carrier density of a "
                   "time-of-flight (tof) or space-charge-limited current (sclc) measurement")
    p.add_argument("--thickness", type=float, default=None, help="film thickness of the measurement / nm, e.g. 1200")
    p.add_argument("--voltages", type=float, nargs="*", default=[],
                   help="applied voltages / V (minus the built-in voltage) of --experiment; else --fields is used")
    p.add_argument("--nopause", action="store_true", help="no pause at the end (for queues)")
    p.set_defaults(func=cmd_film_workflow)

    p = sub.add_parser("film-exciton", help="Exciton hopping between the emitters of a doped film: Förster (S1) and "
                       "Dexter (T1, superexchange of EHT couplings) rates, KMC diffusion, diffusion lengths and the "
                       "diffusion-limited annihilation constants for rolloff")
    p.add_argument("--gro", nargs="+", required=True, help="film structure(s)")
    p.add_argument("--species", nargs="+", required=True, help="as in film-sites")
    p.add_argument("--guest", required=True, help="residue name of the emitter")
    p.add_argument("--sites", default="", help="film-sites JSON (site energies of the emitters)")
    p.add_argument("--mu-s1", default="", help="S1 transition dipole: Gaussian TD output of the emitter (same atom "
                   "order) or 'x,y,z' in a.u. of the reference frame")
    p.add_argument("--frames", type=int, default=0, help="last N frames of each .gro (0 = all)")
    p.add_argument("--r-forster", type=float, default=40.0, help="cutoff of the dipole couplings / Å")
    p.add_argument("--r-dexter", type=float, default=7.0, help="shortest heavy-atom distance for Dexter pairs / Å")
    p.add_argument("--n-refr", type=float, default=1.7, help="refractive index (screening 1/n²)")
    p.add_argument("--de-ct", type=float, default=1.0, help="charge-transfer state above T1 for the superexchange / eV")
    p.add_argument("--lam-s", type=float, default=0.10, help="reorganization energy of S1 transfer / eV")
    p.add_argument("--lam-t", type=float, default=0.15, help="reorganization energy of T1 transfer / eV")
    p.add_argument("--tau-s", type=float, default=5.0, help="S1 lifetime / ns")
    p.add_argument("--tau-t", type=float, default=30.0, help="T1 (delayed) lifetime / μs")
    p.add_argument("--capture", type=float, default=1.0, help="capture radius of the annihilation / nm")
    p.add_argument("--temp", type=float, default=300.0)
    p.add_argument("--walkers", type=int, default=2000)
    p.add_argument("--out", default="", help="prefix of the JSON (default film_exciton)")
    p.set_defaults(func=cmd_film_exciton)

    p = sub.add_parser("omega-gen", help="Optimal tuning of the range separation ω (IP tuning): Gaussian single "
                       "points of the neutral molecule, cation and anion over a grid of ω (IOp 3/107, 3/108)")
    p.add_argument("geom", help="structure (usually the S0 minimum): fchk, log, xyz, gjf, pdb, CIF")
    p.add_argument("--name", required=True, help="molecule name (folder and file prefix)")
    p.add_argument("--outdir", default="omega_tuning", help="folder of the job set")
    p.add_argument("--omegas", default="0.08:0.30:0.02", help="ω grid / bohr⁻¹: start:stop:step or a list")
    p.add_argument("--functional", default="wb97xd", help="range-separated functional (wb97xd, lc-wpbe, cam-b3lyp ...)")
    p.add_argument("--basis", default="6-31g(d)")
    p.add_argument("--solvent", default="", help="PCM solvent (normally tuning is done in the gas phase)")
    p.add_argument("--eps", type=float, default=None, help="PCM with a generic dielectric constant instead of a named "
                   "solvent, e.g. 3 for an organic film (screened tuning)")
    p.add_argument("--eps-inf", type=float, default=None, help="optical dielectric constant of the generic PCM "
                   "(default: equal to --eps)")
    p.add_argument("--charge", type=int, default=0)
    p.add_argument("--mult", type=int, default=1)
    p.add_argument("--nproc", type=int, default=32, help="%%nprocshared")
    p.add_argument("--mem", default="40GB", help="%%mem")
    p.set_defaults(func=cmd_omega_gen)

    p = sub.add_parser("omega-read", help="Read the ω-tuning outputs: J(ω) = sqrt[(ε_HOMO(N) + IP)² + (ε_HOMO(N+1) + "
                       "EA)²], optimal ω, figure and the IOp for the following jobs")
    p.add_argument("folder", help="folder with the *_wNNNN.out files")
    p.add_argument("--functional", default="wb97xd", help="as in omega-gen (only for the printed --method string)")
    p.add_argument("--basis", default="6-31g(d)", help="as in omega-gen")
    p.add_argument("--charge", type=int, default=0, help="charge of the neutral species")
    p.add_argument("--j-form", choices=("l2", "l1"), default="l2", help="J = sqrt(J_IP² + J_EA²) (l2) or "
                   "|J_IP| + |J_EA| (l1, as in Lin 2021)")
    p.add_argument("--out", default="", help="prefix of the figure and JSON (default: <folder>/omega_tuning)")
    p.set_defaults(func=cmd_omega_read)

    p = sub.add_parser("reopt-gen", help="Re-optimization input for a Gaussian opt+freq output with imaginary "
                       "frequencies: start displaced along the imaginary mode(s), opt=(readfc,tight); nosymm when the "
                       "optimization kept a symmetry that the imaginary mode breaks (symmetric saddle)")
    p.add_argument("outputs", nargs="+", help="Gaussian opt+freq outputs (.log / .out)")
    p.add_argument("--amp", type=float, default=0.10, help="largest atomic displacement / Å")
    p.add_argument("--reverse", action="store_true", help="displace in the opposite direction")
    p.add_argument("--calcfc", action="store_true", help="compute the force constants (the old chk is not available)")
    p.add_argument("--nproc", type=int, default=None, help="%%nprocshared (default: as in the output)")
    p.add_argument("--mem", default=None, help="%%mem (default: as in the output)")
    p.add_argument("--outdir", default="", help="folder of the new inputs (default: next to each output)")
    p.set_defaults(func=cmd_reopt_gen)

    p = sub.add_parser("inline-geom", help="Rewrite Gaussian inputs that read a checkpoint (%%oldchk + geom=check, "
                       "guess=read, opt=readfc) with the geometry written out, taken from the output (.log / .out) or "
                       ".fchk of the job %%oldchk points to: the job no longer needs the chk and can run on any machine")
    p.add_argument("inputs", nargs="+", help="Gaussian inputs (.gjf / .com)")
    p.add_argument("--source", default="", help="output or fchk to take the geometry from (default: the file named "
                                                "like the %%oldchk next to the input)")
    p.add_argument("--calcfc", action="store_true", help="opt=readfc → calcfc (default: readfc is dropped)")
    p.add_argument("--outdir", default="", help="folder of the new inputs (same file names)")
    p.add_argument("--in-place", action="store_true", help="overwrite the inputs (default: <name>_nochk.gjf)")
    p.set_defaults(func=cmd_inline_geom)

    p = sub.add_parser("batch1-gen", help="First batch of Gaussian jobs for one molecule (S0, S1, T1, cation, anion "
                                          "opt+freq) from a CIF (first host molecule), xyz, gjf or output; GBK "
                                          "Windows scripts")
    p.add_argument("geom", help="structure: CIF, xyz, gjf, pdb, Gaussian log / fchk, ORCA hess")
    p.add_argument("--name", required=True, help="molecule name (folder and file prefix)")
    p.add_argument("--outdir", default="gaussian_jobs", help="folder of the job set")
    p.add_argument("--states", default="S0,S1,T1,cation,anion", help="states to optimize")
    p.add_argument("--nproc", type=int, default=32, help="%%nprocshared")
    p.add_argument("--mem", default="40GB", help="%%mem")
    p.add_argument("--method", default="b3lyp", help="b3lyp (B3LYP-D3BJ), pbe0, wb97xd, cam-b3lyp, m062x (all "
                   "6-31G(d)) or a Gaussian method such as 'wb97xd/def2svp'")
    p.add_argument("--solvent", default="", help="implicit solvent (Gaussian PCM), e.g. toluene; carried into batch2-gen "
                   "and the ORCA inputs (CPCM)")
    p.add_argument("--keep-symmetry", action="store_true", help="do not add nosymm when the start structure is "
                   "symmetric (inversion, C2 or mirror through the centre of mass)")
    p.add_argument("--transport", action="store_true", help="write the charge-transport set instead: S0 and ion "
                   "optimizations, four-point single points, polarizability and CHELPG charges (01, 04, 05, 08–12, 17, "
                   "20, 21; later jobs read the structure from the previous chk)")
    p.add_argument("--newline", choices=("crlf", "lf"), default="crlf", help="line endings of the transport inputs "
                   "(lf for Linux clusters)")
    p.add_argument("--xqc", action="store_true", help="--transport: scf=xqc in the ion jobs (04, 05, 08, 09, 20, 21), "
                   "for molecules with near-degenerate frontier orbitals whose ion SCF oscillates (two or three "
                   "weakly coupled units, e.g. mCP, MTDATA)")
    p.set_defaults(func=cmd_batch1_gen)

    p = sub.add_parser("bench-gen", help="Benchmark set of the rates (anthracene k_r/k_ISC, azulene k_IC, benzophenone "
                                         "k_ISC, 4CzIPN and DABNA-type TADF): job folders, reference values with "
                                         "sources, scripts")
    p.add_argument("--outdir", default="bench", help="benchmark folder")
    p.add_argument("--add", nargs="+", default=[], help="more molecules NAME=structure (CIF / xyz), e.g. "
                                                        "4CzIPN=4CzIPN.cif")
    p.add_argument("--nproc", type=int, default=32, help="%%nprocshared")
    p.add_argument("--mem", default="40GB", help="%%mem")
    p.set_defaults(func=cmd_bench_gen)

    p = sub.add_parser("bench-run", help="Evaluate the benchmark: tadf for every finished molecule, table of "
                                         "calculated vs measured rates (log10 ratio) and published TVCF values")
    p.add_argument("root", help="benchmark folder (bench-gen)")
    p.add_argument("--T", type=float, default=300.0, help="temperature / K")
    p.add_argument("--out", default="", help="JSON / markdown prefix")
    p.set_defaults(func=cmd_bench_run)

    p = sub.add_parser("series", help="Multi-crystal summary from optoel JSON files: table (csv, markdown), "
                                      "four-panel figure, Spearman correlation with measured values")
    p.add_argument("json", nargs="+", help="optoel --out JSON files (one per crystal)")
    p.add_argument("--exp", default="", help="measured values: csv with name, PLQY_exp, kRISC_exp, peak_exp_nm, "
                                             "fwhm_exp_nm, mu_h_exp, mu_e_exp")
    p.add_argument("--out", default="series", help="prefix of the output files (.csv, .md, .png)")
    p.set_defaults(func=cmd_series)

    p = sub.add_parser("outcouple", help="OLED outcoupling and EQE: dipole emission in the device stack (plane-wave "
                                         "expansion), air / substrate / waveguide / SPP channels, Purcell factor, "
                                         "η_out(Θ), EQE = γ η_exc η_out with the TADF kinetics or the PLQY")
    p.add_argument("--stack", required=True,
                   help="device stack from the substrate: 'glass / ITO 100 / HATCN 5 / NPB 30 / EML 20 / … / LiF 0.5 / "
                        "Al' (nm; one layer named EML) or a text file with it")
    p.add_argument("--theta", type=float, default=None, help="horizontal dipole ratio Θ (default 2/3, isotropic)")
    p.add_argument("--theta-json", default="", help="Θ from theta --out")
    p.add_argument("--lam", type=float, default=None, help="emission wavelength / nm (instead of --spectrum)")
    p.add_argument("--spectrum", default="", help="PL / EL spectrum (two columns, nm or eV) for spectral averaging")
    p.add_argument("--z", default="0.2,0.5,0.8", help="emitter positions in the EML (fractions from the substrate "
                                                       "side), averaged")
    p.add_argument("--nk", nargs="+", default=[], help="measured optical constants: NAME=file (λ nm, n, k)")
    p.add_argument("--plqy", type=float, default=None, help="PLQY of the film (without --tadf)")
    p.add_argument("--tadf", default="", help="tadf --out JSON: k_r, k_IC, k_ISC, k_RISC, k_nr(T1) → η_exc with "
                                              "the Purcell effect")
    p.add_argument("--gamma", type=float, default=1.0, help="charge balance factor γ")
    p.add_argument("--singlet-fraction", default="", help="fraction of the excitons formed as singlets (spin "
                   "statistics 0.25); several values separated by commas give a scan. With --tadf it enters the "
                   "kinetics; without --tadf the emitter is treated as fluorescent (χ = singlet fraction)")
    p.add_argument("--exp-eqe", type=float, default=None, help="measured EQE_max / %% (for comparison)")
    p.add_argument("--name", default="", help="emitter / device name (for eqe-series)")
    p.add_argument("--scan-theta", action="store_true", help="η_out and EQE for Θ = 0.6 … 1.0")
    p.add_argument("--out", default="", help="JSON with all results")
    p.add_argument("--plot", default="", help="PNG: power spectrum K(u) and the channels")
    p.set_defaults(func=cmd_outcouple)

    p = sub.add_parser("theta", help="Horizontal dipole ratio Θ of the S1→S0 transition dipole: in a film (MD "
                                     "structure / frames, e.g. film-run), on a crystal facet (hkl) or from an order "
                                     "parameter")
    p.add_argument("--log", default="", help="Gaussian TD log (S1 optimization): transition dipole and geometry")
    p.add_argument("--state", type=int, default=1, help="excited state of the transition dipole")
    p.add_argument("--film", default="", help="film structure / frames (.gro / .pdb), normal = z")
    p.add_argument("--resname", default="", help="residue name of the emitter in --film")
    p.add_argument("--fit-atoms", default="", help="atom numbers (1-based, e.g. 1-24) of the rigid core used to orient flexible molecules (default: heavy atoms)")
    p.add_argument("--max-rmsd", type=float, default=1.5, help="largest fit RMSD / Å accepted for --film (default 1.5)")
    p.add_argument("--zmin", type=float, default=None, help="only molecules with centroid z ≥ zmin / Å")
    p.add_argument("--zmax", type=float, default=None, help="only molecules with centroid z ≤ zmax / Å")
    p.add_argument("--cif", default="", help="crystal (CIF) for facet orientations")
    p.add_argument("--hkl", default="", help="contact plane, e.g. 001 or 1,0,-1 (default: scan of low-index facets)")
    p.add_argument("--S", type=float, default=None, help="order parameter S → Θ = (2 − 2S)/3")
    p.add_argument("--out", default="", help="JSON (for outcouple --theta-json)")
    p.set_defaults(func=cmd_theta)

    p = sub.add_parser("film-setup", help="Vapour-deposition MD of a doped film (GROMACS): host(s) and emitter in "
                                          "the doping ratio deposited batch by batch on a frozen substrate; writes "
                                          "the force field, mdp, recipe and run_film.bat")
    p.add_argument("--guest-itp", required=True, help="GROMACS itp of the emitter")
    p.add_argument("--guest-geom", required=True, help="geometry of the emitter in the itp atom order (fchk / xyz / "
                                                       "log / gro)")
    p.add_argument("--host-itp", nargs="*", default=[], help="GROMACS itp of the host(s); leave out for a neat film of "
                                                              "the --guest molecule (e.g. a transport material)")
    p.add_argument("--host-geom", nargs="*", default=[], help="geometries of the host(s), same order")
    p.add_argument("--host-ratio", default="", help="molar ratio of co-hosts, e.g. 1,1")
    p.add_argument("--wt", type=float, default=3.0, help="emitter concentration / wt%%")
    p.add_argument("--n", type=int, default=400, help="number of deposited molecules")
    p.add_argument("--box", default="8,8", help="lateral box / nm: x,y or one value for a square box")
    p.add_argument("--per-cycle", type=int, default=4, help="molecules per deposition cycle")
    p.add_argument("--cycle-ps", type=float, default=100.0, help="MD time per cycle / ps")
    p.add_argument("--T-sub", type=float, default=300.0, help="substrate (film) temperature / K")
    p.add_argument("--T-final", type=float, default=None, help="cool to this temperature after the deposition / K "
                                                                "(e.g. deposit at 0.85 Tg of the force field from "
                                                                "bulk-run, then 300)")
    p.add_argument("--cool-ps", type=float, default=1000.0, help="linear cooling T-sub → T-final / ps")
    p.add_argument("--T-mol", type=float, default=500.0, help="thermal velocities of the arriving molecules / K")
    p.add_argument("--v-dep", type=float, default=0.1, help="approach velocity towards the film / nm ps⁻¹")
    p.add_argument("--final-ps", type=float, default=1000.0, help="relaxation of the finished film / ps (frames for Θ)")
    p.add_argument("--outdir", default="film", help="output directory")
    p.add_argument("--seed", type=int, default=1, help="random seed")
    p.add_argument("--cg", action="store_true", help="coarse-grained film: --guest-itp / --host-itp are CG itps "
                                                     "(cg-bonded), --guest-geom / --host-geom the _mapping.json of "
                                                     "cg-map")
    p.add_argument("--nonbond", default="", help="[ nonbond_params ] of cg-ibi (nonbond_params.itp), with --cg")
    p.add_argument("--dt", type=float, default=None, help="time step / ps (default 0.002, with --cg 0.01)")
    p.add_argument("--speedup", type=float, default=None, help="CG time-scale factor from cg-speedup (reports the "
                                                                "effective all-atom time)")
    p.add_argument("--tg-exp", type=float, default=None, help="measured Tg / K: with --tg-model, T-sub and T-final "
                                                               "are scaled to the same T/Tg in the model")
    p.add_argument("--tg-model", type=float, default=None, help="Tg of the force field or CG model / K (bulk-run, "
                                                                 "tg-fit)")
    p.add_argument("--insert", choices=["random", "grid"], default="random",
                   help="where new molecules are dropped: random x, y, or grid (above the least filled columns of the "
                        "box, the film grows evenly)")
    p.add_argument("--grid", type=int, default=4, help="columns per side for --insert grid (4: 4 × 4)")
    p.add_argument("--thermostats", type=int, choices=[1, 2], default=1,
                   help="1: whole film at T-sub; 2: film at T-sub and each new batch cooled from T-mol to T-sub")
    p.add_argument("--new-cool-ps", type=float, default=None,
                   help="cooling time of a new batch with --thermostats 2 / ps (default: --cycle-ps)")
    p.add_argument("--seeds", type=int, default=1, help="number of independent films (seeds) with the same recipe, "
                                                         "in seed_01 … under --outdir")
    p.set_defaults(func=cmd_film_setup)

    p = sub.add_parser("film-run", help="Run (or continue) the deposition prepared by film-setup with GROMACS")
    p.add_argument("dir", help="film-setup directory")
    p.add_argument("--gmx", default="gmx", help="GROMACS executable")
    _md_options(p)
    p.add_argument("--cycles", type=int, default=None, help="stop after this many cycles (continue later)")
    p.add_argument("--mdrun-args", default="", help="extra mdrun options, in quotes, e.g. \"-pin on -pinoffset 0\" "
                                                       "(several runs on one machine: a different -pinoffset each)")
    p.set_defaults(func=cmd_film_run)

    p = sub.add_parser("bulk-setup", help="Amorphous bulk reference of a force field (GROMACS): n molecules packed "
                                          "loosely, melted, compressed, cooled; the glass density to compare films "
                                          "with (film-density --bulk)")
    p.add_argument("--itp", nargs="+", required=True, help="Sobtop itp file(s)")
    p.add_argument("--geom", nargs="+", required=True, help="geometries in the itp atom order (fchk / xyz / log / "
                                                            "gro), same order as --itp")
    p.add_argument("--n", default="100", help="number of molecules, one per itp (e.g. 90,10)")
    p.add_argument("--T", type=float, default=300.0, help="temperature of the glass / K")
    p.add_argument("--T-melt", type=float, default=600.0, help="melt temperature / K")
    p.add_argument("--rho0", type=float, default=0.3, help="density of the initial loose packing / g cm⁻³")
    p.add_argument("--melt-ps", type=float, default=1000.0, help="compression and melt runs, each / ps")
    p.add_argument("--cool-ps", type=float, default=3000.0, help="linear cooling T-melt → T / ps")
    p.add_argument("--prod-ps", type=float, default=2000.0, help="NPT run at T / ps (density: second half)")
    p.add_argument("--outdir", default="bulk", help="output directory")
    p.add_argument("--seed", type=int, default=1, help="random seed")
    p.set_defaults(func=cmd_bulk_setup)

    p = sub.add_parser("bulk-run", help="Run (or continue) the bulk reference prepared by bulk-setup with GROMACS")
    p.add_argument("dir", help="bulk-setup directory")
    p.add_argument("--gmx", default="gmx", help="GROMACS executable")
    _md_options(p)
    p.add_argument("--mdrun-args", default="", help="extra mdrun options, in quotes")
    p.set_defaults(func=cmd_bulk_run)

    p = sub.add_parser("job-pack", help="Pack calculations that run for hours on another computer into one folder: MD "
                                        "(bulk-setup / film-setup folders), Gaussian inputs or any Mobilis command, with "
                                        "checks, speed test and continuation")
    p.add_argument("--md", nargs="+", metavar="DIR", help="folders of bulk-setup or film-setup, run one after "
                                                          "another").gui_kind = "dir"
    p.add_argument("--gaussian", nargs="+", metavar="DIR", help="folders with Gaussian inputs (.gjf / .com)").gui_kind = "dir"
    p.add_argument("--command", action="append", metavar="TEXT", help="a Mobilis command in quotes with --out, e.g. "
                                                                    "\"site-disorder --gro film.gro --species NPB=NPB --out npb\"; "
                                                                    "may be given several times").gui_kind = "text"
    p.add_argument("--out", default="jobs", help="output folder of the package").gui_kind = "dir"
    p.add_argument("--name", default=None, help="name of the package (default: the folder name)")
    p.add_argument("--frames", type=int, default=20, help="frames taken from the end of the production run of every "
                                                          "bulk-setup folder (0: none)")
    p.add_argument("--frame-ps", type=float, default=100.0, help="distance of these frames / ps")
    p.add_argument("--nt", type=_nt_arg, default="auto", help="threads for mdrun; auto: chosen by the speed test")
    p.add_argument("--max-hours", type=float, default=168.0, help="stop when one step would take longer than this many "
                                                                  "hours (0: no limit)")
    p.add_argument("--zip", action="store_true", help="also write the package as a zip file")
    p.set_defaults(func=cmd_job_pack)

    p = sub.add_parser("job-run", help="Check, speed-test and run a job package; finished steps are skipped, the result "
                                       "package is written only when every step passed its check")
    p.add_argument("folder", help="folder written by job-pack")
    p.add_argument("--check", action="store_true", help="only check the inputs and programs and test the MD speed")
    p.add_argument("--nt", type=_nt_arg, default=None, help="threads for mdrun or auto (default: as packed)")
    p.add_argument("--max-hours", type=float, default=None, help="limit for one step / hours, 0: none (default: as packed)")
    p.add_argument("--gmx", default="", help="GROMACS executable (default: the variable GMX, then gmx)")
    p.add_argument("--gaussian-dir", default="", help="folder of g16 (default: the variable G16DIR, then the usual places)")
    p.add_argument("--only", default="", help="only these steps (numbers such as 01 or names, comma-separated)")
    p.add_argument("--no-speed-test", action="store_true", help="start MD without the speed test")
    p.set_defaults(func=cmd_job_run)

    p = sub.add_parser("film-density", help="Density profile, interior density and voids of a deposited film (.gro); "
                                            "with --bulk the ratio to the bulk reference")
    p.add_argument("gro", help="film .gro (film_deposited.gro, final.gro or final_frames.gro)")
    p.add_argument("--bulk", default="", help="bulk.json of bulk-run (reference density)")
    p.add_argument("--frame", type=int, default=-1, help="frame of a trajectory .gro (default: last)")
    p.add_argument("--dz", type=float, default=0.5, help="slab thickness of the profile / nm")
    p.add_argument("--margin", type=float, default=1.5, help="interior: this far from the substrate and the top / nm")
    p.add_argument("--sub", default="SUB", help="residue name of the substrate")
    p.add_argument("--out", default="", help="JSON")
    p.set_defaults(func=cmd_film_density)

    p = sub.add_parser("rolloff", help="Efficiency roll-off of a TADF OLED: steady-state singlet / triplet densities "
                                       "with TTA and STA, EQE(J)/EQE(0), J90 and J50; fit of k_TT to measured points")
    p.add_argument("--tadf", default="", help="tadf --out JSON (k_r, k_IC, k_ISC, k_RISC, k_nr(T1))")
    p.add_argument("--rates", default="", help="or: k_r=1.5e8,k_nrS=1e6,k_isc=3e7,k_risc=1e5,k_nrT=1e3 (s⁻¹)")
    p.add_argument("--d", type=float, default=20.0, help="width of the recombination zone / nm (EML thickness)")
    p.add_argument("--F", type=float, default=1.0, help="Purcell factor (from outcouple)")
    p.add_argument("--ktt", type=float, default=1e-12, help="triplet–triplet annihilation / cm³ s⁻¹")
    p.add_argument("--kst", type=float, default=1e-11, help="singlet–triplet annihilation / cm³ s⁻¹")
    p.add_argument("--eqe0", type=float, default=None, help="EQE at low current / %% (scales the curve)")
    p.add_argument("--exp", default="", help="measured points J:EQE (mA cm⁻² : %%), e.g. 0.01:30.4,10:24.5 → "
                                             "fit of k_TT (k_ST = 10 k_TT)")
    p.add_argument("--out", default="", help="csv of the curve")
    p.add_argument("--plot", default="", help="PNG of EQE(J)")
    p.set_defaults(func=cmd_rolloff)

    p = sub.add_parser("eqe-series", help="EQE decomposition across emitters from outcouple JSON files: Θ, η_out, "
                                          "η_exc, calculated and measured EQE, implied γ·χ; table and figure")
    p.add_argument("json", nargs="+", help="outcouple --out JSON files (with --name and --exp-eqe)")
    p.add_argument("--out", default="eqe_series", help="prefix of the output files (.csv, .md, .png)")
    p.add_argument("--singlet-fraction", default="", help="recompute η_exc with this singlet fraction (JSON files "
                   "with TADF rates or of fluorescent emitters, written by outcouple 1.70 or later)")
    p.add_argument("--waterfall", action="store_true", help="loss waterfall of every emitter: 100%% × γ × χ × Φ_PL × η_out")
    p.set_defaults(func=cmd_eqe_series)

    p = sub.add_parser("shape", help="Molecular shape descriptors for orientation and linewidth: extents, aspect "
                                     "ratio, planarity; with a TD log the direction of the transition dipole and "
                                     "the Θ of a flat-lying molecule")
    p.add_argument("files", nargs="+", help="geometries (fchk / xyz / log / gro / pdb); a Gaussian TD log also gives the "
                                            "transition dipole")
    p.add_argument("--state", type=int, default=1, help="excited state of the transition dipole")
    p.add_argument("--out", default="", help="csv")
    p.set_defaults(func=cmd_shape)

    p = sub.add_parser("dp-gen", help="Strained cells for deformation-potential theory (periodic DFT inputs) and the "
                       "strain table to fill in")
    p.add_argument("cif")
    p.add_argument("--strains", default="-1,-0.5,0,0.5,1", help="strains / %%, written as --strains=-1,-0.5,0,0.5,1")
    p.add_argument("--axes", default="a,b,c", help="lattice vectors to strain, e.g. a,b")
    p.add_argument("--format", choices=["cif", "poscar"], default="cif", help="file format of the strained cells")
    p.add_argument("--out", default="", help="prefix of the written files")
    p.set_defaults(func=cmd_dp_gen)

    p = sub.add_parser("dp", help="Band mobility limited by acoustic phonons (deformation-potential theory): C and "
                       "E1 from the strain table, Bardeen–Shockley, and Boltzmann transport on the tight-binding band "
                       "of the crystal")
    p.add_argument("table", help="strain table: axis, strain, energy_eV, vbm_eV, cbm_eV, volume_A3 (2D: area_A2)")
    p.add_argument("--dim", type=int, choices=[2, 3], default=3, help="3: bulk crystal (C in GPa); 2: monolayer "
                   "(C in N/m)")
    p.add_argument("--size", type=float, help="volume / Å³ (2D: area / Å²) of the unstrained cell, if not in the table")
    p.add_argument("--mass", default="", help="effective mass(es) / m_e for Bardeen–Shockley, one value or one per "
                   "axis of the table")
    p.add_argument("--cif", default="", help="crystal: tight-binding band from EHT couplings → effective masses and "
                   "Boltzmann transport")
    p.add_argument("--cutoff", type=float, default=4.0)
    p.add_argument("--pi", action="store_true", help="use the highest occupied / lowest unoccupied π orbitals")
    p.add_argument("--kgrid", type=int, default=48, help="k points per periodic direction for Boltzmann transport")
    p.add_argument("--temp", type=float, default=300.0)
    p.add_argument("--density", type=float, default=1e18, help="carrier density for the Seebeck coefficient / cm⁻³ "
                   "(2D: cm⁻²)")
    p.add_argument("--out", default="", help="write the results to this csv file")
    p.set_defaults(func=cmd_dp)

    p = sub.add_parser("project", help="Project files (*.mobilis.json) that keep all settings of a study and run it "
                       "again: new (from a template), show, check (arguments of every step, nothing is run), run")
    p.add_argument("action", choices=["new","show","check","run","workspace","inspect","resume","fresh","history","enqueue","worker","queue","release"])
    p.add_argument("file", help="project file, e.g. pentacene.mobilis.json")
    p.add_argument("--template", choices=["crystal", "emitter", "optoelectronic", "deformation"], default="crystal",
                   help="new: crystal (transport with EHT couplings), emitter (TVCF S1/T1 kinetics) or deformation "
                   "(deformation-potential band mobility)")
    p.add_argument("--set", action="append", default=[], metavar="NAME=VALUE",
                   help="new / run: set a variable of the project, e.g. --set cif=pentacene.cif")
    p.add_argument("--only", default="", help="run: only these steps (comma-separated names)")
    p.add_argument("--start", default="", help="run: start from this step")
    p.add_argument("--keep-going", action="store_true", help="run: continue after a failed step")
    p.add_argument("--goal",choices=["crystal","film","orbital"],default="crystal",help="workspace goal")
    p.add_argument("--nodes",default="",help="ordered stage IDs separated by commas")
    p.add_argument("--queue",default="",help="trusted shared directory for enqueue")
    p.add_argument("--capacity",type=int,default=1,help="worker process limit or minimum cores to enqueue")
    p.add_argument("--ram",type=int,default=0,help="minimum free memory in GiB for enqueue")
    p.add_argument("--once",action="store_true",help="worker: claim at most one job")
    p.set_defaults(func=cmd_project)

    p = sub.add_parser("strain-scan", help="晶胞缩放 (应变) 扫描: EHT 转移积分 → 迁移率")
    p.add_argument("cif")
    p.add_argument("--axis", choices=["a", "b", "c", "all"], default="c")
    p.add_argument("--range", default="-3:3:1")
    p.add_argument("--lam-e", type=float, default=0.2)
    p.add_argument("--lam-h", type=float, default=0.2)
    p.add_argument("--temp", type=float, default=300)
    p.add_argument("--cutoff", type=float, default=4.0)
    p.set_defaults(func=cmd_strain)

    p = sub.add_parser("db", help="Coupling-surface database: store the DFT dimers and transport results of a crystal "
                                  "(add), list the records (list), merge all dimers into one table (export)")
    p.add_argument("action", choices=["add", "list", "export"])
    p.add_argument("db", help="Database folder")
    p.add_argument("key", nargs="?", help="add: record name of the crystal, e.g. rubrene_605654")
    p.add_argument("--project", help="add: scan project of the crystal (folder with project.json)")
    p.add_argument("--cif", help="add: crystal structure (cell and space group are stored; the file is copied)")
    p.add_argument("--no-cif", action="store_true", help="add: do not copy the CIF (structures that may not be redistributed)")
    p.add_argument("--ccdc", default="", help="add: CCDC / COD deposition number")
    p.add_argument("--al", help="add: name of the active-learning task (ceds al --name)")
    p.add_argument("--lambda", dest="reorg", help="add: reorganization-energy result (<name>_lambda.json)")
    p.add_argument("--md-csv", help="add: result csv of ceds md (pair statistics, mobility against temperature)")
    p.add_argument("--validation", help="add: result csv of ceds validate (surfaces against direct snapshots)")
    p.add_argument("--note", default="", help="add: free text stored in the record")
    p.add_argument("--overwrite", action="store_true", help="add: replace an existing record of the same name")
    p.add_argument("--out", help="export: output csv (default <db>/all_dimers.csv)")
    p.set_defaults(func=cmd_db)

    p = sub.add_parser("photocond", help="Photoconductivity under illumination: exciton generation, Onsager–Braun "
                                         "free-carrier yield, Langevin/trap recombination, steady Δσ or pulse decay")
    g = p.add_argument_group("transport (from ceds md or given)")
    g.add_argument("--md-csv", help="result csv of ceds md: μe, μh at --temp")
    g.add_argument("--mu-e", type=float, help="electron mobility / cm² V⁻¹ s⁻¹")
    g.add_argument("--mu-h", type=float, help="hole mobility / cm² V⁻¹ s⁻¹")
    g.add_argument("--eps", type=float, required=True, help="relative permittivity (polar: Lorentz–Lorenz)")
    g = p.add_argument_group("excitons")
    g.add_argument("--eb", type=float, help="exciton binding energy / eV")
    g.add_argument("--et", type=float, help="solid-state transport gap / eV (band edges)")
    g.add_argument("--eopt", type=float, help="optical gap / eV (E_b = E_t − E_opt)")
    g.add_argument("--tau-s", type=float, default=1000.0,
                   help="singlet-exciton lifetime / ps (fission, radiative and non-radiative decay; default 1000)")
    g = p.add_argument_group("sample and illumination")
    g.add_argument("--wavelength", type=float, required=True, help="excitation wavelength / nm")
    g.add_argument("--alpha", type=float, required=True, help="absorption coefficient at the wavelength / cm⁻¹")
    g.add_argument("--thickness", type=float, default=100.0, help="film thickness / nm")
    g.add_argument("--refl", type=float, default=0.0, help="reflectance")
    g.add_argument("--intensity", default="0.1", help="intensity / W cm⁻², one or several values")
    g.add_argument("--field", default="1e5", help="electric field / V cm⁻¹, one or several values")
    g.add_argument("--temp", type=float, default=300.0, help="temperature / K")
    g.add_argument("--fluence", type=float, help="pulse energy density / μJ cm⁻² (adds the decay of Δσ after a pulse)")
    g = p.add_argument_group("recombination")
    g.add_argument("--zeta", type=float, default=1.0, help="reduction factor of Langevin recombination")
    g.add_argument("--tau-trap", type=float, help="trap-assisted (monomolecular) lifetime / ns")
    p.add_argument("--out", help="result csv")
    p.set_defaults(func=cmd_photocond)

    p = sub.add_parser("exciton", help="Singlet-exciton transport: transition charges (INDO/S–CIS or Gaussian), TrESP "
                                       "couplings, Davydov splitting, Marcus rates, diffusion tensor and length, KMC, "
                                       "thermal fluctuations of the couplings from rigid-body MD")
    p.add_argument("--cif", required=True)
    p.add_argument("--cutoff", type=float, default=4.0, help="contact distance for the dimers / Å (default 4.0)")
    g = p.add_argument_group("transition charges")
    g.add_argument("--charges", default="indo", help="'indo' (in-code INDO/S–CIS, default) or a Gaussian log with "
                                                     "Pop=ESP Density=Transition=n")
    g.add_argument("--state", type=int, help="INDO/S state index from 0 (default: lowest state with f ≥ 0.05)")
    g.add_argument("--active", type=int, default=12, help="occupied and virtual orbitals in the CIS (default 12 each)")
    g.add_argument("--mu", type=float, help="rescale the transition charges to this transition dipole / D")
    g.add_argument("--screening", type=float, help="screening factor of the Coulomb coupling (default 1, or 1/n²)")
    g.add_argument("--n-refr", type=float, help="refractive index; screening = 1/n² unless --screening is given")
    g.add_argument("--write-gjf", help="only write a Gaussian input for the transition charges (molecule in the frame of "
                                       "this crystal) and stop")
    g.add_argument("--gauss-state", type=int, default=1, help="excited state for --write-gjf (default 1)")
    g.add_argument("--method", default="B3LYP"); g.add_argument("--basis", default="6-31G(d)")
    g = p.add_argument_group("transport")
    g.add_argument("--lambda", dest="lam", type=float, default=0.15, help="exciton reorganization energy / eV")
    g.add_argument("--tau", type=float, default=10.0, help="exciton lifetime / ns")
    g.add_argument("--temp", type=float, default=300.0)
    g.add_argument("--r-max", type=float, default=30.0, help="range of the coupling and lattice sums / Å")
    g.add_argument("--kmc", type=int, default=0, help="KMC check with this number of excitons (0 = off)")
    g.add_argument("--n-show", type=int, default=8, help="couplings listed")
    g = p.add_argument_group("thermal fluctuations (rigid-body MD)")
    g.add_argument("--md-ps", type=float, default=0.0, help="MD sampling time / ps (0 = static couplings only)")
    g.add_argument("--md-equil", type=float, default=5.0, help="MD equilibration / ps")
    g.add_argument("--supercell", default="4,3,2")
    p.add_argument("--out", help="result json")
    p.set_defaults(func=cmd_exciton)

    from .audit_batch import register as register_network_audit
    register_network_audit(sub)
    from .cli_periodic import register as register_periodic_tlt
    register_periodic_tlt(sub)
    from .size_scan import register as register_size_scan
    register_size_scan(sub)
    from . import film_ip, design_report
    from . import conf_sampling
    conf_sampling.register(sub)
    from . import reference204
    reference204.register(sub)
    from . import film_tail
    film_tail.register(sub)
    from . import film_time
    film_time.register(sub)
    from . import experiment
    experiment.register(sub)
    film_ip.register(sub)
    design_report.register(sub)
    p = sub.add_parser("diagnose", help="Transport regime from a CIF: 2|J|/λ, phonon σ_J/|J|, interlayer coupling, "
                                        "π frontier orbitals -> recommended model and command (a few seconds)")
    p.add_argument("cif", help="Crystal structure (CIF)")
    p.add_argument("--lam-h", type=float, required=True, help="Hole reorganization energy / eV")
    p.add_argument("--lam-e", type=float, required=True, help="Electron reorganization energy / eV")
    p.add_argument("--temp", type=float, default=300.0, help="Temperature / K")
    p.add_argument("--cutoff", type=float, default=4.0, help="Neighbour criterion: shortest atom-atom distance / Å")
    p.add_argument("--supercell", default="", help="Supercell of the lattice dynamics, e.g. 3,3,2 (default: >= 16 Å)")
    p.add_argument("--no-phonons", action="store_true", help="Skip the lattice dynamics (no σ_J/|J|)")
    p.add_argument("--uq", action="store_true",
                   help="Regime probabilities from the EHT calibration error, λ and σ_J/|J| uncertainties (Monte Carlo)")
    p.add_argument("--uq-samples", type=int, default=20000, help="Monte Carlo samples of --uq")
    p.add_argument("--lam-rel", type=float, default=0.10, help="Relative uncertainty of λ for --uq")
    p.add_argument("--seed", type=int, default=0, help="Random seed of --uq")
    p.add_argument("--eht-scale", default="bench", help=_ES_HELP_DIAG)
    p.add_argument("--json", default="", help="Write the full result to this JSON file")
    p.add_argument("--qc-out", default="", help="质控报告前缀（生成 .qc.json 和 .qc.html）")
    p.set_defaults(func=cmd_diagnose)

    p = sub.add_parser("tlt", help="CIF → EHT 转移积分 → 瞬态局域化 (TLT) 迁移率与有效质量")
    p.add_argument("cif")
    p.add_argument("--carrier", choices=["hole", "electron"], default="hole")
    p.add_argument("--sigma", type=float, default=0.3, help="σ_J/|J|")
    p.add_argument("--htau", type=float, default=5.0, help="ħ/τ_in / meV")
    p.add_argument("--plane", default="ab", help="lattice axes, e.g. ab, ac, bc, or auto")
    p.add_argument("--size", type=int, default=0)
    p.add_argument("--realizations", type=int, default=10)
    p.add_argument("--temp", type=float, default=300)
    p.add_argument("--cutoff", type=float, default=4.0)
    p.add_argument("--pi", action="store_true", help="用最高占据 / 最低空的 π 轨道代替 HOMO/LUMO (氮杂芳烃等孤对 σ 轨道落在 HOMO 附近时)")
    p.add_argument("--local-modes", nargs="+", default=[],
                   help="reorg-decomp mode files of the carrier (neutral and charged state): TLT again with the "
                        "polaron narrowing of the fast modes and σ_E of the slow modes")
    p.add_argument("--split-cm", type=_parse_split, default=None,
                   help="--local-modes: fast / slow split: a value in cm⁻¹, npj (default, max(J_max, 2k_BT), "
                        "npj Comput. Mater. 2022) or kT (k_BT/hc)")
    p.add_argument("--min-cm", type=float, default=0.0,
                   help="--local-modes: leave out modes softer than this / cm⁻¹ (default 0: keep all; e.g. 30 for "
                        "hindered gas-phase torsions)")
    p.add_argument("--eht-scale", default="1", help=_ES_HELP)
    p.add_argument("--lam", type=float, default=None,
                   help="reorganization energy / eV of the carrier: check the transport regime first (2|J|/λ with the "
                        "benchmark-scaled EHT couplings, as in diagnose) and warn when TLT does not apply")
    p.add_argument("--diagnose", default="",
                   help="JSON written by diagnose --json: check the regime with its result (overrides --lam)")
    p.add_argument("--optcond", action="store_true",
                   help="also compute the optical conductivity μ(ω) (Kubo formula with the same Hamiltonians): "
                        "displaced Drude peak in the THz range, comparable with terahertz / infrared spectra")
    p.add_argument("--omega-max", type=float, default=60.0, help="--optcond: highest ħω / meV")
    p.add_argument("--out", default="", help="--optcond: prefix of the JSON and figure")
    p.set_defaults(func=cmd_tlt)

    p = sub.add_parser("vibronic", help="由 FCHT 黄昆因子计算振动分辨磷光光谱与能隙定律")
    p.add_argument("log")
    p.add_argument("--ev", type=float, required=True, help="垂直发射能 / eV")
    p.add_argument("--temp", type=float, default=300)
    p.add_argument("--fwhm", type=float, default=0.05)
    p.set_defaults(func=cmd_vibronic)

    p = sub.add_parser("kmc-validate", help="KMC 精度自检：与精确解逐项比较 (可写出 CSV 与对照图)")
    p.add_argument("--quick", action="store_true")
    p.add_argument("--cif", help="多分子晶胞：用这个晶体 (软件内 EHT 转移积分) 加一项晶体图 KMC 与均匀化精确解的比较")
    p.add_argument("--cutoff", type=float, default=4.0, help="近邻判据：最短原子间距 / Å")
    p.add_argument("--out", default="")
    p.set_defaults(func=cmd_kmc_validate)

    p = sub.add_parser("scan", help="批量扫描工作流：项目 / 层级 / 网格 / 验证集 / 对称检验 / 结果 / 报告 / 归档")
    ss = p.add_subparsers(dest="action", required=True)
    q = ss.add_parser("new", help="新建扫描项目")
    q.add_argument("project"); q.add_argument("--mono", required=True); q.add_argument("--name")
    q.add_argument("--frame", choices=["all", "core"], default="all",
                   help="分子坐标系：all = 全部重原子；core = 最大稠环体系 (共轭主体，如红荧烯的并四苯骨架)")
    q = ss.add_parser("level", help="添加计算层级 (生成 mono.run)")
    q.add_argument("project"); q.add_argument("--xc", default="PW91"); q.add_argument("--basis", default="TZP")
    q.add_argument("--d3", action="store_true"); q.add_argument("--import-t21", default="")
    q.add_argument("--engine", choices=["adf", "orca", "xtb"], default="adf",
                   help="program of the level: adf (fragment orbitals, default), orca (any DFT method and basis, free "
                        "for academic use) or xtb (GFN-xTB, seconds per dimer); orca / xtb couplings come from the "
                        "dimer projection on Molden files with the phase of B aligned to the reference monomer")
    q.add_argument("--method", default="B3LYP D3BJ", help="orca: method keywords, e.g. \"B3LYP D3BJ\" or \"PBE0\"")
    q.add_argument("--qc-basis", default="def2-SVP", help="orca: basis set (no diffuse functions), e.g. def2-SVP")
    q.add_argument("--gfn", type=int, choices=[1, 2], default=1, help="xtb: GFN1 (default) or GFN2")
    q.add_argument("--nprocs", type=int, default=4, help="orca: processes per calculation")
    q.add_argument("--maxcore", type=int, default=2000, help="orca: memory per process / MB")
    q.add_argument("--mirror", action="store_true",
                   help="同时生成镜像单体的片段计算 mono_m.run (手性分子的中心对称晶体，如 Alq3、Ir 配合物)")
    for nm, hp in (("grid", "参数网格 (z / Δx / Δy / γ / θ / φ，写法 起:止:步 或 a,b,c)"), ("valid", "随机验证集 (拉丁超立方)"),
                   ("check", "对称等价检验")):
        q = ss.add_parser(nm, help=hp)
        q.add_argument("project"); q.add_argument("name"); q.add_argument("--level")
        q.add_argument("--clash", type=float, default=0.75); q.add_argument("--chunk", type=int, default=100)
        if nm == "grid":
            q.add_argument("--z", default="3.5"); q.add_argument("--dx", default="0"); q.add_argument("--dy", default="0")
            q.add_argument("--gamma", default="0"); q.add_argument("--pitch", default="0"); q.add_argument("--roll", default="0")
            q.add_argument("--no-reduce", action="store_true")
        elif nm == "valid":
            q.add_argument("--interp", type=int, default=20); q.add_argument("--zi", default="3.5,3.8")
            q.add_argument("--extrap", type=int, default=20); q.add_argument("--ze", default="3.3,3.5;3.8,4.2")
            q.add_argument("--dx", default="-6,6"); q.add_argument("--dy", default="-3,3"); q.add_argument("--seed", type=int, default=2026)
        else:
            q.add_argument("--bases", default="3.5 1.2 0.7 0; 3.6 2.0 0.4 25", help="z Δx Δy φ; …")
    q = ss.add_parser("clone", help="同一批构型换层级重算 (泛函 / 基组对照)")
    q.add_argument("project"); q.add_argument("name"); q.add_argument("--level", required=True)
    q = ss.add_parser("import", help="导入 make_dimers.py 生成的扫描目录")
    q.add_argument("project"); q.add_argument("dir"); q.add_argument("--name"); q.add_argument("--level")
    q = ss.add_parser("status", help="全部扫描的进度")
    q.add_argument("project")
    q = ss.add_parser("precheck", help="运行前检查 / 修复完成标记")
    q.add_argument("project"); q.add_argument("name")
    q = ss.add_parser("collect", help="解析输出，写 results.csv")
    q.add_argument("project"); q.add_argument("name", nargs="?")
    for nm, hp in (("cp", "Gaussian 抵消校正相互作用能输入"), ("ti", "Gaussian 转移积分输入 (层级对照)")):
        q = ss.add_parser(nm, help=hp)
        q.add_argument("project"); q.add_argument("name"); q.add_argument("--functional", default="B3LYP")
        q.add_argument("--basis", default="6-31G(d)"); q.add_argument("--stride", type=int, default=1)
    q = ss.add_parser("report", help="分析与报告 (距离衰减、滑移图、可分离性、V–S、模型、验证、层级对照、能量、重组能)")
    q.add_argument("project"); q.add_argument("--lam-h", type=float); q.add_argument("--lam-e", type=float)
    q.add_argument("--reorg-dir"); q.add_argument("--temp", type=float, default=300.0)
    q.add_argument("--energy", choices=["ADF", "CP", "UFF"], default="ADF"); q.add_argument("--z0", type=float, default=3.5)
    q.add_argument("--level")
    q = ss.add_parser("archive", help="归档 (all_structures.xyz、all_results.csv、README、原始输出)")
    q.add_argument("project"); q.add_argument("--out"); q.add_argument("--no-outputs", action="store_true")
    p.set_defaults(func=cmd_scan)

    p = sub.add_parser("ceds", help="CEDS 动态无序与迁移率–温度 (晶体局域势 MC + 耦合曲面 + TLT)")
    p.add_argument("action", choices=["run", "local", "md", "traj", "snapshots", "validate", "al", "phonons"],
                   help="run: 局域 MC 计算 σ_V 与 μ(T)；local: 为晶体二聚体生成 DFT 局域扫描；md: 全晶体刚体 MD 计算 σ_V 与 μ(T)；"
                        "snapshots: 从 MD 轨迹取构型，生成逐帧直接计算的 ADF 批处理；validate: 快照结果与耦合曲面比较；"
                        "al: 主动学习耦合曲面 (第一次运行写第 1 轮 ADF 批处理；算完后再次运行，拟合并写下一轮，直到收敛)；"
                        "phonons: 刚体晶格动力学，各声子支对 σ_V 与迁移率的贡献 (杀手声子)；"
                        "traj: 用外部 MD 程序 (GROMACS、OpenMM、LAMMPS、AMBER) 的柔性分子轨迹代替刚体 MD")
    p.add_argument("--cif", required=True)
    p.add_argument("--project", help="扫描项目 (耦合曲面来源 / 局域扫描写入处)")
    p.add_argument("--monomer", help="刚性单体 (xyz / gjf / log 或 project.json)；默认取扫描项目的单体或晶体中的分子")
    p.add_argument("--frame", choices=["all", "core"], default="all",
                   help="没有扫描项目时的分子坐标系定义 (有项目时取项目的设置)")
    p.add_argument("--name", default="ceds_local", help="局域扫描名称")
    p.add_argument("--level")
    p.add_argument("--source", choices=["project", "eht"], default="project")
    p.add_argument("--eht-fallback", action="store_true")
    p.add_argument("--temps", default="100 150 200 250 300")
    p.add_argument("--samples", type=int, default=1500)
    p.add_argument("--n-local", type=int, default=150)
    p.add_argument("--htau", type=float, default=5.0, help="ħ/τ_in / meV")
    p.add_argument("--cutoff", type=float, default=4.0)
    p.add_argument("--scale", type=float, default=1.0, help="对势缩放")
    p.add_argument("--ueq", type=float, help="目标 U_eq / Å² (按晶体学原子位移参数校准涨落幅度)")
    p.add_argument("--ueq-from-cif", action="store_true", help="从 CIF 读取 U_iso / U_aniso 作为目标")
    p.add_argument("--g-csv", help="乘积模型：Δx = 0 的 G(z, Δy, φ) 网格结果表 (results.csv)")
    p.add_argument("--fdx-csv", help="乘积模型：转动二聚体的 Δx 扫描结果表 (给出 f(Δx))")
    p.add_argument("--slip-csv", help="乘积模型：没有 Δx 扫描时，用平行二聚体滑移图 (results.csv 或 slip_full.csv) 的一行给 f(Δx)")
    p.add_argument("--dy-line", type=float, default=1.0, help="取 f(Δx) 的平行滑移图行 Δy / Å")
    p.add_argument("--model", choices=["grid", "r2"], default="grid",
                   help="grid: G 网格双三次 × f(Δx)；r2: 转角工作模型 f·g(Δy,φ)·exp[−β(Δy)(z−4.8)]")
    p.add_argument("--gphi-csv", nargs="*", help="r2 模型：加密 φ 扫描的结果表 (与 G 网格一起拟合 g)")
    p.add_argument("--local-csv", nargs="*", help="局域扫描结果表 (含 group 列的 results.csv)：没有 ADF 输出文件时直接拟合局域曲面")
    p.add_argument("--sigma-only", action="store_true", help="只计算 σ_V，不做 TLT")
    p.add_argument("--pairs", default="", help='local / snapshots：只处理这些组，如 "3,7"；"parallel" = 全部平行近邻 '
                                               '(snapshots 默认取全部近邻)')
    p.add_argument("--out", default="", help="结果 CSV (md 时另存同名 .png)")
    g = p.add_argument_group("md (全晶体刚体 MD)")
    g.add_argument("--supercell", default="4,3,2", help="超胞 na,nb,nc")
    g.add_argument("--md-charges", default=None,
                   help="MD 静电用的原子电荷：Gaussian 输出 (pop=mk 的 ESP 电荷优先)；含 N/O/金属的分子建议给出")
    g.add_argument("--md-equil", type=float, default=5.0, help="每个温度的平衡时间 / ps")
    g.add_argument("--md-prod", type=float, default=30.0, help="每个温度的采样时间 / ps")
    g.add_argument("--md-dt", type=float, default=5.0, help="时间步长 / fs")
    g.add_argument("--md-every", type=int, default=4, help="每隔多少步存一帧")
    g.add_argument("--md-rc", type=float, default=9.0, help="非键截断 / Å (LJ 开关从 rc−1 开始)")
    g.add_argument("--htau-list", default="", help='另外计算这些 ħ/τ (meV) 的 μ，如 "2,10"')
    g.add_argument("--raw-geometry", action="store_true", help="不把平均结构移回实验结构 (直接用力场平均结构)")
    g.add_argument("--frame-tlt", type=int, nargs="?", const=24, default=0, metavar="N_FRAMES",
                   help="md: TLT with the Hamiltonians of N_FRAMES MD frames on the MD supercell (default 24), compared "
                        "with independent Gaussian draws and with independent draws from the MD distributions on the "
                        "same lattice. Needs a supercell of at least 8 cells along the two transport directions, e.g. "
                        "--supercell 12,12,2 (each layer of the supercell is one TLT lattice)")
    g.add_argument("--local-modes-hole", nargs="+", default=[],
                   help="run / md / traj: reorg-decomp mode files of the hole (neutral and cation): TLT also with the "
                        "polaron narrowing of the fast intramolecular modes and σ_E of the slow ones")
    g.add_argument("--local-modes-electron", nargs="+", default=[],
                   help="the same for the electron (neutral and anion)")
    g.add_argument("--split-cm", type=_parse_split, default=None,
                   help="--local-modes-*: fast / slow split: a value in cm⁻¹, npj (default, max(J_max, 2k_BT) at "
                        "each temperature, npj Comput. Mater. 2022) or kT (k_BT/hc)")
    g.add_argument("--min-cm", type=float, default=0.0,
                   help="--local-modes-*: leave out modes softer than this / cm⁻¹ (default 0: keep all)")
    g.add_argument("--frame-stride", type=int, default=0, metavar="K",
                   help="md --frame-tlt: evaluate the coupling statistics on every K-th MD frame (default: about 300 "
                        "frames, i.e. K = 5 for 30 ps)")
    g.add_argument("--jobs", type=int, default=0,
                   help="EHT baseline of Δ-GP surfaces: number of processes for large batches (default: all CPU cores)")
    g.add_argument("--save-traj", default="", help="把每个温度的轨迹存为 npz 的目录")
    g.add_argument("--no-save-traj", action="store_true",
                   help="md: do not keep the trajectories (by default they are saved to md_traj_<cif>_<supercell> in "
                        "the working folder and reused when the same run is started again)")
    g.add_argument("--rerun-md", action="store_true",
                   help="md: run the MD again even if a saved trajectory with the same settings exists")
    g.add_argument("--traj", default="", help="snapshots：直接使用已保存的轨迹 (npz)，不再运行 MD；"
                                             "traj：外部 MD 轨迹，每个温度一个 (逗号分隔，与 --temps 同序)")
    g.add_argument("--n-snap", type=int, default=120, help="snapshots：每个二聚体取多少个构型")
    g.add_argument("--md-half", action="store_true", help="local：按全晶体 MD 的涨落 (±k·σ) 确定局域扫描范围")
    g.add_argument("--md-k", type=float, default=3.0, help="local --md-half：范围取 ±k·σ_MD")
    g = p.add_argument_group("traj (外部 MD 轨迹；--temps、--htau、--htau-list、--frame-tlt、--out 与 md 相同)")
    g.add_argument("--md-top", default="", help="traj：拓扑 / 起始结构 (.gro、.pdb 或 LAMMPS dump)；--traj 为 .xtc / .dcd 等时必需")
    g.add_argument("--traj-stride", type=int, default=1, help="traj：每隔多少帧取一帧")
    g.add_argument("--skip-ps", type=float, default=0.0, help="traj：舍去开头的平衡段 / ps (文件中有时间时)")
    g.add_argument("--skip-frames", type=int, default=0, help="traj：舍去开头的帧数")
    g.add_argument("--dt-frame", type=float, default=0.0,
                   help="traj：帧间隔 / fs (文件中没有时间时必须给出，否则相关时间 τ_c 与 ħ/τ 无意义)")
    g.add_argument("--timestep", type=float, default=0.0, help="traj：LAMMPS 时间步长 / fs (把 TIMESTEP 换算成时间)")
    g.add_argument("--type-map", default="", help='traj：原子类型或原子名 → 元素，如 "1:C,2:H,3:S" (LAMMPS 没有 element 列时)')
    g.add_argument("--core-atoms", default="",
                   help="traj：参考单体中用于拟合的原子序号 (从 1 开始)，默认取最大的稠环体系")
    g.add_argument("--resname", default="", help="traj：只取这个残基名的分子 (含溶剂或掺杂分子时)")
    g.add_argument("--traj-supercell", default="", help="traj：MD 盒子包含的晶胞数 na,nb,nc (默认由盒长判断)")
    g = p.add_argument_group("phonons (声子分辨的动态无序；力场、--supercell、--md-charges、--md-rc 与 md 相同)")
    g.add_argument("--ph-quantum", action="store_true", help="声子振幅用量子 (Bose–Einstein) 占据，默认经典 k_BT/ω²")
    g.add_argument("--ph-htau-auto", action="store_true",
                   help="TLT 的 ħ/τ 取声子估计 (σ² 加权的平均 ħω)，代替 --htau")
    g.add_argument("--ph-gamma", action="store_true", help="另外给出只用 Γ 点的结果作对照")
    g.add_argument("--ph-real", type=int, default=16, help="TLT 实现数 (各声子支贡献的数值微分用同一组随机数)")
    g.add_argument("--ph-external", default="",
                   help="外部 (DFT) 声子：phonopy 的 mesh.yaml / qpoints.yaml / band.yaml，需含本征矢 (--eigvecs)；"
                        "网格需完整 (MESH_SYMMETRY = .FALSE.)，晶胞与 CIF 相同。CRYSTAL、VASP、QE 等经 phonopy 接口得到")
    g.add_argument("--ph-structure", default="", help="--ph-external 文件中没有结构时 (qpoints.yaml)，给出 phonopy.yaml")
    g.add_argument("--ph-length-unit", choices=["auto", "angstrom", "bohr"], default="auto",
                   help="外部文件的长度单位 (auto：与 CIF 晶胞比较判断)")
    g.add_argument("--ph-phase", choices=["positions", "cell"], default="positions",
                   help="本征矢的相位约定：positions = phonopy (含原子分数坐标)；cell = 只含晶胞平移")
    g = p.add_argument_group("al (主动学习耦合曲面)")
    g.add_argument("--al-init", type=int, default=12, help="第 1 轮每个近邻对的构型数")
    g.add_argument("--al-abs", type=float, default=0.3,
                   help="收敛的绝对下限 / meV：σ_V 区间半宽小于它也算收敛 (弱耦合二聚体)")
    g.add_argument("--al-seed", default=None,
                   help="已有扫描 (逗号分隔) 中算完的构型作为初始训练数据，例如先前的局部扫描 rub_local；"
                        "只在第一次运行时读取设置，之后每轮自动包含")
    g.add_argument("--al-batch", type=int, default=10, help="之后每轮每个未收敛近邻对的构型数")
    g.add_argument("--al-target", type=float, default=0.03, help="收敛判据：σ_V 的相对不确定度 (95%% 区间半宽)")
    g.add_argument("--al-pool", type=int, default=600, help="候选池：每个近邻对从 MD 中取多少个构型")
    g.add_argument("--al-delta", choices=["auto", "on", "off"], default="auto",
                   help="Δ-学习：GP 均值取 β₀ + β₁·V_EHT，只学习 DFT 与 EHT 之差 (新任务默认开启；已有任务保持原设置，"
                        "on / off 可切换)")
    g.add_argument("--al-goal", choices=["auto", "sigma", "mu"], default="auto",
                   help="选点与停止的目标：sigma = 各近邻对 σ_V 的区间 (默认)；mu = TLT 迁移率的区间，"
                        "在全部近邻对中按 μ 的后验方差选点 (v1.21)。已有任务保持原设置，sigma / mu 可切换")
    g.add_argument("--al-calib", choices=["auto", "fixed", "loo"], default="auto",
                   help="后验区间的校准：fixed = 固定因子 c = 2.0 (默认，在并五苯上标定)；loo = 每个近邻对由 DFT 点的"
                        "留一法标准化残差自行给出 c。两种方式都会在结果表中列出 c_LOO。已有任务保持原设置")
    g.add_argument("--al-mu-target", type=float, default=None,
                   help="--al-goal mu 的停止判据：μ 的 95%% 区间相对半宽 (默认 0.01)")
    g.add_argument("--al-calib-report", action="store_true",
                   help="报告各近邻对的留一法校准因子 c_LOO 与 c = 1.5/2.0/2.5/c_LOO 下 σ_V 的 95%% 区间 (只报告，不改变选点)")
    g.add_argument("--al-budget", type=int, nargs="?", const=40, default=0, metavar="N_BOOT",
                   help="al：给出迁移率的误差预算 (曲面后验、热运动样本、TLT 实现数、ħ/τ、σ_E 各自的影响)；"
                        "N_BOOT = 热运动样本的自助抽样次数 (默认 40)")
    g.add_argument("--al-budget-sigma-e", default="",
                   help='--al-budget 中位点能无序 σ_E / meV，空穴、电子 (如 "31,46"，来自 polar)')
    g.add_argument("--al-mu-draws", type=int, default=30,
                   help="收敛后把曲面不确定度传递到 TLT 迁移率的后验抽样次数 (0 = 不计算)")
    g.add_argument("--al-surfaces", default="", help="run / md：用这个主动学习任务拟合的 GP 曲面 (覆盖其它来源)")
    g.add_argument("--force", action="store_true", help="al：上一轮还有未完成的构型时也继续")
    p.add_argument("--eht-scale", default="1", help=_ES_HELP + " (run / md / traj / phonons with --source eht or "
                   "--eht-fallback)")
    p.set_defaults(func=cmd_ceds)

    p = sub.add_parser("polar", help="极化位点能 (原子电荷 + Thole 诱导偶极)：P±、固态 IE/EA、位点能差与 σ_E")
    p.add_argument("--cif", required=True)
    p.add_argument("--monomer", help="刚性单体 (xyz / gjf / log 或 project.json)；默认取晶体中的分子")
    p.add_argument("--frame", choices=["all", "core"], default="all")
    p.add_argument("--gjf", default="", help="只生成 ESP 电荷与极化率的 Gaussian 输入 (给出文件名前缀)")
    p.add_argument("--level", help="--gjf 的方法/基组 (默认 B3LYP/6-31G(d))")
    p.add_argument("--neutral", help="中性分子的 Gaussian 输出 (pop=mk 的 ESP 电荷)")
    p.add_argument("--cation", help="阳离子 (中性几何) 的 Gaussian 输出")
    p.add_argument("--anion", help="阴离子 (中性几何) 的 Gaussian 输出")
    p.add_argument("--polar-log", help="含 polar 结果的 Gaussian 输出：把原子极化率缩放到 DFT 分子极化率")
    p.add_argument("--alpha-mean", type=float, help="直接给出目标分子平均极化率 / Å³")
    p.add_argument("--radii", default="14,18,22,26,30",
                   help="团簇半径 / Å (最大半径 ≥ 26 Å 时诱导项按 1/R 拟合外推，否则用 Born 尾项；"
                        "快速估计可用 14,18,22)")
    p.add_argument("--ip-gas", type=float, help="气相电离能 / eV (给出则计算固态 IE)")
    p.add_argument("--ea-gas", type=float, help="气相电子亲和能 / eV")
    p.add_argument("--traj", help="全晶体 MD 轨迹 (ceds md --save-traj 的 npz)：计算热涨落 σ_E")
    p.add_argument("--md-frames", type=int, default=24)
    p.add_argument("--md-centers", type=int, default=4, help="每帧计算的分子数 (各子格子均分)")
    p.add_argument("--md-r", type=float, default=14.0, help="快照团簇半径 / Å")
    p.add_argument("--multipoles", help="distributed multipoles of the neutral molecule (GDMA punch file, rank ≤ 2 "
                   "used): replace the neutral charges in the permanent field (static and cross terms)")
    p.add_argument("--pair", action="store_true",
                   help="also compute the electron–hole (CT) pair binding energy vs distance (E_coul + E_ind)")
    p.add_argument("--pair-only", action="store_true", help="only the CT pair profile (skips the site energies)")
    p.add_argument("--pair-r", type=float, default=22.0, help="cluster radius of the CT pair calculation / Å")
    p.add_argument("--pair-dmax", type=float, default=12.0, help="largest e–h centroid distance / Å")
    p.add_argument("--pair-center", type=int, default=1, help="molecule of the unit cell that carries the hole (from 1)")
    p.add_argument("--pair-max", type=int, default=40, help="at most this many partner molecules")
    p.add_argument("--out", default="", help="结果 CSV (另存同名 .png)")
    p.add_argument("--quiet", action="store_true")
    p.set_defaults(func=cmd_polar)

    p = sub.add_parser("morph", help="无定形 / MD 形貌：GROMACS 形貌 → 分子映射 → 近邻 → 转移积分 → 位点能 → KMC")
    p.add_argument("--gro", required=True, help="形貌 (.gro 可多帧，或 .pdb)；有 --traj 时作为拓扑")
    p.add_argument("--traj", help=".xtc / .trr / .dcd 轨迹 (需要 MDAnalysis 或 mdtraj)")
    p.add_argument("--frame", type=int, default=0, help="使用第几帧 (从 0 开始)")
    p.add_argument("--monomer", required=True, help="参考单体 (DFT 优化结构：xyz / gjf / log / project.json)")
    p.add_argument("--resname", help="要映射的残基名 (默认：重原子数与单体相同、数量最多的残基)")
    p.add_argument("--elements", help='原子名到元素的对照，如 "CA=C,HA=H"')
    p.add_argument("--geometry", choices=["qm", "md"], default="qm", help="qm: 叠合后的参考单体；md: MD 原子坐标")
    p.add_argument("--cutoff", type=float, default=4.0, help="近邻判据：最短重原子间距 / Å")
    p.add_argument("--coupling", choices=["eht", "zindo", "none"], default="eht",
                   help="eht: 软件内 EHT；zindo: ZINDO/MOO (轨道投影法)")
    p.add_argument("--zindo-orbitals", help="ZINDO/MOO 使用 Gaussian ZINDO 单体计算的 fchk (默认软件内 INDO/S)")
    p.add_argument("--degeneracy", type=float, default=0.0, help="近简并能级阈值 / meV (0 = 不合并)")
    p.add_argument("--import-j", help="读入转移积分 CSV (pair, J_hole_meV, J_electron_meV)")
    p.add_argument("--export-dimers", help="为近邻对写出 Gaussian 投影法输入的目录")
    p.add_argument("--max-pairs", type=int, default=0, help="--export-dimers 只写前 N 对 (0 = 全部)")
    p.add_argument("--collect-dft", help="读回 --export-dimers 目录中的 Gaussian 结果 (fchk)")
    p.add_argument("--level", help="Gaussian 方法/基组 (默认 B3LYP/6-31G(d))")
    p.add_argument("--calib-pairs", type=int, default=0,
                   help="--export-dimers 只写 N 个按 |J| 分布挑选的代表性对 (DFT 校准用，常用 15–30)")
    p.add_argument("--calibrate", help="用该目录中已完成的 Gaussian 二聚体结果校准 EHT / ZINDO：空穴、电子各拟合一个比例 k")
    p.add_argument("--calibrate-csv", help="同 --calibrate，参考 J 来自 CSV (pair, J_hole_meV, J_electron_meV)")
    p.add_argument("--calib-no-replace", action="store_true", help="校准后有参考值的对也用 k × 半经验值 (默认直接用参考值)")
    p.add_argument("--scale-h", type=float, help="手动给定空穴比例系数 k (J ← k·J_半经验)")
    p.add_argument("--scale-e", type=float, help="手动给定电子比例系数 k")
    p.add_argument("--multipoles", help="distributed multipoles of the neutral molecule (GDMA punch file) for "
                   "--site-energy polar")
    p.add_argument("--site-energy", choices=["none", "static", "polar"], default="static",
                   help="位点能：static = 原子电荷静电；polar = 静电 + Thole 诱导 (每个分子约 0.5 s)")
    p.add_argument("--site-r", type=float, help="位点能截断半径 / Å (static 默认 30，polar 默认 14)")
    p.add_argument("--neutral"); p.add_argument("--cation"); p.add_argument("--anion")
    p.add_argument("--lam-h", type=float, help="空穴重组能 / eV (给出则运行 KMC)")
    p.add_argument("--lam-e", type=float, help="电子重组能 / eV")
    p.add_argument("--temp", type=float, default=300.0)
    p.add_argument("--field", type=float, default=0.0, help="另算场迁移率的电场 / V cm⁻¹ (沿 x、y、z 平均)")
    p.add_argument("--walkers", type=int, default=1000)
    p.add_argument("--steps", type=int, default=4000)
    p.add_argument("--out", default="", help="输出前缀 (写出 _sites.csv、_pairs.csv 与 .png)")
    p.add_argument("--quiet", action="store_true")
    p.set_defaults(func=cmd_morph)

    p = sub.add_parser("zindo", help="ZINDO/MOO 转移积分 (轨道投影法)：单个二聚体、与 Gaussian 对照的检验集")
    p.add_argument("action", choices=["pair", "bench-inputs", "bench"],
                   help="pair: 计算一个二聚体；bench-inputs: 写出检验集的 Gaussian ZINDO 与 DFT 输入；bench: 汇总检验结果")
    p.add_argument("--dimer", help="pair：二聚体结构 (前 --na 个原子为 A)")
    p.add_argument("--na", type=int, default=0)
    p.add_argument("--orbitals", help="pair：Gaussian ZINDO 单体 fchk (默认软件内 INDO/S)")
    p.add_argument("--degeneracy", type=float, default=0.0, help="近简并能级阈值 / meV")
    p.add_argument("--cif", help="bench-inputs：晶体 (取全部不等价近邻对)")
    p.add_argument("--monomer", help="bench-inputs：参考单体 (DFT 优化结构)")
    p.add_argument("--frame", choices=["all", "core"], default="all")
    p.add_argument("--cutoff", type=float, default=4.0)
    p.add_argument("--level", help="bench-inputs：DFT 方法/基组 (默认 B3LYP/6-31G(d))")
    p.add_argument("--out", default="", help="bench-inputs：输出目录；bench：结果 CSV")
    p.add_argument("--dir", help="bench：检验集目录")
    p.set_defaults(func=cmd_zindo)

    p = sub.add_parser("cif2gro", help="晶体超胞写成 GROMACS .gro (起始结构 / 形貌流程测试)")
    p.add_argument("--cif", required=True)
    p.add_argument("--monomer", help="用这个单体 (如 DFT 优化结构) 替换晶体中的分子")
    p.add_argument("--frame", choices=["all", "core"], default="all")
    p.add_argument("--supercell", default="4,3,2")
    p.add_argument("--resname", default="MOL")
    p.add_argument("--out", required=True)
    p.set_defaults(func=cmd_cif2gro)

    from .cli_photo import add_parsers as _photo_parsers
    _photo_parsers(sub)
    from .cli_oled import add_parsers as _oled_parsers
    _oled_parsers(sub)
    from .cli_screening import add_parsers as _screening_parsers
    _screening_parsers(sub)
    from .cli_advanced import add_parsers as _advanced_parsers
    _advanced_parsers(sub)
    from .cli_lattice import add_parsers as _lattice_parsers
    _lattice_parsers(sub)
    from .cli_cases import add_parsers as _case_parsers
    _case_parsers(sub)
    from .cli_expcompare import add_parsers as _expcmp_parsers
    _expcmp_parsers(sub)
    from .film_reliability import add_parsers as _film_reliability
    _film_reliability(sub)
    from .cli_photosolv import add_parsers as _photosolv_parsers
    _photosolv_parsers(sub)
    from .cli_cifsubst import add_parsers as _cifsubst_parsers
    _cifsubst_parsers(sub)
    from .cli_mlcalib import add_parsers as _mlcalib_parsers
    _mlcalib_parsers(sub)
    from .cli_crystalbench import add_parsers as _crystalbench_parsers
    _crystalbench_parsers(sub)
    from .cli_depscan import add_parsers as _depscan_parsers
    _depscan_parsers(sub)
    from .cli_photoinv import add_parsers as _photoinv_parsers
    _photoinv_parsers(sub)
    from .cli_calib import add_parsers as _calib_parsers
    _calib_parsers(sub)
    from .cli_tadfens import add_parsers as _tadfens_parsers
    _tadfens_parsers(sub)
    from .cli_mrtadf import add_parsers as _mrtadf_parsers
    _mrtadf_parsers(sub)
    from .cli_cifaudit import add_parsers as _cifaudit_parsers
    _cifaudit_parsers(sub)

    p = sub.add_parser("gui", help="启动图形界面")
    p.add_argument("--lang", choices=["zh", "en"], help="界面语言 (默认使用上次的设置)")
    p.set_defaults(func=_gui)

    from .gui_domains import LEGACY                     # v2.13.1: superseded commands still run, with a note
    for old, new in LEGACY.items():
        if old in sub.choices:
            sub.choices[old].set_defaults(func=_legacy(sub.choices[old].get_default("func"), old, new))

    _fill_missing_help(ap)
    _translate_parser(ap)                               # English: Chinese sources → English; Chinese: the reverse
    ap.epilog = i18n.tr_cli("Chinese help and messages: python -m mobility_tool --lang zh <subcommand> ... "
                            "(or MOBILIS_LANG=zh)")
    return ap


def main(argv=None):
    from . import __affiliation__, __author__, __version__
    from . import i18n
    argv_given = argv is not None
    argv = list(sys.argv[1:] if argv is None else argv)
    if len(argv) >= 2 and argv[0] == "--lang":          # python -m mobility_tool --lang zh <subcommand> ...
        os.environ["MOBILIS_LANG"] = argv[1]
        argv = argv[2:]
    if argv and argv[0] == "votca-pairs":               # name before v2.20.8, still accepted in old scripts
        argv[0] = "ref-pairs"
    i18n.CLI_LANG = i18n.cli_lang_from_env()
    if not isinstance(sys.stdout, i18n.TranslatingStream):
        sys.stdout = i18n.TranslatingStream(sys.stdout)
        sys.stderr = i18n.TranslatingStream(sys.stderr)
    ap = build_parser()
    args = ap.parse_args(argv)
    args._argv = argv
    if os.environ.get("MOBILIS_PARSE_ONLY") == "1":    # project check: arguments only, nothing is run
        print("MOBILIS_PARSE_OK " + args.cmd)
        return
    if hasattr(args, "jobs"):                           # EHT baseline: worker processes for large batches
        from . import alsurface as _als
        _als.EHT_JOBS = args.jobs if args.jobs and args.jobs > 0 else (os.cpu_count() or 1)
    if argv_given or os.environ.get("MOBILIS_DEBUG") == "1":
        value=args.func(args)
        if args.cmd in ('exp-db','exp-freeze','exp-validate','film-time', 'film-tail', 'sampling-audit', 'sampling-read', 'ref-pairs', 'transport-compare', 'embedding-scan', 'dipro-audit', 'film-dft-read'):
            return value
        return
    try:
        args.func(args)
    except (ValueError, OSError, RuntimeError) as e:    # input problems: one line instead of a Python traceback
        msg = str(e) or type(e).__name__
        if isinstance(e, OSError) and getattr(e, "filename", None) and str(e.filename) not in msg:
            msg += f": {e.filename}"
        print(f"Error ({args.cmd}): {msg}", file=sys.stderr)
        print(CLI_DEBUG_HINT, file=sys.stderr)
        raise SystemExit(2)


CLI_DEBUG_HINT = "  (set MOBILIS_DEBUG=1 to see the full Python traceback)"


if __name__ == "__main__":
    main()
