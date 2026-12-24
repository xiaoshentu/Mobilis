# -*- coding: utf-8 -*-
"""v2.11: ORCA as a data source (orca-read, orca-soc), adiabatic energies from vertical single points (dh-energies)
and excited-state matching between geometries (state-match)."""
import json
import os


def _soc_precision_lines(table):
    from . import orcaio as O
    lines = []
    for s, t, v, ub, rel in O.soc_precision(table):
        if rel is None:
            lines.append(f"  注意：⟨{s}|H_SO|{t}⟩ 打印为 0 (ORCA 只打印两位小数)：真实值小于 {ub:.3f} cm⁻¹，"
                         "用它算的直接 ISC/RISC 只是上限或为零，请结合 Herzberg–Teller / 经 T2 的二阶耦合判断")
        else:
            lines.append(f"  注意：⟨{s}|H_SO|{t}⟩ = {v:.3g} cm⁻¹ 只比打印精度大几倍，舍入误差可达 ±{100 * rel:.0f}%"
                         "，速率误差约为其两倍")
    return lines


def cmd_orca_read(a):
    from . import orcaio as O
    written = None
    for path in a.files:
        print(f"== {path}")
        if path.lower().endswith(".hess") or path.lower().endswith((".fchk", ".fch")):
            h = O.hess_check(path)
            e = f"{h['energy_Eh']:.8f} Eh ({h['energy_source']})" if h["energy_Eh"] is not None else "无"
            print(f"  Hessian：{h['n_atoms']} 个原子，{h['n_modes']} 个振动模，虚频 {h['n_imag']} 个，"
                  f"最低频率 {h['lowest_cm']:.1f} cm⁻¹，ZPE = {h['ZPE_eV']:.4f} eV；能量 {e}")
            if h["n_imag"]:
                print("  注意：有虚频，结构不是极小点 (光谱与速率会把虚频当作实频，并给出警告)")
            if h["energy_Eh"] is None:
                print("  注意：没有能量；tadf / spectrum 需要用 --e-s1/--e-t1 或 --energies 给出绝热能量")
            print("  可直接用于 spectrum / tadf / tvcf 的 --s0/--s1/--t1 (与 fchk 等价)")
            continue
        text = open(path, encoding="utf-8", errors="ignore").read()
        try:
            r = O.read_excited(path)
        except ValueError:
            r = None
        if r:
            kind = "双杂化 (D) 校正后" if r["corrected"] else "TDA/TD-DFT"
            print(f"  激发能 ({kind})：S " + " ".join(f"{e:.3f}" for e in r["E_S"]) + " | T "
                  + " ".join(f"{e:.3f}" for e in r["E_T"]) + " eV")
            if r["corrected"]:
                base = [s.get("E_TDA_eV") for s in r["S"]], [s.get("E_TDA_eV") for s in r["T"]]
                if all(e is not None for e in base[0] + base[1]):
                    print("  未校正 TDA (按上面的态顺序)：S " + " ".join(f"{e:.3f}" for e in base[0]) + " | T "
                          + " ".join(f"{e:.3f}" for e in base[1]) + " eV")
            if r["S"] and r["T"]:
                print(f"  竖直 ΔE_ST = {1000 * (r['E_S'][0] - r['E_T'][0]):.0f} meV")
            if r["E0_Eh"] is not None:
                print(f"  基态总能量 E0 = {r['E0_Eh']:.8f} Eh")
                if r.get("E0_note") and not r["E0_note"].startswith("FINAL SINGLE POINT ENERGY"):
                    print("  说明：" + r["E0_note"])
            for w in r["warnings"]:
                print("  注意：" + w)
            if getattr(a, "out", "") and written is None and r["E_S"] and r["E_T"]:
                js = {f"E_S{k}": e for k, e in enumerate(r["E_S"][:3], 1)}
                js.update({f"E_T{k}": e for k, e in enumerate(r["E_T"][:3], 1)})
                js["dEST"] = r["E_S"][0] - r["E_T"][0]
                js["energy_kind"] = "vertical"
                js["source"] = "double-hybrid" if r["corrected"] else "TDA/TD-DFT"
                js["path"] = str(path)
                with open(a.out, "w", encoding="utf-8") as fh:
                    json.dump(js, fh, indent=1, ensure_ascii=False)
                written = a.out
                print(f"  竖直激发能已写入 {a.out} (tadf --energies)；绝热能量请用 dh-energies 组合三个构型")
        if "SOCME BETWEEN TRIPLETS AND SINGLETS" in text:
            t = O.read_soc_full(path)
            print("  SOC (各分量平方和开根号)：" + "，".join(f"⟨{s}|H_SO|{tt}⟩ {v:.3g}" for s, tt, v in O.soc_report(t))
                  + " cm⁻¹")
            for ln in _soc_precision_lines(t):
                print(ln)
        if not r and "SOCME" not in text:
            print("  没有识别到激发态或 SOC")


def cmd_orca_soc(a):
    from . import orcaio as O
    table = O.read_soc_full(a.output)
    rename = {}
    if a.map:
        from .statematch import read_map
        rename = read_map(a.map)
        ch = "，".join(f"{k}→{v}" for k, v in rename.items() if k != v)
        print(f"态标签按 {os.path.basename(a.map)} 改为参考计算的标签：" + (ch or "无变化"))
    en = None
    try:
        r = O.read_excited(a.output)
        en = {f"S{k}": e for k, e in enumerate(r["E_S"], 1)} | {f"T{k}": e for k, e in enumerate(r["E_T"], 1)}
    except ValueError:
        pass
    out = a.out or os.path.splitext(a.output)[0] + "_soc.csv"
    rows = O.write_soc_table(table, out, rename, en)
    print(f"{len(rows)} 个 ⟨S|H_SO|T⟩ (ORCA，分量 Z、X、Y 的实部与虚部；数值 = 平方和开根号)：")
    keys = {(s, t) for s, t, _ in rows}
    for s, t in (("S0", "T1"), ("S1", "T1"), ("S1", "T2"), ("S1", "T3"), ("S0", "T2")):
        if (s, t) in keys:
            v = next(rec["rss"] for ss, tt, rec in rows if (ss, tt) == (s, t))
            print(f"  ⟨{s}|H_SO|{t}⟩ = {v:.4g} cm⁻¹")
    for ln in _soc_precision_lines(table):
        print(ln)
    if en and "S1" in en and "T1" in en:
        print(f"  该结构下 S1 {en['S1']:.3f}，T1 {en['T1']:.3f}" + (f"，T2 {en['T2']:.3f}" if "T2" in en else "")
              + " eV")
    print(f"已写出 {out} (tadf --soc-file {out})")


def cmd_dh_energies(a):
    from . import dhenergies as DH
    if a.methods:
        from .cli_mrtadf import run_methods
        run_methods(a)
        return
    if not a.at_s0:
        from ._mrtadf_text import msg
        raise ValueError(msg("need_s0"))
    pts = {}
    for g, f in (("S0", a.at_s0), ("S1", a.at_s1), ("T1", a.at_t1)):
        if f:
            pts[g] = DH.read_point(f)
            p = pts[g]
            print(f"{g} 结构 ({os.path.basename(f)}，{p['source']})：E0 = {p['E0_Eh']:.8f} Eh；S "
                  + " ".join(f"{e:.3f}" for e in p["S"][:3]) + " | T " + " ".join(f"{e:.3f}" for e in p["T"][:3])
                  + " eV")
    zpe = None
    if a.zpe_s0 or a.zpe_s1 or a.zpe_t1:
        from .orcaio import zpe_from_hessian
        zpe = {}
        for g, f in (("S0", a.zpe_s0), ("S1", a.zpe_s1), ("T1", a.zpe_t1)):
            if f:
                z = zpe_from_hessian(f)
                zpe[g] = z["ZPE_eV"]
                print(f"ZPE({g}) = {z['ZPE_eV']:.4f} eV ({os.path.basename(f)}" +
                      (f"，{z['n_imag']} 个虚频未计入" if z["n_imag"] else "") + ")")
    res = DH.combine(pts, a.n_triplets, a.definition, zpe)
    geoms = [g for g in ("S0", "S1", "T1") if g in pts]
    print(f"绝热能量 (定义 {a.definition}"
          + ("：S1、T1 两个结构中 [E0(g) − E0(S0)] + ω(g) 的最低值" if a.definition == "B" else "：各态自己的极小点")
          + ")，括号内为 " + "/".join(geoms) + " 三个结构上的值：")
    for X in ("S1", "T1", "T2", "T3"):
        if f"E_{X}" in res:
            cmp_ = "/".join(f"{res[f'compare_{X}'][g]:.3f}" if res[f"compare_{X}"].get(g) is not None else "—"
                            for g in geoms)
            z = f"，E00 = {res[f'E00_{X}']:.3f}" if f"E00_{X}" in res else ""
            print(f"  {X} = {res[f'E_{X}']:.3f} eV (取自 {res['E_from'][X]} 结构)  ({cmp_}){z}")
    print(f"  ΔE_ST = {1000 * res['dEST']:.0f} meV" + (f"，含 ZPE {1000 * res['dEST_00']:.0f} meV" if "dEST_00" in res
                                                       else "") + f"；S0 结构上竖直 ΔE_ST "
          f"{1000 * res['dEST_vertical_S0']:.0f} meV")
    if res["dEST"] < 0:
        print("  倒置能隙 (S1 < T1)：tadf 会按细致平衡计算 (RISC 放热，ISC 吸热)，并输出倒置能隙诊断")
    for w in res["warnings"]:
        print("注意：" + w)
    from .cli_mrtadf import character_record, print_character
    ch = character_record(a, a.n_triplets) if a.definition == "B" and (a.at_s1 or a.at_t1) else None
    if ch:
        print_character(ch)
        res["character"] = ch["character"]
    out = DH.energies_json(res, a.write_zpe)
    if a.by_character:
        from ._mrtadf_text import msg
        from .dhmethods import energies_by_character
        if not ch or a.write_zpe:
            raise ValueError(msg("no_tracking"))
        out = {**energies_by_character(ch), "source": res["source"], "details": res}
        print(msg("ch_written"))
    if a.write_zpe:
        print("注意：energies.json 写入的是含 ZPE 的 E00；tadf 的关联函数自身已包含零点振动，速率计算请用默认的电子绝热能量")
    with open(a.out, "w", encoding="utf-8") as fh:
        json.dump(out, fh, indent=1, ensure_ascii=False)
    print(f"已写出 {a.out} (tadf --energies {a.out})")


def cmd_state_match(a):
    from . import statematch as SM
    res = SM.match(a.a_wfn, a.a_states, a.b_wfn, a.b_states, a.method, not a.no_align, a.min_overlap)
    print(f"A：{os.path.basename(a.a_wfn)}，B：{os.path.basename(a.b_wfn)}；方法 {a.method}；B 叠合到 A 后 RMSD "
          f"{res['rmsd_A']:.3f} Å；基函数约定校准偏差 {max(res['calibration']):.1e}")
    for m, lab in (("S", "单重态"), ("T", "三重态")):
        if m not in res["pairs"]:
            continue
        print(f"{lab}：A 的态 ↔ B 的态  重叠 (带符号)  能量 A/B (eV)  组成")
        for p in res["pairs"][m]:
            fl = ("  [弱]" if "weak" in p["flags"] else "") + ("  [混合]" if "mixed" in p["flags"] else "")
            comp = " + ".join(f"{v:+.2f}·{lab_}" for lab_, v in p["composition"])
            print(f"  {p['A']:>4s} ↔ {p['B']:<4s}  {p['overlap']:+.3f}   {p['E_A_eV']:.3f}/{p['E_B_eV']:.3f}   {comp}{fl}")
    for w in res["warnings"]:
        print("注意：" + w)
    if any("mixed" in p["flags"] for v in res["pairs"].values() for p in v):
        print("提示：[混合] 表示 A 的一个态分散在 B 的两个态上 (多共振 TADF 的三重态常见)，按主导组态配对不可靠；"
              "SOC 与能量应按上面的组成取加权，或在两结构之间加中间点逐步追踪")
    out = a.out or "state_match.json"
    SM.write_json(out, res)
    print(f"已写出 {out} (orca-soc --map {out} 可把 B 的 SOC 改为 A 的态标签)")
    if a.figure:
        f = _figure(res, os.path.splitext(out)[0] + ".png")
        if f:
            print(f"已写出 {f}")


def _figure(res, path):
    try:
        import matplotlib
        matplotlib.use("Agg")
        import matplotlib.pyplot as plt
        import numpy as np
    except Exception:  # noqa: BLE001
        return None
    ms = [m for m in ("S", "T") if f"O_{m}" in res]
    fig, axes = plt.subplots(1, len(ms), figsize=(4.2 * len(ms), 3.8), squeeze=False)
    for ax, m in zip(axes[0], ms):
        O = np.abs(np.array(res[f"O_{m}"]))
        la, lb = res[f"labels_{m}"]
        im = ax.imshow(O, vmin=0, vmax=1, cmap="Blues")
        ax.set_xticks(range(len(lb)), lb, fontsize=8)
        ax.set_yticks(range(len(la)), la, fontsize=8)
        ax.set_xlabel("B")
        ax.set_ylabel("A")
        for i in range(O.shape[0]):
            for j in range(O.shape[1]):
                if O[i, j] > 0.1:
                    ax.text(j, i, f"{O[i, j]:.2f}", ha="center", va="center", fontsize=7,
                            color="white" if O[i, j] > 0.6 else "black")
        fig.colorbar(im, ax=ax, shrink=0.8)
    fig.tight_layout()
    fig.savefig(path, dpi=150)
    plt.close(fig)
    return path


def add_parsers(sub):
    p = sub.add_parser("orca-read", help="Check ORCA files: excited states (TDA, double hybrid with the (D) "
                       "correction), ground-state energy, spin–orbit couplings, and .hess files for spectrum / tadf")
    p.add_argument("files", nargs="+", help="ORCA outputs and/or .hess files")
    p.add_argument("--out", default="", help="write the vertical energies of the first output as energies.json "
                   "(tadf --energies; adiabatic energies: dh-energies)")
    p.set_defaults(func=cmd_orca_read)

    p = sub.add_parser("orca-soc", help="ORCA DOSOC output → SOC table for tadf --soc-file (root-sum-square of the "
                       "components, components kept)")
    p.add_argument("output", help="ORCA output containing SOC matrix elements (TDA with DOSOC)")
    p.add_argument("--map", default="", help="state-match JSON: relabel the states of this calculation as those of "
                   "the reference calculation")
    p.add_argument("--out", default="", help="table to write (default <output>_soc.csv)")
    p.set_defaults(func=cmd_orca_soc)

    p = sub.add_parser("dh-energies", help="Adiabatic S1, T1, T2, T3 energies from single points at the S0, S1 and "
                       "T1 geometries (double hybrid TDA with (D), or any excited-state method) → energies.json")
    p.add_argument("--at-s0", default="", help="single point at the S0 geometry (ORCA / Gaussian output, or a "
                   "table 'E0 <Eh>', 'S1 <eV>', 'T1 <eV>')")
    p.add_argument("--at-s1", default="", help="single point at the S1 geometry")
    p.add_argument("--at-t1", default="", help="single point at the T1 geometry")
    p.add_argument("--definition", choices=["B", "A"], default="B", help="B: lowest value over the S1 and T1 "
                   "geometries; A: each state at its own minimum")
    p.add_argument("--zpe-s0", default="", help="Hessian of S0 (.hess, fchk or freq log) → zero-point energies")
    p.add_argument("--zpe-s1", default="", help="Hessian of S1")
    p.add_argument("--zpe-t1", default="", help="Hessian of T1")
    p.add_argument("--write-zpe", action="store_true", help="write E00 (with ZPE) as E_S1, E_T1 … (for comparison "
                   "with the 0–0 band; the rates need the electronic energies)")
    p.add_argument("--n-triplets", type=int, default=3, help="triplets to report (T1 … Tn)")
    p.add_argument("--methods", default="", help="several molecules and functionals at once: a CSV (columns molecule, "
                   "method, s0, s1, t1, optional basis, dest_calc / eV (tabulated ΔE_ST in place of outputs), dest_exp / eV, k_exp / s⁻¹, soc, series) or a folder of outputs named "
                   "molecule_S1geom_method; gives ΔE_ST per method, differences between methods, errors against "
                   "experiment and gaps that are inverted with some methods only").gui_kind = "file"
    p.add_argument("--reference", default="", help="with --methods: name of the high-level method in the table; the "
                   "vertical energies of the others are compared with it").gui_kind = "text"
    p.add_argument("--figure", action="store_true", help="with --methods: figures of calculated against measured ΔE_ST "
                   "and of the levels at the S1 and T1 geometries (first method solid, second dashed)")
    p.add_argument("--figure-note", default="", help="with --figure: line of text under the figure of calculated against "
                   "measured ΔE_ST, e.g. the source of the numbers")
    p.add_argument("--by-character", action="store_true", help="write the triplets followed by their character from the "
                   "S1 to the T1 geometry as E_T1, E_T2 … (default: by energy order at each geometry)")
    p.add_argument("--wfn-s1", default="", help="wavefunction (fchk or Molden file) of the single point at the S1 "
                   "geometry: triplets are followed by wavefunction overlaps instead of configurations")
    p.add_argument("--wfn-t1", default="", help="wavefunction of the single point at the T1 geometry")
    p.add_argument("--out", default="energies.json", help="energies.json to write; with --methods the prefix of the "
                   "outputs (default dh_methods)")
    p.set_defaults(func=cmd_dh_energies)

    p = sub.add_parser("state-match", help="Match excited states between two calculations (other geometry, program "
                       "or method) by wavefunction overlaps with signs: CIS-type determinant overlap, "
                       "transition-density overlap or NTO overlap")
    p.add_argument("--a-wfn", required=True, help="reference: Gaussian fchk or Molden file (ORCA: orca_2mkl name "
                   "-molden)")
    p.add_argument("--a-states", required=True, help="reference: Gaussian TD output or ORCA TDA output")
    p.add_argument("--b-wfn", required=True, help="second calculation: fchk or Molden file")
    p.add_argument("--b-states", required=True, help="second calculation: TD / TDA output")
    p.add_argument("--method", choices=["wf", "tden", "nto"], default="wf", help="wf: determinant overlap (signed); "
                   "tden: transition-density overlap (signed); nto: leading NTO pairs (unsigned)")
    p.add_argument("--min-overlap", type=float, default=0.5, help="pairs below this |overlap| are flagged weak")
    p.add_argument("--no-align", action="store_true", help="do not superimpose B on A (same orientation)")
    p.add_argument("--figure", action="store_true", help="heat map of |overlap|")
    p.add_argument("--out", default="", help="JSON to write (default state_match.json)")
    p.set_defaults(func=cmd_state_match)
