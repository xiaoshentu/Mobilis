"""Mobilis 功能检查 (不需要 Gaussian / ADF)：逐项运行新功能的真实命令，检查结果是否在合理范围内。

    python run_check.py              # 全部步骤，约 5–10 分钟
    python run_check.py --quick      # 跳过最慢的 MD 与外部轨迹两步
    python run_check.py --only 3,6   # 只运行这些步骤

输出在 output/ 中 (每一步一个 .log)；最后一行给出全部通过或失败的步骤。"""
import csv
import json
import os
import shutil
import subprocess
import sys
import time
from pathlib import Path

HERE = Path(__file__).resolve().parent
REPO = HERE.parents[1]
OUT = HERE / "output"
EX = REPO / "examples"
DATA = REPO / "tests" / "data"
CIF = DATA / "pentacene_RT.cif"
ENV = dict(os.environ, PYTHONPATH=str(REPO) + os.pathsep + os.environ.get("PYTHONPATH", ""),
           PYTHONIOENCODING="utf-8", MPLBACKEND="Agg", MOBILIS_LANG="zh")
sys.path.insert(0, str(REPO))


def mob(*args, log, timeout=1800):
    """python -m mobility_tool ...；输出写入 log，返回 (退出码, 输出)。"""
    cmd = [sys.executable, "-m", "mobility_tool", *map(str, args)]
    r = subprocess.run(cmd, cwd=OUT, env=ENV, capture_output=True, text=True, encoding="utf-8", errors="replace",
                       timeout=timeout)
    with open(OUT / log, "a", encoding="utf-8") as fh:
        fh.write("> python -m mobility_tool " + " ".join(map(str, args)) + "\n" + r.stdout + r.stderr + "\n")
    if r.returncode:
        raise AssertionError(f"命令失败 (退出码 {r.returncode})：{' '.join(map(str, args[:2]))}，见 output/{log}")
    return r.stdout


def need(cond, msg):
    if not cond:
        raise AssertionError(msg)


# ---------------------------------------------------------------------------------------------- steps
def s1_env():
    """环境：Python 版本、必需与可选的库、程序版本"""
    import importlib
    need(sys.version_info >= (3, 9), f"需要 Python ≥ 3.9，当前 {sys.version.split()[0]}")
    lines = [f"Python {sys.version.split()[0]}"]
    for m in ("numpy", "scipy", "matplotlib"):
        mod = importlib.import_module(m)
        lines.append(f"{m} {mod.__version__}")
    for m in ("tkinter", "numba", "MDAnalysis", "mdtraj", "plams"):
        try:
            importlib.import_module(m)
            lines.append(f"{m} 已安装")
        except Exception:
            lines.append(f"{m} 未安装 (可选)")
    v = mob("--version", log="1_env.log").strip()
    lines.append(v)
    import re as _re
    ver = tuple(int(x) for x in _re.findall(r"(\d+)\.(\d+)", v)[0])
    need(ver >= (1, 33), f"版本应为 1.33 或更高，得到 {v}")
    return "；".join(lines)


def s2_tunneling_tvcf():
    """TVCF 激发态速率与 TADF 动力学 (examples/tvcf_demo)"""
    d = EX / "tvcf_demo"
    mob("tadf", "--s0", d / "s0.fchk", "--s1", d / "s1.fchk", "--t1", d / "t1.fchk", "--fosc", "0.02", "--soc", "0.8",
        "--soc-t1s0", "0.3", "--temps", "300", "--out", "tadf.json", log="2_tvcf.log", timeout=1200)
    r = json.load(open(OUT / "tadf.json", encoding="utf-8"))["results"][0]
    # 参考值 (1.32.0–1.33.0，Linux 与 Windows 相同到 1e-6)：k_r 6.64e6 s⁻¹，k_ISC 4.43e6 s⁻¹，k_RISC 7.83e4 s⁻¹
    for k, ref in (("k_r_S1", 6.6417e6), ("k_ISC", 4.4287e6), ("k_RISC", 7.828e4)):
        need(abs(r[k] / ref - 1) < 0.01, f"{k} = {r[k]:.4g}，参考值 {ref:.4g}")
    need(abs(r["PLQY_total"] - 1) < 1e-3, "总量子产率应为 1 (演示模型没有非辐射通道)")
    return (f"k_r {r['k_r_S1']:.3g}，k_ISC {r['k_ISC']:.3g}，k_RISC {r['k_RISC']:.3g} s⁻¹；"
            f"τ_prompt {1e9 * r['tau_prompt_s']:.1f} ns，τ_delayed {1e6 * r['tau_delayed_s']:.1f} μs")


def s3_dp():
    """形变势能带迁移率 (examples/dp_demo)"""
    shutil.copy(EX / "pentacene.cif", OUT / "pentacene.cif")
    mob("dp-gen", "pentacene.cif", "--strains=-1,-0.5,0,0.5,1", "--axes", "a,b", "--format", "poscar", "--out",
        "dp/pentacene", log="3_dp.log")
    need(len(list((OUT / "dp").glob("*"))) >= 10, "dp-gen 没有写出应变晶胞")
    mob("dp", EX / "dp_demo" / "pentacene_strain_table.csv", "--cif", "pentacene.cif", "--mass", "1.5", "--temp", "300",
        "--out", "dp_results.csv", log="3_dp.log")
    rows = list(csv.DictReader(open(OUT / "dp_results.csv", encoding="utf-8-sig")))
    need(len(rows) == 4, "dp_results.csv 应有 4 行 (a、b 轴 × 空穴、电子)")
    # 演示表格按 C_a = 11 GPa、C_b = 16 GPa、E₁(空穴, a) = −1.1 eV 构造，拟合必须还原这些数
    a_h = next(r for r in rows if r["axis"] == "a" and r["carrier"] == "hole")
    b_h = next(r for r in rows if r["axis"] == "b" and r["carrier"] == "hole")
    need(abs(float(a_h["C"]) - 11.0) < 0.01 and abs(float(b_h["C"]) - 16.0) < 0.01, "弹性常数没有还原")
    need(abs(float(a_h["E1_eV"]) + 1.1) < 1e-3, "形变势没有还原")
    return (f"C_a {float(a_h['C']):.2f} GPa，E₁ {float(a_h['E1_eV']):.2f} eV，"
            f"μ_BS(a, 空穴) {float(a_h['mu_BS_given_mass']):.1f} cm²/Vs")


def s4_project():
    """项目文件：新建、检查 (每一步用真实参数解析)"""
    mob("project", "new", "pentacene.mobilis.json", "--template", "crystal", "--set", "cif=pentacene.cif",
        log="4_project.log")
    out = mob("project", "check", "pentacene.mobilis.json", log="4_project.log")
    return out.strip().splitlines()[-1] if out.strip() else "ok"


def s5_ceds_mc():
    """CEDS 局域 MC + EHT 耦合 → σ_V 与 TLT μ (并五苯)"""
    out = mob("ceds", "run", "--cif", CIF, "--source", "eht", "--temps", "300", "--samples", "300", "--out",
              "ceds_mc.csv", log="5_ceds_mc.log")
    rows = list(csv.DictReader(open(OUT / "ceds_mc.csv", encoding="utf-8-sig")))
    g1 = next(r for r in rows if r["group"] == "1" and r["carrier"] == "hole")
    s1 = float(g1["sigma_meV"])
    need(5.0 < s1 < 12.0, f"G1 空穴 σ_V = {s1:.2f} meV，应在 5–12 meV (300 K，EHT)")
    return f"G1 空穴 ⟨V⟩ {float(g1['V_mean_meV']):.1f} meV，σ_V {s1:.2f} meV"


def s6_md_and_traj():
    """全晶体刚体 MD → 写成 GROMACS 格式 → ceds traj 读回，σ_V 与直接分析一致"""
    import numpy as np
    from mobility_tool import exttraj
    from mobility_tool.ceds import CEDS, EHTSurface
    from mobility_tool.crystal import find_molecules, read_cif
    from mobility_tool.rigidmd import RigidCrystalMD, analyze_frames, run_temperature
    crys = read_cif(str(CIF))
    ce = CEDS(crys, find_molecules(crys), cutoff=4.0)
    md = RigidCrystalMD(ce.crys, ce.frames, (ce.sym, ce.Y), (4, 3, 2))
    fr = run_temperature(md, 300.0, dict(equil_ps=1.0, prod_ps=2.0, dt=5.0, every=4))
    # 写成 .gro (nm，3 位小数，带时间)，如同 GROMACS 的输出
    gro = OUT / "pentacene_300K_traj.gro"
    with open(gro, "w") as fh:
        for f in range(len(fr["c"])):
            X = md.atoms(fr["c"][f], fr["Q"][f]).reshape(-1, 3) / 10
            fh.write(f"pentacene MD t= {f * 0.02:.3f}\n{len(X):5d}\n")
            nat = len(md.sym)
            for a, x in enumerate(X):
                fh.write(f"{a // nat + 1:5d}{'PEN':<5s}{md.sym[a % nat] + str(a % nat + 1):>5s}{(a + 1) % 100000:5d}"
                         f"{x[0]:8.3f}{x[1]:8.3f}{x[2]:8.3f}\n")
            b = md.box / 10
            fh.write(" ".join(f"{v:10.5f}" for v in (b[0, 0], b[1, 1], b[2, 2], b[0, 1], b[0, 2], b[1, 0], b[1, 2],
                                                     b[2, 0], b[2, 1])) + "\n")
    out = mob("ceds", "traj", "--cif", CIF, "--source", "eht", "--traj", gro.name, "--temps", "300", "--out",
              "ceds_traj.csv", log="6_traj.log")
    need((OUT / "ceds_traj.csv").exists() and (OUT / "ceds_traj.png").exists(), "ceds traj 没有写出结果")
    # 同一条轨迹：刚体 MD 直接分析与经 .gro 读回的分析
    s_ = {m: EHTSurface(ce.sym, ce.Y, mirror=m) for m in (False, True)}
    surf = {p["gid"]: s_[bool(p.get("mirror"))] for p in ce.pairs if p["r_centroid"] < 7.0}
    ext = exttraj.ExternalCrystalMD(ce, str(gro))
    a = analyze_frames(ce, md, fr, surf, 300.0, n_real=4, static=False)
    b = analyze_frames(ce, ext, ext.frames, surf, 300.0, n_real=4, static=False)
    dev = max(abs(b["res"][g]["hole"]["std"] / a["res"][g]["hole"]["std"] - 1)
              for g in a["res"] if "hole" in a["res"][g] and not a["res"][g].get("weak"))
    need(dev < 0.03, f"σ_V 偏差 {100 * dev:.1f}% (应 < 3%)")
    need(ext.frames["core_rmsd"].mean() < 0.02, "刚性分子的核形变应接近 0")
    return f"{ext.n_frames} 帧；σ_V(空穴) 最大相对偏差 {100 * dev:.2f}%；μ_h 直接 {a['mu_hole']:.3g}，经 .gro {b['mu_hole']:.3g}"


def s7_gui():
    """图形界面冒烟测试 (不弹窗口)"""
    r = subprocess.run([sys.executable, str(REPO / "tests" / "smoke_gui.py")], cwd=REPO, env=ENV, capture_output=True,
                       text=True, encoding="utf-8", errors="replace", timeout=1800)
    (OUT / "7_gui.log").write_text(r.stdout + r.stderr, encoding="utf-8")
    need(r.returncode == 0, "smoke_gui 失败，见 output/7_gui.log")
    return "ok"


def s8_spectrum_multistate():
    """光谱与 FWHM、PySOC 格式的 SOC 与 T2 多态动力学 (examples/tvcf_demo)"""
    d = EX / "tvcf_demo"
    mob("spectrum", "--s0", d / "s0.fchk", "--s1", d / "s1.fchk", "--t1", d / "t1.fchk", "--temps", "300",
        "--broaden", "30", "--out", "spec", log="8_spectrum.log", timeout=1200)
    js = json.load(open(OUT / "spec_summary.json", encoding="utf-8"))[0]
    fl = js["fluorescence"]
    need(abs(fl["peak_nm"] - 435) < 2 and 25 < fl["fwhm_meV"] < 40, f"荧光峰 {fl['peak_nm']:.1f} nm、FWHM {fl['fwhm_meV']:.0f} meV")
    (OUT / "soc.csv").write_text("S0,T1,0.3,0,0,0\nS1,T1,0.8,0,0,0\nS1,T2,3.0,0,0,0\n", encoding="utf-8")
    mob("tadf", "--s0", d / "s0.fchk", "--s1", d / "s1.fchk", "--t1", d / "t1.fchk", "--fosc", "0.02",
        "--soc-file", "soc.csv", "--e-t2", "2.94", "--temps", "300", "--out", "tadf_t2.json", log="8_spectrum.log",
        timeout=1200)
    ms = json.load(open(OUT / "tadf_t2.json", encoding="utf-8"))["results"][0]["multistate"]
    need(0.1 < ms["RISC_share"]["T2"] < 0.4, f"T2 的 RISC 份额 {ms['RISC_share']['T2']:.2f}")
    return (f"荧光峰 {fl['peak_nm']:.1f} nm，FWHM {fl['fwhm_nm']:.1f} nm；T2 在 RISC 中占 "
            f"{100 * ms['RISC_share']['T2']:.0f}%，按实验方法提取 k_RISC {ms['k_RISC_app']:.2e} s⁻¹")


STEPS = [s1_env, s2_tunneling_tvcf, s3_dp, s4_project, s5_ceds_mc, s6_md_and_traj, s7_gui, s8_spectrum_multistate]
SLOW = {6, 7}


def main():
    if hasattr(sys.stdout, "reconfigure"):
        sys.stdout.reconfigure(errors="replace")
    only = None
    if "--only" in sys.argv:
        only = {int(x) for x in sys.argv[sys.argv.index("--only") + 1].split(",")}
    quick = "--quick" in sys.argv
    if OUT.exists() and only is None:
        shutil.rmtree(OUT)
    OUT.mkdir(exist_ok=True)
    bad = []
    for k, f in enumerate(STEPS, 1):
        if (only and k not in only) or (quick and k in SLOW):
            continue
        t0 = time.time()
        print(f"[{k}] {f.__doc__} …", flush=True)
        try:
            msg = f()
            print(f"    通过 ({time.time() - t0:.0f} s)：{msg}", flush=True)
        except Exception as e:
            bad.append(k)
            print(f"    失败 ({time.time() - t0:.0f} s)：{e}", flush=True)
    print("全部通过" if not bad else f"失败的步骤：{', '.join(map(str, bad))} (日志在 output/ 中)")
    sys.exit(1 if bad else 0)


if __name__ == "__main__":
    main()
