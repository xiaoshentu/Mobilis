"""One emitter from its batch folder to a summary: rates, lifetimes, PLQY, emission band, with uncertainty intervals
and the comparison with experiment.

The folder has the batch1-gen / batch2-gen layout (NAME_01_S0_optfreq …). What is found decides the level of the
energies:
    steom   ORCA STEOM at the S1 minimum (…S1geom_steom.out) + the TD(50-50) job 06 at the same geometry →
            STEOM-corrected adiabatic S1, T1, T2, T3 (hl-energies); f(S1) from STEOM
    exp     measured S1 / T1 (77 K onsets, --levels); T2 = S1 + (T2 − S1) of the vertical TD energies of 06 (or
            --t2-gap) — a placeholder until STEOM is done
    td      the adiabatic TD-DFT energies of the fchk files (ΔE_ST of MR emitters is much too large: only a check)
SOC from the ORCA job 15 (S1 geometry, DOSOC) when it has finished, otherwise --soc 'S1T1=…,S1T2=…,T1S0=…';
NAC from job 13 when present. tadf (TVCF rates, multistate kinetics, Monte-Carlo uncertainty) and spectrum are run
as sub-commands; their logs are kept next to the report.
"""
import glob
import json
import os
import re
import subprocess
import sys


EXP_KEYS = {  # key in the measured values → (label, unit of the file, factor to SI)
    "k_r": ("k_r", "s⁻¹", 1.0), "k_ISC": ("k_ISC", "s⁻¹", 1.0), "k_RISC": ("k_RISC", "s⁻¹", 1.0),
    "tau_p_ns": ("τ_p", "ns", 1e-9), "tau_d_us": ("τ_d", "μs", 1e-6), "PLQY": ("PLQY", "", 1.0),
    "peak_nm": ("峰位", "nm", 1.0), "fwhm_nm": ("FWHM", "nm", 1.0), "fwhm_meV": ("FWHM", "meV", 1.0),
}
UNC_KEY = {"k_ISC": "k_ISC_app", "k_RISC": "k_RISC_app", "tau_p_ns": "tau_prompt_s", "tau_d_us": "tau_delayed_s",
           "PLQY": "PLQY_total"}


def _done_orca(path):
    return path if path and os.path.exists(path) and "ORCA TERMINATED NORMALLY" in open(
        path, encoding="utf-8", errors="ignore").read()[-5000:] else None


def _out(stem):
    return next((stem + e for e in (".out", ".log") if os.path.exists(stem + e)), None)


def _glob1(folder, pattern):
    fs = sorted(glob.glob(os.path.join(folder, pattern)))
    return fs[0] if fs else None


def discover(folder, name=None):
    folder = os.path.abspath(folder)
    name = name or os.path.basename(folder.rstrip("/\\"))
    p = lambda tag: os.path.join(folder, f"{name}_{tag}")  # noqa: E731
    f = {"name": name, "folder": folder}
    for key, tag in (("s0", "01_S0_optfreq"), ("s1", "02_S1_optfreq"), ("t1", "03_T1_optfreq")):
        f[key] = p(tag) + ".fchk" if os.path.exists(p(tag) + ".fchk") else None
        f[key + "_out"] = _out(p(tag))
    for key, tag in (("dft06", "06_S1geom_soc"), ("dft07", "07_T1geom_soc")):
        o = _out(p(tag))
        f[key] = o if o and "Normal termination" in open(o, encoding="utf-8", errors="ignore").read()[-3000:] else None
    for g in ("S0", "S1", "T1"):
        f[f"steom_{g}"] = _done_orca(_glob1(folder, f"*{g}geom_steom.out") or _glob1(folder, f"*{g}geom_steom.log"))
    f["soc15"] = _done_orca(_out(p("15_S1geom_soc_orca")) or _glob1(folder, "*S1geom_soc_orca.out"))
    f["soc16"] = _done_orca(_out(p("16_T1geom_soc_orca")))
    f["nac13"] = _done_orca(_out(p("13_S1_nac")))
    return f


def gaussian_s1(out):
    """(E_vert / eV, f) of the last 'Excited State 1' of a Gaussian output (the S1 minimum of an opt job)."""
    t = open(out, encoding="utf-8", errors="ignore").read()
    m = re.findall(r"Excited State\s+1:\s+\S+\s+([\d.]+) eV\s+[\d.]+ nm\s+f=([\d.]+)", t)
    return (float(m[-1][0]), float(m[-1][1])) if m else None


def vertical_gap(out, upper="T2", lower="S1"):
    from .hlenergy import read_states
    st = read_states(out)
    get = lambda s: st[s[0]][int(s[1:]) - 1] if len(st[s[0]]) >= int(s[1:]) else None  # noqa: E731
    a, b = get(upper), get(lower)
    return None if a is None or b is None else a - b


def parse_pairs(text):
    out = {}
    for it in re.split(r"[,;\s]+", (text or "").strip()):
        if it:
            k, v = it.split("=", 1)
            out[k.strip()] = float(v)
    return out


def plan(f, mode="auto", levels=None, t2_gap=None, soc=None, fosc=None, e_vert=None):
    """Arguments of tadf and spectrum and a description of the sources. Raises ValueError when something is missing."""
    for k in ("s0", "s1", "t1"):
        if not f[k]:
            raise ValueError(f"{f['name']}: 缺少 {k.upper()} 的 fchk ({f['name']}_0{'123'['s0 s1 t1'.split().index(k)]}…)")
    src = {}
    levels = levels or {}
    if mode == "auto":
        mode = "steom" if f["steom_S1"] and f["dft06"] else ("exp" if "S1" in levels and "T1" in levels else "td")
    tadf, spec, energies = [], [], None
    if mode == "steom":
        if not (f["steom_S1"] and f["dft06"]):
            raise ValueError(f"{f['name']}: STEOM 模式需要已完成的 S1 构型 STEOM 与 06 (TD 50-50) 输出")
        from .hlenergy import composite
        from .tvcf import Pair
        e1 = Pair.from_fchk(f["s1"], f["s0"]).dE_fchk
        e3 = Pair.from_fchk(f["t1"], f["s0"]).dE_fchk
        energies = composite(f["dft06"], f["steom_S1"], e1, e3, 3)
        src["energies"] = f"STEOM (S1 构型) 校正的 TD-DFT 绝热能：{os.path.basename(f['steom_S1'])}"
    elif mode == "exp":
        if "S1" not in levels or "T1" not in levels:
            raise ValueError("exp 模式需要 --levels S1=…,T1=…")
        energies = {"E_S1": levels["S1"], "E_T1": levels["T1"]}
        gap = levels.get("T2")
        if gap is not None:
            energies["E_T2"] = gap
            src["T2"] = "给定"
        else:
            g = t2_gap if t2_gap is not None else (vertical_gap(f["dft06"]) if f["dft06"] else None)
            if g is not None:
                energies["E_T2"] = levels["S1"] + g
                src["T2"] = (f"S1 + {1000 * g:+.0f} meV (" + ("--t2-gap" if t2_gap is not None else
                                                            f"06 的垂直 T2 − S1，{os.path.basename(f['dft06'])}") + ")")
        src["energies"] = "实验 S1 / T1 (临时，待 STEOM)"
    else:
        src["energies"] = "TD-DFT 绝热能 (fchk)；MR 分子的 ΔE_ST 明显偏大，只作检查"
    if energies:
        energies["dEST"] = energies["E_S1"] - energies["E_T1"]
        tadf += ["--e-s1", f"{energies['E_S1']:.4f}", "--e-t1", f"{energies['E_T1']:.4f}"]
        spec += ["--e-s1", f"{energies['E_S1']:.4f}", "--e-t1", f"{energies['E_T1']:.4f}"]
        for n in (2, 3):
            if f"E_T{n}" in energies:
                tadf += [f"--e-t{n}", f"{energies[f'E_T{n}']:.4f}"]
    # oscillator strength
    if fosc is not None:
        tadf += ["--fosc", str(fosc)] + (["--e-vert", str(e_vert)] if e_vert else [])
        src["fosc"] = "给定"
    elif mode == "steom":
        from .hlenergy import read_oscillators
        osc = read_oscillators(f["steom_S1"]).get(1)
        if osc:
            tadf += ["--fosc", f"{osc[1]:.6f}", "--e-vert", f"{osc[0]:.4f}"]
            src["fosc"] = f"STEOM S1 (S1 构型)：f = {osc[1]:.4f}，{osc[0]:.3f} eV"
    if "--fosc" not in tadf and f["s1_out"]:
        r = gaussian_s1(f["s1_out"])
        if r:
            tadf += ["--fosc", f"{r[1]:.4f}", "--e-vert", f"{r[0]:.4f}"]
            src["fosc"] = f"TD-DFT S1 (S1 构型)：f = {r[1]:.4f}，{r[0]:.3f} eV"
    if "--fosc" not in tadf:
        raise ValueError(f"{f['name']}: 没有振子强度 (STEOM、02 的输出或 --fosc)")
    # spin–orbit coupling
    if f["soc15"]:
        tadf += ["--soc-file", f["soc15"]]
        src["soc"] = f"ORCA SOC (S1 构型)：{os.path.basename(f['soc15'])}"
    elif soc:
        m = {"S1T1": "--soc", "S1T2": "--soc-t2", "S1T3": "--soc-t3", "T1S0": "--soc-t1s0", "S0T1": "--soc-t1s0"}
        for k, v in soc.items():
            if k.upper() not in m:
                raise ValueError(f"--soc：未知的 {k} (可用 S1T1、S1T2、S1T3、T1S0)")
            tadf += [m[k.upper()], str(v)]
        src["soc"] = "给定：" + ", ".join(f"{k} {v}" for k, v in soc.items()) + " cm⁻¹"
    else:
        raise ValueError(f"{f['name']}: 没有 SOC (ORCA 作业 15 未完成)：用 --soc S1T1=…,S1T2=… 给出")
    if f["nac13"]:
        tadf += ["--nac", f["nac13"]]
        src["nac"] = os.path.basename(f["nac13"])
    return {"mode": mode, "tadf": tadf, "spectrum": spec, "energies": energies, "sources": src}


def _run(argv, log, cwd):
    env = dict(os.environ, PYTHONIOENCODING="utf-8")
    pkg = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
    env["PYTHONPATH"] = pkg + (os.pathsep + env["PYTHONPATH"] if env.get("PYTHONPATH") else "")
    r = subprocess.run([sys.executable, "-m", "mobility_tool"] + argv, cwd=cwd, env=env, capture_output=True,
                       text=True, encoding="utf-8", errors="replace")
    with open(log, "w", encoding="utf-8") as fh:
        fh.write("# mobilis " + " ".join(argv) + "\n" + r.stdout + r.stderr)
    if r.returncode != 0:
        tail = (r.stderr or r.stdout).strip().splitlines()[-3:]
        raise RuntimeError(f"mobilis {argv[0]} 失败 ({log})：" + " | ".join(tail))
    return r.stdout


def calc_values(tadf_res, spec_res):
    ms = dict(tadf_res.get("multistate") or {})
    dz = tadf_res.get("disorder")
    if dz:                                              # the ensemble of the film replaces the single molecule
        ms.update({k: dz[k] for k in ("k_r_app", "k_ISC_app", "k_RISC_app", "tau_prompt_s", "tau_delayed_s",
                                      "PLQY_total") if dz.get(k) is not None})
    fl = (spec_res or {}).get("fluorescence", {})
    return {"k_r": ms.get("k_r_app") or tadf_res.get("k_r_S1"),
            "k_ISC": ms.get("k_ISC_app") or tadf_res.get("k_ISC"),
            "k_RISC": ms.get("k_RISC_app") or tadf_res.get("k_RISC"),
            "tau_p_ns": (ms.get("tau_prompt_s") or tadf_res.get("tau_prompt_s") or 0) / 1e-9 or None,
            "tau_d_us": (ms.get("tau_delayed_s") or tadf_res.get("tau_delayed_s") or 0) / 1e-6 or None,
            "PLQY": ms.get("PLQY_total", tadf_res.get("PLQY_total")),
            "peak_nm": fl.get("peak_nm"), "fwhm_nm": fl.get("fwhm_nm"), "fwhm_meV": fl.get("fwhm_meV")}


def intervals(tadf_res):
    dz = tadf_res.get("disorder")
    if dz and dz.get("k_RISC_app_range"):              # with disorder: the spread from the analysis of the decay
        k = [x for x in dz["k_RISC_app_range"] + [dz.get("k_RISC_app")] if x]
        t = [x for x in (dz["tau_delayed_amp_s"], dz["tau_delayed_int_s"], dz.get("tau_delayed_s")) if x]
        return {"k_RISC": (min(k), max(k)), "tau_d_us": (min(t) * 1e6, max(t) * 1e6)}
    u = tadf_res.get("uncertainty")
    if not u:
        return {}
    pc = u.get("percentiles", [2.5, 16, 50, 84, 97.5])
    i16, i84 = pc.index(16), pc.index(84)
    out = {}
    for k, uk in UNC_KEY.items():
        if uk in u:
            sc = {"tau_d_us": 1e6, "tau_p_ns": 1e9}.get(k, 1.0)
            out[k] = (u[uk][i16] * sc, u[uk][i84] * sc)
    return out


def compare(calc, exp, iv):
    import math
    rows = []
    for k, (lab, unit, _) in EXP_KEYS.items():
        c, e = calc.get(k), exp.get(k)
        if c is None and e is None:
            continue
        r = {"key": k, "label": lab, "unit": unit, "calc": c, "exp": e, "interval": iv.get(k)}
        if c and e and k not in ("peak_nm", "fwhm_nm", "fwhm_meV", "PLQY") and c > 0 and e > 0:
            r["log10_ratio"] = math.log10(c / e)
        elif c is not None and e:
            r["ratio"] = c / e
        rows.append(r)
    return rows


def _fmt(v, k):
    if v is None:
        return "–"
    if k in ("peak_nm", "fwhm_nm", "fwhm_meV"):
        return f"{v:.0f}"
    if k == "PLQY":
        return f"{v:.2f}"
    if k in ("tau_p_ns", "tau_d_us"):
        return f"{v:.3g}"
    return f"{v:.2e}"


def markdown(rep):
    L = [f"# {rep['name']}：发光动力学汇总", "", f"能级来源：**{rep['mode']}** — {rep['sources'].get('energies', '')}"]
    for k in ("T2", "fosc", "soc", "nac", "disorder", "env"):
        if k in rep["sources"]:
            L.append(f"- {k}：{rep['sources'][k]}")
    en = rep.get("energies") or {}
    if en:
        L.append("- 绝热能 / eV：" + "，".join(f"{k[2:]} {v:.3f}" for k, v in en.items() if k.startswith("E_"))
                 + f"；ΔE_ST {1000 * en['dEST']:.0f} meV")
    if rep.get("versions"):
        L.append("- 程序版本：" + "，".join(f"{k} {v}" for k, v in rep["versions"].items()))
    if rep.get("version_warning"):
        L.append(f"- **注意**：{rep['version_warning']}")
    if rep["mode"] != "steom":
        L.append("- **临时结果**：能隙不是 STEOM 的值，k_RISC / τ_d 只表示数量级与趋势。")
    if "disorder" in rep["sources"]:
        L.append("- 速率与寿命取薄膜系综的瞬态 (按实验方法分析)；k_RISC、τ_d 的区间来自延迟衰减的非单指数性 (分析窗口)。")
    L += ["", "| 量 | 计算 | 68% 区间 | 实验 | 计算 / 实验 |", "|---|---|---|---|---|"]
    for r in rep["comparison"]:
        u = f" {r['unit']}" if r["unit"] else ""
        iv = f"{_fmt(r['interval'][0], r['key'])}–{_fmt(r['interval'][1], r['key'])}" if r.get("interval") else ""
        ratio = (f"10^{r['log10_ratio']:+.2f}" if "log10_ratio" in r else
                 (f"{r['ratio']:.2f}" if "ratio" in r else ""))
        L.append(f"| {r['label']}{u} | {_fmt(r['calc'], r['key'])} | {iv} | {_fmt(r['exp'], r['key'])} | {ratio} |")
    share = rep.get("RISC_share")
    if share:
        L += ["", "RISC 通量：" + "，".join(f"{k} {100 * v:.0f}%" for k, v in share.items())]
    return "\n".join(L) + "\n"


def figure(rep, out):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    rows = [r for r in rep["comparison"] if "log10_ratio" in r]
    if not rows:
        return None
    fig, ax = plt.subplots(figsize=(4.2, 2.8))
    x = range(len(rows))
    y = [r["log10_ratio"] for r in rows]
    lo, hi = [], []
    for r in rows:
        if r.get("interval") and r["exp"]:
            import math
            lo.append(r["log10_ratio"] - math.log10(r["interval"][0] / r["exp"]))
            hi.append(math.log10(r["interval"][1] / r["exp"]) - r["log10_ratio"])
        else:
            lo.append(0)
            hi.append(0)
    ax.axhspan(-0.5, 0.5, color="0.92", zorder=0)
    ax.axhline(0, color="0.5", lw=0.8)
    ax.errorbar(list(x), y, yerr=[[max(v, 0) for v in lo], [max(v, 0) for v in hi]], fmt="o", color="#C8423B",
                capsize=3)
    ax.set_xticks(list(x))
    ax.set_xticklabels([r["label"] for r in rows])
    ax.set_ylabel("log$_{10}$(calc / exp)")
    ax.set_title(f"{rep['name']} ({rep['mode']})", fontsize=9)
    for s in ("top", "right"):
        ax.spines[s].set_visible(False)
    fig.tight_layout()
    fig.savefig(out, dpi=300, facecolor="white")
    plt.close(fig)
    return out


def versions(f):
    """Program version of every result used: {label: 'G16 A.03 (Windows)' / 'ORCA 6.1.1'}."""
    from .jobstatus import file_version
    lab = {"s0": "S0", "s1": "S1", "t1": "T1", "dft06": "06", "dft07": "07", "steom_S0": "STEOM S0",
           "steom_S1": "STEOM S1", "steom_T1": "STEOM T1", "soc15": "SOC 15", "soc16": "SOC 16", "nac13": "NAC 13"}
    out = {}
    for k, l_ in lab.items():
        v = file_version(f.get(k)) or (file_version(f.get(k + "_out")) if k in ("s0", "s1", "t1") else None)
        if v:
            out[l_] = v
    return out


def version_warning(vs):
    """Text when S0 / S1 / T1 (the vibronic calculation combines them) come from different Gaussian revisions."""
    core = {k: v.split(" (")[0] for k, v in vs.items() if k in ("S0", "S1", "T1")}
    if len(set(core.values())) > 1:
        return ("S0/S1/T1 来自不同的 Gaussian 版本 (" + "，".join(f"{k} {v}" for k, v in core.items())
                + ")：同一分子的三个结构最好用同一版本重算，至少在方法中注明")
    return None


def run(folder, name=None, mode="auto", levels=None, t2_gap=None, soc=None, fosc=None, e_vert=None, exp=None,
        temps="300", unc_gap=None, unc_soc=0.3, unc_tn=0.05, samples=200, broaden=None, exp_temp=None, out=None,
        extra_tadf=(), disorder=None, disorder_res=None, t2_shift="none", env_cage=None, env_modes=None,
        env_below=200.0, vib_model="full"):
    """vib_model: "full" (rectilinear Duschinsky, Cartesian displacements) or "mr" (curvilinear displacements and no
    Duschinsky rotation: the model that reproduces the PTZBN1–3 line widths)."""
    f = discover(folder, name)
    pl = plan(f, mode, levels, t2_gap, soc, fosc, e_vert)
    env_args = []
    if vib_model not in ("full", "mr"):
        raise ValueError("vib_model: full / mr")
    vib_args = ["--curvilinear", "--duschinsky", "none"] if vib_model == "mr" else []
    pl["sources"]["vib"] = ("振动模型：内坐标位移，无 Duschinsky 旋转 (按最大重叠配对模)" if vib_model == "mr"
                            else "振动模型：笛卡尔位移 + Duschinsky 旋转")
    if env_modes:
        env_args = ["--env-modes", os.path.abspath(env_modes)]
        pl["sources"]["env"] = f"环境束缚低频模：{os.path.basename(env_modes)} (MD)"
    elif env_cage is not None:
        env_args = ["--env-cage", str(env_cage), "--env-below", str(env_below)]
        pl["sources"]["env"] = f"环境束缚低频模：均匀笼 ω_env {env_cage:g} cm⁻¹ (S0 中低于 {env_below:g} cm⁻¹ 的模)"
    if disorder:
        from . import disorder as DS
        center = pl["mode"] == "exp"                      # measured levels already include the mean film shift
        sh = DS.load(disorder, 2000, disorder_res, t2_shift, center)
        extra_tadf = list(extra_tadf) + ["--disorder", disorder, "--t2-shift", t2_shift] + (
            ["--disorder-res", disorder_res] if disorder_res else []) + (["--disorder-center"] if center else [])
        if broaden is None:
            broaden = 2.3548 * 1000 * float(sh[:, 0].std())
        pl["sources"]["disorder"] = (f"{disorder}：σ(S1) {1000 * sh[:, 0].std():.0f}、σ(T1) {1000 * sh[:, 1].std():.0f}、"
                                     f"σ(T2) {1000 * sh[:, 2].std():.0f} meV" + ("，只取涨落" if center else "，含平均位移")
                                     + f"；光谱非均匀展宽 FWHM {broaden:.0f} meV")
    out = os.path.abspath(out or os.path.join(f["folder"], f"{f['name']}_report"))
    d = os.path.dirname(os.path.abspath(out))
    os.makedirs(d, exist_ok=True)
    if unc_gap is None:
        unc_gap = {"steom": 0.05, "exp": 0.03, "td": 0.1}[pl["mode"]]
    tj = out + "_tadf.json"
    targs = ["tadf", "--s0", f["s0"], "--s1", f["s1"], "--t1", f["t1"]] + pl["tadf"] + [
        "--temps", temps, "--unc-gap", str(unc_gap), "--unc-soc", str(unc_soc), "--unc-tn", str(unc_tn),
        "--unc-samples", str(samples), "--out", tj] + list(extra_tadf) + env_args + vib_args
    if exp_temp:
        targs += ["--exp-temp", exp_temp]
    _run(targs, out + "_tadf.log", d)
    sargs = ["spectrum", "--s0", f["s0"], "--s1", f["s1"], "--t1", f["t1"]] + pl["spectrum"] + env_args + vib_args + [
        "--temps", temps.split(",")[-1], "--out", out + "_spectrum"]
    if broaden:
        sargs += ["--broaden", str(broaden)]
    _run(sargs, out + "_spectrum.log", d)
    td = json.load(open(tj, encoding="utf-8"))
    res = min(td["results"], key=lambda r: abs(r.get("T_K", r.get("T", 300)) - 300))
    sp = json.load(open(out + "_spectrum_summary.json", encoding="utf-8"))
    spr = min(sp, key=lambda r: abs(r["T"] - 300))
    calc = calc_values(res, spr)
    rep = {"name": f["name"], "mode": pl["mode"], "sources": pl["sources"], "energies": pl["energies"],
           "calc": calc, "exp": exp or {}, "uncertainty": {"gap_eV": unc_gap, "soc_rel": unc_soc, "tn_eV": unc_tn,
                                                          "samples": samples},
           "RISC_share": (res.get("multistate") or {}).get("RISC_share"),
           "files": {k: v for k, v in f.items() if k not in ("name", "folder") and v},
           "versions": versions(f)}
    rep["version_warning"] = version_warning(rep["versions"])
    rep["comparison"] = compare(calc, exp or {}, intervals(res))
    with open(out + ".json", "w", encoding="utf-8") as fh:
        json.dump(rep, fh, ensure_ascii=False, indent=1)
    with open(out + ".md", "w", encoding="utf-8") as fh:
        fh.write(markdown(rep))
    rep["figure"] = figure(rep, out + ".png")
    rep["out"] = out
    return rep


def read_exp(text_or_path):
    """'k_r=5.49e7,k_ISC=1.52e8,…' or a file with key=value / key,value lines."""
    if not text_or_path:
        return {}
    t = open(text_or_path, encoding="utf-8").read() if os.path.exists(text_or_path) else text_or_path
    out = {}
    for it in re.split(r"[\n;]+|,(?=\s*[A-Za-z])", t):
        it = it.strip()
        if not it or it.startswith("#"):
            continue
        k, v = re.split(r"\s*[=,:]\s*", it, maxsplit=1)
        if k not in EXP_KEYS:
            raise ValueError(f"实验值：未知的 {k} (可用 {', '.join(EXP_KEYS)})")
        out[k] = float(v)
    return out

