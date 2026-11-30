"""Second batch of Gaussian / ORCA jobs from the first (batch2-gen).

Batch 1 (one folder per molecule): NAME_01_S0_optfreq, NAME_02_S1_optfreq, NAME_03_T1_optfreq,
NAME_04_cation_optfreq, NAME_05_anion_optfreq (gjf, and on the server their chk / fchk).
Batch 2, written next to them (same functional, basis, dispersion, %nprocshared, %mem as job 01; %oldchk + geom=check):
    06_S1geom_soc   TD(50-50, 10 states) at the S1 minimum, 6d 10f gfinput, %rwf kept → PySOC (S1–Tn SOC, ISC)
    07_T1geom_soc   the same at the T1 minimum (T1–S1, T2–S1 SOC for RISC; T2, T3 energies)
    08_cation_at_S0, 09_anion_at_S0, 10_S0_at_cation, 11_S0_at_anion   four-point λ_h, λ_e
    12_polar        polarizability at the S0 minimum (polar site energies, Thole)
    13_S1_nac.inp   ORCA TDDFT S1–S0 NACME at the S1 minimum (G16 A.03 has no TD NAC) — written once the S1 fchk
                    exists (run batch2-gen again on the server after batch 1)
plus run_pysoc.bat (PySOC on 06 / 07, then deletes the rwf) and README_batch2.md. run_g16_windows.bat of batch 1
runs the new gjf (it skips finished jobs).
"""
import os
import re

import numpy as np

STEPS = ("01_S0_optfreq", "02_S1_optfreq", "03_T1_optfreq", "04_cation_optfreq", "05_anion_optfreq")
BOHR = 0.529177210903
Z2EL = {1: "H", 5: "B", 6: "C", 7: "N", 8: "O", 9: "F", 14: "Si", 15: "P", 16: "S", 17: "Cl", 35: "Br", 53: "I"}


def read_gjf(path):
    L = open(path, encoding="utf-8", errors="ignore").read().replace("\r", "").split("\n")
    link = [x for x in L if x.startswith("%")]
    r = next(i for i, x in enumerate(L) if x.strip().startswith("#"))
    route = []
    while L[r].strip():
        route.append(L[r].strip())
        r += 1
    route = " ".join(route)
    cm = L[r + 3].split()
    return {"link0": link, "route": route, "charge": int(cm[0]), "mult": int(cm[1])}


def method_of(route):
    """functional/basis and the dispersion keyword of a route."""
    toks = route.replace("#p", " ").replace("#P", " ").replace("#", " ").split()
    mb = next((t for t in toks if "/" in t and not t.lower().startswith(("iop", "opt", "td", "scrf"))), "b3lyp/6-31g(d)")
    em = next((t for t in toks if t.lower().startswith(("em=", "empiricaldispersion"))), "")
    scrf = next((t for t in toks if t.lower().startswith("scrf")), "")
    iop = " ".join(t for t in toks if t.lower().startswith("iop(3/107") or t.lower().startswith("iop(3/108"))
    em = " ".join(x for x in (em, iop) if x)            # tuned ω (IOp 3/107, 3/108) travels with the method
    return mb, em, scrf


def orca_options(route):
    """ORCA counterparts of a Gaussian route: CPCM(solvent) and the range-separation parameter of a tuned ω."""
    low = route.lower()
    kw, blocks = "", []
    m = re.search(r"solvent\s*=\s*([a-z0-9,\-]+)", low)
    if "scrf" in low:
        kw = f" CPCM({m.group(1) if m else 'water'})"
    m = re.search(r"iop\(3/107=(\d{5})\d{5}", low)
    if m:
        w = int(m.group(1)) / 1e4
        blocks = [f"# tuned omega = {w:.4f} bohr^-1 (Gaussian IOp 3/107, 3/108); check that ORCA prints this value",
                  "%method", f"  RangeSepMu {w:.4f}", "end"]
    return kw, blocks


def _gjf(path, link0, route, title, charge, mult):
    with open(path, "w", newline="\r\n") as fh:
        fh.write("\n".join(link0 + [route, "", title, "", f"{charge} {mult}", "", ""]))


def molecule(folder, name=None, nstates=10, overwrite=False, only=None):
    """Write batch-2 inputs for one molecule folder. Returns the list of written / skipped files and notes."""
    name = name or os.path.basename(os.path.normpath(folder))
    g1 = os.path.join(folder, f"{name}_{STEPS[0]}.gjf")
    if not os.path.exists(g1):
        raise FileNotFoundError(g1)
    s0 = read_gjf(g1)
    mb, em, scrf = method_of(s0["route"])
    lvl = " ".join(x for x in (mb, em, scrf) if x)
    res = [x for x in s0["link0"] if x.lower().startswith(("%nproc", "%mem"))]
    q0, m0 = s0["charge"], s0["mult"]
    jobs = [
        ("06_S1geom_soc", STEPS[1], f"#p td(50-50,nstates={nstates}) {lvl} nosymm 6d 10f gfinput geom=check guess=read",
         q0, m0, True, "SOC at the S1 minimum (PySOC)"),
        ("07_T1geom_soc", STEPS[2], f"#p td(50-50,nstates={nstates}) {lvl} nosymm 6d 10f gfinput geom=check guess=read",
         q0, m0, True, "SOC at the T1 minimum (PySOC)"),
        ("08_cation_at_S0", STEPS[0], f"#p {lvl} geom=check", q0 + 1, 2, False, "four-point: cation at the S0 geometry"),
        ("09_anion_at_S0", STEPS[0], f"#p {lvl} geom=check", q0 - 1, 2, False, "four-point: anion at the S0 geometry"),
        ("10_S0_at_cation", STEPS[3], f"#p {lvl} geom=check", q0, m0, False, "four-point: neutral at the cation geometry"),
        ("11_S0_at_anion", STEPS[4], f"#p {lvl} geom=check", q0, m0, False, "four-point: neutral at the anion geometry"),
        ("12_polar", STEPS[0], f"#p polar {lvl} geom=check guess=read", q0, m0, False, "polarizability at S0"),
    ]
    out = {"written": [], "skipped": [], "notes": []}
    for tag, src, route, q, m, rwf, title in jobs:
        if only and tag[:2] not in only:
            continue
        fn = os.path.join(folder, f"{name}_{tag}.gjf")
        if os.path.exists(fn) and not overwrite:
            out["skipped"].append(os.path.basename(fn))
            continue
        link = [f"%oldchk={name}_{src}.chk", f"%chk={name}_{tag}.chk"] + (
            [f"%rwf={name}_{tag}.rwf"] if rwf else []) + res
        _gjf(fn, link, route, f"{name} {tag}: {title}", q, m)
        out["written"].append(os.path.basename(fn))
    fchk = os.path.join(folder, f"{name}_{STEPS[1]}.fchk")
    if not os.path.exists(fchk):
        for ext in (".out", ".log"):                    # a finished freq output works as well (archive entry)
            p = os.path.join(folder, f"{name}_{STEPS[1]}{ext}")
            if os.path.exists(p) and "Normal termination" in open(p, encoding="utf-8", errors="ignore").read()[-3000:]:
                fchk = p
                break
    if only and "13" not in only:
        pass
    elif os.path.exists(fchk):
        out["written"].append(os.path.basename(write_orca_nac(fchk, os.path.join(folder, f"{name}_13_S1_nac.inp"),
                                                            mb, res, q0, m0, s0["route"])))
    else:
        out["notes"].append(f"{name}: 没有 {name}_{STEPS[1]} 的 fchk 或正常结束的输出，ORCA NAC 输入在第一批结束后再运行 "
                            "batch2-gen 生成")
    for tag, step, what in (("15_S1geom_soc_orca", STEPS[1], "S1"), ("16_T1geom_soc_orca", STEPS[2], "T1")):
        if only and tag[:2] not in only:
            continue
        src = _finished(folder, name, step)
        fn = os.path.join(folder, f"{name}_{tag}.inp")
        if src is None:
            out["notes"].append(f"{name}: 没有 {name}_{step} 的 fchk 或正常结束的输出，{tag} 稍后生成")
        elif os.path.exists(fn) and not overwrite:
            out["skipped"].append(os.path.basename(fn))
        else:
            write_orca_soc(src, fn, mb, res, q0, m0, s0["route"], title=f"{name}: SOC at the {what} minimum")
            out["written"].append(os.path.basename(fn))
    return out


def write_site_charges(folder, name=None, overwrite=False):
    """CHELPG charges of S0, S1, T1, cation and anion at the S0 minimum (gas phase, geom=check from 01) for the film
    site energies (film-sites): 17–21."""
    name = name or os.path.basename(os.path.normpath(folder))
    g1 = os.path.join(folder, f"{name}_{STEPS[0]}.gjf")
    if not os.path.exists(g1):
        raise FileNotFoundError(g1)
    s0 = read_gjf(g1)
    mb, em, _ = method_of(s0["route"])                  # charges for an explicit environment: no PCM
    lvl = " ".join(x for x in (mb, em) if x)
    res = [x for x in s0["link0"] if x.lower().startswith(("%nproc", "%mem"))]
    q0, m0 = s0["charge"], s0["mult"]
    jobs = [("17_S0_chelpg", f"#p {lvl} geom=check guess=read pop=chelpg", q0, m0, "S0 CHELPG charges"),
            ("18_S1_chelpg", f"#p td(nstates=5,root=1) {lvl} geom=check guess=read density=current pop=chelpg", q0, m0,
             "S1 (relaxed density) CHELPG charges at the S0 minimum"),
            ("19_T1_chelpg", f"#p td(triplets,nstates=5,root=1) {lvl} geom=check guess=read density=current "
                             "pop=chelpg", q0, m0, "T1 (relaxed density) CHELPG charges at the S0 minimum"),
            ("20_cation_chelpg", f"#p {lvl} geom=check pop=chelpg", q0 + 1, 2, "cation CHELPG charges at the S0 minimum"),
            ("21_anion_chelpg", f"#p {lvl} geom=check pop=chelpg", q0 - 1, 2, "anion CHELPG charges at the S0 minimum")]
    out = {"written": [], "skipped": []}
    for tag, route, q, m, title in jobs:
        fn = os.path.join(folder, f"{name}_{tag}.gjf")
        if os.path.exists(fn) and not overwrite:
            out["skipped"].append(os.path.basename(fn))
            continue
        _gjf(fn, [f"%oldchk={name}_{STEPS[0]}.chk", f"%chk={name}_{tag}.chk"] + res, route, f"{name} {tag}: {title}",
             q, m)
        out["written"].append(os.path.basename(fn))
    return out


def _finished(folder, name, step):
    p = os.path.join(folder, f"{name}_{step}.fchk")
    if os.path.exists(p):
        return p
    for ext in (".out", ".log"):
        p = os.path.join(folder, f"{name}_{step}{ext}")
        if os.path.exists(p) and "Normal termination" in open(p, encoding="utf-8", errors="ignore").read()[-3000:]:
            return p
    return None


def fchk_geometry(path):
    if path.lower().endswith((".out", ".log")):
        from .gaussian_io import read_log_hessian
        d = read_log_hessian(path)
        return d["symbols"], d["coords"]
    from .gaussian_io import read_fchk
    d = read_fchk(path)
    Z = d["Atomic numbers"]
    X = np.array(d["Current cartesian coordinates"]).reshape(-1, 3) * BOHR
    return [Z2EL.get(int(z), str(z)) for z in Z], X


def orca_functional(func):
    """Gaussian functional → ORCA keywords with dispersion. ωB97X-D has no exact ORCA counterpart: wB97X-D3
    (same family, own D3 dispersion) is the closest."""
    f = func.lower().lstrip("r")
    return {"b3lyp": "B3LYP D3BJ", "pbe1pbe": "PBE0 D3BJ", "pbe0": "PBE0 D3BJ", "wb97xd": "wB97X-D3",
            "cam-b3lyp": "CAM-B3LYP D3BJ", "m062x": "M062X D3ZERO"}.get(f, func.upper() + " D3BJ")


def _orca_head(mb, res, route=""):
    func, basis = mb.split("/", 1)
    func = orca_functional(func)
    nproc = next((int(re.sub(r"\D", "", x)) for x in res if x.lower().startswith("%nproc")), 8)
    mem = next((x.split("=", 1)[1] for x in res if x.lower().startswith("%mem")), "32GB")
    gb = float(re.sub(r"[^\d.]", "", mem)) * (1 / 1024 if "mb" in mem.lower() else 1)
    maxcore = int(gb * 1024 * 0.75 / nproc)
    kw, blocks = orca_options(route)
    return [f"! {func} {basis.upper()} TightSCF{kw}", f"%pal nprocs {nproc} end", f"%maxcore {maxcore}"] + blocks


def write_orca_soc(fchk, path, mb, res, charge=0, mult=1, route="", nroots=10, title=""):
    """ORCA TDDFT with spin–orbit coupling (DOSOC): S–T SOC matrix elements at the geometry of the fchk."""
    syms, X = fchk_geometry(fchk)
    L = ([f"# {title}"] if title else []) + _orca_head(mb, res, route) + [
        "%tddft", f"  nroots {nroots}", "  dosoc true", "end", f"* xyz {charge} {mult}"]
    L += [f"  {s:2s} {x:14.8f} {y:14.8f} {z:14.8f}" for s, (x, y, z) in zip(syms, X)]
    L.append("*")
    with open(path, "w", newline="\r\n") as fh:
        fh.write("\n".join(L) + "\n")
    return path


def write_orca_nac(fchk, path, mb, res, charge=0, mult=1, route=""):
    """ORCA (≥ 5) TDDFT S1–S0 NACME at the S1 minimum (geometry from the fchk)."""
    syms, X = fchk_geometry(fchk)
    L = _orca_head(mb, res, route) + [
         "%tddft", "  nroots 5", "  iroot 1", "  nacme true", "  etf true", "end", f"* xyz {charge} {mult}"]
    L += [f"  {s:2s} {x:14.8f} {y:14.8f} {z:14.8f}" for s, (x, y, z) in zip(syms, X)]
    L.append("*")
    with open(path, "w", newline="\r\n") as fh:
        fh.write("\n".join(L) + "\n")
    return path


PYSOC_BAT = r"""@echo off
setlocal enabledelayedexpansion
rem ===== PySOC：从 06 (S1 结构)、07 (T1 结构) 的 TD 输出计算 S–T 旋轨耦合，算完删除 rwf =====
rem 安装: pip install pysoc ；若 pysoc 不在 PATH 中，请修改 PYSOC
if not defined PYSOC set PYSOC=pysoc
cd /d %~dp0
for /d %%M in (*) do (
    for %%J in (06_S1geom_soc 07_T1geom_soc) do (
        set N=%%M\%%M_%%J
        if exist "!N!.out" (
            find /c "Normal termination" "!N!.out" >nul && (
                if not exist "!N!_soc.csv" (
                    echo ---- PySOC !N! ----
                    pushd "%%M"
                    %PYSOC% "%%M_%%J.out" -c > "%%M_%%J_soc.csv" && if exist "%%M_%%J.rwf" del "%%M_%%J.rwf"
                    popd
                )
            )
        )
    )
)
echo 结束：每个分子得到 *_06_S1geom_soc_soc.csv 和 *_07_T1geom_soc_soc.csv，给 tadf --soc-file 使用
pause
"""

README = """# 第二批计算 (第一批全部正常结束、formchk 完成之后)

在每个分子文件夹中新增 (与第一批同一泛函 / 基组 / 色散；核数与内存取自 01，可用 set_resources.bat 统一修改)：

| 作业 | 来源 chk | 用途 |
|---|---|---|
| 06_S1geom_soc | 02 (S1) | TD(50-50)，保留 rwf → PySOC：S1–T1/T2/T3 SOC (k_ISC) |
| 07_T1geom_soc | 03 (T1) | 同上，T1 结构：T1/T2–S1 SOC (k_RISC)，T2、T3 能量 |
| 08_cation_at_S0 / 09_anion_at_S0 | 01 | 四点法：离子在中性结构上的能量 |
| 10_S0_at_cation / 11_S0_at_anion | 04 / 05 | 四点法：中性在离子结构上的能量 |
| 12_polar | 01 | 极化率 (极化位点能) |
| 13_S1_nac.inp | 02 的 fchk | ORCA TDDFT S1–S0 NACME (k_IC)；G16 A.03 不能算 TD NAC |

运行：
1. `run_g16_windows.bat` (第一批的脚本，自动跳过已完成的作业) 计算 06–12；06、07 的 rwf 很大，需要足够的磁盘。
2. `run_pysoc.bat`：对 06、07 运行 PySOC，生成 *_soc.csv，随后删除 rwf。
3. ORCA：`orca NAME_13_S1_nac.inp > NAME_13_S1_nac.out` (ORCA 5/6；需要 S1 fchk，所以第一批结束后在服务器上再运行
   `python -m mobility_tool batch2-gen <文件夹>` 生成这个输入)。
4. 力场：用 01 的 fchk —— Multiwfn 计算 RESP 电荷，Sobtop 生成 itp，然后 `md-setup`。

之后：
```
python -m mobility_tool tadf --s0 NAME_01_S0_optfreq.fchk --s1 NAME_02_S1_optfreq.fchk --t1 NAME_03_T1_optfreq.fchk ^
    --soc-file NAME_07_T1geom_soc_soc.csv --nac NAME_13_S1_nac.out
python -m mobility_tool optoel --cif NAME.cif --s0 ... --s1 ... --t1 ... --cation NAME_04_cation_optfreq.fchk ^
    --anion NAME_05_anion_optfreq.fchk --out NAME_optoel.json
python -m mobility_tool series *_optoel.json --out series
```
"""


def generate(root, molecules=None, nstates=10, overwrite=False, only=None):
    """All molecule folders of a batch-1 directory (folders that contain NAME_01_S0_optfreq.gjf)."""
    names = molecules or sorted(d for d in os.listdir(root) if os.path.isfile(
        os.path.join(root, d, f"{d}_{STEPS[0]}.gjf")))
    if not names:
        raise ValueError(f"{root}: no molecule folder with NAME/NAME_{STEPS[0]}.gjf")
    rep = {}
    for n in names:
        rep[n] = molecule(os.path.join(root, n), n, nstates, overwrite, only)
    with open(os.path.join(root, "run_pysoc.bat"), "wb") as fh:
        fh.write(PYSOC_BAT.replace("\n", "\r\n").encode("gbk"))
    with open(os.path.join(root, "README_batch2.md"), "w", encoding="utf-8") as fh:
        fh.write(README)
    return rep
