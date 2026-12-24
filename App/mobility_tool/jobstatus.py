"""State of a set of Gaussian / ORCA jobs (batch1-gen / batch2-gen layout or any folder of inputs).

For every input (.gjf / .com for Gaussian, .inp for ORCA) the output with the same name (.out or .log) is read:
    done        all sections ended normally (opt+freq counts as two terminations per section)
    imag        done, but the last frequency calculation has imaginary frequencies
    error       error termination; the reason is taken from the messages before it
    running     incomplete and written to within the last minutes (default 30)
    stopped     incomplete and not written to for longer (killed, power cut, closed window)
    pending     no output yet
merge_outputs copies finished outputs (and their fchk) from the copy of the job folder on another computer.
"""
import glob
import os
import re
import shutil
import time

# Gaussian: (text in the output, reason); checked in this order on the last part of the output
G_REASONS = (
    ("galloc: could not allocate memory", "内存不足 (%mem 超过可用内存)"),
    ("could not allocate memory", "内存不足 (%mem 超过可用内存)"),
    ("Erroneous write", "临时文件写入失败 (临时盘已满)"),
    ("Erroneous read", "临时文件读取失败 (临时盘已满或文件损坏)"),
    ("Number of steps exceeded", "优化步数用完 (未收敛)"),
    ("Convergence failure -- run terminated", "SCF 不收敛"),
    ("FormBX had a problem", "优化内坐标出错 (近线性键角；可用 opt=cartesian)"),
    ("Bend failed for angle", "优化内坐标出错 (近线性键角；可用 opt=cartesian)"),
    ("Linear angle in Tors", "优化内坐标出错 (近线性键角；可用 opt=cartesian)"),
    ("Small interatomic distances", "原子距离过近 (结构有误)"),
    ("Problem with the distance matrix", "原子距离过近 (结构有误)"),
    ("The combination of multiplicity", "电荷与多重度不匹配"),
    ("End of file in ZSymb", "输入格式错误 (坐标后缺空行)"),
    ("End of file reading", "输入格式错误 (文件不完整或缺空行)"),
    ("Wanted an integer", "输入格式错误"),
    ("QPErr --- A syntax error", "关键词语法错误"),
    ("Inaccurate quadrature in CalDSu", "积分格点不准 (可加 int=ultrafine)"),
    ("Error opening the checkpoint file", "找不到 chk 文件 (检查 %oldchk / geom=check)"),
    ("Error: could not find", "找不到所需文件"),
)
G_LINKS = {"l9999": "优化步数用完 (未收敛)", "l502": "SCF 不收敛", "l101": "输入错误", "l103": "优化内坐标出错",
           "l301": "基组或原子错误", "l914": "TD 计算出错", "l1": "启动失败 (检查 %mem、%chk 路径)",
           "l202": "结构有误", "l401": "初猜出错 (检查 guess=read 的 chk)"}
O_REASONS = (
    ("SCF NOT CONVERGED", "SCF 不收敛"),
    ("Not enough memory", "内存不足 (%maxcore 过大)"),
    ("Error  (ORCA_MDCI): Not enough memory", "内存不足 (%maxcore 过大)"),
    ("Insufficient memory", "内存不足 (%maxcore 过大)"),
    ("mpirun", "MPI 并行出错 (检查 MS-MPI / OpenMPI 与 %pal)"),
    ("ORTE", "MPI 并行出错 (检查 MS-MPI / OpenMPI 与 %pal)"),
    ("UNRECOGNIZED OR DUPLICATED KEYWORD", "关键词错误"),
    ("INPUT ERROR", "输入错误"),
    ("No space left on device", "临时盘已满"),
)
STATES = ("done", "imag", "error", "running", "stopped", "pending")


def _route_sections(gjf):
    t = open(gjf, encoding="utf-8", errors="ignore").read().replace("\r", "")
    out = []
    for sec in re.split(r"(?im)^\s*--link1--\s*$", t):
        route, inroute = [], False
        for line in sec.split("\n"):
            s = line.strip()
            if s.startswith("#"):
                inroute = True
            elif inroute and not s:
                break
            if inroute:
                route.append(s.lower())
        if route:
            out.append(" ".join(route))
    return out or [""]


def expected_terminations(gjf):
    n = 0
    for r in _route_sections(gjf):
        opt = re.search(r"(?<![a-z])opt(?![a-z])", r) is not None
        freq = re.search(r"(?<![a-z])freq", r) is not None
        n += 2 if (opt and freq) else 1
    return n


def _elapsed(text, orca=False):
    if orca:
        m = re.findall(r"TOTAL RUN TIME:\s*(\d+) days (\d+) hours (\d+) minutes (\d+) seconds", text)
        return sum(int(d) * 86400 + int(h) * 3600 + int(mi) * 60 + int(s) for d, h, mi, s in m) or None
    m = re.findall(r"Elapsed time:\s*(\d+) days\s+(\d+) hours\s+(\d+) minutes\s+([\d.]+) seconds", text)
    return sum(int(d) * 86400 + int(h) * 3600 + int(mi) * 60 + float(s) for d, h, mi, s in m) or None


def _imaginary(text):
    """Number of imaginary frequencies of the last frequency calculation (None without one)."""
    k = text.rfind("Harmonic frequencies (cm**-1)")
    if k < 0:
        return None
    end = text.find("- Thermochemistry -", k)
    block = text[k:end if end > 0 else None]
    vals = [float(v) for line in re.findall(r"Frequencies --(.*)", block) for v in line.split()]
    return sum(v < 0 for v in vals)


_PLATFORM = {"EM64W": "Windows", "ES64L": "Linux", "EM64L": "Linux", "AM64L": "Linux"}


def gaussian_version(text):
    """'G16 A.03' (and the platform when known) from a Gaussian output or a formatted checkpoint; None if absent."""
    m = re.search(r"Gaussian Version\s+C\s+N=\s*\d+\s*\n\s*(\w+?)-G(\d\d)Rev([A-Z]\.\d\d)", text)
    if m:
        return f"G{m.group(2)} {m.group(3)}" + (f" ({_PLATFORM[m.group(1)]})" if m.group(1) in _PLATFORM else "")
    m = re.search(r"Gaussian (\d\d):\s+(\w+?)-G\d\dRev([A-Z]\.\d\d)", text[:20000])
    if m:
        return f"G{m.group(1)} {m.group(3)}" + (f" ({_PLATFORM[m.group(2)]})" if m.group(2) in _PLATFORM else "")
    m = re.search(r"Gaussian (\d\d), Revision ([A-Z]\.\d\d)", text[:20000])
    return f"G{m.group(1)} {m.group(2)}" if m else None


def orca_version(text):
    m = re.search(r"Program Version (\d+\.\d+\.\d+)", text[:30000])
    return f"ORCA {m.group(1)}" if m else None


def file_version(path):
    """Program version of an output (.log / .out) or .fchk; None when it cannot be read."""
    if not path or not os.path.exists(path):
        return None
    text = open(path, encoding="utf-8", errors="ignore").read()
    return orca_version(text) or gaussian_version(text)


def _base(v):
    """'G16 C.01 (Linux)' → 'G16 C.01' (the platform does not change the results)."""
    return v.split(" (")[0] if v else v


def _reason(tail, table):
    for key, why in table:
        if key in tail:
            return why
    return None


def gaussian_state(gjf, now=None, running_min=30.0):
    stem = os.path.splitext(gjf)[0]
    out = next((stem + e for e in (".out", ".log") if os.path.exists(stem + e)), None)
    r = {"job": os.path.basename(stem), "program": "Gaussian", "input": gjf, "output": out, "detail": "",
         "fchk": os.path.exists(stem + ".fchk"), "expected": expected_terminations(gjf)}
    if out is None:
        r["state"] = "pending"
        return r
    text = open(out, encoding="utf-8", errors="ignore").read()
    r["version"] = gaussian_version(text)
    r["normal"] = text.count("Normal termination of Gaussian")
    r["elapsed_s"] = _elapsed(text)
    tail = text[-6000:]
    if "Error termination" in text:
        r["state"] = "error"
        why = _reason(tail, G_REASONS)
        if not why:
            m = re.findall(r"Error termination via Lnk1e in \S*?(l\d+)\.exe", text)
            why = G_LINKS.get(m[-1], f"出错于 {m[-1]}") if m else "未知原因"
        r["detail"] = why
        return r
    if r["normal"] >= r["expected"]:
        n = _imaginary(text)
        r["imaginary"] = n
        r["state"] = "imag" if n else "done"
        if n:
            r["detail"] = f"{n} 个虚频"
        return r
    age = ((now or time.time()) - os.path.getmtime(out)) / 60.0
    r["state"] = "running" if age < running_min else "stopped"
    steps = re.findall(r"Step number\s+(\d+)", text)
    parts = [f"{r['normal']}/{r['expected']} 段已完成"]
    if steps:
        parts.append(f"优化第 {steps[-1]} 步")
    if "Harmonic frequencies" not in text and r["normal"] >= 1 and r["expected"] >= 2:
        parts.append("正在算频率")
    if r["state"] == "stopped":
        parts.append(f"{age / 60:.1f} h 未更新")
    r["detail"] = "，".join(parts)
    return r


def orca_state(inp, now=None, running_min=30.0):
    stem = os.path.splitext(inp)[0]
    out = next((stem + e for e in (".out", ".log") if os.path.exists(stem + e)), None)
    r = {"job": os.path.basename(stem), "program": "ORCA", "input": inp, "output": out, "detail": "", "fchk": False}
    if out is None:
        r["state"] = "pending"
        return r
    text = open(out, encoding="utf-8", errors="ignore").read()
    r["version"] = orca_version(text)
    r["elapsed_s"] = _elapsed(text, orca=True)
    if "ORCA TERMINATED NORMALLY" in text:
        r["state"] = "done"
        return r
    tail = text[-8000:]
    if "error termination" in tail.lower() or "aborting the run" in tail.lower() or "ABORTING" in tail:
        r["state"] = "error"
        r["detail"] = _reason(tail, O_REASONS) or "未知原因"
        m = re.findall(r"ORCA finished by error termination in (\S+)", tail)
        if m:
            r["detail"] += f" ({m[-1]})"
        return r
    age = ((now or time.time()) - os.path.getmtime(out)) / 60.0
    r["state"] = "running" if age < running_min else "stopped"
    r["detail"] = f"{age / 60:.1f} h 未更新" if r["state"] == "stopped" else ""
    return r


def _inputs(folder):
    fs = []
    for ext in ("*.gjf", "*.com", "*.inp"):
        fs += glob.glob(os.path.join(folder, ext))
    return sorted(fs)


def scan(root, now=None, running_min=30.0):
    """{group: [job records]}; a group is a molecule folder (or '.' for inputs directly in root)."""
    groups = {}
    folders = [root] + sorted(os.path.join(root, d) for d in os.listdir(root)
                              if os.path.isdir(os.path.join(root, d)) and not d.startswith((".", "scratch")))
    for f in folders:
        recs = []
        for inp in _inputs(f):
            fn = orca_state if inp.endswith(".inp") else gaussian_state
            recs.append(fn(inp, now, running_min))
        if recs:
            groups["." if f == root else os.path.basename(f)] = recs
    return groups


def _step(job):
    m = re.search(r"_(\d\d)_", job)
    return m.group(1) if m else None


def next_steps(groups):
    """Hints per molecule from the batch layout (NAME_01_S0_optfreq … NAME_21_…)."""
    hints = []
    for g, recs in groups.items():
        by = {_step(r["job"]): r for r in recs if r["program"] == "Gaussian" and _step(r["job"])}
        ok = lambda s: s in by and by[s]["state"] == "done"  # noqa: E731
        for r in recs:
            if r["program"] == "Gaussian" and r["state"] == "done" and r["expected"] >= 2 and not r["fchk"]:
                hints.append((g, f"formchk {r['job']}.chk {r['job']}.fchk"))
        first = [s for s in ("01", "02", "03") if s in by]
        if first and all(ok(s) for s in first) and len(first) == 3 and "06" not in by:
            hints.append((g, "第一批已完成 → mobilis batch2-gen (生成 06–16)"))
        for r in recs:
            if r["state"] == "imag":
                hints.append((g, f"{r['job']}：{r['detail']}，沿虚频方向扰动结构后重新优化"))
            elif r["state"] == "error":
                hints.append((g, f"{r['job']}：{r['detail']}"))
            elif r["state"] == "stopped":
                hints.append((g, f"{r['job']}：已中断 ({r['detail']})，重新提交 (opt 可从 chk 续算：opt=restart)"))
        vs = {}
        for r in recs:
            if r["program"] == "Gaussian" and r.get("version") and r["state"] in ("done", "imag", "running", "stopped"):
                vs.setdefault(_base(r["version"]), []).append(_step(r["job"]) or r["job"])
        if len(vs) > 1:
            hints.append((g, "Gaussian 版本混用：" + "；".join(f"{v}：{'、'.join(sorted(j))}" for v, j in sorted(vs.items()))
                          + "。同一分子的 S0/S1/T1 (01–03) 最好用同一版本；论文方法中注明各结果所用的版本"))
        orca = [r for r in recs if r["program"] == "ORCA"]
        if orca and all(r["state"] == "done" for r in orca) and all(
                r["state"] == "done" for r in recs if r["program"] == "Gaussian"):
            hints.append((g, "全部完成 → 可进行汇总分析"))
    return hints


def summary(groups):
    c = {s: 0 for s in STATES}
    for recs in groups.values():
        for r in recs:
            c[r["state"]] += 1
    return c


def _fmt_time(s):
    if not s:
        return ""
    return f"{s / 3600:.1f} h" if s < 86400 * 2 else f"{s / 86400:.1f} d"


LABEL = {"done": "完成", "imag": "有虚频", "error": "出错", "running": "运行中", "stopped": "中断", "pending": "未开始"}


def table(groups):
    lines = []
    for g, recs in groups.items():
        lines.append(f"[{g}]")
        for r in recs:
            extra = "" if r["program"] == "ORCA" or r["state"] != "done" or r["expected"] < 2 or r["fchk"] else " (缺 fchk)"
            lines.append(f"  {r['job']:<40s} {LABEL[r['state']]:<5s} {_fmt_time(r.get('elapsed_s')):>8s}  "
                         f"{(r.get('version') or ''):<18s} {r['detail']}{extra}".rstrip())
    return "\n".join(lines)


def write_csv(groups, path):
    with open(path, "w", encoding="utf-8-sig") as fh:
        fh.write("group,job,program,version,state,detail,elapsed_h,fchk\n")
        for g, recs in groups.items():
            for r in recs:
                h = f"{r['elapsed_s'] / 3600:.2f}" if r.get("elapsed_s") else ""
                fh.write(f"{g},{r['job']},{r['program']},{r.get('version') or ''},{r['state']},\"{r['detail']}\",{h},"
                         f"{int(r['fchk'])}\n")
    return path


def merge_outputs(src, dst, dry=False):
    """Copy outputs of another computer's copy of the job folder into dst when they are more complete.
    Only .out / .log and the .fchk of the same job are copied; inputs and chk files are left alone."""
    copied, skipped = [], []
    for dirpath, _, files in os.walk(src):
        rel = os.path.relpath(dirpath, src)
        for f in files:
            stem, ext = os.path.splitext(f)
            if ext.lower() not in (".out", ".log"):
                continue
            s = os.path.join(dirpath, f)
            ddir = os.path.normpath(os.path.join(dst, rel))
            d = os.path.join(ddir, f)
            rs = _rank_with_input(s, ddir, stem)
            rd = _rank_with_input(d, ddir, stem) if os.path.exists(d) else 0
            if rs <= rd or rs < 2:
                if rs >= 2 or os.path.exists(d):
                    skipped.append(os.path.join(rel, f))
                continue
            copied.append(os.path.join(rel, f))
            if not dry:
                os.makedirs(ddir, exist_ok=True)
                shutil.copy2(s, d)
                fch = os.path.join(dirpath, stem + ".fchk")
                if os.path.exists(fch):
                    shutil.copy2(fch, os.path.join(ddir, stem + ".fchk"))
    return copied, skipped


def _rank_with_input(out, inp_dir, stem):
    """_rank, with the input looked up in the destination folder (the source copy may lack it)."""
    if not os.path.exists(out):
        return 0
    inp = next((os.path.join(inp_dir, stem + e) for e in (".gjf", ".com", ".inp")
                if os.path.exists(os.path.join(inp_dir, stem + e))), None)
    t = open(out, encoding="utf-8", errors="ignore").read()
    if "ORCA TERMINATED NORMALLY" in t:
        return 3
    if "Normal termination of Gaussian" in t:
        need = expected_terminations(inp) if inp and not inp.endswith(".inp") else (2 if "Harmonic frequencies" in t
                                                                                     else 1)
        if t.count("Normal termination of Gaussian") >= need:
            return 2 if _imaginary(t) else 3
    return 1
