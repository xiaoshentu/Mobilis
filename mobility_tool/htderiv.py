"""Herzberg–Teller derivatives by finite differences along normal modes.

    write_jobs(fchk, outdir, kind)   displaced geometries ±δ along selected normal modes of the state in `fchk`
                                     (Gaussian inputs, a run script and manifest.json)
    read_jobs(outdir)                transition dipoles (Gaussian TD) or SOC (PySOC / ORCA / table) of every job →
                                     dμ/dQ (a.u.) or dSOC/dQ (cm⁻¹) per √amu·a0, in the tables read by tvcf / tadf

Displacements are dimensionless: ΔQ_k = δ √(ħ/ω_k), so every mode is displaced by the same fraction of its
zero-point amplitude (δ = 1 by default: Gaussian prints transition dipoles and excitation energies with 4 decimals),
capped so that no atom moves by more than 0.10 Å.

Phase: the TD-DFT states of each calculation carry an arbitrary sign. The transition dipole of a displaced geometry is
aligned with the reference dipole (sign of the dot product). For the SOC only |⟨S|H_SO|T⟩|² enters the rate, so the
derivative is taken from it: with V(Q) ≈ V0 + g Q per mode, (|V+|² − |V−|²)/4δ = V0·g and
(|V+|² + |V−|² − 2|V0|²)/2δ² = |g|²; the table gives g = sign(V0·g) |g|. This keeps the diagonal Herzberg–Teller
strength of every mode exactly; cross terms between modes assume parallel derivative vectors.
"""
import json
import math
import os
import re

import numpy as np

from .decomposition import normal_modes
from .gaussian_io import BOHR2ANG, read_fchk_hessian

AMU_ME = 1822.888486209
AU_CM = 219474.6313705
KB_CM = 0.6950348            # cm⁻¹ per K
MAX_SHIFT_ANG = 0.10

ROUTES = {
    "dipole": "#p td(nstates=3) b3lyp/6-31g(d) em=gd3bj nosymm",
    "soc": "#p td(50-50,nstates=10) b3lyp/6-31g(d) em=gd3bj nosymm 6d 10f gfinput",
}


def _modes(fchk):
    d = read_fchk_hessian(fchk)
    freq, L, w2, _ = normal_modes(d["hessian"], d["masses"], d["coords"])
    return d, np.asarray(freq), L


def core_plane_score(symbols, coords, freq, L, masses, T=300.0):
    """Out-of-plane score of each mode: share of the Cartesian displacement of the conjugated core along the core
    normal, times the thermal mean-square amplitude ⟨Q²⟩ ∝ coth(ħω/2kT)/ω. Promoting modes of the SOC between
    planar ππ* states are out-of-plane distortions of the core."""
    from .surrogate import ring_core
    x = np.asarray(coords, float)
    core = ring_core(list(symbols), x)
    xc = x[core] - x[core].mean(0)
    n = np.linalg.svd(xc)[2][2]
    nat = len(symbols)
    sm = np.sqrt(np.asarray(masses, float))
    score = np.zeros(len(freq))
    for k in range(len(freq)):
        dx = L[:, k].reshape(nat, 3) / sm[:, None]
        tot = (dx ** 2).sum()
        oop = ((dx[core] @ n) ** 2).sum()
        w = max(abs(freq[k]), 1.0)
        amp = 1 / math.tanh(w / (2 * KB_CM * T)) / w if T > 0 else 1 / w
        score[k] = oop / tot * amp if tot > 0 else 0.0
    return score, core


def parse_modes(spec, n):
    out = set()
    for part in str(spec).replace(";", ",").split(","):
        part = part.strip()
        if not part:
            continue
        if "-" in part:
            a, b = (int(x) for x in part.split("-", 1))
            out.update(range(a, b + 1))
        else:
            out.add(int(part))
    bad = [k for k in out if not 1 <= k <= n]
    if bad:
        raise ValueError(f"mode numbers out of range 1–{n}: {bad[:5]}")
    return sorted(out)


def select_modes(fchk, kind, modes="auto", top=40, fmin=0.0, fmax=None, T=300.0):
    """1-based mode numbers (increasing frequency, as in tvcf) to displace."""
    d, freq, L = _modes(fchk)
    n = len(freq)
    if modes not in ("auto", "all"):
        return parse_modes(modes, n), freq
    ok = np.ones(n, bool)
    if fmin:
        ok &= freq >= fmin
    if fmax:
        ok &= freq <= fmax
    idx = np.where(ok)[0]
    if modes == "all" or kind == "dipole":
        if modes == "auto" and top and len(idx) > top:          # dipole: the largest thermal amplitudes
            idx = idx[np.argsort(freq[idx])][:top]
        return sorted(int(k) + 1 for k in idx), freq
    score, _ = core_plane_score(d["symbols"], d["coords"], freq, L, d["masses"], T)
    idx = idx[np.argsort(-score[idx])][:top]
    return sorted(int(k) + 1 for k in idx), freq


ORCA_ROUTE = "! B3LYP D3BJ def2-SVP RIJCOSX def2/J TightSCF"


def write_jobs(fchk, outdir, kind="soc", modes="auto", top=40, step=None, route=None, nproc=16, mem="48GB",
               charge=0, mult=1, fmin=0.0, fmax=None, T=300.0, prefix=None, program="gaussian", overlap=False,
               nroots=10):
    """Inputs (Gaussian or ORCA) for the reference geometry and ±δ along the selected modes; returns the manifest.
    overlap: also keep what state-overlap phases need (Gaussian: more CI coefficients printed, fchk files; ORCA:
    TDA amplitudes down to 1e-4 and Molden files)."""
    if kind not in ROUTES:
        raise ValueError("kind: dipole or soc")
    if program not in ("gaussian", "orca"):
        raise ValueError("program: gaussian or orca")
    if program == "orca" and kind != "soc":
        raise ValueError("ORCA displaced jobs are written for --kind soc (dipole derivatives: Gaussian)")
    d, freq, L = _modes(fchk)
    sel, _ = select_modes(fchk, kind, modes, top, fmin, fmax, T)
    step = step or 1.0        # Gaussian prints dipoles and excitation energies with 4 decimals
    os.makedirs(outdir, exist_ok=True)
    prefix = prefix or os.path.splitext(os.path.basename(fchk))[0]
    route = route or (ORCA_ROUTE if program == "orca" else ROUTES[kind])
    if program == "gaussian" and overlap and "9/40" not in route:
        route += " iop(9/40=3)"
    sym, x0 = d["symbols"], np.asarray(d["coords"], float)
    nat = len(sym)
    sm = np.sqrt(np.asarray(d["masses"], float) * AMU_ME)              # √m_e
    jobs = []

    def gjf(name, x, title):
        if program == "orca":
            mem_mb = int(re.sub(r"\D", "", str(mem)) or 48) * (1000 if "GB" in str(mem).upper() else 1)
            tdd = [f"%tddft nroots {nroots}", "  tda true"]
            if kind == "soc":
                tdd += ["  triplets true", "  dosoc true"]
            tdd += ["  tprint 1e-4" if overlap else "  tprint 0.01", "end"]
            lines = [route, f"%pal nprocs {nproc} end", f"%maxcore {max(500, mem_mb // max(nproc, 1) * 3 // 4)}"] + \
                tdd + [f"# {title}", f"* xyz {charge} {mult}"]
            lines += [f" {s:<2s} {a:14.8f} {b:14.8f} {c:14.8f}" for s, (a, b, c) in zip(sym, x)] + ["*"]
            with open(os.path.join(outdir, name + ".inp"), "w", newline="\n") as fh:
                fh.write("\n".join(lines) + "\n")
            return
        lines = [f"%chk={name}.chk", f"%nprocshared={nproc}", f"%mem={mem}"]
        if kind == "soc":
            lines.append(f"%rwf={name}.rwf")
        lines += [route, "", title, "", f"{charge} {mult}"]
        lines += [f" {s:<2s} {a:14.8f} {b:14.8f} {c:14.8f}" for s, (a, b, c) in zip(sym, x)]
        with open(os.path.join(outdir, name + ".gjf"), "w", newline="\r\n") as fh:
            fh.write("\n".join(lines) + "\n\n")

    ref = f"{prefix}_ref"
    gjf(ref, x0, f"{prefix} reference geometry ({kind})")
    for k in sel:
        w_au = abs(freq[k - 1]) / AU_CM
        dq = step / math.sqrt(w_au)                                     # √m_e·a0
        disp = (L[:, k - 1] * dq / np.repeat(sm, 3)).reshape(nat, 3) * BOHR2ANG
        mx = np.linalg.norm(disp, axis=1).max()
        if mx > MAX_SHIFT_ANG:
            dq *= MAX_SHIFT_ANG / mx
            disp *= MAX_SHIFT_ANG / mx
        names = []
        for sgn, tag in ((1, "p"), (-1, "m")):
            name = f"{prefix}_m{k:03d}{tag}"
            gjf(name, x0 + sgn * disp, f"{prefix} mode {k} ({freq[k - 1]:.1f} cm-1) {'+' if sgn > 0 else '-'}{kind}")
            names.append(name)
        jobs.append({"mode": k, "freq_cm": float(freq[k - 1]), "dQ_amu": dq / math.sqrt(AMU_ME),
                     "plus": names[0], "minus": names[1]})
    man = {"fchk": os.path.abspath(fchk), "kind": kind, "route": route, "n_modes": int(len(freq)),
           "reference": ref, "jobs": jobs, "step_dimensionless": step, "program": program, "overlap": bool(overlap)}
    with open(os.path.join(outdir, "manifest.json"), "w", encoding="utf-8") as fh:
        json.dump(man, fh, indent=1)
    names = [ref] + [n for j in jobs for n in (j["plus"], j["minus"])]
    if program == "orca":
        _write_orca_scripts(outdir, names, overlap)
    else:
        _write_bat(outdir, names, kind, overlap)
    return man


def _write_orca_scripts(outdir, names, overlap):
    sh = ["#!/bin/bash", "# ORCA: set ORCA to the full path of the orca executable (needed for parallel runs)",
          'ORCA=${ORCA:-$(which orca)}', 'cd "$(dirname "$0")"']
    bat = ["@echo off", "rem ORCA: set ORCADIR to the ORCA folder", "if not defined ORCADIR set ORCADIR=C:\\ORCA",
           "cd /d %~dp0"]
    for n in names:
        sh.append(f'grep -q "ORCA TERMINATED NORMALLY" {n}.out 2>/dev/null || "$ORCA" {n}.inp > {n}.out')
        bat.append(f'findstr /c:"ORCA TERMINATED NORMALLY" {n}.out >nul 2>nul || "%ORCADIR%\\orca.exe" {n}.inp > {n}.out')
        if overlap:
            sh.append(f"[ -f {n}.molden.input ] || $(dirname \"$ORCA\")/orca_2mkl {n} -molden")
            bat.append(f'if not exist {n}.molden.input "%ORCADIR%\\orca_2mkl.exe" {n} -molden')
    with open(os.path.join(outdir, "run_ht.sh"), "w", newline="\n") as fh:
        fh.write("\n".join(sh) + "\n")
    with open(os.path.join(outdir, "run_ht.bat"), "wb") as fh:
        fh.write(("\r\n".join(bat + ["pause", ""])).encode("gbk"))


def _write_bat(outdir, names, kind, overlap=False):
    soc = kind == "soc"
    body = ["@echo off", "setlocal enabledelayedexpansion",
            "rem ===== 请把高斯安装目录填到下面，或修改 G16DIR =====",
            "if not defined G16DIR set G16DIR=C:\\G16W", "cd /d %~dp0", "set GAUSS_EXEDIR=%G16DIR%",
            "set GAUSS_SCRDIR=%~dp0scratch", 'if not exist "%GAUSS_SCRDIR%" mkdir "%GAUSS_SCRDIR%"',
            "set PATH=%G16DIR%;%PATH%",
            "where g16 >nul 2>nul || (echo [错误] 找不到 g16.exe，请修改本文件开头的 G16DIR & pause & exit /b 1)"]
    if soc:
        body.append("rem 每个作业算完后用 PySOC 求 SOC：pysoc 作业名.log -c > 作业名_soc.csv (若 pysoc 不在 PATH 中请改下面一行)")
        body.append("if not defined PYSOC set PYSOC=pysoc")
    for n in names:
        body += [f'findstr /c:"Normal termination" {n}.out >nul 2>nul && (echo ---- 跳过 {n} ----) || (',
                 f"    echo ---- 计算 {n}.gjf ----", f"    g16 {n}.gjf {n}.out", ")"]
        if overlap:
            body.append(f"if not exist {n}.fchk formchk {n}.chk {n}.fchk")
        if soc:
            body += [f"if not exist {n}_soc.csv %PYSOC% {n}.out -c > {n}_soc.csv",
                     f"if exist {n}.rwf del {n}.rwf"]
    body += ["echo 全部计算结束", "pause", ""]
    text = "\r\n".join(body)
    with open(os.path.join(outdir, "run_ht.bat"), "wb") as fh:
        fh.write(text.encode("gbk"))


# ------------------------------------------------------------------------------------------------ reading
def read_td_dipole(path, state=1):
    """Transition dipole (a.u.) ground → state from a Gaussian TD output (last occurrence)."""
    text = open(path, encoding="utf-8", errors="ignore").read()
    blocks = list(re.finditer(r"Ground to excited state transition electric dipole moments \(Au\):\s*\n[^\n]*\n",
                              text))
    if not blocks:
        raise ValueError(f"{path}: no 'Ground to excited state transition electric dipole moments' block")
    for line in text[blocks[-1].end():].splitlines():
        p = line.split()
        if len(p) >= 4 and p[0].isdigit() and int(p[0]) == state:
            return np.array([float(v) for v in p[1:4]])
    raise ValueError(f"{path}: state {state} not found in the transition-dipole block")


def read_td_magnetic(path, state=1):
    """Transition magnetic dipole (a.u.) ground → state from a Gaussian TD output (last occurrence), or None."""
    text = open(path, encoding="utf-8", errors="ignore").read()
    blocks = list(re.finditer(r"Ground to excited state transition magnetic dipole moments \(Au\):\s*\n[^\n]*\n",
                              text))
    if not blocks:
        return None
    for line in text[blocks[-1].end():].splitlines():
        p = line.split()
        if len(p) >= 4 and p[0].isdigit() and int(p[0]) == state:
            return np.array([float(v) for v in p[1:4]])
    return None


def _find(outdir, name, exts):
    for e in exts:
        p = os.path.join(outdir, name + e)
        if os.path.exists(p):
            return p
    raise FileNotFoundError(f"{name}: none of {', '.join(name + e for e in exts)} in {outdir}")


def read_jobs(outdir, state=1, pair=("S1", "T1"), overlap=False, method="wf"):
    """Finite-difference derivatives from the finished jobs; returns {"modes", "values" (N×3 or N), "v0", "table"}."""
    man = json.load(open(os.path.join(outdir, "manifest.json"), encoding="utf-8"))
    kind = man["kind"]
    n = man["n_modes"]
    if kind == "dipole":
        get = lambda nm: read_td_dipole(_find(outdir, nm, (".out", ".log")), state)  # noqa: E731
    else:
        from .socnac import read_soc, soc_value

        def get(nm):
            v = soc_value(read_soc(_find(outdir, nm, ("_soc.csv", "_soc.txt", ".soc", ".out", ".log"))), *pair)
            if v is None:
                raise ValueError(f"{nm}: no ⟨{pair[0]}|H_SO|{pair[1]}⟩")
            return v
    v0 = get(man["reference"])
    rows = []
    vals = np.zeros((n, 3)) if kind == "dipole" else np.zeros(n)
    getm = None
    if kind == "dipole":
        getm = lambda nm: read_td_magnetic(_find(outdir, nm, (".out", ".log")), state)  # noqa: E731
        m0 = getm(man["reference"])
        mvals = np.zeros((n, 3)) if m0 is not None else None
    for j in man["jobs"]:
        vp, vm = get(j["plus"]), get(j["minus"])
        h = j["dQ_amu"]
        if kind == "dipole":
            s0 = np.linalg.norm(v0)
            sp, sm = (1.0 if vp @ v0 >= 0 else -1.0), (1.0 if vm @ v0 >= 0 else -1.0)
            vp, vm = sp * vp, sm * vm
            if mvals is not None:
                # the phase of the state, fixed by the electric dipole, applies to the magnetic dipole as well
                mp, mm = getm(j["plus"]), getm(j["minus"])
                if mp is None or mm is None:
                    mvals = None
                else:
                    mvals[j["mode"] - 1] = (sp * mp - sm * mm) / (2 * h)
            g = (vp - vm) / (2 * h)
            curv = float(np.linalg.norm(vp + vm - 2 * v0) / max(np.linalg.norm(vp - vm), 1e-30))
            vals[j["mode"] - 1] = g
            rows.append({"mode": j["mode"], "freq_cm": j["freq_cm"], "d": g.tolist(), "|d|": float(np.linalg.norm(g)),
                         "nonlinearity": curv, "rel_change": float(np.linalg.norm(vp - vm) / 2 / max(s0, 1e-30))})
        else:
            a = (vp ** 2 - vm ** 2) / (4 * h)
            b = max((vp ** 2 + vm ** 2 - 2 * v0 ** 2) / (2 * h * h), 0.0)
            g = math.copysign(math.sqrt(b), a) if b > 0 else 0.0
            vals[j["mode"] - 1] = g
            rows.append({"mode": j["mode"], "freq_cm": j["freq_cm"], "d": g, "|d|": abs(g),
                         "V+": vp, "V-": vm})
    out = {"kind": kind, "v0": v0 if kind == "soc" else v0.tolist(), "values": vals, "rows": rows, "n_modes": n}
    if kind == "dipole" and mvals is not None:
        out["m0"] = m0.tolist()
        out["magnetic_values"] = mvals
    if kind == "soc":
        out.update(_spin_vibronic(outdir, man, pair))
        if overlap and out.get("lambda_T1T2") is not None:
            out.update(_sv_phases(outdir, man, pair, out, method))
    return out


def _sv_phases(outdir, man, pair, res, method="wf"):
    """Signs of the T1–T2 vibronic couplings from wavefunction overlaps of every displaced job with the reference
    (statematch.lambda_from_overlaps), and the split of the second-order coupling into the part parallel to
    ⟨S1|H_SO|T1⟩ and the perpendicular part (ORCA: complex SOC components; magnitude-only SOC tables (Gaussian path), then
    only the relative signs between the modes are fixed)."""
    from . import statematch as SM
    from .socnac import read_soc
    ref = man["reference"]
    wr = SM.load(_wfn_file(outdir, ref))
    sr = SM.read_states(_find(outdir, ref, (".out", ".log")))
    d0 = res["T1T2_gap_eV"]
    n = man["n_modes"]
    lam = np.zeros(n)
    rows, bad = [], []
    for j in man["jobs"]:
        try:
            pl, mi = [(SM.load(_wfn_file(outdir, nm), calib=wr), SM.read_states(_find(outdir, nm, (".out", ".log"))))
                      for nm in (j["plus"], j["minus"])]
        except FileNotFoundError as e:
            bad.append(str(e))
            continue
        lk, c = SM.lambda_from_overlaps((wr, sr), pl, mi, j["dQ_amu"], d0, method, "T1", "T2")
        lam[j["mode"] - 1] = lk
        e_lk = res["lambda_T1T2"][j["mode"] - 1]
        rows.append({"mode": j["mode"], "freq_cm": j["freq_cm"], "lambda_signed": lk, "lambda_energy": e_lk,
                     "c_plus": c[0], "c_minus": c[1]})
    table = read_soc(_find(outdir, ref, ("_soc.csv", "_soc.txt", ".soc", ".out", ".log")))
    from .orcaio import soc_vector
    from .socnac import _norm_state
    r1 = table.get((_norm_state(pair[0]), _norm_state(pair[1])))
    r2 = table.get((_norm_state(pair[0]), "T2"))
    v1 = soc_vector(r1) if r1 else None
    v2 = soc_vector(r2) if r2 else None
    par, perp, coh = SM.sv_signed_table(v1, v2, lam, d0)
    out = {"lambda_signed": lam, "phase_rows": rows, "phase_missing": bad, "coherence": coh}
    if par is not None:
        out["sv_par"], out["sv_perp"] = par, perp
    elif r2 is not None:
        out["sv_par"], out["sv_perp"] = -float(r2["rss"]) * lam / d0, None
    return out


def _triplets(path, n=2):
    from .hlenergy import read_states
    t = sorted(read_states(path)["T"])
    return t[:n] if len(t) >= n else None


def _wfn_file(outdir, name):
    for e in (".fchk", ".fch", ".molden.input", ".molden"):
        p = os.path.join(outdir, name + e)
        if os.path.exists(p):
            return p
    raise FileNotFoundError(f"{name}: no wavefunction file ({name}.fchk or {name}.molden.input) in {outdir}")


def _spin_vibronic(outdir, man, pair):
    """Linear vibronic coupling between T1 and T2 from the adiabatic triplet gaps at ±δ (equal-curvature LVC model):
    gap² = (Δ0 + κQ)² + 4λ²Q²  →  κ = (g₊² − g₋²)/(4Δ0 h),  λ² = ((g₊² + g₋²)/2 − Δ0²)/(4h²) − κ²/4.
    With ⟨S1|H_SO|T2⟩ = V12 the second-order (spin-vibronic) S1–T1 coupling per mode is V12 λ_k / Δ0
    (cm⁻¹ per √amu·a0); its sign relative to the direct coupling is not determined by energies."""
    try:
        ref = _triplets(_find(outdir, man["reference"], (".out", ".log")))
    except (FileNotFoundError, OSError):
        ref = None
    if not ref:
        return {}
    d0 = ref[1] - ref[0]
    if d0 <= 0:
        return {}
    from .socnac import read_soc, soc_value
    try:
        v12 = soc_value(read_soc(_find(outdir, man["reference"], ("_soc.csv", "_soc.txt", ".soc", ".out", ".log"))),
                        pair[0], "T2")
    except (FileNotFoundError, ValueError):
        v12 = None
    n = man["n_modes"]
    lam = np.zeros(n)
    sv = np.zeros(n)
    rows = []
    eps = 5e-5                                                       # rounding of the printed energies / eV
    for j in man["jobs"]:
        try:
            tp = _triplets(_find(outdir, j["plus"], (".out", ".log")))
            tm = _triplets(_find(outdir, j["minus"], (".out", ".log")))
        except FileNotFoundError:
            continue
        if not tp or not tm:
            continue
        h = j["dQ_amu"]
        gp, gm = tp[1] - tp[0], tm[1] - tm[0]
        kap = (gp ** 2 - gm ** 2) / (4 * d0 * h)
        l2 = ((gp ** 2 + gm ** 2) / 2 - d0 ** 2) / (4 * h * h) - kap ** 2 / 4
        noise = 2 * max(gp, gm) * eps * 2 / (4 * h * h)               # error of l2 from the rounding
        lk = math.sqrt(l2) if l2 > 3 * noise else 0.0
        lam[j["mode"] - 1] = lk
        if v12:
            sv[j["mode"] - 1] = v12 * lk / d0
        rows.append({"mode": j["mode"], "freq_cm": j["freq_cm"], "lambda_eV": lk, "kappa_eV": kap,
                     "resolved": l2 > 3 * noise})
    return {"T1T2_gap_eV": d0, "SOC_S1T2": v12, "lambda_T1T2": lam, "sv_values": sv, "sv_rows": rows}


def write_table(res, path):
    with open(path, "w", encoding="utf-8") as fh:
        if res["kind"] == "dipole":
            fh.write("mode,dmu_x,dmu_y,dmu_z  # a.u. per sqrt(amu)*bohr, initial-state modes, increasing frequency\n")
            for k, v in enumerate(res["values"], 1):
                fh.write(f"{k},{v[0]:.8e},{v[1]:.8e},{v[2]:.8e}\n")
        else:
            fh.write("mode,dSOC  # cm-1 per sqrt(amu)*bohr, initial-state modes, increasing frequency\n")
            for k, v in enumerate(res["values"], 1):
                fh.write(f"{k},{v:.8e}\n")


def write_magnetic_table(res, path):
    with open(path, "w", encoding="utf-8") as fh:
        fh.write("mode,dm_x,dm_y,dm_z  # transition magnetic dipole, a.u. per sqrt(amu)*bohr, initial-state modes, "
                 "increasing frequency\n")
        for k, v in enumerate(res["magnetic_values"], 1):
            fh.write(f"{k},{v[0]:.8e},{v[1]:.8e},{v[2]:.8e}\n")


def write_sv_table(res, path):
    if res.get("sv_par") is not None:
        coh = res.get("coherence")
        perp = res.get("sv_perp")
        with open(path, "w", encoding="utf-8") as fh:
            fh.write("mode,dV_sv,lambda_T1T2,dV_sv_perp  # signs=fixed "
                     + (f"coherence={coh:.4f}" if coh is not None else "coherence=unknown")
                     + f" ; spin-vibronic S1-T1 coupling -V(S1,T2)*lambda/gap from state overlaps, cm-1 per "
                       f"sqrt(amu)*bohr; T2-T1 gap {res['T1T2_gap_eV']:.4f} eV\n")
            for k in range(len(res["sv_par"])):
                fh.write(f"{k + 1},{res['sv_par'][k]:.8e},{res['lambda_signed'][k]:.8e},"
                         f"{(perp[k] if perp is not None else 0.0):.8e}\n")
        return
    with open(path, "w", encoding="utf-8") as fh:
        fh.write(f"mode,dV_sv,lambda_T1T2  # spin-vibronic S1-T1 coupling V(S1,T2)*lambda/gap, cm-1 per sqrt(amu)*bohr; "
                 f"lambda in eV per sqrt(amu)*bohr; T2-T1 gap {res['T1T2_gap_eV']:.4f} eV\n")
        for k, (v, lk) in enumerate(zip(res["sv_values"], res["lambda_T1T2"]), 1):
            fh.write(f"{k},{v:.8e},{lk:.8e}\n")


def ht_strength(res, fchk, T=300.0):
    """Share of each displaced mode in the thermal HT term Σ_k g_k² ⟨Q_k²⟩ relative to V0² (diagonal, FC-free)."""
    _, freq, _ = _modes(fchk)
    out = []
    v0 = float(np.linalg.norm(res["v0"])) if res["kind"] == "dipole" else float(res["v0"])
    for r in res["rows"]:
        w = abs(r["freq_cm"]) / AU_CM
        q2 = 1 / (2 * w * AMU_ME) / math.tanh(w * AU_CM / (2 * KB_CM * T)) if T > 0 else 1 / (2 * w * AMU_ME)
        out.append((r["mode"], r["freq_cm"], r["|d|"] ** 2 * q2))
    tot = sum(x[2] for x in out)
    return {"V0_sq": v0 ** 2, "HT_sq": tot, "ratio": tot / max(v0 ** 2, 1e-300),
            "modes": sorted(out, key=lambda x: -x[2])}
