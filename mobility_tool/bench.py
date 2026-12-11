"""Benchmark set for the photophysical rates (bench-gen, bench-run) and the first batch of jobs for any molecule
(batch1-gen).

Benchmark molecules: each tests one channel against a reliable measurement, and the TADF emitters also against
published TVCF (MOMAP-type) results:
    anthracene    k_r, k_ISC (S1 → T2 near resonance)          small, rigid, many measurements
    azulene       k_IC(S1 → S0) ≈ 10¹² s⁻¹ (anti-Kasha)          stringent test of the IC formula and of the NAC
    benzophenone  k_ISC(S1 nπ* → T) ≈ 10¹¹ s⁻¹ (El-Sayed)        large SOC, near-resonant T2
    4CzIPN        k_r, k_ISC, k_RISC of a D–A TADF emitter       measured and computed by the Shuai group
    DABNA-1, ν-DABNA   MR-TADF prototypes                         the class of the paper (structures from the CCDC)
The small molecules are built here (approximate geometries, Gaussian optimizes them); 4CzIPN and the DABNAs come from
a CIF or xyz with batch1-gen.

Reference values carry their source; entries marked "check" were not verified against the original paper and must
be checked before publication.
"""
import json
import os
import shutil

import numpy as np

DEFAULT_METHOD = "b3lyp/6-31g(d) em=gd3bj"
METHODS = {   # short names → Gaussian method (functionals with built-in dispersion get no em=)
    "b3lyp": "b3lyp/6-31g(d) em=gd3bj", "pbe0": "pbe1pbe/6-31g(d) em=gd3bj", "wb97xd": "wb97xd/6-31g(d)",
    "cam-b3lyp": "cam-b3lyp/6-31g(d) em=gd3bj", "m062x": "m062x/6-31g(d) em=gd3"}


def method_route(method=None):
    """'wb97xd' / 'pbe0' / ... or a Gaussian method string such as 'wb97xd/def2svp' → method text of the routes."""
    m = (method or DEFAULT_METHOD).strip()
    return METHODS.get(m.lower(), m)


def routes(method=None, solvent=None):
    m = method_route(method)
    if solvent:
        m += f" scrf=(pcm,solvent={solvent})"
    um = "u" + m if not m.lower().startswith(("u", "r")) else m
    return {
        "01_S0_optfreq": (f"#p opt=(maxcycles=300) freq {m}", 0, 1),
        "02_S1_optfreq": (f"#p opt=(maxcycles=300) freq td(nstates=5,root=1) {m}", 0, 1),
        "03_T1_optfreq": (f"#p opt=(maxcycles=300) freq td(triplets,nstates=5,root=1) {m}", 0, 1),
        "04_cation_optfreq": (f"#p opt=(maxcycles=300) freq {um}", 1, 2),
        "05_anion_optfreq": (f"#p opt=(maxcycles=300) freq {um}", -1, 2),
    }


ROUTES = routes()

# transport set: (tag, depends on (oldchk), route body, charge, multiplicity, coordinates in the input)
TRANSPORT_JOBS = (
    ("01_S0_optfreq", None, "opt=(maxcycles=300) freq {m}", 0, 1, "S0 opt+freq"),
    ("04_cation_optfreq", "01_S0_optfreq", "opt=(maxcycles=300) freq {um} geom=check", 1, 2, "cation, from the S0 minimum"),
    ("05_anion_optfreq", "01_S0_optfreq", "opt=(maxcycles=300) freq {um} geom=check", -1, 2, "anion, from the S0 minimum"),
    ("08_cation_at_S0", "01_S0_optfreq", "{um} geom=check", 1, 2, "four-point: cation at the S0 geometry"),
    ("09_anion_at_S0", "01_S0_optfreq", "{um} geom=check", -1, 2, "four-point: anion at the S0 geometry"),
    ("10_S0_at_cation", "04_cation_optfreq", "{m} geom=check", 0, 1, "four-point: neutral at the cation geometry"),
    ("11_S0_at_anion", "05_anion_optfreq", "{m} geom=check", 0, 1, "four-point: neutral at the anion geometry"),
    ("12_polar", "01_S0_optfreq", "polar {m} geom=check guess=read", 0, 1, "polarizability at S0"),
    ("17_S0_chelpg", "01_S0_optfreq", "{m} geom=check guess=read pop=chelpg", 0, 1, "CHELPG charges, S0"),
    ("20_cation_chelpg", "01_S0_optfreq", "{um} geom=check pop=chelpg", 1, 2, "CHELPG charges, cation at S0"),
    ("21_anion_chelpg", "01_S0_optfreq", "{um} geom=check pop=chelpg", -1, 2, "CHELPG charges, anion at S0"),
)


def write_transport(outdir, name, sym, X, nproc=32, mem="40GB", method=None, nosymm=False, newline="\r\n",
                    source="input geometry", xqc=False):
    """The quantum-chemistry inputs of the charge-transport pipeline (site-disorder, film-lambda, film-kmc): S0 and
    ion optimizations, the four-point single points, the polarizability and CHELPG charges. Jobs after 01 read their
    structure from the chk named in %oldchk (submit them after that job has finished, in the same folder).
    xqc (v1.98.3): scf=xqc in the ion jobs (04, 05, 08, 09, 20, 21), for molecules with near-degenerate frontier
    orbitals whose ion SCF oscillates (mCP, MTDATA); it changes nothing when the ordinary SCF converges."""
    m = method_route(method)
    um = "u" + m if not m.lower().startswith(("u", "r")) else m
    d = os.path.join(outdir, name)
    os.makedirs(d, exist_ok=True)
    geo = "\n".join(f" {s:<2s} {x:14.8f} {y:14.8f} {z:14.8f}" for s, (x, y, z) in zip(sym, np.asarray(X, float)))
    files = []
    for tag, old, body, q, mult, title in TRANSPORT_JOBS:
        route = "#p " + body.format(m=m, um=um) + (" nosymm" if nosymm else "") + (" scf=xqc" if xqc and mult == 2 else "")
        L = ([f"%oldchk={name}_{old}.chk"] if old else []) + [f"%chk={name}_{tag}.chk", f"%nprocshared={nproc}",
                                                              f"%mem={mem}", route, "",
                                                              f"{name} {tag}: {title}" + ("" if old else f" ({source})"),
                                                              "", f"{q} {mult}"]
        txt = "\n".join(L) + "\n" + (geo + "\n" if not old else "") + "\n"
        fn = os.path.join(d, f"{name}_{tag}.gjf")
        with open(fn, "w", newline=newline) as fh:
            fh.write(txt)
        files.append(fn)
    return files

REFERENCE = {
    "anthracene": {
        "medium": "cyclohexane, 298 K",
        "values": {"PLQY": 0.36, "tau_F_s": 5.0e-9},
        "notes": "Φ_F 0.36 (Berlman, Handbook of Fluorescence Spectra, 1971); τ_F ≈ 5 ns and Φ_ISC ≈ 0.7 — check "
                 "(e.g. Montalti et al., Handbook of Photochemistry, 3rd ed.)",
        "derived": "k_r = Φ_F/τ_F, k_ISC ≈ (1 − Φ_F)/τ_F (IC negligible)",
        "verified": ["PLQY"],
    },
    "azulene": {
        "medium": "gas phase / solution",
        "values": {"tau_S1_s": 1.0e-12},
        "notes": "S1 lifetime ≈ 1 ps in the gas phase (Diau et al., J. Chem. Phys. 110, 9785 (1999)), ≈ 2 ps in "
                 "solution (Ippen et al. 1977) → k_IC(S1) ≈ 0.5–1 × 10¹² s⁻¹",
        "derived": "k_IC(S1→S0) = 1/τ_S1",
        "verified": ["tau_S1_s"],
    },
    "benzophenone": {
        "medium": "solution, 300 K",
        "values": {"tau_ISC_s": 1.0e-11, "E_S1_cm": 26244, "E_T1_cm": 24044},
        "notes": "S1 → T in about 10 ps (Aloise et al.; 16 ps in ethanol, Minns et al.); S1(nπ*) 26244 cm⁻¹, "
                 "T1 24044 cm⁻¹ (gas); T2(ππ*) quasi-resonant with S1 — as cited in PCCP, author version C4CP00423J",
        "derived": "k_ISC = 1/τ_ISC",
        "verified": ["tau_ISC_s", "E_S1_cm", "E_T1_cm"],
    },
    "4CzIPN": {
        "medium": "degassed toluene, 20 µM, room temperature",
        "values": {"PLQY": 0.94, "tau_prompt_s": 14.2e-9, "tau_delayed_s": 1.8e-6, "k_r_S1": 1.7e7, "k_ISC": 5.1e7,
                   "k_RISC": 2.7e6},
        "derived": "k_r, k_ISC, k_RISC, τ, PLQY (D–A TADF)",
        "computed": {"Shuai group (TVCF)": {"k_r_S1": 1.11e7, "k_RISC": 1.23e6},
                     "Brédas group": {"k_RISC": 4.92e6}},
        "notes": "Adachi group values (temperature-dependent PL) as tabulated by Zhou et al., Adv. Sci. 12, e05338 "
                 "(2025), together with their own fit (k_r 2.94e7, k_ISC 3.85e7, k_RISC 1.25e6) and the computed "
                 "values listed here",
        "verified": ["PLQY", "tau_prompt_s", "tau_delayed_s", "k_r_S1", "k_ISC", "k_RISC"],
    },
    "nu-DABNA": {
        "medium": "toluene, 0.25 µM, 298 K",
        "derived": "k_RISC, τ, emission peak and FWHM (MR-TADF)",
        "values": {"E_em_eV": 2.66, "FWHM_meV": 70.0, "tau_prompt_s": 3.4e-9, "tau_delayed_s": 3.6e-6,
                   "k_RISC": 4.0e5},
        "notes": "Stavrou et al., Hot vibrational states in a high-performance multiple resonance emitter …, "
                 "PMC8023512 (2021): emission 2.66 eV, FWHM 70 meV (dilute), k_RISC 3–6 × 10⁵ s⁻¹ (various "
                 "solvents); PLQY 0.7–0.9 (Kondo et al., Nat. Photonics 2019)",
        "verified": ["E_em_eV", "FWHM_meV", "tau_prompt_s", "tau_delayed_s", "k_RISC"],
    },
    "DABNA-1": {
        "medium": "film (1 wt% in mCBP) — check",
        "derived": "k_r, k_RISC, FWHM (MR-TADF)",
        "values": {},
        "notes": "Hatakeyama et al., Adv. Mater. 28, 2777 (2016): fill in emission peak, FWHM, PLQY, ΔE_ST, τ and "
                 "k_RISC from the original paper (not verified here)",
        "verified": [],
    },
}


# --------------------------------------------------------------------------------------- geometries (approximate)


def _ring(n, side, centre=(0.0, 0.0), phase=0.0):
    R = side / (2 * np.sin(np.pi / n))
    a = phase + 2 * np.pi * np.arange(n) / n
    return np.c_[centre[0] + R * np.cos(a), centre[1] + R * np.sin(a)]


def _add_h(sym, X, d=1.08, cc=1.75):
    """H on every C with two C neighbours, along the outward bisector (planar molecules)."""
    X = np.asarray(X, float)
    out_s, out_x = list(sym), [x for x in X]
    for i, s in enumerate(sym):
        if s != "C":
            continue
        nb = [j for j in range(len(X)) if j != i and np.linalg.norm(X[j] - X[i]) < cc]
        if len(nb) != 2:
            continue
        v = 2 * X[i] - X[nb[0]] - X[nb[1]]
        out_s.append("H")
        out_x.append(X[i] + d * v / np.linalg.norm(v))
    return out_s, np.array(out_x)


def acene(n_rings):
    pts = []
    for k in range(n_rings):
        r = _ring(6, 1.40, (k * 1.40 * np.sqrt(3), 0.0), np.pi / 6)
        pts += [p for p in r if not any(np.linalg.norm(p - q) < 0.1 for q in pts)]
    X = np.c_[np.array(pts), np.zeros(len(pts))]
    return _add_h(["C"] * len(X), X)


def azulene():
    s = 1.40
    hept = _ring(7, s, (0.0, 0.0), 0.0)
    a, b = hept[0], hept[-1]                         # shared edge
    mid = 0.5 * (a + b)
    out = mid / np.linalg.norm(mid)
    rp = s / (2 * np.sin(np.pi / 5))
    cp = mid + out * rp * np.cos(np.pi / 5)
    ang0 = np.arctan2(*(a - cp)[::-1])
    pent = _ring(5, s, cp, ang0)
    pts = list(hept) + [p for p in pent if min(np.linalg.norm(p - q) for q in hept) > 0.1]
    X = np.c_[np.array(pts), np.zeros(len(pts))]
    return _add_h(["C"] * len(X), X)


def benzophenone(twist_deg=30.0):
    sym, X = ["C", "O"], [np.zeros(3), np.array([0.0, 1.22, 0.0])]
    for sgn in (1, -1):
        d = np.array([sgn * np.sin(np.radians(60)), -np.cos(np.radians(60)), 0.0])
        ipso = 1.49 * d
        centre = ipso + 1.40 * d
        u = d
        v = np.cross([0, 0, 1.0], u)
        t = np.radians(twist_deg)
        v, w = np.cos(t) * v + np.sin(t) * np.array([0, 0, 1.0]), None
        ring = [centre + 1.40 * (np.cos(a) * -u + np.sin(a) * v) for a in np.radians(np.arange(0, 360, 60))]
        for k, p in enumerate(ring):
            sym.append("C")
            X.append(p)
            if k:
                r = p - centre
                sym.append("H")
                X.append(p + 1.08 * r / np.linalg.norm(r))
        _ = w
    return sym, np.array(X)


BUILDERS = {"anthracene": lambda: acene(3), "azulene": azulene, "benzophenone": benzophenone}


# --------------------------------------------------------------------------------------------- batch-1 writer


def molecule_from_file(path):
    """(symbols, X Å) from xyz / gjf / Gaussian log / fchk / ORCA hess, or the first host molecule of a CIF."""
    low = path.lower()
    if low.endswith(".cif"):
        from .crysprep import classify, formula
        from .crystal import read_cif
        cl = classify(read_cif(path))
        m = next(m for m in cl["molecules"] if formula(m["symbols"]) == cl["host"])
        return list(m["symbols"]), np.asarray(m["cart"], float)
    if low.endswith(".gjf") or low.endswith(".com"):
        L = open(path, encoding="utf-8", errors="ignore").read().replace("\r", "").split("\n")
        r = next(i for i, x in enumerate(L) if x.strip().startswith("#"))
        while L[r].strip():
            r += 1
        i = r + 3
        sym, X = [], []
        for ln in L[i + 1:]:
            p = ln.split()
            if len(p) < 4:
                break
            sym.append(p[0].split("-")[0].split("(")[0].capitalize())
            X.append([float(v) for v in p[-3:]])
        return sym, np.array(X)
    if low.endswith(".hess"):
        from .gaussian_io import read_orca_hess
        d = read_orca_hess(path)
        return d["symbols"], d["coords"]
    from .film import read_geometry
    return read_geometry(path)


def write_batch1(outdir, name, sym, X, jobs=("01_S0_optfreq", "02_S1_optfreq", "03_T1_optfreq"), nproc=32,
                 mem="40GB", source="input geometry", method=None, solvent=None, nosymm=False):
    d = os.path.join(outdir, name)
    os.makedirs(d, exist_ok=True)
    written = []
    R = routes(method, solvent)
    for tag in jobs:
        route, q, m = R[tag]
        if nosymm and "nosymm" not in route.lower():
            route += " nosymm"
        L = [f"%chk={name}_{tag}.chk", f"%nprocshared={nproc}", f"%mem={mem}", route, "",
             f"{name} {tag} (start: {source})", "", f"{q} {m}"]
        L += [f" {s:<2s} {x:14.8f} {y:14.8f} {z:14.8f}" for s, (x, y, z) in zip(sym, X)]
        fn = os.path.join(d, f"{name}_{tag}.gjf")
        with open(fn, "w", newline="\r\n") as fh:
            fh.write("\n".join(L) + "\n\n")
        written.append(os.path.basename(fn))
    return written


def copy_scripts(outdir):
    src = os.path.join(os.path.dirname(__file__), "assets", "gaussian_win")
    for f in ("run_g16_windows.bat", "set_resources.bat"):
        p = os.path.join(src, f)
        if os.path.exists(p):
            shutil.copy(p, os.path.join(outdir, f))


def bench_gen(outdir, nproc=32, mem="40GB", extra=None):
    """Benchmark folder: the small molecules built here, others from `extra` {name: structure file}."""
    os.makedirs(outdir, exist_ok=True)
    rep = {}
    for name, fn in BUILDERS.items():
        sym, X = fn()
        rep[name] = write_batch1(outdir, name, sym, X, nproc=nproc, mem=mem, source="Mobilis bench-gen model")
    for name, path in (extra or {}).items():
        sym, X = molecule_from_file(path)
        rep[name] = write_batch1(outdir, name, sym, X, nproc=nproc, mem=mem, source=os.path.basename(path))
    copy_scripts(outdir)
    with open(os.path.join(outdir, "reference.json"), "w", encoding="utf-8") as fh:
        json.dump(REFERENCE, fh, ensure_ascii=False, indent=1)
    with open(os.path.join(outdir, "README_benchmark.md"), "w", encoding="utf-8") as fh:
        fh.write(readme())
    return rep


def readme():
    L = ["# 光物理速率基准测试集", "",
         "同一计算级别 (B3LYP-D3BJ/6-31G(d)，与文章相同) 下，每个分子检验一条通道，并与实验值、文献中的 TVCF 结果对比。", "",
         "| 分子 | 检验的通道 | 介质 | 参考值 | 来源与说明 |", "|---|---|---|---|---|"]
    for k, v in REFERENCE.items():
        vals = ", ".join(f"{a} = {b:g}" + ("" if a in v.get("verified", []) else " (待核对)") for a, b in v["values"].items())
        L.append(f"| {k} | {v.get('derived', '')} | {v['medium']} | {vals or '待填写'} | {v['notes']} |")
    L += ["", "## 步骤", "",
          "1. anthracene、azulene、benzophenone 的 gjf 已生成 (近似初始结构，由 Gaussian 优化)。4CzIPN、DABNA-1、ν-DABNA："
          "从 CCDC 下载晶体结构，或用 GaussView 画好存 xyz，再运行",
          "   `python -m mobility_tool batch1-gen 4CzIPN.cif --name 4CzIPN --outdir bench --states S0,S1,T1`。",
          "2. `run_g16_windows.bat` 计算 01–03 (每个小分子几小时)。",
          "3. `python -m mobility_tool batch2-gen bench --only 06,07,13` (PySOC 与 ORCA NAC)；运行后 `run_pysoc.bat`。",
          "4. `python -m mobility_tool bench-run bench`：对每个分子运行 tadf，输出计算值 / 实验值 / 文献 TVCF 值的对照表。",
          "", "标有“待核对”的参考值未与原文逐一核实，发表前请查原文。"]
    return "\n".join(L) + "\n"


# --------------------------------------------------------------------------------------------------- analysis


def _find(d, name, tag):
    for ext in (".fchk", ".fch", ".out", ".log"):
        p = os.path.join(d, name, f"{name}_{tag}{ext}")
        if os.path.exists(p):
            return p
    return None


def triplet_gaps(log, ref_state=1):
    """Vertical T_n − T1 gaps (eV) from a TD output that lists triplets (e.g. 06 TD(50-50) at the S1 minimum)."""
    from .photophys import parse_excitations
    ex = parse_excitations(open(log, encoding="utf-8", errors="ignore").read())
    T = sorted(s["E_eV"] for s in ex if s["mult"].lower().startswith("trip"))
    S = sorted(s["E_eV"] for s in ex if s["mult"].lower().startswith("sing"))
    return T, S


def run_one(root, name, T=300.0):
    """tadf for one benchmark molecule from its job files. Returns (rates, info) or (None, reason)."""
    from .socnac import read_soc, soc_value
    from .tvcf import Emitter
    f = {t: _find(root, name, t) for t in ("01_S0_optfreq", "02_S1_optfreq", "03_T1_optfreq")}
    if not all(f.values()):
        return None, "missing " + ", ".join(t for t, p in f.items() if not p)
    socf = None
    for tag in ("07_T1geom_soc", "06_S1geom_soc"):
        p = os.path.join(root, name, f"{name}_{tag}_soc.csv")
        if os.path.exists(p):
            socf = p
            break
    if socf is None:
        return None, "missing PySOC table (*_07_T1geom_soc_soc.csv or *_06_S1geom_soc_soc.csv)"
    tab = read_soc(socf)
    soc = soc_value(tab, "S1", "T1")
    trip = []
    log06 = _find(root, name, "06_S1geom_soc")
    em0 = Emitter(f["01_S0_optfreq"], f["02_S1_optfreq"], f["03_T1_optfreq"], soc)
    if log06:
        Tv, _ = triplet_gaps(log06)
        for k, nm in ((1, "T2"), (2, "T3")):
            if len(Tv) > k:
                v = soc_value(tab, "S1", nm)
                if v:
                    trip.append({"name": nm, "e": em0.e_t1 + (Tv[k] - Tv[0]), "soc": v})
    nac = None
    for p in (os.path.join(root, name, f"{name}_13_S1_nac.out"),):
        if os.path.exists(p):
            nac = p
    from .photophys import parse_excitations
    ex = []
    for ext in (".out", ".log"):                         # oscillator strength from the S1 output (also next to an fchk)
        p = os.path.join(root, name, f"{name}_02_S1_optfreq{ext}")
        if os.path.exists(p):
            ex = parse_excitations(open(p, encoding="utf-8", errors="ignore").read())
            break
    if not ex:
        return None, "no S1 output (02 .out / .log) for the oscillator strength"
    fosc = next((s["f"] for s in ex if s["n"] == 1), None)
    em = Emitter(f["01_S0_optfreq"], f["02_S1_optfreq"], f["03_T1_optfreq"], soc, fosc=fosc,
                 e_vert=next((s["E_eV"] for s in ex if s["n"] == 1), None), nac=nac,
                 soc_t1s0=soc_value(tab, "S0", "T1") or 0.0, triplets=trip)
    r = em.rates(T)
    info = {"soc_S1T1": soc, "triplets": [(t["name"], t["e"], t["soc"]) for t in trip], "fosc": fosc,
            "nac": bool(nac), "dE_ST_eV": em.e_s1 - em.e_t1}
    return r, info


def compare(name, r):
    """Rows (quantity, calc, exp, log10 calc/exp, published TVCF) for one molecule."""
    ref = REFERENCE.get(name, {})
    v = ref.get("values", {})
    ms = r.get("multistate") or {}
    calc = {"k_r_S1": r["k_r_S1"], "k_IC_S1": r["k_IC_S1"], "k_ISC": r["k_ISC"],
            "k_RISC": ms.get("k_RISC_app") or r["k_RISC"], "PLQY": ms.get("PLQY_total", r["PLQY_total"]),
            "tau_prompt_s": ms.get("tau_prompt_s", r["tau_prompt_s"]),
            "tau_delayed_s": ms.get("tau_delayed_s", r["tau_delayed_s"])}
    exp = dict(v)
    if "tau_F_s" in v and "PLQY" in v:
        exp["k_r_S1"] = v["PLQY"] / v["tau_F_s"]
        exp["k_ISC"] = (1 - v["PLQY"]) / v["tau_F_s"]
    if "tau_S1_s" in v:
        exp["k_IC_S1"] = 1 / v["tau_S1_s"]
    if "tau_ISC_s" in v:
        exp["k_ISC"] = 1 / v["tau_ISC_s"]
    rows = []
    for k in ("k_r_S1", "k_IC_S1", "k_ISC", "k_RISC", "PLQY", "tau_prompt_s", "tau_delayed_s"):
        if k in exp:
            c = calc.get(k)
            lit = {g: d[k] for g, d in ref.get("computed", {}).items() if k in d}
            rows.append({"quantity": k, "calc": c, "exp": exp[k],
                         "log10_ratio": float(np.log10(c / exp[k])) if c and exp[k] else None,
                         "verified": k in ref.get("verified", []) or k.startswith("k_") and bool(ref.get("verified")),
                         "published_TVCF": lit})
    return rows
