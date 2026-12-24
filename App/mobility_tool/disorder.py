"""Static disorder of the excited-state levels of an emitter in a film or solution: site-by-site shifts
ΔE(S1), ΔE(T1), ΔE(T2) (eV) for tadf --disorder.

Sources
    sigma:S1=0.05,T1=0.045,T2=0.03,rho=0.9    Gaussian distribution (σ in eV; rho = correlation of S1 and T1,
                                             rho_t2 = correlation of T2 with T1, default 0)
    film_sites.json                          site energies of film-sites (records of the emitter; ΔE = film − gas)
    table.csv                                columns dS1, dT1 [, dT2] (or S1, T1 [, T2]: absolute values, the mean is
                                             removed), e.g. TD energies of MD snapshots (conformational disorder)
film-sites has no T2 charges: --t2-shift decides T2 (none: a local MR state, no charge redistribution → 0;
t1 / s1: follows that state). center=True removes the mean shift (only the spread is kept) — for levels that
already refer to the film (measured), not for gas-phase levels.
"""
import csv
import json
import os
import re

import numpy as np


def from_sigma(spec, n=2000, seed=11):
    v = {k.strip().lower(): float(x) for k, x in (it.split("=") for it in re.split(r"[,;\s]+", spec) if it)}
    s1, t1, t2 = v.get("s1", 0.0), v.get("t1", v.get("s1", 0.0)), v.get("t2", 0.0)
    rho, rho2 = v.get("rho", 0.9), v.get("rho_t2", 0.0)
    C = np.array([[s1 * s1, rho * s1 * t1, 0.0], [rho * s1 * t1, t1 * t1, rho2 * t1 * t2],
                  [0.0, rho2 * t1 * t2, t2 * t2]])
    w, V = np.linalg.eigh(C)
    L = V * np.sqrt(np.clip(w, 0, None))
    return np.random.default_rng(seed).normal(size=(n, 3)) @ L.T


def from_film_sites(path, res=None, t2="none"):
    d = json.load(open(path, encoding="utf-8"))
    recs = [r for r in d["records"] if "S1" in r and "T1" in r]
    names = sorted({r["res"] for r in recs})
    if not recs:
        raise ValueError(f"{path}: 没有含 S1、T1 位点能的记录 (需要 S1、T1 的电荷，作业 18、19)")
    if res is None:
        if len(names) > 1:
            raise ValueError(f"{path}: 有多种分子含 S1/T1 ({', '.join(names)})，用 --disorder-res 指定发光分子")
        res = names[0]
    rr = [r for r in recs if r["res"] == res]
    if not rr:
        raise ValueError(f"{path}: 没有 {res} 的记录 (有 {', '.join(names)})")
    s1 = np.array([r["S1"] for r in rr])
    t1 = np.array([r["T1"] for r in rr])
    t2v = {"none": np.zeros_like(s1), "t1": t1, "s1": s1}[t2]
    return np.column_stack([s1, t1, t2v])


def from_table(path):
    with open(path, encoding="utf-8-sig") as fh:
        rows = list(csv.reader(l for l in fh if l.strip() and not l.startswith("#")))
    head = [h.strip().lower().replace("δ", "d").replace("Δ", "d") for h in rows[0]]
    def col(*names):
        for nm in names:
            if nm in head:
                return np.array([float(r[head.index(nm)]) for r in rows[1:]])
        return None
    rel = col("ds1", "de_s1", "dS1".lower())
    if rel is not None:
        s1, t1, t2 = rel, col("dt1", "de_t1"), col("dt2", "de_t2")
    else:
        s1, t1, t2 = col("s1", "e_s1"), col("t1", "e_t1"), col("t2", "e_t2")
        if s1 is None or t1 is None:
            raise ValueError(f"{path}: 需要 dS1、dT1 (或 S1、T1) 列")
        s1, t1 = s1 - s1.mean(), t1 - t1.mean()
        t2 = None if t2 is None else t2 - t2.mean()
    if t1 is None:
        raise ValueError(f"{path}: 缺少 dT1 列")
    cols = [s1, t1, np.zeros_like(s1) if t2 is None else t2]
    soc = col("soc", "soc_s1t1")                       # v2.12: SOC per site (cm⁻¹; only its relative spread is used)
    if soc is not None and np.all(np.isfinite(soc)):
        cols.append(np.abs(soc))
    return np.column_stack(cols)


def load(spec, n=2000, res=None, t2="none", center=False, seed=11):
    if spec.lower().startswith("sigma:"):
        sh = from_sigma(spec.split(":", 1)[1], n, seed)
    elif spec.lower().endswith(".json") and os.path.exists(spec):
        sh = from_film_sites(spec, res, t2)
    elif os.path.exists(spec):
        sh = from_table(spec)
    else:
        raise ValueError(f"--disorder：{spec} 既不是 sigma:… 也不是存在的文件")
    if center:
        sh[:, :3] = sh[:, :3] - sh[:, :3].mean(0)
    return sh
