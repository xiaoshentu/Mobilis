# -*- coding: utf-8 -*-
"""Excited states of emitter molecules on MD snapshots of a host–guest film (v2.12, tadf-snap).

Export: every selected emitter molecule (residue --res) of the chosen frames at its MD geometry, as an ORCA TDA job
with spin–orbit coupling (DOSOC) and the neutral ESP charges of the surrounding host and guest molecules as point
charges (electrostatic embedding, %pointcharges; the same charges and periodic images as site-conf --embed). With
--gas also the same geometry without the charges, so that the spread of ΔE_ST and SOC can be split into the
conformational part (gas) and the environment part (embedded − gas). Gaussian (TD, energies only; SOC then from a
constant or an ORCA job) is available with --program gaussian.

Read: S1, T1, T2, ⟨S1|H_SO|T1⟩, ⟨S1|H_SO|T2⟩ and f(S1) of every finished job → one table (site, frame, …) for
tadf-ens. Force-field geometries carry bond-length noise; ΔE_ST (a difference of two states with similar character)
is much less affected than the absolute energies, and its mean can be replaced by an accurate adiabatic value
(tadf-ens --gap-mean) while the spread is kept."""
import csv
import glob
import os
import re

import numpy as np

from . import filmexc as FE

PICK_NONE = "no molecule of residue {res} in the frames"
NO_RESULTS = "{d}: no finished snapshot jobs (snap_*/emb.out or gas.out)"


def pick(frames, species, res, n_mol=0, every=1, seed=3):
    """[(frame index, molecule index)] of residue res: n_mol molecules (0 = all), the same molecules in every
    frame (so that the frame average of one molecule is possible)."""
    mols0 = FE.map_film(frames[0], species)
    idx = [k for k, m in enumerate(mols0) if m["res"] == res]
    if not idx:
        raise ValueError(PICK_NONE.format(res=res))
    if n_mol and n_mol < len(idx):
        idx = sorted(np.random.default_rng(seed).choice(idx, n_mol, replace=False).tolist())
    return [(f, k) for f in range(0, len(frames), max(every, 1)) for k in idx]


def orca_input(atoms, level, nroots, nproc, maxcore, pcfile=None, soc=True, extra=""):
    lines = [f"! {level} TightSCF", f"%maxcore {maxcore}", f"%pal nprocs {nproc} end", "%tddft",
             f"  nroots {nroots}", "  tda true", "  triplets true"]
    if soc:
        lines.append("  dosoc true")
    lines.append("end")
    if extra:
        lines.append(extra)
    if pcfile:
        lines.append(f'%pointcharges "{pcfile}"')
    lines.append("* xyz 0 1")
    lines += [f"{s:2s} {x:14.6f} {y:14.6f} {z:14.6f}" for s, x, y, z in atoms]
    lines.append("*")
    return "\n".join(lines) + "\n"


def gaussian_input(atoms, level, nroots, nproc, mem, pc=None, title="snapshot"):
    route = f"# {level} TD(TDA,nstates={nroots},50-50) nosymm" + (" charge" if pc else "")
    out = [f"%nprocshared={nproc}", f"%mem={mem}", route, "", title, "", "0 1"]
    out += [f"{s:2s} {x:14.6f} {y:14.6f} {z:14.6f}" for s, x, y, z in atoms]
    out.append("")
    if pc:
        out += [f"{x:14.6f}{y:14.6f}{z:14.6f}{q:12.6f}" for x, y, z, q in pc]
        out.append("")
    return "\n".join(out) + "\n"


def export(outdir, frames, species, picks, program="orca", level="wB97X-D3 def2-SVP RIJCOSX def2/J", nroots=6,
           nproc=8, maxcore=3000, mem="8GB", embed=15.0, gas=False, z_period=None):
    from .filmconf import environment_charges
    os.makedirs(outdir, exist_ok=True)
    cache, boxes = {}, {}
    rows = []
    for j, (f, k) in enumerate(picks):
        if f not in cache:
            cache[f] = FE.map_film(frames[f], species)
            if embed:
                _, boxes[f] = FE.z_setup(cache[f], frames[f]["box"], z_period, 0.0)
        m = cache[f][k]
        sym = list(species[m["res"]]["symbols"])
        atoms = [(s, *map(float, x)) for s, x in zip(sym, m["X"])]
        d = os.path.join(outdir, f"snap_{j:04d}")
        os.makedirs(d, exist_ok=True)
        pc = environment_charges(cache[f], k, boxes[f], species, embed) if embed else None
        if program == "orca":
            if pc:
                with open(os.path.join(d, "emb.pc"), "w", encoding="utf-8") as fh:
                    fh.write(f"{len(pc)}\n" + "".join(f"{q:12.6f} {x:14.6f} {y:14.6f} {z:14.6f}\n"
                                                      for x, y, z, q in pc))
                open(os.path.join(d, "emb.inp"), "w", encoding="utf-8").write(
                    orca_input(atoms, level, nroots, nproc, maxcore, "emb.pc"))
            if gas or not pc:
                open(os.path.join(d, "gas.inp"), "w", encoding="utf-8").write(
                    orca_input(atoms, level, nroots, nproc, maxcore))
        else:
            lv = level.replace(" ", "/", 1) if "/" not in level and " " in level else level
            if pc:
                open(os.path.join(d, "emb.gjf"), "w", encoding="utf-8").write(
                    gaussian_input(atoms, lv, nroots, nproc, mem, pc, f"snapshot {j} embedded"))
            if gas or not pc:
                open(os.path.join(d, "gas.gjf"), "w", encoding="utf-8").write(
                    gaussian_input(atoms, lv, nroots, nproc, mem, None, f"snapshot {j} gas"))
        rows.append((j, f, m["res"], k, len(pc) if pc else 0))
    with open(os.path.join(outdir, "snapshots.csv"), "w", newline="", encoding="utf-8") as fh:
        w = csv.writer(fh)
        w.writerow(["snap", "frame", "res", "mol", "n_point_charges"])
        w.writerows(rows)
    ext = "inp" if program == "orca" else "gjf"
    exe = "orca" if program == "orca" else "g16"
    sh = ["#!/bin/sh", "# run every snapshot job; finished ones are skipped", "cd \"$(dirname \"$0\")\"",
          "for d in snap_*; do", f"  for s in emb gas; do",
          f"    [ -f \"$d/$s.{ext}\" ] || continue",
          "    grep -q \"" + ("ORCA TERMINATED NORMALLY" if program == "orca" else "Normal termination")
          + f"\" \"$d/$s.{'out' if program == 'orca' else 'log'}\" 2>/dev/null && continue",
          f"    (cd \"$d\" && {'$(which orca)' if program == 'orca' else exe} $s.{ext} > $s."
          + ("out" if program == "orca" else "log") + ")", "  done", "done"]
    with open(os.path.join(outdir, "run_snapshots.sh"), "w", newline="\n", encoding="utf-8") as fh:
        fh.write("\n".join(sh) + "\n")
    bat = ["@echo off", "cd /d %~dp0", "rem ORCA_DIR / G16DIR: folder of the program (change if needed)",
           "for /d %%D in (snap_*) do (", "  for %%S in (emb gas) do (",
           f"    if exist %%D\\%%S.{ext} (",
           "      findstr /c:\"" + ("ORCA TERMINATED NORMALLY" if program == "orca" else "Normal termination")
           + f"\" %%D\\%%S.{'out' if program == 'orca' else 'log'} >nul 2>nul || (pushd %%D & "
           + ("\"%ORCA_DIR%\\orca.exe\"" if program == "orca" else "g16") + f" %%S.{ext} > %%S."
           + ("out" if program == "orca" else "log") + " & popd)", "    )", "  )", ")", "echo all snapshot jobs done"]
    with open(os.path.join(outdir, "run_snapshots.bat"), "wb") as fh:
        fh.write(("\r\n".join(bat) + "\r\n").encode("utf-8"))
    return len(rows)


_ABS = re.compile(r"ABSORPTION SPECTRUM VIA TRANSITION ELECTRIC DIPOLE MOMENTS")
_NUM = r"[-+]?\d+\.\d+(?:[eE][-+]?\d+)?|[-+]?\d+"


def orca_fosc(text):
    """f of the singlet roots from the first absorption table (ORCA 5 and 6 layouts) → {root: f}."""
    m = _ABS.search(text)
    if not m:
        return {}
    out = {}
    started = False
    for ln in text[m.end():].splitlines()[1:]:
        s = ln.strip()
        if not s or set(s) <= set("-"):
            if started:
                break
            continue
        if "->" in s:                                  # ORCA 6: 0-1A  ->  1-1A   E(eV) cm-1 nm fosc …
            left, right = s.split("->", 1)
            st = re.match(r"\s*(\d+)-(\d)?", right)
            v = re.findall(_NUM, right.split(None, 1)[1] if len(right.split(None, 1)) > 1 else "")
            if st and st.group(2) not in (None, "1"):       # ORCA 6 lists triplet roots too (n-3X)
                started = True
                continue
            if st and len(v) >= 4:
                out[int(st.group(1))] = float(v[3])
                started = True
            continue
        v = re.findall(_NUM, s)
        if len(v) >= 4 and re.match(r"^\d+$", v[0]):    # ORCA 5: state cm-1 nm fosc …
            out[int(v[0])] = float(v[3])
            started = True
        elif started:
            break
    return out


def gaussian_states(text):
    """Singlet / triplet energies (eV) and f of a Gaussian TD output (last calculation)."""
    S, T, f = [], [], []
    for m in re.finditer(r"Excited State\s+\d+:\s+(Singlet|Triplet)\S*\s+([-\d.]+)\s+eV\s+[-\d.]+\s+nm\s+f=([-\d.]+)",
                         text):
        if m.group(1) == "Singlet":
            S.append(float(m.group(2)))
            f.append(float(m.group(3)))
        else:
            T.append(float(m.group(2)))
    return S, T, f


def read_job(path):
    """{S1, T1, T2, soc_s1t1, soc_s1t2, fosc, soc_resolution} of one snapshot output."""
    text = open(path, encoding="utf-8", errors="ignore").read()
    if "O   R   C   A" in text or "ORCA" in text[:4000]:
        if "ORCA TERMINATED NORMALLY" not in text:
            return None
        from . import orcaio as O
        r = O.read_excited(path)
        if not r["E_S"] or not r["E_T"]:
            return None
        out = {"S1": r["E_S"][0], "T1": r["E_T"][0], "T2": r["E_T"][1] if len(r["E_T"]) > 1 else float("nan")}
        try:
            soc = O.read_soc_full(path)
        except ValueError:
            soc = {}
        # the (D)-relabelled triplets keep their TDA root in "root"
        tr = {j + 1: x.get("root", x["n"]) for j, x in enumerate(r["T"])}
        sr = r["S"][0].get("root", r["S"][0]["n"])
        for key, t in (("soc_s1t1", 1), ("soc_s1t2", 2)):
            rec = soc.get((f"S{sr}", f"T{tr.get(t, t)}"))
            out[key] = rec["rss"] if rec else float("nan")
            if rec and key == "soc_s1t1":
                out["soc_resolution"] = rec.get("resolution")
        fo = orca_fosc(text)
        out["fosc"] = fo.get(sr, float("nan"))
        return out
    if "Normal termination" not in text:
        return None
    S, T, f = gaussian_states(text)
    if not S or not T:
        return None
    return {"S1": S[0], "T1": T[0], "T2": T[1] if len(T) > 1 else float("nan"), "soc_s1t1": float("nan"),
            "soc_s1t2": float("nan"), "fosc": f[0]}


def collect(outdir):
    """Rows of all finished jobs: site (molecule), frame, kind (emb/gas) and the values."""
    meta = {}
    p = os.path.join(outdir, "snapshots.csv")
    if os.path.exists(p):
        for r in csv.DictReader(open(p, encoding="utf-8")):
            meta[int(r["snap"])] = r
    rows = []
    for d in sorted(glob.glob(os.path.join(outdir, "snap_*"))):
        j = int(os.path.basename(d).split("_")[1])
        for kind in ("emb", "gas"):
            for ext in ("out", "log"):
                f = os.path.join(d, f"{kind}.{ext}")
                if os.path.exists(f):
                    v = read_job(f)
                    if v:
                        m = meta.get(j, {})
                        rows.append({"snap": j, "kind": kind, "frame": int(m.get("frame", 0)),
                                     "site": int(m.get("mol", j)), "res": m.get("res", ""), **v})
                    break
    if not rows:
        raise ValueError(NO_RESULTS.format(d=outdir))
    return rows


def write_table(rows, path, kind="emb"):
    sel = [r for r in rows if r["kind"] == kind] or rows
    keys = ["site", "frame", "S1", "T1", "T2", "dEST", "soc_s1t1", "soc_s1t2", "fosc"]
    with open(path, "w", newline="", encoding="utf-8") as fh:
        w = csv.writer(fh)
        w.writerow(keys)
        for r in sel:
            w.writerow([r["site"], r["frame"]] + [f"{r[k]:.6g}" if isinstance(r.get(k), float) else r.get(k, "")
                                                  for k in ("S1", "T1", "T2")]
                       + [f"{r['S1'] - r['T1']:.6g}"] + [f"{r.get(k, float('nan')):.6g}"
                                                         for k in ("soc_s1t1", "soc_s1t2", "fosc")])
    return len(sel)


def summary(rows):
    """Statistics of ΔE_ST and SOC (embedded, gas, environment part = paired difference)."""
    out = {}
    for kind in ("emb", "gas"):
        sel = [r for r in rows if r["kind"] == kind]
        if not sel:
            continue
        g = np.array([r["S1"] - r["T1"] for r in sel])
        v = np.array([r.get("soc_s1t1", float("nan")) for r in sel])
        vv = v[np.isfinite(v)]
        out[kind] = {"n": len(sel), "gap_mean_eV": float(g.mean()), "gap_sigma_eV": float(g.std()),
                     "S1_sigma_eV": float(np.std([r["S1"] for r in sel])),
                     "T1_sigma_eV": float(np.std([r["T1"] for r in sel])),
                     "soc_mean_cm": float(vv.mean()) if len(vv) else None,
                     "soc_cv": float(vv.std() / vv.mean()) if len(vv) and vv.mean() > 0 else None,
                     "soc_printed_zero": int(np.sum(vv == 0))}
    if "emb" in out and "gas" in out:
        e = {r["snap"]: r["S1"] - r["T1"] for r in rows if r["kind"] == "emb"}
        g = {r["snap"]: r["S1"] - r["T1"] for r in rows if r["kind"] == "gas"}
        both = sorted(set(e) & set(g))
        if len(both) > 2:
            d = np.array([e[k] - g[k] for k in both])
            out["environment"] = {"n": len(both), "shift_mean_eV": float(d.mean()), "sigma_eV": float(d.std()),
                                  "corr_gas_env": float(np.corrcoef([g[k] for k in both], d)[0, 1])
                                  if d.std() > 0 else None}
    return out
