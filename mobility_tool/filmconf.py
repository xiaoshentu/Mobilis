"""Conformational (intramolecular) site-energy disorder of films.

site-disorder gives the electrostatic and induction part of the site energies, with one gas-phase IP / EA per species.
For flexible molecules the gas-phase IP and EA also change from molecule to molecule with the conformation (torsions
of the aryl groups). Here:

1. EHT frontier-orbital energies ε_HOMO, ε_LUMO of every molecule in every frame (MD coordinates);
2. DFT vertical IP and EA of a few conformers spread over the EHT range (Gaussian single points of the neutral
   molecule, cation and anion at the MD geometry);
3. linear map IP ≈ a + b·(−ε_HOMO), EA ≈ a' + b'·(−ε_LUMO) per species, applied to all molecules and frames;
4. the deviations from the species mean are added to the site energies of the site-disorder CSV:
   E_cation += ΔIP, E_anion += −ΔEA.

Averaging over the frames (film-kmc) keeps the static (slow, torsional) part; the fast bond vibrations of the
force-field geometries average out and are reported as the dynamic part. Use the original sites CSV for film-lambda
(λ_out), so that intramolecular vibrations are not counted in the outer reorganization energy."""
import csv
import json
import os
import re

import numpy as np

from . import filmexc as FE

HARTREE2EV = 27.211386245988
STATES = (("neutral", 0, 1), ("cation", 1, 2), ("anion", -1, 2))
EMB_NO_Q = ("{res}: no neutral ESP charges (batch file 17) for the embedding: --embed needs the same species folders "
            "as site-disorder")
CONF_FEW = "fewer than 3 finished conformers for {res} (need neutral and cation, or neutral and anion)"  # i18n: fragments
CONF_R2_MIN = 0.5
CONF_NO_STATIC = "{res} {key}: the Gaussian model needs molecules in several frames (export with --repeat-frames ≥ 2)"
CONF_MISSING = "{n} sites of the sites CSV have no conformational energy (same --gro, --frames and --species as site-disorder?)"


def eht_levels(frames, species, residues=None, on_progress=None):
    """[{frame, res, mol, eH, eL}] (eV): EHT HOMO / LUMO energies of every molecule (MD coordinates). mol is the index
    in the full film, as in site-disorder and film-couplings."""
    from .eht import monomer
    out = []
    for f, fr in enumerate(frames):
        mols = FE.map_film(fr, species)
        for k, m in enumerate(mols):
            if residues and m["res"] not in residues:
                continue
            M = monomer(list(species[m["res"]]["symbols"]), m["X"])
            h = M["nocc"] - 1
            out.append({"frame": f, "res": m["res"], "mol": k, "eH": float(M["e"][h]), "eL": float(M["e"][h + 1])})
        if on_progress:
            on_progress(f"frame {f + 1}/{len(frames)}")
    return out


def pick_conformers(levels, n, repeat=1):
    """Per species, n conformers spread evenly over the ranked −ε_HOMO (both tails included). repeat > 1: n molecules
    spread over their frame-averaged ε_HOMO, each in `repeat` frames spread over the trajectory, so that the DFT
    values themselves give the static (per-molecule) and dynamic parts."""
    out = []
    for res in sorted({r["res"] for r in levels}):
        rr = [r for r in levels if r["res"] == res]
        if repeat <= 1:
            rr = sorted(rr, key=lambda r: r["eH"])
            k = np.unique(np.round(np.linspace(0, len(rr) - 1, min(n, len(rr)))).astype(int))
            out += [rr[i] for i in k]
            continue
        by = {}
        for r in rr:
            by.setdefault(r["mol"], []).append(r)
        mols = sorted(by, key=lambda m: np.mean([x["eH"] for x in by[m]]))
        k = np.unique(np.round(np.linspace(0, len(mols) - 1, min(n, len(mols)))).astype(int))
        for i in k:
            fr = sorted(by[mols[i]], key=lambda x: x["frame"])
            j = np.unique(np.round(np.linspace(0, len(fr) - 1, min(repeat, len(fr)))).astype(int))
            out += [fr[t] for t in j]
    return out


def extend_picks(levels, outdir, n_add):
    """More frames for the molecules of an existing export (conformers.csv in outdir): for every molecule, n_add frames
    that are not yet used, each chosen as far as possible (in frame index) from the frames already taken. Returns
    (picks, first new conformer number)."""
    rows = list(csv.DictReader(open(os.path.join(outdir, "conformers.csv"), encoding="utf-8")))
    if not rows:
        raise ValueError(f"{outdir}/conformers.csv is empty")
    used = {}
    for r in rows:
        used.setdefault((r["res"], int(r["mol"])), set()).add(int(r["frame"]))
    by = {}
    for r in levels:
        by.setdefault((r["res"], r["mol"]), {})[r["frame"]] = r
    picks = []
    for key in sorted(used, key=lambda k: min(int(r["conf"]) for r in rows if (r["res"], int(r["mol"])) == k)):
        if key not in by:
            raise ValueError(f"molecule {key[1]} ({key[0]}) of {outdir} is not in the frames; use the same --gro, "
                             "--species and --frames as for the first export")
        taken = set(used[key])
        for _ in range(n_add):
            free = [f for f in sorted(by[key]) if f not in taken]
            if not free:
                break
            f = max(free, key=lambda x: (min(abs(x - t) for t in taken), -x))
            taken.add(f)
            picks.append(by[key][f])
    return picks, max(int(r["conf"]) for r in rows) + 1


def dft_static(confs, key, res=None):
    """σ of the DFT IP or EA over the conformers, split into static (per-molecule mean, corrected for the finite
    number of frames) and dynamic (within a molecule) when molecules appear in several frames; else None."""
    by = {}
    for c in confs:
        if c.get(key) is not None and (res is None or c["res"] == res):
            by.setdefault((c["res"], c["mol"]), []).append(c[key])
    rep = [v for v in by.values() if len(v) > 1]
    if len(rep) < 3:
        return None
    m = min(len(v) for v in rep)
    means = np.array([np.mean(v) for v in rep])
    fl = np.concatenate([np.asarray(v) - np.mean(v) for v in rep])
    nn = np.mean([len(v) for v in rep])
    sd = float(np.sqrt(np.sum(fl ** 2) / sum(len(v) - 1 for v in rep)))
    ss = float(means.std(ddof=1))
    return {"molecules": len(rep), "frames_min": m, "sigma_dyn_eV": sd, "sigma_static_eV": ss,
            "sigma_static_corr_eV": float(np.sqrt(max(ss ** 2 - sd ** 2 / nn, 0)))}


def environment_charges(mols, k, box, species, radius=15.0):
    """[(x, y, z, q)] (Å, e): neutral ESP charges q0 of every other molecule (and periodic image) with an atom within
    `radius` of molecule k (closest-atom criterion, as the DRF embedding of AMS). box: 3 rows (x, y periodic) or 4
    rows (also z, from filmexc.z_setup)."""
    from scipy.spatial import cKDTree
    Xc = mols[k]["X"]
    tree = cKDTree(Xc)
    lo, hi = Xc.min(0) - radius, Xc.max(0) + radius
    out = []
    for j, m in enumerate(mols):
        q = species[m["res"]].get("q0")
        if q is None:
            raise ValueError(EMB_NO_Q.format(res=m["res"]))
        for sh in FE.xy_shifts(box, radius + np.ptp(m["X"], 0).max()):
            if j == k and not np.any(sh):
                continue
            Y = m["X"] + sh
            if np.any(Y.max(0) < lo) or np.any(Y.min(0) > hi):
                continue
            d, _ = tree.query(Y)
            if d.min() < radius:
                out += [(*y, float(qq)) for y, qq in zip(Y, q)]
    return out


def export_conformers(outdir, frames, species, picks, method="B3LYP", basis="6-31G(d)", nproc=8, mem="8GB",
                      embed=0.0, z_period=None, embed_states=("neutral", "cation", "anion"), start=0):
    """conf_xxx/{neutral,cation,anion}.gjf (independent single points at the MD geometry), conformers.csv and
    run_all_conf.bat (g16 for every job, finished ones skipped). embed > 0 (Å): also <state>_emb.gjf with the neutral
    ESP charges of the surrounding molecules as point charges (Charge keyword; electrostatic embedding, no
    polarization): the IP / EA of each molecule in its own conformation and environment, as the OLED workflow of AMS
    or QuantumPatch compute them."""
    from .gaussian_io import level_and_tail, write_gjf
    os.makedirs(outdir, exist_ok=True)
    cache = {}
    boxes = {}
    with open(os.path.join(outdir, "conformers.csv"), "a" if start else "w", newline="", encoding="utf-8") as fh:
        w = csv.writer(fh)
        if not start:
            w.writerow(["conf", "frame", "res", "mol", "eHOMO_EHT_eV", "eLUMO_EHT_eV"])
        for c, r in enumerate(picks, start):
            if r["frame"] not in cache:
                cache[r["frame"]] = FE.map_film(frames[r["frame"]], species)
                if embed:
                    _, boxes[r["frame"]] = FE.z_setup(cache[r["frame"]], frames[r["frame"]]["box"], z_period, 0.0)
            m = cache[r["frame"]][r["mol"]]
            sym = list(species[m["res"]]["symbols"])
            atoms = [(s, *map(float, x)) for s, x in zip(sym, m["X"])]
            d = os.path.join(outdir, f"conf_{c:03d}")
            os.makedirs(d, exist_ok=True)
            lvl, tail = level_and_tail(method, basis, sym)
            for st, q, mult in STATES:
                write_gjf(os.path.join(d, f"{st}.gjf"),
                          [dict(chk=f"{st}.chk", nproc=nproc, mem=mem, route=f"# {lvl} nosymm scf=tight",
                                title=f"conf {c} {st}: frame {r['frame']} molecule {r['mol']} ({r['res']})",
                                charge=q, mult=mult, atoms=atoms, tail=tail)])
            if embed:
                pc = environment_charges(cache[r["frame"]], r["mol"], boxes[r["frame"]], species, embed)
                pct = "\n".join(f"{x:14.6f}{y:14.6f}{z:14.6f}{q:12.6f}" for x, y, z, q in pc)
                for st, q, mult in STATES:
                    if st in embed_states:
                        write_gjf(os.path.join(d, f"{st}_emb.gjf"),
                                  [dict(chk=f"{st}_emb.chk", nproc=nproc, mem=mem,
                                        route=f"# {lvl} nosymm scf=tight charge",
                                        title=f"conf {c} {st} embedded ({len(pc) // max(len(sym), 1)} molecule copies "
                                              f"within {embed:g} A)", charge=q, mult=mult, atoms=atoms,
                                        tail=pct + ("\n\n" + tail if tail.strip() else ""))])
            w.writerow([c, r["frame"], r["res"], r["mol"], f"{r['eH']:.5f}", f"{r['eL']:.5f}"])
    lines = ["@echo off", "setlocal", "rem G16DIR: folder of g16.exe (change if needed)",
             r"if not defined G16DIR set G16DIR=C:\G16W", "cd /d %~dp0", "set GAUSS_EXEDIR=%G16DIR%",
             "set GAUSS_SCRDIR=%~dp0scratch", "if not exist \"%GAUSS_SCRDIR%\" mkdir \"%GAUSS_SCRDIR%\"",
             "set PATH=%G16DIR%;%PATH%", "where g16 >nul 2>nul || (echo g16.exe not found: set G16DIR & exit /b 1)",
             "for /d %%D in (conf_*) do (", "  pushd %%D",
             "  for %%S in (neutral cation anion neutral_emb cation_emb anion_emb) do if exist %%S.gjf (",
             "    findstr /c:\"Normal termination\" %%S.log >nul 2>nul || (echo ---- %%D %%S ---- & g16 %%S.gjf %%S.log)",
             "  )", "  popd", ")", "echo all conformer jobs done"]
    with open(os.path.join(outdir, "run_all_conf.bat"), "wb") as fh:
        fh.write(("\r\n".join(lines) + "\r\n").encode("gbk"))
    return len(picks)


def _scf(path):
    """Last SCF energy (Hartree) of a normally terminated Gaussian output, else None."""
    for ext in (".log", ".out"):
        p = path + ext
        if os.path.exists(p):
            t = open(p, errors="replace").read()
            if "Normal termination" not in t:
                return None
            e = re.findall(r"SCF Done:\s+E\(\S+\)\s*=\s*(-?\d+\.\d+)", t)
            return float(e[-1]) if e else None
    return None


def read_conformers(outdir):
    """[{conf, frame, res, mol, eH, eL, IP, EA}] (eV) of the finished conformers (IP / EA None when missing)."""
    rows = list(csv.DictReader(open(os.path.join(outdir, "conformers.csv"), encoding="utf-8")))
    out = []
    for r in rows:
        d = os.path.join(outdir, f"conf_{int(r['conf']):03d}")
        E = {st + sfx: _scf(os.path.join(d, st + sfx)) for st, _, _ in STATES for sfx in ("", "_emb")}
        rec = {"conf": int(r["conf"]), "frame": int(r["frame"]), "res": r["res"], "mol": int(r["mol"]),
               "eH": float(r["eHOMO_EHT_eV"]), "eL": float(r["eLUMO_EHT_eV"])}
        for sfx in ("", "_emb"):
            n_, c_, a_ = E["neutral" + sfx], E["cation" + sfx], E["anion" + sfx]
            rec["IP" + sfx] = None if None in (n_, c_) else (c_ - n_) * HARTREE2EV
            rec["EA" + sfx] = None if None in (n_, a_) else (n_ - a_) * HARTREE2EV
        out.append(rec)
    return out


def _fit(x, y):
    x, y = np.asarray(x, float), np.asarray(y, float)
    A = np.vstack([np.ones_like(x), x]).T
    (a, b), *_ = np.linalg.lstsq(A, y, rcond=None)
    pred = a + b * x
    ss = float(((y - y.mean()) ** 2).sum())
    return {"a": float(a), "b": float(b), "R2": 1 - float(((y - pred) ** 2).sum()) / ss if ss > 0 else None,
            "rmse_eV": float(np.sqrt(np.mean((y - pred) ** 2))), "n": len(x), "sigma_dft_eV": float(y.std(ddof=1))}


def attach_environment(confs, sites_csv):
    """Conformational term in the environment (v2.0): for every conformer with embedded single points, the part of
    the embedded DFT IP (EA) that the additive model does not contain, IP_env = IP_emb − E_cation (EA_env = EA_emb +
    E_anion), with E_cation / E_anion of site-disorder on the same frame and molecule. The electrostatic and induction
    shift of the film is then not counted twice, and what remains is the conformational variation as it acts inside
    the film (screened by the neighbours). Sets c["IP_env"], c["EA_env"] (None when missing); returns the number of
    conformers with at least one of them."""
    site = {}
    for r in csv.DictReader(open(sites_csv, encoding="utf-8-sig")):
        for st in ("cation", "anion"):
            v = r.get(f"E_{st}_eV", "")
            if str(v).strip():
                site[(st, int(r["frame"]), int(r["mol"]))] = float(v)
    n = 0
    for c in confs:
        ec = site.get(("cation", c["frame"], c["mol"]))
        ea = site.get(("anion", c["frame"], c["mol"]))
        c["IP_env"] = None if ec is None or c.get("IP_emb") is None else c["IP_emb"] - ec
        c["EA_env"] = None if ea is None or c.get("EA_emb") is None else c["EA_emb"] + ea
        n += c["IP_env"] is not None or c["EA_env"] is not None
    return n


def calibrate(levels, confs, model="map", seed=0, r2_min=None, source="gas"):
    """Per species: fits IP vs −ε_HOMO and EA vs −ε_LUMO, each over the conformers that have that energy (hole-only
    sets have no anion jobs); adds dE_cation (= ΔIP) and dE_anion (= −ΔEA) to every record of `levels` (deviation
    from the species mean). model: map (linear EHT → DFT map), gauss (per-molecule static offsets drawn from a
    Gaussian of the DFT static σ, constant over the frames: when the EHT levels do not follow the DFT energies),
    auto (gauss where R² < r2_min and the DFT static σ is known). source: gas (gas-phase single points) or env
    (embedded single points minus the site-disorder shift, see attach_environment). Returns {res: {"IP": fit, "EA":
    fit, "model": …}}."""
    r2_min = CONF_R2_MIN if r2_min is None else r2_min
    sfx = "_env" if source == "env" else ""
    rng = np.random.default_rng(seed)
    fits = {}
    for res in sorted({r["res"] for r in levels}):
        rr = [r for r in levels if r["res"] == res]
        fr = {"model": {}}
        for key, lv, st, sign in (("IP", "eH", "dE_cation", 1.0), ("EA", "eL", "dE_anion", -1.0)):
            ck = key + sfx
            cc = [c for c in confs if c["res"] == res and c.get(ck) is not None]
            if len(cc) < 3:
                continue
            f = _fit([-c[lv] for c in cc], [c[ck] for c in cc])
            f["source"] = source
            fr[key] = f
            ds = dft_static(confs, ck, res)
            weak = f["R2"] is None or f["R2"] < r2_min
            use_g = model == "gauss" or (model == "auto" and ds is not None and weak)
            if model == "auto" and weak and ds is None:
                for r in rr:                       # neither a usable map nor a DFT static σ: no term
                    r[st] = 0.0
                fr["model"][key] = {"kind": "none"}
                continue
            if use_g:
                if ds is None:
                    raise ValueError(CONF_NO_STATIC.format(res=res, key=key))
                sg = ds["sigma_static_corr_eV"]
                off = {}
                for r in rr:
                    if r["mol"] not in off:
                        off[r["mol"]] = float(rng.normal(0.0, sg))
                    r[st] = sign * off[r["mol"]]
                fr["model"][key] = {"kind": "gauss", "sigma_static_eV": sg, "seed": seed}
            else:
                m = np.mean([-r[lv] for r in rr])
                for r in rr:
                    r[st] = sign * f["b"] * (-r[lv] - m)
                fr["model"][key] = {"kind": "map"}
        if "IP" not in fr and "EA" not in fr:
            raise ValueError(CONF_FEW.format(res=res))
        fits[res] = fr
    return fits


def embed_compare(confs, sites_csv, key="IP"):
    """Embedded DFT IP (EA) of the conformers against the additive model of Mobilis on the same molecules and frames:
    gas-phase DFT IP + E_cation of site-disorder (EA: gas EA − E_anion). Returns correlation and σ (eV) of both over
    the conformers, or None (fewer than 3 pairs)."""
    st = "cation" if key == "IP" else "anion"
    site = {}
    for r in csv.DictReader(open(sites_csv, encoding="utf-8-sig")):
        v = r.get(f"E_{st}_eV", "")
        if str(v).strip():
            site[(int(r["frame"]), int(r["mol"]))] = float(v)
    x, y = [], []
    for c in confs:
        e = site.get((c["frame"], c["mol"]))
        if e is None or c[key] is None or c[key + "_emb"] is None:
            continue
        x.append(c[key] + e if key == "IP" else c[key] - e)
        y.append(c[key + "_emb"])
    if len(x) < 3:
        return None
    x, y = np.asarray(x), np.asarray(y)
    return {"n": len(x), "r": float(np.corrcoef(x, y)[0, 1]), "sigma_model_eV": float(x.std(ddof=1)),
            "sigma_embedded_eV": float(y.std(ddof=1)), "sigma_gas_eV": None}


def split_static(levels, key, res=None):
    """σ_total, σ_static (per-molecule frame mean), σ_dyn and σ_static corrected for the finite number of frames
    (σ_static² − σ_dyn²/N) of levels[key] (eV)."""
    rr = [r for r in levels if key in r and (res is None or r["res"] == res)]
    by = {}
    for r in rr:
        by.setdefault((r["res"], r["mol"]), []).append(r[key])
    v = np.array([r[key] for r in rr])
    nf = max(len(x) for x in by.values())
    out = {"sigma_total_eV": float(v.std(ddof=1)), "frames": nf}
    if nf > 1:
        avg = np.array([np.mean(x) for x in by.values() if len(x) == nf])
        fl = np.concatenate([np.asarray(x) - np.mean(x) for x in by.values() if len(x) > 1])
        sd = float(np.sqrt(np.mean(fl ** 2) * nf / (nf - 1)))
        ss = float(avg.std(ddof=1))
        out.update(sigma_static_eV=ss, sigma_dyn_eV=sd, sigma_static_corr_eV=float(np.sqrt(max(ss ** 2 - sd ** 2 / nf, 0))))
    return out


def apply_to_sites(sites_csv, levels, out_csv):
    """Copy of the site-disorder CSV with E_cation += dE_cation and E_anion += dE_anion (same frame and molecule).
    Returns the number of sites changed."""
    look = {(r["frame"], r["mol"]): r for r in levels if "dE_cation" in r or "dE_anion" in r}
    rows = list(csv.DictReader(open(sites_csv, encoding="utf-8-sig")))
    if not rows:
        raise ValueError(f"{sites_csv}: empty")
    miss, n = 0, 0
    for r in rows:
        lv = look.get((int(r["frame"]), int(r["mol"])))
        if lv is None:
            miss += 1
            continue
        for st, k in (("cation", "dE_cation"), ("anion", "dE_anion")):
            v = r.get(f"E_{st}_eV", "")
            if str(v).strip():
                r[f"E_{st}_eV"] = f"{float(v) + lv.get(k, 0.0):.5f}"   # hole- or electron-only sets: 0
        n += 1
    if miss:
        raise ValueError(CONF_MISSING.format(n=miss))
    with open(out_csv, "w", newline="", encoding="utf-8") as fh:
        w = csv.DictWriter(fh, fieldnames=list(rows[0].keys()))
        w.writeheader()
        w.writerows(rows)
    return n


def sites_sigma(sites_csv, state):
    """σ of the frame-averaged site energies of one state (all species pooled, deviation from the species mean)."""
    by = {}
    for r in csv.DictReader(open(sites_csv, encoding="utf-8-sig")):
        v = r.get(f"E_{state}_eV", "")
        if str(v).strip():
            by.setdefault((r["res"], int(r["mol"])), []).append(float(v))
    dev = []
    for res in {k[0] for k in by}:
        m = [np.mean(v) for k, v in by.items() if k[0] == res]
        dev += list(np.asarray(m) - np.mean(m))
    return float(np.std(dev, ddof=1)) if len(dev) > 1 else None


def write_levels_csv(path, levels):
    with open(path, "w", newline="", encoding="utf-8") as fh:
        w = csv.writer(fh)
        w.writerow(["frame", "res", "mol", "eHOMO_EHT_eV", "eLUMO_EHT_eV", "dE_cation_eV", "dE_anion_eV"])
        for r in levels:
            w.writerow([r["frame"], r["res"], r["mol"], f"{r['eH']:.5f}", f"{r['eL']:.5f}",
                        f"{r['dE_cation']:.5f}" if "dE_cation" in r else "",
                        f"{r['dE_anion']:.5f}" if "dE_anion" in r else ""])
    return path


def plot(path, confs, fits, levels):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    fig, axs = plt.subplots(1, 3, figsize=(10.2, 3.2))
    for ax, key, lab, xl, col in ((axs[0], "IP", "eH", "−ε_HOMO (EHT) / eV", "#3C5DA8"),
                                  (axs[1], "EA", "eL", "−ε_LUMO (EHT) / eV", "#C8423B")):
        for res, f in fits.items():
            if key not in f:
                continue
            cc = [c for c in confs if c["res"] == res and c[key] is not None]
            x = np.array([-c[lab] for c in cc])
            ax.plot(x, [c[key] for c in cc], "o", ms=4, color=col, label=res)
            xs = np.linspace(x.min(), x.max(), 2)
            ax.plot(xs, f[key]["a"] + f[key]["b"] * xs, "-", color="k", lw=0.8)
            r2 = "—" if f[key]["R2"] is None else f"{f[key]['R2']:.2f}"
            ax.set_title(f"{key}: slope {f[key]['b']:.2f}, R² {r2}", fontsize=8)
        ax.set_xlabel(xl)
        ax.set_ylabel(f"DFT vertical {key} / eV")
    ax = axs[2]
    for k, lab, col in (("dE_cation", "cation (ΔIP)", "#3C5DA8"), ("dE_anion", "anion (−ΔEA)", "#C8423B")):
        by = {}
        for r in levels:
            if k in r:
                by.setdefault((r["res"], r["mol"]), []).append(r[k])
        v = 1000 * np.array([np.mean(x) for x in by.values()])
        if len(v):
            ax.hist(v, bins=30, histtype="step", lw=1.2, color=col, label=lab, density=True)
    ax.set_xlabel("static conformational ΔE / meV")
    ax.set_ylabel("density")
    ax.legend(frameon=False, fontsize=8)
    fig.tight_layout()
    fig.savefig(path, dpi=200)
    plt.close(fig)
    return path


def write_json(path, data):
    with open(path, "w", encoding="utf-8") as fh:
        json.dump(data, fh, ensure_ascii=False, indent=1)
    return path
