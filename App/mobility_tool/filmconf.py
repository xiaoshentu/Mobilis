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
(λ_out), so that intramolecular vibrations are not counted in the outer reorganization energy.

v2.2: --relax exports a partial relaxation (bond lengths and angles optimized, torsions of the rotatable bonds frozen
at the MD values; ions at the relaxed neutral geometry), which removes the force-field bond-length noise from the
conformational IP / EA; polarize() adds the conformer-specific charge redistribution of the ion in the polarizable
film (Thole induction of site-disorder, Δq of each conformer instead of one Δq per species); sampling_report() gives
the bootstrap uncertainty of the static σ and how many molecules a target uncertainty needs; extend_molecules() adds
new molecules that fill the gaps of the EHT distribution."""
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
CONF_NO_COMBINED = "{res} {key}: the combined model needs at least 4 molecules in several frames (--repeat-frames ≥ 2)"
CONF_POL_NO_LOG = "conf_{c:03d}: no charges in {f} (Gaussian output without population analysis?)"
CONF_POL_ATOMS = "conf_{c:03d}: {n} charges in {f}, the molecule has {m} atoms"
CONF_POL_NONE = "no conformer has the charges of the neutral molecule and an ion (needed for --conf-polarize)"
SOURCES = {"gas": "", "env": "_env", "relax": "_rlx"}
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


def extend_molecules(levels, outdir, n_add, repeat=1):
    """New molecules for an existing export: per species, n_add molecules that are not yet in conformers.csv, chosen
    one by one where the frame-averaged −ε_HOMO is farthest from every molecule already taken (the gaps and tails of
    the EHT distribution first), each in `repeat` frames spread over the trajectory. Returns (picks, first new
    conformer number)."""
    rows = list(csv.DictReader(open(os.path.join(outdir, "conformers.csv"), encoding="utf-8")))
    if not rows:
        raise ValueError(f"{outdir}/conformers.csv is empty")
    used = {(r["res"], int(r["mol"])) for r in rows}
    picks = []
    for res in sorted({r["res"] for r in levels}):
        by = {}
        for r in levels:
            if r["res"] == res:
                by.setdefault(r["mol"], []).append(r)
        mean = {m: float(np.mean([-x["eH"] for x in v])) for m, v in by.items()}
        taken = [mean[m] for (rs, m) in used if rs == res and m in mean]
        free = [m for m in by if (res, m) not in used]
        for _ in range(min(n_add, len(free))):
            if taken:
                m = max(free, key=lambda k: (min(abs(mean[k] - t) for t in taken), -k))
            else:
                m = max(free, key=lambda k: (abs(mean[k] - np.mean(list(mean.values()))), -k))
            free.remove(m)
            taken.append(mean[m])
            fr = sorted(by[m], key=lambda x: x["frame"])
            j = np.unique(np.round(np.linspace(0, len(fr) - 1, min(max(repeat, 1), len(fr)))).astype(int))
            picks += [fr[t] for t in j]
    return picks, max(int(r["conf"]) for r in rows) + 1


def rotatable_dihedrals(symbols, Y):
    """[(a, b, c, d)] (0-based): one dihedral per rotatable bond b–c (single bond between two heavy atoms that both
    have another heavy neighbour, not in a ring; aryl–aryl, N–aryl, aryl–C(sp³) …), a and d the heavy neighbours with
    the lowest index. These torsions are frozen in the partial relaxation (--relax)."""
    from .filmunits import bonds
    B = bonds(list(symbols), np.asarray(Y, float))
    heavy = np.array([s != "H" for s in symbols])
    nb = [[int(j) for j in np.where(B[i])[0] if heavy[j]] for i in range(len(symbols))]

    def in_ring(i, j):
        seen, st = {i}, [i]
        while st:
            a = st.pop()
            for b in nb[a]:
                if (a, b) in ((i, j), (j, i)) or b in seen:
                    continue
                if b == j:
                    return True
                seen.add(b)
                st.append(b)
        return False

    out = []
    for i in range(len(symbols)):
        if not heavy[i]:
            continue
        for j in nb[i]:
            if j <= i or len(nb[i]) < 2 or len(nb[j]) < 2:
                continue
            if in_ring(i, j):
                continue
            a = min(k for k in nb[i] if k != j)
            d = min(k for k in nb[j] if k != i)
            out.append((a, i, j, d))
    return out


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
    nn = 1.0 / np.mean([1.0/len(v) for v in rep])
    sd = float(np.sqrt(np.sum(fl ** 2) / sum(len(v) - 1 for v in rep)))
    ss = float(means.std(ddof=1))
    return {"molecules": len(rep), "frames_min": m, "sigma_dyn_eV": sd, "sigma_static_eV": ss,
            "variance_corrected_eV2": float(ss**2-sd**2/nn),
            "unresolved": bool(ss**2 <= sd**2/nn), "frames_effective": float(nn),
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
                      embed=0.0, z_period=None, embed_states=("neutral", "cation", "anion"), start=0, relax=False, hole_only=False):
    """conf_xxx/{neutral,cation,anion}.gjf (independent single points at the MD geometry), conformers.csv and
    run_all_conf.bat (g16 for every job, finished ones skipped). embed > 0 (Å): also <state>_emb.gjf with the neutral
    ESP charges of the surrounding molecules as point charges (Charge keyword; electrostatic embedding, no
    polarization): the IP / EA of each molecule in its own conformation and environment, as the OLED workflow of AMS
    or QuantumPatch compute them. relax (v2.2): also <state>_rlx.gjf, the neutral optimized with the torsions of
    the rotatable bonds frozen at the MD values (opt=modredundant) and the ions at that geometry (geom=check). All
    new jobs print ESP charges (pop=chelpg) for --conf-polarize."""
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
                if hole_only and st=="anion":
                    continue
                write_gjf(os.path.join(d, f"{st}.gjf"),
                          [dict(chk=f"{st}.chk", nproc=nproc, mem=mem, route=f"# {lvl} nosymm scf=tight pop=chelpg",
                                title=f"conf {c} {st}: frame {r['frame']} molecule {r['mol']} ({r['res']})",
                                charge=q, mult=mult, atoms=atoms, tail=tail)])
            if embed:
                pc = environment_charges(cache[r["frame"]], r["mol"], boxes[r["frame"]], species, embed)
                if hole_only and not pc:
                    raise ValueError("no embedding charges inside radius")
                pct = "\n".join(f"{x:14.6f}{y:14.6f}{z:14.6f}{q:12.6f}" for x, y, z, q in pc)
                for st, q, mult in STATES:
                    if st in embed_states:
                        write_gjf(os.path.join(d, f"{st}_emb.gjf"),
                                  [dict(chk=f"{st}_emb.chk", nproc=nproc, mem=mem,
                                        route=f"# {lvl} nosymm scf=tight charge pop=chelpg",
                                        title=f"conf {c} {st} embedded ({len(pc) // max(len(sym), 1)} molecule copies "
                                              f"within {embed:g} A)", charge=q, mult=mult, atoms=atoms,
                                        tail=pct + ("\n\n" + tail if tail.strip() else ""))])
            if relax:
                dih = rotatable_dihedrals(sym, m["X"])
                mod = "\n".join(f"D {a + 1} {b + 1} {c_ + 1} {d_ + 1} F" for a, b, c_, d_ in dih)
                write_gjf(os.path.join(d, "neutral_rlx.gjf"),
                          [dict(chk="neutral_rlx.chk", nproc=nproc, mem=mem,
                                route=f"# {lvl} nosymm opt=(modredundant,maxcycles=300) scf=tight pop=chelpg",
                                title=f"conf {c} neutral: partial relaxation, {len(dih)} torsions frozen at the MD "
                                      "values", charge=0, mult=1, atoms=atoms,
                                tail=(mod + "\n\n" if mod else "") + tail)])
                for st, q, mult in STATES[1:]:
                    write_gjf(os.path.join(d, f"{st}_rlx.gjf"),
                              [dict(oldchk="neutral_rlx.chk", chk=f"{st}_rlx.chk", nproc=nproc, mem=mem,
                                    route=f"# {lvl} nosymm geom=check scf=tight pop=chelpg",
                                    title=f"conf {c} {st} at the partially relaxed neutral geometry", charge=q,
                                    mult=mult, tail=tail)])
            w.writerow([c, r["frame"], r["res"], r["mol"], f"{r['eH']:.5f}", f"{r['eL']:.5f}"])
    lines = ["@echo off", "setlocal", "rem G16DIR: folder of g16.exe (change if needed)",
             r"if not defined G16DIR set G16DIR=C:\G16W", "cd /d %~dp0", "set GAUSS_EXEDIR=%G16DIR%",
             "set GAUSS_SCRDIR=%~dp0scratch", "if not exist \"%GAUSS_SCRDIR%\" mkdir \"%GAUSS_SCRDIR%\"",
             "set PATH=%G16DIR%;%PATH%", "where g16 >nul 2>nul || (echo g16.exe not found: set G16DIR & exit /b 1)",
             "for /d %%D in (conf_*) do (", "  pushd %%D",
             "  for %%S in (neutral cation anion neutral_emb cation_emb anion_emb neutral_rlx cation_rlx anion_rlx) do "
             "if exist %%S.gjf (",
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
            with open(p, errors="replace") as fh:
                t = fh.read()
            end = t.rfind("Normal termination")
            if end < 0 or end < max(t.rfind(s) for s in ("SCF Done:", "Error termination", "Entering Gaussian System")):
                return None
            e = re.findall(r"SCF Done:\s+E\(\S+\)\s*=\s*(-?\d+\.\d+)", t)
            return float(e[-1]) if e else None
    return None


def read_conformers(outdir):
    """[{conf, frame, res, mol, eH, eL, IP, EA}] (eV) of the finished conformers (IP / EA None when missing)."""
    with open(os.path.join(outdir, "conformers.csv"), encoding="utf-8-sig") as fh:
        rows = list(csv.DictReader(fh))
    out = []
    for r in rows:
        d = os.path.join(outdir, f"conf_{int(r['conf']):03d}")
        E = {st + sfx: _scf(os.path.join(d, st + sfx)) for st, _, _ in STATES for sfx in ("", "_emb", "_rlx")}
        rec = {"conf": int(r["conf"]), "frame": int(r["frame"]), "res": r["res"], "mol": int(r["mol"]),
               "eH": float(r["eHOMO_EHT_eV"]), "eL": float(r["eLUMO_EHT_eV"])}
        for sfx in ("", "_emb", "_rlx"):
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


def _log_charges(d, name, n_atoms, c):
    from .interaction import read_charges
    for ext in (".log", ".out"):
        f = os.path.join(d, name + ext)
        if os.path.exists(f):
            try:
                q, kind = read_charges(f)
            except ValueError:
                raise ValueError(CONF_POL_NO_LOG.format(c=c, f=os.path.basename(f)))
            if len(q) != n_atoms:
                raise ValueError(CONF_POL_ATOMS.format(c=c, n=len(q), f=os.path.basename(f), m=n_atoms))
            return np.asarray(q, float), kind
    return None, None


def polarize(confs, outdir, frames, species, source="gas", ref="mean", R=20.0, z_period=None, on_progress=None,
             r_pol=None, only=None):
    """Conformer-specific charge redistribution of the ion in the polarizable film (v2.2). For every conformer with
    the neutral and ion outputs of the chosen source (gas: neutral/cation/anion, relax: *_rlx, env: *_emb), Δq_conf =
    q(ion) − q(neutral) from those outputs (ESP charges, else Mulliken) replaces the one Δq per species of
    site-disorder in the cluster of radius R around the same molecule in the same frame (Thole induction, as
    site-disorder), and the difference to the reference Δq is added:
        IP_x = IP + [E_cation(Δq_conf) − E_cation(Δq_ref)],   EA_x = EA − [E_anion(Δq_conf) − E_anion(Δq_ref)]
    gas / relax: the whole energy difference (static + induction); env: the induction part only (the embedded single
    point already contains the electrostatics of the conformer's own charge distribution). ref: mean (mean Δq_conf of
    the species over the conformers, same charge model: only the conformational variation) or species (Δq of
    site-disorder, consistent with the sites CSV when both come from the same kind of charges). Sets
    c[key + sfx + "_pol"] and c["d" + key + "_pol"]; returns {res: {"IP"|"EA": {n, kind, sigma_meV, ref}}}."""
    sfx_log = {"gas": "", "relax": "_rlx", "env": "_emb"}[source]
    sfx = SOURCES[source]
    cache, boxes = {}, {}
    dq = {}
    for c in confs:
        sp = species.get(c["res"])
        if sp is None:
            continue
        d = os.path.join(outdir, f"conf_{c['conf']:03d}")
        q0, kind = _log_charges(d, "neutral" + sfx_log, len(sp["symbols"]), c["conf"])
        if q0 is None:
            continue
        for key, st in (("IP", "cation"), ("EA", "anion")):
            if c.get(key + sfx) is None:
                continue
            qi, k2 = _log_charges(d, st + sfx_log, len(sp["symbols"]), c["conf"])
            if qi is not None:
                dq[(c["conf"], st)] = (qi - q0, kind if kind == k2 else f"{kind}/{k2}")
    if not dq:
        raise ValueError(CONF_POL_NONE)
    refq = {}
    for (cn, st), (v, _) in dq.items():
        res = next(c["res"] for c in confs if c["conf"] == cn)
        refq.setdefault((res, st), []).append(v)
    refq = {k: np.mean(v, axis=0) for k, v in refq.items()}
    info = {}
    todo = [c for c in confs if any((c["conf"], st) in dq for st in ("cation", "anion"))]
    if only is not None:
        todo = todo[:only]
    for i, c in enumerate(todo):
        f = c["frame"]
        if f not in cache:
            cache[f] = FE.map_film(frames[f], species)
            _, boxes[f] = FE.z_setup(cache[f], frames[f]["box"], z_period, 0.0)
        sp = species[c["res"]]
        for key, st, sign in (("IP", "cation", 1.0), ("EA", "anion", -1.0)):
            if (c["conf"], st) not in dq:
                continue
            v, kind = dq[(c["conf"], st)]
            use_sp = ref == "species" and st in sp["dq"]
            r0 = sp["dq"][st] if use_sp else refq[(c["res"], st)]
            sp2 = {k: x for k, x in sp.items() if k != "mp_ion"}
            sp2["dq"] = {st: v, st + "_ref": r0}
            sp_all = dict(species)
            sp_all[c["res"]] = sp2
            e, _ = FE.site_energies(cache[f], sp_all, c["mol"], boxes[f], R, states=(st, st + "_ref"), r_pol=r_pol)
            part = (lambda x: x["cross"] + x["pol"]) if source == "env" else (lambda x: x["total"])
            delta = part(e[st]) - part(e[st + "_ref"])
            c["d" + key + "_pol"] = sign * delta
            c[key + sfx + "_pol"] = c[key + sfx] + sign * delta
            info.setdefault(c["res"], {}).setdefault(key, {"n": 0, "kind": kind, "d": [],
                                                           "ref": "species" if use_sp else "mean"})
            info[c["res"]][key]["n"] += 1
            info[c["res"]][key]["d"].append(sign * delta)
        if on_progress:
            on_progress(f"polarization {i + 1}/{len(todo)}")
    for res in info:
        for key, x in info[res].items():
            d = np.asarray(x.pop("d"))
            x["mean_meV"] = float(1000 * d.mean())
            x["sigma_meV"] = float(1000 * d.std(ddof=1)) if len(d) > 1 else 0.0
            ds = dft_static(confs, key + sfx + "_pol", res)
            x["static"] = ds
            x["corr_with_conf"] = None
            pairs = [(c[key + sfx], c["d" + key + "_pol"]) for c in confs
                     if c["res"] == res and c.get("d" + key + "_pol") is not None]
            if len(pairs) > 2:
                a = np.asarray(pairs)
                if a[:, 0].std() > 0 and a[:, 1].std() > 0:
                    x["corr_with_conf"] = float(np.corrcoef(a[:, 0], a[:, 1])[0, 1])
    return info


def sampling_report(confs, key, res, target_eV=0.010, n_boot=2000, seed=0):
    """Bootstrap (over molecules) of the static conformational σ of the DFT conformers and of the R² of the EHT map:
    68 % interval, standard error, and the number of molecules that a standard error of target_eV would need
    (se ∝ 1/√n). None when fewer than 3 molecules have the energy."""
    by = {}
    for c in confs:
        if c["res"] == res and c.get(key) is not None:
            by.setdefault(c["mol"], []).append(c)
    mols = sorted(by)
    if len(mols) < 3:
        return None
    rng = np.random.default_rng(seed)
    multi = sum(len(v) > 1 for v in by.values()) >= 3
    sig, r2 = [], []
    for _ in range(n_boot):
        pick = rng.choice(len(mols), len(mols), replace=True)
        sel = []
        for t, i in enumerate(pick):
            sel += [dict(x, mol=(x["mol"], t)) for x in by[mols[i]]]
        if multi:
            ds = dft_static(sel, key, res)
            if ds:
                sig.append(ds["sigma_static_corr_eV"])
        else:
            v = [x[key] for x in sel]
            sig.append(float(np.std(v, ddof=1)))
        lv = "eH" if key.startswith("IP") else "eL"
        x_ = np.array([-x[lv] for x in sel])
        y_ = np.array([x[key] for x in sel])
        if x_.std() > 0 and y_.std() > 0:
            r2.append(float(np.corrcoef(x_, y_)[0, 1] ** 2))
    sig = np.asarray(sig)
    allc = [x for v in by.values() for x in v]
    base = dft_static(allc, key, res) if multi else None
    s0 = base["sigma_static_corr_eV"] if base else float(np.std([x[key] for x in allc], ddof=1))
    se = float(sig.std(ddof=1)) if len(sig) > 2 else None
    need = None
    if se is not None and se > target_eV:
        need = int(np.ceil(len(mols) * (se / target_eV) ** 2))
    return {"bootstrap95_eV": np.percentile(sig,[2.5,97.5]).tolist() if len(sig) else None,
            "boundary_fraction": float(np.mean(sig==0)) if len(sig) else None,
            "molecules": len(mols), "conformers": len(allc), "static": multi, "sigma_eV": s0,
            "sigma_lo_eV": float(np.percentile(sig, 16)) if len(sig) else None,
            "sigma_hi_eV": float(np.percentile(sig, 84)) if len(sig) else None, "se_eV": se,
            "R2_lo": float(np.percentile(r2, 16)) if r2 else None, "R2_hi": float(np.percentile(r2, 84)) if r2 else None,
            "target_eV": target_eV, "molecules_needed": need,
            "molecules_to_add": None if need is None else max(need - len(mols), 1)}


def combined_static(levels, confs, key, res, seed=0, draws=1000):
    """Static conformational σ from few DFT molecules and the EHT levels of all molecules: ΔE_m = b x_m + δ_m, with
    x = −ε(EHT) averaged over the frames. b: regression of the molecule means of the DFT energies, unbiased when the
    molecules were chosen along x; σ_map = |b| σ_x of all molecules; σ_rest: spread of the molecule means around the
    line, minus the part left by the finite number of frames. The direct σ of molecules spread over the whole x range
    is too large, and the line alone leaves δ out. Interval: 16–84%
    percentiles of a bootstrap over the molecules (narrow with few molecules: it held the true value in about 55% of
    synthetic films with 16 molecules).
    None with fewer than 4 molecules with repeated frames."""
    lv = "eH" if key.startswith("IP") else "eL"
    by, allx = {}, {}
    for c in confs:
        if c["res"] == res and c.get(key) is not None:
            by.setdefault(c["mol"], []).append((-c[lv], c[key]))
    by = [np.array(v) for v in by.values() if len(v) > 1]
    if len(by) < 4:
        return None
    for r in levels:
        if r["res"] == res:
            allx.setdefault(r["mol"], []).append(-r[lv])
    vx = float(np.var([np.mean(v) for v in allx.values()], ddof=1)) if len(allx) > 1 else 0.0
    rep = [np.asarray(v) for v in allx.values() if len(v) > 1]
    if rep:
        vx -= sum(((v - v.mean()) ** 2).sum() for v in rep) / sum(len(v) - 1 for v in rep) * float(
            np.mean([1 / len(v) for v in allx.values()]))
    vx = max(vx, 0.0)

    def fit(mols):
        X, Y = np.array([v[:, 0].mean() for v in mols]), np.array([v[:, 1].mean() for v in mols])
        b = float(np.polyfit(X, Y, 1)[0]) if np.ptp(X) > 1e-9 else 0.0
        d = Y - Y.mean() - b * (X - X.mean())
        w = [((v[:, 1] - v[:, 1].mean()) - b * (v[:, 0] - v[:, 0].mean())) for v in mols]
        vw = sum((x ** 2).sum() for x in w) / sum(len(x) - 1 for x in w)
        return b, float((d ** 2).sum() / max(len(mols) - 2, 1) - vw * np.mean([1 / len(v) for v in mols]))
    b, rest = fit(by)
    rng = np.random.default_rng(seed)
    boot = []
    for _ in range(draws):
        pick = rng.integers(0, len(by), len(by))
        if len(set(pick)) > 2:
            b_, r_ = fit([by[k] for k in pick])
            boot.append(max(b_ * b_ * vx + r_, 0.0) ** 0.5)
    lo, hi = np.percentile(boot, [16, 84]) if boot else (np.nan, np.nan)
    return {"b": b, "sigma_map_eV": abs(b) * vx ** 0.5, "sigma_rest_eV": max(rest, 0.0) ** 0.5,
            "rest_unresolved": rest <= 0, "sigma_static_eV": (b * b * vx + max(rest, 0.0)) ** 0.5,
            "sigma_lo_eV": float(lo), "sigma_hi_eV": float(hi), "molecules": len(by),
            "frames_min": min(len(v) for v in by)}


def calibrate(levels, confs, model="map", seed=0, r2_min=None, source="gas", pol=False):
    """Per species: fits IP vs −ε_HOMO and EA vs −ε_LUMO, each over the conformers that have that energy (hole-only
    sets have no anion jobs); adds dE_cation (= ΔIP) and dE_anion (= −ΔEA) to every record of `levels` (deviation
    from the species mean). model: map (linear EHT → DFT map), gauss (per-molecule static offsets drawn from a
    Gaussian of the DFT static σ, constant over the frames: when the EHT levels do not follow the DFT energies),
    combined (map with the slope between molecules plus a per-molecule offset for the part the EHT levels miss, see
    combined_static; only on request), auto (gauss where R² < r2_min and the DFT static σ is known, else map). source: gas (gas-phase single points) or env
    (embedded single points minus the site-disorder shift, see attach_environment) or relax (partially relaxed
    single points, v2.2); pol: the values with the polarization correction of polarize(). Returns {res: {"IP": fit,
    "EA": fit, "model": …}}."""
    r2_min = CONF_R2_MIN if r2_min is None else r2_min
    sfx = SOURCES[source] + ("_pol" if pol else "")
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
            f["source"] = source + ("+pol" if pol else "")
            fr[key] = f
            ds = dft_static(confs, ck, res)
            weak = f["R2"] is None or f["R2"] < r2_min
            if model == "combined":
                cs = combined_static(levels, confs, ck, res, seed)
                if cs is None:
                    raise ValueError(CONF_NO_COMBINED.format(res=res, key=key))
                m = np.mean([-r[lv] for r in rr])
                off = {}
                for r in rr:
                    if r["mol"] not in off:
                        off[r["mol"]] = float(rng.normal(0.0, cs["sigma_rest_eV"]))
                    r[st] = sign * (cs["b"] * (-r[lv] - m) + off[r["mol"]])
                fr["model"][key] = dict(cs, kind="combined", seed=seed)
                continue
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
        rep = [np.asarray(x) for x in by.values() if len(x)>1]
        if len(rep) >= 2:
            dyn = sum(float(np.sum((x-x.mean())**2)) for x in rep)/sum(len(x)-1 for x in rep)
            var = float(np.var([x.mean() for x in rep],ddof=1))
            signed = float(var - dyn*np.mean([1/len(x) for x in rep]))
            out.update(sigma_static_eV=var**.5, sigma_dyn_eV=dyn**.5,
                       sigma_static_corr_eV=max(signed,0.)**.5,
                       unresolved=signed<=0, variance_corrected_eV2=signed)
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
