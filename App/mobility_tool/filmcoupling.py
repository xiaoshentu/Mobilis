"""Transfer integrals of all neighbouring molecules of a (doped) amorphous film, over several MD frames.

Neighbours: shortest heavy-atom distance < cutoff, periodic in x and y (the film is a slab). Couplings with the
built-in EHT (J_eff, Löwdin-corrected for the overlap), either on the rigid reference geometry superposed onto each
molecule ("qm", default: only the packing varies) or on the MD coordinates ("md": also intramolecular motion).
Hosts and guests of a doped film are handled together (different species may couple).

Statistics:
    distribution of log10|J|, ⟨J²⟩ per pair type (host–host, host–guest, ...), coordination numbers
    distance dependence  ln|J| = a − β d  (d: shortest heavy-atom distance)
    off-diagonal disorder: std of ln J² over the neighbour pairs; GDM Σ = std(ln J²)/√2 (Bässler: the pair overlap
        parameter Γ_ij = Γ_i + Γ_j, Σ the width of Γ_i)
    dynamic disorder (several frames, pairs followed through the trajectory): σ_J / |⟨J⟩| per pair, and the
        coherence ratio ⟨J⟩²/⟨J²⟩ (1 = static coupling; ≪ 1 = coupling dominated by fluctuations). Hopping rates
        need ⟨J²⟩ (non-adiabatic regime), not ⟨J⟩²: Troisi & Orlandi, PRL 96, 086601 (2006).
Optional calibration: a few representative dimers with Gaussian (projection method, J_DFT ≈ k·J_EHT per carrier).
The pair CSV uses the molecule indices of site-disorder (same --species), the input of a KMC with computed energies.
"""
import csv
import json
import os
import re

import numpy as np

from . import filmexc as FE

LN10 = np.log(10)


# ---------------------------------------------------------------------------------------------- geometry
def superpose(mols, species):
    """Rigid fit of each species' reference (centred) onto every molecule: X ≈ Y·Rᵀ + t. Adds R, t, rmsd."""
    from .morphology import kabsch_batch
    for res in {m["res"] for m in mols}:
        idx = [k for k, m in enumerate(mols) if m["res"] == res]
        Y = np.asarray(species[res]["Y"], float)
        Yc = Y - Y.mean(0)
        R, t, rmsd = kabsch_batch(np.array([mols[k]["X"] for k in idx]), Yc)
        for k, Rk, tk, r in zip(idx, R, t, rmsd):
            mols[k].update(R=Rk, t=tk, rmsd=float(r))
    return mols


RMSD_QM_MAX = 0.5     # Å: beyond this the rigid reference no longer represents the MD molecule (flexible molecules)
QM_BAD_FRAC = 0.10    # auto: a species keeps the reference geometry if at most this fraction of molecules exceed it


def choose_geometry(rmsd_by_res, geometry, thr=RMSD_QM_MAX, frac=QM_BAD_FRAC):
    """Residues that use the superposed reference geometry. geometry "qm": all, "md": none, "auto": a residue keeps
    the reference only if at most `frac` of its molecules (all frames) deviate from it by more than `thr` Å RMSD.
    For flexible molecules (e.g. TAPC: aryl torsions) the rigid reference clashes with the neighbours and gives
    site energies and couplings that are wrong by eV. Returns (set of residues, {res: report})."""
    if geometry not in ("qm", "md", "auto"):
        raise ValueError("geometry: qm, md or auto")
    use, rep = set(), {}
    for res, v in rmsd_by_res.items():
        v = np.asarray(v, float)
        f = float(np.mean(v > thr)) if len(v) else 0.0
        q = geometry == "qm" or (geometry == "auto" and f <= frac)
        rep[res] = {"rmsd_median_A": float(np.median(v)) if len(v) else 0.0,
                    "rmsd_max_A": float(v.max()) if len(v) else 0.0, "frac_above": f, "geometry": "qm" if q else "md"}
        if q:
            use.add(res)
    return use, rep


def superposed_coords(m, species):
    """Reference geometry of m's species placed on molecule m (after superpose)."""
    Y = np.asarray(species[m["res"]]["Y"], float)
    return (Y - Y.mean(0)) @ m["R"].T + m["t"]


def wrap_offsets(mols, box):
    """Integer x, y (and z for a z-periodic 4-row box) offsets that bring each centroid into the cell (pairs keep
    their identity across frames when a molecule crosses the boundary)."""
    Bf = np.asarray(box, float)
    B = Bf[:2, :2]
    inv = np.linalg.inv(B)
    for m in mols:
        f = m["c"][:2] @ inv
        kz = int(np.floor(m["c"][2] / Bf[3][2])) if len(Bf) == 4 else 0
        m["wrap"] = np.r_[np.floor(f).astype(int), kz]
    return mols


def neighbour_pairs(mols, species, box, cutoff=4.0):
    """Pairs with shortest heavy-atom distance < cutoff, periodic in x, y (and z for a 4-row box, see z_setup).
    Returns [(i, j, (na, nb, nc), shift_vector, d_min)], i < j or i == j with a non-zero image."""
    box = np.asarray(box, float)
    heavy = {r: np.array([e != "H" for e in s["symbols"]]) for r, s in species.items()}
    rad = max(float(np.linalg.norm(m["X"] - m["c"], axis=1).max()) for m in mols)
    lim = cutoff + 2 * rad
    a, b = box[0], box[1]
    na = int(np.ceil(lim / max(np.linalg.norm(a[:2]), 1e-9))) + 1
    nb = int(np.ceil(lim / max(np.linalg.norm(b[:2]), 1e-9))) + 1
    if len(box) == 4:
        c = box[3]
        nc = int(np.ceil(lim / max(np.linalg.norm(c), 1e-9))) + 1
        ints = [(p, q, r) for p in range(-na, na + 1) for q in range(-nb, nb + 1) for r in range(-nc, nc + 1)]
        S = np.array([p * a + q * b + r * c for p, q, r in ints])
    else:
        ints = [(p, q, 0) for p in range(-na, na + 1) for q in range(-nb, nb + 1)]
        S = np.array([p * a + q * b for p, q, _ in ints])
    C = np.array([m["c"] for m in mols])
    H = [m["X"][heavy[m["res"]]] for m in mols]
    out = []
    for i in range(len(mols)):
        d = C[None, i:, :] + S[:, None, :] - C[i]
        s_, jj = np.nonzero(np.linalg.norm(d, axis=-1) < lim)
        for s, jr in zip(s_, jj):
            j = i + jr
            if j == i and ints[s] <= (0, 0, 0):
                continue
            Bm = H[j] + S[s]
            dmin = float(np.sqrt(((H[i][:, None, :] - Bm[None]) ** 2).sum(-1).min()))
            if dmin < cutoff:
                out.append((i, j, ints[s], S[s], dmin))
    return out


# ---------------------------------------------------------------------------------------------- couplings
class EHTCoupler:
    """EHT J_eff (eV) for a pair; reference monomers cached per species, MD monomers per molecule and frame."""

    def __init__(self, species, geometry="qm", pi=False, n_orb=1):
        from .eht import monomer
        if geometry not in ("qm", "md", "auto"):
            raise ValueError("geometry: qm, md or auto")
        if n_orb < 1 or (n_orb > 1 and pi):
            raise ValueError("--orbitals: 1 or more, and not together with --pi")
        self.sp, self.geometry, self.pi, self.n_orb = species, geometry, pi, n_orb
        self.qm_res = set(species) if geometry == "qm" else set()     # auto: set by film_couplings
        self.ref = {}
        for r, s in species.items():
            Y = np.asarray(s["Y"], float)
            Yc = Y - Y.mean(0)
            self.ref[r] = (Yc, monomer(list(s["symbols"]), Yc))
        self.warnings = set()
        self.counts = {}
        for r, (_, A) in self.ref.items():          # degenerate frontier orbitals: J depends on the arbitrary mix
            e, h = A["e"], A["nocc"] - 1
            for lab, a_, b_ in (("HOMO", e[h], e[h - 1]), ("LUMO", e[h + 1], e[h + 2])):
                if abs(a_ - b_) < 0.01 and n_orb == 1:
                    self.warnings.add(f"{r}：{lab} (近) 简并 (EHT，Δ = {1000 * abs(a_ - b_):.0f} meV)，单个轨道的 J 没有确定"
                                      "意义；这种分子应对简并轨道组求 Σ|J|² (DFT 并处理简并)")

    def __call__(self, mols, i, j, shift):
        from .eht import build_basis, eht_transfer_integrals, monomer, rotate_coefficients
        mi, mj = mols[i], mols[j]
        si, sj = list(self.sp[mi["res"]]["symbols"]), list(self.sp[mj["res"]]["symbols"])
        if mi["res"] in self.qm_res and mj["res"] in self.qm_res:
            Yi, Ai = self.ref[mi["res"]]
            Yj, Aj = self.ref[mj["res"]]
            Rrel = mi["R"].T @ mj["R"]
            Yb = Yj @ Rrel.T + (mj["t"] + shift - mi["t"]) @ mi["R"]
            mb = dict(Aj, shells=build_basis(sj, Yb)[0], C=rotate_coefficients(Aj["shells"], Aj["C"], Rrel))
            r = eht_transfer_integrals([(s, *p) for s, p in zip(si, Yi)], [(s, *p) for s, p in zip(sj, Yb)],
                                       esd=False, _mono_a=Ai, _mono_b=mb, pi=self.pi, n_orb=self.n_orb)
        else:
            Xa = superposed_coords(mi, self.sp) if mi["res"] in self.qm_res else mi["X"]
            Xb = (superposed_coords(mj, self.sp) if mj["res"] in self.qm_res else mj["X"]) + shift
            ma = monomer(si, Xa)
            mb = monomer(sj, Xb)
            r = eht_transfer_integrals([(s, *p) for s, p in zip(si, Xa)], [(s, *p) for s, p in zip(sj, Xb)],
                                       esd=False, _mono_a=ma, _mono_b=mb, pi=self.pi, n_orb=self.n_orb)
        for w in r.get("warnings", []):          # same message with other numbers (each MD molecule): count once
            k = re.sub(r"[-+]?\d+(\.\d+)?", "#", w)
            first, n = self.counts.get(k, (w, 0))
            self.counts[k] = (first, n + 1)
        key = "J_multi_meV" if self.n_orb > 1 else "J_eff_meV"
        return r["results"]["HOMO"][key] / 1000, r["results"]["LUMO"][key] / 1000


def film_couplings(frames, species, residues=None, cutoff=4.0, geometry="qm", pi=False, max_pairs=0, seed=5,
                   on_progress=None, z_period=None, trim=0.0, n_orb=1):
    """All neighbour pairs of every frame with EHT J. Returns (records, info).
    record: frame, i, j, res_i, res_j, image (na, nb, nc), key (pair identity across frames), r (centroid distance),
    dx, dy, dz (centroid vector i → j), d_min, J_hole, J_electron (eV). z_period / trim as in site-disorder
    (filmexc.z_setup); i, j are indices of the full film."""
    rng = np.random.default_rng(seed)
    eht = EHTCoupler(species, geometry, pi, n_orb)
    recs, info = [], {"frames": len(frames), "rmsd_max_A": 0.0, "molecules": [], "boxes": [],
                      "z_interface_dmin_A": None, "orbitals": n_orb}
    prep, rms = [], {}
    for f, fr in enumerate(frames):
        mols = FE.map_film(fr, species)
        zrep = {}
        keep, box = FE.z_setup(mols, fr["box"], z_period, trim, zrep)
        if zrep:
            info.setdefault("z_auto", []).append(zrep)
        orig = [int(k) for k in keep]
        mols = [mols[k] for k in keep]
        info["boxes"].append(box.tolist())
        superpose(mols, species)
        wrap_offsets(mols, box)
        for m in mols:
            rms.setdefault(m["res"], []).append(m["rmsd"])
        info["rmsd_max_A"] = max(info["rmsd_max_A"], max(m["rmsd"] for m in mols))
        info["molecules"].append(len(mols))
        info.setdefault("kept", []).append(orig)
        prep.append((mols, box, orig))
    eht.qm_res, info["geometry_report"] = choose_geometry(rms, geometry)
    for f, (mols, box, orig) in enumerate(prep):
        sel = list(range(len(mols))) if residues is None else [k for k, m in enumerate(mols) if m["res"] in residues]
        sub = set(sel)
        allp = neighbour_pairs(mols, species, box, cutoff)
        zi = [p[4] for p in allp if p[2][2] != 0]             # contacts across the z-period (stacking interface)
        if zi:
            info["z_interface_dmin_A"] = min(zi + ([info["z_interface_dmin_A"]] if info["z_interface_dmin_A"] else []))
        prs = [p for p in allp if p[0] in sub and p[1] in sub]
        if max_pairs and len(prs) > max_pairs:
            prs = [prs[k] for k in sorted(rng.choice(len(prs), max_pairs, replace=False))]
        for k, (i, j, img, sh, dmin) in enumerate(prs):
            if on_progress and (k % 200 == 0 or k == len(prs) - 1):
                on_progress(f"frame {f + 1}/{len(frames)}: pair {k + 1}/{len(prs)}")
            jh, je = eht(mols, i, j, sh)
            v = mols[j]["c"] + sh - mols[i]["c"]
            w = tuple(int(x) for x in np.asarray(img) + mols[j]["wrap"] - mols[i]["wrap"])
            recs.append({"frame": f, "i": orig[i], "j": orig[j], "res_i": mols[i]["res"], "res_j": mols[j]["res"],
                         "image": tuple(int(x) for x in img), "key": (orig[i], orig[j]) + w, "r": float(np.linalg.norm(v)),
                         "dx": float(v[0]), "dy": float(v[1]), "dz": float(v[2]), "d_min": dmin,
                         "J_hole": float(jh), "J_electron": float(je), "n_orb": n_orb})
    info["warnings"] = sorted(eht.warnings) + [w if n == 1 else f"{w} (共 {n} 对)" for w, n in eht.counts.values()]
    info["geometry"] = geometry
    info["cutoff_A"] = cutoff
    return recs, info


# ---------------------------------------------------------------------------------------------- statistics
CARRIERS = ("hole", "electron")


def pair_type(r):
    return "–".join(sorted((r["res_i"], r["res_j"])))


def coupling_stats(recs, carrier, jmin=1e-6):
    """Distribution of the couplings of one carrier: overall and per pair type."""
    J = np.array([r[f"J_{carrier}"] for r in recs])
    out = {"carrier": carrier, "n_pairs": len(recs)}

    def block(Jx, d):
        a = np.abs(Jx)
        ok = a > jmin
        lnJ2 = np.log(a[ok] ** 2)
        res = {"n": int(len(Jx)), "rms_meV": 1000 * float(np.sqrt(np.mean(Jx ** 2))) if len(Jx) else None,
               "median_abs_meV": 1000 * float(np.median(a)) if len(Jx) else None,
               "max_abs_meV": 1000 * float(a.max()) if len(Jx) else None,
               "frac_above_1meV": float(np.mean(a > 1e-3)) if len(Jx) else None,
               "frac_above_10meV": float(np.mean(a > 1e-2)) if len(Jx) else None}
        if ok.sum() > 2:
            res["std_lnJ2"] = float(lnJ2.std(ddof=1))
            res["Sigma_GDM"] = res["std_lnJ2"] / np.sqrt(2)
            res["mean_log10_abs"] = float(np.mean(np.log10(a[ok])))
            res["std_log10_abs"] = float(np.std(np.log10(a[ok]), ddof=1))
        if ok.sum() > 5 and np.ptp(d[ok]) > 0.3:
            p = np.polyfit(d[ok], np.log(a[ok]), 1)
            res["beta_per_A"] = float(-p[0])
            res["J_at_3p5A_meV"] = 1000 * float(np.exp(np.polyval(p, 3.5)))
        return res
    d = np.array([r["d_min"] for r in recs])
    out["all"] = block(J, d)
    out["types"] = {}
    for t in sorted({pair_type(r) for r in recs}):
        m = np.array([pair_type(r) == t for r in recs])
        out["types"][t] = block(J[m], d[m])
    return out


def coordination(recs, n_mols, jmin=1e-3, carrier="hole"):
    """Neighbours per molecule (geometric) and with |J| > jmin, averaged over frames. n_mols[f]: number of molecules
    (indices 0 … n − 1) or the list of molecule indices kept in frame f."""
    frames = sorted({r["frame"] for r in recs})
    geo, strong = [], []
    for f in frames:
        ids = list(range(n_mols[f])) if np.isscalar(n_mols[f]) else list(n_mols[f])
        pos = {m: k for k, m in enumerate(ids)}
        g = np.zeros(len(ids), int)
        s = np.zeros(len(ids), int)
        for r in recs:
            if r["frame"] != f:
                continue
            for m in (r["i"], r["j"]):
                if m not in pos:
                    continue
                g[pos[m]] += 1
                if abs(r[f"J_{carrier}"]) > jmin:
                    s[pos[m]] += 1
        geo.append(g)
        strong.append(s)
    g, s = np.concatenate(geo), np.concatenate(strong)
    return {"mean": float(g.mean()), "std": float(g.std()), "mean_strong": float(s.mean()),
            "isolated_frac": float(np.mean(s == 0)), "jmin_meV": 1000 * jmin, "carrier": carrier}


def dynamic_disorder(recs, carrier, min_frames=None):
    """Pairs present in at least min_frames frames (default: all frames): σ_J/|⟨J⟩| and ⟨J⟩²/⟨J²⟩."""
    nf = len({r["frame"] for r in recs})
    if nf < 2:
        return None
    min_frames = min_frames or nf
    by = {}
    for r in recs:
        by.setdefault(r["key"], []).append(r[f"J_{carrier}"])
    rows = [np.asarray(v) for v in by.values() if len(v) >= min_frames]
    if not rows:
        return {"carrier": carrier, "frames": nf, "n_pairs": 0}
    m = np.array([v.mean() for v in rows])
    s = np.array([v.std(ddof=1) for v in rows])
    J2 = np.array([np.mean(v ** 2) for v in rows])
    big = np.abs(m) > 1e-3
    ratio = s[big] / np.abs(m[big])
    coh = m ** 2 / np.maximum(J2, 1e-30)
    w = J2 / J2.sum()
    return {"carrier": carrier, "frames": nf, "n_pairs": len(rows), "n_pairs_total": len(by),
            "persistent_frac": len(rows) / len(by),
            "median_sigma_over_mean": float(np.median(ratio)) if big.any() else None,
            "median_sigma_meV": 1000 * float(np.median(s)),
            "coherence_J2_weighted": float((w * coh).sum()),
            "median_coherence": float(np.median(coh)),
            "rms_J_meV": 1000 * float(np.sqrt(J2.mean())), "rms_meanJ_meV": 1000 * float(np.sqrt(np.mean(m ** 2)))}


# ---------------------------------------------------------------------------------------------- calibration
def pick_calibration(recs, n=20, jmin=1e-3):
    """n pairs spread evenly over the range of |J_h| + |J_e| above jmin."""
    tot = np.array([abs(r["J_hole"]) + abs(r["J_electron"]) for r in recs])
    cand = np.where(tot > jmin)[0]
    cand = cand[np.argsort(tot[cand])]
    if len(cand) <= n:
        return sorted(int(k) for k in cand)
    return sorted(int(k) for k in cand[np.unique(np.round(np.linspace(0, len(cand) - 1, n)).astype(int))])


def frame_setup(frames, species, z_period=None, trim=0.0, geometry="auto"):
    """Cells (with the z vector of z_setup) and the geometry report of film_couplings, without the couplings: what
    --export-dimers needs when the pairs are read from an earlier CSV."""
    boxes, rms = [], {}
    for fr in frames:
        mols = FE.map_film(fr, species)
        keep, box = FE.z_setup(mols, fr["box"], z_period, trim)
        boxes.append(box.tolist())
        sub = [mols[k] for k in keep]
        superpose(sub, species)
        for m in sub:
            rms.setdefault(m["res"], []).append(m["rmsd"])
    _, rep = choose_geometry(rms, geometry)
    return boxes, rep


def write_dimer_runner(outdir):
    """run_all_dimers.bat (GBK, CRLF): every pair_xxxxx folder, dimer_A / _B / _AB with g16 and formchk; folders whose
    .fchk exist are skipped, so the batch can be restarted."""
    lines = ["@echo off", "setlocal",
             "rem G16DIR: folder of g16.exe (change if needed)",
             r"if not defined G16DIR set G16DIR=C:\G16W",
             "cd /d %~dp0",
             "set GAUSS_EXEDIR=%G16DIR%",
             "set GAUSS_SCRDIR=%~dp0scratch",
             "if not exist \"%GAUSS_SCRDIR%\" mkdir \"%GAUSS_SCRDIR%\"",
             "set PATH=%G16DIR%;%PATH%",
             "where g16 >nul 2>nul || (echo g16.exe not found: set G16DIR & exit /b 1)",
             "for /d %%D in (pair_*) do (",
             "  pushd %%D",
             "  for %%S in (dimer_A dimer_B dimer_AB) do (",
             "    if not exist %%S.fchk (",
             "      echo ---- %%D %%S ----",
             "      g16 %%S.gjf %%S.out",
             "      if exist %%S.chk formchk %%S.chk %%S.fchk",
             "    )",
             "  )",
             "  popd",
             ")",
             "echo all dimer jobs done"]
    p = os.path.join(outdir, "run_all_dimers.bat")
    with open(p, "wb") as fh:
        fh.write(("\r\n".join(lines) + "\r\n").encode("gbk"))
    return p


def export_dimers(outdir, frames, species, recs, idx, method="B3LYP", basis="6-31G(d)", nproc=8, mem="8GB",
                  boxes=None, qm_res=None, engine="gaussian", adf_style="ams"):
    """Reference inputs for the chosen pair records, with the geometry used by the EHT (residues in qm_res, default
    all: superposed reference; others: MD coordinates). engine "gaussian": projection method (pair_00012/dimer_A,
    _B, _AB + run_all_dimers.bat); "adf": fragment method, one batch_adf.sh / .run for all pairs (results
    pair_00012_full.*); method / basis are then the ADF functional / basis (e.g. PW91 / TZP)."""
    from .gaussian_io import write_xyz
    from .transfer_integral import generate_ti_inputs
    made, cache, entries = [], {}, []
    for k in idx:
        r = recs[k]
        f = r["frame"]
        if f not in cache:
            mols = FE.map_film(frames[f], species)
            superpose(mols, species)
            cache[f] = mols
        mols = cache[f]
        box = np.asarray(frames[f]["box"], float)
        sh = r["image"][0] * box[0] + r["image"][1] * box[1]
        if len(r["image"]) > 2 and r["image"][2]:
            if boxes is None:
                raise ValueError("z-periodic pairs: pass the boxes of film_couplings (info['boxes'])")
            sh = sh + r["image"][2] * np.asarray(boxes[f], float)[3]
        geo = []
        for m, s in ((mols[r["i"]], 0 * sh), (mols[r["j"]], sh)):
            if qm_res is None or m["res"] in qm_res:
                geo.append(superposed_coords(m, species) + s)
            else:
                geo.append(np.asarray(m["X"], float) + s)
        d = os.path.join(outdir, f"pair_{k:05d}")
        os.makedirs(d, exist_ok=True)
        si, sj = species[r["res_i"]]["symbols"], species[r["res_j"]]["symbols"]
        atoms = [(s, *p) for s, p in zip(si, geo[0])] + [(s, *p) for s, p in zip(sj, geo[1])]
        write_xyz(os.path.join(d, "dimer.xyz"), atoms, f"pair {k}: frame {f}, molecules {r['i']} {r['j']}")
        if engine == "adf":
            entries.append((f"pair_{k:05d}", atoms[:len(si)], atoms[len(si):]))
        else:
            generate_ti_inputs(d, dimer=os.path.join(d, "dimer.xyz"), n_a=len(si), name="dimer", method=method,
                               basis=basis, nproc=nproc, mem=mem)
        made.append(d)
    if engine == "adf":
        from .adf import generate_adf_batch
        generate_adf_batch(outdir, entries, functional=method, basis=basis, style=adf_style, prefix="batch_adf")
    else:
        write_dimer_runner(outdir)

    return made


ADF_MULTI = ("ADF TRANSFERINTEGRALS gives only the HOMO and LUMO couplings: for --orbitals > 1 use the Gaussian "
             "reference (--engine gaussian)")
_ADF_DONE = re.compile(r"^pair_(\d{5})(?:_full\.(?:txt|t21|results)|\.out)$")


def read_dimers(outdir, n, n_orb=1):
    """{record index: (J_h, J_e) eV} from finished reference jobs: Gaussian pair_xxxxx/dimer_A/B/AB.fchk
    (projection J_eff; n_orb > 1: √(ΣJ²/n²) over the n frontier orbitals of each molecule, as the EHT of
    film-couplings --orbitals n) or ADF pair_xxxxx_full.* of batch_adf (fragment-method effective V, n_orb = 1 only)."""
    from .transfer_integral import calc_transfer_integrals
    out = {}
    if not os.path.isdir(outdir):
        raise FileNotFoundError(outdir)
    names = sorted(os.listdir(outdir))
    for name in names:
        if not re.fullmatch(r"pair_\d{5}", name):
            continue
        k = int(name[5:])
        f = [os.path.join(outdir, name, f"dimer_{x}.fchk") for x in ("A", "B", "AB")]
        if k < n and all(os.path.exists(p) for p in f):
            if n_orb > 1:
                from .ti_analysis import block_coupling, from_fchk
                data = from_fchk(*f)
                out[k] = (block_coupling(data, "hole", n_orb) / 1000, block_coupling(data, "electron", n_orb) / 1000)
                continue
            r = calc_transfer_integrals(*f)
            res = r.get("results", r)
            out[k] = (res["HOMO"]["J_eff_meV"] / 1000, res["LUMO"]["J_eff_meV"] / 1000)
    adf = sorted({int(m.group(1)) for m in map(_ADF_DONE.match, names) if m} - set(out))
    if adf and n_orb > 1:
        raise ValueError(ADF_MULTI)
    if adf:
        from .adf import read_adf_transfer_integrals
        for k in adf:
            if k >= n:
                continue
            stem = os.path.join(outdir, f"pair_{k:05d}_full")
            path = os.path.join(stem + ".results", "adf.rkf") if os.path.isdir(stem + ".results") else stem + ".t21"
            try:
                res = read_adf_transfer_integrals(path)
            except (ImportError, ValueError):
                continue                                   # unfinished pair
            h, e = res.get("hole", {}), res.get("electron", {})
            if "V_meV" in h and "V_meV" in e:
                out[k] = (h["V_meV"] / 1000, e["V_meV"] / 1000)
    return out


def calibrate(recs, ref, jmin=1e-3, replace=True):
    """|J_ref| ≈ k·|J_EHT| through the origin, per carrier; scales all records (keeps J_*_eht)."""
    res = {}
    for ci, c in enumerate(CARRIERS):
        idx = [k for k, v in ref.items() if np.isfinite(v[ci]) and abs(v[ci]) > jmin]
        if len(idx) < 2:
            raise ValueError(f"{c}: fewer than 2 reference pairs with |J| > {1000 * jmin:g} meV")
        x = np.abs([recs[k].get(f"J_{c}_eht", recs[k][f"J_{c}"]) for k in idx])
        y = np.abs([ref[k][ci] for k in idx])
        k_ = float((x * y).sum() / (x * x).sum())
        ss = float(((y - y.mean()) ** 2).sum())
        res[c] = {"k": k_, "n": len(idx), "R2": 1 - float(((y - k_ * x) ** 2).sum()) / ss if ss > 0 else None,
                  "rel_err_before": float(np.mean(np.abs(x - y) / y)),
                  "rel_err_after": float(np.mean(np.abs(k_ * x - y) / y))}
    scale(recs, res["hole"]["k"], res["electron"]["k"])
    if replace:
        for k, v in ref.items():
            for ci, c in enumerate(CARRIERS):
                if np.isfinite(v[ci]):
                    recs[k][f"J_{c}"] = float(v[ci])
    return res


def calibration_advice(calib, recs, ref, n_orb=1, jmin=1e-3, n_pairs=None):
    """Quality of the EHT → DFT calibration and what to do (v2.1). Per carrier: quality (good R² ≥ 0.6, fair ≥ 0.3,
    poor), the pairs off by more than a factor of 3 after scaling (EHT and DFT |J|), R² and k without them, the
    median ratio |J_DFT|/|J_EHT| as a robust k, and advice codes:
      orbitals   poor fit with one frontier orbital: near-degenerate orbitals on two units (--orbitals 2)
      outliers   one or two pairs decide the fit (R² without them ≥ 0.6, or rises by > 0.3): check these dimers
      more       fewer than 15 usable pairs (--calib-pairs 30)
      uncertain  poor even so: the scale of the couplings is uncertain; DFT values replace the calibrated pairs
                 (default), report the mobility for k_LS and k_median"""
    out = {}
    for ci, c in enumerate(CARRIERS):
        d = calib.get(c)
        if not d:
            continue
        idx = [k for k, v in ref.items() if np.isfinite(v[ci]) and abs(v[ci]) > jmin]
        x = np.abs([recs[k].get(f"J_{c}_eht", recs[k][f"J_{c}"]) for k in idx])
        y = np.abs([ref[k][ci] for k in idx])
        k_ = d["k"]
        dev = np.abs(np.log(np.maximum(k_ * x, 1e-12) / y))
        bad = [int(i) for i in np.argsort(-dev) if dev[i] > np.log(3.0)][:3]
        r2 = d["R2"]
        q = "good" if r2 is not None and r2 >= 0.6 else ("fair" if r2 is not None and r2 >= 0.3 else "poor")
        rec = {"quality": q, "R2": r2, "k": k_, "n": d["n"],
               "k_median": float(np.median(y / np.maximum(x, 1e-12))),
               "outliers": [{"pair": int(idx[i]), "J_eht_meV": float(1000 * x[i]), "J_dft_meV": float(1000 * y[i]),
                             "ratio": float(k_ * x[i] / y[i])} for i in bad], "advice": []}
        keep = [i for i in range(len(idx)) if i not in bad]
        if bad and len(keep) >= 3:
            xk, yk = x[keep], y[keep]
            kk = float((xk * yk).sum() / (xk * xk).sum())
            ss = float(((yk - yk.mean()) ** 2).sum())
            r2k = 1 - float(((yk - kk * xk) ** 2).sum()) / ss if ss > 0 else None
            rec.update(k_without_outliers=kk, R2_without_outliers=r2k)
            if r2k is not None and (r2k >= 0.6 or (r2 is not None and r2k - r2 > 0.3)):
                rec["advice"].append("outliers")
        if q == "poor" and n_orb == 1:
            rec["advice"].append("orbitals")
        if d["n"] < 15:
            rec["advice"].append("more")
        if q == "poor" and "outliers" not in rec["advice"]:
            rec["advice"].append("uncertain")
        out[c] = rec
    return out


def scale(recs, k_hole=1.0, k_electron=1.0):
    for r in recs:
        for c, k in (("hole", k_hole), ("electron", k_electron)):
            r.setdefault(f"J_{c}_eht", r[f"J_{c}"])
            r[f"J_{c}"] = k * r[f"J_{c}_eht"]
    return recs


# ---------------------------------------------------------------------------------------------- output
def write_pairs_csv(path, recs):
    """One row per (frame, pair): molecule indices as in site-disorder, image (na, nb), image between the wrapped
    centroids (ka, kb: with i, j the identity of the pair across frames), centroid vector, couplings."""
    with open(path, "w", newline="", encoding="utf-8") as fh:
        w = csv.writer(fh)
        w.writerow(["frame", "i", "j", "res_i", "res_j", "na", "nb", "nc", "ka", "kb", "kc", "dx_A", "dy_A", "dz_A",
                    "r_A", "dmin_A", "J_hole_meV", "J_electron_meV", "n_orb"])
        for r in recs:
            img = tuple(r["image"]) + (0,) * (3 - len(r["image"]))
            key = tuple(r["key"][2:]) + (0,) * (3 - len(r["key"][2:]))
            w.writerow([r["frame"], r["i"], r["j"], r["res_i"], r["res_j"], *img, *key, f"{r['dx']:.3f}",
                        f"{r['dy']:.3f}", f"{r['dz']:.3f}", f"{r['r']:.3f}", f"{r['d_min']:.3f}",
                        f"{1000 * r['J_hole']:.4f}", f"{1000 * r['J_electron']:.4f}", r.get("n_orb", 1)])
    return path


def read_pairs_csv(path):
    recs = []
    with open(path, encoding="utf-8-sig") as stream:
        for row in csv.DictReader(stream):
            recs.append({"frame": int(row["frame"]), "i": int(row["i"]), "j": int(row["j"]), "res_i": row["res_i"],
                         "res_j": row["res_j"], "image": (int(row["na"]), int(row["nb"]), int(row.get("nc") or 0)),
                         "key": (int(row["i"]), int(row["j"]), int(row.get("ka") or row["na"]),
                                 int(row.get("kb") or row["nb"]), int(row.get("kc") or row.get("nc") or 0)),
                         "dx": float(row["dx_A"]), "dy": float(row["dy_A"]), "dz": float(row["dz_A"]),
                         "r": float(row["r_A"]), "d_min": float(row["dmin_A"]),
                         "J_hole": float(row["J_hole_meV"]) / 1000, "J_electron": float(row["J_electron_meV"]) / 1000,
                         "n_orb": int(row.get("n_orb") or 1)})
    return recs


def plot(path, recs, stats, dyn=None):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    cols = {"hole": "#3C5DA8", "electron": "#C8423B"}
    fig, axs = plt.subplots(1, 3, figsize=(10.2, 3.2))
    ax = axs[0]
    for c in CARRIERS:
        a = np.abs([r[f"J_{c}"] for r in recs])
        a = a[a > 1e-7]
        ax.hist(np.log10(1000 * a), bins=40, histtype="step", lw=1.2, color=cols[c], label=c, density=True)
    ax.set_xlabel("log₁₀ |J| / meV")
    ax.set_ylabel("density")
    ax.legend(frameon=False, fontsize=8)
    ax = axs[1]
    d = np.array([r["d_min"] for r in recs])
    for c in CARRIERS:
        a = 1000 * np.abs([r[f"J_{c}"] for r in recs])
        ax.semilogy(d, np.maximum(a, 1e-4), ".", ms=2, alpha=0.4, color=cols[c])
        s = next(x for x in stats if x["carrier"] == c)["all"]
        if s.get("beta_per_A"):
            x = np.linspace(d.min(), d.max(), 50)
            ax.semilogy(x, s["J_at_3p5A_meV"] * np.exp(-s["beta_per_A"] * (x - 3.5)), color=cols[c], lw=1,
                        label=f"{c}: β {s['beta_per_A']:.2f} Å⁻¹")
    ax.set_xlabel("shortest heavy-atom distance / Å")
    ax.set_ylabel("|J| / meV")
    ax.legend(frameon=False, fontsize=8)
    ax = axs[2]
    if dyn and any(x and x.get("n_pairs") for x in dyn):
        by = {}
        for r in recs:
            by.setdefault(r["key"], []).append(r)
        nf = len({r["frame"] for r in recs})
        for c in CARRIERS:
            v = [np.array([x[f"J_{c}"] for x in g]) for g in by.values() if len(g) >= nf]
            rr = [x.std(ddof=1) / abs(x.mean()) for x in v if abs(x.mean()) > 1e-3]
            if rr:
                ax.hist(np.clip(rr, 0, 3), bins=30, histtype="step", lw=1.2, color=cols[c], label=c)
        ax.set_xlabel("σ_J / |⟨J⟩| (pairs in all frames)")
        ax.set_ylabel("pairs")
        ax.legend(frameon=False, fontsize=8)
    else:
        n = {}
        for r in recs:
            for m in (r["i"], r["j"]):
                n[(r["frame"], m)] = n.get((r["frame"], m), 0) + 1
        ax.hist(list(n.values()), bins=np.arange(0.5, max(n.values()) + 1.5), color="0.5")
        ax.set_xlabel("neighbours per molecule")
        ax.set_ylabel("molecules")
    fig.tight_layout()
    fig.savefig(path, dpi=200)
    plt.close(fig)
    return path


def write_json(path, obj):
    def conv(o):
        if isinstance(o, (np.integer,)):
            return int(o)
        if isinstance(o, (np.floating,)):
            return float(o)
        if isinstance(o, tuple):
            return list(o)
        return str(o)
    with open(path, "w", encoding="utf-8") as fh:
        json.dump(obj, fh, ensure_ascii=False, indent=1, default=conv)
    return path
