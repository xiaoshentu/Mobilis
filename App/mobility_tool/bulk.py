"""Amorphous bulk reference of the film force field (bulk-setup, bulk-run) and film density analysis (film-density).

The density of a vapour-deposited film is only meaningful against the density the same force field gives for the
bulk glass. bulk-setup packs n molecules at a low density into a periodic box; bulk-run drives GROMACS through
    em          steepest descent
    nvt_hot     T_melt, velocities generated
    npt_comp    T_melt, 1000 bar (C-rescale): compress the loose packing into a liquid
    npt_melt    T_melt, 1 bar: equilibrate the melt
    anneal      linear cooling T_melt → T at 1 bar (records ρ(T))
    prod        T, 1 bar: density = mean over the second half, error from 5 block averages
Dispersion correction (EnerPres) is on: without it a 1.2 nm LJ cut-off gives a few % too low a density. The cooling
rate of MD (~100 K/ns) is 10⁹–10¹² times the experimental one, so the glass is slightly less dense than an
experimental one; the film made with the same force field and the same MD time scales is compared with it.

film-density reads a film .gro (film-run output) and gives the density profile above the substrate, the density of
the film interior (1.5 nm above the substrate to 1.5 nm below the film top) and the fraction of the interior farther
than 0.4 / 0.6 nm from any atom (voids), with the ratio to the bulk density from bulk.json.
"""
import json
import os
import shutil

import numpy as np

from .film import _cmd, _rot, _set_resname, molecule, write_state
from .mdsetup import topology

NA = 6.02214076e23
STAGES = ("em", "nvt_hot", "npt_comp", "npt_melt", "anneal", "prod")
MASS_EL = {"H": 1.008, "C": 12.011, "N": 14.007, "O": 15.999, "S": 32.06, "F": 18.998, "B": 10.81, "P": 30.974,
           "Si": 28.085, "Cl": 35.45, "Br": 79.904, "I": 126.904, "Ir": 192.217, "Pt": 195.08, "Zn": 65.38,
           "Cu": 63.546, "Al": 26.982}


# ------------------------------------------------------------------------------------------------------ set-up
def pack(mols, counts, rho0, rng, min_d=2.0, tries=4000):
    """Random sequential insertion (random orientation) into a cubic periodic box of density rho0 / g cm⁻³.
    min_d: smallest atom–atom distance between molecules / Å. The box grows by 5 % when a molecule does not fit."""
    from scipy.spatial import cKDTree
    order = [k for k, c in enumerate(counts) for _ in range(c)]
    rng.shuffle(order)
    mass = sum(mols[k]["M"] * c for k, c in enumerate(counts))
    L = (mass / NA / rho0 * 1e24) ** (1 / 3)                      # Å (1 cm³ = 1e24 Å³)
    for _attempt in range(30):
        placed, ok = [], True
        allx = np.zeros((0, 3))
        for k in order:
            for _ in range(tries):
                Y = mols[k]["X"] @ _rot(rng).T + rng.uniform(0, L, 3)
                Yw = Y % L
                if len(allx) == 0 or not np.isfinite(cKDTree(allx, boxsize=L).query(Yw, distance_upper_bound=min_d)[0]).any():
                    placed.append((k, Y))
                    allx = np.vstack([allx, Yw])
                    break
            else:
                ok = False
                break
        if ok:
            return placed, L
        L *= 1.05
    raise RuntimeError("could not pack the molecules (box grown 30 times)")


def setup(outdir, mols_in, counts, T=300.0, T_melt=600.0, rho0=0.3, melt_ps=1000.0, cool_ps=3000.0,
          prod_ps=2000.0, rc=1.2, seed=1):
    """mols_in: [(itp, geometry)], counts: molecules of each. Writes the box, force field, mdp and bulk.json."""
    if len(mols_in) != len(counts):
        raise ValueError("one count per molecule")
    os.makedirs(outdir, exist_ok=True)
    mols = [molecule(itp, geo) for itp, geo in mols_in]
    names = [m["name"] for m in mols]
    if len(set(names)) != len(names):
        raise ValueError(f"molecule names (first 5 characters of the moleculetype without its job suffix) must differ: {names}")
    for m in mols:
        m["itp"]["text"] = _set_resname(m["itp"]["text"], m["name"])[0]
    rng = np.random.default_rng(seed)
    placed, L = pack(mols, counts, rho0, rng)
    order = sorted(range(len(placed)), key=lambda i: placed[i][0])        # grouped by kind, as in [ molecules ]
    st = {"resname": [], "resid": [], "names": [], "X": [], "V": None, "box": np.diag([L, L, L])}
    for rid, i in enumerate(order, start=1):
        k, Y = placed[i]
        an = [ln.split()[4] for ln in _atoms(mols[k]["itp"]["text"])]
        st["resname"] += [names[k]] * len(Y)
        st["resid"] += [rid] * len(Y)
        st["names"] += an
        st["X"].append(Y)
    st["X"] = np.vstack(st["X"])
    st["V"] = np.zeros_like(st["X"])
    write_state(os.path.join(outdir, "bulk_init.gro"), st, "Mobilis bulk: loose packing")
    topology([m["itp"] for m in mols], outdir, "amorphous bulk",
             [(m["itp"]["name"], c) for m, c in zip(mols, counts)])
    for (itp, geo), m in zip(mols_in, mols):
        dst = os.path.join(outdir, os.path.basename(geo))
        if not os.path.exists(dst):
            shutil.copy(geo, dst)
    rec = {"names": names, "moltypes": [m["itp"]["name"] for m in mols], "counts": list(counts),
           "M": [m["M"] for m in mols], "T": T, "T_melt": T_melt, "rho0": rho0, "melt_ps": melt_ps,
           "cool_ps": cool_ps, "prod_ps": prod_ps, "rc": rc, "seed": seed, "box0_nm": L / 10, "done": [],
           "status": "setup"}
    write_mdp(outdir, rec)
    json.dump(rec, open(os.path.join(outdir, "bulk.json"), "w"), indent=1)
    _scripts(outdir)
    return rec


def _atoms(text):
    from .film import _atom_lines
    return _atom_lines(text)


def write_mdp(outdir, rec):
    rc, T, Tm = rec["rc"], rec["T"], rec["T_melt"]
    common = (f"cutoff-scheme = Verlet\npbc = xyz\ncoulombtype = PME\nrcoulomb = {rc}\nrvdw = {rc}\n"
              "DispCorr = EnerPres\nnstcalcenergy = 100\nnstenergy = 500\nnstlog = 5000\n")
    md = "integrator = md\ndt = 0.002\nconstraints = h-bonds\ntcoupl = V-rescale\ntc-grps = System\ntau-t = 0.5\n"
    npt = "pcoupl = C-rescale\npcoupltype = isotropic\ntau-p = 2.0\ncompressibility = 4.5e-5\n"
    ns = lambda ps: int(round(ps / 0.002))  # noqa: E731
    txt = {
        "em": "; Mobilis bulk-run: energy minimisation\nintegrator = steep\nnsteps = 5000\nemtol = 500\n"
              "constraints = none\n" + common,
        "nvt_hot": f"; Mobilis bulk-run: {Tm:g} K, velocities generated\n" + md + f"nsteps = {ns(50)}\n"
                   f"ref-t = {Tm:g}\ngen-vel = yes\ngen-temp = {Tm:g}\ngen-seed = {rec['seed']}\n"
                   "continuation = no\n" + common,
        "npt_comp": f"; Mobilis bulk-run: compression at {Tm:g} K and 1000 bar\n" + md + f"nsteps = {ns(rec['melt_ps'])}\n"
                    f"ref-t = {Tm:g}\ncontinuation = yes\n" + npt + "ref-p = 1000\n" + common,
        "npt_melt": f"; Mobilis bulk-run: melt at {Tm:g} K, 1 bar\n" + md + f"nsteps = {ns(rec['melt_ps'])}\n"
                    f"ref-t = {Tm:g}\ncontinuation = yes\n" + npt + "ref-p = 1\n" + common,
        "anneal": f"; Mobilis bulk-run: cooling {Tm:g} → {T:g} K in {rec['cool_ps']:g} ps, 1 bar\n" + md
                  + f"nsteps = {ns(rec['cool_ps'])}\nref-t = {Tm:g}\ncontinuation = yes\nannealing = single\n"
                  f"annealing-npoints = 2\nannealing-time = 0 {rec['cool_ps']:g}\nannealing-temp = {Tm:g} {T:g}\n"
                  + npt + "ref-p = 1\n" + common,
        "prod": f"; Mobilis bulk-run: glass at {T:g} K, 1 bar (density)\n" + md + f"nsteps = {ns(rec['prod_ps'])}\n"
                f"ref-t = {T:g}\ncontinuation = yes\nnstxout-compressed = 5000\n" + npt + "ref-p = 1\n" + common,
    }
    for k, v in txt.items():
        with open(os.path.join(outdir, f"{k}.mdp"), "w") as fh:
            fh.write(v)


def _scripts(outdir):
    bat = ["@echo off", "rem ===== 无定形体相参照 MD：熔融、降温、300 K 密度 (可中断后再次运行，自动续算) =====",
           "rem 需要 gmx 在 PATH 中 (或设置 GMX)，以及安装了 Mobilis 的 python", "if not defined GMX set GMX=gmx",
           "if not defined NT set NT=auto", "cd /d %~dp0", "python -m mobility_tool bulk-run . --gmx %GMX% --nt %NT%",
           "if not \"%errorlevel%\"==\"0\" echo [NOT FINISHED] exit code %errorlevel%", "pause"]
    with open(os.path.join(outdir, "run_bulk.bat"), "wb") as fh:
        fh.write(("\r\n".join(bat) + "\r\n").encode("gbk"))
    with open(os.path.join(outdir, "run_bulk.sh"), "w", newline="\n") as fh:
        fh.write("#!/bin/bash\ncd \"$(dirname \"$0\")\"\npython -m mobility_tool bulk-run . --gmx ${GMX:-gmx} "
                 "--nt ${NT:-auto}\n")


# ------------------------------------------------------------------------------------------------------ run
def read_xvg(path):
    rows, legends = [], []
    for ln in open(path, encoding="utf-8", errors="ignore"):
        if ln.startswith("@") and " legend " in ln and ln.split()[1].startswith("s"):
            legends.append(ln.split('"')[1])
        elif ln.strip() and ln[0] not in "#@&":
            rows.append([float(x) for x in ln.split()])
    return np.array(rows), legends


def block_mean(x, nb=5):
    x = np.asarray(x, float)
    b = np.array([c.mean() for c in np.array_split(x, nb)])
    return float(x.mean()), float(b.std(ddof=1) / np.sqrt(nb))


def run(outdir, gmx="gmx", nt=8, dry=False, echo=print, mdrun_args=(), test=False, max_hours=0, check_only=False):
    """Run the remaining stages (a stage is done when <stage>.gro exists; an interrupted one continues from its
    checkpoint), then the density. nt: threads, 0 = chosen by the speed test. test: measure the speed at the first
    dynamics stage and again for the dense melt; stop when the rest would take longer than max_hours (0: no limit).
    check_only: stop after the first test."""
    from . import mdguard as MG
    from .film import _gmx, mdrun
    recp = os.path.join(outdir, "bulk.json")
    rec = json.load(open(recp))
    prev = "bulk_init"
    speed, tested, ranks = None, None, None
    want_test = test or check_only or nt == 0
    asked = nt
    for stg in STAGES:
        if os.path.exists(os.path.join(outdir, f"{stg}.gro")):
            prev = stg
            continue
        if dry:
            echo(f"would run {stg}")
            prev = stg
            continue
        src = [f"{stg}.mdp", "topol.top", f"{prev}.gro"]
        saved = rec.setdefault("inputs", {})
        again = stg != "em" and MG.can_resume(outdir, stg, src, saved.get(stg))
        if again:
            echo(MG.msg("resume", stage=stg))
        else:
            echo(f"bulk-run: {stg}")
            if stg != "em" and os.path.exists(os.path.join(outdir, f"{stg}.cpt")):
                echo(MG.msg("restart", stage=stg, folder=os.path.basename(MG.set_aside(outdir, stg))))
            g = ["grompp", "-f", f"{stg}.mdp", "-c", f"{prev}.gro", "-p", "topol.top", "-o", f"{stg}.tpr", "-maxwarn",
                 "1"]
            if stg not in ("em", "nvt_hot") and os.path.exists(os.path.join(outdir, f"{prev}.cpt")):
                g += ["-t", f"{prev}.cpt"]
            _gmx(gmx, g, "bulk_gmx.log", outdir)
            saved[stg] = MG.signature(outdir, src)
            json.dump(rec, open(recp, "w"), indent=1)
        nsteps, _, md = MG.mdp_steps(os.path.join(outdir, f"{stg}.mdp"))
        dense = stg not in ("nvt_hot", "npt_comp")          # the box starts at a third of the density
        if md and want_test and (tested is None or (dense and not tested)):
            tested = dense
            r = MG.speed_test(gmx, stg, f"{stg}.mdp", MG.gro_atoms(os.path.join(outdir, f"{prev}.gro")), asked, outdir,
                              echo, mdrun_args, dense)
            nt, speed = r["nt"], r["speed"]
            rec["speed_test"] = r
            json.dump(rec, open(recp, "w"), indent=1)
            if speed:
                left = sum(MG.mdp_steps(os.path.join(outdir, f"{s}.mdp"))[0] for s in STAGES[STAGES.index(stg):])
                MG.check_eta(left / speed / 3600, max_hours, echo, rough=not dense)
        if check_only and md:
            return rec
        n0 = nt or min(MG.logical_cpus(), MG.AUTO_WITHOUT_TEST)
        try:
            used = mdrun(gmx, stg, n0, mdrun_args, "bulk_gmx.log", outdir, echo, speed if md else None, nsteps, again,
                         ranks)
        except (MG.Stopped, MG.SlowRun):
            raise
        except RuntimeError:
            if not again:
                raise
            echo(MG.msg("restart", stage=stg, folder=os.path.basename(MG.set_aside(outdir, stg))))
            used = mdrun(gmx, stg, n0, mdrun_args, "bulk_gmx.log", outdir, echo, speed if md else None, nsteps,
                         ranks=ranks)
        if not os.path.exists(os.path.join(outdir, f"{stg}.gro")):
            raise RuntimeError(MG.msg("no_gro", stage=stg))
        if speed and md and mdrun.threads < n0:
            speed, nt, asked = speed / (n0 / mdrun.threads), mdrun.threads, mdrun.threads
        ranks = used or ranks                               # the next stages start with the rank count that worked
        rec["done"] = list(rec.get("done", [])) + [stg]
        rec["status"] = "running"
        json.dump(rec, open(recp, "w"), indent=1)
        prev = stg
    if dry:
        return rec
    res = analyse(outdir, gmx, rec)
    rec.update(res)
    rec["status"] = "finished"
    json.dump(rec, open(recp, "w"), indent=1)
    echo(f"bulk density at {rec['T']:g} K: {res['density_g_cm3']:.4f} ± {res['density_err_g_cm3']:.4f} g/cm³ "
         f"(second half of prod, 5 blocks); ρ(T) during cooling in bulk.json")
    if "Tg_K" in res:
        lo, hi = res["Tg_range_K"]
        echo(f"Tg (two-line fit of ρ(T), cooling ~{(rec['T_melt'] - rec['T']) / rec['cool_ps'] * 1000:.0f} K/ns): "
             f"{res['Tg_K']:.0f} K (leaving out an end point: {lo:.0f}–{hi:.0f} K); MD vapour deposition: "
             f"film-setup --T-sub {0.85 * res['Tg_K']:.0f} --T-final {rec['T']:g}")
    return rec


def _energy(gmx, outdir, edr, terms, out):
    import subprocess
    r = subprocess.run(_cmd(gmx) + ["energy", "-f", edr, "-o", out], cwd=outdir,
                       input=("\n".join(terms) + "\n\n").encode(), stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL)
    if r.returncode != 0:
        raise RuntimeError(f"gmx energy {edr} failed")
    return read_xvg(os.path.join(outdir, out))


def write_frames(outdir, gmx, n, dt, name):
    """The last n frames of prod, dt ps apart, as whole molecules in one .gro."""
    import subprocess
    ps = json.load(open(os.path.join(outdir, "bulk.json")))["prod_ps"]
    r = subprocess.run(_cmd(gmx) + ["trjconv", "-f", "prod.xtc", "-s", "prod.tpr", "-o", name, "-pbc", "whole", "-b",
                                    f"{ps - (n - 1) * dt:g}", "-dt", f"{dt:g}"], cwd=outdir, input=b"0\n",
                       stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL)
    if r.returncode != 0:
        raise RuntimeError("gmx trjconv failed")


def fit_tg(tab):
    """Glass transition from ρ(T) on cooling: continuous two-line fit, break point scanned in 1 K steps.
    Returns Tg, the range of Tg when the first or the last point is left out, and the two slopes (g cm⁻³ K⁻¹)."""
    d = np.asarray(tab, float)
    if len(d) < 6:
        return None

    def best(T, r):
        out = None
        for tb in np.arange(T[2] + 0.5, T[-3], 1.0):
            lo = T < tb
            A = np.c_[np.ones_like(T), np.where(lo, T - tb, 0.0), np.where(lo, 0.0, T - tb)]
            c = np.linalg.lstsq(A, r, rcond=None)[0]
            ss = float(((A @ c - r) ** 2).sum())
            if out is None or ss < out[0]:
                out = (ss, float(tb), c)
        return out
    ss, tg, c = best(d[:, 0], d[:, 1])
    alt = [best(d[1:, 0], d[1:, 1])[1], best(d[:-1, 0], d[:-1, 1])[1]] if len(d) >= 8 else [tg]
    return {"Tg_K": tg, "Tg_range_K": [min(alt + [tg]), max(alt + [tg])], "slope_glass": float(c[1]),
            "slope_melt": float(c[2]), "rms_g_cm3": float(np.sqrt(ss / len(d)))}


def analyse(outdir, gmx, rec):
    d, leg = _energy(gmx, outdir, "prod.edr", ["Density"], "prod_density.xvg")
    rho = d[:, 1 + [x.lower() for x in leg].index("density")] if leg else d[:, 1]
    half = rho[len(rho) // 2:] / 1000.0
    m, e = block_mean(half)
    out = {"density_g_cm3": m, "density_err_g_cm3": e}
    try:
        a, leg = _energy(gmx, outdir, "anneal.edr", ["Temperature", "Density"], "anneal_rho_T.xvg")
        low = [x.lower() for x in leg]
        T, r = a[:, 1 + low.index("temperature")], a[:, 1 + low.index("density")] / 1000.0
        edges = np.arange(rec["T"], rec["T_melt"] + 25.0, 25.0)
        tab = []
        for lo, hi in zip(edges[:-1], edges[1:]):
            s = (T >= lo) & (T < hi)
            if s.any():
                tab.append([float((lo + hi) / 2), float(r[s].mean())])
        out["rho_T_cooling"] = tab
        tg = fit_tg(tab)
        if tg:
            out.update(tg)
    except (RuntimeError, ValueError, IndexError):
        pass
    return out


# ------------------------------------------------------------------------------------------------------ film
def _element(name):
    s = "".join(c for c in name if c.isalpha())
    for k in (s[:2].capitalize(), s[:1].upper()):
        if k in MASS_EL:
            return k
    raise ValueError(f"element of atom name {name}?")


def merge_periodic_labels(lab, nl, axes=(0, 1)):
    """Join the clusters of a label array (scipy.ndimage.label) that touch across the periodic boundaries of `axes`
    (union–find, so that chains of contacts across several faces are joined; v1.71.2 — before, a cluster touching two
    others across a face joined only one of them). Returns the relabelled array (0 = background)."""
    parent = np.arange(nl + 1)

    def find(x):
        while parent[x] != x:
            parent[x] = parent[parent[x]]
            x = parent[x]
        return x
    for ax in axes:
        a0, a1 = np.take(lab, 0, axis=ax), np.take(lab, -1, axis=ax)
        m = (a0 > 0) & (a1 > 0)
        for u, v in set(zip(a0[m].tolist(), a1[m].tolist())):
            ru, rv = find(u), find(v)
            if ru != rv:
                parent[max(ru, rv)] = min(ru, rv)
    root = np.array([find(x) for x in range(nl + 1)])
    return root[lab]


def film_density(path, sub="SUB", dz=0.5, margin=1.5, grid=0.2, frame=-1):
    """Density profile (g cm⁻³ per dz nm above the substrate), interior density and void fractions of a film .gro
    (last frame of a trajectory by default)."""
    from scipy.spatial import cKDTree
    frames, i = [], 0
    L = open(path, encoding="utf-8", errors="ignore").read().splitlines()
    while i + 1 < len(L) and L[i + 1].strip().isdigit():
        n = int(L[i + 1])
        frames.append(i)
        i += n + 3
    if not frames:
        raise ValueError(f"{path}: not a .gro file")
    i = frames[frame]
    n = int(L[i + 1])
    rows = L[i + 2:i + 2 + n]
    box = np.array([float(x) for x in L[i + 2 + n].split()[:3]])
    res = np.array([r[5:10].strip() for r in rows])
    X = np.array([[float(r[20:28]), float(r[28:36]), float(r[36:44])] for r in rows])
    w = np.array([MASS_EL[_element(r[10:15].strip())] for r in rows])
    s = res == sub
    if not s.any():
        raise ValueError(f"{path}: no substrate residue {sub}")
    zs, m = X[s, 2].max(), ~s
    z, wm = X[m, 2] - zs, w[m]
    top = float(np.percentile(z, 99))
    area = box[0] * box[1] * 1e-14                                         # cm²
    prof = []
    for lo in np.arange(0.0, top + dz, dz):
        sel = (z >= lo) & (z < lo + dz)
        prof.append([float(lo + dz / 2), float(wm[sel].sum() / NA / (area * dz * 1e-7))])
    lo, hi = margin, top - margin
    if hi <= lo:
        raise ValueError(f"film only {top:.2f} nm thick: no interior with {margin} nm margins")
    sel = (z > lo) & (z < hi)
    rho = float(wm[sel].sum() / NA / (area * (hi - lo) * 1e-7))
    Y = X[m].copy()
    Y[:, 0] %= box[0]
    Y[:, 1] %= box[1]
    T = cKDTree(np.vstack([Y + [dx, dy, 0] for dx in (-box[0], 0, box[0]) for dy in (-box[1], 0, box[1])]))
    g = np.mgrid[0:box[0]:grid, 0:box[1]:grid, zs + lo:zs + hi:grid].reshape(3, -1).T
    dist = T.query(g)[0]
    # largest connected void (grid points > 0.6 nm from every atom), periodic in x and y
    from scipy import ndimage
    shp = (len(np.arange(0, box[0], grid)), len(np.arange(0, box[1], grid)), -1)
    V = (dist > 0.6).reshape(shp)
    lab, nl = ndimage.label(V)
    lab = merge_periodic_labels(lab, nl)
    big, span = 0.0, 0.0
    if nl:
        ids, cnt = np.unique(lab[lab > 0], return_counts=True)
        if len(ids):
            k = ids[np.argmax(cnt)]
            big = float(cnt.max() * grid ** 3)
            span = float(np.ptp(np.nonzero(lab == k)[2]) * grid + grid) if cnt.max() else 0.0
    cols = (dist > 0.6).reshape(shp).all(axis=2).mean()
    return {"file": path, "frames": len(frames), "frame": frame if frame >= 0 else len(frames) + frame,
            "box_nm": box.tolist(), "substrate_top_nm": float(zs), "film_top_nm": top, "interior_nm": [lo, hi],
            "n_molecules": int(len(set(zip(res[m], [r[0:5] for r in np.array(rows)[m]])))),
            "density_interior_g_cm3": rho, "void_fraction_0.4nm": float((dist > 0.4).mean()),
            "void_fraction_0.6nm": float((dist > 0.6).mean()), "largest_void_nm3": big,
            "largest_void_height_nm": span, "empty_columns_fraction": float(cols), "profile": prof}
