"""12-6 non-bonded parameters of a CG model fitted to the all-atom bead RDFs and density, driving GROMACS (cg-lj).

Why: current GROMACS versions run only analytic pair potentials with the Verlet scheme, so the tabulated IBI
potentials of cg-ibi cannot be used directly, and a 12-6 fit of the first IBI guess (−kT ln g) has almost no
attraction (the liquid structure, not the cohesion, shapes g in a dense liquid). cg-lj therefore iterates on the
12-6 parameters themselves, with short NPT runs of the CG model at the all-atom temperature and 1 bar:

  σ_ij ← σ_ij (r_on,target / r_on,CG)^a        r_on: distance where g first reaches 0.5 (the contact wall)
  ε_ij ← ε_ij (h_target / h_CG)^b               h: height of the first peak of g (local packing)
  ε    ← ε (ρ_target / ρ_CG)^c (all pairs)      density at 1 bar = cohesion

until density and RDFs agree. The result is a cohesive model with the right density at 1 bar, which a deposition
(free surface, vacuum) needs; the best iteration is written as nonbond_params.itp and as a CG itp whose
[ atomtypes ] carry the like-pair values (for the substrate through the combination rule).
"""
import json
import os
import shutil
import subprocess

import numpy as np

from .parallel_limits import mdrun_threads

from . import cgmap as CG

N_A = 6.02214076e23


def onset(r, g, level=0.5):
    """First distance where g reaches `level` (linear interpolation)."""
    g = np.asarray(g, float)
    k = int(np.argmax(g >= level))
    if g[k] < level:
        return float(r[-1])
    if k == 0:
        return float(r[0])
    return float(r[k - 1] + (level - g[k - 1]) / (g[k] - g[k - 1]) * (r[k] - r[k - 1]))


def first_peak(r, g, width=3.0):
    """Height of the first maximum of g within `width` Å after the onset."""
    r = np.asarray(r, float)
    g = np.asarray(g, float)
    r0 = onset(r, g)
    sel = (r >= r0) & (r <= r0 + width)
    return float(g[sel].max()) if sel.any() else float(g.max())


def frames_density(frames, mapping):
    """Mass density (g cm⁻³) of CG frames from the bead masses and the box."""
    m = np.array([b["mass"] for b in mapping["beads"]])
    nb = len(m)
    rho = []
    for f in frames:
        n = len(f["X"]) // nb
        vol = abs(np.linalg.det(np.asarray(f["box"], float))) * 1e-24
        rho.append(n * m.sum() / N_A / vol)
    return float(np.mean(rho))


def write_nonbond(path, params):
    with open(path, "w", encoding="utf-8") as fh:
        fh.write("[ nonbond_params ]\n; i  j  funct  sigma(nm)  epsilon(kJ/mol)   (Mobilis cg-lj)\n")
        for k, (s, e) in sorted(params.items()):
            a, b = k.split("-")
            fh.write(f"{a:>5s} {b:>5s}  1  {s:.4f}  {e:.4f}\n")


def write_lj_itp(src_itp, out_itp, params):
    """Copy of the CG itp with the like-pair σ, ε in [ atomtypes ] (substrate–bead pairs use the combination
    rule)."""
    out, sec = [], None
    for raw in open(src_itp, encoding="utf-8"):
        s = raw.split(";")[0].strip()
        if s.startswith("["):
            sec = s.strip("[] ").lower()
        elif sec == "atomtypes" and s:
            p = s.split()
            if f"{p[0]}-{p[0]}" in params:
                sg, ep = params[f"{p[0]}-{p[0]}"]
                raw = f"{p[0]:>6s} {float(p[1]):10.4f}  0.000  A  {sg:.4f}  {ep:.4f}\n"
        out.append(raw)
    with open(out_itp, "w", encoding="utf-8") as fh:
        fh.writelines(out)


def _system(outdir, itp, nmol, molname):
    txt = open(itp, encoding="utf-8").read()
    at = txt[txt.index("[ atomtypes ]"):txt.index("[ moleculetype ]")]
    with open(os.path.join(outdir, "mol.itp"), "w", encoding="utf-8") as fh:
        fh.write(txt[txt.index("[ moleculetype ]"):])
    with open(os.path.join(outdir, "topol.top"), "w", encoding="utf-8") as fh:
        fh.write("[ defaults ]\n; nbfunc comb-rule gen-pairs fudgeLJ fudgeQQ\n1 2 no 1.0 1.0\n\n" + at
                 + '\n#include "nonbond_params.itp"\n#include "mol.itp"\n\n[ system ]\nMobilis cg-lj\n\n'
                 f"[ molecules ]\n{molname} {nmol}\n")


def npt_mdp(path, T, ns, dt=0.01, rc=1.2, gen_vel=True, nout=500):
    with open(path, "w") as fh:
        fh.write(f"; Mobilis cg-lj: NPT of the CG model\nintegrator = md\ndt = {dt:g}\nnsteps = {int(round(ns * 1000 / dt))}\n"
                 f"nstxout-compressed = {nout}\nnstenergy = {nout}\nnstlog = {nout * 10}\ncutoff-scheme = Verlet\n"
                 f"coulombtype = Cut-off\nrcoulomb = {rc}\nvdwtype = Cut-off\nvdw-modifier = Potential-shift\n"
                 f"rvdw = {rc}\ntcoupl = V-rescale\ntc-grps = System\ntau-t = 1.0\nref-t = {T:g}\npcoupl = C-rescale\n"
                 "tau-p = 5.0\nref-p = 1.0\ncompressibility = 4.5e-5\n"
                 + (f"gen-vel = yes\ngen-temp = {T:g}\n" if gen_vel else "gen-vel = no\ncontinuation = yes\n")
                 + "constraints = none\n")


def _run(gmx, args, cwd, log="cg_lj_gmx.log", stdin=None):
    from .film import _cmd
    env = {**os.environ, "GMX_MAXBACKUP": "-1"}                 # no #file.N# backups of the iterations
    with open(os.path.join(cwd, log), "a") as fh:
        if stdin is None:
            r = subprocess.run(_cmd(gmx) + args, cwd=cwd, stdout=fh, stderr=subprocess.STDOUT,
                               stdin=subprocess.DEVNULL, env=env)
        else:
            r = subprocess.run(_cmd(gmx) + args, cwd=cwd, stdout=fh, stderr=subprocess.STDOUT, input=stdin, env=env)
    if r.returncode != 0:
        raise RuntimeError(f"gmx {args[0]} failed (see {os.path.join(cwd, log)})")


def fit(mapping_path, itp, target_frames, start, T, outdir, gmx="gmx", nt=4, iters=12, ns=1.0, rho_target=None,
        a=0.8, b=0.3, c=1.0, r_max=15.0, dr=0.2, tol_rho=0.01, echo=print, runner=None, state2=None):
    """Iterate the 12-6 parameters (see module text). start: CG gro (e.g. a mapped all-atom frame). runner(cwd,
    it) can replace GROMACS (tests): it must leave cur_frames.gro in cwd (and cur2_frames.gro with state2).
    state2: (T2, ρ2) a second all-atom state point (e.g. bulk-run density at a higher T): each iteration also runs
    the CG model at T2 and scales all ε so that the CG thermal expansion ρ(T) − ρ(T2) matches — the density at one
    temperature alone leaves the cohesion undetermined (too soft models boil or flow far too easily).
    Returns the summary dict."""
    from .mdsetup import read_itp
    from .morphology import read_gro
    mp = CG.load_mapping(mapping_path)
    os.makedirs(outdir, exist_ok=True)
    r, gt, _ = CG.bead_rdf(target_frames, mp, r_max, dr)
    rho_t = rho_target or frames_density(target_frames, mp)
    name = read_itp(itp)["name"]
    nmol = len(read_gro(start, {0})[0]["X"]) // len(mp["beads"])
    params = {}
    for k, g in gt.items():
        params[k] = [onset(r, g) / 10 / 0.95, 2.0]
    _system(outdir, itp, nmol, name)
    shutil.copy(start, os.path.join(outdir, "start.gro"))
    hist, best = [], None
    conf = "start.gro"
    for it in range(1, iters + 1):
        write_nonbond(os.path.join(outdir, "nonbond_params.itp"), params)
        if runner is not None:
            runner(outdir, it, params)
        else:
            npt_mdp(os.path.join(outdir, "npt.mdp"), T, ns, gen_vel=(it == 1))
            _run(gmx, ["grompp", "-f", "npt.mdp", "-c", conf, "-p", "topol.top", "-o", "cur.tpr", "-maxwarn", "2"],
                 outdir)
            _run(gmx, ["mdrun", "-deffnm", "cur", "-nt", str(mdrun_threads(nt) if nt else nt)], outdir)
            _run(gmx, ["trjconv", "-f", "cur.xtc", "-s", "cur.tpr", "-o", "cur_frames.gro", "-b",
                       f"{0.3 * ns * 1000:g}"], outdir, stdin=b"0\n")
            shutil.copy(os.path.join(outdir, "cur.gro"), os.path.join(outdir, "last.gro"))
            if state2:
                npt_mdp(os.path.join(outdir, "npt2.mdp"), state2[0], ns, gen_vel=True)
                _run(gmx, ["grompp", "-f", "npt2.mdp", "-c", conf, "-p", "topol.top", "-o", "cur2.tpr",
                           "-maxwarn", "2"], outdir)
                _run(gmx, ["mdrun", "-deffnm", "cur2", "-nt", str(mdrun_threads(nt) if nt else nt)], outdir)
                _run(gmx, ["trjconv", "-f", "cur2.xtc", "-s", "cur2.tpr", "-o", "cur2_frames.gro", "-b",
                           f"{0.3 * ns * 1000:g}"], outdir, stdin=b"0\n")
            conf = "last.gro"
        fr = read_gro(os.path.join(outdir, "cur_frames.gro"))
        rho = frames_density(fr, mp)
        rho2 = frames_density(read_gro(os.path.join(outdir, "cur2_frames.gro")), mp) if state2 else None
        _, gc, _ = CG.bead_rdf(fr, mp, r_max, dr)
        err = {k: CG.rdf_error(r, gc[k], gt[k]) for k in gt}
        score = abs(rho / rho_t - 1) + float(np.mean(list(err.values())))
        if state2:
            score += abs((rho - rho2) / max(rho_t - state2[1], 1e-6) - 1) * 0.5
        rec = {"iteration": it, "density_g_cm3": rho, "density2_g_cm3": rho2, "rdf_error": err, "score": score,
               "params": {k: list(v) for k, v in params.items()}}
        hist.append(rec)
        echo(f"iteration {it}: density {rho:.3f} g/cm³ (target {rho_t:.3f}), RDF deviation "
             f"{np.mean(list(err.values())):.3f}"
             + (f"; at {state2[0]:g} K {rho2:.3f} (target {state2[1]:.3f})" if state2 else ""))
        if best is None or score < best["score"]:
            best = rec
            shutil.copy(os.path.join(outdir, "cur_frames.gro"), os.path.join(outdir, "best_frames.gro"))
            gbest = gc
        if abs(rho / rho_t - 1) < tol_rho and max(err.values()) < 0.05 and (
                not state2 or abs(rho2 / state2[1] - 1) < tol_rho):
            break
        glob = float(np.clip((rho_t / rho) ** c, 0.7, 1.4))
        sg = 1.0
        if state2:
            # expansion too large → more cohesion; the density at T is then restored through σ
            glob = float(np.clip(((rho - rho2) / max(rho_t - state2[1], 1e-6)) ** c, 0.7, 1.4))
            sg = float(np.clip((rho / rho_t) ** (1 / 3), 0.97, 1.03))
        for k in params:
            s, e = params[k]
            fs = (onset(r, gt[k]) / max(onset(r, gc[k]), 1e-6)) ** a
            fe = (first_peak(r, gt[k]) / max(first_peak(r, gc[k]), 1e-6)) ** b
            params[k] = [float(s * sg * np.clip(fs, 0.9, 1.1)), float(np.clip(e * np.clip(fe, 0.8, 1.25) * glob,
                                                                         0.05, 30.0))]
    bp = {k: tuple(v) for k, v in best["params"].items()}
    write_nonbond(os.path.join(outdir, "nonbond_params.itp"), bp)
    base = os.path.splitext(os.path.basename(itp))[0]
    write_lj_itp(itp, os.path.join(outdir, base + "_lj.itp"), bp)
    out = {"mapping": os.path.abspath(mapping_path), "itp": os.path.abspath(itp), "T": T,
           "target_density_g_cm3": rho_t, "best": best, "history": hist, "r_A": r.tolist(),
           "target": {k: v.tolist() for k, v in gt.items()}, "best_rdf": {k: v.tolist() for k, v in gbest.items()}}
    with open(os.path.join(outdir, "cg_lj.json"), "w", encoding="utf-8") as fh:
        json.dump(out, fh, indent=1)
    return out


def figure(res, path):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    keys = sorted(res["target"])
    n = len(keys)
    cols = min(3, n)
    rows = -(-n // cols)
    fig, axs = plt.subplots(rows, cols + 1, figsize=(3.2 * (cols + 1), 2.8 * rows), squeeze=False)
    r = np.array(res["r_A"])
    for i, k in enumerate(keys):
        ax = axs[i // cols][i % cols]
        ax.plot(r, res["target"][k], color="0.2", label="all-atom")
        ax.plot(r, res["best_rdf"][k], color="#C8423B", ls="--", label="CG")
        ax.set_title(k, fontsize=9)
        ax.set_xlabel("r / Å")
    axs[0][0].legend(frameon=False, fontsize=7)
    for i in range(n, rows * cols):
        axs[i // cols][i % cols].axis("off")
    ax = axs[0][cols]
    h = res["history"]
    ax.plot([x["iteration"] for x in h], [x["density_g_cm3"] for x in h], "o-", color="#3C5DA8")
    ax.axhline(res["target_density_g_cm3"], color="0.4", ls="--")
    ax.set_xlabel("iteration")
    ax.set_ylabel("ρ / g cm⁻³")
    for i in range(1, rows):
        axs[i][cols].axis("off")
    fig.tight_layout()
    fig.savefig(path, dpi=200)
    plt.close(fig)
