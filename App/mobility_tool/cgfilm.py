"""Coarse-grained vapour deposition and the way back to atoms (film-setup --cg, cg-speedup, cg-backmap).

A CG model (cg-map → cg-bonded → cg-ibi) runs 10–100× faster per step than the all-atom force field and its
dynamics is faster still (smoother energy landscape), so a CG deposition gives the surface far more time to relax
per deposited molecule — the reason all-atom deposition comes out too face-on.

film-setup --cg   the usual film directory with CG molecules: itp = CG itp, geometry = _mapping.json; the CG
                  [ nonbond_params ] (cg-ibi) go into topol.top; mdp without charges, dt 10 fs.
cg-speedup        time-scale factor s = D_CG / D_AA from the centre-of-mass diffusion of the same system at the
                  same temperature (mapped all-atom frames and CG frames): CG time × s ≈ real-model time.
matched_T         temperature mapping between models through Tg: T_model = T_exp · Tg_model / Tg_exp (the
                  substrate temperature relative to Tg controls the surface mobility).
cg-backmap        CG film → all-atom film: per molecule the all-atom conformer whose bead centres fit the CG beads
                  best (from a library of mapped all-atom frames, or the reference geometry) is superposed on the
                  beads; writes gro, topol.top, em.mdp / relax.mdp and a script (or runs GROMACS), so theta,
                  refractive, film-sites etc. work on the result.
"""
import json
import os

import numpy as np

from .cgmap import cg_positions, load_mapping

KB = 0.0083144626


# ------------------------------------------------------------------------------------------------- deposition
def cg_molecule(itp_path, mapping_path):
    """Film molecule dictionary (as film.molecule) of a CG itp and its cg-map mapping."""
    from .film import _atom_lines
    from .mdsetup import read_itp
    t = read_itp(itp_path)
    mp = load_mapping(mapping_path)
    X = np.asarray(mp["ref_cg_A"], float)
    lines = _atom_lines(t["text"])
    if len(lines) != len(X):
        raise ValueError(f"{os.path.basename(itp_path)} has {len(lines)} beads, {os.path.basename(mapping_path)} "
                         f"{len(X)}: use the itp written by cg-bonded from this mapping")
    mass = np.array([float(x.split()[7]) for x in lines])
    return {"itp": t, "X": X - X.mean(0), "mass": mass, "M": float(mass.sum()), "name": t["name"][:5],
            "mapping": mp}


def include_nonbond(top_path, nonbond_path):
    """Put the [ nonbond_params ] block of nonbond_path into topol.top right after [ atomtypes ]."""
    nb = open(nonbond_path, encoding="utf-8").read().strip()
    if "nonbond_params" not in nb:
        raise ValueError(f"{os.path.basename(nonbond_path)}: no [ nonbond_params ] section (cg-ibi writes one)")
    txt = open(top_path, encoding="utf-8").read()
    k = txt.index("#include")
    with open(top_path, "w", encoding="utf-8") as fh:
        fh.write(txt[:k] + nb + "\n\n" + txt[k:])


def write_cg_mdp(outdir, rec):
    """deposit.mdp / final.mdp for a CG film: no charges (plain cut-off), no constraints, larger time step."""
    from .film import tc_block, write_first_mdp
    dt, rc = rec.get("dt", 0.01), rec["rc"]
    common = (f"cutoff-scheme = Verlet\nnstlist = 20\npbc = xyz\ncoulombtype = Cut-off\nrcoulomb = {rc}\n"
              f"vdwtype = Cut-off\nvdw-modifier = Potential-shift\nrvdw = {rc}\nDispCorr = no\n"
              "constraints = none\nfreezegrps = SUB\nfreezedim = Y Y Y\ncomm-mode = None\n")
    nout = max(1, int(round(10.0 / dt)))
    dep = (f"; Mobilis film-run (coarse-grained): one deposition cycle\nintegrator = md\ndt = {dt:g}\n"
           f"nsteps = {int(round(rec['cycle_ps'] / dt))}\ncontinuation = yes\ngen-vel = no\n" + tc_block(rec, 1.0) +
           f"nstxout-compressed = 0\nnstenergy = {nout}\nnstlog = {nout}\n" + common)
    write_first_mdp(outdir, rec, dep)
    cool, Tf = rec.get("cool_ps", 0.0), rec.get("T_final", rec["T_sub"])
    ann = (f"annealing = single\nannealing-npoints = 2\nannealing-time = 0 {cool:g}\n"
           f"annealing-temp = {rec['T_sub']:g} {Tf:g}\n") if cool > 0 else ""
    fin = ("; Mobilis film-run (coarse-grained): " + (f"cooling {rec['T_sub']:g} → {Tf:g} K in {cool:g} ps, then "
           if cool > 0 else "") + "relaxation, frames for cg-backmap\n"
           f"integrator = md\ndt = {dt:g}\nnsteps = {int(round((rec['final_ps'] + cool) / dt))}\n"
           f"continuation = yes\ngen-vel = no\ntcoupl = V-rescale\ntc-grps = System\ntau-t = 1.0\n"
           f"ref-t = {rec['T_sub']:g}\n" + ann + f"nstxout-compressed = {nout * 10}\nnstenergy = {nout}\n" + common)
    for fn, txt in (("deposit.mdp", dep), ("final.mdp", fin)):
        with open(os.path.join(outdir, fn), "w") as fh:
            fh.write(txt)


def matched_T(T, tg_exp, tg_model):
    """Temperature in the model with the same T/Tg as T in the experiment."""
    if not (tg_exp and tg_model) or tg_exp <= 0 or tg_model <= 0:
        raise ValueError("Tg of the experiment and of the model must both be positive")
    return float(T) * float(tg_model) / float(tg_exp)


# ---------------------------------------------------------------------------------------------------- speedup
def _frame_time(title):
    import re
    m = re.search(r"t=\s*([-+0-9.eE]+)", title or "")
    return float(m.group(1)) if m else None


def com_msd(frames, nbeads=None, resname=None, dt=None, masses=None):
    """Centre-of-mass mean-squared displacement of the molecules (residues) over the frames, unwrapped frame to
    frame by the minimum image. Returns (t ps, MSD Å², number of molecules)."""
    from .morphology import split_residues, unwrap
    times, C = [], []
    for k, f in enumerate(frames):
        res = [idx for rn, idx in split_residues(f) if rn != "SUB" and (resname is None or rn == resname)
               and (nbeads is None or len(idx) == nbeads)]
        if not res:
            raise ValueError("no molecules in a frame" + (f" named {resname}" if resname else ""))
        cs = []
        for idx in res:
            Y = unwrap(f["X"][idx], f["box"])
            w = np.ones(len(idx)) if masses is None or len(masses) != len(idx) else np.asarray(masses, float)
            cs.append((w[:, None] * Y).sum(0) / w.sum())
        C.append(np.array(cs))
        t = _frame_time(f.get("title"))
        times.append(t if (t is not None and dt is None) else k * (dt or 1.0))
    n = min(len(c) for c in C)
    C = np.array([c[:n] for c in C])
    U = [C[0]]
    for k in range(1, len(C)):
        box = np.asarray(frames[k]["box"], float)
        inv = np.linalg.inv(box)
        d = (C[k] - C[k - 1]) @ inv
        d -= np.round(d)
        U.append(U[-1] + d @ box)
    U = np.array(U)
    t = np.asarray(times, float) - times[0]
    msd = np.array([((U[lag:] - U[:len(U) - lag]) ** 2).sum(-1).mean() if lag else 0.0 for lag in range(len(U))])
    return t, msd, n


def diffusion(t, msd, start=0.2, end=0.8):
    """D (Å² ps⁻¹) from a straight-line fit of MSD = 6 D t over the middle part of the lags."""
    n = len(t)
    a, b = max(1, int(start * n)), max(int(start * n) + 2, int(end * n))
    sl = slice(a, min(b, n))
    if len(t[sl]) < 2:
        raise ValueError("too few frames for a diffusion fit (need ≥ 5)")
    p = np.polyfit(t[sl], msd[sl], 1)
    return float(p[0] / 6.0), float(p[1])


def speedup(aa_frames, cg_frames, nbeads, resname=None, dt_aa=None, dt_cg=None):
    """s = D_CG / D_AA (both from bead-centre frames of the same molecules)."""
    ta, ma, na = com_msd(aa_frames, nbeads, resname, dt_aa)
    tc, mc, nc = com_msd(cg_frames, nbeads, resname, dt_cg)
    Da, _ = diffusion(ta, ma)
    Dc, _ = diffusion(tc, mc)
    if Da <= 0:
        raise ValueError("the all-atom molecules do not diffuse within the frames (glass): use a higher temperature "
                         "or longer frames for both models")
    def expo(t, m):
        sel = slice(max(1, int(0.2 * len(t))), max(3, int(0.8 * len(t))))
        ok = (t[sel] > 0) & (m[sel] > 0)
        return float(np.polyfit(np.log(t[sel][ok]), np.log(m[sel][ok]), 1)[0]) if ok.sum() >= 2 else 1.0
    return {"D_aa_A2_ps": Da, "D_cg_A2_ps": Dc, "speedup": Dc / Da, "n_aa": na, "n_cg": nc,
            "msd_exponent_aa": expo(ta, ma), "msd_exponent_cg": expo(tc, mc), "msd_end_aa_A2": float(ma[-1]),
            "t_aa": ta.tolist(), "msd_aa": ma.tolist(), "t_cg": tc.tolist(), "msd_cg": mc.tolist()}


# ---------------------------------------------------------------------------------------------------- backmap
def conformer_library(paths, mapping, resname=None, max_conf=500, seed=1):
    """All-atom conformers (nat, 3) of the molecule from gro frames (all frames, all residues with the right atom
    count); a random subset when there are more than max_conf."""
    from .morphology import read_gro, split_residues, unwrap
    nat = mapping["n_atoms"]
    out = []
    for p in paths:
        for f in read_gro(p):
            for rn, idx in split_residues(f):
                if len(idx) == nat and (resname is None or rn == resname):
                    out.append(unwrap(f["X"][idx], f["box"]))
    if not out:
        raise ValueError(f"no residue with {nat} atoms in the library frames")
    if len(out) > max_conf:
        rng = np.random.default_rng(seed)
        out = [out[k] for k in sorted(rng.choice(len(out), max_conf, replace=False))]
    return np.array(out)


def _masses(mapping):
    from .mdsetup import MASS
    return np.array([MASS.get(s, 12.0) for s in mapping["symbols"]])


def backmap_molecule(P_cg, lib, lib_beads, k_best=1):
    """Best conformers of the library for bead positions P_cg (nb, 3), superposed on them. Returns a list of
    (X atoms, conformer index, bead RMSD Å) for the k_best lowest RMSDs (best first)."""
    from .morphology import kabsch_batch
    _, _, rms = kabsch_batch(lib_beads, P_cg)           # fit the CG beads onto every conformer: RMSD symmetric
    out = []
    for k in np.argsort(rms)[:k_best]:
        R, t, r = kabsch_batch(P_cg[None], lib_beads[k])   # forward: conformer beads → CG beads
        out.append((lib[k] @ R[0].T + t[0], int(k), float(r[0])))
    return out


def _clash_counts(X, resid, heavy, box, min_contact, only=None):
    """{resid: number of heavy atoms closer than min_contact to a heavy atom of another residue} (periodic in x,
    y). only: residues to count for (default all)."""
    from scipy.spatial import cKDTree
    Lx, Ly = box[0, 0], box[1, 1]
    sel = np.where(heavy)[0]
    img = np.concatenate([X[sel] + [i * Lx, j * Ly, 0] for i in (-1, 0, 1) for j in (-1, 0, 1)])
    owner = np.tile(resid[sel], 9)
    tree = cKDTree(img)
    q = sel if only is None else sel[np.isin(resid[sel], list(only))]
    cnt = {}
    for a, js in zip(q, tree.query_ball_point(X[q], min_contact)):
        if any(owner[j] != resid[a] for j in js):
            cnt[int(resid[a])] = cnt.get(int(resid[a]), 0) + 1
    return cnt


def backmap(cg_frame, species, min_contact=1.0, k_best=8, passes=2):
    """cg_frame: gro dictionary of a CG film (SUB atoms kept as they are). species: {resname: {"mapping",
    "lib" (L, nat, 3), "names" atom names, "itp"}}. Each molecule first gets the conformer with the lowest bead
    RMSD; molecules that clash with their neighbours then try the next k_best − 1 conformers and keep the one with
    the fewest close contacts (passes times). Returns (all-atom frame dictionary, report)."""
    from .morphology import split_residues, unwrap
    names, resid, resn, X = [], [], [], []
    rep = {"molecules": 0, "per_species": {}}
    cands, slots = {}, {}
    nres = 0
    for rn, idx in split_residues(cg_frame):
        if rn == "SUB":
            names += [cg_frame["names"][k] for k in idx]
            resn += ["SUB"] * len(idx)
            resid += [1] * len(idx)
            X.append(cg_frame["X"][idx])
            continue
        if rn not in species:
            raise ValueError(f"residue {rn} of the CG film has no --species entry")
        sp = species[rn]
        nb = len(sp["mapping"]["beads"])
        if len(idx) != nb:
            raise ValueError(f"residue {rn} has {len(idx)} beads, its mapping {nb}")
        P = unwrap(cg_frame["X"][idx], cg_frame["box"])
        c = backmap_molecule(P, sp["lib"], sp["lib_beads"], k_best)
        nres += 1
        rid = nres + 1
        start = sum(len(x) for x in X)
        names += sp["names"]
        resn += [rn] * len(c[0][0])
        resid += [rid] * len(c[0][0])
        X.append(c[0][0])
        cands[rid] = c
        slots[rid] = (start, rn)
    X = np.concatenate(X)
    box = np.asarray(cg_frame["box"], float)
    resid_a = np.array(resid)
    # all atoms count: an H sitting on an atom of the neighbour gives an infinite force in the minimisation
    heavy = np.ones(len(names), bool)
    choice = {rid: 0 for rid in cands}
    cnt = _clash_counts(X, resid_a, heavy, box, min_contact)
    first = len([r for r in cnt if r != 1])
    for _ in range(passes):
        bad = [r for r in cnt if r != 1 and r in cands]
        if not bad:
            break
        for rid in bad:
            s0 = slots[rid][0]
            n = len(cands[rid][0][0])
            best = (cnt.get(rid, 0), choice[rid])
            for j in range(len(cands[rid])):
                if j == choice[rid]:
                    continue
                X[s0:s0 + n] = cands[rid][j][0]
                cj = _clash_counts(X, resid_a, heavy, box, min_contact, only={rid}).get(rid, 0)
                if cj < best[0]:
                    best = (cj, j)
            choice[rid] = best[1]
            X[s0:s0 + n] = cands[rid][best[1]][0]
        cnt = _clash_counts(X, resid_a, heavy, box, min_contact)
    rms = []
    for rid, c in cands.items():
        rn = slots[rid][1]
        d = rep["per_species"].setdefault(rn, {"n": 0, "conformers": set()})
        d["n"] += 1
        d["conformers"].add(c[choice[rid]][1])
        rms.append(c[choice[rid]][2])
    rep["molecules"] = len(cands)
    for v in rep["per_species"].values():
        v["conformers"] = len(v["conformers"])
    rep["clashing_molecules_first"] = first
    rep["clashing_molecules"] = len([r for r in cnt if r != 1])
    r = np.array(rms) if rms else np.zeros(1)
    rep["rmsd_mean_A"], rep["rmsd_max_A"] = float(r.mean()), float(r.max())
    return {"names": names, "resid": resid_a, "resname": resn, "X": X, "box": box,
            "title": "Mobilis cg-backmap (all-atom)"}, rep


def ff_sections(top_path):
    """[ defaults ] and [ atomtypes ] blocks of an all-atom top file (for itp files that carry no atom types, as
    when the atom types sit in topol.top)."""
    from .mdsetup import split_sections
    d, a, _ = split_sections(open(top_path, encoding="utf-8", errors="ignore").read())
    d = [x for x in d if x.split(";")[0].strip()]
    a = [x for x in a if x.split(";")[0].strip() and not x.strip().startswith("#")]   # not the #include lines
    if not a:
        raise ValueError(f"{os.path.basename(top_path)}: no [ atomtypes ] section")
    return ("[ defaults ]\n" + "\n".join(d) + "\n\n" if d else "") + "[ atomtypes ]\n" + "\n".join(a) + "\n\n"


def expand_frame(frame, f):
    """Scale a CG film laterally (box, all x, y) and along z above the substrate by f (> 1 when the CG film is
    denser than the all-atom one, so that the atoms fit before the minimisation)."""
    g = dict(frame)
    X = np.array(frame["X"], float)
    sub = np.array([r == "SUB" for r in frame["resname"]])
    z0 = float(X[sub, 2].max()) if sub.any() else float(X[:, 2].min())
    X[:, :2] *= f
    X[~sub, 2] = z0 + (X[~sub, 2] - z0) * f
    box = np.array(frame["box"], float)
    box[0] *= f
    box[1] *= f
    box[2, 2] = max(box[2, 2], float(X[:, 2].max()) + 20.0)
    g["X"], g["box"] = X, box
    return g


def write_backmap_dir(outdir, frame, itps, T=300.0, rc=1.2, relax_ps=50.0, ff_top=None):
    """topol.top (all-atom itps + frozen substrate), index.ndx, em.mdp, relax.mdp and run scripts. ff_top: a top
    file whose [ defaults ] / [ atomtypes ] are used when the itp files have none."""
    from .film import SUB_ATOMTYPE, SUB_TYPE, _set_resname, molecule_counts, write_index
    from .mdsetup import read_itp, split_sections, topology
    from .morphology import write_gro
    os.makedirs(outdir, exist_ok=True)
    write_gro(os.path.join(outdir, "backmap.gro"), [frame])
    tops = []
    for rn, path in itps.items():
        t = read_itp(path)
        t["text"], _ = _set_resname(t["text"], rn)
        tops.append(t)
    if ff_top:
        tops[0]["text"] = ff_sections(ff_top) + tops[0]["text"]
    defined = set()
    for t in tops:
        defined |= {x.split(";")[0].split()[0] for x in split_sections(t["text"])[1] if x.split(";")[0].strip()}
    used = {a["type"] for t in tops for a in t["atoms"]}
    if used - defined:
        raise ValueError(f"atom types {sorted(used - defined)} are not defined in the itp files: give --ff-top "
                         "(the topol.top with [ atomtypes ])")
    moltype = {rn: read_itp(p)["name"] for rn, p in itps.items()}
    nsub = sum(1 for r in frame["resname"] if r == "SUB")
    if nsub:
        tops.append({"name": "SUB", "text": "[ moleculetype ]\nSUB 1\n\n[ atoms ]\n" + "".join(
            f"{k + 1:6d} {SUB_TYPE} 1 SUB C{(k % 999) + 1} {k + 1} 0.0 12.011\n" for k in range(nsub))})
    st = {"resname": list(frame["resname"]), "resid": list(frame["resid"]), "X": frame["X"]}
    runs = [(moltype.get(rn, rn), c) for rn, c in molecule_counts(st)]
    topology(tops, outdir, "back-mapped film", runs, extra_atomtypes=[SUB_ATOMTYPE] if nsub else [])
    write_index(outdir, st)
    common = (f"cutoff-scheme = Verlet\npbc = xyz\ncoulombtype = PME\newald-geometry = 3dc\nrcoulomb = {rc}\n"
              f"rvdw = {rc}\nDispCorr = no\nfreezegrps = SUB\nfreezedim = Y Y Y\ncomm-mode = None\n")
    em = ("; Mobilis cg-backmap: remove close contacts\nintegrator = steep\nemtol = 500\nemstep = 0.001\n"
          "nsteps = 20000\nconstraints = none\n" + common)
    relax = (f"; Mobilis cg-backmap: short relaxation at {T:g} K (small step first: back-mapped structures are "
             f"strained)\nintegrator = md\ndt = 0.001\nnsteps = {int(round(relax_ps / 0.001))}\ngen-vel = yes\n"
             f"gen-temp = {T:g}\ntcoupl = V-rescale\ntc-grps = System\ntau-t = 0.1\nref-t = {T:g}\n"
             "constraints = h-bonds\nnstxout-compressed = 5000\nnstenergy = 1000\n"
             + (common.replace("comm-mode = None\n", "comm-mode = Linear\ncomm-grps = FILM\n") if nsub else common))
    # the film is pushed by the frozen substrate while the strain relaxes: without removing the centre-of-mass
    # motion of the film it drifts off as a whole (seen as ~2 Å/ps in a 100 ps run)
    files = [("em.mdp", em), ("relax.mdp", relax)]
    mts = sorted(set(moltype.values()))
    soft = len(mts) == 1
    if soft:
        # soft-core start: molecules see each other through soft-core LJ at λ = 0.5 and no charges, so overlapping
        # atoms of neighbours do not give infinite forces; the next minimisation switches everything on
        files.insert(0, ("em_soft.mdp", "; Mobilis cg-backmap: soft-core minimisation (overlaps between molecules)\n"
                         "integrator = steep\nemtol = 1000\nemstep = 0.001\nnsteps = 5000\nconstraints = none\n"
                         f"free-energy = yes\ncouple-moltype = {mts[0]}\ncouple-lambda0 = none\ncouple-lambda1 = vdw-q\n"
                         "couple-intramol = yes\ninit-lambda-state = 0\nvdw-lambdas = 0.5\ncoul-lambdas = 0.0\n"
                         "sc-alpha = 0.5\nsc-power = 1\nsc-sigma = 0.3\nnstdhdl = 0\n" + common))
    for fn, txt in files:
        with open(os.path.join(outdir, fn), "w") as fh:
            fh.write(txt)
    first = "em_soft.gro" if soft else "backmap.gro"
    steps = ([["grompp", "-f", "em_soft.mdp", "-c", "backmap.gro", "-p", "topol.top", "-n", "index.ndx", "-o",
               "em_soft.tpr", "-maxwarn", "2"], ["mdrun", "-deffnm", "em_soft"]] if soft else []) + [
             ["grompp", "-f", "em.mdp", "-c", first, "-p", "topol.top", "-n", "index.ndx", "-o", "em.tpr",
              "-maxwarn", "2"], ["mdrun", "-deffnm", "em"],
             ["grompp", "-f", "relax.mdp", "-c", "em.gro", "-p", "topol.top", "-n", "index.ndx", "-o", "relax.tpr",
              "-maxwarn", "2"], ["mdrun", "-deffnm", "relax"]]
    with open(os.path.join(outdir, "run_backmap.sh"), "w", newline="\n") as fh:
        fh.write("#!/bin/bash\nset -e\ncd \"$(dirname \"$0\")\"\nGMX=${GMX:-gmx}\n"
                 + "".join("$GMX " + " ".join(s) + "\n" for s in steps))
    with open(os.path.join(outdir, "run_backmap.bat"), "w", newline="\r\n") as fh:
        fh.write("@echo off\ncd /d %~dp0\nif not defined GMX set GMX=gmx\n"
                 + "".join("%GMX% " + " ".join(s) + " || exit /b 1\n" for s in steps))
    return steps


def run_steps(outdir, steps, gmx="gmx", nt=8):
    from .film import _gmx
    from .parallel_limits import mdrun_threads
    nt = mdrun_threads(nt) if nt else nt
    for s in steps:
        _gmx(gmx, s + (["-nt", str(nt)] if s[0] == "mdrun" else []), "backmap_gmx.log", outdir)


def species_entry(rn, mapping_path, itp_path, geom_path=None, lib_paths=(), max_conf=2000):
    """Back-mapping data of one residue: mapping, all-atom atom names (itp), conformer library and its beads."""
    from .film import read_geometry
    from .mdsetup import read_itp
    mp = load_mapping(mapping_path)
    t = read_itp(itp_path)
    if len(t["atoms"]) != mp["n_atoms"]:
        raise ValueError(f"{os.path.basename(itp_path)}: {len(t['atoms'])} atoms, the mapping {mp['n_atoms']}")
    if lib_paths:
        lib = conformer_library(lib_paths, mp, None, max_conf)
    elif geom_path:
        el, X = read_geometry(geom_path)
        if len(X) != mp["n_atoms"]:
            raise ValueError(f"{os.path.basename(geom_path)}: {len(X)} atoms, the mapping {mp['n_atoms']}")
        lib = np.asarray(X, float)[None]
    else:
        raise ValueError(f"{rn}: give a geometry or library frames")
    beads = [b["atoms"] for b in mp["beads"]]
    return {"mapping": mp, "names": [a["name"] for a in t["atoms"]], "itp": itp_path, "lib": lib,
            "lib_beads": cg_positions(lib, beads, _masses(mp))}


def report_json(path, data):
    with open(path, "w", encoding="utf-8") as fh:
        json.dump(data, fh, indent=1)
