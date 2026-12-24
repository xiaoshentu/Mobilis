"""Vapour-deposition MD of a doped emitter film (film-setup, film-run) → molecular orientation, Θ.

Physical vapour deposition is simulated by dropping molecules of the host(s) and the emitter, in the doping ratio,
one batch at a time onto a growing film; each cycle is a short MD with the film thermostatted at the substrate
temperature.

Limitation: all-atom deposition runs at rates ~10⁹ times the experimental ones, so the surface has no time to
equilibrate and the films come out biased towards face-on (too horizontal) orientations (Scherer et al., Adv. Energy
Mater. 14, 2403124 (2024), who use coarse-grained models for quantitative predictions). Use the Θ of such films for
trends within a series, calibrated on emitters with measured Θ, longer cycles and a higher substrate temperature
reduce the bias. The
substrate is a frozen double layer of Lennard-Jones carbon atoms (graphite-like, impenetrable); the box is
periodic in x, y with a vacuum gap in z (slab Ewald correction, ewald-geometry = 3dc).

film-setup  writes the force-field files (merged [atomtypes], molecule itp), the substrate, mdp and film.json (the
            recipe: composition sequence, cycle length, temperatures, insertion velocity) and run_film.bat / .sh
film-run    drives GROMACS cycle by cycle (resumable): insert a batch (random orientation, random x/y, above the
            film, centre-of-mass velocity towards the film plus thermal velocities), grompp, mdrun; molecules that
            bounce off (above the film and moving up) are removed and deposited again; the film top and the box
            height follow the landed molecules only; at the end a relaxation run whose frames give Θ (theta --film).
"""
import json
import re
import os
import shutil
import subprocess

import numpy as np

from .mdsetup import read_itp, topology

KB = 0.0083144626           # kJ mol⁻¹ K⁻¹
SUB_TYPE = "SBC"
SUB_ATOMTYPE = f"{SUB_TYPE}    6  12.011  0.0000  A  0.339967  0.359824   ; frozen substrate carbon (GAFF ca)"


def read_geometry(path):
    """(elements, X Å) from fchk, xyz, Gaussian log (last orientation) or gro."""
    low = path.lower()
    if low.endswith((".fchk", ".fch")):
        from .gaussian_io import read_fchk
        from .orientation import Z2EL
        d = read_fchk(path)
        X = np.array(d["Current cartesian coordinates"]).reshape(-1, 3) * 0.529177210903
        return [Z2EL.get(int(z), str(z)) for z in d["Atomic numbers"]], X
    if low.endswith(".xyz"):
        with open(path, encoding="utf-8", errors="ignore") as stream:
            L = stream.read().splitlines()
        n = int(L[0].split()[0])
        rows = [ln.split() for ln in L[2:2 + n]]
        return [r[0].capitalize() for r in rows], np.array([[float(x) for x in r[1:4]] for r in rows])
    if low.endswith((".log", ".out")):
        import re
        from .orientation import Z2EL
        txt = open(path, encoding="utf-8", errors="ignore").read()
        k = max(txt.rfind("Standard orientation:"), txt.rfind("Input orientation:"))
        if k < 0:
            raise ValueError(f"{path}: no orientation block")
        sym, X = [], []
        for ln in txt[k:].splitlines()[5:]:
            if ln.strip().startswith("---"):
                break
            p = ln.split()
            sym.append(Z2EL.get(int(p[1]), p[1]))
            X.append([float(x) for x in p[3:6]])
        _ = re
        return sym, np.array(X)
    if low.endswith(".gro"):
        from .morphology import guess_element, read_gro
        f = read_gro(path, {0})[0]
        return [guess_element(n) for n in f["names"]], f["X"]
    if low.endswith((".pdb", ".ent", ".gjf", ".com")):
        from .gaussian_io import read_geometry as _rg
        atoms = _rg(path)
        return [s for s, *_ in atoms], np.array([xyz for _, *xyz in atoms], float)
    raise ValueError(f"{path}: geometry as .fchk, .xyz, .log, .gro, .gjf or .pdb")


def molecule(itp_path, geom_path):
    t = read_itp(itp_path)
    el, X = read_geometry(geom_path)
    if [e.capitalize() for e in el] != [e.capitalize() for e in t["elements"]]:
        raise ValueError(f"{geom_path}: atom order / elements differ from {itp_path} (use the geometry the itp was "
                         "made from)")
    mass = np.array([float(line.split()[7]) for line in _atom_lines(t["text"])])
    return {"itp": t, "X": X - X.mean(0), "mass": mass, "M": float(mass.sum()), "name": residue_name(t["name"])}


def _atom_lines(text):
    out, sec = [], None
    for raw in text.splitlines():
        ln = raw.split(";")[0].strip()
        if ln.startswith("["):
            sec = ln.strip("[] ").lower()
            continue
        if sec == "atoms" and ln:
            out.append(ln)
    return out


def residue_name(moltype):
    """Residue name of a molecule type in the MD (.gro allows 5 characters). v1.98.1 and earlier took the first 5
    characters of the moleculetype, so the Sobtop name CBP_01_S0_optfreq became CBP_0; v1.98.3 first removes the
    suffix of a batch1-gen job (_01_S0_optfreq, _01_..., trailing underscores): CBP_01_S0_optfreq → CBP,
    MTDATA_01_S0_optfreq → MTDAT, NPB → NPB."""
    base = re.sub(r"_\d\d(_\w*)?$", "", moltype).rstrip("_") or moltype
    return base[:5]


def _set_resname(text, resname):
    """Residue names in [ atoms ] → resname. mdrun writes them into its output gro, and film-run identifies the
    molecules by the residue name (Sobtop writes MOL). Returns (text, sorted set of the old names that differed)."""
    out, sec, old = [], None, set()
    for raw in text.splitlines(keepends=True):
        body = raw.split(";")[0]
        s = body.strip()
        if s.startswith("["):
            sec = s.strip("[] ").lower()
        elif sec == "atoms" and s:
            tok = list(re.finditer(r"\S+", body))
            if len(tok) >= 4 and tok[3].group() != resname:
                old.add(tok[3].group())
                a, b = tok[3].span()
                raw = raw[:a] + resname + raw[b:]
        out.append(raw)
    return "".join(out), sorted(old)


def _repair_resnames(st, mols):
    """Residues whose name is not a film molecule (e.g. MOL from a v1.58 film directory): identify them by their
    atom names and rename. Returns the number of residues renamed."""
    known = {m["name"] for m in mols} | {"SUB"}
    by_atoms = {tuple(x.split()[4][:5] for x in _atom_lines(m["itp"]["text"])): m["name"] for m in mols}
    n = 0
    for rn, idx in molecules_of(st):
        if rn in known:
            continue
        nm = by_atoms.get(tuple(st["names"][k] for k in idx))
        if nm is None:
            raise ValueError(f"residue {rn} ({len(idx)} atoms) matches none of the film molecules {sorted(known)}")
        for k in idx:
            st["resname"][k] = nm
        n += 1
    return n


def substrate(box_xy_nm, a_nm=0.42, gap_nm=0.34):
    """Two offset hexagonal layers of LJ carbon (Å coordinates), z = 2 and 2 + gap."""
    Lx, Ly = box_xy_nm
    nx = max(2, int(round(Lx / a_nm)))
    ny = max(2, int(round(Ly / (a_nm * np.sqrt(3) / 2))))
    ny += ny % 2
    ax, ay = Lx / nx, Ly / ny
    pts = []
    for layer in range(2):
        for i in range(nx):
            for j in range(ny):
                x = (i + 0.5 * (j % 2) + 0.5 * layer) * ax
                y = (j + layer / 3) * ay
                pts.append([x % Lx, y % Ly, 0.2 + layer * gap_nm])
    return np.array(pts) * 10.0


def composition(n_total, guest_M, host_M, wt_guest, host_ratio=None):
    """Deposition order: molecule kinds (0 = guest, 1… = hosts) with the guest weight fraction exact on average and
    evenly spread (error diffusion). No hosts: a neat film of the guest molecule."""
    if not host_M:
        return [0] * n_total, 1.0
    host_ratio = host_ratio or [1.0] * len(host_M)
    hr = np.asarray(host_ratio, float) / sum(host_ratio)
    Mh = float((hr * np.asarray(host_M)).sum())
    x_g = (wt_guest / guest_M) / (wt_guest / guest_M + (1 - wt_guest) / Mh)
    frac = np.concatenate([[x_g], (1 - x_g) * hr])
    acc = np.zeros(len(frac))
    seq = []
    for _ in range(n_total):
        acc += frac
        k = int(np.argmax(acc))
        acc[k] -= 1
        seq.append(k)
    return seq, float(x_g)


def setup(outdir, guest, hosts, wt=0.03, n_total=400, box_xy=(8.0, 8.0), per_cycle=4, cycle_ps=100.0,
          T_sub=300.0, T_mol=500.0, v_dep=0.1, final_ps=1000.0, host_ratio=None, rc=1.2, seed=1, T_final=None,
          cool_ps=1000.0, cg=False, nonbond=None, dt=None, speedup=None, insert_mode="random", grid=4,
          thermostats=1, new_cool_ps=None):
    """guest / hosts: (itp, geometry) pairs. Writes the recipe and the force field into outdir.
    T_final: deposit at T_sub, then cool linearly to T_final in cool_ps and relax final_ps at T_final (frames for
    theta etc. only from the part at T_final). MD vapour deposition works best near 0.85 Tg of the force field
    (bulk-run gives Tg), well above room temperature because of the MD time scale.
    cg: coarse-grained film — itp = CG itp (cg-bonded), geometry = _mapping.json (cg-map); nonbond = an itp with
    [ nonbond_params ] (cg-ibi) included after [ atomtypes ]; dt = time step / ps (default 0.002, CG 0.01);
    speedup = CG time-scale factor (cg-speedup), stored to report effective times.
    insert_mode: "random" (anywhere in x, y) or "grid" (the box split into grid × grid columns; each molecule of a
    batch goes to one of the columns with the fewest film atoms, so the film grows evenly).
    thermostats: 1 (whole film at T_sub) or 2 (molecules already in the film at T_sub; the batch inserted in this
    cycle starts at T_mol and is cooled linearly to T_sub in new_cool_ps, default the cycle length)."""
    os.makedirs(outdir, exist_ok=True)
    if cg:
        from .cgfilm import cg_molecule as build
    else:
        build = molecule
    mols = [build(*guest)] + [build(*h) for h in hosts]
    names = [m["name"] for m in mols]
    if len(set(names)) != len(names) or "SUB" in names:
        raise ValueError(f"molecule names (first 5 characters of the moleculetype without its job suffix) must differ and not be SUB: {names}")
    for m, (itp, geo) in zip(mols, [guest] + list(hosts)):
        shutil.copy(geo, os.path.join(outdir, os.path.basename(geo))) if not os.path.exists(
            os.path.join(outdir, os.path.basename(geo))) else None
        m["geom"] = os.path.basename(geo)
        m["itp_src"] = os.path.abspath(itp)
    renamed = []
    for m in mols:
        txt, was = _set_resname(m["itp"]["text"], m["name"])
        if was:
            m["itp"]["text"] = txt
            renamed.append({"moltype": m["itp"]["name"], "from": was, "to": m["name"]})
    seq, x_g = composition(n_total, mols[0]["M"], [m["M"] for m in mols[1:]], wt, host_ratio)
    S = substrate(box_xy)
    with open(os.path.join(outdir, "SUB.itp.part"), "w", encoding="utf-8") as fh:
        fh.write("[ moleculetype ]\nSUB 1\n\n[ atoms ]\n" + "".join(
            f"{k + 1:6d} {SUB_TYPE} 1 SUB C{(k % 999) + 1} {k + 1} 0.0 12.011\n" for k in range(len(S))))
    for m in mols:
        np.savetxt(os.path.join(outdir, f"{m['name']}_ref.txt"), m["X"], fmt="%.6f")
    rec = {"names": names, "moltypes": [m["itp"]["name"] for m in mols], "geoms": [m["geom"] for m in mols], "itps": [m["itp_src"] for m in mols],
           "M": [m["M"] for m in mols], "sequence": seq, "x_guest": x_g, "wt_guest": wt, "n_total": n_total,
           "box_xy_nm": list(box_xy), "per_cycle": per_cycle, "cycle_ps": cycle_ps, "T_sub": T_sub,
           "T_mol": T_mol, "v_dep_nm_ps": v_dep, "final_ps": final_ps, "rc": rc, "seed": seed,
           "T_final": T_sub if T_final is None else T_final,
           "cool_ps": 0.0 if T_final is None or T_final == T_sub else cool_ps,
           "n_sub": len(S), "done": 0, "cycle": 0, "status": "setup", "resname_fixed": renamed,
           "removed": 0, "requeued": 0, "cg": bool(cg), "dt": float(dt or (0.01 if cg else 0.002)),
           "speedup": float(speedup) if speedup else None, "insert": insert_mode, "grid": int(grid),
           "thermostats": int(thermostats),
           "new_cool_ps": float(new_cool_ps if new_cool_ps is not None else cycle_ps)}
    if insert_mode not in ("random", "grid"):
        raise ValueError("insert mode must be random or grid")
    if thermostats not in (1, 2):
        raise ValueError("thermostats must be 1 or 2")
    if grid < 1:
        raise ValueError("grid must be at least 1")
    _write_ff(outdir, mols)
    if nonbond:
        from .cgfilm import include_nonbond
        include_nonbond(os.path.join(outdir, "topol.top"), nonbond)
        rec["nonbond"] = os.path.basename(nonbond)
    write_mdp(outdir, rec)
    with open(os.path.join(outdir, "film.json"), "w") as fh:
        json.dump(rec, fh, indent=1)
    _scripts(outdir)
    return rec


def _write_ff(outdir, mols):
    from .mdsetup import split_sections
    tops = [m["itp"] for m in mols]
    sub = {"name": "SUB", "text": open(os.path.join(outdir, "SUB.itp.part")).read()}
    # topology() writes topol.top for an empty film; film-run rewrites the [molecules] list every cycle
    topology(tops + [sub], outdir, "vapour-deposited film", [("SUB", 1)], extra_atomtypes=[SUB_ATOMTYPE])
    os.remove(os.path.join(outdir, "SUB.itp.part"))
    _ = split_sections


def tc_block(rec, tau):
    """Thermostat lines of a deposition cycle. Two thermostats: OLD (substrate and film) at T_sub, NEW (the batch
    of this cycle) annealed linearly from T_mol to T_sub in new_cool_ps."""
    if rec.get("thermostats", 1) != 2:
        return f"tcoupl = V-rescale\ntc-grps = System\ntau-t = {tau:g}\nref-t = {rec['T_sub']:g}\n"
    Ts, Tm, tc = rec["T_sub"], rec["T_mol"], max(rec.get("new_cool_ps") or rec["cycle_ps"], 1e-3)
    return (f"tcoupl = V-rescale\ntc-grps = OLD NEW\ntau-t = {tau:g} {tau:g}\nref-t = {Ts:g} {Ts:g}\n"
            f"annealing = no single\nannealing-npoints = 0 2\nannealing-time = 0 {tc:g}\n"
            f"annealing-temp = {Tm:g} {Ts:g}\n")


def write_first_mdp(outdir, rec, text):
    """With two thermostats the first cycle has no film molecules yet (OLD = the frozen substrate, no degrees of
    freedom): deposit_first.mdp anneals the whole system instead."""
    if rec.get("thermostats", 1) != 2:
        return
    Ts, Tm, tc = rec["T_sub"], rec["T_mol"], max(rec.get("new_cool_ps") or rec["cycle_ps"], 1e-3)
    lines = [ln for ln in text.splitlines() if not ln.startswith(("tc-grps", "tau-t", "ref-t", "annealing"))]
    tau = 1.0 if rec.get("cg") else 0.5
    lines.append(f"tc-grps = System\ntau-t = {tau:g}\nref-t = {Ts:g}\nannealing = single\nannealing-npoints = 2\n"
                 f"annealing-time = 0 {tc:g}\nannealing-temp = {Tm:g} {Ts:g}")
    with open(os.path.join(outdir, "deposit_first.mdp"), "w") as fh:
        fh.write("\n".join(lines) + "\n")


def write_mdp(outdir, rec):
    if rec.get("cg"):
        from .cgfilm import write_cg_mdp
        return write_cg_mdp(outdir, rec)
    rc = rec["rc"]
    common = (f"cutoff-scheme = Verlet\nnstlist = 20\npbc = xyz\ncoulombtype = PME\newald-geometry = 3dc\n"
              f"rcoulomb = {rc}\nrvdw = {rc}\nDispCorr = no\nconstraints = h-bonds\nfreezegrps = SUB\n"
              "freezedim = Y Y Y\ncomm-mode = None\n")
    dep = (f"; Mobilis film-run: one deposition cycle\nintegrator = md\ndt = 0.002\n"
           f"nsteps = {int(rec['cycle_ps'] / 0.002)}\ncontinuation = yes\ngen-vel = no\n" + tc_block(rec, 0.5) +
           "nstxout-compressed = 0\nnstenergy = 5000\nnstlog = 5000\n" + common)
    write_first_mdp(outdir, rec, dep)
    cool, Tf = rec.get("cool_ps", 0.0), rec.get("T_final", rec["T_sub"])
    ann = (f"annealing = single\nannealing-npoints = 2\nannealing-time = 0 {cool:g}\n"
           f"annealing-temp = {rec['T_sub']:g} {Tf:g}\n") if cool > 0 else ""
    head = (f"; Mobilis film-run: cooling {rec['T_sub']:g} → {Tf:g} K in {cool:g} ps, then relaxation at {Tf:g} K "
            f"(frames for theta from {cool:g} ps on)\n" if cool > 0 else
            "; Mobilis film-run: relaxation of the deposited film, frames for theta\n")
    fin = (head + "integrator = md\ndt = 0.002\n"
           f"nsteps = {int(round((rec['final_ps'] + cool) / 0.002))}\ncontinuation = yes\ngen-vel = no\n"
           f"tcoupl = V-rescale\ntc-grps = System\ntau-t = 0.5\nref-t = {rec['T_sub']:g}\n" + ann +
           "nstxout-compressed = 5000\nnstenergy = 5000\n" + common)
    for fn, txt in (("deposit.mdp", dep), ("final.mdp", fin)):
        with open(os.path.join(outdir, fn), "w") as fh:
            fh.write(txt)


def _scripts(outdir):
    bat = ["@echo off", "rem ===== 蒸镀成膜 MD：逐批沉积分子 (可中断后再次运行，自动续算) =====",
           "rem 需要 gmx 在 PATH 中 (或设置 GMX)，以及安装了 Mobilis 的 python", "if not defined GMX set GMX=gmx",
           "if not defined NT set NT=auto", "cd /d %~dp0", "python -m mobility_tool film-run . --gmx %GMX% --nt %NT%",
           "if not \"%errorlevel%\"==\"0\" echo [NOT FINISHED] exit code %errorlevel%", "pause"]
    with open(os.path.join(outdir, "run_film.bat"), "wb") as fh:
        fh.write(("\r\n".join(bat) + "\r\n").encode("gbk"))
    with open(os.path.join(outdir, "run_film.sh"), "w", newline="\n") as fh:
        fh.write("#!/bin/bash\ncd \"$(dirname \"$0\")\"\npython -m mobility_tool film-run . --gmx ${GMX:-gmx} "
                 "--nt ${NT:-auto}\n")


# ---------------------------------------------------------------------------------------------------------- state


def _rot(rng):
    q = rng.normal(size=4)
    q /= np.linalg.norm(q)
    a, b, c, d = q
    return np.array([[a * a + b * b - c * c - d * d, 2 * (b * c - a * d), 2 * (b * d + a * c)],
                     [2 * (b * c + a * d), a * a - b * b + c * c - d * d, 2 * (c * d - a * b)],
                     [2 * (b * d - a * c), 2 * (c * d + a * b), a * a - b * b - c * c + d * d]])


def read_state(path):
    """gro with velocities → (resname list per atom, resid, names, X Å, V nm/ps or None, box Å)."""
    L = open(path).read().splitlines()
    n = int(L[1])
    body = L[2:2 + n]
    first = body[0]
    p1 = first.index(".", 20)
    w = first.index(".", p1 + 1) - p1
    X = np.empty((n, 3))
    V = np.zeros((n, 3))
    # GROMACS: velocities have one decimal more but the same field width as the positions (%8.3f / %8.4f)
    hasv = len(first.rstrip()) >= 20 + 6 * w
    resid, resn, names = [], [], []
    for a, ln in enumerate(body):
        resid.append(int(ln[0:5]))
        resn.append(ln[5:10].strip())
        names.append(ln[10:15].strip())
        X[a] = [float(ln[20 + w * c:20 + w * (c + 1)]) for c in range(3)]
        if hasv:
            o = 20 + 3 * w
            V[a] = [float(ln[o + w * c:o + w * (c + 1)]) for c in range(3)]
    b = [float(x) for x in L[2 + n].split()]
    box = np.diag(b[:3]) * 10.0
    return {"resname": resn, "resid": resid, "names": names, "X": X * 10.0, "V": V, "box": box}


def write_state(path, st, title="Mobilis film"):
    L = [title, f"{len(st['X']):5d}"]
    X = st["X"] / 10.0
    for a in range(len(X)):
        x, v = X[a], st["V"][a]
        L.append(f"{st['resid'][a] % 100000:5d}{st['resname'][a][:5]:<5s}{st['names'][a][:5]:>5s}{(a + 1) % 100000:5d}"
                 f"{x[0]:8.3f}{x[1]:8.3f}{x[2]:8.3f}{v[0]:8.4f}{v[1]:8.4f}{v[2]:8.4f}")
    b = np.diag(st["box"]) / 10.0
    L.append(f"{b[0]:10.5f}{b[1]:10.5f}{b[2]:10.5f}")
    with open(path, "w") as fh:
        fh.write("\n".join(L) + "\n")


def molecules_of(st):
    """[(resname, atom indices)] in order (residues are whole molecules)."""
    out, start = [], 0
    for a in range(1, len(st["X"]) + 1):
        if a == len(st["X"]) or st["resid"][a] != st["resid"][a - 1] or st["resname"][a] != st["resname"][a - 1]:
            out.append((st["resname"][start], np.arange(start, a)))
            start = a
    return out


def initial_state(outdir, rec):
    S = substrate(rec["box_xy_nm"])
    Lz = 12.0 + 0.5 * rec["n_total"] ** (1 / 3)                    # nm, grows when needed
    return {"resname": ["SUB"] * len(S), "resid": [1] * len(S), "names": [f"C{(k % 999) + 1}" for k in range(len(S))],
            "X": S, "V": np.zeros_like(S), "box": np.diag([rec["box_xy_nm"][0] * 10, rec["box_xy_nm"][1] * 10,
                                                           Lz * 10])}


def _zsub(st):
    return float(max(st["X"][idx, 2].max() for rn, idx in molecules_of(st) if rn == "SUB"))


def film_split(st, gap=15.0):
    """(landed, above): molecules of the film and molecules above it (still falling or bounced off). Centroids sorted
    by z from the substrate up; the film ends at the first gap > `gap` Å (from the substrate or between consecutive
    centroids). Each entry: (resname, atom indices, centroid z)."""
    cz = sorted(((rn, idx, float(st["X"][idx, 2].mean())) for rn, idx in molecules_of(st) if rn != "SUB"),
                key=lambda t: t[2])
    prev, k = _zsub(st), 0
    while k < len(cz) and cz[k][2] - prev <= gap:
        prev, k = max(prev, cz[k][2]), k + 1
    return cz[:k], cz[k:]


def film_top(st):
    """Top of the film: highest atom of the landed molecules (the substrate when there are none). Molecules still
    falling or bouncing off are not part of it (v1.58 took the highest atom of all molecules)."""
    landed, _ = film_split(st)
    return max([_zsub(st)] + [float(st["X"][idx, 2].max()) for _, idx, _ in landed])


def prune(st, rec, far=60.0):
    """Remove molecules above the film that move upwards (bounced off) or are more than `far` Å above its top, and
    molecules below the substrate (crossed the periodic z boundary). Falling molecules are kept. Returns
    (state, residue names of the removed molecules)."""
    landed, above = film_split(st)
    zsub, top = _zsub(st), film_top(st)
    keep = np.ones(len(st["X"]), bool)
    gone = []
    V = np.asarray(st["V"])
    for rn, idx, c in above:
        if V[idx, 2].mean() > 0 or c > top + far:
            keep[idx] = False
            gone.append(rn)
    for rn, idx, c in landed:
        if c < zsub:
            keep[idx] = False
            gone.append(rn)
    if not gone:
        return st, gone
    return {k: (np.asarray(v)[keep] if k in ("X", "V") else [x for x, m in zip(v, keep) if m] if isinstance(v, list)
                else v) for k, v in st.items()}, gone


def fit_box(st, mols):
    """Box height: room for the next insertion above the film and for every atom; grows when needed and shrinks
    again when it is much larger (a tall vacuum makes PME slow)."""
    R = max(np.linalg.norm(m["X"], axis=1).max() for m in mols)
    need = max(film_top(st) + 15.0 + 2 * R + 20.0, float(st["X"][:, 2].max()) + 20.0)
    if need > st["box"][2, 2] - 10.0 or st["box"][2, 2] > need + 120.0:
        st["box"][2, 2] = need + 40.0


def grid_cells(st, grid, n, rng):
    """The n columns (ix, iy) of a grid × grid split of the box with the fewest atoms of landed film molecules
    (ties broken at random); more molecules than columns: the order is repeated."""
    Lx, Ly = st["box"][0, 0], st["box"][1, 1]
    count = np.zeros((grid, grid))
    landed, _ = film_split(st)
    for _, idx, _ in landed:
        xy = st["X"][idx, :2]
        ix = np.floor((xy[:, 0] % Lx) / Lx * grid).astype(int) % grid
        iy = np.floor((xy[:, 1] % Ly) / Ly * grid).astype(int) % grid
        np.add.at(count, (ix, iy), 1)
    order = np.lexsort((rng.random(grid * grid), count.ravel()))
    cells = [divmod(int(k), grid) for k in order]
    return [cells[k % len(cells)] for k in range(n)], count


def insert(st, rec, mols, kinds, rng, min_d=None):
    """Add molecules of `kinds` above the film with random orientation; velocities: COM drift −v_dep ẑ + thermal.
    rec["insert"] == "grid": each molecule above one of the least filled columns (grid_cells)."""
    from scipy.spatial import cKDTree
    if min_d is None:                      # CG beads are larger than atoms (σ ≈ 0.5 nm): keep them further apart
        min_d = 5.0 if rec.get("cg") else 3.0
    top = film_top(st)
    Lx, Ly = st["box"][0, 0], st["box"][1, 1]
    fit_box(st, mols)
    cells = None
    if rec.get("insert") == "grid":
        g = int(rec.get("grid", 4))
        cells, _ = grid_cells(st, g, len(kinds), rng)
    placed = []
    nres = max(st["resid"]) if st["resid"] else 0
    for kk, kind in enumerate(kinds):
        m = mols[kind]
        for tr in range(200):
            Y = m["X"] @ _rot(rng).T
            if cells is not None and tr < 100:                    # stay in the chosen column first
                ix, iy = cells[kk]
                x, y = (ix + rng.random()) * Lx / g, (iy + rng.random()) * Ly / g
            else:
                x, y = rng.uniform(0, Lx), rng.uniform(0, Ly)
            c = np.array([x, y, top + 12.0 + np.abs(Y[:, 2]).max() + rng.uniform(0, 8.0)])
            Z = Y + c
            allX = np.concatenate([st["X"]] + [p for p in placed]) if placed else st["X"]
            img = np.concatenate([allX + [i * Lx, j * Ly, 0] for i in (-1, 0, 1) for j in (-1, 0, 1)])
            d, _ = cKDTree(img).query(Z)
            if d.min() > min_d:
                break
        placed.append(Z)
        nres += 1
        n = len(Z)
        vt = rng.normal(size=(n, 3)) * np.sqrt(KB * rec["T_mol"] / m["mass"])[:, None]
        vt -= (m["mass"][:, None] * vt).sum(0) / m["M"]                       # thermal part without drift
        Vn = vt + np.array([0, 0, -rec["v_dep_nm_ps"]])
        st["X"] = np.concatenate([st["X"], Z])
        st["V"] = np.concatenate([st["V"], Vn])
        st["resname"] += [m["name"]] * n
        st["resid"] += [nres] * n
        st["names"] += [a["name"] for a in m["itp"]["atoms"]]
    return st


def molecule_counts(st):
    """[molecules] entries: consecutive runs of the same residue name."""
    runs = []
    for rn, _ in molecules_of(st):
        if runs and runs[-1][0] == rn:
            runs[-1][1] += 1
        else:
            runs.append([rn, 1])
    return runs


def write_top(outdir, st, moltype=None):
    p = os.path.join(outdir, "topol.top")
    txt = open(p, encoding="utf-8").read()
    head = txt[:txt.index("[ molecules ]")]
    runs = [(moltype.get(rn, rn) if moltype else rn, c) for rn, c in molecule_counts(st)]
    with open(p, "w", encoding="utf-8") as fh:
        fh.write(head + "[ molecules ]\n" + "".join(f"{rn:<12s}{c:6d}\n" for rn, c in runs))


def write_index(outdir, st, n_new=0):
    """System, SUB, FILM; with n_new > 0 also NEW (the last n_new atoms: the batch of this cycle) and OLD (the
    rest) for two thermostats."""
    sub = [k + 1 for k, rn in enumerate(st["resname"]) if rn == "SUB"]
    allx = list(range(1, len(st["X"]) + 1))
    film = [k + 1 for k, rn in enumerate(st["resname"]) if rn != "SUB"]
    groups = (("System", allx), ("SUB", sub)) + ((("FILM", film),) if sub and film else ())
    if n_new:
        groups += (("OLD", allx[:-n_new]), ("NEW", allx[-n_new:]))
    with open(os.path.join(outdir, "index.ndx"), "w") as fh:
        for name, idx in groups:
            fh.write(f"[ {name} ]\n")
            for k in range(0, len(idx), 15):
                fh.write(" ".join(str(x) for x in idx[k:k + 15]) + "\n")


def _cmd(gmx):
    """gmx as a path / name, or a command list (e.g. [python, wrapper.py])."""
    return list(gmx) if isinstance(gmx, (list, tuple)) else [gmx]


def _gmx(gmx, args, log, cwd):
    with open(os.path.join(cwd, log), "a") as fh:
        r = subprocess.run(_cmd(gmx) + args, cwd=cwd, stdout=fh, stderr=subprocess.STDOUT, stdin=subprocess.DEVNULL)
    if r.returncode != 0:
        raise RuntimeError(f"gmx {' '.join(args[:1])} failed (see {log})")


# At the start; box shrank below the cells; cells shifted while the box shrank (compression from a loose box).
DD_ERRORS = ("There is no domain decomposition", "smallest allowed cell size", "domain decomposition grid has shifted too much",
             "domain decomposition cells, use 1 or more than")


def _dd_failed(text):
    text = " ".join(text.split())                      # GROMACS wraps its messages at 78 characters
    return any(e in text for e in DD_ERRORS)


def mdrun(gmx, deffnm, nt, mdrun_args, log, cwd, echo=print, speed=None, nsteps=0, resume=False, ranks=None):
    """mdrun -deffnm … -nt nt; when GROMACS finds no domain decomposition for the ranks it chose (small box, many
    threads, or a box that shrank under pressure coupling), run again with -ntmpi halved (same total threads, more
    OpenMP threads per rank) down to 1, continuing from <deffnm>.cpt when there is one. Returns the -ntmpi that
    worked (None: the first run did), so the caller can keep it for the next runs.
    speed: tested steps per second; a run that falls far below it is continued with half the threads (mdguard), and
    the caller finds the count that worked in the attribute mdrun.threads. resume: continue from the checkpoint.
    ranks: thread-MPI ranks to start with (the count that worked in the stage before); it can still be reduced."""
    from . import mdguard as MG
    from .parallel_limits import mdrun_threads
    if nt and mdrun_threads(nt) != nt:
        echo(f"mdrun threads {nt} → {mdrun_threads(nt)}")
        nt = mdrun_threads(nt)
    lp = os.path.join(cwd, log)
    extra, fixed = list(mdrun_args), "-ntmpi" in mdrun_args
    ntmpi, halved = None, 0
    if ranks and not fixed:
        ntmpi = ranks if nt % ranks == 0 else 1
    while True:
        cpt = os.path.exists(os.path.join(cwd, f"{deffnm}.cpt"))
        args = ["mdrun", "-deffnm", deffnm, "-nt", str(nt)] + extra
        if ntmpi:
            args += ["-ntmpi", str(ntmpi)]
        if "-cpt" not in extra:
            args += ["-cpt", "5"]
        if cpt and resume:
            args += ["-cpi", f"{deffnm}.cpt"]
        MG.check_free(cwd, deffnm)
        start = os.path.getsize(lp) if os.path.exists(lp) else 0
        try:
            state = MG.run_watched(_cmd(gmx), args, log, cwd, speed, nsteps, deffnm, echo)
            if state == "done":
                mdrun.threads = nt
                return ntmpi
        except MG.Stopped:
            raise
        except RuntimeError:
            with open(lp, encoding="utf-8", errors="ignore") as fh:
                fh.seek(start)
                tail = fh.read()
            if not _dd_failed(tail) or fixed or ntmpi == 1:
                raise
            ntmpi = max(1, (ntmpi or nt) // 2)
            echo(f"{deffnm}: the domain decomposition failed, mdrun again with -ntmpi {ntmpi}")
            resume = True
            continue
        if halved == 2 or nt == 1:
            raise MG.SlowRun(MG.msg("slow_stop", stage=deffnm, nt=nt))
        halved += 1
        nt, speed, resume = max(1, nt // 2), speed / 2, True
        if ntmpi:
            ntmpi = max(1, min(ntmpi, nt)) if nt % min(ntmpi, nt) == 0 else 1
        if fixed:
            k = extra.index("-ntmpi")
            if nt % int(extra[k + 1]):
                extra[k + 1] = "1"
        echo(MG.msg("slow_retry", stage=deffnm, nt=nt))


def run(outdir, gmx="gmx", nt=8, max_cycles=None, dry=False, echo=print, mdrun_args=(), test=False, max_hours=0,
        check_only=False):
    """Deposit until the recipe is complete, then relax. Resumable: state in film.json and film_current.gro.
    nt: threads, 0 = chosen by the speed test. test: measure the speed before the first cycle and stop when the rest
    would take longer than max_hours (0: no limit). check_only: stop after the test."""
    from . import mdguard as MG
    speed, tested, ranks = None, not (test or check_only or nt == 0), None
    recp = os.path.join(outdir, "film.json")
    rec = json.load(open(recp))
    names = rec["names"]
    moltype = dict(zip(names, rec["moltypes"]))
    moltype["SUB"] = "SUB"
    mols = []
    for nm, mt in zip(names, rec["moltypes"]):
        X = np.loadtxt(os.path.join(outdir, f"{nm}_ref.txt")).reshape(-1, 3)
        t = read_itp(os.path.join(outdir, f"{mt}.itp"))
        mass = np.array([float(x.split()[7]) for x in _atom_lines(t["text"])])
        mols.append({"name": nm, "X": X, "mass": mass, "M": float(mass.sum()), "itp": t})
    fixed_itp = []
    for m, mt in zip(mols, rec["moltypes"]):
        p = os.path.join(outdir, f"{mt}.itp")
        txt, was = _set_resname(open(p, encoding="utf-8").read(), m["name"])
        if was:
            open(p, "w", encoding="utf-8").write(txt)
            fixed_itp.append(f"{mt}.itp: {'/'.join(was)} -> {m['name']}")
        m["itp"]["text"] = txt
    if fixed_itp:
        echo("residue names set to the film molecule names in " + "; ".join(fixed_itp))
    cur = os.path.join(outdir, "film_current.gro")
    st = read_state(cur) if os.path.exists(cur) else initial_state(outdir, rec)
    nfix = _repair_resnames(st, mols)
    if nfix:
        echo(f"{nfix} molecules in film_current.gro renamed after their atom names (left by an older version)")
    rng = np.random.default_rng(rec["seed"] + rec["cycle"])
    cap = int(1.5 * rec["n_total"]) + rec["per_cycle"]
    if "requeued" not in rec:                                  # a directory from an older version
        rec["requeued"] = 0
        old = rec.get("removed", 0)
        if old and len(names) == 1 and rec["status"] != "finished":
            rec["sequence"] += [0] * old
            rec["requeued"] = old
            echo(f"{old} molecules removed by the older version are deposited again (the film keeps "
                 f"{rec['n_total']} molecules)")
        elif old:
            echo(f"{old} molecules were removed by the older version and are not replaced")
    cycles = 0
    while True:
        st, gone = prune(st, rec)
        if gone:
            rec["removed"] = rec.get("removed", 0) + len(gone)
            if len(rec["sequence"]) + len(gone) <= cap:
                rec["sequence"] += [names.index(rn) for rn in gone]     # deposit them again: the film keeps n_total
                rec["requeued"] += len(gone)
            else:
                echo(f"{len(gone)} molecules bounced off and are not replaced (more than {cap} insertions)")
        if rec["done"] >= len(rec["sequence"]) or (max_cycles is not None and cycles >= max_cycles):
            break
        k0 = rec["done"]
        kinds = rec["sequence"][k0:k0 + rec["per_cycle"]]
        n_before = len(st["X"])
        had_film = any(rn != "SUB" for rn in st["resname"])
        st = insert(st, rec, mols, kinds, rng)
        tag = f"cyc{rec['cycle']:04d}"
        write_state(os.path.join(outdir, f"{tag}_in.gro"), st, f"Mobilis film cycle {rec['cycle']}")
        write_top(outdir, st, moltype)
        two = rec.get("thermostats", 1) == 2
        write_index(outdir, st, len(st["X"]) - n_before if two else 0)
        mdp = "deposit.mdp" if (not two or had_film or not os.path.exists(os.path.join(outdir, "deposit_first.mdp"))) \
            else "deposit_first.mdp"
        if not dry:
            _gmx(gmx, ["grompp", "-f", mdp, "-c", f"{tag}_in.gro", "-p", "topol.top", "-n", "index.ndx",
                       "-o", f"{tag}.tpr", "-maxwarn", "2"], "film_gmx.log", outdir)
            nsteps, dt, _ = MG.mdp_steps(os.path.join(outdir, mdp))
            if not tested:
                tested = True
                r = MG.speed_test(gmx, tag, mdp, len(st["X"]), nt, outdir, echo, mdrun_args)
                nt, speed = r["nt"], r["speed"]
                rec["speed_test"] = r
                if speed:
                    left = nsteps * -(-(len(rec["sequence"]) - k0) // rec["per_cycle"])
                    left += MG.mdp_steps(os.path.join(outdir, "final.mdp"))[0]
                    MG.check_eta(left / speed / 3600, max_hours, echo)
            if check_only:
                return rec
            used = mdrun(gmx, tag, nt, mdrun_args, "film_gmx.log", outdir, echo, speed, nsteps, ranks=ranks)
            if speed and mdrun.threads < nt:
                nt, speed = mdrun.threads, speed / (nt / mdrun.threads)
            ranks = used or ranks                      # keep the rank count that works for the next cycles
            out = read_state(os.path.join(outdir, f"{tag}.gro"))
            if len(out["X"]) != len(st["X"]):
                raise RuntimeError(f"{tag}.gro has {len(out['X'])} atoms, the input {len(st['X'])}")
            out["resname"], out["resid"] = list(st["resname"]), list(st["resid"])   # mdrun writes the itp resnames
            st = out
            for ext in (".tpr", ".edr", ".log", ".cpt", "_prev.cpt", ".trr"):
                p = os.path.join(outdir, tag + ext)
                if os.path.exists(p) and ext != ".log":
                    os.remove(p)
        rec["done"] = k0 + len(kinds)
        rec["cycle"] += 1
        rec["status"] = "depositing"
        write_state(cur, st)
        json.dump(rec, open(recp, "w"), indent=1)
        landed, above = film_split(st)
        echo(f"cycle {rec['cycle']}: {len(landed)}/{rec['n_total']} molecules in the film, top "
             f"{(film_top(st) - _zsub(st)) / 10:.2f} nm above the substrate"
             + (f", {len(above)} still above it" if above else "")
             + (f", {len(gone)} bounced off (deposited again)" if gone else ""))
        cycles += 1
    if rec["done"] >= len(rec["sequence"]) and rec["status"] != "finished":
        write_state(os.path.join(outdir, "film_deposited.gro"), st)
        write_top(outdir, st, moltype)
        write_index(outdir, st)
        if not dry:
            src = ["final.mdp", "topol.top", "film_deposited.gro"]
            again = MG.can_resume(outdir, "final", src, rec.get("final_inputs"))
            if again:
                echo(MG.msg("resume", stage="final"))
            else:
                _gmx(gmx, ["grompp", "-f", "final.mdp", "-c", "film_deposited.gro", "-p", "topol.top", "-n",
                           "index.ndx", "-o", "final.tpr", "-maxwarn", "2"], "film_gmx.log", outdir)
                rec["final_inputs"] = MG.signature(outdir, src)
                json.dump(rec, open(recp, "w"), indent=1)
            nsteps, _, _ = MG.mdp_steps(os.path.join(outdir, "final.mdp"))
            if not tested:
                r = MG.speed_test(gmx, "final", "final.mdp", len(st["X"]), nt, outdir, echo, mdrun_args)
                nt, speed = r["nt"], r["speed"]
                if speed:
                    MG.check_eta(nsteps / speed / 3600, max_hours, echo)
            if check_only:
                return rec
            mdrun(gmx, "final", nt, mdrun_args, "film_gmx.log", outdir, echo, speed, nsteps, again, ranks)
            skip = ["-b", f"{rec['cool_ps']:g}"] if rec.get("cool_ps", 0.0) > 0 else []   # frames at T_final only
            r = subprocess.run(_cmd(gmx) + ["trjconv", "-f", "final.xtc", "-s", "final.tpr", "-o", "final_frames.gro",
                                "-pbc", "mol"] + skip, cwd=outdir, input=b"0\n", stdout=subprocess.DEVNULL,
                               stderr=subprocess.DEVNULL)
            if r.returncode != 0:
                raise RuntimeError("gmx trjconv failed")
        rec["status"] = "finished"
        json.dump(rec, open(recp, "w"), indent=1)
        if rec.get("cg"):
            echo("deposition finished (coarse-grained): cg-backmap final_frames.gro --species " + names[0]
                 + "=<mapping.json>,<all-atom itp> --library <all-atom frames>")
        else:
            echo("deposition finished: theta --film final_frames.gro --resname " + names[0])
    return rec


# ------------------------------------------------------------------------------------------------ several seeds
def setup_seeds(outdir, n_seeds, seed=1, **kw):
    """n_seeds independent films (seed, seed + 1, …) in outdir/seed_01 … with the same recipe; seeds.json lists
    them and run_seeds.sh / .bat runs them one after another (or give each directory to a cluster job)."""
    os.makedirs(outdir, exist_ok=True)
    dirs, recs = [], []
    for k in range(int(n_seeds)):
        d = os.path.join(outdir, f"seed_{k + 1:02d}")
        recs.append(setup(d, seed=seed + k, **kw))
        dirs.append(os.path.basename(d))
    info = {"seeds": [seed + k for k in range(int(n_seeds))], "dirs": dirs, "kind": "film-setup"}
    with open(os.path.join(outdir, "seeds.json"), "w") as fh:
        json.dump(info, fh, indent=1)
    with open(os.path.join(outdir, "run_seeds.sh"), "w", newline="\n") as fh:
        fh.write("#!/bin/bash\ncd \"$(dirname \"$0\")\"\n" + "".join(
            f"python -m mobility_tool film-run {d} --gmx ${{GMX:-gmx}} --nt ${{NT:-auto}}\n" for d in dirs))
    bat = ["@echo off", "cd /d %~dp0", "if not defined GMX set GMX=gmx", "if not defined NT set NT=auto"] + \
          [f"python -m mobility_tool film-run {d} --gmx %GMX% --nt %NT% || echo [NOT FINISHED] {d}" for d in dirs] + ["pause"]
    with open(os.path.join(outdir, "run_seeds.bat"), "wb") as fh:
        fh.write(("\r\n".join(bat) + "\r\n").encode("utf-8"))
    return recs, info
