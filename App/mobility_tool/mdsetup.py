"""GROMACS crystal MD set-up from a CIF and Sobtop (GAFF / AMBER) topologies (md-setup).

  CIF (host, optional explicit solvent) + molecule .itp/.top from Sobtop
    → each crystal molecule matched atom by atom to the itp order (graph isomorphism, elements from the masses)
    → supercell with every box width ≥ 2 × (cut-off + margin), box reduced to the GROMACS triclinic form
    → <name>.gro, topol.top, em / nvt / npt / prod mdp per temperature, run_md.bat (Windows, GBK) and run_md.sh
The production run writes frames every 5 fs (τ_c of the coupling fluctuations is 20–100 fs) and is converted to a
whole-molecule .gro trajectory that `ceds traj` reads without MDAnalysis:
    python -m mobility_tool ceds traj --cif X.cif --traj prod_300K.gro,prod_250K.gro --temps 300,250 …
NPT: Parrinello–Rahman, anisotropic with fixed cell angles (off-diagonal compressibilities 0), so the crystal can
expand per axis but not shear away.
"""
import os
import re

import numpy as np

from .crystal import find_molecules, read_cif
from .gaussian_io import COVALENT_RADII

MASS = {"H": 1.008, "B": 10.81, "C": 12.011, "N": 14.007, "O": 15.999, "F": 18.998, "Si": 28.085, "P": 30.974,
        "S": 32.06, "Cl": 35.45, "Br": 79.904, "I": 126.904, "Al": 26.982, "Zn": 65.38, "Ir": 192.217, "Pt": 195.08,
        "Cu": 63.546}


def element_from_mass(m):
    m = float(m)
    if m < 4.5:                                         # H, D, hydrogen-mass repartitioning (≤ 4)
        return "H"
    return min(MASS, key=lambda e: abs(MASS[e] - m))


def read_itp(path):
    """Molecule topology: name, atom names, elements, charges, bonds (0-based), the text (without [system] /
    [molecules]) and whether it carries [defaults]."""
    text = open(path, encoding="utf-8", errors="ignore").read()
    sec, name, atoms, bonds, keep = None, None, [], [], []
    has_defaults = False
    for raw in text.splitlines():
        line = raw.split(";")[0].strip()
        m = re.match(r"\[\s*(\w+)\s*\]", line)
        if m:
            sec = m.group(1).lower()
            has_defaults |= sec == "defaults"
        if sec not in ("system", "molecules"):
            keep.append(raw)
        if not line or m or line.startswith("#"):
            continue
        p = line.split()
        if sec == "moleculetype" and name is None:
            name = p[0]
        elif sec == "atoms" and len(p) >= 5:
            mass = float(p[7]) if len(p) >= 8 else None
            el = element_from_mass(mass) if mass is not None else re.match(r"[A-Za-z][a-z]?", p[4]).group(0).title()
            atoms.append({"nr": int(p[0]), "type": p[1], "name": p[4], "charge": float(p[6]) if len(p) >= 7 else 0.0,
                          "element": el})
        elif sec == "bonds" and len(p) >= 2:
            bonds.append((int(p[0]) - 1, int(p[1]) - 1))
    if not atoms:
        raise ValueError(f"{path}: no [ atoms ] section")
    return {"name": name or "MOL", "atoms": atoms, "elements": [a["element"] for a in atoms], "bonds": bonds,
            "text": "\n".join(keep) + "\n", "has_defaults": has_defaults, "path": path,
            "charge": float(sum(a["charge"] for a in atoms))}


def _graph(elements, bonds):
    import networkx as nx
    g = nx.Graph()
    for i, e in enumerate(elements):
        g.add_node(i, el=e)
    g.add_edges_from(bonds)
    return g


def crystal_bonds(symbols, X, scale=1.2):
    from scipy.spatial import cKDTree
    X = np.asarray(X, float)
    rad = np.array([COVALENT_RADII.get(s, 1.5) for s in symbols])
    pairs = cKDTree(X).query_pairs(2 * scale * rad.max(), output_type="ndarray")
    d = np.linalg.norm(X[pairs[:, 0]] - X[pairs[:, 1]], axis=1)
    ok = d < scale * (rad[pairs[:, 0]] + rad[pairs[:, 1]])
    return [tuple(map(int, p)) for p in pairs[ok]]


def match_order(itp, symbols, X):
    """perm with crystal atom perm[k] ↔ itp atom k (bond-graph isomorphism with elements)."""
    from networkx.algorithms import isomorphism as iso
    from collections import Counter
    if Counter(itp["elements"]) != Counter(symbols):
        ci, cc = Counter(itp["elements"]), Counter(symbols)
        diff = {e: cc.get(e, 0) - ci.get(e, 0) for e in set(ci) | set(cc) if cc.get(e, 0) != ci.get(e, 0)}
        raise ValueError(f"{itp['name']}: crystal molecule and itp differ in composition (crystal − itp: {diff}); "
                         "missing H in the CIF or a different molecule")
    g1 = _graph(itp["elements"], itp["bonds"])
    g2 = _graph(list(symbols), crystal_bonds(symbols, X))
    gm = iso.GraphMatcher(g1, g2, node_match=lambda a, b: a["el"] == b["el"])
    for m in gm.isomorphisms_iter():
        return np.array([m[k] for k in range(len(symbols))])
    raise ValueError(f"{itp['name']}: bond graph of the crystal molecule differs from the itp (check bond lengths, "
                     "disorder or protonation)")


def choose_supercell(lat, min_width_nm):
    """Smallest n_a, n_b, n_c with every perpendicular box width ≥ min_width."""
    lat = np.asarray(lat, float)
    V = abs(np.linalg.det(lat))
    w = [V / np.linalg.norm(np.cross(lat[(k + 1) % 3], lat[(k + 2) % 3])) for k in range(3)]
    return tuple(int(np.ceil(10 * min_width_nm / x)) for x in w)


def reduce_box(B):
    """GROMACS triclinic form: a along x, b in xy, |b_x| ≤ a_x/2, |c_x| ≤ a_x/2, |c_y| ≤ b_y/2 (same lattice)."""
    B = np.array(B, float)
    B[2] -= np.round(B[2, 1] / B[1, 1]) * B[1]
    B[2] -= np.round(B[2, 0] / B[0, 0]) * B[0]
    B[1] -= np.round(B[1, 0] / B[0, 0]) * B[0]
    return B


def build(cif, itps, supercell=None, min_width_nm=None, cutoff_nm=1.2, keep_solvent=False):
    """Molecules of the supercell in itp order, wrapped into the reduced box. Returns dict for write()."""
    crys = read_cif(cif)
    lat = np.asarray(crys["lattice"], float)
    mols = find_molecules(crys)
    from .crysprep import formula
    tops = {formula(t["elements"]): t for t in itps}
    big = max(len(m["symbols"]) for m in mols)
    use, skipped = [], {}
    for m in mols:
        f = formula(m["symbols"])
        if f not in tops:
            if len(m["symbols"]) > 0.5 * big:
                raise ValueError(f"no itp for the host molecule {f}")
            skipped[f] = skipped.get(f, 0) + 1
            continue
        if len(m["symbols"]) <= 0.5 * big and not keep_solvent:
            skipped[f] = skipped.get(f, 0) + 1
            continue
        perm = match_order(tops[f], m["symbols"], m["cart"])
        use.append((tops[f], np.asarray(m["cart"], float)[perm]))
    sc = tuple(supercell) if supercell else choose_supercell(lat, min_width_nm or 2 * (cutoff_nm + 0.15))
    B = reduce_box(np.diag(sc) @ lat)
    inv = np.linalg.inv(B)
    order = sorted(range(len(use)), key=lambda k: list(tops).index(formula(use[k][0]["elements"])))
    blocks = []                                          # consecutive molecules of the same type (for [molecules])
    X, names, resid, resname = [], [], [], []
    r = 0
    for k in order:
        t, Y = use[k]
        for a in range(sc[0]):
            for b in range(sc[1]):
                for c in range(sc[2]):
                    Z = Y + np.array([a, b, c], float) @ lat
                    f = Z.mean(0) @ inv
                    Z = Z - np.floor(f) @ B                 # whole molecule, centroid inside the reduced box
                    r += 1
                    X.append(Z)
                    names += [at["name"] for at in t["atoms"]]
                    resid += [r] * len(Z)
                    resname += [t["name"][:5]] * len(Z)
                    if blocks and blocks[-1][0] is t:
                        blocks[-1][1] += 1
                    else:
                        blocks.append([t, 1])
    q = sum(t["charge"] * n for t, n in blocks)
    return {"X": np.concatenate(X), "names": names, "resid": resid, "resname": resname, "box": B, "supercell": sc,
            "blocks": blocks, "skipped": skipped, "n_atoms": int(sum(len(x) for x in X)), "charge": q,
            "lattice": lat, "cif": cif}


MDP_COMMON = """; Mobilis md-setup: {title}
cutoff-scheme   = Verlet
nstlist         = 20
coulombtype     = PME
rcoulomb        = {rc}
rvdw            = {rc}
DispCorr        = EnerPres
pbc             = xyz
constraints     = h-bonds
constraint-algorithm = lincs
"""


def mdp_files(T, rc=1.2, nvt_ps=20, npt_ps=200, prod_ps=50, out_fs=5):
    pc = ("pcoupl          = Parrinello-Rahman\npcoupltype      = anisotropic\ntau-p           = 10.0\n"
          "ref-p           = 1 1 1 0 0 0\ncompressibility = 4.5e-5 4.5e-5 4.5e-5 0 0 0\nrefcoord-scaling = com\n")
    tc = f"tcoupl          = V-rescale\ntc-grps         = System\ntau-t           = 0.1\nref-t           = {T:g}\n"
    em = MDP_COMMON.format(title="energy minimization", rc=rc).replace("constraints     = h-bonds", "constraints     = none") + \
        "integrator      = steep\nemtol           = 100\nnsteps          = 5000\n"
    nvt = MDP_COMMON.format(title=f"NVT {T:g} K", rc=rc) + \
        f"integrator      = md\ndt              = 0.001\nnsteps          = {int(nvt_ps * 1000)}\n" + tc + \
        f"gen-vel         = yes\ngen-temp        = {T:g}\ngen-seed        = -1\nnstenergy       = 500\n"
    npt = MDP_COMMON.format(title=f"NPT {T:g} K (lattice equilibration)", rc=rc) + \
        f"integrator      = md\ndt              = 0.001\nnsteps          = {int(npt_ps * 1000)}\ncontinuation    = yes\n" + \
        tc + pc + "nstenergy       = 500\nnstxout-compressed = 5000\n"
    prod = MDP_COMMON.format(title=f"production {T:g} K, frames every {out_fs} fs for ceds traj", rc=rc) + \
        f"integrator      = md\ndt              = 0.001\nnsteps          = {int(prod_ps * 1000)}\ncontinuation    = yes\n" + \
        tc + pc + f"nstenergy       = 1000\nnstxout-compressed = {int(out_fs)}\ncompressed-x-precision = 10000\n"
    return {"em": em, "nvt": nvt, "npt": npt, "prod": prod}


def split_sections(text):
    """[defaults] lines, [atomtypes] lines and the rest of an itp/top text. GROMACS needs every [atomtypes] before the
    first [moleculetype], so several Sobtop itp files (each with its own [atomtypes]) cannot simply be included in
    a row: the atom types are merged into the top file and the itp files keep only the molecule."""
    defaults, atypes, rest, sec = [], [], [], None
    for raw in text.splitlines():
        m = re.match(r"\s*\[\s*(\w+)\s*\]", raw.split(";")[0])
        if m:
            sec = m.group(1).lower()
            if sec in ("defaults", "atomtypes"):
                continue
        (defaults if sec == "defaults" else atypes if sec == "atomtypes" else rest).append(raw)
    return defaults, atypes, "\n".join(rest) + "\n"


def topology(tops, outdir, title, molecules, extra_atomtypes=()):
    """Write the itp files (molecule only) and topol.top with merged [defaults] / [atomtypes].
    tops: read_itp dicts; molecules: [(name, count)] in coordinate order."""
    defaults, types, seen_t = None, [], {}
    for t in tops:
        d, a, rest = split_sections(t["text"])
        dl = [x for x in d if x.split(";")[0].strip()]
        if dl and defaults is None:
            defaults = dl
        for ln in a:
            key = ln.split(";")[0].split()
            if not key:
                continue
            if key[0] in seen_t:
                if seen_t[key[0]] != key[1:]:
                    raise ValueError(f"atom type {key[0]} defined differently in two itp files")
                continue
            seen_t[key[0]] = key[1:]
            types.append(ln)
        with open(os.path.join(outdir, f"{t['name']}.itp"), "w", encoding="utf-8") as fh:
            fh.write(rest)
    for ln in extra_atomtypes:
        key = ln.split()[0]
        if key not in seen_t:
            seen_t[key] = ln.split()[1:]
            types.append(ln)
    top = [f"; Mobilis: {title}", "[ defaults ]"]
    top += defaults or ["; nbfunc comb-rule gen-pairs fudgeLJ fudgeQQ  (AMBER / GAFF)", "1 2 yes 0.5 0.8333"]
    top += ["", "[ atomtypes ]"] + types + [""]
    top += [f'#include "{t["name"]}.itp"' for t in tops]
    top += ["", "[ system ]", title, "", "[ molecules ]"]
    top += [f"{n:<12s}{c:6d}" for n, c in molecules if c]
    with open(os.path.join(outdir, "topol.top"), "w", encoding="utf-8") as fh:
        fh.write("\n".join(top) + "\n")
    return os.path.join(outdir, "topol.top")


def write(sys_, outdir, name, temps=(300.0,), rc=1.2, nvt_ps=20, npt_ps=200, prod_ps=50, out_fs=5):
    from .morphology import write_gro
    os.makedirs(outdir, exist_ok=True)
    gro = os.path.join(outdir, f"{name}.gro")
    write_gro(gro, [{"X": sys_["X"], "names": sys_["names"], "resid": sys_["resid"], "resname": sys_["resname"],
                     "box": sys_["box"], "title": f"{name} {'x'.join(map(str, sys_['supercell']))} supercell"}])
    tops, seen = [], set()
    for t, _ in sys_["blocks"]:
        if t["name"] not in seen:
            seen.add(t["name"])
            tops.append(t)
    topology(tops, outdir, f"{name} crystal, {os.path.basename(sys_['cif'])} supercell {sys_['supercell']}",
             [(t["name"], n) for t, n in sys_["blocks"]])
    for T in temps:
        for k, txt in mdp_files(T, rc, nvt_ps, npt_ps, prod_ps, out_fs).items():
            if k == "em" and T != temps[0]:
                continue
            fn = "em.mdp" if k == "em" else f"{k}_{T:g}K.mdp"
            with open(os.path.join(outdir, fn), "w", encoding="utf-8") as fh:
                fh.write(txt)
    _scripts(outdir, name, temps)
    return {"gro": gro, "top": os.path.join(outdir, "topol.top")}


def _scripts(outdir, name, temps):
    ts = " ".join(f"{T:g}" for T in temps)
    sh = ["#!/bin/bash", "# Mobilis md-setup: EM → NVT → NPT → production per temperature, then whole-molecule .gro frames",
          "set -e", "GMX=${GMX:-gmx}", "NT=${NT:-8}",
          f"$GMX grompp -f em.mdp -c {name}.gro -p topol.top -o em.tpr -maxwarn 1",
          "$GMX mdrun -deffnm em -nt $NT", f"for T in {ts}; do",
          "  $GMX grompp -f nvt_${T}K.mdp -c em.gro -p topol.top -o nvt_${T}K.tpr -maxwarn 1",
          "  $GMX mdrun -deffnm nvt_${T}K -nt $NT",
          "  $GMX grompp -f npt_${T}K.mdp -c nvt_${T}K.gro -t nvt_${T}K.cpt -p topol.top -o npt_${T}K.tpr -maxwarn 1",
          "  $GMX mdrun -deffnm npt_${T}K -nt $NT",
          "  $GMX grompp -f prod_${T}K.mdp -c npt_${T}K.gro -t npt_${T}K.cpt -p topol.top -o prod_${T}K.tpr -maxwarn 1",
          "  $GMX mdrun -deffnm prod_${T}K -nt $NT",
          "  echo 0 | $GMX trjconv -f prod_${T}K.xtc -s prod_${T}K.tpr -o prod_${T}K_frames.gro -pbc mol",
          "done"]
    with open(os.path.join(outdir, "run_md.sh"), "w", newline="\n") as fh:
        fh.write("\n".join(sh) + "\n")
    bat = ["@echo off", "setlocal enabledelayedexpansion",
           "rem ===== GROMACS 晶体 MD：能量最小化 → NVT → NPT → 产出，再转成整分子 .gro 轨迹给 ceds traj =====",
           "rem 请把 gmx.exe 所在目录加入 PATH，或修改下面的 GMX；NT 为使用的线程数 (最多 64)；中断后再次运行会接着算",
           "if not defined GMX set GMX=gmx", "if not defined NT set NT=16",
           "if %NT% GTR 64 set NT=64", "cd /d %~dp0",
           "where %GMX% >nul 2>nul || (echo [错误] 找不到 %GMX%，请设置 GMX 或 PATH & pause & exit /b 1)",
           f"if not exist em.gro (",
           f"    %GMX% grompp -f em.mdp -c {name}.gro -p topol.top -o em.tpr -maxwarn 1 || goto :fail",
           "    %GMX% mdrun -deffnm em -nt %NT% || goto :fail", ")",
           f"for %%T in ({ts}) do call :temp %%T", "echo 全部 MD 结束", "pause", "exit /b", "", ":temp",
           "set T=%1", "echo ==== %T% K ====",
           "if not exist nvt_%T%K.gro (",
           "    %GMX% grompp -f nvt_%T%K.mdp -c em.gro -p topol.top -o nvt_%T%K.tpr -maxwarn 1 || goto :fail",
           "    %GMX% mdrun -deffnm nvt_%T%K -nt %NT% -cpt 5 -cpi nvt_%T%K.cpt || goto :fail", ")",
           "if not exist npt_%T%K.gro (",
           "    %GMX% grompp -f npt_%T%K.mdp -c nvt_%T%K.gro -t nvt_%T%K.cpt -p topol.top -o npt_%T%K.tpr -maxwarn 1 || goto :fail",
           "    %GMX% mdrun -deffnm npt_%T%K -nt %NT% -cpt 5 -cpi npt_%T%K.cpt || goto :fail", ")",
           "if not exist prod_%T%K.gro (",
           "    %GMX% grompp -f prod_%T%K.mdp -c npt_%T%K.gro -t npt_%T%K.cpt -p topol.top -o prod_%T%K.tpr -maxwarn 1 || goto :fail",
           "    %GMX% mdrun -deffnm prod_%T%K -nt %NT% -cpt 5 -cpi prod_%T%K.cpt || goto :fail", ")",
           "echo 0 | %GMX% trjconv -f prod_%T%K.xtc -s prod_%T%K.tpr -o prod_%T%K_frames.gro -pbc mol",
           "exit /b", "", ":fail", "echo [错误] GROMACS 出错，请查看上面的信息", "pause", "exit /b 1"]
    with open(os.path.join(outdir, "run_md.bat"), "wb") as fh:
        fh.write(("\r\n".join(bat) + "\r\n").encode("gbk"))


def summary_text(sys_, outdir, name, temps, cif):
    L = [f"超胞 {sys_['supercell'][0]}×{sys_['supercell'][1]}×{sys_['supercell'][2]}：{sys_['n_atoms']} 个原子，"
         f"盒子 {np.linalg.norm(sys_['box'][0]) / 10:.2f} × {np.linalg.norm(sys_['box'][1]) / 10:.2f} × "
         f"{np.linalg.norm(sys_['box'][2]) / 10:.2f} nm",
         "分子: " + ", ".join(f"{t['name']} × {n}" for t, n in sys_["blocks"])]
    if sys_["skipped"]:
        L.append("未放入 MD 的分子 (溶剂，无 itp 或未用 --keep-solvent): " +
                 ", ".join(f"{k} × {v} / 晶胞" for k, v in sys_["skipped"].items()))
    if abs(sys_["charge"]) > 1e-3:
        L.append(f"[注意] 体系总电荷 {sys_['charge']:+.4f} e (itp 电荷之和不为零)")
    L.append(f"已写出 {outdir}: {name}.gro, topol.top, em / nvt / npt / prod mdp, run_md.bat, run_md.sh")
    tl = ",".join(f"prod_{T:g}K_frames.gro" for T in temps)
    L.append("MD 结束后: python -m mobility_tool ceds traj --cif " + os.path.basename(cif) + " --source eht" +
             f" --traj {tl} --temps {','.join(f'{T:g}' for T in temps)} --out ceds_traj.csv")
    L.append("         python -m mobility_tool hopping --cif " + os.path.basename(cif) +
             " --stats ceds_traj.csv --lam-h <λ_h> --lam-e <λ_e>")
    return "\n".join(L)
