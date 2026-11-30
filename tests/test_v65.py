"""Crystal preparation and GROMACS set-up (v1.35.0): cif-clean (solvent split, SQUEEZE / mask block, void
fraction, desolvated P1 CIF) and md-setup (itp atom order by bond graph, supercell, reduced triclinic box,
topol.top / mdp / scripts), the reduced box read back by ceds traj (exttraj.box_basis)."""
import os
import subprocess
import sys
import tempfile

import numpy as np

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, ROOT)

# child processes: UTF-8 output and English messages unless a test asks for Chinese (Windows, GUI language)
os.environ["PYTHONIOENCODING"] = "utf-8"  # _WINENV
os.environ.setdefault("MOBILIS_LANG", "en")
from mobility_tool import crysprep as CP  # noqa: E402
from mobility_tool import exttraj, mdsetup as MS  # noqa: E402
from mobility_tool.crystal import find_molecules, read_cif  # noqa: E402

CIF = os.path.join(ROOT, "tests", "data", "pentacene_RT.cif")


def solvate_cif(path, src):
    """Pentacene in an expanded cell (×1.35, molecules kept rigid) + one CH2Cl2 in the largest gap + an Olex2 mask."""
    crys = read_cif(src)
    mols = find_molecules(crys)
    f = 1.35
    lat = np.asarray(crys["lattice"]) * f
    big = dict(crys, lattice=lat, cell=[x * f for x in crys["cell"][:3]] + list(crys["cell"][3:]))
    moved = [dict(m, cart=np.asarray(m["cart"]) + (f - 1) * np.asarray(m["centroid"])) for m in mols]
    allx = np.concatenate([m["cart"] for m in moved])
    inv = np.linalg.inv(lat)
    best = None
    for fr in np.random.default_rng(1).random((3000, 3)):
        x = fr @ lat
        dd = np.linalg.norm(((((allx - x) @ inv) + 0.5) % 1 - 0.5) @ lat, axis=1).min()
        if best is None or dd > best[0]:
            best = (dd, x)
    c = best[1]
    sol = {"symbols": ["C", "Cl", "Cl", "H", "H"],
           "cart": np.array([c, c + [1.76, 0, 0], c + [-0.59, 1.66, 0], c + [-0.36, -0.5, 0.88], c + [-0.36, -0.5, -0.88]])}
    CP.write_p1_cif(path, big, moved + [sol])
    mask = ("\nloop_\n_smtbx_masks_void_nr\n_smtbx_masks_void_average_x\n_smtbx_masks_void_average_y\n"
            "_smtbx_masks_void_average_z\n_smtbx_masks_void_volume\n_smtbx_masks_void_count_electrons\n"
            "_smtbx_masks_void_content\n1 0.5 0.5 0.5 230.0 84.0 ?\n")
    open(path, "a").write(mask)
    return best[0]


def make_itp(path, symbols, X, perm, name="PEN"):
    """GAFF-like itp of the molecule with the atoms in the order perm (crystal index of itp atom k)."""
    S = [symbols[i] for i in perm]
    Y = np.asarray(X)[perm]
    bonds = MS.crystal_bonds(S, Y)
    L = ["[ atomtypes ]", "; name at.num mass charge ptype sigma epsilon",
         "ca 6 12.01 0.0 A 0.339967 0.359824", "ha 1 1.008 0.0 A 0.259964 0.06276",
         "", "[ moleculetype ]", f"{name} 3", "", "[ atoms ]"]
    q = 0.0
    for k, e in enumerate(S):
        qq = -0.115 if e == "C" and sum(1 for b in bonds if k in b) == 3 and any(S[j] == "H" for b in bonds if k in b
                                                                                 for j in b if j != k) else 0.0
        q += qq
        L.append(f"{k + 1:5d} {'ca' if e == 'C' else 'ha'} 1 {name} {e}{k + 1} {k + 1} {qq:.4f} "
                 f"{12.011 if e == 'C' else 1.008}")
    L += ["", "[ bonds ]"] + [f"{i + 1} {j + 1} 1 0.14 300000" for i, j in bonds]
    open(path, "w").write("\n".join(L) + "\n")


def main():
    d = tempfile.mkdtemp()
    # ---- cif-clean on the plain crystal: no solvent, small void
    rep = CP.clean(CIF, os.path.join(d, "clean.cif"))
    assert rep["solvent_removed"] == 0 and rep["n_host_per_cell"] == 2 and rep["host"] == "C22H14", rep["host"]
    assert rep["void_host"]["fraction"] < 0.03
    re2 = read_cif(os.path.join(d, "clean.cif"))
    m2 = find_molecules(re2)
    assert len(m2) == 2 and len(re2["symbols"]) == 72
    # ---- with a solvent molecule and a mask block
    crys = read_cif(CIF)
    P = os.path.join(d, "solv.cif")
    gap = solvate_cif(P, CIF)
    assert gap > 3.0, gap
    rep = CP.clean(P, os.path.join(d, "solv_clean.cif"))
    print(CP.report_text(rep))
    assert rep["kinds"]["CH2Cl2"]["count"] == 1 and rep["kinds"]["CH2Cl2"]["role"] == "solvent"
    assert rep["squeeze"]["electrons"] == 84 and abs(rep["squeeze_solvent_per_host"]["CH2Cl2"] - 1.0) < 1e-9
    assert rep["void_host"]["fraction"] > rep["void_all"]["fraction"]
    assert len(read_cif(os.path.join(d, "solv_clean.cif"))["symbols"]) == 72
    # ---- void: a cell with one atom in a big box → nearly all void
    box = {"lattice": np.eye(3) * 12.0}
    v = CP.void_fraction(box, ["C"], np.zeros((1, 3)), probe=1.2)
    exp = 1 - 4 / 3 * np.pi * 1.7 ** 3 / 12 ** 3        # occupiable volume = cell − vdW sphere
    assert abs(v["fraction"] - exp) < 0.01, (v["fraction"], exp)
    # ---- md-setup: itp with shuffled atom order
    mols = find_molecules(crys)
    m0 = mols[0]
    perm = np.random.default_rng(3).permutation(len(m0["symbols"]))
    itp = os.path.join(d, "PEN.itp")
    make_itp(itp, m0["symbols"], m0["cart"], perm)
    t = MS.read_itp(itp)
    assert t["elements"].count("C") == 22 and len(t["bonds"]) == 40
    q = MS.match_order(t, mols[1]["symbols"], mols[1]["cart"])
    Bi = {tuple(sorted(b)) for b in t["bonds"]}
    Bc = {tuple(sorted(b)) for b in MS.crystal_bonds([mols[1]["symbols"][i] for i in q], np.asarray(mols[1]["cart"])[q])}
    assert Bi == Bc
    sys_ = MS.build(CIF, [t], cutoff_nm=1.2)
    B = sys_["box"]
    w = [abs(np.linalg.det(B)) / np.linalg.norm(np.cross(B[(k + 1) % 3], B[(k + 2) % 3])) for k in range(3)]
    assert min(w) >= 27.0 - 1e-6, w
    assert abs(B[1, 0]) <= B[0, 0] / 2 + 1e-9 and abs(B[2, 0]) <= B[0, 0] / 2 + 1e-9 and abs(B[2, 1]) <= B[1, 1] / 2 + 1e-9
    nm = int(np.prod(sys_["supercell"])) * 2
    assert sys_["n_atoms"] == 36 * nm and sys_["blocks"][0][1] == nm
    out = os.path.join(d, "md")
    MS.write(sys_, out, "pen", temps=(300.0, 200.0))
    for fn in ("pen.gro", "topol.top", "PEN.itp", "em.mdp", "nvt_300K.mdp", "npt_200K.mdp", "prod_300K.mdp",
               "run_md.bat", "run_md.sh"):
        assert os.path.exists(os.path.join(out, fn)), fn
    top = open(os.path.join(out, "topol.top")).read()
    assert "[ defaults ]" in top and f"PEN         {nm:6d}" in top
    prod = open(os.path.join(out, "prod_300K.mdp")).read()
    assert "nstxout-compressed = 5" in prod and "anisotropic" in prod and "ref-t           = 300" in prod
    bat = open(os.path.join(out, "run_md.bat"), "rb").read()
    assert b"\r\n" in bat and "能量最小化".encode("gbk") in bat
    # ---- the .gro back through ceds traj (exttraj), also with a re-reduced box (b' = b + a, c' = c − b)
    from mobility_tool.hopping import crystal_edges
    ce, _ = crystal_edges(CIF)
    gro = open(os.path.join(out, "pen.gro")).read().splitlines()
    frames = "\n".join(gro * 3) + "\n"
    open(os.path.join(d, "f.gro"), "w").write(frames)
    ext = exttraj.ExternalCrystalMD(ce, os.path.join(d, "f.gro"))
    s = ext.summary()
    print(exttraj.summary_text(ext))
    assert tuple(s["supercell"]) == tuple(sys_["supercell"]) and s["mapping_rmsd_max_A"] < 0.05
    Bn = B.copy()
    Bn[1] += Bn[0]
    Bn[2] -= Bn[1]
    Mi, sc = exttraj.box_basis(Bn, ce.crys["lattice"])
    assert sc == tuple(sys_["supercell"]) and np.allclose(Mi @ Bn @ np.linalg.inv(B), np.round(Mi @ Bn @ np.linalg.inv(B)))
    vals = Bn / 10
    gl = gro[:-1] + [" ".join(f"{x:10.5f}" for x in [vals[0, 0], vals[1, 1], vals[2, 2], vals[0, 1], vals[0, 2],
                                                         vals[1, 0], vals[1, 2], vals[2, 0], vals[2, 1]])]
    open(os.path.join(d, "g.gro"), "w").write("\n".join(gl * 3) + "\n")
    ext2 = exttraj.ExternalCrystalMD(ce, os.path.join(d, "g.gro"))
    assert tuple(ext2.summary()["supercell"]) == tuple(sys_["supercell"])
    assert np.allclose(ext2.frames["Q"], ext.frames["Q"], atol=1e-3)
    # ---- CLI
    r = subprocess.run([sys.executable, "-m", "mobility_tool", "md-setup", "--cif", CIF, "--itp", itp, "--outdir",
                        os.path.join(d, "md2"), "--temps", "300,250"], cwd=ROOT, capture_output=True, text=True, encoding="utf-8", errors="replace",
                       timeout=600, env=dict(os.environ, MOBILIS_LANG="zh"))
    print(r.stdout[-1200:])
    assert r.returncode == 0, r.stderr[-2000:]
    assert "ceds traj" in r.stdout and os.path.exists(os.path.join(d, "md2", "prod_250K.mdp"))
    r = subprocess.run([sys.executable, "-m", "mobility_tool", "cif-clean", P, "--out", os.path.join(d, "c3.cif")],
                       cwd=ROOT, capture_output=True, text=True, encoding="utf-8", errors="replace", timeout=600, env=dict(os.environ, MOBILIS_LANG="zh"))
    assert r.returncode == 0 and "CH2Cl2" in r.stdout, r.stderr[-2000:]
    print("[通过] cif-clean (溶剂、SQUEEZE / mask、空隙、去溶剂 CIF) 与 md-setup (itp 原子顺序、超胞、三斜盒子、拓扑、mdp、"
          "脚本)；约化盒子由 ceds traj 正确读回")


if __name__ == "__main__":
    main()
