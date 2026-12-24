"""Publication orbital figures and excited-state analyses (v1.39.0): smooth isosurfaces (refinement, normals,
Taubin), isovalue by enclosed fraction, frontier overlap / centroid distance, hole–electron indices from TD
configurations, geometry change between states, VMD / PyMOL scripts, CLI."""
import os
import subprocess
import sys
import tempfile

import numpy as np

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, ROOT)
sys.path.insert(0, os.path.join(ROOT, "tests"))

# child processes: UTF-8 output and English messages unless a test asks for Chinese (Windows, GUI language)
os.environ["PYTHONIOENCODING"] = "utf-8"  # _WINENV
os.environ.setdefault("MOBILIS_LANG", "en")
from fake_fchk import write_fake_fchk  # noqa: E402
from mobility_tool import orbplot as OP  # noqa: E402
from mobility_tool.gaussian_io import read_xyz  # noqa: E402
from mobility_tool.wavefunction import Wavefunction, isosurface  # noqa: E402


def td_log(path, homo):
    open(path, "w").write(f""" Excitation energies and oscillator strengths:

 Excited State   1:      Singlet-A      4.9000 eV  253.03 nm  f=0.0000  <S**2>=0.000
      {homo - 1} -> {homo + 1}        0.50000
      {homo} -> {homo + 2}        0.49000
      {homo} <- {homo + 2}        0.05000
 Excited State   2:      Singlet-A      5.2000 eV  238.43 nm  f=0.1000  <S**2>=0.000
      {homo} -> {homo + 1}        0.70711

 SavETr:  write IOETrn=   770 NScale= 10 NData=  16 NLR=1 NState=    2 LETran=     190.
""")


def main():
    d = tempfile.mkdtemp()
    f = os.path.join(d, "bz.fchk")
    write_fake_fchk(f, read_xyz(os.path.join(ROOT, "examples", "benzene.xyz")))
    w = Wavefunction(f)
    h = w.nalpha - 1
    cube = w.mo_cube(h, spacing_A=0.3)
    # refinement keeps the field; smooth surface lies on the same isovalue, normals unit, no faceting needed
    r2 = OP.refine(cube, 2)
    assert r2["data"].shape[0] == 2 * cube["data"].shape[0] and abs(r2["data"].max() - cube["data"].max()) < 0.10 * \
        abs(cube["data"]).max()
    v0, f0 = isosurface(cube, 0.03)
    v, fc, n = OP.smooth_isosurface(cube, 0.03)
    assert len(fc) > 2 * len(f0) and np.allclose(np.linalg.norm(n, axis=1), 1, atol=1e-6)
    from scipy.interpolate import RegularGridInterpolator
    g = [np.arange(s) for s in r2["data"].shape]
    ip = RegularGridInterpolator(g, r2["data"])
    from mobility_tool.gaussian_io import BOHR2ANG
    ax = np.asarray(r2["axes"])
    idx = np.linalg.solve(ax.T, (v / BOHR2ANG - r2["origin"]).T).T
    vals = ip(np.clip(idx, 0, np.array(r2["data"].shape) - 1))
    assert np.median(np.abs(vals - 0.03)) < 0.004, np.median(np.abs(vals - 0.03))
    # outward normal: the field decreases along n for a positive isovalue
    step = ip(np.clip(idx + 0.5 * np.linalg.solve(ax.T, (n / BOHR2ANG).T).T, 0, np.array(r2["data"].shape) - 1))
    assert np.mean(step < vals) > 0.9
    # isovalue by enclosed fraction
    iso = OP.iso_for_fraction(cube, 0.8)
    a = np.abs(cube["data"])
    assert abs((a[a >= iso] ** 2).sum() / (a ** 2).sum() - 0.8) < 0.02
    # frontier metrics: identical orbitals → overlap 1, distance 0
    m = OP.frontier_metrics(cube, cube)
    assert abs(m["overlap_abs"] - 1) < 1e-9 and m["centroid_distance_A"] < 1e-9
    lumo = w.mo_cube(h + 1, spacing_A=0.3)
    m2 = OP.frontier_metrics(cube, lumo)
    assert 0.2 < m2["overlap_abs"] < 1 and m2["centroid_distance_A"] < 0.5          # benzene: same centroid
    # hole–electron
    log = os.path.join(d, "td.log")
    td_log(log, h + 1)
    cfg, e, mult = OP.parse_td_configs(log, 1)
    assert [(c[0], c[1]) for c in cfg] == [(h, h + 2), (h + 1, h + 3)] and e == 4.9
    res, ch, ce = OP.hole_electron(w, log, 1, 0.3)
    dv = abs(np.linalg.det(ch["axes"])) * BOHR2ANG ** 3
    assert abs(ch["data"].sum() * dv - 1) < 1e-9 and abs(ce["data"].sum() * dv - 1) < 1e-9
    assert 0 < res["Sr"] <= 1 and res["D_A"] < 0.5 and res["t_A"] < 0 and "LE" in OP.classify(res)
    res2, _, _ = OP.hole_electron(w, log, 2, 0.3)                    # single HOMO→LUMO: hole = |HOMO|², electron = |LUMO|²
    assert abs(res2["Sr"] - m2["overlap_abs"]) < 0.02, (res2["Sr"], m2["overlap_abs"])
    # geometry change: rigid motion → RMSD 0; one displaced atom found
    sym = ["C"] * 6
    X = read_xyz(os.path.join(ROOT, "examples", "benzene.xyz"))
    P = np.array([a[1:] for a in X])
    S = [a[0] for a in X]
    th = 0.4
    Rz = np.array([[np.cos(th), -np.sin(th), 0], [np.sin(th), np.cos(th), 0], [0, 0, 1]])
    Q = P @ Rz.T + [1, 2, 3]
    gc = OP.geometry_change(S, P, Q)
    assert gc["rmsd_all"] < 1e-9
    Q2 = Q.copy()
    Q2[2] += [0.0, 0.0, 0.3]
    gc2 = OP.geometry_change(S, P, Q2, heavy_only_fit=False)
    assert 2 in np.argsort(gc2["disp"])[::-1][:2] and gc2["rmsd_all"] > 0.05 and abs(gc2["bonds"][0][6]) > 0.01
    _ = sym
    # figures and scripts
    info = OP.orbital_figure(w, os.path.join(d, "orb.png"), ("HOMO", "LUMO"), spacing_A=0.3, dpi=80,
                             cube_prefix=os.path.join(d, "bz"))
    assert os.path.getsize(os.path.join(d, "orb.png")) > 10000 and abs(info["gap_eV"] - (info["energies_eV"][1] -
                                                                                        info["energies_eV"][0])) < 1e-9
    assert os.path.exists(os.path.join(d, "bz_HOMO.cub"))
    vmd = OP.write_vmd(os.path.join(d, "o.vmd"), [os.path.join(d, "bz_HOMO.cub")], 0.03)
    pml = OP.write_pml(os.path.join(d, "o.pml"), [os.path.join(d, "bz_HOMO.cub")], 0.03)
    assert "Isosurface 0.0300" in open(vmd).read() and "isosurface" in open(pml).read()
    env = dict(os.environ, MOBILIS_LANG="zh")

    def cli(*args):
        r = subprocess.run([sys.executable, "-m", "mobility_tool", *args], cwd=ROOT, capture_output=True, text=True,
                           encoding="utf-8", errors="replace", timeout=600, env=env)
        assert r.returncode == 0, r.stderr[-2000:]
        return r.stdout
    o = cli("orbital-fig", f, "--orbitals", "HOMO-1,HOMO,LUMO", "--spacing", "0.3", "--dpi", "80", "--cubes",
            "--out", os.path.join(d, "o.png"))
    assert "能隙" in o and os.path.exists(os.path.join(d, "bz_orbitals.vmd"))
    o = cli("hole-electron", f, log, "--state", "1", "--spacing", "0.3", "--out", os.path.join(d, "he.png"))
    assert "Sr" in o and os.path.getsize(os.path.join(d, "he.png")) > 5000
    xyz2 = os.path.join(d, "b2.xyz")
    open(xyz2, "w").write(f"{len(S)}\nx\n" + "".join(f"{s} {x:.6f} {y:.6f} {z:.6f}\n" for s, (x, y, z) in zip(S, Q2)))
    o = cli("geom-diff", os.path.join(ROOT, "examples", "benzene.xyz"), xyz2, "--out", os.path.join(d, "gd"))
    assert "RMSD" in o and os.path.exists(os.path.join(d, "gd_b2.png"))
    print("[通过] 平滑等值面 (加密、法向、Taubin)、按包含比例取等值、前线轨道重叠与质心距离、空穴–电子分析、"
          "构型变化、论文图与 VMD / PyMOL 脚本、命令行")


if __name__ == "__main__":
    main()
