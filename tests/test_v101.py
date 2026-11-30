"""v1.62.1: Tg from ρ(T) of bulk-run (two-line fit); film-setup --T-final: deposit at T_sub, cool, relax at T_final;
film-density wording."""
import json
import os
import subprocess
import sys
import tempfile

import numpy as np

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, ROOT)
sys.path.insert(0, os.path.join(ROOT, "tests"))

from mobility_tool import bulk as BK  # noqa: E402
from mobility_tool import film as FM  # noqa: E402
from test_v65 import make_itp  # noqa: E402
from test_v67 import CIF  # noqa: E402

FAKE = [sys.executable, os.path.join(ROOT, "tests", "fake_gmx.py")]


def main():
    # Tg: exact two-line data, break at 455 K
    T = np.arange(312.5, 600, 25.0)
    r = np.where(T < 455, 1.0 - 3e-4 * (T - 455), 1.0 - 7e-4 * (T - 455))
    tg = BK.fit_tg(np.c_[T, r])
    assert abs(tg["Tg_K"] - 455) <= 1 and abs(tg["slope_glass"] + 3e-4) < 1e-6 and abs(tg["slope_melt"] + 7e-4) < 1e-6
    assert tg["Tg_range_K"][0] <= tg["Tg_K"] <= tg["Tg_range_K"][1] and tg["rms_g_cm3"] < 1e-9
    assert BK.fit_tg([[300, 1.0], [400, 0.9]]) is None
    # the TAPC curve of 2026-11-29 (GAFF, 100 K/ns): Tg 458 K, 453–466 K without an end point
    tapc = [[312.5, 1.0028], [337.5, 0.9954], [362.5, 0.9887], [387.5, 0.9795], [412.5, 0.9708], [437.5, 0.9616],
            [462.5, 0.9516], [487.5, 0.9323], [512.5, 0.9175], [537.5, 0.9015], [562.5, 0.8822], [587.5, 0.8573]]
    t2 = BK.fit_tg(tapc)
    assert abs(t2["Tg_K"] - 458) <= 2 and t2["Tg_range_K"][0] >= 450 and t2["Tg_range_K"][1] <= 470, t2
    from mobility_tool.crystal import find_molecules, read_cif
    m0 = find_molecules(read_cif(CIF))[0]
    with tempfile.TemporaryDirectory() as d:
        itp = os.path.join(d, "PEN.itp")
        make_itp(itp, m0["symbols"], m0["cart"], np.arange(len(m0["symbols"])), name="PEN")
        xyz = os.path.join(d, "pen.xyz")
        open(xyz, "w").write(f"{len(m0['symbols'])}\npen\n" + "".join(
            f"{s} {x:.6f} {y:.6f} {z:.6f}\n" for s, (x, y, z) in zip(m0["symbols"], m0["cart"])))
        fd = os.path.join(d, "f")
        env = dict(os.environ, PYTHONIOENCODING="utf-8", MOBILIS_LANG="en")
        out = subprocess.run([sys.executable, "-m", "mobility_tool", "film-setup", "--guest-itp", itp, "--guest-geom",
                              xyz, "--n", "8", "--box", "3", "--T-sub", "390", "--T-final", "300", "--cool-ps", "500",
                              "--final-ps", "200", "--outdir", fd], cwd=ROOT, env=env, capture_output=True, text=True)
        assert out.returncode == 0 and "linear cooling in 500 ps to 300 K" in out.stdout, out.stdout + out.stderr
        fin = open(os.path.join(fd, "final.mdp")).read()
        dep = open(os.path.join(fd, "deposit.mdp")).read()
        assert "annealing-temp = 390 300" in fin and "annealing-time = 0 500" in fin and "nsteps = 350000" in fin
        assert "ref-t = 390" in dep and "annealing" not in dep
        rec = FM.run(fd, FAKE, nt=2, echo=lambda s: None)
        assert rec["status"] == "finished" and rec["T_final"] == 300 and rec["cool_ps"] == 500
        # without --T-final: unchanged recipe
        f2 = os.path.join(d, "g")
        FM.setup(f2, (itp, xyz), [], 1.0, 8, (3.0, 3.0), final_ps=200.0)
        fin2 = open(os.path.join(f2, "final.mdp")).read()
        assert "annealing" not in fin2 and "nsteps = 100000" in fin2
        # film-density wording (English)
        g = os.path.join(fd, "film_deposited.gro")
        out = subprocess.run([sys.executable, "-m", "mobility_tool", "film-density", g, "--margin", "0.3"], cwd=ROOT,
                             env=env, capture_output=True, text=True)
        assert out.returncode == 0, out.stderr
        assert "frame 1 / 1" in out.stdout and ", > 0.6 nm: " in out.stdout, out.stdout
    print("test_v101 ok")


if __name__ == "__main__":
    main()
