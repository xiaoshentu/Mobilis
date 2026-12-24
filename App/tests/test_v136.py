# -*- coding: utf-8 -*-
"""v1.87.0: gsp (spontaneous orientation polarization and surface potential of a film).

Independent checks: a film of point dipoles all along +z gives P_z = Σμ/V, the slope COUL·P/ε_r and a profile
potential step COUL·Σμ_z/A (exact for a dipole layer); flipping the dipoles flips the sign; random orientations give
≈ 0; charges are read from a film-setup directory; CLI in English and Chinese."""
import json
import os
import subprocess
import sys
import tempfile

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
sys.path.insert(0, ROOT)
os.environ["PYTHONIOENCODING"] = "utf-8"
os.environ.setdefault("MOBILIS_LANG", "en")
os.environ.setdefault("MPLBACKEND", "Agg")
from mobility_tool import surfpot as SP  # noqa: E402
from mobility_tool.morphology import write_gro  # noqa: E402

D = tempfile.mkdtemp()
Q, DIST = 0.25, 1.2                                # dipole 0.3 e·Å = 1.44 D


def film(mode, seed=0, nx=8, nz=12, a=6.0, nfr=2):
    rng = np.random.default_rng(seed)
    frames = []
    L = nx * a
    for k in range(nfr):
        X, names, resid, resn = [], [], [], []
        # substrate
        for i in range(nx):
            for j in range(nx):
                X.append([i * a, j * a, 2.0]); names.append("C1"); resid.append(1); resn.append("SUB")
        r = 1
        for i in range(nx):
            for j in range(nx):
                for m in range(nz):
                    c = np.array([i * a + 1, j * a + 1, 8.0 + m * a]) + rng.normal(scale=0.3, size=3)
                    if mode == "up":
                        u = np.array([0, 0, 1.0])
                    elif mode == "down":
                        u = np.array([0, 0, -1.0])
                    else:
                        u = rng.normal(size=3); u /= np.linalg.norm(u)
                    r += 1
                    X += [c - 0.5 * DIST * u, c + 0.5 * DIST * u]          # − then +
                    names += ["N1", "P1"]; resid += [r, r]; resn += ["DIP", "DIP"]
        frames.append({"names": names, "resid": np.array(resid), "resname": resn, "X": np.array(X),
                       "box": np.diag([L, L, 150.0]), "title": f"film t= {k}"})
    return frames


def test_up_down_random():
    ch = {"DIP": np.array([-Q, Q])}
    fr = film("up")
    res = SP.analyse(fr, ch, dz=0.1, trim=8.0, eps_r=3.0)
    A = 48.0 * 48.0
    n_int = res["interior_molecules_per_frame"]
    # interior: every molecule has μ_z = Q·DIST
    assert abs(res["dipole_order"] - 1) < 1e-9
    thick = res["thickness_nm"] * 10 - 16.0
    P = n_int * Q * DIST / (A * thick)
    assert abs(res["slope_bare_mV_nm"] - SP.COUL_V_A * P * 1e4) < 1e-6 * abs(res["slope_bare_mV_nm"])
    assert abs(res["slope_mV_nm"] * 3 - res["slope_bare_mV_nm"]) < 1e-9
    step = SP.COUL_V_A * 8 * 8 * 12 * Q * DIST / A
    assert abs(res["V_profile_bare_V"] / step - 1) < 0.03, (res["V_profile_bare_V"], step)
    assert res["V_profile_V"] > 0 and res["P_z_mC_m2"] > 0
    dn = SP.analyse(film("down"), ch, dz=0.1, trim=8.0)
    assert abs(dn["slope_mV_nm"] + res["slope_mV_nm"]) < 1e-6 * abs(res["slope_mV_nm"]) and dn["V_profile_V"] < 0
    rnd = SP.analyse(film("random", seed=3, nfr=4), ch, dz=0.1, trim=8.0)
    assert abs(rnd["dipole_order"]) < 0.1 and abs(rnd["slope_mV_nm"]) < 0.15 * abs(res["slope_mV_nm"])
    return res


def test_film_dir_and_cli():
    fd = os.path.join(D, "film")
    os.makedirs(fd)
    json.dump({"names": ["DIP"], "moltypes": ["DIPOLE"]}, open(os.path.join(fd, "film.json"), "w"))
    open(os.path.join(fd, "DIPOLE.itp"), "w").write(
        f"[ moleculetype ]\nDIPOLE 3\n\n[ atoms ]\n1 n 1 DIP N1 1 {-Q} 14.0\n2 p 1 DIP P1 2 {Q} 14.0\n")
    ch = SP.film_charges(fd)
    assert np.allclose(ch["DIP"], [-Q, Q])
    write_gro(os.path.join(fd, "final_frames.gro"), film("up"))
    for lang in ("en", "zh"):
        env = {**os.environ, "MOBILIS_LANG": lang}
        out = os.path.join(D, f"gsp_{lang}")
        r = subprocess.run([sys.executable, "-m", "mobility_tool", "gsp", "--film-dir", fd, "--trim", "8",
                            "--thickness", "100", "--out", out], cwd=ROOT, capture_output=True, text=True,
                           encoding="utf-8", env=env, timeout=300)
        assert r.returncode == 0, r.stdout + r.stderr
        js = json.load(open(out + ".json", encoding="utf-8"))
        assert js["slope_mV_nm"] > 0 and os.path.exists(out + ".png")
        if lang == "zh":
            assert "表面电势" in r.stdout, r.stdout


def main():
    res = test_up_down_random()
    print(f"  aligned dipole film: {res['slope_mV_nm']:.0f} mV/nm (ε_r 3), P_z {res['P_z_mC_m2']:.2f} mC/m²")
    test_film_dir_and_cli()
    print("test_v136 ok")


if __name__ == "__main__":
    main()
