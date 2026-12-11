# -*- coding: utf-8 -*-
"""v1.87.0: refractive --td (n(λ) and absorption k(λ) for in-plane and out-of-plane light from the excited states).

Independent checks: one state gives the static α_xx = 2|d|²/E (au); the background is what the states leave of α(0);
with no state the result equals the one-oscillator dispersion of v1.81; the absorption of a weak band peaks at the state's
wavelength (a strong one is red-shifted by the local field) and k_e/k_o follow the orientation (standing dipoles: k_e > k_o, flat: k_o > k_e, isotropic: equal);
the film average of rotations equals ⟨R α Rᵀ⟩; dipoles of a TD output in another orientation are rotated into the
frame of the polarizability; CLI in English and Chinese writes λ n k tables with k > 0."""
import json
import os
import subprocess
import sys
import tempfile

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
sys.path.insert(0, ROOT)
sys.path.insert(0, HERE)
os.environ["PYTHONIOENCODING"] = "utf-8"
os.environ.setdefault("MOBILIS_LANG", "en")
os.environ.setdefault("MPLBACKEND", "Agg")
from mobility_tool import refractive as RF  # noqa: E402
from test_v111 import _archive_log  # noqa: E402

D = tempfile.mkdtemp()
SYM = ["C", "C", "C", "C", "H", "H"]
X = np.array([[0, 0, -2.0], [0, 0.6, -0.7], [0, 0, 0.7], [0, 0.6, 2.0], [0, 1.5, 2.6], [0, -0.9, -2.6]])
ALPHA = np.diag([50.0, 60.0, 150.0])
N = 1.1 * RF.N_A / 300.0


def test_sos():
    E, d = np.array([3.0]), np.array([[2.0, 0, 0]])
    a = RF.sos_alpha(E, d, 0.0, 0.0).real
    assert abs(a[0, 0] - 2 * 4.0 / (3.0 / RF.HARTREE_EV)) < 1e-9 and abs(a[1, 1]) < 1e-12
    bg, cover = RF.background(a + np.diag([10.0, 20.0, 30.0]), E, d)
    assert np.allclose(bg, np.diag([10.0, 20.0, 30.0])) and 0 < cover < 1
    # no states: same as the one-oscillator dispersion
    lams = RF.lambda_grid("450:800:50")
    rows, _ = RF.sos_dispersion(ALPHA, np.array([4.0]), np.zeros((1, 3)), RF.lab_operator(), N, lams, 0.1, 4.0)
    ref = RF.dispersion(np.eye(3) * np.trace(ALPHA) / 3, 1.1, 300.0, 4.0, lams)
    for r, q in zip(rows, ref):
        assert abs(r["n_iso"] - q["n_iso"]) < 1e-9 and r["k_iso"] < 1e-12


def test_absorption_orientation():
    E = np.array([2.5])                                       # 496 nm
    d = np.array([[0, 0, 2.5]])                               # along the long axis (z) of ALPHA
    lams = RF.lambda_grid("420:640:4")
    res = {}
    for key, lab in (("stand", RF.lab_operator(alpha=ALPHA, S=1.0)), ("flat", RF.lab_operator(alpha=ALPHA, S=-0.5)),
                     ("iso", RF.lab_operator())):
        rows, info = RF.sos_dispersion(ALPHA, E, d, lab, N, lams, 0.15)
        res[key] = rows
    k = [r["k_iso"] for r in res["iso"]]
    peak = lams[int(np.argmax(k))]
    # the Lorentz local field shifts a strong band to the red (condensed phase); a weak one stays at the state
    assert RF.HC_EV_NM / 2.5 - 4 < peak < RF.HC_EV_NM / 2.5 + 40, peak
    weak, _ = RF.sos_dispersion(ALPHA, E, d * 0.1, RF.lab_operator(), N, lams, 0.15)
    pw = lams[int(np.argmax([r["k_iso"] for r in weak]))]
    assert abs(pw - RF.HC_EV_NM / 2.5) < 4.5 and pw < peak, (pw, peak)
    i = int(np.argmax(k))
    assert res["stand"][i]["k_e"] > 5 * res["stand"][i]["k_o"]
    assert res["flat"][i]["k_o"] > 5 * res["flat"][i]["k_e"]
    assert abs(res["iso"][i]["k_o"] - res["iso"][i]["k_e"]) < 1e-9
    # anomalous dispersion: n rises towards the band from the red side
    nr = [r["n_iso"] for r in res["iso"] if r["lambda_nm"] > peak + 40]
    assert all(x > y for x, y in zip(nr, nr[1:]))


def test_film_operator():
    from scipy.spatial.transform import Rotation
    R = Rotation.random(50, random_state=2).as_matrix()
    lab = RF.lab_operator(R=R)
    T = np.mean([r @ ALPHA @ r.T for r in R], axis=0)
    assert np.allclose(lab(ALPHA), T)


def td_log(path, sym, X, states):
    L = [" Standard orientation:", " " + "-" * 60, " Center Atomic Atomic Coordinates (Angstroms)",
         " Number Number Type X Y Z", " " + "-" * 60]
    Z = {"C": 6, "H": 1}
    for k, (s, x) in enumerate(zip(sym, X)):
        L.append(f" {k + 1:6d} {Z[s]:10d} 0 {x[0]:12.6f}{x[1]:12.6f}{x[2]:12.6f}")
    L += [" " + "-" * 60, " Ground to excited state transition electric dipole moments (Au):",
          "       state          X           Y           Z        Dip. S.      Osc."]
    for k, (e, d) in enumerate(states):
        f = 2 / 3 * e / RF.HARTREE_EV * float(np.dot(d, d))
        L.append(f" {k + 1:9d} {d[0]:11.4f} {d[1]:11.4f} {d[2]:11.4f} {np.dot(d, d):11.4f} {f:10.4f}")
    for k, (e, d) in enumerate(states):
        L.append(f" Excited State {k + 1:3d}:      Singlet-A      {e:.4f} eV  {RF.HC_EV_NM / e:.2f} nm  f=0.1")
    L.append(" Normal termination of Gaussian 16")
    open(path, "w").write("\n".join(L) + "\n")


def test_td_read_align():
    from scipy.spatial.transform import Rotation
    Rm = Rotation.from_euler("xyz", [30, 70, -40], degrees=True).as_matrix()
    Xr = (X - X.mean(0)) @ Rm.T + [1.0, -2.0, 0.5]
    d_ref = np.array([0.3, 0.2, 2.5])
    p = os.path.join(D, "td.log")
    td_log(p, SYM, Xr, [(2.5, Rm @ d_ref), (3.6, Rm @ np.array([1.0, 0, 0]))])
    td = RF.read_td_states(p)
    assert np.allclose(td["E_eV"], [2.5, 3.6])
    d, rmsd = RF.align_states(td, SYM, X)
    assert rmsd < 1e-3 and np.allclose(d[0], d_ref, atol=2e-3) and np.allclose(d[1], [1, 0, 0], atol=2e-3)
    return p


def test_cli(p):
    _archive_log(os.path.join(D, "polar.log"), SYM, X, [50, 0, 60, 0, 0, 150])
    for lang in ("en", "zh"):
        env = {**os.environ, "MOBILIS_LANG": lang}
        pre = os.path.join(D, f"r_{lang}")
        r = subprocess.run([sys.executable, "-m", "mobility_tool", "refractive", "--polar", os.path.join(D, "polar.log"),
                            "--mw", "500", "--density", "1.1", "--S", "-0.3", "--td", p, "--lam", "420:700:10",
                            "--write-nk", pre + "_o.nk", "--write-nk-e", pre + "_e.nk", "--out", pre], cwd=ROOT,
                           capture_output=True, text=True, encoding="utf-8", env=env, timeout=300)
        assert r.returncode == 0, r.stdout + r.stderr
        a = np.loadtxt(pre + "_o.nk")
        assert a.shape[1] == 3 and a[:, 2].max() > 0.01
        e = np.loadtxt(pre + "_e.nk")
        assert a[:, 2].max() > e[:, 2].max()                 # flat-lying long axis: in-plane light absorbs more
        js = json.load(open(pre + ".json", encoding="utf-8"))
        assert js["sos"]["n_states"] == 2 and "k_o" in js["dispersion"][0]
        if lang == "zh":
            assert "吸收" in r.stdout, r.stdout


def main():
    test_sos(); test_absorption_orientation(); test_film_operator()
    p = test_td_read_align(); test_cli(p)
    print("test_v135 ok")


if __name__ == "__main__":
    main()
