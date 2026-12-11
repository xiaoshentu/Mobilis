# -*- coding: utf-8 -*-
"""v1.85.0: cg-ibi (bead RDFs, PMF start, IBI update, pressure ramp, 12-6 fit, GROMACS tables).

Independent checks: random beads give g(r) ≈ 1; the IBI step leaves U unchanged when the RDFs agree and raises U where
the current RDF is too high; a too-high pressure gives an attractive (negative) ramp at short range; an exact 12-6
potential is fitted back; the table force column is −dU/dr; CLI first iteration and an update in English and
Chinese."""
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
from mobility_tool import cgmap as CG  # noqa: E402
from mobility_tool.morphology import read_gro, write_gro  # noqa: E402

D = tempfile.mkdtemp()
MP = {"n_atoms": 1, "symbols": ["C"], "beads": [{"name": "B1", "atoms": [0], "mass": 72.0, "type": "T1",
                                                  "sigma_nm": 0.47}], "bonds": [], "types": {"T1": "C1"}}


def random_frames(path, n=600, L=40.0, nf=3):
    rng = np.random.default_rng(2)
    fr = []
    for _ in range(nf):
        fr.append({"names": ["B1"] * n, "resid": np.arange(1, n + 1), "resname": ["CGM"] * n,
                   "X": rng.uniform(0, L, (n, 3)), "box": np.diag([L, L, L]), "title": "rnd"})
    write_gro(path, fr)


def test_rdf_and_updates():
    p = os.path.join(D, "rnd.gro"); random_frames(p)
    r, g, rho = CG.bead_rdf(read_gro(p), MP, 12.0, 0.5)
    sel = (r > 3) & (r < 12)
    assert abs(g["T1-T1"][sel].mean() - 1) < 0.05 and abs(rho["T1"] - 600 / 40.0 ** 3) < 1e-6
    rr = np.arange(0.1, 12.0, 0.2)
    gt = np.where(rr < 3.5, 0.0, 1 + 0.3 * np.exp(-(rr - 4.5) ** 2))
    U0 = CG.pmf(gt, 300.0)
    assert np.all(np.isfinite(U0)) and U0[0] > U0[20] and abs(U0[-1]) < 1e-12
    same = CG.ibi_update(U0, gt, gt, 300.0, smooth=1)
    assert np.allclose(same, U0)
    gc = gt.copy(); gc[(rr > 4) & (rr < 5)] *= 1.3
    up = CG.ibi_update(U0, gc, gt, 300.0, smooth=1)
    assert np.all((up - U0)[(rr > 4) & (rr < 5)] > (up - U0)[-1] + 0.01)
    ramp = CG.pressure_ramp(rr, 500.0, 1.0, 300.0)
    assert ramp[0] < 0 and abs(ramp[-1]) < 1e-12 and CG.pressure_ramp(rr, -500.0, 1.0, 300.0)[0] > 0
    s, e = 0.47, 3.0
    U = 4 * e * ((s / (rr / 10)) ** 12 - (s / (rr / 10)) ** 6)
    fs, fe, rms = CG.fit_lj(rr, U, 300.0)
    assert abs(fs - s) < 1e-3 and abs(fe - e) < 1e-2
    t = os.path.join(D, "table.xvg")
    CG.write_table(t, rr, U0)
    a = np.loadtxt(t)
    assert a.shape[1] == 7
    k = np.argmin(abs(a[:, 0] - 0.5))
    assert abs(a[k, 6] + (a[k + 1, 5] - a[k - 1, 5]) / (a[k + 1, 0] - a[k - 1, 0])) < 1e-3 * max(1, abs(a[k, 6]))


def test_cli():
    p = os.path.join(D, "tgt.gro"); random_frames(p)
    mpf = os.path.join(D, "m_mapping.json"); json.dump(MP, open(mpf, "w"))
    for lang in ("en", "zh"):
        env = {**os.environ, "MOBILIS_LANG": lang}
        out = os.path.join(D, f"ibi_{lang}")
        r = subprocess.run([sys.executable, "-m", "mobility_tool", "cg-ibi", "--mapping", mpf, "--target", p, "--r-max",
                            "12", "--out", out], cwd=ROOT, capture_output=True, text=True, encoding="utf-8", env=env,
                           timeout=300)
        assert r.returncode == 0, r.stdout + r.stderr
        assert os.path.exists(os.path.join(out, "table_T1_T1.xvg"))
        r = subprocess.run([sys.executable, "-m", "mobility_tool", "cg-ibi", "--state", os.path.join(out, "ibi_state.json"),
                            "--current", p, "--pressure", "300"], cwd=ROOT, capture_output=True, text=True,
                           encoding="utf-8", env=env, timeout=300)
        assert r.returncode == 0, r.stdout + r.stderr
        st = json.load(open(os.path.join(out, "ibi_state.json"), encoding="utf-8"))
        assert st["iteration"] == 1 and st["history"][0]["rdf_error"]["T1-T1"] < 1e-9
        if lang == "zh":
            assert "迭代" in r.stdout, r.stdout


def main():
    test_rdf_and_updates(); test_cli()
    print("test_v133 ok")


if __name__ == "__main__":
    main()
