"""v1.47.0: Duschinsky rotation optional (duschinsky="none": modes paired by maximum overlap, J = 1) and the MR
vibrational model of emitter-report (--vib-model mr = curvilinear displacements + no Duschinsky rotation)."""
import json
import os
import subprocess
import sys
import tempfile

import numpy as np

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, ROOT)
os.environ["PYTHONIOENCODING"] = "utf-8"  # _WINENV
os.environ.setdefault("MOBILIS_LANG", "en")
from mobility_tool.spectra import emitter_spectra  # noqa: E402
from mobility_tool.tvcf import Emitter, Pair  # noqa: E402

DEMO = os.path.join(ROOT, "examples", "tvcf_demo")
S0, S1, T1 = (os.path.join(DEMO, f"{s}.fchk") for s in ("s0", "s1", "t1"))


def cli(*args):
    r = subprocess.run([sys.executable, "-m", "mobility_tool", *args], cwd=ROOT, capture_output=True, text=True,
                       encoding="utf-8", errors="replace")
    assert r.returncode == 0, r.stdout + r.stderr
    return r.stdout


def main():
    full = Pair.from_fchk(S1, S0)
    none = Pair.from_fchk(S1, S0, duschinsky="none")
    assert np.allclose(none.J, np.eye(none.n)) and none.diagonal
    # same frequencies (re-paired), same final-state displacements and λ_f; the warning names the purity
    assert np.allclose(np.sort(none.w_i), np.sort(full.w_i)) and np.allclose(none.w_f, full.w_f)
    assert np.allclose(none.D, full.D) and abs(none.lambda_f() - full.lambda_f()) < 1e-12
    assert any("Duschinsky rotation removed" in w for w in none.warnings)
    # pairing follows the largest overlap: every initial mode is matched to the final mode it overlaps most when
    # the matrix is nearly diagonal
    J = full.J
    rows = np.argmax(J ** 2, axis=0)
    if len(set(rows)) == len(rows):
        assert np.allclose(none.w_i[rows], full.w_i)
    # NAC projection uses the permuted modes consistently
    v = np.random.default_rng(0).normal(size=3 * len(full.masses))
    assert np.allclose(np.sort(np.abs(none.project_cartesian(v))), np.sort(np.abs(full.project_cartesian(v))))
    try:
        Pair.from_fchk(S1, S0, duschinsky="half")
        raise AssertionError("bad value accepted")
    except ValueError:
        pass
    # curvilinear + none in the spectra and the kinetics
    b = emitter_spectra(S0, S1, None, 300.0, curvilinear=True, duschinsky="none")
    assert "fluorescence" in b and "absorption" in b
    em = Emitter(S0, S1, T1, 0.5, fosc=0.3, curvilinear=True, duschinsky="none")
    assert np.allclose(em.s1s0.J, np.eye(em.s1s0.n)) and np.allclose(em.s1t1.J, np.eye(em.s1t1.n))
    with tempfile.TemporaryDirectory() as d:
        o = cli("spectrum", "--s0", S0, "--s1", S1, "--temps", "300", "--curvilinear", "--duschinsky", "none",
                "--out", os.path.join(d, "s"))
        assert "fluorescence" in o
        o = cli("tadf", "--s0", S0, "--s1", S1, "--t1", T1, "--soc", "0.5", "--fosc", "0.3", "--temps", "300",
                "--duschinsky", "none", "--out", os.path.join(d, "t.json"))
        assert json.load(open(os.path.join(d, "t.json")))
        o = cli("modes", "--initial", S1, "--final", S0, "--duschinsky", "none", "--curvilinear")
        assert "Duschinsky rotation removed" in o
        # emitter-report with the MR model
        import shutil
        f = os.path.join(d, "M")
        os.makedirs(f)
        for s, n in (("s0", "01_S0"), ("s1", "02_S1"), ("t1", "03_T1")):
            shutil.copy(os.path.join(DEMO, f"{s}.fchk"), os.path.join(f, f"M_{n}_optfreq.fchk"))
        o = cli("emitter-report", f, "--mode", "exp", "--levels", "S1=2.67,T1=2.51", "--t2-gap", "0.1",
                "--soc", "S1T1=0.3,S1T2=1.5", "--fosc", "0.3", "--unc-samples", "20", "--vib-model", "mr",
                "--out", os.path.join(d, "rep"))
        rep = json.load(open(os.path.join(d, "rep.json"), encoding="utf-8"))
        assert "vib" in rep["sources"]
        log = open(os.path.join(d, "rep_tadf.log"), encoding="utf-8").read()
        assert "--curvilinear" in log and "--duschinsky none" in log
    print("test_v80 ok")


if __name__ == "__main__":
    main()
