"""One run for charge transport and photophysics (v1.34.0): optoel on pentacene with the benzene-model fchk files
(λ from the harmonic surfaces of two fchk files against Pair), JSON content, project template."""
import json
import os
import subprocess
import sys
import tempfile

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, ROOT)

# child processes: UTF-8 output and English messages unless a test asks for Chinese (Windows, GUI language)
os.environ["PYTHONIOENCODING"] = "utf-8"  # _WINENV
os.environ.setdefault("MOBILIS_LANG", "en")
from mobility_tool import optoel, project, tvcf  # noqa: E402

DEMO = os.path.join(ROOT, "examples", "tvcf_demo")
F = [os.path.join(DEMO, x) for x in ("s0.fchk", "s1.fchk", "t1.fchk")]
CIF = os.path.join(ROOT, "tests", "data", "pentacene_RT.cif")


def main():
    d = tempfile.mkdtemp()
    lam = optoel.reorganization(F[0], F[1])
    p = tvcf.Pair.from_fchk(F[0], F[1])
    assert abs(lam - (p.lambda_f() + p.lambda_i())) < 1e-15 and lam > 0
    out = os.path.join(d, "oe.json")
    r = subprocess.run([sys.executable, "-m", "mobility_tool", "optoel", "--cif", CIF, "--s0", F[0], "--s1", F[1],
                        "--t1", F[2], "--cation", F[1], "--anion", F[2], "--fosc", "0.02", "--soc", "0.8",
                        "--out", out], cwd=ROOT, capture_output=True, text=True, encoding="utf-8", errors="replace", timeout=900,
                       env=dict(os.environ, MOBILIS_LANG="zh"))
    print(r.stdout[-1200:])
    assert r.returncode == 0, r.stderr[-2000:]
    js = json.load(open(out, encoding="utf-8"))
    m = js["transport"]["mobility"]
    assert m["hole"]["mu_max"] > 0 and m["electron"]["mu_max"] > 0 and js["photophysics"]["k_r_S1"] > 0
    assert len(js["exciton"]["davydov_meV"]) == 2 and js["exciton"]["N_coh"] > 0
    pf = os.path.join(d, "x.mobilis.json")
    project.new_project(pf, "optoelectronic", variables={"cif": CIF, "s0": F[0], "s1": F[1], "t1": F[2]})
    data = project.load(pf)
    assert [s["command"] for s in data["steps"]] == ["optoel", "spectrum", "aggregate"]
    print(f"optoel: μ_h {m['hole']['mu_max']:.3g}, μ_e {m['electron']['mu_max']:.3g} cm²/Vs, k_r "
          f"{js['photophysics']['k_r_S1']:.2e} s⁻¹, Davydov {js['exciton']['split_meV']:.0f} meV; project template")
    print("test_v63 passed")


if __name__ == "__main__":
    main()
