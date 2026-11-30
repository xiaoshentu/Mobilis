"""Uncertainty propagation of the TADF rates (v1.34.0): no spread → nominal values; SOC lognormal → k ∝ V² gives
the analytic spread; the ΔE_ST spread widens the RISC interval; multistate case; CLI."""
import math
import os
import subprocess
import sys

import numpy as np

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, ROOT)

# child processes: UTF-8 output and English messages unless a test asks for Chinese (Windows, GUI language)
os.environ["PYTHONIOENCODING"] = "utf-8"  # _WINENV
os.environ.setdefault("MOBILIS_LANG", "en")
from mobility_tool import tvcf  # noqa: E402

DEMO = os.path.join(ROOT, "examples", "tvcf_demo")
F = [os.path.join(DEMO, x) for x in ("s0.fchk", "s1.fchk", "t1.fchk")]


def main():
    em = tvcf.Emitter(*F, soc=0.8, fosc=0.02)
    nom = em.rates(300.0)
    u0 = em.uncertainty(300.0, n=20, sd_gap=0.0, sd_soc=0.0, nominal=nom)
    assert abs(u0["k_ISC"][2] / nom["k_ISC"] - 1) < 1e-4 and abs(u0["k_RISC"][2] / nom["k_RISC"] - 1) < 1e-4
    assert abs(u0["tau_delayed_s"][2] / nom["tau_delayed_s"] - 1) < 1e-3
    sd = 0.3
    us = em.uncertainty(300.0, n=4000, sd_gap=0.0, sd_soc=sd, nominal=nom)
    r84 = us["k_ISC"][3] / us["k_ISC"][2]
    assert abs(math.log(r84) / (2 * sd) - 1) < 0.06, r84
    ug1 = em.uncertainty(300.0, n=1500, sd_gap=0.02, sd_soc=0.0, nominal=nom)
    ug2 = em.uncertainty(300.0, n=1500, sd_gap=0.06, sd_soc=0.0, nominal=nom)
    w1 = ug1["k_RISC"][4] / ug1["k_RISC"][0]
    w2 = ug2["k_RISC"][4] / ug2["k_RISC"][0]
    assert w2 > w1 > 1.5, (w1, w2)
    print(f"SOC ±{sd}: k_ISC 84/50 = {r84:.3f} (analytic {math.exp(2 * sd):.3f}); ΔE_ST ±20/±60 meV: k_RISC 95% "
          f"width ×{w1:.1f} / ×{w2:.1f}")
    m = tvcf.Emitter(*F, soc=0.8, fosc=0.02, triplets=[{"name": "T2", "e": em.e_t1 + 0.09, "soc": 3.0}])
    um = m.uncertainty(300.0, n=200, sd_gap=0.03, sd_soc=0.2, ktt=(1e10, 1e12), sd_tn=0.03)
    assert um["k_RISC_app"][0] < um["k_RISC_app"][2] < um["k_RISC_app"][4] and 0 < um["PLQY_total"][2] <= 1.0
    p = subprocess.run([sys.executable, "-m", "mobility_tool", "tadf", "--s0", F[0], "--s1", F[1], "--t1", F[2],
                        "--fosc", "0.02", "--soc", "0.8", "--soc-t2", "3", "--e-t2", f"{em.e_t1 + 0.09:.4f}",
                        "--unc-gap", "0.05", "--unc-soc", "0.3", "--unc-ktt", "1e10,1e12", "--unc-samples", "200",
                        "--temps", "300"], cwd=ROOT, capture_output=True, text=True, encoding="utf-8", errors="replace", timeout=900,
                       env=dict(os.environ, MOBILIS_LANG="zh"))
    assert p.returncode == 0 and "不确定度" in p.stdout, p.stderr[-2000:]
    print(f"multistate: k_RISC(app) {um['k_RISC_app'][2]:.2e} s⁻¹, 95% {um['k_RISC_app'][0]:.2e}–"
          f"{um['k_RISC_app'][4]:.2e}; CLI --unc-*")
    print("test_v62 passed")


if __name__ == "__main__":
    main()
