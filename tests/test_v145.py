# -*- coding: utf-8 -*-
"""v1.92.0: Gaussian absorption bands with their Kramers–Kronig partner in refractive --td.

Independent checks: the real part of the Gaussian-band polarizability equals the Kramers–Kronig transform of its
imaginary part (numerical principal-value integral); static limit 2/E; the oscillator-strength sum rule
∫ω Im α dω = πE is the same for Gaussian and Lorentz bands; far below the band the Gaussian absorption vanishes while
the Lorentz tail does not; the CLI offers --lineshape and --td-shift."""
import math
import os
import subprocess
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
sys.path.insert(0, ROOT)
os.environ["PYTHONIOENCODING"] = "utf-8"
os.environ.setdefault("MOBILIS_LANG", "en")
from mobility_tool import refractive as RF  # noqa: E402

H = RF.HARTREE_EV
D = np.array([[1.0, 0.0, 0.0]])             # one state, unit dipole along x


def c(w, E=4.0, g=0.4, shape="gauss"):
    return RF.sos_alpha([E], D, w, g, shape)[0, 0]


def test_kk():
    w = np.linspace(1e-4, 12.0, 120001)              # eV
    im = np.array([c(x).imag for x in w])
    for w0 in (2.0, 3.6, 4.0, 4.5, 6.0):
        # Re α(ω0) = (2/π) PV ∫ ω' Im α(ω') / (ω'² − ω0²) dω' = (2/π) PV ∫ g(ω') / (ω' − ω0) dω', g = ω' Im α / (ω' + ω0)
        g = w * im / (w + w0)
        g0 = w0 * c(w0).imag / (2 * w0)
        d = w - w0
        f = np.where(abs(d) > 1e-9, (g - g0) / np.where(abs(d) > 1e-9, d, 1.0), 0.0)
        pv = np.trapezoid(f, w) + g0 * math.log((w[-1] - w0) / (w0 - w[0]))
        re = 2 / math.pi * pv
        assert abs(re - c(w0).real) < 2e-3 * abs(c(0.0).real) + 1e-3, (w0, re, c(w0).real)


def test_limits():
    E = 4.0 / H
    assert abs(c(0.0).real / (2 / E) - 1) < 0.01
    for shape in ("gauss", "lorentz"):
        w = np.linspace(1e-4, 40.0, 400001)
        im = np.array([c(x, shape=shape).imag for x in w])
        s = np.trapezoid(w / H * im, w / H)
        assert abs(s / (math.pi * E) - 1) < 0.03, (shape, s / (math.pi * E))
    assert c(2.5).imag < 1e-12 * c(4.0).imag
    assert c(2.5, shape="lorentz").imag > 1e-3 * c(4.0, shape="lorentz").imag


def test_cli():
    r = subprocess.run([sys.executable, "-m", "mobility_tool", "refractive", "-h"], cwd=ROOT, capture_output=True,
                       text=True, encoding="utf-8")
    assert "--lineshape" in r.stdout and "--td-shift" in r.stdout


def main():
    test_kk(); test_limits(); test_cli()
    print("test_v145 ok")


if __name__ == "__main__":
    main()
