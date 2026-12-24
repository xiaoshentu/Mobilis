"""v1.64.0: local modes — split "npj" (max(J_max, 2k_BT)), --min-cm (soft modes left out), imaginary-frequency count."""
import os
import subprocess
import sys
import tempfile

import numpy as np

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, ROOT)
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from test_v67 import CIF  # noqa: E402

from mobility_tool import localmodes as LM  # noqa: E402
from mobility_tool.mobility import KB_EV  # noqa: E402
from mobility_tool.tunneling import CM_TO_EV  # noqa: E402

T = 300.0
KT = KB_EV * T
MODES = [(25.0, 3.0), (300.0, 0.3), (1500.0, 0.1)]


def test_split_rules():
    assert LM.parse_split("npj") == "npj" and LM.parse_split("kT") == "kT" and LM.parse_split("250") == 250.0
    assert LM.parse_split(None) is None
    s, r = LM.split_value("npj", T, 0.02)                 # J < 2kT → 2kT
    assert r == "npj" and abs(s - 2 * KT / CM_TO_EV) < 1e-9
    s, r = LM.split_value("npj", T, 0.09)                 # J > 2kT → J
    assert abs(s - 0.09 / CM_TO_EV) < 1e-9
    assert LM.split_value("kT", T)[1] == "kT" and LM.split_value(123.0, T) == (123.0, "fixed")
    a = LM.local_coupling(MODES, T, "kT")                 # 208: 300 cm⁻¹ fast
    b = LM.local_coupling(MODES, T, "npj", 0.02)          # 417: 300 cm⁻¹ slow
    assert a["n_fast"] == 2 and b["n_fast"] == 1 and b["factor"] > a["factor"] and b["sigma_E_eV"] > a["sigma_E_eV"]
    assert b["split_rule"] == "npj" and abs(b["jmax_eV"] - 0.02) < 1e-12


def test_min_cm():
    a = LM.local_coupling(MODES, T, min_cm=30)
    ref = LM.local_coupling(MODES[1:], T)
    assert a["n_dropped"] == 1 and abs(a["lambda_dropped_eV"] - 25 * CM_TO_EV * 3.0) < 1e-12
    assert abs(a["sigma_E_eV"] - ref["sigma_E_eV"]) < 1e-15 and abs(a["factor"] - ref["factor"]) < 1e-15
    full = LM.local_coupling(MODES, T)
    assert a["sigma_E_eV"] < full["sigma_E_eV"] and a["factor"] == full["factor"]   # soft mode was slow


def test_resolve_and_text():
    loc = {"hole": MODES, "electron": None, "split_cm": "npj", "min_cm": 30, "n_imag": {"hole": 1}}
    f, sE, lc = LM.resolve(loc, "hole", T, 0.1)
    assert lc["split_rule"] == "npj" and abs(lc["split_cm"] - 0.1 / CM_TO_EV) < 1e-9 and lc["n_imag"] == 1
    t = LM.text(lc, "hole")
    assert "max(J_max, 2k_BT)" in t and "< 30 cm⁻¹" in t and "虚频" in t
    assert LM.resolve(loc, "electron", T) == (1.0, 0.0, None)


def test_tlt_cli():
    with tempfile.TemporaryDirectory() as d:
        f1, f2 = os.path.join(d, "n.csv"), os.path.join(d, "c.csv")
        for f in (f1, f2):
            with open(f, "w") as fh:
                fh.write("freq_cm-1,S\n-7,0.0\n25,3.0\n300,0.3\n1500,0.1\n")
        assert LM.count_imaginary([f1, f2]) == 2
        env = dict(os.environ, PYTHONIOENCODING="utf-8", MOBILIS_LANG="en")
        out = subprocess.run([sys.executable, "-m", "mobility_tool", "tlt", CIF, "--realizations", "3", "--size", "10",
                              "--local-modes", f1, f2, "--split-cm", "npj", "--min-cm", "30"],
                             cwd=ROOT, env=env, capture_output=True, text=True)
        assert out.returncode == 0, out.stderr
        o = out.stdout
        assert "max(J_max, 2k_BT)" in o and "left out 2 modes < 30 cm⁻¹" in o and "2 imaginary frequencies" in o, o
        assert not any("一" <= ch <= "鿿" for ch in o.split("TLT (")[-1]), o


if __name__ == "__main__":
    for k, v in list(globals().items()):
        if k.startswith("test_"):
            v()
    print("ok")
