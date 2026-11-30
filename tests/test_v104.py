"""v1.64.1: local modes — default split "npj"; no ZeroDivisionError when μ = 0 (no coupling surface)."""
import io
import os
import sys
from contextlib import redirect_stdout

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, ROOT)

from mobility_tool import localmodes as LM  # noqa: E402
from mobility_tool import cli  # noqa: E402
from mobility_tool.mobility import KB_EV  # noqa: E402
from mobility_tool.tunneling import CM_TO_EV  # noqa: E402

T = 300.0
MODES = [(25.0, 3.0), (300.0, 0.3), (1500.0, 0.1)]


def test_default_npj():
    s, r = LM.split_value(None, T, 0.02)
    assert r == "npj" and abs(s - 2 * KB_EV * T / CM_TO_EV) < 1e-9
    assert LM.split_value(None, T, 0.09)[0] == LM.split_value("npj", T, 0.09)[0]
    a, b = LM.local_coupling(MODES, T, jmax_eV=0.02), LM.local_coupling(MODES, T, "npj", 0.02)
    assert a == b and a["n_fast"] == 1
    k = LM.local_coupling(MODES, T, "kT")
    assert k["split_rule"] == "kT" and k["n_fast"] == 2
    f, s, lc = LM.resolve({"hole": MODES, "split_cm": None}, "hole", T, 0.1)
    assert lc["split_rule"] == "npj" and abs(lc["split_cm"] - 0.1 / CM_TO_EV) < 1e-9


def test_print_local_zero_mu():
    lc = LM.local_coupling(MODES, T, jmax_eV=0.0)
    rows = [{"T": T, "mu_hole": 0.0, "mu_local_hole": 0.0, "local_hole": lc},
            {"T": 250.0, "mu_hole": 2.0, "mu_local_hole": 1.0, "local_hole": lc}]
    buf = io.StringIO()
    with redirect_stdout(buf):
        cli._print_local(rows)
    o = buf.getvalue()
    assert cli.LOCAL_NO_RATIO in o and "(0.500 ×)" in o, o


if __name__ == "__main__":
    for k, v in list(globals().items()):
        if k.startswith("test_"):
            v()
    print("ok")
