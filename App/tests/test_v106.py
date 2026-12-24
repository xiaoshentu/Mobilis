"""v1.64.4: film species — ESP charges of the ions without those of the neutral molecule are refused (the charge
changes would mix two charge models); with the neutral job the charge change is q(ion) − q(neutral)."""
import os
import sys
import tempfile

import numpy as np

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, ROOT)
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from test_v84 import batch_folder  # noqa: E402

from mobility_tool import filmexc as FE  # noqa: E402
from mobility_tool import polar  # noqa: E402


def main():
    with tempfile.TemporaryDirectory() as d:
        f, _ = batch_folder(d, "MOLA", 1)
        n = len(FE.load_species(f)["symbols"])
        fake = {"17_S0_chelpg": np.linspace(-0.2, 0.2, n), "20_cation_chelpg": np.linspace(-0.1, 0.3, n)}

        def charges(sym, Y, path):
            for tag, q in fake.items():
                if tag in os.path.basename(path):
                    return q.copy(), "ESP", 0.0
            raise AssertionError(path)
        orig = polar.charges_from_log
        polar.charges_from_log = charges
        try:
            open(os.path.join(f, "MOLA_20_cation_chelpg.log"), "w").close()
            try:
                FE.load_species(f)
                raise AssertionError("mixed charge models accepted")
            except ValueError as e:
                assert "cation" in str(e) and "17_S0_chelpg" in str(e), e
            open(os.path.join(f, "MOLA_17_S0_chelpg.log"), "w").close()
            sp = FE.load_species(f)
            assert np.allclose(sp["q0"], fake["17_S0_chelpg"])
            assert np.allclose(sp["dq"]["cation"], fake["20_cation_chelpg"] - fake["17_S0_chelpg"])
            assert not any("built-in defaults" in x for x in sp["notes"])
        finally:
            polar.charges_from_log = orig
        # no charge jobs at all: built-in defaults as before
        os.remove(os.path.join(f, "MOLA_17_S0_chelpg.log"))
        os.remove(os.path.join(f, "MOLA_20_cation_chelpg.log"))
        assert any("built-in defaults" in x for x in FE.load_species(f)["notes"])
    print("test_v106 ok")


if __name__ == "__main__":
    main()
