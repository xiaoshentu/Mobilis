# -*- coding: utf-8 -*-
"""v1.94.0: MD force-field charges for the site energies; charges of open-shell Gaussian outputs.

Independent checks: --multipoles RES=mol.itp replaces the neutral charges by the itp charges and keeps the state Δq;
an itp in another atom order is refused; the charges of an ion output ("Mulliken charges and spin densities") are
read (charge column, not spin)."""
import os
import sys
import tempfile

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
sys.path.insert(0, ROOT)
os.environ.setdefault("MOBILIS_LANG", "en")
from mobility_tool import filmexc as FE  # noqa: E402
from mobility_tool.interaction import read_charges  # noqa: E402

D = tempfile.mkdtemp()


def species():
    sym = ["N", "C", "H", "H"]
    return {"name": "MOL", "symbols": sym, "Y": np.zeros((4, 3)), "q0": np.zeros(4),
            "dq": {"cation": np.array([0.4, 0.4, 0.1, 0.1])}, "notes": []}


def itp(path, names, q):
    with open(path, "w") as fh:
        fh.write("[ moleculetype ]\nMOL 3\n\n[ atoms ]\n" + "".join(
            f"{k + 1} t{k} 1 MOL {n} {k + 1} {c:.4f} 12.0\n" for k, (n, c) in enumerate(zip(names, q))))


def test_itp_charges():
    sp = species()
    q = [-0.5, 0.2, 0.15, 0.15]
    p = os.path.join(D, "mol.itp")
    itp(p, ["N1", "C2", "H3", "H4"], q)
    FE.attach_multipoles(sp, p)
    assert np.allclose(sp["q0"], q) and np.allclose(sp["dq"]["cation"], [0.4, 0.4, 0.1, 0.1])
    assert "mp" not in sp and "mol.itp" in sp["notes"][-1]
    bad = os.path.join(D, "bad.itp")
    itp(bad, ["C1", "N2", "H3", "H4"], q)
    try:
        FE.attach_multipoles(species(), bad)
        raise AssertionError("wrong atom order accepted")
    except ValueError as e:
        assert "atom order" in str(e)


def test_open_shell_charges():
    p = os.path.join(D, "ion.log")
    with open(p, "w") as fh:
        fh.write(" Mulliken charges and spin densities:\n               1          2\n"
                 "     1  N    0.300000   0.600000\n     2  C    0.500000   0.300000\n"
                 "     3  H    0.100000   0.050000\n     4  H    0.100000   0.050000\n"
                 " Sum of Mulliken charges =   1.00000   1.00000\n"
                 " Mulliken charges and spin densities with hydrogens summed into heavy atoms:\n"
                 "               1          2\n     1  N    0.300000   0.600000\n     2  C    0.700000   0.400000\n")
    q, kind = read_charges(p)
    assert kind == "Mulliken" and np.allclose(q, [0.3, 0.5, 0.1, 0.1]), (q, kind)


def main():
    test_itp_charges(); test_open_shell_charges()
    print("test_v150 ok")


if __name__ == "__main__":
    main()
