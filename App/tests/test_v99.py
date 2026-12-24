"""v1.61.1: read_state reads the velocities of GROMACS .gro files (same field width as the positions, %8.3f / %8.4f).
1.58–1.61 expected one character more, read all velocities as zero, so every film-run cycle restarted the film from
rest (molecules still falling stopped in mid-air) and prune never saw a molecule moving up."""
import os
import sys
import tempfile

import numpy as np

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, ROOT)

from mobility_tool import film as FM  # noqa: E402


def main():
    fmt = "%5d%-5s%5s%5d%8.3f%8.3f%8.3f%8.4f%8.4f%8.4f"          # gmx (gro format of the manual)
    rows = [(1, "SUB", "C1", 1, 0.0, 0.0, 0.2, 0.0, 0.0, 0.0),
            (2, "TAPC", "N1", 2, 3.58, 3.465, 1.35, 0.1234, -0.5678, 0.9012),
            (2, "TAPC", "C2", 3, 3.82, 3.824, 1.748, -1.2345, 0.0101, -0.3333)]
    with tempfile.TemporaryDirectory() as td:
        p = os.path.join(td, "a.gro")
        with open(p, "w") as fh:
            fh.write("t\n    3\n" + "".join(fmt % r + "\n" for r in rows) + "   8.00000   8.00000  20.00000\n")
        st = FM.read_state(p)
        assert np.allclose(st["V"], [r[7:] for r in rows]), st["V"]
        assert np.allclose(st["X"] / 10, [r[4:7] for r in rows])
        q = os.path.join(td, "b.gro")
        FM.write_state(q, st)
        st2 = FM.read_state(q)
        assert np.allclose(st2["V"], st["V"]) and np.allclose(st2["X"], st["X"])
        # without velocities
        with open(p, "w") as fh:
            fh.write("t\n    3\n" + "".join((fmt % r)[:44] + "\n" for r in rows) + "   8.00000   8.00000  20.00000\n")
        assert not FM.read_state(p)["V"].any()
    print("test_v99 ok")


if __name__ == "__main__":
    main()
