"""v1.58.0: neat films (film-setup without --host-itp), e.g. the transport materials NPB, TAPC, TPBi."""
import json
import os
import subprocess
import sys
import tempfile

import numpy as np

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, ROOT)
sys.path.insert(0, os.path.join(ROOT, "tests"))

from mobility_tool import film as FM  # noqa: E402
from test_v65 import make_itp  # noqa: E402
from test_v67 import CIF  # noqa: E402


def main():
    from mobility_tool.crystal import find_molecules, read_cif
    m0 = find_molecules(read_cif(CIF))[0]
    assert FM.composition(10, 300.0, [], 1.0) == ([0] * 10, 1.0)
    with tempfile.TemporaryDirectory() as d:
        itp = os.path.join(d, "NPB.itp")
        make_itp(itp, m0["symbols"], m0["cart"], np.arange(len(m0["symbols"])), name="NPB")
        xyz = os.path.join(d, "npb.xyz")
        open(xyz, "w").write(f"{len(m0['symbols'])}\nneat\n" + "".join(
            f"{s} {x:.6f} {y:.6f} {z:.6f}\n" for s, (x, y, z) in zip(m0["symbols"], m0["cart"])))
        fd = os.path.join(d, "film")
        r = subprocess.run([sys.executable, "-m", "mobility_tool", "film-setup", "--guest-itp", itp, "--guest-geom", xyz,
                            "--n", "12", "--box", "4,4", "--per-cycle", "4", "--cycle-ps", "20", "--outdir", fd],
                           cwd=ROOT, capture_output=True, text=True, encoding="utf-8", errors="replace",
                           env=dict(os.environ, MOBILIS_LANG="zh"))
        assert r.returncode == 0, r.stdout + r.stderr
        assert "纯膜" in r.stdout and "12 个 NPB" in r.stdout, r.stdout
        rec = json.load(open(os.path.join(fd, "film.json")))
        assert rec["names"] == ["NPB"] and rec["sequence"] == [0] * 12 and rec["x_guest"] == 1.0
        shim = [sys.executable, os.path.join(ROOT, "tests", "fake_gmx.py")]
        FM.run(fd, shim, 1, echo=lambda s: None)
        r2 = json.load(open(os.path.join(fd, "film.json")))
        assert r2["status"] == "finished" and r2["done"] == 12
        kinds = [rn for rn, _ in FM.molecules_of(FM.read_state(os.path.join(fd, "final_frames.gro"))) if rn != "SUB"]
        assert set(kinds) == {"NPB"} and len(kinds) == 12 - r2.get("removed", 0)
        en = subprocess.run([sys.executable, "-m", "mobility_tool", "film-setup", "--guest-itp", itp, "--guest-geom",
                             xyz, "--n", "8", "--outdir", os.path.join(d, "f2")], cwd=ROOT, capture_output=True,
                            text=True, encoding="utf-8", errors="replace", env=dict(os.environ, MOBILIS_LANG="en"))
        assert en.returncode == 0 and "neat film" in en.stdout.lower(), en.stdout
    print("[通过] 纯膜 (不给主体)：沉积序列、film-run、命令行中英文")


if __name__ == "__main__":
    main()
