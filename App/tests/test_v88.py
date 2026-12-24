"""v1.52.0: film-workflow — run_film.bat (GBK, CRLF, block syntax) and the four commands it contains, run in order on
a small z-periodic film whose molecule has a batch folder (four-point λ, IP / EA)."""
import json
import os
import re
import shlex
import subprocess
import sys
import tempfile

import numpy as np

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, ROOT)
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from test_v74 import cli  # noqa: E402
from test_v84 import batch_folder  # noqa: E402
from test_v86 import ordered_film  # noqa: E402

from mobility_tool import filmexc as FE  # noqa: E402


def main():
    with tempfile.TemporaryDirectory() as d:
        folder, _ = batch_folder(d, "MOLA", 1)
        sp = FE.load_species(folder)
        sym, Y = list(sp["symbols"]), np.asarray(sp["Y"], float)
        ext = np.ptp(Y, 0)
        g = os.path.join(d, "eq.gro")
        ordered_film(g, sym, Y, n=(3, 3, 4), sp=(ext[0] + 3.2, ext[1] + 3.2, ext[2] + 3.4), nframes=2, noise=0.03)
        Lz = 4 * (ext[2] + 3.4)
        txt = cli("film-workflow", "--gro", "eq.gro", "--species", f"HST={folder}", "--outdir", d, "--prefix", "f",
                  "--z-period", f"{Lz:.4f}", "--radius", "12", "--r-dd", "8", "--tof-thickness", "30",
                  "--tof-fields", "1e5", "--sclc-thickness", "40", "--nopause", "--mobilis-dir", ROOT)
        assert "run_film.bat" in txt
        raw = open(os.path.join(d, "run_film.bat"), "rb").read()
        bat = raw.decode("gbk")                                        # GBK
        assert b"\r\n" in raw and b"\n" not in raw.replace(b"\r\n", b"")   # CRLF only
        assert bat.count("(") == bat.count(")")
        # no parenthesis in echoed text inside a block (it would close the block)
        for line in bat.splitlines():
            if line.strip().startswith("echo") and line.startswith("  "):
                assert "(" not in line and ")" not in line, line
        assert "PYTHONPATH=" in bat and "pause" not in bat.split("exit /b 1")[-1]
        # the four commands, run in order (as the batch file would)
        cmds = re.findall(r"^\s+python -m mobility_tool (.+?) >> film_workflow\.log 2>&1$", bat.replace("\r\n", "\n"),
                          re.M)
        assert [c.split()[0] for c in cmds] == ["site-disorder", "film-couplings", "film-lambda", "film-kmc"], cmds
        env = dict(os.environ, PYTHONPATH=ROOT)
        for c in cmds:
            r = subprocess.run([sys.executable, "-m", "mobility_tool", *shlex.split(c)], cwd=d, env=env,
                               capture_output=True, text=True, encoding="utf-8", errors="replace")
            assert r.returncode == 0, (c, r.stdout[-1500:], r.stderr[-1500:])
        for f in ("f_sites.csv", "f_cpl_pairs.csv", "f_lambda.json", "f_kmc.json", "f_kmc_tof.png", "f_kmc_sclc.png"):
            assert os.path.exists(os.path.join(d, f)), f
        lam = json.load(open(os.path.join(d, "f_lambda.json"), encoding="utf-8"))
        assert lam["species"]["HST"]["hole"]["method"] == "four-point"
        km = json.load(open(os.path.join(d, "f_kmc.json"), encoding="utf-8"))
        h = km["carriers"]["hole"][0]
        assert h["z_periodic"] and h["tof"][0]["mu_mean"] > 0
        assert "boxes" in json.load(open(os.path.join(d, "f.json"), encoding="utf-8"))   # not replaced by couplings
        assert h["sclc"][0]["J_A_cm2"][-1] > 0
        assert abs(km["parameters"]["hole"]["lam"]["HST"]["q"] + km["parameters"]["hole"]["lam"]["HST"]["cl"]
                   - lam["species"]["HST"]["hole"]["lambda_eV"]) < 1e-9
        # TOF without z periodicity is refused when the batch file is written
        r = subprocess.run([sys.executable, "-m", "mobility_tool", "film-workflow", "--gro", "eq.gro", "--species",
                            f"HST={folder}", "--outdir", os.path.join(d, "x"), "--tof-thickness", "30"], cwd=d, env=env,
                           capture_output=True, text=True, encoding="utf-8", errors="replace")
        assert r.returncode != 0
    print("test_v88 ok")


if __name__ == "__main__":
    main()
