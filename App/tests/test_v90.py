"""v1.53.0: site-disorder in parallel — worker processes over the molecules of all frames give the same site
energies as the serial run (full and static modes, z periodicity, several frames); --jobs on the command line and in
the film-workflow batch file."""
import json
import os
import sys
import tempfile
import time

import numpy as np

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, ROOT)
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from test_v74 import cli, film, write_xyz  # noqa: E402

from mobility_tool import filmexc as FE  # noqa: E402
from mobility_tool import sitedisorder as SD  # noqa: E402
from mobility_tool.bench import acene  # noqa: E402
from mobility_tool.morphology import read_gro  # noqa: E402


def key(r):
    return (r["frame"], r["mol"])


def main():
    hsym, hY = acene(2)
    gsym, gY = acene(3)
    hsym, hY, gsym, gY = list(hsym), np.asarray(hY, float), list(gsym), np.asarray(gY, float)
    with tempfile.TemporaryDirectory() as d:
        write_xyz(os.path.join(d, "h.xyz"), hsym, hY)
        write_xyz(os.path.join(d, "g.xyz"), gsym, gY)
        gros = []
        for s in (3, 4):
            g = os.path.join(d, f"f{s}.gro")
            film(g, (hsym, hY), (gsym, gY), n=(4, 4, 3), a=7.0, seed=s, guests=((1, 1, 1),))
            gros.append(g)
        sp = {"HST": FE.load_species(os.path.join(d, "h.xyz")), "GST": FE.load_species(os.path.join(d, "g.xyz"))}
        frames = [read_gro(g)[0] for g in gros]
        for mode, kw in (("full", {"max_sites": 7}), ("static", {"z_period": 21.0})):
            t = time.time()
            a, ba = SD.film_all_sites(frames, sp, R=12.0, mode=mode, **kw)
            t1 = time.time() - t
            t = time.time()
            b, bb = SD.film_all_sites(frames, sp, R=12.0, mode=mode, n_jobs=2, **kw)
            t2 = time.time() - t
            assert [key(r) for r in a] == [key(r) for r in b] and len(a) > 10
            for ra, rb in zip(a, b):
                for st in ("cation", "anion"):
                    assert abs(ra[st] - rb[st]) < 1e-10, (mode, ra[st], rb[st])
                    assert ra[f"{st}_parts"].keys() == rb[f"{st}_parts"].keys()
            assert all(np.allclose(x, y) for x, y in zip(ba, bb))
            print(f"  {mode}: serial {t1:.1f} s, 2 processes {t2:.1f} s")

        # command line --jobs; batch file passes it on
        txt = cli("site-disorder", "--gro", *gros, "--species", f"HST={d}/h.xyz", f"GST={d}/g.xyz", "--radius", "12",
                  "--max-sites", "5", "--jobs", "2", "--quiet", "--out", os.path.join(d, "p"))
        assert "个进程并行" in txt or "worker processes in parallel" in txt, txt[:800]
        js = json.load(open(os.path.join(d, "p.json"), encoding="utf-8"))
        assert "boxes" in js
        cli("film-workflow", "--gro", "f3.gro", "--species", f"HST={d}/h.xyz", "--outdir", d, "--jobs", "6",
            "--nopause", "--mobilis-dir", ROOT)
        bat = open(os.path.join(d, "run_film.bat"), "rb").read().decode("gbk")
        assert "--jobs 6" in bat
    print("test_v90 ok")


if __name__ == "__main__":
    main()
