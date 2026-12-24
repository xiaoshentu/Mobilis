# -*- coding: utf-8 -*-
"""v1.79.0: distributed multipoles in the film site energies (site-disorder / film-sites --multipoles RES=FILE).

Independent checks on a small naphthalene film: multipoles equal to the species charges with zero dipoles and
quadrupoles reproduce the charge-only energies in static and full mode; with quadrupoles only (zero charges) the
static term of the full mode equals the static mode, the energies change and the disorder of a noisy film is
non-zero while it vanishes without them; CLI in English and Chinese with the JSON written."""
import json
import os
import subprocess
import sys
import tempfile

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
sys.path.insert(0, ROOT)
sys.path.insert(0, HERE)
os.environ["PYTHONIOENCODING"] = "utf-8"
os.environ.setdefault("MOBILIS_LANG", "en")
os.environ.setdefault("MPLBACKEND", "Agg")
from mobility_tool import filmexc as FE  # noqa: E402
from mobility_tool import polar as P  # noqa: E402
from mobility_tool import sitedisorder as SD  # noqa: E402
from mobility_tool.bench import acene  # noqa: E402
from mobility_tool.morphology import read_gro  # noqa: E402
from test_v74 import write_xyz  # noqa: E402
from test_v86 import ordered_film  # noqa: E402

D = tempfile.mkdtemp()


def punch(path, sym, Y, q, th_zz):
    lines = []
    for i, (e, x) in enumerate(zip(sym, np.asarray(Y) / P.BOHR)):
        lines.append(f"{e}{i + 1}  {x[0]:.8f} {x[1]:.8f} {x[2]:.8f}  Rank 2")
        lines += [f"  {q[i]:.8f}", "  0.0 0.0 0.0", f"  {th_zz[i]:.8f} 0.0 0.0 0.0 0.0"]
    open(path, "w").write("\n".join(lines) + "\n")


def setup(noise):
    sym, Y = acene(2)
    sym = list(sym); Y = np.asarray(Y, float) - np.mean(Y, 0)
    xyz = os.path.join(D, "m.xyz"); write_xyz(xyz, sym, Y)
    g = os.path.join(D, f"f{noise}.gro")
    ordered_film(g, sym, Y, n=(2, 2, 2), sp=(9.0, 7.0, 4.0), nframes=1, noise=noise)
    return sym, Y, xyz, g


def sites(xyz, g, mode, mp=None):
    sp = FE.load_species(xyz)
    if mp:
        FE.attach_multipoles(sp, mp)
    recs, _ = SD.film_all_sites(read_gro(g), {"HST": sp}, R=10.0, states=("cation",), mode=mode)
    return recs


def test_equivalence_and_quadrupoles():
    sym, Y, xyz, g = setup(0.3)
    q0 = FE.load_species(xyz)["q0"]
    p0 = os.path.join(D, "q.punch"); punch(p0, sym, Y, q0, np.zeros(len(sym)))
    for mode in ("static", "full"):
        a, b = sites(xyz, g, mode), sites(xyz, g, mode, p0)
        assert max(abs(x["cation"] - y["cation"]) for x, y in zip(a, b)) < 1e-6, mode
    pq = os.path.join(D, "quad.punch")
    punch(pq, sym, Y, np.zeros(len(sym)), np.array([-0.4 if e == "C" else 0.0 for e in sym]))
    st, fu = sites(xyz, g, "static", pq), sites(xyz, g, "full", pq)
    for x, y in zip(st, fu):
        assert abs(x["cation"] - y["cation_parts"]["static"]) < 1e-6
    z = os.path.join(D, "zero.punch"); punch(z, sym, Y, np.zeros(len(sym)), np.zeros(len(sym)))
    s0 = np.array([r["cation"] for r in sites(xyz, g, "static", z)])
    sq = np.array([r["cation"] for r in st])
    assert np.allclose(s0, 0.0, atol=1e-9) and sq.std() > 1e-3, (s0.std(), sq.std())


def test_cli():
    sym, Y, xyz, g = setup(0.2)
    pq = os.path.join(D, "quad2.punch")
    punch(pq, sym, Y, np.zeros(len(sym)), np.array([-0.4 if e == "C" else 0.0 for e in sym]))
    for lang in ("en", "zh"):
        out = os.path.join(D, f"sd_{lang}")
        r = subprocess.run([sys.executable, "-m", "mobility_tool", "site-disorder", "--gro", g, "--species",
                            f"HST={xyz}", "--multipoles", f"HST={pq}", "--mode", "static", "--radius", "10",
                            "--states", "cation", "--quiet", "--out", out], cwd=ROOT, capture_output=True, text=True,
                           encoding="utf-8", env={**os.environ, "MOBILIS_LANG": lang}, timeout=600)
        assert r.returncode == 0, r.stdout + r.stderr
        assert os.path.exists(out + ".json")
        assert ("distributed multipoles" in r.stdout) if lang == "en" else ("分布多极" in r.stdout), r.stdout[:600]
    r = subprocess.run([sys.executable, "-m", "mobility_tool", "site-disorder", "--gro", g, "--species", f"HST={xyz}",
                        "--multipoles", f"XXX={pq}", "--mode", "static"], cwd=ROOT, capture_output=True, text=True,
                       encoding="utf-8", timeout=300)
    assert r.returncode != 0 and "XXX" in (r.stdout + r.stderr)


def main():
    test_equivalence_and_quadrupoles(); test_cli()
    print("test_v128 ok")


if __name__ == "__main__":
    main()
