"""v1.64.5: film-couplings --export-dimers takes --nproc / --mem and writes run_all_dimers.bat (g16 + formchk for
every pair folder, restartable; GBK, CRLF). v1.64.6: --engine adf writes one ADF fragment-method batch, and
--calibrate reads the ADF results (effective V); --export-dimers with --pairs of a z-periodic film (cells and
geometry rebuilt from the frames) gives the same dimers as the run that wrote the CSV."""
import os
import sys
import tempfile

import numpy as np

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, ROOT)
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from test_v74 import cli, film, write_xyz  # noqa: E402

from mobility_tool.bench import acene  # noqa: E402


def main():
    with tempfile.TemporaryDirectory() as d:
        s, Y = acene(2)
        s, Y = list(s), np.asarray(Y, float)
        write_xyz(os.path.join(d, "nap.xyz"), s, Y)
        g = os.path.join(d, "f.gro")
        film(g, (s, Y), (s, Y), n=(3, 3, 2), a=7.0, guests=(), seed=1)
        dim = os.path.join(d, "dimers")
        out = cli("film-couplings", "--gro", g, "--species", f"HST={d}/nap.xyz", "--quiet", "--out",
                  os.path.join(d, "fc"), "--export-dimers", dim, "--calib-pairs", "3", "--nproc", "32", "--mem", "40GB")
        pairs = sorted(x for x in os.listdir(dim) if x.startswith("pair_"))
        assert len(pairs) == 3, pairs
        for x in ("dimer_A", "dimer_B", "dimer_AB"):
            t = open(os.path.join(dim, pairs[0], x + ".gjf")).read().lower()
            assert "%nprocshared=32" in t and "%mem=40gb" in t, t[:200]
        raw = open(os.path.join(dim, "run_all_dimers.bat"), "rb").read()
        assert b"\r\n" in raw and raw.count(b"\n") == raw.count(b"\r\n")
        b = raw.decode("gbk")
        assert "for /d %%D in (pair_*)" in b and "formchk %%S.chk %%S.fchk" in b and "if not exist %%S.fchk" in b
        assert "run_all_dimers.bat" in out and ("x, y)" in out or "x、y 周期" in out)

        # ---- ADF: batch for all pairs, fake dmpkf dumps with V = 2 J_EHT, then --calibrate gives k = 2
        from mobility_tool import filmcoupling as FC
        from mobility_tool.gaussian_io import HARTREE2EV
        adir = os.path.join(d, "adf")
        fc = os.path.join(d, "fc")
        out = cli("film-couplings", "--gro", g, "--species", f"HST={d}/nap.xyz", "--quiet", "--out", fc,
                  "--pairs", fc + "_pairs.csv", "--export-dimers", adir, "--calib-pairs", "4", "--engine", "adf",
                  "--adf-style", "classic")
        assert "batch_adf.run" in out and "PW91/TZP" in out, out
        sh = open(os.path.join(adir, "batch_adf.sh"), encoding="utf-8").read()
        assert "TRANSFERINTEGRALS" in sh and "PW91" in sh and "type TZP" in sh
        recs = FC.read_pairs_csv(fc + "_pairs.csv")
        ks = sorted(int(x[5:]) for x in os.listdir(adir) if x.startswith("pair_") and len(x) == 10)
        assert len(ks) == 4 and f"pair_{ks[0]:05d}_full" in sh
        for k in ks[:3]:                                        # the 4th pair stays unfinished
            vh, ve = 2 * recs[k]["J_hole"] / HARTREE2EV, -2 * recs[k]["J_electron"] / HARTREE2EV
            with open(os.path.join(adir, f"pair_{k:05d}_full.txt"), "w") as fh:
                fh.write(f"V(hole)\n {vh:.10e}\nV(electron)\n {ve:.10e}\n")
        ref = FC.read_dimers(adir, len(recs))
        assert sorted(ref) == ks[:3], ref
        out = cli("film-couplings", "--gro", g, "--species", f"HST={d}/nap.xyz", "--quiet", "--out", fc,
                  "--pairs", fc + "_pairs.csv", "--calibrate", adir)
        cal = FC.read_pairs_csv(fc + "_calib_pairs.csv")
        for k in ks[:3]:
            assert abs(abs(cal[k]["J_hole"]) - 2 * abs(recs[k]["J_hole"])) < 2e-6
        r = [abs(c["J_hole"]) / abs(x["J_hole"]) for c, x in zip(cal, recs) if abs(x["J_hole"]) > 1e-4]
        assert abs(np.median(r) - 2) < 1e-3, np.median(r)
        # ---- z-periodic film: export from the CSV == export from the run itself
        zo = os.path.join(d, "fz")
        cli("film-couplings", "--gro", g, "--species", f"HST={d}/nap.xyz", "--quiet", "--out", zo, "--z-period", "auto",
            "--export-dimers", os.path.join(d, "z1"), "--calib-pairs", "30")
        zr = FC.read_pairs_csv(zo + "_pairs.csv")
        assert any(r["image"][2] for r in zr), "no pair across the z period"
        out = cli("film-couplings", "--gro", g, "--species", f"HST={d}/nap.xyz", "--quiet", "--out", zo, "--z-period",
                  "auto", "--pairs", zo + "_pairs.csv", "--export-dimers", os.path.join(d, "z2"), "--calib-pairs", "30")
        assert ("x, y, z" in out or "x、y、z" in out), out
        import subprocess                                       # --z-period forgotten: clear message, no traceback
        r = subprocess.run([sys.executable, "-m", "mobility_tool", "film-couplings", "--gro", g, "--species",
                            f"HST={d}/nap.xyz", "--quiet", "--out", zo, "--pairs", zo + "_pairs.csv", "--export-dimers",
                            os.path.join(d, "z3"), "--calib-pairs", "30"], cwd=ROOT, capture_output=True, text=True,
                           encoding="utf-8", errors="replace")
        assert r.returncode != 0 and "--z-period" in r.stderr and "Traceback" not in r.stderr, r.stderr
        p1 = sorted(x for x in os.listdir(os.path.join(d, "z1")) if x.startswith("pair_"))
        p2 = sorted(x for x in os.listdir(os.path.join(d, "z2")) if x.startswith("pair_"))
        assert p1 == p2 and any(zr[int(x[5:])]["image"][2] for x in p1), (p1, p2)
        for x in p1:
            a1 = open(os.path.join(d, "z1", x, "dimer.xyz")).read()
            a2 = open(os.path.join(d, "z2", x, "dimer.xyz")).read()
            assert a1 == a2, x
    print("test_v107 ok")


if __name__ == "__main__":
    main()
