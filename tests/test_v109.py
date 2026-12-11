"""v1.66.0: conformational site-energy disorder (site-conf): EHT HOMO / LUMO of every molecule, Gaussian single
points of a few conformers (neutral, cation, anion; independent jobs), linear IP / EA map, conformational term added
to the site-disorder CSV (E_cation += ΔIP, E_anion −= ΔEA)."""
import csv
import json
import os
import sys
import tempfile

import numpy as np

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, ROOT)
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from test_v74 import cli, film, write_xyz  # noqa: E402

from mobility_tool import filmconf as FCF  # noqa: E402
from mobility_tool.bench import acene  # noqa: E402
from mobility_tool.morphology import read_gro, write_gro  # noqa: E402

H = FCF.HARTREE2EV


def fake_log(path, e):
    open(path, "w").write(f" SCF Done:  E(RB3LYP) =  {e:.10f}     A.U. after   12 cycles\n Normal termination of Gaussian\n")


def main():
    s, Y = acene(2)
    s, Y = list(s), np.asarray(Y, float)
    rng = np.random.default_rng(3)
    with tempfile.TemporaryDirectory() as d:
        write_xyz(os.path.join(d, "nap.xyz"), s, Y)
        frs = []
        for k in (1, 2, 3):                                   # three frames, every molecule distorted (conformers)
            film(os.path.join(d, f"f{k}.gro"), (s, Y), (s, Y), n=(3, 3, 2), a=7.0, guests=(), seed=1)
            fr = read_gro(os.path.join(d, f"f{k}.gro"))[0]
            fr["X"] = fr["X"] + rng.normal(0, 0.004, fr["X"].shape)      # nm
            frs.append(fr)
        g = os.path.join(d, "traj.gro")
        write_gro(g, frs)
        sp = ["--gro", g, "--species", f"HST={d}/nap.xyz"]
        cli("site-disorder", *sp, "--mode", "static", "--radius", "12", "--r-max", "15", "--quiet",
            "--out", os.path.join(d, "sd"))
        exp = os.path.join(d, "conf")
        out = cli("site-conf", *sp, "--quiet", "--export", exp, "--n-conf", "6", "--repeat-frames", "1", "--nproc", "32", "--mem", "40GB",
                  "--out", os.path.join(d, "c0"))
        assert "run_all_conf.bat" in out, out
        rows = list(csv.DictReader(open(os.path.join(exp, "conformers.csv"), encoding="utf-8")))
        assert len(rows) == 6
        eh = [float(r["eHOMO_EHT_eV"]) for r in rows]
        assert eh == sorted(eh) and eh[0] < eh[-1]                       # spread over the EHT range, both tails
        t = open(os.path.join(exp, "conf_000", "cation.gjf")).read()
        assert "%nprocshared=32" in t and "%mem=40GB" in t and "\n1 2\n" in t and "--Link1--" not in t
        assert "\n-1 2\n" in open(os.path.join(exp, "conf_000", "anion.gjf")).read()
        raw = open(os.path.join(exp, "run_all_conf.bat"), "rb").read()
        assert raw.count(b"\n") == raw.count(b"\r\n")
        # fake DFT: IP = 6.5 + 0.8 (−ε_H − 12), EA = 0.4 + 0.6 (−ε_L − 9); last conformer unfinished
        for r in rows[:-1]:
            c = os.path.join(exp, f"conf_{int(r['conf']):03d}")
            ip = 6.5 + 0.8 * (-float(r["eHOMO_EHT_eV"]) - 12)
            ea = 0.4 + 0.6 * (-float(r["eLUMO_EHT_eV"]) - 9)
            fake_log(os.path.join(c, "neutral.log"), -400.0)
            fake_log(os.path.join(c, "cation.log"), -400.0 + ip / H)
            fake_log(os.path.join(c, "anion.log"), -400.0 - ea / H)
        open(os.path.join(c.replace(f"conf_{int(rows[-2]['conf']):03d}", f"conf_{int(rows[-1]['conf']):03d}"),
                          "neutral.log"), "w").write("SCF Done:  E(RB3LYP) = -1.0\n")     # no Normal termination
        o = os.path.join(d, "c1")
        out = cli("site-conf", *sp, "--quiet", "--calibrate", exp, "--sites", os.path.join(d, "sd_sites.csv"),
                  "--out", o)
        js = json.load(open(o + ".json", encoding="utf-8"))
        f = js["fits"]["HST"]
        assert abs(f["IP"]["b"] - 0.8) < 1e-6 and abs(f["EA"]["b"] - 0.6) < 1e-6 and f["IP"]["n"] == 5, f
        lv = {(int(r["frame"]), int(r["mol"])): r for r in csv.DictReader(open(o + "_conf.csv", encoding="utf-8"))}
        old = list(csv.DictReader(open(os.path.join(d, "sd_sites.csv"), encoding="utf-8")))
        new = list(csv.DictReader(open(o + "_sites.csv", encoding="utf-8")))
        assert len(old) == len(new) == 3 * 18
        mh = np.mean([-float(r["eHOMO_EHT_eV"]) for r in lv.values()])
        for a_, b_ in zip(old, new):
            r = lv[(int(a_["frame"]), int(a_["mol"]))]
            dip = 0.8 * (-float(r["eHOMO_EHT_eV"]) - mh)
            assert abs(float(b_["E_cation_eV"]) - float(a_["E_cation_eV"]) - dip) < 2e-5
            assert abs(float(b_["E_anion_eV"]) - float(a_["E_anion_eV"]) - float(r["dE_anion_eV"])) < 2e-5
        assert os.path.getsize(o + ".png") > 5000
        assert ("→" in out) and ("meV" in out)
        # several frames per molecule: 6 molecules × 3 frames
        exp2 = os.path.join(d, "conf2")
        cli("site-conf", *sp, "--quiet", "--export", exp2, "--n-conf", "6", "--out", os.path.join(d, "c2"))
        rr = list(csv.DictReader(open(os.path.join(exp2, "conformers.csv"), encoding="utf-8")))
        assert len(rr) == 18 and len({r["mol"] for r in rr}) == 6 and len({r["frame"] for r in rr}) == 3
        # --embed: point charges of the neighbours (neutral ESP charges), hole jobs only
        exp3 = os.path.join(d, "conf3")
        out = cli("site-conf", *sp, "--quiet", "--export", exp3, "--n-conf", "3", "--repeat-frames", "2", "--embed",
                  "8", "--embed-carriers", "hole", "--out", os.path.join(d, "c3"))
        assert "8 Å" in out or "8 A" in out or "within 8" in out, out
        c0 = os.path.join(exp3, "conf_000")
        assert os.path.exists(os.path.join(c0, "cation_emb.gjf")) and not os.path.exists(os.path.join(c0, "anion_emb.gjf"))
        g = open(os.path.join(c0, "cation_emb.gjf")).read()
        assert " charge" in g.splitlines()[[k for k, l in enumerate(g.splitlines()) if l.startswith("#")][0]]
        blocks = g.split("\n\n")
        geo = [l.split() for l in blocks[2].splitlines()[1:]]
        pcs = np.array([[float(x) for x in l.split()] for l in blocks[3].strip().splitlines()])
        assert len(geo) == 18 and len(pcs) % 18 == 0 and len(pcs) >= 18
        assert abs(pcs[:, 3].sum()) < 1e-3 * len(pcs) / 18 + 1e-6          # neutral molecules
        xyz = np.array([[float(x) for x in l[1:4]] for l in geo])
        dmin = np.min(np.linalg.norm(pcs[:, None, :3] - xyz[None], axis=2))
        assert 0.5 < dmin < 8.0, dmin                                         # no charge on the molecule itself
        rows3 = list(csv.DictReader(open(os.path.join(exp3, "conformers.csv"), encoding="utf-8")))
        for r in rows3:                                   # fake: embedded IP = gas IP + site shift (+ per-molecule)
            c = os.path.join(exp3, f"conf_{int(r['conf']):03d}")
            ip = 6.5 + 0.8 * (-float(r["eHOMO_EHT_eV"]) - 12)
            ea = 0.4 + 0.6 * (-float(r["eLUMO_EHT_eV"]) - 9)
            fake_log(os.path.join(c, "neutral.log"), -400.0)
            fake_log(os.path.join(c, "cation.log"), -400.0 + ip / H)
            fake_log(os.path.join(c, "anion.log"), -400.0 - ea / H)
            fake_log(os.path.join(c, "neutral_emb.log"), -401.0)
            fake_log(os.path.join(c, "cation_emb.log"), -401.0 + (ip - 1.0 + 0.01 * int(r["mol"])) / H)
        out = cli("site-conf", *sp, "--quiet", "--calibrate", exp3, "--sites", os.path.join(d, "sd_sites.csv"),
                  "--out", os.path.join(d, "c4"))
        js = json.load(open(os.path.join(d, "c4.json"), encoding="utf-8"))
        assert "IP_emb_dft" in js["sigma"]["HST"] and "IP" in js["embed_compare"]["HST"], js.keys()
        assert js["embed_compare"]["HST"]["IP"]["n"] == 6
        # --out equal to --sites: refused
        import subprocess
        p = subprocess.run([sys.executable, "-m", "mobility_tool", "site-conf", *sp, "--quiet", "--calibrate", exp,
                            "--sites", os.path.join(d, "sd_sites.csv"), "--out", os.path.join(d, "sd")], cwd=ROOT,
                           capture_output=True, text=True, encoding="utf-8", errors="replace")
        assert p.returncode != 0 and "Traceback" not in p.stderr and "--sites" in p.stderr, p.stderr
    # film-workflow: --orbitals, --calib-dir, --conf-dir (extra site-conf step before film-kmc)
    import re
    with tempfile.TemporaryDirectory() as d:
        cli("film-workflow", "--gro", "eq.gro", "--species", "HST=hst", "--outdir", d, "--prefix", "f", "--orbitals",
            "2", "--calib-dir", "dimers_g16", "--conf-dir", "conf", "--nopause")
        raw = open(os.path.join(d, "run_film.bat"), "rb").read()
        bat = raw.decode("gbk")
        assert raw.count(b"\n") == raw.count(b"\r\n") and bat.count("(") == bat.count(")")
        cmds = re.findall(r"^\s+python -m mobility_tool (.+?) >> film_workflow\.log 2>&1$", bat.replace("\r\n", "\n"),
                          re.M)
        assert [c.split()[0] for c in cmds] == ["site-disorder", "film-couplings", "film-lambda", "site-conf",
                                                "film-kmc"], cmds
        assert "--orbitals 2" in cmds[1] and "--calibrate dimers_g16" in cmds[1]
        assert "--sites f_sites.csv" in cmds[2] and "--calibrate conf --sites f_sites.csv" in cmds[3]
        assert "--sites f_conf_sites.csv" in cmds[4] and "5/5" in bat
    # DFT static / dynamic split: IP = m_i + e_ij, e = ±0.02 eV, means 0, 0.1, …, 0.4 eV, 4 frames
    confs = [{"res": "X", "mol": i, "IP": 0.1 * i + (0.02 if j % 2 else -0.02), "EA": None}
             for i in range(5) for j in range(4)]
    ds = FCF.dft_static(confs, "IP")
    sd = np.sqrt(4 * 0.02 ** 2 / 3)
    assert abs(ds["sigma_dyn_eV"] - sd) < 1e-12 and ds["molecules"] == 5
    assert abs(ds["sigma_static_corr_eV"] - np.sqrt(np.std(0.1 * np.arange(5), ddof=1) ** 2 - sd ** 2 / 4)) < 1e-12
    assert FCF.dft_static(confs, "EA") is None
    print("test_v109 ok")


if __name__ == "__main__":
    main()
