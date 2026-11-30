"""v1.51.0: transport across the film — z periodicity (--z-period / --trim-z in site-disorder and film-couplings),
μ_zz in film-kmc, time of flight on a stacked device (first-passage moments, Laplace-inverted transient, transit
times as in experiments)."""
import json
import os
import sys
import tempfile

import numpy as np

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, ROOT)
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from test_v74 import cli, write_xyz  # noqa: E402

from mobility_tool import filmdevice as D  # noqa: E402
from mobility_tool import filmexc as FE  # noqa: E402
from mobility_tool import filmkmc as K  # noqa: E402
from mobility_tool import sitedisorder as SD  # noqa: E402
from mobility_tool.bench import acene  # noqa: E402
from mobility_tool.morphology import read_gro, write_gro  # noqa: E402


def ordered_film(path, sym, Y, n=(4, 4, 4), sp=(11.0, 7.0, 7.0), vac=30.0, nframes=1, noise=0.0):
    """All molecules with the same orientation on a lattice (a slab with vacuum above)."""
    Y = np.asarray(Y, float) - np.mean(Y, 0)
    rng = np.random.default_rng(0)
    frames = []
    for _ in range(nframes):
        names, resid, resn, X = [], [], [], []
        r = 0
        for i in range(n[0]):
            for j in range(n[1]):
                for k in range(n[2]):
                    r += 1
                    c = np.array([(i + 0.5) * sp[0], (j + 0.5) * sp[1], (k + 0.5) * sp[2]])
                    for e, (s, x) in enumerate(zip(sym, Y + c + rng.normal(0, noise, Y.shape))):
                        names.append(f"{s}{e + 1}")
                        resid.append(r)
                        resn.append("HST")
                        X.append(x)
        box = np.diag([n[0] * sp[0], n[1] * sp[1], n[2] * sp[2] + vac])
        frames.append({"names": names, "resid": resid, "resname": resn, "X": np.array(X), "box": box, "title": "t"})
    write_gro(path, frames)


def cubic(n=6, nz=6, a=8.0, sig=0.0, seed=1, car="hole"):
    rng = np.random.default_rng(seed)
    idx = lambda x, y, z: ((x % n) * n + (y % n)) * nz + (z % nz)  # noqa: E731
    I, J, R = [], [], []
    for x in range(n):
        for y in range(n):
            for z in range(nz):
                for d in ((1, 0, 0), (0, 1, 0), (0, 0, 1)):
                    I.append(idx(x, y, z))
                    J.append(idx(x + d[0], y + d[1], z + d[2]))
                    R.append(np.array(d) * a)
    pos = np.array([[x * a, y * a, z * a] for x in range(n) for y in range(n) for z in range(nz)], float)
    return {"res": ["A"] * len(pos), "eps": rng.normal(0, sig, len(pos)), "pos": pos, "i": np.array(I),
            "j": np.array(J), "r": np.array(R, float), "J2": np.full(len(I), 1e-4), "carrier": car}


def main():
    T = 300.0
    # ---- TOF on lattices: first passage = stationary drift; transient transit times consistent
    for sig, car in ((0.0, "hole"), (0.06, "electron")):
        net = cubic(sig=sig, car=car)
        assert abs(D.z_period(net) - 48.0) < 1e-9
        F = 1e5
        s = 1 if car == "hole" else -1
        ss = K.steady_state_mobility(net, *K.edge_rates(net, 0.2, 0.05, T, field=(0, 0, s * F)), (0, 0, s * F))
        r = D.tof(net, 150, F, 0.2, 0.05, T, n_times=22)
        assert abs(r["mu_mean"] / ss["mu_field"] - 1) < 0.08, (r["mu_mean"], ss)
        assert abs(r["mu_half"] / r["mu_mean"] - 1) < 0.15 and abs(r["mu_asym"] / r["mu_mean"] - 1) < 0.2, r
        assert r["collected"][-1] > 0.99
    # thin device: injection offset and diffusion → transit faster than drift (μ_TOF higher)
    net = cubic(sig=0.0)
    thin, thick = D.tof(net, 10, 1e4, 0.2, 0.05, T, transient_curve=False), D.tof(net, 200, 1e4, 0.2, 0.05, T,
                                                                                transient_curve=False)
    assert thin["mu_mean"] > thick["mu_mean"]
    wrapz = net["r"][:, 2] - (net["pos"][net["j"], 2] - net["pos"][net["i"], 2])
    keep = np.abs(wrapz) < 1e-6                                              # a slab: no hops across z
    slab = dict(net, i=net["i"][keep], j=net["j"][keep], r=net["r"][keep], J2=net["J2"][keep])
    assert D.z_period(slab) is None
    try:
        D.tof(slab, 50, 1e5, 0.2, 0.05, T)
    except ValueError:
        pass
    else:
        raise AssertionError("slab accepted for TOF")

    # ---- z periodicity of a film
    sym, Y = acene(2)
    sym = list(sym)
    with tempfile.TemporaryDirectory() as d:
        write_xyz(os.path.join(d, "m.xyz"), sym, Y)
        g = os.path.join(d, "f.gro")
        ordered_film(g, sym, Y)
        sp = {"HST": FE.load_species(os.path.join(d, "m.xyz"))}
        fr = read_gro(g)[0]
        mols = FE.map_film(fr, sp)
        keep, box = FE.z_setup(mols, fr["box"], "auto")
        assert box.shape == (4, 3) and abs(box[3][2] / 28.0 - 1) < 0.15        # 4 layers × 7 Å (estimate)
        _, box = FE.z_setup(mols, fr["box"], 28.0)
        assert abs(box[3][2] - 28.0) < 1e-12
        keep2, _ = FE.z_setup(mols, fr["box"], None, trim=1.0)
        assert len(keep2) == 32                                                # top and bottom layers removed
        # identical molecules on a lattice: all sites equal when periodic in z, surfaces differ in the slab
        # R = 14.3 Å: no lattice distance close to R (a molecule exactly at R is in or out by rounding)
        rz, _ = SD.film_all_sites(read_gro(g), sp, None, 14.3, ("cation", "anion"), "full", r_dd=None,
                                  z_period=28.0)
        rs, _ = SD.film_all_sites(read_gro(g), sp, None, 14.3, ("cation", "anion"), "full", r_dd=None)
        ez = np.array([x["cation"] for x in rz])
        es = np.array([x["cation"] for x in rs])
        assert np.ptp(ez) < 2e-4, np.ptp(ez)                                  # .gro rounds to 0.01 Å
        assert np.ptp(es) > 0.01
        # command line: z-periodic site energies and couplings, μ_zz, TOF
        sd, fc, km = (os.path.join(d, x) for x in ("sd", "fc", "km"))
        ordered_film(g, sym, Y, n=(4, 4, 6), sp=(9.0, 7.0, 3.7), nframes=2, noise=0.04)   # π stacks along z
        common = ["--gro", g, "--species", f"HST={d}/m.xyz", "--z-period", "22.2", "--quiet"]
        cli("site-disorder", *common, "--mode", "static", "--radius", "14", "--out", sd)
        txt = cli("film-couplings", *common, "--out", fc)
        assert "z 方向周期" in txt or "z period" in txt.lower() or "periodic" in txt.lower(), txt
        rows = open(fc + "_pairs.csv", encoding="utf-8").read().splitlines()
        hdr = rows[0].split(",")
        nc = [int(r.split(",")[hdr.index("nc")]) for r in rows[1:]]
        assert any(x != 0 for x in nc)                                        # pairs across the z period
        txt = cli("film-kmc", "--sites", sd + "_sites.csv", "--pairs", fc + "_pairs.csv", "--lam", "0.2",
                  "--lam-out", "0.05", "--carriers", "hole", "--fields", "1e5", "--tof-thickness", "60",
                  "--tof-fields", "3e4", "1e5", "3e5", "--out", km)
        js = json.load(open(km + ".json", encoding="utf-8"))
        h = js["carriers"]["hole"][0]
        assert h["z_periodic"] and h["mu_zz"] > 0 and "mu_z" in h["field"][0]
        tof = h["tof"]
        assert len(tof) == 3 and all(t["mu_mean"] > 0 for t in tof)
        t1e5 = next(t for t in tof if t["field_V_cm"] == 1e5)
        assert abs(t1e5["mu_mean"] / h["field"][0]["mu_z"] - 1) < 0.35, (t1e5["mu_mean"], h["field"][0])
        assert "γ" in txt and os.path.getsize(km + "_tof.png") > 5000
        # TOF on a slab is refused
        cli("site-disorder", "--gro", g, "--species", f"HST={d}/m.xyz", "--quiet", "--mode", "static", "--radius",
            "14", "--out", sd + "s")
        cli("film-couplings", "--gro", g, "--species", f"HST={d}/m.xyz", "--quiet", "--out", fc + "s")
        import subprocess
        r = subprocess.run([sys.executable, "-m", "mobility_tool", "film-kmc", "--sites", sd + "s_sites.csv", "--pairs",
                            fc + "s_pairs.csv", "--lam", "0.2", "--tof-thickness", "50"], cwd=ROOT, capture_output=True,
                           text=True, encoding="utf-8", errors="replace")
        assert r.returncode != 0
    print("test_v86 ok")


if __name__ == "__main__":
    main()
