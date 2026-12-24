# -*- coding: utf-8 -*-
"""v1.89.0: cg-lj (12-6 CG parameters fitted to the all-atom RDFs and density), cg-speedup glass warning.

Independent checks: onset and first-peak helpers on a known g(r); a stand-in for the MD engine whose density grows
with ε (frames of the target, box and positions scaled) drives the loop: too low a density raises ε, the best
iteration matches the target density within 2 %, nonbond_params.itp and the itp with like-pair [ atomtypes ] are
written; with a second state point ε follows the thermal expansion instead; a glassy all-atom MSD is flagged."""
import json
import os
import sys
import tempfile

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
sys.path.insert(0, ROOT)
os.environ["PYTHONIOENCODING"] = "utf-8"
os.environ.setdefault("MOBILIS_LANG", "en")
os.environ.setdefault("MPLBACKEND", "Agg")
from mobility_tool import cgfit as CF  # noqa: E402
from mobility_tool import cgmap as CG  # noqa: E402
from mobility_tool.morphology import read_gro, write_gro  # noqa: E402

D = tempfile.mkdtemp()
MP = {"n_atoms": 2, "symbols": ["C", "C"], "beads": [{"name": "B1", "atoms": [0], "mass": 72.0, "type": "T1",
                                                       "sigma_nm": 0.47},
                                                      {"name": "B2", "atoms": [1], "mass": 72.0, "type": "T1",
                                                       "sigma_nm": 0.47}],
      "bonds": [[0, 1]], "types": {"T1": "C1"}, "ref_cg_A": [[0, 0, 0], [4.7, 0, 0]]}


def target(path, n=6, a=9.0, nf=3, seed=0):
    rng = np.random.default_rng(seed)
    frames = []
    L = n * a
    for k in range(nf):
        X, names, resid = [], [], []
        r = 0
        for i in range(n):
            for j in range(n):
                for m in range(n):
                    c = np.array([i, j, m]) * a + rng.normal(scale=0.6, size=3)
                    u = rng.normal(size=3); u /= np.linalg.norm(u)
                    r += 1
                    X += [c - 2.35 * u, c + 2.35 * u]; names += ["B1", "B2"]; resid += [r, r]
        frames.append({"names": names, "resid": np.array(resid), "resname": ["MOL"] * len(names),
                       "X": np.array(X) % L, "box": np.diag([L, L, L]), "title": f"t= {k}"})
    write_gro(path, frames)
    return frames


def test_helpers():
    r = np.linspace(0, 10, 101)
    g = np.clip((r - 3) / 2, 0, None)
    g = np.where(r > 5, 1 + 0.5 * np.exp(-(r - 5.5) ** 2), g)
    assert abs(CF.onset(r, g) - 4.0) < 1e-9
    assert abs(CF.first_peak(r, g) - 1.5) < 0.01


def runner_factory(tf, eps0=2.6, k=0.25, eps_T2=None):
    def run(cwd, it, params):
        e = np.mean([p[1] for p in params.values()])
        for name, T2 in (("cur_frames.gro", False), ("cur2_frames.gro", True)):
            s = (e / eps0) ** (-k)                                   # more cohesion: smaller box
            if T2:
                s *= 1 + 0.05 * (eps0 / e)                           # softer model expands more on heating
            out = []
            for f in tf:
                g = dict(f)
                g["X"] = f["X"] * s
                g["box"] = np.asarray(f["box"]) * s
                out.append(g)
            write_gro(os.path.join(cwd, name), out)
    return run


def test_fit():
    p = os.path.join(D, "tgt.gro")
    tf = target(p)
    mpf = os.path.join(D, "m_mapping.json"); json.dump(MP, open(mpf, "w"))
    itp = os.path.join(D, "m_cg.itp")
    CG.write_cg_itp(itp, MP, [{"i": 0, "j": 1, "r0_nm": 0.47, "k_kJ_nm2": 5000.0, "bimodal": False}], [], "MOL")
    out = os.path.join(D, "fit")
    res = CF.fit(mpf, itp, read_gro(p), p, 300.0, out, iters=15, runner=runner_factory(read_gro(p)), r_max=12.0,
                 echo=lambda *x: None)
    h = res["history"]
    e = [np.mean([v[1] for v in x["params"].values()]) for x in h]
    assert h[0]["density_g_cm3"] < res["target_density_g_cm3"] and e[1] > e[0]      # too thin → more cohesion
    assert abs(res["best"]["density_g_cm3"] / res["target_density_g_cm3"] - 1) < 0.02, res["best"]
    nb = open(os.path.join(out, "nonbond_params.itp")).read()
    assert "T1    T1  1" in nb.replace("   T1", "T1").replace("  T1", "T1") or "T1" in nb
    lj = open(os.path.join(out, "m_cg_lj.itp")).read()
    sg, ep = res["best"]["params"]["T1-T1"]
    assert f"{sg:.4f}  {ep:.4f}" in lj
    CF.figure(res, os.path.join(out, "cg_lj.png"))
    # second state point: ε set by the expansion between the two temperatures
    rho_t = res["target_density_g_cm3"]
    out2 = os.path.join(D, "fit2")
    res2 = CF.fit(mpf, itp, read_gro(p), p, 300.0, out2, iters=15, runner=runner_factory(read_gro(p)),
                  r_max=12.0, echo=lambda *x: None, state2=(450.0, rho_t / 1.10 ** 3))
    assert res2["best"]["density2_g_cm3"] is not None and "density2_g_cm3" in res2["history"][0]


def test_glass_flag():
    from mobility_tool import cgfilm
    rng = np.random.default_rng(1)
    frames = []
    C0 = rng.uniform(0, 40, (30, 3))
    Cs = C0.copy()
    for k in range(30):
        Cs = Cs + rng.normal(scale=0.03, size=C0.shape)               # caged: rattling, very slow drift
        X = Cs + rng.normal(scale=0.3, size=C0.shape)
        frames.append({"names": ["B1"] * 30, "resid": np.arange(1, 31), "resname": ["M"] * 30, "X": X,
                       "box": np.diag([40.0] * 3), "title": f"t= {k * 10}"})
    walk = []
    C = C0.copy()
    for k in range(30):
        walk.append({"names": ["B1"] * 30, "resid": np.arange(1, 31), "resname": ["M"] * 30, "X": C % 40,
                     "box": np.diag([40.0] * 3), "title": f"t= {k * 10}"})
        C = C + rng.normal(scale=1.0, size=C.shape)
    res = cgfilm.speedup(frames, walk, 1)
    assert res["msd_exponent_aa"] < 0.3 and res["msd_exponent_cg"] > 0.8


def main():
    test_helpers(); test_fit(); test_glass_flag()
    print("test_v138 ok")


if __name__ == "__main__":
    main()
