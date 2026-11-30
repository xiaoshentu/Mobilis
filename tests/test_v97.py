"""v1.59.0: the film top follows the landed molecules only. v1.58 took the highest atom of all molecules, so a
molecule still falling (or bounced off) lifted the insertion height and the box; the next batch then did not reach
the film within one cycle and was removed as 'bounced off' (TAPC on a 128-core server: 4 of 32 removed, film top
jumping 10.6 → 2.6 → 10.9 nm). Now: falling molecules are kept, bounced ones are deposited again, the box shrinks."""
import json
import os
import sys
import tempfile

import numpy as np

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, ROOT)
sys.path.insert(0, os.path.join(ROOT, "tests"))

from mobility_tool import film as FM  # noqa: E402
from test_v65 import make_itp  # noqa: E402
from test_v67 import CIF  # noqa: E402


def add(st, X, name, vz=0.0):
    r = max(st["resid"]) + 1
    st["X"] = np.concatenate([st["X"], X])
    st["V"] = np.concatenate([st["V"], np.tile([0.0, 0.0, vz], (len(X), 1))])
    st["resname"] += [name] * len(X)
    st["resid"] += [r] * len(X)
    st["names"] += [f"C{k + 1}" for k in range(len(X))]


def main():
    from mobility_tool.crystal import find_molecules, read_cif
    m0 = find_molecules(read_cif(CIF))[0]
    S, X = m0["symbols"], m0["cart"] - m0["cart"].mean(0)
    h = X[:, 2].max() - X[:, 2].min()
    rec = {"box_xy_nm": [4.0, 4.0], "n_total": 20, "T_mol": 500.0, "v_dep_nm_ps": 0.1}
    st = FM.initial_state(None, rec)
    zs = FM._zsub(st)
    for k in range(6):                                    # a landed layer and a second one on top
        add(st, X + [8.0 * (k % 3) + 4, 12.0 * (k // 3 % 2) + 4, zs + 4 + h / 2 + 5.0 * (k // 3)], "MOLA")
    top_landed = float(st["X"][:, 2].max())
    add(st, X + [20, 20, top_landed + 45], "MOLA", vz=-0.1)     # still falling
    add(st, X + [10, 30, top_landed + 70], "MOLA", vz=+0.3)     # bounced off
    add(st, X + [30, 10, zs - 8], "MOLA")                       # crossed the periodic z boundary
    landed, above = FM.film_split(st)
    assert len(landed) == 7 and len(above) == 2, (len(landed), len(above))   # the one below the substrate is "landed"
    assert abs(FM.film_top(st) - top_landed) < 1e-6, (FM.film_top(st), top_landed)
    st2, gone = FM.prune(st, rec)
    assert gone == ["MOLA", "MOLA"] and len(FM.molecules_of(st2)) == len(FM.molecules_of(st)) - 2
    vz = [st2["V"][i, 2].mean() for rn, i in FM.molecules_of(st2) if rn != "SUB"]
    assert min(vz) < 0, "the falling molecule must be kept"
    mol = {"name": "MOLA", "X": X, "mass": np.full(len(X), 12.0), "M": 12.0 * len(X),
           "itp": {"atoms": [{"name": f"C{k + 1}"} for k in range(len(X))]}}
    st2["box"][2, 2] = 400.0
    n0 = len(FM.molecules_of(st2))
    st3 = FM.insert(st2, rec, [mol], [0], np.random.default_rng(1))
    new = FM.molecules_of(st3)[n0:]
    c = st3["X"][new[0][1], 2].mean()
    assert top_landed + 12 < c < top_landed + 12 + 2 * np.abs(X).max() + 8.5, (c - top_landed)
    assert st3["box"][2, 2] < 400.0 - 100, st3["box"][2, 2]            # the tall box shrank (falling one still inside)
    assert st3["box"][2, 2] > st3["X"][:, 2].max() + 20

    with tempfile.TemporaryDirectory() as d:
        itp = os.path.join(d, "MOLA.itp")
        make_itp(itp, S, m0["cart"], np.arange(len(S)), name="MOLA")
        xyz = os.path.join(d, "m.xyz")
        open(xyz, "w").write(f"{len(S)}\nx\n" + "".join(f"{s} {a:.6f} {b:.6f} {e:.6f}\n"
                                                         for s, (a, b, e) in zip(S, m0["cart"])))
        fd = os.path.join(d, "film")
        FM.setup(fd, (itp, xyz), [], n_total=12, box_xy=(4.0, 4.0), per_cycle=4, cycle_ps=20.0)
        shim = [sys.executable, os.path.join(ROOT, "tests", "fake_gmx.py")]
        os.environ["FAKE_GMX_BOUNCE"] = "cyc0001"
        msgs = []
        try:
            FM.run(fd, shim, 1, echo=msgs.append)
        finally:
            del os.environ["FAKE_GMX_BOUNCE"]
        r = json.load(open(os.path.join(fd, "film.json")))
        assert r["status"] == "finished" and r["removed"] == 1 and len(r["sequence"]) == 13 and r["done"] == 13, r
        assert any("1 bounced off (deposited again)" in m for m in msgs), msgs
        assert any("molecules in the film" in m for m in msgs), msgs
        n = sum(rn == "MOLA" for rn, _ in FM.molecules_of(FM.read_state(os.path.join(fd, "final_frames.gro"))))
        assert n == 12, n
        fo = os.path.join(d, "old")
        FM.setup(fo, (itp, xyz), [], n_total=8, box_xy=(4.0, 4.0), per_cycle=4, cycle_ps=20.0)
        FM.run(fo, shim, 1, max_cycles=1, echo=lambda s: None)
        r = json.load(open(os.path.join(fo, "film.json")))
        del r["requeued"]
        r["removed"] = 2
        json.dump(r, open(os.path.join(fo, "film.json"), "w"))
        msgs = []
        FM.run(fo, shim, 1, echo=msgs.append)
        r = json.load(open(os.path.join(fo, "film.json")))
        assert r["requeued"] == 2 and len(r["sequence"]) == 10 and r["status"] == "finished", r
        assert any("removed by the older version are deposited again" in m for m in msgs), msgs
        # --mdrun-args reaches mdrun (deposition and final run)
        fm = os.path.join(d, "margs")
        FM.setup(fm, (itp, xyz), [], n_total=4, box_xy=(4.0, 4.0), per_cycle=4, cycle_ps=20.0)
        logp = os.path.join(d, "calls.txt")
        wrap = os.path.join(d, "wrap.py")
        open(wrap, "w").write("import sys, subprocess\n"
                              f"open({logp!r}, 'a').write(' '.join(sys.argv[1:]) + '\\n')\n"
                              f"sys.exit(subprocess.call([sys.executable, {os.path.join(ROOT, 'tests', 'fake_gmx.py')!r}]"
                              " + sys.argv[1:]))\n")
        import argparse  # noqa: F401
        from mobility_tool import cli
        ns = cli.build_parser().parse_args(["film-run", fm, "--mdrun-args", "-pin on -pinoffset 32"])
        assert ns.mdrun_args == "-pin on -pinoffset 32", ns.mdrun_args
        import shlex
        FM.run(fm, [sys.executable, wrap], 2, echo=lambda s: None, mdrun_args=shlex.split(ns.mdrun_args))
        calls = [ln for ln in open(logp).read().splitlines() if ln.startswith("mdrun")]
        assert len(calls) == 2 and all(ln.endswith("-nt 2 -pin on -pinoffset 32") for ln in calls), calls
    print("[通过] 薄膜：膜面只按已落下的分子 (下落中的保留、弹走的补回、盒子收缩)")


if __name__ == "__main__":
    main()
