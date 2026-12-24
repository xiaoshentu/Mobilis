# -*- coding: utf-8 -*-
"""state-track: excited-state tracking by excitation-vector overlaps (statetrack.py, v1.73).

Synthetic Gaussian TD optimization logs (route, geometry and excited states of every step): in the first log the
optimized root 1 swaps character with root 2 between steps 1 and 2 (energies cross), so a root flip must be found at
step 2, the followed state must continue as root 2, and the restart input must use the geometry of step 1 with
root=2. In the second log the states keep their order: no flip. Overlaps, the Hungarian matching across a crossing,
the selection rules (lowest, bright, brightest, match, multiplicity) and the H/L labels are checked against values
worked out by hand; the command runs in English and Chinese."""
import json
import os
import subprocess
import sys
import tempfile
from pathlib import Path

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
sys.path.insert(0, ROOT)
os.environ.setdefault("MPLBACKEND", "Agg")
TMP = Path(tempfile.mkdtemp())

from mobility_tool import statetrack as ST  # noqa: E402

GEO = """                         Standard orientation:
 ---------------------------------------------------------------------
 Center     Atomic      Atomic             Coordinates (Angstroms)
 Number     Number       Type             X           Y           Z
 ---------------------------------------------------------------------
      1          6           0        0.000000    0.000000    {z:.6f}
      2          8           0        0.000000    0.000000    1.200000
 ---------------------------------------------------------------------
"""
# character A = 7->8 dominated (bright), character B = 6->8 dominated (dark), character C = 7->9 (triplet-free)
CHAR = {"A": [("7", "8", 0.69), ("6", "9", 0.12)], "B": [("6", "8", 0.68), ("7", "9", -0.15)],
        "C": [("7", "9", 0.66), ("6", "8", 0.13)]}
F = {"A": 0.35, "B": 0.002, "C": 0.04}


def block(order, energies, followed=1):
    out = []
    for n, (ch, e) in enumerate(zip(order, energies), 1):
        out.append(f" Excited State   {n}:      Singlet-A      {e:.4f} eV  {1239.84 / e:.2f} nm  f={F[ch]:.4f}  "
                   "<S**2>=0.000")
        for i, a, c in CHAR[ch]:
            out.append(f"       {i} -> {a}        {c:.5f}")
        if n == followed:
            out.append(" This state for optimization and/or second-order correction.")
            out.append(" Total Energy, E(TD-HF/TD-DFT) =  -112.123456")
        out.append("")
    return "\n".join(out)


def log(steps):
    txt = [" Entering Link 1", " ----------------------------------", " #p TD(nstates=3,root=1) B3LYP/6-31G(d) opt",
           " ----------------------------------", "", "      7 alpha electrons        7 beta electrons"]
    for k, (order, en) in enumerate(steps):
        txt.append(GEO.format(z=0.1 * k))
        txt.append(block(order, en))
    txt.append(" Normal termination of Gaussian 16")
    return "\n".join(txt) + "\n"


flip = TMP / "flip.log"
flip.write_text(log([("ABC", (3.10, 3.40, 3.90)), ("ABC", (3.20, 3.30, 3.90)), ("BAC", (3.25, 3.28, 3.92)),
                     ("BAC", (3.22, 3.35, 3.95))]))
calm = TMP / "calm.log"
calm.write_text(log([("ABC", (3.10, 3.40, 3.90)), ("ABC", (3.05, 3.42, 3.88)), ("ABC", (3.02, 3.43, 3.87))]))

steps = ST.read_steps(flip)
assert len(steps) == 4 and all(len(s["states"]) == 3 for s in steps)
assert [s["followed"] for s in steps] == [1, 1, 1, 1]
assert steps[0]["n_alpha"] == 7 and steps[2]["geometry"][0][0] == "C" and abs(steps[2]["geometry"][0][3] - 0.2) < 1e-9
A, B = steps[0]["states"][0], steps[0]["states"][1]
# hand values: <A|B> = (0.69·0 + 0.12·0 + ...)  only shared configuration keys count: none → 0
assert ST.overlap(A, A) > 0.999999
assert abs(ST.overlap(A, B) - 0.0) < 1e-12
C = steps[0]["states"][2]
# A and C share no key either; B and C share 6->8 and 7->9: (0.68·0.13 + (−0.15)·0.66) / (|B||C|)
nb = (0.68 ** 2 + 0.15 ** 2) ** 0.5
nc = (0.66 ** 2 + 0.13 ** 2) ** 0.5
assert abs(ST.overlap(B, C) - abs(0.68 * 0.13 - 0.15 * 0.66) / (nb * nc)) < 1e-9
assert abs(ST.printed_weight(A) - 2 * (0.69 ** 2 + 0.12 ** 2)) < 1e-9
assert ST.label(A, 7) == "H→L (95%)" and ST.label(B, 7) == "H-1→L (92%)" and ST.label(C, 7).startswith("H→L+1")

tr = ST.track(steps)
assert tr["target"] == 1
assert tr["labels"][0] == [1, 2, 3] and tr["labels"][2] == [2, 1, 3] and tr["labels"][3] == [2, 1, 3]
assert len(tr["flips"]) == 1, tr["flips"]
fl = tr["flips"][0]
assert fl["step"] == 2 and fl["root"] == 1 and fl["should_be"] == 2 and fl["prev_step"] == 1 and fl["overlap"] > 0.99

tc = ST.track(ST.read_steps(calm))
assert tc["flips"] == [] and tc["labels"][-1] == [1, 2, 3]
# outputs without the optimization marker (frames, scans): --root is assumed at every step
nomark = [dict(s, followed=None) for s in steps]
t2 = ST.track(nomark, root=2)
assert t2["target"] == 2 and t2["followed"] == [2, 2, 2, 2]
assert len(t2["flips"]) == 1 and t2["flips"][0]["should_be"] == 1

# selection rules
last = steps[-1]["states"]                      # B 3.22 (f 0.002), A 3.35 (f 0.35), C 3.95 (f 0.04)
assert ST.select_state(last, "lowest") == 1
assert ST.select_state(last, "bright", f_min=0.1) == 2
assert ST.select_state(last, "bright", f_min=0.03) == 2
assert ST.select_state(last, "brightest") == 2
assert ST.select_state(last, "match", ref=A) == 2
assert ST.select_state(last, "ct", ct={1: 0.2, 2: 0.7, 3: 0.4}) == 2
assert ST.select_state(last, "le", ct={1: 0.2, 2: 0.7, 3: 0.4}) == 1
for bad in (dict(rule="bright", f_min=0.9), dict(rule="lowest", mult="Triplet"), dict(rule="match"),
            dict(rule="nonsense")):
    try:
        ST.select_state(last, **bad)
    except ValueError:
        pass
    else:
        raise AssertionError(bad)


def run(args, lang="en"):
    env = dict(os.environ, MOBILIS_LANG=lang, PYTHONIOENCODING="utf-8", MPLBACKEND="Agg")
    return subprocess.run([sys.executable, "-m", "mobility_tool"] + args, cwd=ROOT, capture_output=True, text=True,
                          encoding="utf-8", env=env, timeout=300)


p = run(["state-track", str(flip), "--select", "match", "--ref", f"{calm}:1", "--write-restart",
         str(TMP / "restart.gjf"), "--out", str(TMP / "t")])
assert p.returncode == 0, p.stdout + p.stderr
assert "ROOT FLIP at step 2" in p.stdout and "continues as root 2" in p.stdout, p.stdout
res = json.loads((TMP / "t.json").read_text(encoding="utf-8"))
assert res["selected_root"] == 2 and res["restart"]["step"] == 1 and res["restart"]["root"] == 1
g = (TMP / "restart.gjf").read_text()
assert "root=1" in g and "0.10000000" in g, g                # step 1 geometry, still on the original state
assert (TMP / "t.png").stat().st_size > 1000 and (TMP / "t.csv").read_text().count("\n") == 13

p = run(["state-track", str(calm), "--write-restart", str(TMP / "calm.gjf"), "--select", "bright",
         "--out", str(TMP / "c")])
assert p.returncode == 0 and "no root flip" in p.stdout, p.stdout + p.stderr
assert "root=1" in (TMP / "calm.gjf").read_text()
z = run(["state-track", str(flip), "--out", str(TMP / "z")], lang="zh")
assert z.returncode == 0 and "根翻转" in z.stdout, z.stdout + z.stderr
# several files in order (one set each) behave like the steps of one optimization
parts = []
for k, (order, en) in enumerate([("ABC", (3.1, 3.4, 3.9)), ("BAC", (3.25, 3.28, 3.9))]):
    f = TMP / f"frame{k}.log"
    f.write_text(log([(order, en)]))
    parts.append(str(f))
p = run(["state-track"] + parts + ["--out", str(TMP / "m")])
assert p.returncode == 0 and "ROOT FLIP at step 1" in p.stdout, p.stdout + p.stderr
e = run(["state-track", str(TMP / "restart.gjf")])
assert e.returncode != 0 and "no excited states" in (e.stdout + e.stderr)
print("ok")
