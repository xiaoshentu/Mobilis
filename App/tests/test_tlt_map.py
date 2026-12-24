# -*- coding: utf-8 -*-
"""tlt-map and tlt --optcond (v1.94).

1. Rubrene (bc plane): one strong stack coupling and two equal diagonal ones, unfrustrated, Θ and φ close to the
   literature (Θ 0.21–0.32, φ = π/4); pentacene (ab): frustrated loop (Θ > π/2) as in the literature.
2. Model lattice: the isotropic unfrustrated point is the best, a frustrated loop lowers μ.
3. Optical conductivity: μ(ω → 0) equals the TLT mobility of the same Hamiltonians; strong disorder gives a
   displaced Drude peak, weak disorder a maximum at ω ≈ 0.
4. Commands in English and Chinese."""
import json
import math
import os
import subprocess
import sys
import tempfile
from pathlib import Path

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
sys.path.insert(0, ROOT)
os.environ.setdefault("MPLBACKEND", "Agg")
TMP = Path(tempfile.mkdtemp())
D = os.path.join(ROOT, "tests", "data")

from mobility_tool import tltmap as TM  # noqa: E402
from mobility_tool.crystal import find_molecules, read_cif  # noqa: E402
from mobility_tool.transport import tlt_mobility  # noqa: E402

# 1. maps
c = read_cif(os.path.join(D, "rubrene_QQQCIG09.cif"))
m = find_molecules(c)
nb, aa = TM.layer_neighbours(c, m, "bc")
an = TM.anisotropy(nb, aa, "hole")
assert an["loop"] and not an["frustrated"] and an["a_is_translation"]
assert 0.15 < an["theta"] < 0.4 and abs(an["phi"] - math.pi / 4) < 0.02, an
c = read_cif(os.path.join(D, "pentacene_RT.cif"))
m = find_molecules(c)
nbp, aap = TM.layer_neighbours(c, m, "ab")
ap = TM.anisotropy(nbp, aap, "hole")
assert ap["frustrated"] and ap["theta"] > math.pi / 2, ap

assert ap["P_H_meV3"] > 0
# 2. model lattice
g = TM.ideal_gain(ap, sigma=0.3, L=16, n_real=3)
assert g["gain_ideal"] > 1.5 and g["gain_unfrustrated"] > 1.2, g
vb, vc = [3.6, 3.6, 0], [3.6, -3.6, 0]
J = 0.05
mu_unf = TM._mu_max(TM.model_graph(vb, vc, -J, -J, -J, "hole"), 300, "hole", 0.3, 0.005, 16, 3, 1)[0]
mu_fru = TM._mu_max(TM.model_graph(vb, vc, J, -J, -J, "hole"), 300, "hole", 0.3, 0.005, 16, 3, 1)[0]
assert mu_unf > 1.3 * mu_fru, (mu_unf, mu_fru)

# 3. optical conductivity
gm = TM.model_graph(vb, vc, -0.1, -0.1, -0.1, "hole")
r = tlt_mobility(gm, 300, "hole", 0.3, 0.005, (16, 16, 1), (0, 1), 3, 1)
w, mu = TM.optical_conductivity(gm, 300, "hole", 0.3, 0.005, (16, 16, 1), (0, 1), 3, 1, np.linspace(0, 100, 26))
assert np.allclose(mu[0], r["mu_tensor_cm2_Vs"], rtol=1e-6, atol=1e-9)
s1 = TM.optcond_summary(w, mu)
w2, mu2 = TM.optical_conductivity(gm, 300, "hole", 1.0, 0.005, (16, 16, 1), (0, 1), 3, 1, np.linspace(0, 300, 31))
s2 = TM.optcond_summary(w2, mu2)
assert s2["displaced_drude"] and s2["peak_meV"] > 50 and s2["peak_meV"] > s1["peak_meV"], (s1["peak_meV"], s2)


# 4. commands
def run(args, lang="en"):
    env = dict(os.environ, MOBILIS_LANG=lang, PYTHONIOENCODING="utf-8", OPENBLAS_NUM_THREADS="1")
    return subprocess.run([sys.executable, "-m", "mobility_tool"] + args, cwd=ROOT, capture_output=True, text=True,
                          encoding="utf-8", env=env, timeout=600)


p = run(["tlt-map", os.path.join(D, "rubrene_QQQCIG09.cif"), "--plane", "bc", "--size", "14", "--realizations", "2",
         "--out", str(TMP / "r")])
assert p.returncode == 0, p.stdout + p.stderr
assert "unfrustrated" in p.stdout and "rubrene" in p.stdout and "isotropic ideal" in p.stdout
j = json.loads((TMP / "r.json").read_text(encoding="utf-8"))
assert j["carriers"]["hole"]["map"]["J_bar"] > 50                      # benchmark-scaled EHT
z = run(["tlt-map", os.path.join(D, "pentacene_RT.cif"), "--no-tlt", "--out", str(TMP / "z")], lang="zh")
assert z.returncode == 0 and "受挫" in z.stdout, z.stdout + z.stderr
o = run(["tlt", os.path.join(D, "pentacene_RT.cif"), "--optcond", "--size", "10", "--realizations", "2",
         "--omega-max", "40", "--out", str(TMP / "oc")])
assert o.returncode == 0 and "optical conductivity" in o.stdout, o.stdout + o.stderr
oc = json.loads((TMP / "oc.json").read_text(encoding="utf-8"))
assert len(oc["mu_omega"]) == 121 and oc["mu0"] > 0
print("ok")
