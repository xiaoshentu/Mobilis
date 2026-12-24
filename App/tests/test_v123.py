"""v1.71.1: single-molecule PDB input (GaussView, no element columns, several models), one-line command-line errors
instead of Python tracebacks, transport-regime check of tlt (--lam / --diagnose)."""
import io
import json
import os
import subprocess
import sys
import tempfile
from contextlib import redirect_stdout
from types import SimpleNamespace

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, ROOT)
os.environ["PYTHONIOENCODING"] = "utf-8"  # _WINENV
os.environ.setdefault("MOBILIS_LANG", "en")

from mobility_tool import gaussian_io as G  # noqa: E402
from mobility_tool import film  # noqa: E402

# benzene as GaussView writes it (residue name, element in columns 77-78, CONECT omitted)
GV = """TITLE      benzene
REMARK   1 File created by GaussView 5.0.8
HETATM    1  C1  BNZ     1       0.000   1.396   0.000                       C
HETATM    2  C2  BNZ     1       1.209   0.698   0.000                       C
HETATM    3  C3  BNZ     1       1.209  -0.698   0.000                       C
HETATM    4  C4  BNZ     1       0.000  -1.396   0.000                       C
HETATM    5  C5  BNZ     1      -1.209  -0.698   0.000                       C
HETATM    6  C6  BNZ     1      -1.209   0.698   0.000                       C
HETATM    7  H7  BNZ     1       0.000   2.479   0.000                       H
HETATM    8  H8  BNZ     1       2.147   1.240   0.000                       H
HETATM    9  H9  BNZ     1       2.147  -1.240   0.000                       H
HETATM   10  H10 BNZ     1       0.000  -2.479   0.000                       H
HETATM   11  H11 BNZ     1      -2.147  -1.240   0.000                       H
HETATM   12  H12 BNZ     1      -2.147   1.240   0.000                       H
END
"""
EDGE = """MODEL        1
HETATM    1 CL1  LIG     1       0.000   0.000   0.000
ATOM      2  C1  LIG     1       1.700   0.000   0.000
ATOM      3  H11 LIG     1       2.200   0.900   0.000
ATOM      4 IR   LIG     1       4.000   0.000   0.000
ENDMDL
MODEL        2
ATOM      5  C1  LIG     1       9.000   0.000   0.000
ENDMDL
"""


def run(*args, env=None):
    e = dict(os.environ, PYTHONPATH=ROOT, **(env or {}))
    return subprocess.run([sys.executable, "-m", "mobility_tool", *args], capture_output=True, text=True,
                          encoding="utf-8", env=e, cwd=TMP)


TMP = tempfile.mkdtemp()
gv = os.path.join(TMP, "benzene.pdb")
open(gv, "w").write(GV)
noel = os.path.join(TMP, "benzene_noel.pdb")
open(noel, "w").write("\n".join(l[:76] for l in GV.splitlines()) + "\n")
edge = os.path.join(TMP, "edge.pdb")
open(edge, "w").write(EDGE)

# 1. reader
a = G.read_geometry(gv)
assert [s for s, *_ in a] == ["C"] * 6 + ["H"] * 6 and abs(a[6][2] - 2.479) < 1e-9, a
assert G.read_geometry(noel) == a                                   # element guessed from the atom name
assert G.read_geometry(edge) == [("Cl", 0.0, 0.0, 0.0), ("C", 1.7, 0.0, 0.0), ("H", 2.2, 0.9, 0.0),
                                 ("Ir", 4.0, 0.0, 0.0)]           # first MODEL only, two-letter elements
el, X = film.read_geometry(gv)
assert el == [s for s, *_ in a] and X.shape == (12, 3)
open(os.path.join(TMP, "empty.pdb"), "w").write("REMARK nothing\n")
try:
    G.read_geometry(os.path.join(TMP, "empty.pdb"))
    raise AssertionError("empty PDB accepted")
except ValueError as e:
    assert "ATOM" in str(e)

# 2. hl-gen reads every geometry format (was: xyz only, PDB gave int('TITLE ...'))
from mobility_tool.hlenergy import write_orca_input  # noqa: E402
inp = write_orca_input(gv, os.path.join(TMP, "hl", "b.inp"))
txt = open(inp).read()
assert "* xyz 0 1" in txt and txt.count("\n  C ") == 6 and txt.count("\n  H ") == 6, txt

# 3. generators from the command line with a PDB
r = run("reorg-gen", gv, "-o", "reorg", "--name", "bz")
assert r.returncode == 0, r.stderr
assert os.path.exists(os.path.join(TMP, "reorg", "bz_neutral.gjf"))
r = run("batch1-gen", gv, "--name", "bz", "--outdir", "b1")
assert r.returncode == 0 and "12 atoms" in r.stdout, r.stdout + r.stderr

# 4. one-line errors, no traceback; MOBILIS_DEBUG=1 keeps the traceback
open(os.path.join(TMP, "x.mol2"), "w").write("")
r = run("reorg-gen", "x.mol2")
assert r.returncode == 2 and "Traceback" not in r.stderr and "Error (reorg-gen)" in r.stderr and "pdb" in r.stderr, \
    r.stderr
r = run("shape", "missing.xyz")
assert r.returncode == 2 and "Traceback" not in r.stderr and "missing.xyz" in r.stderr, r.stderr
r = run("reorg-gen", "x.mol2", env={"MOBILIS_LANG": "zh"})
assert "错误 (reorg-gen)" in r.stderr and "MOBILIS_DEBUG" in r.stderr, r.stderr
r = run("reorg-gen", "x.mol2", env={"MOBILIS_DEBUG": "1"})
assert r.returncode != 0 and "Traceback" in r.stderr

# 5. tlt regime check (no CIF needed: the check takes J_max of the unscaled EHT couplings)
from mobility_tool import cli  # noqa: E402
from mobility_tool import methodgate as MG  # noqa: E402


def check(**kw):
    a = SimpleNamespace(**{"carrier": "hole", "temp": 300.0, "lam": None, "diagnose": "", **kw})
    buf = io.StringIO()
    with redirect_stdout(buf):
        st = cli._tlt_regime_check(a, kw.pop("jraw", 9.15))
    return st, buf.getvalue()


st, out = check(lam=0.2, jraw=9.15)              # 2·9.15·2.27/200 = 0.21: hopping, TLT unsuitable (k_h 2.27 since v2.14.1)
assert st == MG.UNSUITABLE and "TLT" in out, out
st, out = check(lam=0.1, jraw=40.0)              # 2·40·2.27/100 = 1.8: TLT fine
assert st == MG.OK, out
st, out = check(lam=0.2, jraw=30.0)              # 2·30·2.27/200 = 0.68: boundary
assert st == MG.CAUTION, out
st, out = check()                                # no λ: note only
assert st is None and "--lam" in out
dj = os.path.join(TMP, "diag.json")
json.dump({"T": 300, "carriers": {"hole": {"two_J_over_lambda": 0.26, "sigma_rel": 0.95, "regime": "hopping",
                                           "J_max_meV": 26.2}}}, open(dj, "w"))
st, out = check(diagnose=dj, lam=5.0)             # --diagnose wins over --lam
assert st == MG.UNSUITABLE and "0.95" in out, out
try:
    check(diagnose=dj, carrier="electron")
    raise AssertionError("missing carrier accepted")
except ValueError:
    pass
p = cli.build_parser().parse_args(["tlt", "x.cif", "--lam", "0.2", "--diagnose", "d.json"])
assert p.lam == 0.2 and p.diagnose == "d.json"
print("test_v123 OK")
