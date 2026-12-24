# -*- coding: utf-8 -*-
"""v1.98.0: built-in example case mCP (cases.py, command case). The case is complete (every input of the built-in
steps is bundled, the bundled reference results exist), `case open` copies it, `case run --only` runs built-in steps,
`case compare` reads the outputs of a working copy (first listed source wins) and falls back to the bundled reference,
and the comparison uses the mCP values of bench-ref exp4. Only the new parts are tested."""
import json
import os
import subprocess
import sys
import tempfile
from pathlib import Path

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
sys.path.insert(0, ROOT)
os.environ["PYTHONIOENCODING"] = "utf-8"
TMP = Path(tempfile.mkdtemp())


def run(args, lang="en", cwd=TMP):
    env = dict(os.environ, MOBILIS_LANG=lang, PYTHONPATH=ROOT)
    r = subprocess.run([sys.executable, "-m", "mobility_tool"] + args, cwd=str(cwd), capture_output=True, text=True,
                       encoding="utf-8", env=env, timeout=900)
    assert r.returncode == 0, (args, r.stdout[-2000:], r.stderr[-2000:])
    return r.stdout


def main():
    from mobility_tool import cases as C
    assert "mcp" in C.available()
    c = C.load("mcp")
    d = C.case_dir("mcp")
    # every input of a built-in step is either bundled or written by an earlier built-in step
    made = set()
    for s in C.steps(c):
        if s["tier"] == "builtin":
            for f in s.get("inputs", []):
                assert (d / f).exists() or any(f.startswith(m) for m in made), (s["key"], f)
            out = s["args"][s["args"].index("--out") + 1] if "--out" in s["args"] else None
            if "--outdir" in s["args"]:
                out = s["args"][s["args"].index("--outdir") + 1]
            if out:
                made.add(out)
        else:
            assert s.get("bundled"), s["key"]
    for f in ("md/mCP_bulk_frames.gro", "md/bulk.json", "mCP/mCP_17_S0_chelpg.chg", "mCP/mCP_20_cation_chelpg.chg",
              "reference/lambda.json", "reference/mcp_sd.json", "reference/mcp_net.json"):
        assert (d / f).is_file(), f
    ref = C.reference_values("mcp")
    assert {"log10_mu_h", "sigma_h", "IE_solid"} <= set(ref), ref
    # the bundled reference results are what collect() reads from the bundled outputs
    got = C.collect("mcp", d / "reference")
    for q in ("sigma_h", "IE_solid", "log10_mu_h"):
        assert abs(got[q][0] - ref[q]) < 1e-6, (q, got[q], ref[q])
    # open / run / compare in a working folder
    out = run(["case", "list"])
    assert "mcp" in out
    run(["case", "open", "mcp", "--to", "w"])
    w = TMP / "w"
    assert (w / "case.json").is_file() and (w / "md" / "mCP_bulk_frames.gro").is_file()
    out = run(["case", "run", "mcp", "--dir", "w", "--only", "shape,ff", "--quiet"], lang="zh")
    assert (w / "shape.csv").is_file() and (w / "ff" / "mCP.itp").is_file(), out
    assert "--carriers" not in out                                  # command lines are printed untranslated
    info = run(["case", "info", "mcp"], lang="zh")
    assert "--carriers hole" in info and "--载流子" not in info
    out = run(["case", "compare", "mcp", "--dir", "w", "--out", "cmp"])
    assert "bundled reference" in out and "1.00e-04" in out, out          # exp4 μh of mCP (zero field)
    # results of the working copy win over the reference; the first listed source wins
    (w / "mcp_sd.json").write_text(json.dumps({"stats": [{"state": "cation", "sigma_total_eV": 0.123}],
                                                "levels": [{"state": "cation", "onset_eV": 5.8}]}))
    (w / "mcp_kmc.json").write_text(json.dumps({"carriers": {"hole": [{"mu_isotropic": 2e-3}]}}))
    rows = {r["quantity"]: r for r in C.compare("mcp", w)}
    assert abs(rows["sigma_h"]["mobilis"] - 0.123) < 1e-9 and abs(rows["sigma_h"]["diff"] - (0.123 - 0.14)) < 1e-9
    assert abs(rows["log10_mu_h"]["factor"] - 20.0) < 1e-6 and rows["log10_mu_h"]["source"] == "mcp_kmc.json"
    (w / "mcp_net.json").write_text(json.dumps({"carriers": {"hole": {"mu_inf": 1e-3}}}))
    rows = {r["quantity"]: r for r in C.compare("mcp", w)}
    assert rows["log10_mu_h"]["source"] == "mcp_net.json" and abs(rows["log10_mu_h"]["factor"] - 10.0) < 1e-6
    assert (TMP / "cmp.csv").is_file()
    # bench-ref reads the csv written by case compare
    out = run(["bench-ref", "--dataset", "exp4", "--results", "cmp.csv"])
    assert "mCP" in out
    # an existing folder is not overwritten without --force
    env = dict(os.environ, MOBILIS_LANG="en", PYTHONPATH=ROOT)
    r = subprocess.run([sys.executable, "-m", "mobility_tool", "case", "open", "mcp", "--to", "w"], cwd=str(TMP),
                       capture_output=True, text=True, encoding="utf-8", env=env)
    assert r.returncode != 0 and "--force" in (r.stdout + r.stderr)
    print("test_v152 ok")


if __name__ == "__main__":
    main()
