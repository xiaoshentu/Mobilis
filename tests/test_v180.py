"""v2.16.0 analytical limits, pairing, held-out families and exported validation reports."""
import json
from pathlib import Path
import subprocess
import sys
import tempfile
import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT))
from mobility_tool import validate_uq as v
from mobility_tool.mobility import KB_EV


def reject(f):
    try:
        f()
    except ValueError:
        return
    raise AssertionError("invalid input accepted")


def test_propagation():
    d = dict(lambda_eV=.2, temperature=300, pathways=[dict(r=4,J_meV=-10)])
    r = v.propagate(d,[0,0,0],100,5)["rows"][0]
    assert r["p025"] == r["median"] == r["p975"] == r["nominal"]
    assert abs(r["S_J"]-2)<1e-8
    x = .2/(4*KB_EV*300)
    assert abs(r["S_lambda"]+.5+x)<1e-5 and abs(r["S_T"]+1.5-x)<1e-5
    out = v.propagate(d,[.1,0,0],200,19,1000)
    assert out == v.propagate(d,[.1,0,0],200,19,1000)
    assert len(out["rows"])==2 and "omega_eff_cm" not in d
    z = np.random.default_rng(19).standard_normal((200,3))[:,0]
    w = np.sqrt(np.log1p(.1**2))
    assert np.isclose(out["rows"][0]["p975"],r["nominal"]*np.quantile(np.exp(2*w*z-w*w),.975))
    reject(lambda:v.propagate(d,[-.1,0,0],100,4))
    reject(lambda:v.propagate(dict(d,temperature=0),[0]*3,100,4))


def test_dataset():
    refs = v.catalog()
    assert len(refs)==19 and sum(r["eligible"] for r in refs)==8
    with tempfile.TemporaryDirectory() as tmp:
        p = Path(tmp)/"input.csv"
        def bench(s):
            p.write_text(s,encoding="utf-8")
            return v.benchmark(p,refs,300,27)
        h = "name,carrier,mu_hop,mu_tlt,T_K\n"
        b = bench(h+"TES-ADT,hole,1,2,300\nBTBT,hole,2,3,180\nrubrene,hole,1,1,300\nother,hole,1,1,300\n")
        assert b["n"] == 1 and len(b["skipped"]) == 3 and b["rows"][0]["mu_exp"] == 1.2
        assert "CI95_log10" not in b["models"]["mu_hop"]
        h = "name,group,mu_exp,mu_hop,mu_tlt\n"
        s = h+"A,X,1,10,10\nB,X,1,100,100\nC,Y,1,1,1\nD,Z,1,1,1\nE,W,1,,1\n"
        b = bench(s)
        assert b["n"]==4 and b["families"]==3 and b["models"]["mu_hop"]["MAE_log10"]==.75
        assert b["paired"][0]["CI95_delta"] == [0,0]
        assert b["rows"][0]["mu_hop_held_log_error"]==1
        assert b["rows"][2]["mu_hop_held_log_error"]==-1
        assert b==bench(s)
        for line in ("A,X,1,0,1","A,X,1,nan,1","A,X,1,1,1\nA,Y,1,1,1"):
            reject(lambda:bench(h+line+"\n"))
        bench(h+"<sample>,X,1,1,1\n")
        prefix = Path(tmp)/"run"
        cmd = [sys.executable,"-m","mobility_tool","--lang","zh","validate-uq","--table",str(p),
               "--config","examples/mobility_config.json","--samples","100","--out",str(prefix)]
        subprocess.run(cmd,cwd=ROOT,check=True)
        page = prefix.with_suffix(".html").read_text(encoding="utf-8")
        assert "&lt;sample&gt;" in page and "<sample>" not in page and "参数传播" in page
        result = json.loads(prefix.with_suffix(".json").read_bytes())
        assert len(result["run"]["inputs"])==2 and (Path(tmp)/"run_catalog.csv").is_file()
        source = prefix.with_suffix(".json")
        original = source.read_bytes()
        proc = subprocess.run(cmd[:5]+["validate-uq","--config",str(source),"--out",str(prefix)],cwd=ROOT,capture_output=True)
        assert proc.returncode and source.read_bytes()==original


if __name__=="__main__":
    test_propagation()
    test_dataset()
    print("Validation and UQ OK")
