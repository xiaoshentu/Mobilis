"""Scientific QC rules, GUI record compatibility and CLI integration."""
import hashlib
import json
from pathlib import Path
import subprocess
import sys
import tempfile

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
from mobility_tool.quality import Report, preflight, check_file, html_report
from test_all import EXAMPLE, generate_reorg_inputs, fake_log


def codes(q):
    return {x["code"] for x in q.data["findings"]}


def test_config():
    path = dict(vector=[4,0,0], J_meV=-10)
    cfg = dict(lambda_eV=.2, dimension=1, pathways=[path])
    assert preflight(cfg).data["status"] == "pass"
    for extra in (dict(temperature=0), dict(lambda_eV=float("nan")), dict(temperatures=[]),
                  dict(dimension=True), dict(rate="marcus-lz"), dict(pathways=[])):
        assert preflight({**cfg, **extra}).data["status"] == "error"
    for extra in (dict(vector=[0,0,0]), dict(count=1.5), dict(J_eV=.01), dict(vector=[1,2])):
        assert "INPUT" in codes(preflight(dict(cfg, pathways=[dict(path, **extra)])))
    assert "RANK" in codes(preflight(dict(cfg, dimension=2)))
    assert "THERMAL" in codes(preflight(dict(cfg, temperature=10)))
    assert "ZERO" in codes(preflight(dict(cfg, pathways=[dict(r=4,J_eV=0)])))
    for j, expected in ((.3,"CROSS"), (.75,"STRONG")):
        assert expected in codes(preflight(dict(lambda_eV=1, pathways=[dict(r=4,J_eV=j)])))
    assert preflight(dict(lambda_h=.1, pathways=[dict(r=4,Vh=10)])).data["status"] == "pass"


def test_records():
    def inspect(**kw):
        return Report("test").inspect(kw)
    assert inspect(mu_avg=1, mu_avg_err=.2).data["status"] == "pass"
    assert codes(inspect(mu_avg=1, mu_avg_err=.201)) == {"NOISY"}
    assert codes(inspect(mu_avg=1)) == {"NOERR"}
    assert "RESULT" in codes(inspect(mu_avg=1, mu_avg_err=-1))
    assert "DRIFT" in codes(inspect(mu_avg=1, mu_avg_err=.1, mu_field_cm2_Vs=-.01, mu_field_err=.1))
    assert "TENSOR" in codes(inspect(mu_avg=1, mu_tensor_cm2_Vs=[[1,0,0],[0,1,0],[0,0,-1]]))
    assert "GRAPH" in codes(inspect(mu_avg=1, missing_groups=[1]))
    assert "NETWORK" in codes(inspect(mu_inplane=1, components=2, n_eff_sites=100))
    assert "PROB" in codes(inspect(mobility_cm2_Vs=1, pathways=[dict(P=.2,count=2)]))
    assert "RESULT" in codes(inspect(mu_avg=1, mu_avg_err=.1, msd_t=[1,1], msd_A2=[1,2]))
    assert codes(inspect(carriers={"hole":[dict(mu_inplane=1, n_eff_sites=3,
           kmc=[dict(mu_inplane=2,mu_err=.1,unfinished=2,msd_A2=[1,0])])]})) == {"SITES","DISAGREE","STOP","MSD"}
    assert "YIELD" in codes(inspect(PLQY_total=1.2))
    assert codes(inspect(PLQY_total=.9,PLQY_prompt=.2,PLQY_delayed=.2,PLQY_phos=0,tau_s=0)) == {"BALANCE","LIFETIME"}
    assert "FAILED" in codes(inspect(energies_Ha={}, invalid_steps=["n"],results={}))
    assert "FORMAT" in codes(inspect(results=[]))
    q = inspect(two_J_over_lambda=2,warnings=["<sample>"])
    assert "STRONG" in codes(q) and "&lt;sample&gt;" in html_report(q.data,"zh")


def run(*args, fail=False):
    r = subprocess.run([sys.executable,"-m","mobility_tool","--lang","zh",*map(str,args)],
                       cwd=ROOT, capture_output=True, encoding="utf-8",errors="replace")
    assert (r.returncode != 0) == fail and "Traceback" not in r.stderr, (r.stdout,r.stderr)


def test_files():
    cfg = ROOT/"examples/mobility_config.json"
    with tempfile.TemporaryDirectory() as folder:
        p = Path(folder)
        run("qc",cfg,"--strict","--qc-out",p/"a",fail=True)
        out = p/"a.qc.json"
        record = json.loads(out.read_bytes())
        assert record["inputs"][0]["sha256"] == hashlib.sha256(cfg.read_bytes()).hexdigest()
        assert "建议复核" in (p/"a.qc.html").read_text(encoding="utf-8")
        before = out.read_bytes()
        run("qc",out,"--qc-out",p/"a",fail=True)
        assert before == out.read_bytes()
        run("mobility","--config",cfg,"--temp",0,"--qc-out",p/"a","--json",p/"mu.json",fail=True)
        assert json.loads(out.read_bytes())["status"] == "error" and not (p/"mu.json").exists()
        run("mobility","--config",cfg,"--temp",355,"--qc-out",p/"a","--json",p/"mu.json")
        record = json.loads(out.read_bytes())
        assert record["parameters"]["effective"][0]["temperature_K"] == 355
        assert len(record["findings"]) == 1 and "CROSS" in codes(check_file(p/"mu.json"))
        run("kmc","tests/data/pentacene_RT.cif","--lam",.2,"--walkers",100,"--steps",100,
            "--seed",12,"--json",p/"k.json","--qc-out",p/"a")
        assert json.loads(out.read_bytes())["metrics"]["actual_hops"] == 10000
        assert check_file(p/"k.json").data["status"] != "error"
        generate_reorg_inputs(EXAMPLE, folder)
        for state, energies in [("neutral",[-232.,-231.65,-231.99]),("cation",[-231.653,-231.996]),
                                ("anion",[-231.9935,-231.997])]:
            (p/("benzene_"+state+".log")).write_text(fake_log(energies))
        run("reorg-analyze",folder,"--qc-out",p/"a")
        assert len(json.loads(out.read_bytes())["inputs"]) >= 3


if __name__ == "__main__":
    for test in (test_config, test_records, test_files):
        test()
        print(test.__name__, "OK")
