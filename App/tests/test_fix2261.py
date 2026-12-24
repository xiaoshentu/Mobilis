"""v2.26.1: the merged workbench and the material database agree on the EHT scale, old projects and lost queue jobs."""
import os
import subprocess
import sys
import tempfile
import time
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
from mobility_tool import farm, vault as v, workbench as w  # noqa: E402

FILES = {"cif": ROOT / "examples" / "pentacene.cif"}
PAR = dict(lh="0.10", le="0.15", steps="50", walkers="10")


def drop_scale(root):
    """The files as versions 2.24.1 and 2.26.0 wrote them: no EHT scale."""
    d = w.read(root / "work.json")
    d["params"].pop("scale")
    w.write(root / "work.json", d)
    w.write(root / "History" / (d["revision"] + ".json"), d)
    return d


def main(home):
    db = home / "materials.db"
    new = home / "new"
    w.save(new, "crystal", FILES, PAR, ["diagnose", "kmc"], source="test values")
    r = w.run(new)
    assert r["status"] == "done", r
    assert set(v.archive(db, new, "Bench").values()) == {"added"}

    old = home / "old"
    w.save(old, "crystal", FILES, PAR, ["diagnose", "kmc"], source="test values")
    d = drop_scale(old)
    # a run recorded before the scale existed: its stage keys were computed without it
    r1 = w.run(old)
    assert r1["status"] == "done", r1
    q = old / "Runs" / r1["id"] / "run.json"
    rec = w.read(q)
    keys = {}
    for n in d["nodes"]:
        item = rec["stages"][n]
        parents = {k: [keys[k], rec["stages"][k]["products"]] for k in w.GRAPH["crystal"][n]}
        keys[n] = item["key"] = w.signature(n, d, parents, rec["preflight"], rec["version"])
    w.write(q, rec)
    r2 = w.run(old, True)            # a run by this version, project file still without the scale
    got = v.archive(db, old, "Legacy")
    assert got == {r1["id"]: "added", r2["id"]: "added"}, got
    with v.connect(db) as c:
        bench, legacy = v.get(c, r["id"]), v.get(c, r2["id"])
    a, b = bench["assessment"], legacy["assessment"]
    assert 4 < a["metrics"]["μ_avg"][0] / b["metrics"]["μ_avg"][0] < 7, (a, b)
    assert any("Unscaled EHT" in s for s in b["issues"]) and not any("Unscaled EHT" in s for s in a["issues"])
    v.restore(db, r2["id"], home / "again")
    assert w.load(home / "again")["params"]["scale"] == "1"
    r3 = w.run(home / "again")
    kmc = w.read(home / "again" / r3["stages"]["kmc"]["path"] / "kmc.json")
    assert kmc["mu_avg"] == b["metrics"]["μ_avg"][0]
    print("PASS EHT scale in archives: calibrated, old projects, restore")

    env = dict(os.environ, PYTHONPATH=str(ROOT))
    subprocess.run([sys.executable, "-m", "mobility_tool", "project", "workspace", str(new), "--set", "T=310"],
                   check=True, env=env, stdout=subprocess.DEVNULL)
    d = w.load(new)
    assert d["source"] == "test values" and d["params"]["T"] == "310" and d["params"]["scale"] == "bench"
    print("PASS changing one setting keeps the source note and the scale")

    queue = home / "queue"
    job = Path(farm.submit(new, queue))
    q = w.read(job / "queue.json")
    (job / "Claim").mkdir()
    w.write(job / "queue.json", dict(q, status="running", node="gone"))
    w.write(queue / "Nodes" / "gone.json", dict(node="gone", job=job.name, status="busy", seen=time.time() - 300))
    assert farm.release(queue) == [job.name]
    assert farm.worker(queue, 1, True) and w.read(job / "queue.json")["status"] == "done"
    assert set(v.archive(db, job, "Released").values()) == {"added"}
    print("PASS lost job released, run and archived")


if __name__ == "__main__":
    with tempfile.TemporaryDirectory() as tmp:
        main(Path(tmp))
