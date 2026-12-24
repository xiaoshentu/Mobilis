"""Generate the server panel from bundled structures, from the source tree."""
import csv
import hashlib
import json
from pathlib import Path
import sys
from collections import Counter

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
sys.path.insert(0,str(ROOT))
from mobility_tool.crystal import read_cif, find_molecules, find_dimers, export_dimers
from mobility_tool.transfer_integral import generate_ti_inputs
from mobility_tool.adf import generate_adf_inputs
from mobility_tool.workflow import collect_group_couplings

PANEL = [
 ("01_naphthalene","naphthalene_benchmark.cif","295(2)"),
 ("02_anthracene","anthracene_COD5000168.cif",""),
 ("03_phenanthrene","phenanthrene.cif",""),
 ("04_perylene","perylene.cif",""),
 ("05_pentacene_RT","pentacene_RT.cif","RT"),
 ("06_pentacene_90K","pentacene_90K.cif","90"),
 ("07_rubrene","rubrene_QQQCIG09.cif",""),
 ("08_pyrazinacene","pyrazinacene_790009_blanklines.cif","160(2)"),
 ("09_TAPy_CF2CF3","TAPy_CF2CF3_938130.cif","100(2)"),
 ("10_Alq3_beta","Alq3_beta_ja993608k.cif","293(2)"),
]


def write(path, rows):
    with path.open("w",newline="",encoding="utf-8-sig") as f:
        w = csv.DictWriter(f,fieldnames=list(rows[0]))
        w.writeheader()
        w.writerows(rows)


def build(out):
    out.mkdir(parents=True, exist_ok=False)
    jobs, structures = [], []
    for label,file,T in PANEL:
        p = ROOT/"tests/data"/file
        if not p.exists():
            p = ROOT/"examples/test_run/benchmark/1 structure"/file
        crystal = read_cif(p)
        mols = find_molecules(crystal)
        comp = Counter(mols[0]["symbols"])
        assert all(Counter(m["symbols"]) == comp for m in mols)
        result = find_dimers(crystal,mols,ref=0,cutoff=4.)
        folder = out/label
        files = export_dimers(result,folder)
        n = len(result["atoms_a"])
        formula = "".join(k+str(v) for k,v in sorted(comp.items()))
        structures.append(dict(id=label, formula=formula, T_label_K=T, Z=len(mols), groups=len(files),
                               source=str(p.relative_to(ROOT)),sha256=hashlib.sha256(p.read_bytes()).hexdigest()))
        eht, errors = collect_group_couplings(folder,"eht")
        if errors:
            print(errors)
        for g,xyz in zip(result["groups"],files):
            i = g["id"]
            name = xyz.stem
            job = folder/name
            ga, ad = job/"gaussian", job/"adf"
            generate_ti_inputs(ga, xyz, n, name=name)
            generate_adf_inputs(ad, xyz, n, name=name, style="ams")
            script = ad/f"run_{name}_adf.sh"
            script.write_text(script.read_text().replace(ad.resolve().as_posix()+"/","").replace(" --delete-old-results",""))
            meta = ad/f"{name}_adf_job.json"
            meta.write_text(meta.read_text().replace(ad.resolve().as_posix()+"/",""))
            d = g["members"][0]
            jobs.append(dict(id=len(jobs)+1,folder=f"{label}/{name}",nA=n,multiplicity=len(g["members"]),
                             d_min_A=round(d["d_min"],5),centroid_A=round(d["r_centroid"],5),
                             EHT_h_meV=eht.get(i,{}).get("hole"),EHT_e_meV=eht.get(i,{}).get("electron"),
                             xyz_sha256=hashlib.sha256(xyz.read_bytes()).hexdigest()))
        print(label, len(files),flush=True)
    write(out/"structures.csv",structures)
    write(out/"jobs.csv",jobs)
    (out/"jobs.txt").write_text("".join(r["folder"]+"\n" for r in jobs))
    for f in ("run.sh","collect.py","README_zh.md"):
        (out/f).write_bytes((HERE/f).read_bytes())
    print(len(jobs))


if __name__=="__main__":
    build(Path(sys.argv[1]).resolve())
