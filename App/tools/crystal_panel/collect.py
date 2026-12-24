"""Run with Mobilis installed. Missing or failed results remain blank."""
from pathlib import Path
import csv
import math
import zipfile

from mobility_tool import __version__
from mobility_tool.adf import read_adf_transfer_integrals
from mobility_tool.transfer_integral import calc_transfer_integrals

root = Path(__file__).resolve().parent
with (root/"jobs.csv").open(encoding="utf-8-sig") as f:
    rows = list(csv.DictReader(f))
for row in rows:
    base = root/row["folder"]
    g = base.name
    for engine in ("gaussian","adf"):
        p = base/engine
        state = engine+"_status"
        row[state] = "incomplete" if (p/"run.log").exists() else "pending"
        row[engine+"_note"] = ""
        for key in ("h","e"):
            row[f"{engine}_{key}_meV"] = ""
        if not (p/"DONE").exists():
            continue
        try:
            if engine == "gaussian":
                d = calc_transfer_integrals(*(p/f"{g}_{s}.fchk" for s in ("A","B","AB")))
                pair = [d["results"][s]["J_eff_meV"] for s in ("HOMO","LUMO")]
                row[engine+"_note"] = " | ".join(map(str,d.get("warnings",[])))
            else:
                d = read_adf_transfer_integrals(p/f"{g}_full.results/adf.rkf")
                pair = [d[k]["V_meV"] for k in ("hole","electron")]
            if not all(math.isfinite(x) for x in pair):
                raise ValueError("nonfinite coupling")
            row[engine+"_h_meV"],row[engine+"_e_meV"] = pair
            row[state] = "review" if row[engine+"_note"] else "parsed"
        except Exception as exc:
            row[state] = "error"
            row[engine+"_note"] = str(exc)
    for k in ("h","e"):
        a,b = (row[e+"_"+k+"_meV"] for e in ("gaussian","adf"))
        row["abs_gap_"+k+"_meV"] = abs(abs(a)-abs(b)) if "" not in (a,b) else ""
with (root/"couplings.csv").open("w",newline="",encoding="utf-8-sig") as f:
    writer = csv.DictWriter(f,fieldnames=list(rows[0]))
    writer.writeheader()
    writer.writerows(rows)
with zipfile.ZipFile(root/"return_panel.zip","w",zipfile.ZIP_DEFLATED) as z:
    for name in ("couplings.csv","structures.csv","jobs.csv","versions.txt"):
        if (root/name).is_file():
            z.write(root/name,name)
    z.writestr("mobilis_version.txt",__version__)
print("return_panel.zip", sum(r["abs_gap_h_meV"] != "" for r in rows), "/",len(rows))
