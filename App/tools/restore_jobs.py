"""Copy finished cluster jobs back into the export folders that Mobilis reads.

    python restore_jobs.py FLAT SRC

FLAT  flat folder with dimers/, conformers/ and job_map.csv (results copied back from the cluster)
SRC   folder that contains the export folders (e.g. E:\\MD\\mCP\\bulk_mCP_400)

dimers:     D###.log and D###.fchk -> <dimer folder>/pair_xxxxx/dimer_A|B|AB.log/.fchk
conformers: C###.log               -> <conformer folder>/conf_xxx/neutral|cation|anion.log
Files are copied, not moved. Missing jobs and jobs without normal termination are listed at the end.
"""
import csv
import os
import shutil
import sys

flat, src = sys.argv[1:3]
missing, failed, done = [], [], 0
for r in csv.DictReader(open(os.path.join(flat, "job_map.csv"), encoding="utf-8")):
    sdir = os.path.join(flat, r["folder"])
    ddir = os.path.join(src, *r["original_folder"].split("/"))
    os.makedirs(ddir, exist_ok=True)
    log = next((os.path.join(sdir, r["job"] + e) for e in (".log", ".out")
                if os.path.exists(os.path.join(sdir, r["job"] + e))), None)
    if log is None:
        missing.append(r["job"])
        continue
    if "Normal termination" not in open(log, errors="ignore").read()[-3000:]:
        failed.append(r["job"])
    shutil.copy2(log, os.path.join(ddir, r["original_name"] + ".log"))
    if r["folder"] == "dimers":
        fchk = os.path.join(sdir, r["job"] + ".fchk")
        if os.path.exists(fchk):
            shutil.copy2(fchk, os.path.join(ddir, r["original_name"] + ".fchk"))
        else:
            missing.append(r["job"] + ".fchk")
    done += 1
print(f"copied {done} jobs")
print("missing:", " ".join(missing) if missing else "none")
print("not terminated normally:", " ".join(failed) if failed else "none")
