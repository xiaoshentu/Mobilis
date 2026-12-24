"""Copy the Gaussian inputs written by film-couplings --export-dimers and site-conf --export into one flat folder
for the cluster: dimers/D###.gjf and conformers/C###.gjf, each with its own %chk name, LF line endings.

    python flat_jobs.py SRC OUT DIMERS CONF [--xqc] [--unfinished]

SRC     folder that contains the two export folders (e.g. E:\\MD\\mCP\\bulk_mCP_400)
OUT     new folder for the cluster (e.g. E:\\MD\\mCP\\mCP_gaussian_flat)
DIMERS  name of the dimer export folder inside SRC (e.g. mcp_dimers); - for none
CONF    name of the conformer export folder inside SRC (e.g. mcp_conf)
--xqc   add scf=xqc to the route of every conformer job (molecules with near-degenerate frontier orbitals, whose ion
        SCF oscillates; xqc changes nothing when the ordinary SCF converges). An scf= option already in the route is
        kept and xqc is added to it, e.g. scf=tight -> scf=(tight,xqc). Dimer jobs are not changed.
--unfinished  only jobs without a normally terminated .log / .out next to the .gjf (e.g. the new frames of
        site-conf --extend-frames); the job numbers continue to count all jobs, so they stay unique.

Writes OUT/job_map.csv (job, folder, original_folder, original_name); restore_jobs.py uses it to copy the results back.
"""
import argparse
import csv
import os
import re

SCF = re.compile(r"(?i)\bscf\s*=\s*(\([^)]*\)|[^\s/]+)")


def add_xqc(text):
    """Add xqc to the route section (from the first line starting with # to the next blank line)."""
    lines = text.split("\n")
    start = next((i for i, l in enumerate(lines) if l.lstrip().startswith("#")), None)
    if start is None:
        raise SystemExit("no route line (#...) found")
    end = start
    while end + 1 < len(lines) and lines[end + 1].strip():
        end += 1
    route = " ".join(l.strip() for l in lines[start:end + 1])
    if re.search(r"(?i)\bxqc\b", route):
        return text, False
    for i in range(start, end + 1):
        m = SCF.search(lines[i])
        if m:
            opts = m.group(1).strip("()")
            lines[i] = lines[i][:m.start()] + f"scf=({opts},xqc)" + lines[i][m.end():]
            return "\n".join(lines), True
    lines[end] = lines[end].rstrip() + " scf=xqc"
    return "\n".join(lines), True


def main():
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("src")
    ap.add_argument("out")
    ap.add_argument("dimers")
    ap.add_argument("conf")
    ap.add_argument("--xqc", action="store_true", help="add scf=xqc to the conformer jobs")
    ap.add_argument("--unfinished", action="store_true", help="only jobs that have not terminated normally")
    a = ap.parse_args()
    rows, nx = [], 0

    def finished(path):
        stem = os.path.splitext(path)[0]
        for ext in (".log", ".out"):
            if os.path.exists(stem + ext) and "Normal termination" in open(stem + ext, errors="ignore").read()[-3000:]:
                return True
        return False

    def put(folder, prefix, n, orig_dir, orig_name, path, xqc=False):
        nonlocal nx
        if a.unfinished and finished(path):
            return
        tag = f"{prefix}{n:03d}"
        t = open(path, newline="").read().replace("\r\n", "\n")
        t = re.sub(r"(?im)^%chk=.*$", f"%chk={tag}.chk", t, count=1)
        if xqc:
            t, changed = add_xqc(t)
            nx += changed
        open(os.path.join(a.out, folder, f"{tag}.gjf"), "w", newline="\n").write(t)
        rows.append([tag, folder, orig_dir, orig_name])

    for sub in ("dimers", "conformers"):
        os.makedirs(os.path.join(a.out, sub), exist_ok=True)
    n = 0
    for p in ([] if a.dimers == "-" else sorted(os.listdir(os.path.join(a.src, a.dimers)))):
        if p.startswith("pair_"):
            for s in ("dimer_A", "dimer_B", "dimer_AB"):
                n += 1
                put("dimers", "D", n, f"{a.dimers}/{p}", s, os.path.join(a.src, a.dimers, p, s + ".gjf"))
    nd = n
    n = 0
    for p in sorted(os.listdir(os.path.join(a.src, a.conf))):
        if p.startswith("conf_"):
            for s in ("neutral", "cation", "anion"):
                f = os.path.join(a.src, a.conf, p, s + ".gjf")
                if os.path.exists(f):
                    n += 1
                    put("conformers", "C", n, f"{a.conf}/{p}", s, f, xqc=a.xqc)
    with open(os.path.join(a.out, "job_map.csv"), "w", newline="", encoding="utf-8") as fh:
        w = csv.writer(fh)
        w.writerow(["job", "folder", "original_folder", "original_name"])
        w.writerows(rows)
    nd_w = sum(r[1] == "dimers" for r in rows)
    nc_w = sum(r[1] == "conformers" for r in rows)
    print(f"{nd_w} dimer jobs, {nc_w} conformer jobs written to {a.out}"
          + (f" (finished jobs skipped: {nd + n - nd_w - nc_w})" if a.unfinished else ""))
    if a.xqc:
        print(f"scf=xqc added to {nx} conformer jobs")


if __name__ == "__main__":
    main()
