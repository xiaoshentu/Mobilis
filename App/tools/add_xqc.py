"""Add scf=xqc to the Gaussian jobs of an export folder that have not terminated normally.

    python add_xqc.py FOLDER [--all]

FOLDER  export folder of site-conf or film-couplings (e.g. E:\\MD\\mCP\\bulk_mCP_400\\mcp_conf); all .gjf below it
--all   change every job, also the finished ones (before the first run)

For jobs run in place with run_all_conf.bat / run_all_dimers.bat: the batch files skip finished jobs, so after this
script they recompute only the failed ones. An existing scf=(...) option is merged (scf=(tight,xqc)); the line
endings of each file are kept. Jobs are found by their .log or .out next to the .gjf.
"""
import argparse
import os
import re

SCF = re.compile(r"(?i)\bscf\s*=\s*(\([^)]*\)|[^\s]+)")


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


def finished(gjf):
    stem = os.path.splitext(gjf)[0]
    for ext in (".log", ".out"):
        p = stem + ext
        if os.path.exists(p) and "Normal termination" in open(p, errors="ignore").read()[-3000:]:
            return True
    return False


def main():
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("folder")
    ap.add_argument("--all", action="store_true", help="change every job, also the finished ones")
    a = ap.parse_args()
    changed, skipped, done = [], 0, 0
    for root, _, files in os.walk(a.folder):
        for f in sorted(files):
            if not f.lower().endswith(".gjf"):
                continue
            p = os.path.join(root, f)
            if not a.all and finished(p):
                done += 1
                continue
            raw = open(p, "rb").read().decode("utf-8", errors="replace")
            crlf = "\r\n" in raw
            new, ok = add_xqc(raw.replace("\r\n", "\n"))
            if not ok:
                skipped += 1
                continue
            if crlf:
                new = new.replace("\n", "\r\n")
            with open(p, "wb") as fh:
                fh.write(new.encode("utf-8"))
            changed.append(os.path.relpath(p, a.folder))
    print(f"finished jobs left unchanged: {done}; scf=xqc added to {len(changed)} jobs; already with xqc: {skipped}")
    for c in changed:
        print("  " + c)


if __name__ == "__main__":
    main()
