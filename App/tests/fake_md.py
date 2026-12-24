"""Stand-in for gmx with a speed that depends on the thread count. FAKE_SPEED: {"threads": steps per second}, or
"run:threads" for the real run only (the speed test then sees the other value). FAKE_SHIFT: {"stage": ranks}, a run
of this stage with more ranks fails after 300 steps, as GROMACS does when the box shrinks quickly."""
import json
import os
import re
import sys
import time


def main():
    a = sys.argv[1:]
    get = lambda k, d=None: a[a.index(k) + 1] if k in a else d  # noqa: E731
    if a[0] == "--version":
        print("GROMACS version:    2024.1")
        return
    if a[0] == "grompp":
        n = re.search(r"nsteps\s*=\s*(\d+)", open(get("-f")).read()).group(1)
        open(get("-o"), "w").write(n)
        return
    if a[0] != "mdrun":
        sys.exit(1)
    tag, nt = get("-deffnm"), get("-nt")
    total = int(open(get("-s", tag + ".tpr")).read())
    table = json.loads(os.environ["FAKE_SPEED"])
    test = "-noconfout" in a
    v = table.get(("" if test else "run:") + nt, table.get(nt, 1000.0))
    first = int(open(get("-cpi")).read()) if "-cpi" in a else 0
    shift = json.loads(os.environ.get("FAKE_SHIFT", "{}")).get(tag)
    if shift and not test and int(get("-ntmpi", nt)) > shift:
        open(tag + ".cpt", "w").write("300")
        sys.stderr.write("\nFatal error:\nstep 9950: The domain decomposition grid has shifted too much in the\n"
                         "Y-direction around cell 1 4 0. This should not have happened. Running with\n"
                         "fewer ranks might avoid this issue.\n\nFor more information see the manual\n")
        sys.stderr.flush()
        time.sleep(float(os.environ.get("FAKE_HANG", 0)))
        sys.exit(1)
    open(tag + ".log", "a").write(f"start {first} nt {nt}\n")
    t0, said = time.time(), first
    while True:
        s = min(total, first + int(v * (time.time() - t0)))
        if s // 100 > said // 100:
            said = s
            sys.stderr.write(f"\rstep {s // 100 * 100}, remaining wall clock time:     1 s          ")
            sys.stderr.flush()
            open(tag + ".cpt", "w").write(str(s))
        if s >= total:
            break
        time.sleep(0.02)
    if not test:
        open(tag + ".gro", "w").write("x")


main()
