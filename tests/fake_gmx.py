"""Stand-in for gmx in the film-run test: grompp checks its inputs, mdrun lets the new molecules land on the film
(no physics), trjconv copies the final structure."""
import os
import shutil
import sys

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
from mobility_tool import film as FM  # noqa: E402


def arg(flag, args):
    return args[args.index(flag) + 1]


def main_mdrun(args):
    """bulk stages: the output is the input structure with thermal velocities (no physics)."""
    tag = arg("-deffnm", args)
    src = open(f"{tag}.tpr").read().splitlines()[1]
    st = FM.read_state(src)
    st["V"] = np.random.default_rng(1).normal(0, 0.3, st["V"].shape)
    FM.write_state(f"{tag}.gro", st)
    open(f"{tag}.edr", "w").write("edr")
    open(f"{tag}.cpt", "w").write("cpt")


def main():
    args = sys.argv[1:]
    cmd = args[0]
    if cmd == "grompp":
        for f in ("-f", "-c", "-p", "-n", "-t"):
            if f in args:
                assert os.path.exists(arg(f, args)), arg(f, args)
        top = open(arg("-p", args)).read()
        st = FM.read_state(arg("-c", args))
        n = sum(int(ln.split()[1]) for ln in top.split("[ molecules ]")[1].splitlines() if ln.split())
        assert n == len(FM.molecules_of(st)), (n, len(FM.molecules_of(st)))
        open(arg("-o", args), "w").write("tpr\n" + os.path.abspath(arg("-c", args)))
    elif cmd == "mdrun" and os.environ.get("FAKE_GMX_DD"):
        # domain decomposition fails unless -ntmpi ≤ FAKE_GMX_DD
        ok = "-ntmpi" in args and int(arg("-ntmpi", args)) <= int(os.environ["FAKE_GMX_DD"])
        if not ok:
            print("Fatal error:\nThere is no domain decomposition for 32 ranks that is compatible with the\n"
                  "given box and a minimum cell size of 0.8025 nm")
            sys.exit(1)
        os.environ.pop("FAKE_GMX_DD")
        return main()
    elif cmd == "mdrun" and not (arg("-deffnm", args).startswith("cyc") or arg("-deffnm", args) == "final"):
        main_mdrun(args)
    elif cmd == "energy":
        terms = [t.strip().lower() for t in sys.stdin.read().split("\n") if t.strip()]
        edr = arg("-f", args)
        n = 100
        if edr.startswith("anneal"):
            T = np.linspace(600, 300, n)
            cols = {"temperature": T, "density": 900 + (600 - T) * 0.5}
        else:
            cols = {"temperature": np.full(n, 300.0), "density": 1050 + 2 * np.sin(np.arange(n))}
        with open(arg("-o", args), "w") as fh:
            fh.write("# fake gmx energy\n@    title \"energy\"\n")
            for k, t in enumerate(terms):
                fh.write(f'@ s{k} legend "{t.capitalize()}"\n')
            for i in range(n):
                fh.write(f"{i * 10.0:10.3f}" + "".join(f"{cols[t][i]:12.4f}" for t in terms) + "\n")
    elif cmd == "mdrun":
        tag = arg("-deffnm", args)
        src = f"{tag}_in.gro" if os.path.exists(f"{tag}_in.gro") else "film_deposited.gro"
        st = FM.read_state(src)
        mols = FM.molecules_of(st)
        zsub = max(st["X"][idx, 2].max() for rn, idx in mols if rn == "SUB")
        floor = zsub + 3.4
        for rn, idx in mols:
            if rn == "SUB":
                continue
            lo = st["X"][idx, 2].min()
            if lo > floor + 4.0:                      # a new molecule: drop it onto the film
                st["X"][idx, 2] -= lo - floor
            floor = max(floor, st["X"][idx, 2].max() - 2.0)
        st["V"][:] = 0.0
        if os.environ.get("FAKE_GMX_BOUNCE") == tag:              # the last molecule bounces off the film
            idx = [i for rn, i in mols if rn != "SUB"][-1]
            st["X"][idx, 2] += 60.0
            st["V"][idx, 2] = 0.5
        # like mdrun: residue names in the output come from the topology ([ atoms ] of each itp), not from the gro
        if os.path.exists("topol.top"):
            top = open("topol.top").read()
            res = {}
            for inc in [ln.split('"')[1] for ln in top.splitlines() if ln.startswith("#include")]:
                t = FM.read_itp(inc)
                rn = [x.split()[3] for x in FM._atom_lines(t["text"])]
                res[t["name"]] = rn
            k = 0
            for ln in top.split("[ molecules ]")[1].splitlines():
                if not ln.split():
                    continue
                mt, cnt = ln.split()[0], int(ln.split()[1])
                if mt == "SUB":
                    k += cnt * len(res.get("SUB", [])) if "SUB" in res else cnt
                    continue
                for _ in range(cnt):
                    for r in res[mt]:
                        st["resname"][k] = r[:5]
                        k += 1
        FM.write_state(f"{tag}.gro", st)
        if tag == "final":
            open("final.xtc", "w").write("")
    elif cmd == "trjconv":
        shutil.copy("final.gro", arg("-o", args))
    else:
        sys.exit(1)


if __name__ == "__main__":
    main()
