# -*- coding: utf-8 -*-
"""cif-substitute (v2.6): isostructural substitution in a measured crystal, for predicting new molecules of a series."""
import json
import os
from pathlib import Path

import numpy as np

from .i18n import tr_cli as _t

T_MOL = "{n} molecule(s) in the cell, reference molecule {r}: {f} ({a} atoms)"
T_CUTS_HEAD = "\nside groups that can be cut (A–B: A stays, B and everything beyond it are replaced):"
T_CUT_ROW = "  {a:>4d}-{b:<4d} {ea}–{eb}  removed {f:<12s} {h:3d} heavy atoms{core}"
T_CORE = "  (on the largest ring system)"
T_AUTO = "  --cut auto takes: {c}"
T_HPOS = "  hydrogen positions ({n}; --cut A-H puts the new group there): {c}"
T_NONE = "  none found (no acyclic bond with a smaller side)"
T_GROUPS = "groups for --group:"
T_SAVED = "\nsummary: {j}, {c}"
T_TABLE_HEAD = "\n{g:<12s} {f:<12s} {v:>8s} {d:>8s} {e:>10s} {q:>7s}  {c}"
T_TABLE_ROW = "{g:<12s} {f:<12s} {v:>+7.1f}% {d:8.3f} {e:10.1f} {q:7.2f}  {c}"
T_NEXT = ("\nnext: the structure keeps the packing of the parent (assumption). Transfer integrals and mobility as for a "
          "measured crystal, e.g.\n  crystal {cif} --outdir dimers_{g}\nCompare with the parent computed the same way; "
          "treat groups with confidence 'low' as qualitative.")
T_NEED_GROUP = "give --group (or --list to see the side groups, --groups for the group names)"


def _parse_cuts(s):
    if not s or s.strip().lower() == "auto":
        return "auto"
    out = []
    for part in s.replace(";", ",").split(","):
        part = part.strip()
        if not part:
            continue
        a, b = part.replace(":", "-").split("-")
        out.append((int(a) - 1, int(b) - 1))
    return out


def cmd_cif_substitute(a):
    from . import cifsubst as CS
    from .crystal import find_molecules, read_cif
    if a.groups:
        print(_t(T_GROUPS))
        for g in CS.group_names():
            print("  " + g)
        return
    crys = read_cif(a.cif)
    for w in crys.get("warnings", []):
        print(f"  [警告] {w}")
    mols = find_molecules(crys)
    r0 = a.ref - 1
    sym, X = mols[r0]["symbols"], np.asarray(mols[r0]["cart"])
    print(_t(T_MOL).format(n=len(mols), r=a.ref, f=CS.formula(sym), a=len(sym)))
    if a.list:
        cands = CS.candidate_cuts(sym, X)
        print(_t(T_CUTS_HEAD))
        nb = CS.bond_graph(sym, X)
        if not cands:
            print(_t(T_NONE))
        for A, B, n, h, core in cands:
            side = CS._side(nb, A, B)
            print(_t(T_CUT_ROW).format(a=A + 1, b=B + 1, ea=sym[A], eb=sym[B], f=CS.formula([sym[k] for k in side]),
                                       h=h, core=_t(T_CORE) if core else ""))
        hs = [(A, B) for A in range(len(sym)) for B in sorted(nb[A]) if sym[B] == "H" and sym[A] != "H"]
        if hs:
            print(_t(T_HPOS).format(n=len(hs), c=", ".join(f"{p + 1}-{q + 1}" for p, q in hs)))
        auto = CS.auto_cuts(sym, X)
        if auto:
            print(_t(T_AUTO).format(c=", ".join(f"{p + 1}-{q + 1}" for p, q in auto)))
        print("\n" + _t(T_GROUPS))
        for g in CS.group_names():
            print("  " + g)
        return
    if not a.group:
        raise SystemExit(_t(T_NEED_GROUP))
    groups = [g.strip() for g in a.group.split(",") if g.strip()]
    out = a.out or (Path(a.cif).stem + "_subst")
    rep = CS.run(a.cif, _parse_cuts(a.cut), groups, ref=a.ref, outdir=out, name=a.name, n_random=a.seeds,
                 n_relax=a.relax_seeds, keep=a.keep, maxiter=a.max_iter, relax_cell=not a.fixed_cell,
                 angles=not a.no_angles, baseline=not a.no_baseline, log=print)
    stem = a.name or Path(a.cif).stem
    jpath = Path(out) / f"{stem}_cifsubst.json"
    cpath = Path(out) / f"{stem}_cifsubst.csv"
    jpath.write_text(json.dumps(rep, indent=1, default=float, ensure_ascii=False), encoding="utf-8")
    CS.summary_csv(rep, cpath)
    print(_t(T_TABLE_HEAD).format(g="group", f="formula", v="ΔV", d="ρ g/cm³", e="E_latt", q="contact",
                                  c="confidence"))
    for r in rep["results"]:
        print(_t(T_TABLE_ROW).format(g=r["group"], f=r["formula"], v=r["dV_pct"], d=r["density"], e=r["E_latt"],
                                     q=r["contact_ratio"], c=CS.conf_label(r["confidence"])))
    print(_t(T_SAVED).format(j=jpath, c=cpath))
    if rep["results"]:
        r = rep["results"][0]
        print(_t(T_NEXT).format(cif=os.path.relpath(r["cif"]), g=Path(r["cif"]).stem))


def add_parsers(sub):
    p = sub.add_parser("cif-substitute", help="Isostructural substitution: replace side groups of a measured crystal "
                       "by new groups (alkyl, branched alkyl, phenyl, cyclohexyl, phenylalkyl … or an xyz fragment), "
                       "conformer search and relaxation of the groups, the molecule and the cell with a van der Waals "
                       "force field, baseline correction from the parent; structures of not-yet-made molecules of a "
                       "series for transfer integrals and mobility")
    p.add_argument("cif", help="CIF of the measured parent crystal")
    p.add_argument("--ref", type=int, default=1, help="reference molecule (from 1); its symmetry copies are changed "
                   "the same way")
    p.add_argument("--list", action="store_true", help="list the atoms and side groups that can be cut, then stop")
    p.add_argument("--groups", action="store_true", help="list the group names, then stop")
    p.add_argument("--cut", default="auto", help="bonds A-B to cut (atom numbers of the reference molecule, from "
                   "--list; comma list), or auto = side groups on the largest ring system")
    p.add_argument("--group", default="", help="new group(s), comma list: Cn, sec:a,b, br:a,b, tBu, Ph, PhCn, Cy6, "
                   "ChxCn, 4-Hep, 2EH … or a .xyz fragment with a dummy atom X; one structure per group")
    p.add_argument("--out", default="", help="output folder (default <cif>_subst)")
    p.add_argument("--name", default="", help="stem of the output files (default: CIF name)")
    p.add_argument("--seeds", type=int, default=40, help="random conformers of the group tried (plus a 30° grid)")
    p.add_argument("--relax-seeds", type=int, default=6, help="best seeds relaxed in the fixed cell")
    p.add_argument("--keep", type=int, default=3, help="conformers relaxed with the cell; alternatives within "
                   "1 kcal/mol are written too")
    p.add_argument("--max-iter", type=int, default=200, help="steps per relaxation")
    p.add_argument("--fixed-cell", action="store_true", help="keep the parent cell (only the groups and the "
                   "molecule move)")
    p.add_argument("--no-angles", action="store_true", help="relax only the cell lengths")
    p.add_argument("--no-baseline", action="store_true", help="do not remove the force-field cell error found on "
                   "the parent")
    p.set_defaults(func=cmd_cif_substitute)
