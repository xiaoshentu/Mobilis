# -*- coding: utf-8 -*-
"""Adiabatic excitation energies from vertical calculations at several geometries (for double hybrids, whose
excited-state geometries cannot be optimized at the same level).

At every geometry g (the S0, S1 and T1 minima, usually optimized with a hybrid functional) one single point gives
the ground-state total energy E0(g) and the vertical excitation energies ω_X(g) (double hybrid TDA with the (D)
correction, or any other method). The energy of state X at g above the S0 minimum is

    E_X(g) = [E0(g) − E0(S0 min)] + ω_X(g).

Definition B (the default): the adiabatic energy of X is the lowest of E_X(S1 geometry) and E_X(T1 geometry),
    E_ad(X) = min_{g ∈ {S1, T1}} E_X(g),
which is robust when the hybrid-level S1 and T1 minima are not exactly the minima of the higher-level surfaces (the
lower of the two is the better upper bound) and when S1 and T1 swap order (inverted gaps). The values at all three
geometries are reported in brackets for comparison (the S0 value is the vertical absorption energy). Definition A
takes E_X at the own minimum of X (S1 at the S1 geometry, T1 at the T1 geometry).

Zero-point energies (optional): with the Hessians of S0, S1 and T1, E_00(X) = E_ad(X) + ZPE(X) − ZPE(S0); for the
higher triplets the ZPE of T1 is used. E_00 is what is compared with the onset / 0–0 band of measured spectra. The
rate calculations (tadf, tvcf) need the electronic adiabatic energies (the vibrational zero point is part of the
correlation function), so energies.json keeps E_S1, E_T1 … electronic unless --write-zpe is chosen.
"""
import re

from .orcaio import HARTREE_EV, read_excited


def read_point(path):
    """{"E0_Eh", "S": [eV], "T": [eV], "source", "corrected", "warnings"} from an ORCA output (TDA/TD-DFT, double
    hybrid with (D)), a Gaussian TD output, or a table with lines 'E0 -1234.5678' (Eh), 'S1 2.84', 'T1 2.61'."""
    text = open(path, encoding="utf-8", errors="ignore").read()
    if "O   R   C   A" in text[:20000] or re.search(r"STATE\s+\d+:\s+E=", text):
        r = read_excited(path)
        src = "double-hybrid" if r["corrected"] else ("TDA" if r["S"] or r["T"] else "?")
        return {"E0_Eh": r["E0_Eh"], "S": r["E_S"], "T": r["E_T"], "source": src, "corrected": r["corrected"],
                "warnings": r["warnings"], "path": str(path)}
    if "Excited State" in text and ("Gaussian" in text[:20000] or "Entering Link" in text):
        from .hlenergy import read_states
        from .orcaio import ground_energy
        st = read_states(path)
        return {"E0_Eh": ground_energy(path, text), "S": st["S"], "T": st["T"], "source": "TD-DFT",
                "corrected": False, "warnings": [], "path": str(path)}
    out = {"E0_Eh": None, "S": {}, "T": {}}
    for line in text.splitlines():
        p = [x for x in re.split(r"[,\s;\t=:]+", line.strip()) if x]
        if len(p) < 2:
            continue
        try:
            v = float(p[1])
        except ValueError:
            continue
        if p[0].upper() in ("E0", "E(S0)", "ES0", "GS", "GROUND"):
            out["E0_Eh"] = v
        m = re.fullmatch(r"([STst])(\d+)", p[0])
        if m and int(m.group(2)) > 0:
            out[m.group(1).upper()][int(m.group(2))] = v
    if out["E0_Eh"] is None:
        raise ValueError(f"{path}: no ground-state energy (table line 'E0 <Eh>') and no ORCA / Gaussian output")
    return {"E0_Eh": out["E0_Eh"], "S": [out["S"][k] for k in sorted(out["S"])],
            "T": [out["T"][k] for k in sorted(out["T"])], "source": "table", "corrected": None, "warnings": [],
            "path": str(path)}


def combine(points, n_triplets=3, definition="B", zpe=None):
    """points: {"S0": point, "S1": point, "T1": point} (read_point results; S0 is required, at least one of S1/T1).
    zpe: optional {"S0": eV, "S1": eV, "T1": eV}. Returns the energies (eV above the S0 minimum) and the table of
    E_X(g) at every geometry."""
    if "S0" not in points or points["S0"]["E0_Eh"] is None:
        raise ValueError("the single point at the S0 geometry (with its ground-state energy) is required")
    geoms = [g for g in ("S0", "S1", "T1") if g in points]
    if not any(g in points for g in ("S1", "T1")):
        raise ValueError("give the single point at the S1 and/or T1 geometry")
    e00 = points["S0"]["E0_Eh"]
    table = {}
    for g in geoms:
        p = points[g]
        if p["E0_Eh"] is None:
            raise ValueError(f"{p['path']}: no ground-state energy at the {g} geometry")
        de = (p["E0_Eh"] - e00) * HARTREE_EV
        row = {"dE0_eV": de}
        for k, w in enumerate(p["S"], 1):
            row[f"S{k}"] = de + w
        for k, w in enumerate(p["T"], 1):
            if k <= max(n_triplets, 1):
                row[f"T{k}"] = de + w
        table[g] = row
    states = ["S1"] + [f"T{k}" for k in range(1, n_triplets + 1)]
    out = {"definition": definition, "geometries": table, "E_from": {}, "warnings": []}
    for X in states:
        if definition == "A":
            own = {"S1": "S1", "T1": "T1"}.get(X, "T1")
            cands = {own: table[own][X]} if own in table and X in table[own] else {}
        else:
            cands = {g: table[g][X] for g in ("S1", "T1") if g in table and X in table[g]}
        if not cands:
            continue
        g = min(cands, key=cands.get)
        out[f"E_{X}"] = cands[g]
        out["E_from"][X] = g
        out[f"compare_{X}"] = {gg: table[gg].get(X) for gg in geoms}
    if "E_S1" not in out or "E_T1" not in out:
        raise ValueError("S1 and T1 energies are needed at the S1 / T1 geometries")
    out["dEST"] = out["E_S1"] - out["E_T1"]
    out["dEST_vertical_S0"] = table["S0"].get("S1", float("nan")) - table["S0"].get("T1", float("nan"))
    for g in geoms:
        if g != "S0" and table[g]["dE0_eV"] < -0.01:
            out["warnings"].append(f"the ground state at the {g} geometry lies {-1000 * table[g]['dE0_eV']:.0f} meV "
                                   "below the S0 minimum: the geometries were optimized at another level (or the "
                                   "S0 single point is not at the S0 minimum)")
    srcs = {points[g]["source"] for g in geoms}
    out["source"] = "double-hybrid" if srcs == {"double-hybrid"} else ("mixed: " + ", ".join(sorted(srcs))
                                                                        if len(srcs) > 1 else srcs.pop())
    for g in geoms:
        out["warnings"] += [f"{g}: {w}" for w in points[g].get("warnings", [])]
    if zpe:
        z0 = zpe.get("S0")
        if z0 is not None:
            for X in states:
                zx = zpe.get(X) if X in ("S1", "T1") else zpe.get("T1")
                if zx is not None and f"E_{X}" in out:
                    out[f"E00_{X}"] = out[f"E_{X}"] + zx - z0
            out["ZPE_eV"] = dict(zpe)
            if "E00_S1" in out and "E00_T1" in out:
                out["dEST_00"] = out["E00_S1"] - out["E00_T1"]
    return out


def energies_json(res, write_zpe=False):
    """The dict written to energies.json (tadf --energies): E_S1, E_T1, E_T2, E_T3 (electronic adiabatic, or E_00 with
    write_zpe) plus the full record."""
    out = {}
    for X in ("S1", "T1", "T2", "T3"):
        key = f"E00_{X}" if write_zpe and f"E00_{X}" in res else f"E_{X}"
        if key in res:
            out[f"E_{X}"] = res[key]
    out["dEST"] = out["E_S1"] - out["E_T1"]
    out["energy_kind"] = "E00 (with ZPE)" if write_zpe else "electronic adiabatic"
    out["method"] = f"definition {res['definition']}: min over S1/T1 geometries of [E0(g) − E0(S0)] + ω(g)" \
        if res["definition"] == "B" else "definition A: own minimum"
    out["source"] = res["source"]
    out["details"] = res
    return out
