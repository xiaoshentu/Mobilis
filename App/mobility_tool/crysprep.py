"""Crystal preparation: solvent removal, SQUEEZE / solvent-mask report and void analysis (cif-clean).

Solvates (CH2Cl2, CHCl3, toluene … in the lattice) are common among MR-TADF crystals. Couplings and site energies use
the host molecules only; this module
  * splits the cell into molecules and classifies them (host = largest kind, the rest = solvent, by formula),
  * writes the desolvated structure as a P1 CIF (whole host molecules),
  * reads the PLATON SQUEEZE / Olex2 solvent-mask blocks of the CIF (void volume, electrons) and converts the
    electrons to solvent molecules per host molecule (CH2Cl2 42 e, CHCl3 58 e, …),
  * computes the solvent-accessible void fraction of the host lattice (grid, vdW radii + probe).
A large void after desolvation means the host lattice is held up by the solvent: an MD of the desolvated crystal
will contract or rearrange, and an MD with the solvent (md-setup --keep-solvent) is the better model.
"""
import re
from collections import Counter

import numpy as np

from .crystal import _cif_tokens, find_molecules, read_cif

VDW = {"H": 1.20, "B": 1.92, "C": 1.70, "N": 1.55, "O": 1.52, "F": 1.47, "S": 1.80, "Cl": 1.75, "Br": 1.85, "I": 1.98,
       "P": 1.80, "Si": 2.10}
SOLVENT_ELECTRONS = {"CH2Cl2": 42, "CHCl3": 58, "toluene": 50, "THF": 40, "hexane": 50, "MeOH": 18, "EtOH": 26,
                     "acetone": 32, "CH3CN": 22, "benzene": 42, "H2O": 10, "Et2O": 42, "DMF": 40, "DMSO": 42}
SOLVENT_FORMULA = {"CH2Cl2": "CH2Cl2", "CHCl3": "CHCl3", "C7H8": "toluene", "C4H8O": "THF", "C6H14": "hexane",
                   "CH4O": "MeOH", "C2H6O": "EtOH", "C3H6O": "acetone", "C2H3N": "CH3CN", "C6H6": "benzene",
                   "H2O": "H2O", "O": "H2O (no H)", "C4H10O": "Et2O", "C3H7NO": "DMF", "C2H6OS": "DMSO"}
ATOMIC_E = {"H": 1, "B": 5, "C": 6, "N": 7, "O": 8, "F": 9, "Si": 14, "P": 15, "S": 16, "Cl": 17, "Br": 35, "I": 53}


def formula(symbols):
    c = Counter(symbols)
    keys = (["C"] if "C" in c else []) + (["H"] if "H" in c else []) + sorted(k for k in c if k not in ("C", "H"))
    return "".join(k + (str(c[k]) if c[k] > 1 else "") for k in keys)


def classify(crys):
    """Molecules of the cell grouped by formula; the largest formula is the host."""
    mols = find_molecules(crys)
    kinds = {}
    for m in mols:
        kinds.setdefault(formula(m["symbols"]), []).append(m)
    host = max(kinds, key=lambda f: (len(kinds[f][0]["symbols"]), len(kinds[f])))
    out = {"host": host, "n_host": len(kinds[host]), "molecules": mols, "kinds": {}}
    for f, ms in kinds.items():
        out["kinds"][f] = {"count": len(ms), "n_atoms": len(ms[0]["symbols"]), "role": "host" if f == host else "solvent",
                           "name": SOLVENT_FORMULA.get(f, ""), "per_host": len(ms) / len(kinds[host])}
    return out


def squeeze_info(path):
    """SQUEEZE (_platon_squeeze_void_*) / Olex2 mask (_smtbx_masks_void_*) voids of a CIF: volume Å³, electrons."""
    text = open(path, encoding="utf-8", errors="ignore").read()
    blocks = re.split(r"(?im)^data_", text)
    text = next((b for b in blocks if "_atom_site_fract_x" in b.lower()), text)
    tags, loops = _cif_tokens(text)
    voids = []
    for lp in loops:
        h = [x.lower() for x in lp["heads"]]
        for pre in ("_platon_squeeze_void_", "_smtbx_masks_void_"):
            if pre + "volume" in h:
                iv = h.index(pre + "volume")
                ie = next((h.index(pre + k) for k in ("count_electrons", "nr_electrons") if pre + k in h), None)
                for row in lp["rows"]:
                    try:
                        v = float(re.sub(r"\(.*\)", "", row[iv]))
                        e = float(re.sub(r"\(.*\)", "", row[ie])) if ie is not None else float("nan")
                    except (ValueError, IndexError):
                        continue
                    voids.append({"method": "SQUEEZE" if "platon" in pre else "solvent mask", "volume": v,
                                  "electrons": e})
    low = {k.lower(): v for k, v in tags.items()}
    details = next((str(low[k]) for k in ("_platon_squeeze_details", "_smtbx_masks_special_details") if k in low), "")
    return {"voids": voids, "volume": sum(v["volume"] for v in voids),
            "electrons": sum(v["electrons"] for v in voids if v["electrons"] == v["electrons"]), "details": details}


def void_fraction(crys, symbols, cart, probe=1.2, spacing=0.3):
    """Solvent-accessible void (probe-occupiable volume, as PLATON / Mercury report it): grid points within `probe`
    of a probe centre that is farther than r_vdW + probe from every atom (periodic)."""
    from scipy.spatial import cKDTree
    lat = np.asarray(crys["lattice"], float)
    n = [max(8, int(np.ceil(np.linalg.norm(lat[k]) / spacing))) for k in range(3)]
    g = np.stack(np.meshgrid(*[(np.arange(m) + 0.5) / m for m in n], indexing="ij"), -1).reshape(-1, 3)
    frac = np.asarray(cart, float) @ np.linalg.inv(lat)
    frac -= np.floor(frac)
    shifts = np.array([[i, j, k] for i in (-1, 0, 1) for j in (-1, 0, 1) for k in (-1, 0, 1)])
    big = (frac[None] + shifts[:, None]).reshape(-1, 3) @ lat
    bigr = np.tile(np.array([VDW.get(s, 1.8) for s in symbols]) + probe, len(shifts))
    pts = g @ lat
    centre = np.ones(len(pts), bool)
    for r in np.unique(np.round(bigr, 2)):
        sel = np.where(np.isclose(bigr, r, atol=0.006))[0]
        d, _ = cKDTree(big[sel]).query(pts, distance_upper_bound=r)
        centre &= ~np.isfinite(d)
    occ = centre.copy()
    if centre.any():
        cf = g[centre]
        cimg = (cf[None] + shifts[:, None]).reshape(-1, 3) @ lat
        d, _ = cKDTree(cimg).query(pts[~centre], distance_upper_bound=probe)
        occ[np.where(~centre)[0][np.isfinite(d)]] = True
    vol = abs(np.linalg.det(lat))
    return {"fraction": float(occ.mean()), "volume": float(occ.mean() * vol), "cell_volume": float(vol),
            "probe": probe}


def write_p1_cif(path, crys, molecules, title="desolvated"):
    lat = np.asarray(crys["lattice"], float)
    inv = np.linalg.inv(lat)
    a, b, c, al, be, ga = crys["cell"]
    L = [f"data_{title}", "_symmetry_space_group_name_H-M   'P 1'", "_symmetry_Int_Tables_number   1",
         f"_cell_length_a   {a:.5f}", f"_cell_length_b   {b:.5f}", f"_cell_length_c   {c:.5f}",
         f"_cell_angle_alpha   {al:.4f}", f"_cell_angle_beta   {be:.4f}", f"_cell_angle_gamma   {ga:.4f}",
         "loop_", "_symmetry_equiv_pos_as_xyz", "x,y,z", "loop_", "_atom_site_label", "_atom_site_type_symbol",
         "_atom_site_fract_x", "_atom_site_fract_y", "_atom_site_fract_z"]
    k = 0
    for m in molecules:
        f = np.asarray(m["cart"], float) @ inv
        for s, x in zip(m["symbols"], f):
            k += 1
            L.append(f"{s}{k} {s} {x[0]:.6f} {x[1]:.6f} {x[2]:.6f}")
    with open(path, "w", encoding="utf-8") as fh:
        fh.write("\n".join(L) + "\n")
    return path


def clean(cif, out=None, probe=1.2, solvent_electrons=None):
    """Classify, report SQUEEZE / mask voids, write the host-only P1 CIF and its void fraction."""
    crys = read_cif(cif)
    cl = classify(crys)
    host = [m for m in cl["molecules"] if formula(m["symbols"]) == cl["host"]]
    sq = squeeze_info(cif)
    rep = {"cif": cif, "spacegroup": crys.get("spacegroup", ""), "host": cl["host"], "n_host_per_cell": cl["n_host"],
           "kinds": cl["kinds"], "squeeze": sq, "warnings": list(crys.get("warnings", []))}
    if sq["voids"] and sq["electrons"] > 0:
        cands = solvent_electrons or SOLVENT_ELECTRONS
        rep["squeeze_solvent_per_host"] = {k: sq["electrons"] / e / cl["n_host"] for k, e in cands.items()}
    hs = [s for m in host for s in m["symbols"]]
    hx = np.concatenate([m["cart"] for m in host])
    rep["void_host"] = void_fraction(crys, hs, hx, probe)
    alls = [s for m in cl["molecules"] for s in m["symbols"]]
    allx = np.concatenate([m["cart"] for m in cl["molecules"]])
    rep["void_all"] = void_fraction(crys, alls, allx, probe)
    rep["solvent_removed"] = sum(v["count"] for v in cl["kinds"].values() if v["role"] == "solvent")
    if out:
        write_p1_cif(out, crys, host, "desolvated")
        rep["out"] = out
    return rep


def report_text(rep):
    L = [f"{rep['cif']}: {rep['spacegroup']}，主体 {rep['host']} × {rep['n_host_per_cell']} / 晶胞"]
    for f, k in rep["kinds"].items():
        if k["role"] == "solvent":
            L.append(f"  溶剂 {f} {('(' + k['name'] + ')') if k['name'] else ''}: {k['count']} 个 / 晶胞 = "
                     f"{k['per_host']:.2f} 个 / 主体分子 (已删除)")
    if rep["solvent_removed"] == 0:
        L.append("  晶胞中没有显式溶剂分子")
    sq = rep["squeeze"]
    if sq["voids"]:
        m = sq["voids"][0]["method"]
        L.append(f"  {m}: {len(sq['voids'])} 个空腔，共 {sq['volume']:.0f} Å³、{sq['electrons']:.0f} 个电子")
        if "squeeze_solvent_per_host" in rep:
            s = rep["squeeze_solvent_per_host"]
            L.append("    折合每个主体分子: " + ", ".join(f"{k} {v:.2f}" for k, v in s.items()
                                                  if k in ("CH2Cl2", "CHCl3", "toluene", "THF", "hexane", "H2O")))
    vh, va = rep["void_host"], rep["void_all"]
    L.append(f"  溶剂可及空隙 (探针 {vh['probe']} Å): 只留主体 {100 * vh['fraction']:.1f}% "
             f"({vh['volume']:.0f} Å³)；含显式溶剂 {100 * va['fraction']:.1f}%")
    if vh["fraction"] > 0.05:
        L.append("  [注意] 去溶剂后空隙超过 5%：主体晶格依赖溶剂支撑。转移积分、激子耦合用晶体结构直接计算即可；"
                 "MD 时去溶剂晶格会收缩或重排：")
        if rep["solvent_removed"]:
            L.append("         显式溶剂: md-setup --keep-solvent 保留溶剂 (需要溶剂的 itp)")
        if sq["voids"]:
            L.append("         SQUEEZE / mask 去掉的溶剂: 按上面的个数用 gmx insert-molecules 补回空腔，或把 MD 结果只作为"
                     "定性参考 (σ_V 偏大)")
    if rep.get("out"):
        L.append(f"  已写出去溶剂结构 (P1): {rep['out']}")
    return "\n".join(L)
