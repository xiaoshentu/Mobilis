"""One scale factor for the built-in EHT couplings, shared by diagnose, tlt, kmc and ceds (--eht-scale).

EHT couplings are systematically smaller than B3LYP/6-31G(d) dimer-projection couplings. On the four-crystal
benchmark of the program paper (naphthalene, anthracene, perylene, phenanthrene; 26 dimer groups, examples/test_run)
a fit through the origin gives |J_DFT| ≈ k·|J_EHT| with k = 2.87 for holes and 2.14 for electrons. `diagnose` always
uses these factors (its regime thresholds and the --uq error model are calibrated with them); tlt, kmc and ceds use
the unscaled EHT couplings unless --eht-scale is given, so that results of earlier versions are reproduced.

--eht-scale values: 1 (default: unscaled), bench (the benchmark factors above), one number for both carriers, or
two numbers 'k_h,k_e' (e.g. from your own DFT calibration with compare-ti).
"""
K_EHT_BENCH = {"hole": 2.87, "electron": 2.14}


def parse(value):
    """--eht-scale → {'hole': k_h, 'electron': k_e}."""
    v = str(value if value is not None else "1").strip().lower()
    if v in ("", "1", "none", "off", "raw"):
        return {"hole": 1.0, "electron": 1.0}
    if v in ("bench", "benchmark", "b3lyp"):
        return dict(K_EHT_BENCH)
    parts = [p for p in v.replace(";", ",").replace(" ", ",").split(",") if p]
    try:
        ks = [float(p) for p in parts]
    except ValueError:
        raise ValueError(f"--eht-scale {value}: use 1, bench, one number or 'k_h,k_e'")
    if len(ks) == 1:
        ks = ks * 2
    if len(ks) != 2 or min(ks) <= 0:
        raise ValueError(f"--eht-scale {value}: use 1, bench, one positive number or 'k_h,k_e'")
    return {"hole": ks[0], "electron": ks[1]}


def is_unit(k):
    return all(abs(x - 1.0) < 1e-12 for x in k.values())


def label(k):
    if is_unit(k):
        return "unscaled EHT"
    tag = " (benchmark vs B3LYP)" if k == K_EHT_BENCH else ""
    return f"EHT × k (k_h = {k['hole']:g}, k_e = {k['electron']:g}){tag}"


def apply(couplings, k):
    """Scale the {group: {'hole': J, 'electron': J, ...}} dictionary of workflow.eht_couplings_for_crystal in place."""
    if is_unit(k):
        return couplings
    for row in couplings.values():
        for c in ("hole", "electron"):
            if row.get(c) is not None:
                row[c] = k[c] * row[c]
    return couplings


HELP = ("scale of the built-in EHT couplings: 1 (default, unscaled), bench (k_h = 2.87, k_e = 2.14 from the B3LYP "
        "benchmark, as in diagnose), one number or 'k_h,k_e' from your own DFT calibration")
