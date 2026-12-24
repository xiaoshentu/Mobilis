"""Local (Holstein) electron–vibration coupling in transient-localization theory.

The intramolecular modes of reorg-decomp couple to the site energy of the molecule that carries the charge. With
the mode files of the neutral and the charged state (S_m = λ_m / ħω_m on each surface, Σ S ħω = λ), the
dimensionless coupling of one molecule is g_m² = S_m / 2 summed over the two files, the polaron binding energy
E_pol,m = g_m² ħω_m (Σ 2 E_pol = λ).

The modes are split at ω_split (default since 1.64.1 "npj": ħω_split = max(J_max, 2k_BT), the criterion of
npj Comput. Mater. (2022), doi:10.1038/s41524-022-00915-3, ≈ 417 cm⁻¹ at 300 K for small J; "kT": k_BT / hc). Modes softer than min_cm (default 0: none)
can be left out: gas-phase torsions of a few tens of cm⁻¹ are hindered in the crystal and their harmonic coupling
is not reliable. Imaginary frequencies are always left out (and counted).

* fast modes (ω > ω_split) dress the carrier: all transfer integrals, their mean and their thermal fluctuation, are
  narrowed by the polaron (Lang–Firsov) factor
        f = exp[−Σ_m g_m² coth(ħω_m / 2k_BT)]                       (two sites, each displaced by g_m)
* slow modes (ω ≤ ω_split) are frozen on the time scale of transient localization and broaden the site energies:
        σ_E² = Σ_m E_pol,m ħω_m coth(ħω_m / 2k_BT)   (classical limit 2 Σ E_pol k_BT = λ_slow k_BT)
  independent for every molecule (local modes of different molecules are uncorrelated).

Both enter the TLT Hamiltonian: H = f · (H_J + δH_J) + diag(δε_i), δε_i ~ N(0, σ_E). Electrostatic (intermolecular)
contributions to the site energy are not included here; in non-polar crystals they are small.
"""
import numpy as np

from .mobility import KB_EV
from .tunneling import CM_TO_EV, modes_from_files


def default_split_cm(T):
    return KB_EV * T / CM_TO_EV


SPLIT_RULES = ("kT", "npj")


def split_value(split_cm, T, jmax_eV=None):
    """ω_split / cm⁻¹ and the rule: a number, "kT" (k_BT/hc), None or "npj" (default since 1.64.1: max(J_max, 2k_BT)/hc)."""
    if split_cm == "kT":
        return default_split_cm(T), "kT"
    if split_cm is None or split_cm == "npj":
        return max(abs(jmax_eV or 0.0), 2 * KB_EV * T) / CM_TO_EV, "npj"
    return float(split_cm), "fixed"


def parse_split(x):
    """CLI value of --split-cm: a number, kT or npj."""
    if x is None:
        return None
    t = str(x).strip().lower()
    if t in ("kt", "npj"):
        return "kT" if t == "kt" else "npj"
    return float(x)


def count_imaginary(paths):
    """Number of modes with ω < 0 in reorg-decomp mode files (read_modes drops them)."""
    import csv
    n = 0
    for p in paths:
        with open(p, encoding="utf-8-sig") as fh:
            n += sum(1 for r in csv.DictReader(fh) if float(r.get("freq_cm-1") or r.get("freq") or 0) < 0)
    return n


def local_coupling(modes, T, split_cm=None, jmax_eV=None, min_cm=0.0):
    """modes: [(ω / cm⁻¹, S)] of both mode files (neutral and charged state) of one carrier.
    split_cm: number, "kT" or None/"npj" (needs jmax_eV, the largest |J| of the network); min_cm: modes below are
    left out."""
    split_cm, rule = split_value(split_cm, T, jmax_eV)
    min_cm = float(min_cm or 0.0)
    f_all = np.array([m[0] for m in modes], float)
    s_all = np.array([m[1] for m in modes], float)
    keep = f_all >= min_cm
    lam_drop = float(np.sum(f_all[~keep] * CM_TO_EV * s_all[~keep]))
    f = f_all[keep]
    g2 = s_all[keep] / 2.0
    hw = f * CM_TO_EV
    coth = 1.0 / np.tanh(hw / (2 * KB_EV * T))
    fast = f > split_cm
    x = float(np.sum(g2[fast] * coth[fast]))
    var = float(np.sum((g2 * hw * hw * coth)[~fast]))
    return {"T": float(T), "split_cm": float(split_cm), "factor": float(np.exp(-x)), "exponent": x,
            "sigma_E_eV": float(np.sqrt(var)), "lambda_fast_eV": float(np.sum(2 * g2[fast] * hw[fast])),
            "lambda_slow_eV": float(np.sum(2 * g2[~fast] * hw[~fast])), "n_fast": int(fast.sum()),
            "n_slow": int((~fast).sum()), "split_rule": rule, "jmax_eV": None if jmax_eV is None else float(jmax_eV),
            "min_cm": min_cm, "n_dropped": int((~keep).sum()), "lambda_dropped_eV": lam_drop}


def from_files(paths, T, split_cm=None, jmax_eV=None, min_cm=0.0):
    out = local_coupling(modes_from_files(paths), T, split_cm, jmax_eV, min_cm)
    out["files"] = list(paths)
    out["n_imag"] = count_imaginary(paths)
    return out


def resolve(local, carrier, T, jmax_eV=None):
    """local: None or {"hole": [modes], "electron": [modes], "split_cm": x / None / "npj", "min_cm": x,
    "n_imag": {carrier: n}} → (factor, σ_E / eV, details). jmax_eV: largest |J| (split "npj")."""
    if not local or not local.get(carrier):
        return 1.0, 0.0, None
    lc = local_coupling(local[carrier], T, local.get("split_cm"), jmax_eV, local.get("min_cm", 0.0))
    lc["n_imag"] = int((local.get("n_imag") or {}).get(carrier, 0))
    return lc["factor"], lc["sigma_E_eV"], lc


def text(lc, carrier=None):
    """One line (Chinese) for the reports."""
    lab = {"hole": "空穴", "electron": "电子"}.get(carrier, "")
    rule = {"npj": "，max(J_max, 2k_BT)", "kT": "，k_BT"}.get(lc.get("split_rule"), "")
    extra = ""
    if lc.get("n_dropped"):
        extra += (f"；剔除 {lc['n_dropped']} 个 < {lc['min_cm']:g} cm⁻¹ 的软模 "
                  f"(λ {1000 * lc['lambda_dropped_eV']:.1f} meV)")
    if lc.get("n_imag"):
        extra += f"；[警告] 模式文件含 {lc['n_imag']} 个虚频 (已忽略)"
    return (f"{lab}局域振动耦合 (ω_split = {lc['split_cm']:.0f} cm⁻¹{rule})：{lc['n_fast']} 个快模 "
            f"(λ {1000 * lc['lambda_fast_eV']:.1f} meV) → 极化子窄化因子 f = {lc['factor']:.3f}；"
            f"{lc['n_slow']} 个慢模 (λ {1000 * lc['lambda_slow_eV']:.1f} meV) → σ_E = {1000 * lc['sigma_E_eV']:.1f} meV" + extra)
