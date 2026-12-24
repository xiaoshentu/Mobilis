# -*- coding: utf-8 -*-
"""v1.71.0: site-disorder --gas / --onset-k, solid-state level table as in Mondal et al., Chem. Phys. Rev. 2,
031304 (2021), Table II.

Independent checks on synthetic site energies with known parts: hole IE = IE_gas + <ΔE_cation>, electron
EA = EA_gas − <ΔE_anion>; the electrostatic part is <static>, the induction part the rest (with the same sign rule);
onsets IE − kσ and EA + kσ; per-residue gas values and the single-value fallback; wrong state is rejected."""
import os
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
sys.path.insert(0, ROOT)
os.environ.setdefault("MOBILIS_LANG", "en")
from mobility_tool import sitedisorder as SD
from mobility_tool import i18n


def recs():
    rng = np.random.default_rng(3)
    out = []
    for i in range(400):
        res = "CBP" if i % 2 == 0 else "TPD"
        sc, ic = rng.normal(-0.10, 0.08), rng.normal(-0.90, 0.03)
        sa, ia = rng.normal(+0.05, 0.08), rng.normal(-0.80, 0.03)
        out.append({"res": res, "cation": sc + ic, "anion": sa + ia,
                    "cation_parts": {"static": sc}, "anion_parts": {"static": sa}})
    return out


def test_signs_and_onset():
    R = recs()
    gas = {"CBP": {"IP": 7.10, "EA": 0.45}, "TPD": {"IP": 6.60, "EA": 0.20}}
    for res in ("CBP", "TPD"):
        rr = [r for r in R if r["res"] == res]
        Ec = np.array([r["cation"] for r in rr]); Ea = np.array([r["anion"] for r in rr])
        sc = np.array([r["cation_parts"]["static"] for r in rr]); sa = np.array([r["anion_parts"]["static"] for r in rr])
        h = SD.level_table(R, "cation", gas, 2.0, res)
        e = SD.level_table(R, "anion", gas, 2.0, res)
        assert abs(h["shift_total_eV"] - Ec.mean()) < 1e-12
        assert abs(h["shift_elec_eV"] - sc.mean()) < 1e-12 and abs(h["shift_ind_eV"] - (Ec - sc).mean()) < 1e-12
        assert abs(e["shift_total_eV"] + Ea.mean()) < 1e-12
        assert abs(e["shift_elec_eV"] + sa.mean()) < 1e-12 and abs(e["shift_ind_eV"] + (Ea - sa).mean()) < 1e-12
        assert abs(h["shift_elec_eV"] + h["shift_ind_eV"] - h["shift_total_eV"]) < 1e-12
        assert abs(h["mean_eV"] - (gas[res]["IP"] + Ec.mean())) < 1e-12
        assert abs(e["mean_eV"] - (gas[res]["EA"] - Ea.mean())) < 1e-12
        assert abs(h["onset_eV"] - (h["mean_eV"] - 2 * Ec.std(ddof=1))) < 1e-12
        assert abs(e["onset_eV"] - (e["mean_eV"] + 2 * Ea.std(ddof=1))) < 1e-12
        assert h["onset_eV"] < h["mean_eV"] and e["onset_eV"] > e["mean_eV"]
        # induction lowers IE and raises EA (polarization stabilizes both carriers)
        assert h["shift_ind_eV"] < -0.8 and e["shift_ind_eV"] > 0.7
    k3 = SD.level_table(R, "cation", gas, 3.0, "CBP")
    assert abs((k3["mean_eV"] - k3["onset_eV"]) / k3["sigma_eV"] - 3.0) < 1e-9


def test_fallbacks():
    R = recs()
    one = {"CBP": {"IP": 7.0}}
    d = SD.level_table(R, "cation", one, 2.0, None)        # all sites, one gas value → used
    assert d["res"] == "all" and "onset_eV" in d
    d = SD.level_table(R, "anion", one, 2.0, None)         # no EA given → shifts only
    assert "gas_eV" not in d and "shift_ind_eV" in d
    two = {"CBP": {"IP": 7.0}, "TPD": {"IP": 6.5}}
    assert "gas_eV" not in SD.level_table(R, "cation", two, 2.0, None)   # ambiguous → shifts only
    R2 = [{"res": "X", "cation": float(v)} for v in np.linspace(-1, -0.8, 20)]
    d = SD.level_table(R2, "cation", None)
    assert "shift_elec_eV" not in d and abs(d["shift_total_eV"] + 0.9) < 1e-12
    try:
        SD.level_table(R, "triplet")
        raise AssertionError("expected ValueError")
    except ValueError:
        pass


def test_translations():
    i18n.CLI_LANG = "zh"
    s = i18n.tr_cli("  give --gas RES:IP=…,EA=… for the absolute levels")
    assert "绝对能级" in s
    i18n.CLI_LANG = "en"


def main():
    test_signs_and_onset(); test_fallbacks(); test_translations()
    print("test_v122 OK")


if __name__ == "__main__":
    main()
