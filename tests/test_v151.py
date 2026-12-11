# -*- coding: utf-8 -*-
"""v1.97.0: conformational site-energy disorder from hole-only DFT conformers and when EHT does not follow DFT.

Independent checks: conformers with neutral and cation energies only (no anion jobs) give the IP fit over all of
them (not just those with all three states) and no EA term; when the EHT levels are uncorrelated with the DFT IP,
--conf-model auto gives every molecule one static offset (the same in all frames) whose spread equals the static σ
of the DFT conformers; a well-correlated set keeps the linear map; without repeated frames and with a weak map no
term is added."""
import os
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
sys.path.insert(0, ROOT)
os.environ.setdefault("MOBILIS_LANG", "en")
from mobility_tool import filmconf as FCF  # noqa: E402


def levels(n_mol=2000, n_fr=3, seed=1):
    rng = np.random.default_rng(seed)
    return [{"frame": f, "res": "M", "mol": m, "eH": -11.5 + 0.03 * rng.normal(), "eL": -8.5 + 0.03 * rng.normal()}
            for f in range(n_fr) for m in range(n_mol)]


def confs(n_mol=40, n_fr=4, s_static=0.066, s_dyn=0.09, corr=False, anion=False, seed=2):
    rng = np.random.default_rng(seed)
    out = []
    for m in range(n_mol):
        base = s_static * rng.normal()
        for f in range(n_fr):
            ip = 6.0 + base + s_dyn * rng.normal()
            eh = -11.5 - (ip - 6.0) if corr else -11.5 + 0.03 * rng.normal()
            out.append({"conf": len(out), "frame": f, "res": "M", "mol": m, "eH": eh, "eL": -8.5,
                        "IP": ip, "EA": (1.0 + 0.05 * rng.normal()) if anion else None,
                        "IP_emb": None, "EA_emb": None})
    return out


def test_hole_only_gauss():
    lv = levels()
    cc = confs()
    fits = FCF.calibrate(lv, cc, "auto", seed=0)
    f = fits["M"]
    assert f["IP"]["n"] == len(cc) and "EA" not in f
    assert f["model"]["IP"]["kind"] == "gauss"
    ds = FCF.dft_static(cc, "IP", "M")
    by = {}
    for r in lv:
        by.setdefault(r["mol"], set()).add(round(r["dE_cation"], 12))
        assert "dE_anion" not in r
    assert all(len(v) == 1 for v in by.values())                     # static: same offset in every frame
    vals = np.array([next(iter(v)) for v in by.values()])
    assert abs(vals.std(ddof=1) / ds["sigma_static_corr_eV"] - 1) < 0.06, (vals.std(), ds)


def test_map_kept_and_none():
    lv = levels()
    f = FCF.calibrate(lv, confs(corr=True), "auto")["M"]
    assert f["model"]["IP"]["kind"] == "map" and f["IP"]["R2"] > 0.9
    lv = levels()
    f = FCF.calibrate(lv, confs(n_fr=1), "auto")["M"]                  # no repeated frames, weak map
    assert f["model"]["IP"]["kind"] == "none" and all(r["dE_cation"] == 0.0 for r in lv)
    try:
        FCF.calibrate(levels(), confs(n_fr=1), "gauss")
        raise AssertionError("gauss without repeated frames accepted")
    except ValueError as e:
        assert "repeat-frames" in str(e)


def main():
    test_hole_only_gauss(); test_map_kept_and_none()
    print("test_v151 ok")


if __name__ == "__main__":
    main()
