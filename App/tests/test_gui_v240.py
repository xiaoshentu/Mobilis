# -*- coding: utf-8 -*-
"""v2.4.0 interface: exp-compare in the emission domain (group, label, main options, new marks, hints, file filters,
news); command window opens with the measured and calculated fields; result view with the comparison table and the
peak-deviation, Stokes and rate banners. Only the new parts are tested."""
import json
import os
import sys
import tempfile
from pathlib import Path

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.dirname(HERE))
os.environ.setdefault("MPLBACKEND", "Agg")
TMP = Path(tempfile.mkdtemp())


def main():
    from mobility_tool import gui_domains as GD
    grp = [g for key, *_, groups in GD._RAW if key == "optics" for g in groups if "exp-compare" in g[2]]
    assert grp and grp[0][0] == "与实测光学数据对比"
    assert GD.LABELS["exp-compare"]
    for f in ("--pl", "--abs", "--decay", "--irf", "--plqy", "--nk", "--calc-spectrum", "--calc-td", "--calc-rates",
              "--calc-nk"):
        assert f in GD.KEY_OPTS["exp-compare"] and f in GD.NEW_OPTS["exp-compare"], f
        assert ("exp-compare", f) in GD.FIELD_HINTS, f
        assert f == "--plqy" or ("exp-compare", f) in GD.FILE_TYPES, f
    assert sum(1 for n in GD.NEWS if n[0] == "2.4") == 3
    from mobility_tool import i18n
    i18n.set_lang("en")
    for s in (GD.LABELS["exp-compare"], grp[0][0], GD.FIELD_HINTS[("exp-compare", "--pl")]):
        assert not i18n._HAN.search(i18n.tr(s)), s
    i18n.set_lang("zh")
    from mobility_tool import gui, gui_extras as GX
    gui.CONFIG = TMP / "config.json"
    gui.CONFIG.write_text('{"overview_seen": true}', encoding="utf-8")
    app = gui.App()
    app.sync = True
    try:
        d = app.open_command("exp-compare")
        assert {"--pl", "--abs", "--decay", "--plqy", "--calc-spectrum", "--calc-nk"} <= {f for a, k, v, f in d.widgets}
        q = TMP / "cmp.json"
        q.write_text(json.dumps({"metrics": [], "bands": {
            "emission": {"calc": {"peak_eV": 2.72, "peak_nm": 456.0, "fwhm_meV": 170}, "exp": {"peak_eV": 2.58,
                         "peak_nm": 481.0, "fwhm_meV": 294}, "d_peak_meV": 140, "overlap_shifted": 0.97},
            "absorption": {"calc": {"peak_eV": 3.45, "peak_nm": 359.4, "fwhm_meV": 300}, "exp": {"peak_eV": 3.40,
                           "peak_nm": 364.6, "fwhm_meV": 287}, "d_peak_meV": 50, "overlap_shifted": 0.99}},
            "stokes_absorption": {"stokes_meV": {"exp": 822, "calc": 846}},
            "decay": {"preferred": 2, "fits": [{"n": 1, "tau_ns": [28.8]}, {"n": 2, "tau_ns": [15.2, 2006]}],
                      "kinetics": {"model": "prompt+delayed", "k_r_S1": 5.7e6, "k_ISC": 6e7, "k_RISC": 4.5e6}},
            "rates": {"k_RISC": {"calc": 8e5, "exp": 4.5e6, "log10_ratio": -0.75}},
            "nk": {"o": {"probe": {"633": {"calc": 1.75, "exp": 1.71}}}}}), encoding="utf-8")
        GX.after_run(d, [q])
        assert d.exp_far == ["PL 发射 +140 meV"], d.exp_far
        assert len(d.res_rows) == 5, d.res_rows
        txt = d.text.get("1.0", "end")
        assert "Stokes" in txt and "k_RISC" in txt and "峰位偏差较大" in txt
    finally:
        app.destroy()
    print("test_gui_v240 ok")


if __name__ == "__main__":
    main()
