# -*- coding: utf-8 -*-
"""v2.2.0 interface: site-conf main options (--relax, --extend-molecules, --conf-polarize), new-option marks, field
hints and news; result view of site-conf with the sampling (too few / enough), polarization and relaxation banners.
Only the new parts are tested."""
import json
import os
import sys
import tempfile
from pathlib import Path

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.dirname(HERE))
os.environ.setdefault("MPLBACKEND", "Agg")
TMP = Path(tempfile.mkdtemp())


def result(needed):
    st = {"molecules": 12, "frames_min": 3, "sigma_dyn_eV": 0.09, "sigma_static_eV": 0.08, "sigma_static_corr_eV": 0.066}
    return {"fits": {"TAPC": {"IP": {"a": 0, "b": 1.5, "R2": 0.3, "rmse_eV": 0.12, "n": 47, "sigma_dft_eV": 0.14},
                              "model": {"IP": {"kind": "gauss", "sigma_static_eV": 0.066}}}},
            "sigma": {"TAPC": {"IP": {"sigma_total_eV": 0.07, "sigma_static_corr_eV": 0.066}}},
            "conf_source": "relax", "conf_polarize": True,
            "relax": {"TAPC": {"IP": {"md": st, "relax": dict(st, sigma_static_corr_eV=0.05)}}},
            "polarize": {"TAPC": {"IP": {"n": 47, "kind": "ESP", "ref": "mean", "mean_meV": -70, "sigma_meV": 47,
                                         "static": st, "corr_with_conf": 0.5}}},
            "sampling": {"TAPC": {"IP": {"molecules": 12, "conformers": 47, "static": True, "sigma_eV": 0.066,
                                         "sigma_lo_eV": 0.03, "sigma_hi_eV": 0.08, "se_eV": 0.026 if needed else 0.008,
                                         "R2_lo": 0.26, "R2_hi": 0.42, "target_eV": 0.01,
                                         "molecules_needed": 80 if needed else None,
                                         "molecules_to_add": 68 if needed else None}}}}


def main():
    from mobility_tool import gui_domains as GD
    for f in ("--relax", "--extend-molecules", "--conf-polarize"):
        assert f in GD.KEY_OPTS["site-conf"] and f in GD.NEW_OPTS["site-conf"]
    for f in ("--pol-ref", "--pol-radius", "--pol-inner", "--sampling-target", "--relax", "--conf-polarize"):
        assert ("site-conf", f) in GD.FIELD_HINTS
    assert sum(1 for n in GD.NEWS if n[0] == "2.2") == 3
    from mobility_tool import gui, gui_extras as GX
    gui.CONFIG = TMP / "config.json"
    gui.CONFIG.write_text('{"overview_seen": true}', encoding="utf-8")
    app = gui.App()
    app.sync = True
    try:
        d = app.open_command("site-conf")
        flags = {f for a, k, v, f in d.widgets}
        assert {"--relax", "--extend-molecules", "--conf-polarize", "--pol-inner"} <= flags
        q = TMP / "conf.json"
        q.write_text(json.dumps(result(True)), encoding="utf-8")
        GX.after_run(d, [q])
        assert d.conf_sampling_few and not d.conf_sampling_ok and "80" in d.conf_sampling_few[0]
        assert d.conf_polarize == ["TAPC IP σ 47 meV"] and d.conf_relax == ["TAPC IP 66 → 50 meV"]
        assert d.text.tag_ranges("mob_warn")
        d = app.open_command("site-conf")
        q.write_text(json.dumps(result(False)), encoding="utf-8")
        GX.after_run(d, [q])
        assert d.conf_sampling_ok and not d.conf_sampling_few
    finally:
        app.destroy()
    print("test_gui_v220 ok")


if __name__ == "__main__":
    main()
