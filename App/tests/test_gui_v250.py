# -*- coding: utf-8 -*-
"""v2.5.0 interface: solvato and pl-aniso in the emission domain (group, labels, main options, new marks, hints,
file filters, news, English texts); command windows open with their fields; result views show the tables and the
ΔE_ST / Δμ / r₀ banners. Only the new parts are tested."""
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
    grp = [g for key, *_, groups in GD._RAW if key == "optics" for g in groups if "solvato" in g[2]]
    assert grp and grp[0][0] == "溶剂效应与偏振荧光" and "pl-aniso" in grp[0][2]
    files = {"solvato": ("--s0", "--s1", "--td-s0", "--td-s1", "--exp"), "pl-aniso": ("--abs-log", "--em-log", "--exp-r")}
    for cmd in ("solvato", "pl-aniso"):
        assert GD.LABELS[cmd] and GD.domain_of_command(cmd).key == "optics"
        for f in GD.KEY_OPTS[cmd]:
            assert f == "--out" or (f in GD.NEW_OPTS[cmd] and (cmd, f) in GD.FIELD_HINTS), (cmd, f)
        for f in files[cmd]:
            assert (cmd, f) in GD.FILE_TYPES, (cmd, f)
    assert sum(1 for n in GD.NEWS if n[0] == "2.5") == 2
    from mobility_tool import i18n
    i18n.set_lang("en")
    for s in [GD.LABELS["solvato"], GD.LABELS["pl-aniso"], grp[0][0]] + [n[2] for n in GD.NEWS if n[0] == "2.5"] + \
            [v for (c, f), v in GD.FIELD_HINTS.items() if c in ("solvato", "pl-aniso")]:
        assert not i18n._HAN.search(i18n.tr(s)), s
    i18n.set_lang("zh")
    from mobility_tool import gui, gui_extras as GX
    gui.CONFIG = TMP / "config.json"
    gui.CONFIG.write_text('{"overview_seen": true}', encoding="utf-8")
    app = gui.App()
    app.sync = True
    try:
        d = app.open_command("solvato")
        assert {"--s0", "--s1", "--exp", "--host", "--t1-mode"} <= {f for a, k, v, f in d.widgets}
        q = TMP / "solvato.json"
        q.write_text(json.dumps({"lm_slope_cm": 6200, "dmu_D": 7.5, "rows": [
            {"medium": "toluene", "eps": 2.38, "delta_f": 0.013, "E_abs_nm": 395.0, "E_em_nm": 454.0,
             "stokes_cm": 3300, "dEST_meV": 130, "shift_abs_meV": -5, "shift_em_meV": -20},
            {"medium": "acetonitrile", "eps": 35.9, "delta_f": 0.305, "E_abs_nm": 421.0, "E_em_nm": 536.0,
             "stokes_cm": 5100, "dEST_meV": -290, "shift_abs_meV": -190, "shift_em_meV": -420}],
            "exp": {"fit": {"dmu_D": 7.2}, "dmu_ratio": 1.04}}), encoding="utf-8")
        GX.after_run(d, [q])
        assert d.solv_dest == (130, -290) and abs(d.solv_ratio - 1.04) < 1e-9
        assert len(d.res_rows) == 2, d.res_rows
        txt = d.text.get("1.0", "end")
        assert "ΔE_ST 随极性" in txt and "两者一致" in txt
        d2 = app.open_command("pl-aniso")
        assert {"--abs-log", "--em-log", "--wt", "--r0-homo", "--exp-r"} <= {f for a, k, v, f in d2.widgets}
        q2 = TMP / "pl_aniso.json"
        q2.write_text(json.dumps({"r0": 0.374, "beta_deg": 12.0, "solution": [
            {"medium": "toluene", "r": 0.006, "theta_ns": 0.08}], "film": [
            {"wt_percent": 1, "r": 0.15, "P_self": 0.41}, {"wt_percent": 10, "r": 0.02, "P_self": 0.02}],
            "exp": {"r0_homo_fit_nm": 1.8}}), encoding="utf-8")
        GX.after_run(d2, [q2])
        assert abs(d2.aniso_r0 - 0.374) < 1e-9 and len(d2.res_rows) == 4, d2.res_rows
        txt = d2.text.get("1.0", "end")
        assert "基本各向异性" in txt and "Förster 半径" in txt
    finally:
        app.destroy()
    print("test_gui_v250 ok")


if __name__ == "__main__":
    main()
