# -*- coding: utf-8 -*-
"""v2.10.0 interface: dep-scan in the film domain (group, label, main options, new marks, hints, file filters, news,
English texts); the new film-setup and refractive options are marked and explained; the command window of dep-scan
opens with its fields; the result views show the scan table and the rate-model banner, the Thole refractive table,
the seed statistics of order and gsp. Only the new parts are tested."""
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
    cmd = "dep-scan"
    grp = [g for key, *_, groups in GD._RAW if key == "film" for g in groups if cmd in g[2]]
    assert grp and grp[0][0] == "粗粒化成膜"
    assert GD.LABELS[cmd] and GD.domain_of_command(cmd).key == "film"
    for f in GD.KEY_OPTS[cmd]:
        assert f in GD.NEW_OPTS[cmd] and (cmd, f) in GD.FIELD_HINTS, f
    for c, flags in (("film-setup", ("--insert", "--thermostats", "--new-cool-ps", "--seeds")),
                     ("refractive", ("--thole", "--thole-fit", "--trim", "--wavelength"))):
        for f in flags:
            assert f in GD.KEY_OPTS[c] and f in GD.NEW_OPTS[c] and (c, f) in GD.FIELD_HINTS, (c, f)
    assert ("dep-scan", "--mapping") in GD.FILE_TYPES and ("dep-scan", "--polar") in GD.FILE_TYPES
    assert sum(1 for n in GD.NEWS if n[0] == "2.10") == 4
    from mobility_tool import i18n
    i18n.set_lang("en")
    for s in [GD.LABELS[cmd]] + [n[2] for n in GD.NEWS if n[0] == "2.10"] + \
            [v for (c, f), v in GD.FIELD_HINTS.items() if c in (cmd, "film-setup", "refractive", "order", "gsp")] + \
            ["基底温度扫描 (均值 ± 标准差)", "取向速率模型：S_f +0.300，S_u -0.200，ΔU 0.150 eV", "逐分子 Thole 极化率 + 张量 Clausius–Mossotti",
             "内部分子数", "各种子的取向序参量", "取向速率模型需要至少三个基底温度的 S_z",
             "没有给 --td 或 --e0：结果是长波极限，与可见光椭偏数据比较时请给出 TD 输出"]:
        assert not i18n._HAN.search(i18n.tr(s)), (s, i18n.tr(s))
    i18n.set_lang("zh")
    from mobility_tool import gui, gui_extras as GX
    gui.CONFIG = TMP / "config.json"
    gui.CONFIG.write_text('{"overview_seen": true}', encoding="utf-8")
    app = gui.App()
    app.sync = True
    try:
        d = app.open_command(cmd)
        flags = {f for a, k, v, f in d.widgets}
        assert {"", "--cg-itp", "--mapping", "--tg-exp", "--tg-cg", "--T-sub", "--seeds", "--polar"} <= flags, flags
        rep = {"name": "TAPC", "Tg_exp_K": 351.0, "Tg_cg_K": 262.0, "seeds": 3,
               "rows": [{"tag": "T281", "T_sub_K": 281.0, "T_over_Tg": 0.8, "T_cg_K": 209.5, "S_z": 0.16, "S_z_sd": 0.05,
                         "dn": -0.01, "dn_sd": 0.004, "gsp_mV_nm": 5.0, "gsp_mV_nm_sd": 2.0},
                        {"tag": "T316", "T_sub_K": 316.0, "T_over_Tg": 0.9, "T_cg_K": 235.6, "S_z": -0.02,
                         "S_z_sd": 0.01}],
               "exp": [{"T_sub_K": 300.0, "S_z": 0.1}],
               "comparison": [{"quantity": "S_z", "T_sub_K": 300.0, "calc": 0.08, "exp": 0.1, "diff": -0.02}]}
        (TMP / "depscan_report.json").write_text(json.dumps(rep), encoding="utf-8")
        GX.after_run(d, [TMP / "depscan_report.json"])
        txt = d.text.get("1.0", "end")
        assert d.depscan_rows == 2 and "取向速率模型需要至少三个基底温度的 S_z" in txt, txt
        assert "实测对比 S_z @ 300 K" in txt, txt
        rf = app.open_command("refractive")
        q = TMP / "refr.json"
        q.write_text(json.dumps({"method": "thole", "n_o": 1.70, "n_e": 1.65, "birefringence": -0.05,
                                 "birefringence_sd": 0.01, "n_seeds": 3, "wavelength_nm": 620.0, "films": [
                                     {"label": "seed_01", "molecules_per_frame": 500, "S_long_alpha": -0.2,
                                      "n_o": 1.7, "n_e": 1.65, "birefringence": -0.05}]}), encoding="utf-8")
        GX.after_run(rf, [q])
        t2 = rf.text.get("1.0", "end")
        assert rf.thole_dn == -0.05 and "Δn = -0.0500 ± 0.0100" in t2 and "分子平躺" in t2, t2
        od = app.open_command("order")
        q = TMP / "order.json"
        q.write_text(json.dumps({"S_normal": 0.2, "S_normal_sd": 0.05, "S_long": -0.1, "n_seeds": 2, "seeds": [
            {"label": "seed_01", "S_normal": 0.25, "S_long": -0.1, "n_molecules": 300},
            {"label": "seed_02", "S_normal": 0.15, "S_long": -0.1, "n_molecules": 300}]}), encoding="utf-8")
        GX.after_run(od, [q])
        assert od.order_seeds == 2 and "2 张薄膜：S_z = +0.200 ± 0.050" in od.text.get("1.0", "end")
        gd = app.open_command("gsp")
        q = TMP / "gsp.json"
        q.write_text(json.dumps({"slope_mV_nm": 40.0, "slope_mV_nm_sd": 5.0, "dipole_order": 0.1, "n_seeds": 3}),
                     encoding="utf-8")
        GX.after_run(gd, [q])
        assert gd.gsp_seeds == 3 and "3 张薄膜：表面电势斜率 +40.0 ± 5.0 mV/nm" in gd.text.get("1.0", "end")
    finally:
        app.destroy()
    print("test_gui_v2100 ok")


if __name__ == "__main__":
    main()
