# -*- coding: utf-8 -*-
"""v2.8.0 interface: crystal-bench in the compare domain (group, label, main options, new marks, hints, file
filters, news, English texts); the command window opens with its fields (folder chooser for the CIF folder); the
result view shows the per-crystal table, the closest model and the ml-calib banner. Only the new parts are tested."""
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
    cmd = "crystal-bench"
    grp = [g for key, *_, groups in GD._RAW if key == "compare" for g in groups if cmd in g[2]]
    assert grp and grp[0][0] == "校准中心"   # v2.12: moved from 基准与文献对比
    assert GD.LABELS[cmd] and GD.domain_of_command(cmd).key == "compare"
    for f in GD.KEY_OPTS[cmd]:
        assert f == "--out" or (f in GD.NEW_OPTS[cmd] and (cmd, f) in GD.FIELD_HINTS), f
    assert (cmd, "--exp") in GD.FILE_TYPES and (cmd, "--lambda-table") in GD.FILE_TYPES
    assert sum(1 for n in GD.NEWS if n[0] == "2.8") == 1
    from mobility_tool import i18n
    i18n.set_lang("en")
    for s in [GD.LABELS[cmd]] + [n[2] for n in GD.NEWS if n[0] == "2.8"] + \
            [v for (c, f), v in GD.FIELD_HINTS.items() if c == cmd] + \
            ["计算与实测迁移率 (cm²/Vs)", "晶体", "载流子", "跳跃", "实测", "等级",
             "与实测最接近：consensus，误差倍数 2.00 (共 2 个实测值)",
             "可用于校准的实测值不足 2 个：补充晶体结构，或勾选 --include-b / --include-max",
             "机器学习校准选用 scale：留一误差倍数 2.50 → 1.60 (共 3 个校准值)", "用途", "交叉验证", "仅计算",
             "交叉验证晶体 (已发表论文中的晶体)：tlt 误差倍数 1.50"]:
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
        assert {"", "--list", "--carrier", "--lambda-dir", "--lam", "--planes", "--exp"} <= flags, flags
        kinds = {f: k for a, k, v, f in d.widgets}
        assert kinds[""] == "dir" and kinds["--lambda-dir"] == "dir", kinds
        lo = lambda mae: {"mae": mae, "rmse": mae, "spearman": 0.5, "within3": 0.7}  # noqa: E731
        (TMP / "cb_mlcalib.json").write_text(json.dumps({"selected": "scale", "n_train": 3, "models": {
            "raw": {"loo": lo(0.40), "loo_coverage": 0.7}, "scale": {"loo": lo(0.2), "loo_coverage": 0.7}}}),
            encoding="utf-8")
        calc = {"plane": "ab", "sigma_over_J": 0.8, "mu_tlt_max": 2.3, "mu_hop_max": 0.23, "j_over_lambda": 0.2}
        (TMP / "cb.json").write_text(json.dumps({
            "crystals": [{"reference": {"name": "naphthalene", "carrier": "electron", "mu_exp": 0.63, "level": "B",
                                        "direction": "max"}, "calc": calc},
                         {"reference": {"name": "x", "carrier": "hole", "mu_exp": None, "level": ""}, "calc": calc}],
            "summary": {"core": {"tlt": {"n": 2, "factor": 3.1, "bias_log": 0.5, "within3": 0.5},
                                 "consensus": {"n": 2, "factor": 2.0, "bias_log": -0.3, "within3": 1.0}},
                        "crosscheck": {"tlt": {"n": 1, "factor": 1.5, "bias_log": 0.2, "within3": 1.0}}},
            "n_calibration": 3, "mlcalib": "cb_mlcalib.json"}), encoding="utf-8")
        GX.after_run(d, [TMP / "cb.json", TMP / "cb_mlcalib.json"])
        assert d.cb_summary["consensus"]["factor"] == 2.0 and d.ml_selected == "scale"
        txt = d.text.get("1.0", "end")
        assert "与实测最接近：consensus" in txt and "机器学习校准选用 scale" in txt, txt
        assert "交叉验证晶体 (已发表论文中的晶体)：tlt 误差倍数 1.50" in txt, txt
        assert len(d._res_table.winfo_children()) >= 1
    finally:
        app.destroy()
    print("test_gui_v280 ok")


if __name__ == "__main__":
    main()
