# -*- coding: utf-8 -*-
"""v2.7.0 interface: ml-calib in the compare domain (group, label, main options, new marks, hints, file filters,
news, English texts); the command window opens with its fields; the result view shows the leave-one-out table,
the selected model and the small-data warning. Only the new parts are tested."""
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
    cmd = "ml-calib"
    grp = [g for key, *_, groups in GD._RAW if key == "compare" for g in groups if cmd in g[2]]
    assert grp and grp[0][0] == "校准中心"   # v2.12: moved from 基准与文献对比
    assert GD.LABELS[cmd] and GD.domain_of_command(cmd).key == "compare"
    for f in GD.KEY_OPTS[cmd]:
        assert f == "--out" or (f in GD.NEW_OPTS[cmd] and (cmd, f) in GD.FIELD_HINTS), f
    assert (cmd, "table") in GD.FILE_TYPES and (cmd, "--apply") in GD.FILE_TYPES
    assert sum(1 for n in GD.NEWS if n[0] == "2.7") == 1
    from mobility_tool import i18n
    i18n.set_lang("en")
    for s in [GD.LABELS[cmd]] + [n[2] for n in GD.NEWS if n[0] == "2.7"] + \
            [v for (c, f), v in GD.FIELD_HINTS.items() if c == cmd] + \
            ["留一交叉验证", "模型", "×3 以内", "区间覆盖", "选用 linear：误差倍数 2.50 → 1.60，×3 以内 60% → 85%",
             "只有 7 个实测值：结论以留一交叉验证为准，模型只用常数偏移或线性",
             "不校正的物理模型已经最好：数据中没有可以去掉的系统误差，请检查误差最大的材料"]:
        assert not i18n._HAN.search(i18n.tr(s)), (s, i18n.tr(s))
    i18n.set_lang("zh")
    from mobility_tool import gui, gui_extras as GX
    gui.CONFIG = TMP / "config.json"
    gui.CONFIG.write_text('{"overview_seen": true}', encoding="utf-8")
    app = gui.App()
    app.sync = True
    try:
        d = app.open_command(cmd)
        assert {"", "--baseline", "--features", "--models", "--coverage", "--apply"} <= {f for a, k, v, f in d.widgets}
        lo = lambda mae, w3: {"mae": mae, "rmse": mae * 1.2, "spearman": 0.8, "within3": w3}  # noqa: E731
        q = TMP / "t_mlcalib.json"
        q.write_text(json.dumps({"selected": "linear", "n_train": 7, "models": {
            "raw": {"loo": lo(0.40, 0.6), "loo_coverage": 0.8}, "scale": {"loo": lo(0.30, 0.7), "loo_coverage": 0.8},
            "linear": {"loo": lo(0.20, 0.85), "loo_coverage": 0.85}}}), encoding="utf-8")
        GX.after_run(d, [q])
        assert d.ml_selected == "linear" and abs(d.ml_gain[0] - 10 ** 0.4) < 1e-9
        assert len(d._res_table.winfo_children()) >= 1
        txt = d.text.get("1.0", "end")
        assert "选用 linear" in txt and "只有 7 个实测值" in txt, txt
    finally:
        app.destroy()
    print("test_gui_v270 ok")


if __name__ == "__main__":
    main()
