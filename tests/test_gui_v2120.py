# -*- coding: utf-8 -*-
"""v2.12.0 interface: calib in the new compare group 校准中心 (with crystal-bench, ml-calib, bench-ref), label, main
options, new marks, hints, news, English texts; the command window opens with a folder field; the result view shows
the status table and the summary banner. Only the new parts are tested."""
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
    cmd = "calib"
    grp = [g for key, *_, groups in GD._RAW if key == "compare" for g in groups if cmd in g[2]]
    assert grp and grp[0][0] == "校准中心" and grp[0][2][:2] == ["calib", "crystal-bench"], grp
    assert GD.LABELS[cmd] and GD.domain_of_command(cmd).key == "compare"
    for f in GD.KEY_OPTS[cmd]:
        assert f == "--out" or (f in GD.NEW_OPTS[cmd] and (cmd, f) in GD.FIELD_HINTS), f
    assert sum(1 for n in GD.NEWS if n[0] == "2.12") == 1
    from mobility_tool import i18n
    i18n.set_lang("en")
    for s in [GD.LABELS[cmd], "校准中心"] + [n[2] for n in GD.NEWS if n[0] == "2.12"] + \
            [v for (c, f), v in GD.FIELD_HINTS.items() if c == cmd] + \
            ["领域", "性质", "状态", "误差", "目标", "材料数", "内置实测", "各性质的校准状态",
             "14 个性质：已校准达标 1，未达标 2，只对比 3，可直接运行 4，缺实测数据 4"]:
        assert not i18n._HAN.search(i18n.tr(s)), (s, i18n.tr(s))
    i18n.set_lang("zh")
    from mobility_tool import gui, gui_extras as GX, calibhub as C
    gui.CONFIG = TMP / "config.json"
    gui.CONFIG.write_text('{"overview_seen": true}', encoding="utf-8")
    app = gui.App()
    app.sync = True
    try:
        d = app.open_command(cmd)
        kinds = {f: k for a, k, v, f in d.widgets}
        assert kinds.get("") == "dir" and "--area" in kinds and "--list" in kinds, kinds
        rows = C.status([C._entry("mu_crystal", "calibrated", "x.json", 12, 1.6, model="scale")])
        C.write(rows, [], str(TMP / "st"))
        GX.after_run(d, [TMP / "st.json", TMP / "st.csv"])
        assert d.calib_summary["calibrated"] == 1 and d.calib_summary["total"] == len(C.PROPS)
        assert len(d.res_rows) == len(C.PROPS)
        first = d.res_rows[0]
        assert first[0] == "✓" and first[2] == "单晶迁移率" and first[4] == "×1.60", first
        txt = d.text.get("1.0", "end")
        assert "已校准达标 1" in txt, txt
    finally:
        app.destroy()
    print("test_gui_v2120 ok")


if __name__ == "__main__":
    main()
