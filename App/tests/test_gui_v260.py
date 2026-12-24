# -*- coding: utf-8 -*-
"""v2.6.0 interface: cif-substitute in the structure domain (group, label, main options, new marks, hints, file
filter, news, English texts); the command window opens with its fields; the result view shows the table of new
structures, the confidence banner and the removed force-field error. Only the new parts are tested."""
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
    cmd = "cif-substitute"
    grp = [g for key, *_, groups in GD._RAW if key == "structure" for g in groups if cmd in g[2]]
    assert grp and grp[0][0] == "晶体结构与二聚体"
    assert GD.LABELS[cmd] and GD.domain_of_command(cmd).key == "structure"
    for f in GD.KEY_OPTS[cmd]:
        assert f == "--out" or (f in GD.NEW_OPTS[cmd] and (cmd, f) in GD.FIELD_HINTS), f
    assert (cmd, "cif") in GD.FILE_TYPES
    assert sum(1 for n in GD.NEWS if n[0] == "2.6") == 1
    from mobility_tool import i18n
    i18n.set_lang("en")
    texts = [GD.LABELS[cmd]] + [n[2] for n in GD.NEWS if n[0] == "2.6"] + \
        [v for (c, f), v in GD.FIELD_HINTS.items() if c == cmd] + \
        ["同构替换得到的晶体结构", "基团", "分子式", "密度 / g cm⁻³", "最短接触", "可信度",
         "全部结构通过同构检查，可直接用于转移积分与迁移率计算", "可信度低 (堆积可能改变，结果只作定性参考)：C8",
         "母体晶体的力场晶胞误差 +1.2 % 已从新结构中扣除"]
    for s in texts:
        assert not i18n._HAN.search(i18n.tr(s)), (s, i18n.tr(s))
    i18n.set_lang("zh")
    from mobility_tool import gui, gui_extras as GX
    gui.CONFIG = TMP / "config.json"
    gui.CONFIG.write_text('{"overview_seen": true}', encoding="utf-8")
    app = gui.App()
    app.sync = True
    try:
        d = app.open_command(cmd)
        assert {"", "--cut", "--group", "--ref", "--list", "--seeds", "--keep", "--fixed-cell"} <= \
            {f for a, k, v, f in d.widgets}
        q = TMP / "par_cifsubst.json"
        res = lambda g, c, conf: {"group": g, "formula": "C40H30N4O4", "dV_pct": 3.2, "density": 1.41,  # noqa: E731
                                  "E_latt": -55.0, "contact": c, "confidence": conf}
        q.write_text(json.dumps({"parent_cell": [5, 7, 20, 90, 95, 90], "parent_model_dV_pct": -2.1,
                                 "results": [res("PhC3", "H…H 2.30 Å", "high"), res("C12", "C…H 2.60 Å", "low")]}),
                     encoding="utf-8")
        GX.after_run(d, [q])
        assert d.subst_conf == ["high", "low"]
        assert len(d._res_table.winfo_children()) >= 1
        txt = d.text.get("1.0", "end")
        assert "可信度低" in txt and "C12" in txt and "-2.1 % 已从新结构中扣除" in txt, txt
        d2 = app.open_command(cmd)
        q2 = TMP / "two_cifsubst.json"
        q2.write_text(json.dumps({"parent_cell": [5, 7, 20, 90, 95, 90],
                                  "results": [res("Cy6", "H…H 2.40 Å", "high")]}), encoding="utf-8")
        GX.after_run(d2, [q2])
        assert "全部结构通过同构检查" in d2.text.get("1.0", "end")
    finally:
        app.destroy()
    print("test_gui_v260 ok")


if __name__ == "__main__":
    main()
