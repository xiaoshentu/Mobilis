# -*- coding: utf-8 -*-
"""v2.14.0 interface: cif-audit (structure group, main path) and eht-scale-fit (calibration centre) in the menus with
options, hints and file filters; new options of crystal-bench and ml-calib; result views of cif-audit, eht-scale-fit and
the group cross-validation of ml-calib; English for all new texts. Only the new parts are tested."""
import json
import os
import sys
import tempfile
from pathlib import Path

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.dirname(HERE))
os.environ.setdefault("MPLBACKEND", "Agg")
TMP = Path(tempfile.mkdtemp())
CMDS = ("cif-audit", "eht-scale-fit")


def main():
    from mobility_tool import gui_domains as GD
    assert GD.group_of_command("cif-audit") == "晶体结构与二聚体" and GD.tier_of("cif-audit") == "main"
    assert GD.group_of_command("eht-scale-fit") == "校准中心"
    for cmd in CMDS:
        assert GD.LABELS[cmd], cmd
        for f in GD.KEY_OPTS[cmd]:
            assert (cmd, f) in GD.FIELD_HINTS, (cmd, f)
    for cmd, flags in (("crystal-bench", ("--frontier", "--disorder", "--cv")), ("ml-calib", ("--cv", "--monotone"))):
        for f in flags:
            assert f in GD.KEY_OPTS[cmd] and f in GD.NEW_OPTS[cmd] and (cmd, f) in GD.FIELD_HINTS, (cmd, f)
    assert ("cif-audit", "cif") in GD.FILE_TYPES and ("eht-scale-fit", "--table") in GD.FILE_TYPES
    assert sum(1 for n in GD.NEWS if n[0] == "2.14") == 4
    from mobility_tool import i18n
    i18n.set_lang("en")
    texts = [GD.LABELS[c] for c in CMDS] + [n[2] for n in GD.NEWS if n[0] == "2.14"] + \
        [v for (c, f), v in GD.FIELD_HINTS.items() if c in CMDS or (c, f) in {
            ("crystal-bench", "--frontier"), ("crystal-bench", "--disorder"), ("crystal-bench", "--eht-scale"),
            ("crystal-bench", "--cv"), ("ml-calib", "--cv"), ("ml-calib", "--monotone")}] + \
        ["无序变体", "跳跃耦合变化", "所用轨道", "轨道数", "晶体结构体检", "未发现需要特别处理的无序、孤对轨道或近简并轨道",
         "共有 3 条建议 (见输出中的 advice 行)：含无序、孤对轨道或准一维输运的晶体请用 crystal-bench 的默认设置",
         "二聚体数", "k (碳氢)", "元素系数", "距离系数", "自适应误差倍数", "常数误差倍数",
         "自适应 EHT 耦合缩放 (按晶体留出交叉验证)", "按家族留出 RMSE", "留一交叉验证与按家族留出交叉验证",
         "* 含无序的晶体：耦合按无序变体系综平均 (跳跃用 √⟨J²⟩，瞬态局域化叠加静态涨落)"]
    for s in texts:
        assert not i18n._HAN.search(i18n.tr(s)), (s, i18n.tr(s))
    i18n.set_lang("zh")
    from mobility_tool import gui, gui_extras as GX
    gui.CONFIG = TMP / "config.json"
    gui.CONFIG.write_text('{"overview_seen": true}', encoding="utf-8")
    app = gui.App()
    app.sync = True
    try:
        d = app.open_command("cif-audit")
        flags = {f for a, k, v, f in d.widgets}
        assert {"", "--export-calib", "--eht-scale", "--min-minor"} <= flags, flags
        rep = [{"cif": "x/Cy6-BQQDI.cif", "variants": [{"label": "A1", "p": 0.5}, {"label": "A2", "p": 0.5}],
                "disorder_summary": {"hole": {"hop_ratio": 0.51}, "electron": {"hop_ratio": 0.72}},
                "frontier": {"hole": {"shift": -2, "lone_pair": True, "set": [10]},
                             "electron": {"shift": 0, "lone_pair": False, "set": [11]}},
                "D_eff": {"hole": 4.0, "electron": 4.0}, "advice": ["a", "b"]}]
        (TMP / "a_audit.json").write_text(json.dumps(rep), encoding="utf-8")
        GX.after_run(d, [TMP / "a_audit.json"])
        assert d.audit_rows[0][4] == "HOMO-2 (孤对)" and d.audit_rows[0][3] == "0.51", d.audit_rows
        assert "共有 2 条建议" in d.text.get("1.0", "end")
        e = app.open_command("eht-scale-fit")
        flags = {f for a, k, v, f in e.widgets}
        assert {"", "--table", "--builtin"} <= flags, flags
        m = {"kind": "mobilis-eht-scale", "carriers": {"hole": {"a0": 1.05, "a": {"S": 0.4}, "b": 0.2},
                                                       "electron": {"a0": 0.76, "a": {}, "b": 0.0}},
             "cv": {"hole": {"n": 20, "factor_cv_group": 1.4, "factor_cv_constant": 1.6},
                    "electron": {"n": 20, "factor_cv_group": 1.5, "factor_cv_constant": 1.5}}}
        (TMP / "m.json").write_text(json.dumps(m), encoding="utf-8")
        GX.after_run(e, [TMP / "m.json"])
        assert "--eht-scale" in e.text.get("1.0", "end")
        c = app.open_command("crystal-bench")
        flags = {f for a, k, v, f in c.widgets}
        assert {"--frontier", "--disorder", "--cv"} <= flags, flags
        g = app.open_command("ml-calib")
        flags = {f for a, k, v, f in g.widgets}
        assert {"--cv", "--monotone"} <= flags, flags
        loo = {"mae": 0.3, "rmse": 0.4, "spearman": 0.8, "within3": 0.7}
        (TMP / "ml.json").write_text(json.dumps({
            "selected": "scale", "n_train": 12, "cv": "group",
            "models": {"raw": {"loo": dict(loo, mae=0.6), "loo_coverage": 0.8, "group_cv": dict(loo, rmse=0.7)},
                       "scale": {"loo": loo, "loo_coverage": 0.8, "group_cv": dict(loo, rmse=0.5)}}}), encoding="utf-8")
        GX.after_run(g, [TMP / "ml.json"])
        assert g.ml_selected == "scale"
    finally:
        app.destroy()
    print("test_gui_v2140 ok")


if __name__ == "__main__":
    main()
