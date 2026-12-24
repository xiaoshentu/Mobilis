# -*- coding: utf-8 -*-
"""v2.11.0 interface: orca-read, orca-soc, dh-energies and state-match in the optics domain (group, labels, main
options, new marks, hints, file filters, news, English texts); the new options of tadf / ht-gen / ht-read are marked
and explained; the command windows open with their fields; the result views show the adiabatic energies with the
three-geometry comparison, the matched states, the SOC table and the tadf rates with the inverted-gap banner. Only the
new parts are tested."""
import json
import os
import sys
import tempfile
from pathlib import Path

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.dirname(HERE))
os.environ.setdefault("MPLBACKEND", "Agg")
TMP = Path(tempfile.mkdtemp())
CMDS = ("orca-read", "orca-soc", "dh-energies", "state-match")


def main():
    from mobility_tool import gui_domains as GD
    grp = [g for key, *_, groups in GD._RAW if key == "optics" for g in groups if "state-match" in g[2]]
    assert grp and grp[0][0] == "ORCA 结果与绝热能级" and set(CMDS) <= set(grp[0][2])
    for cmd in CMDS:
        assert GD.LABELS[cmd] and GD.domain_of_command(cmd).key == "optics", cmd
        for f in GD.KEY_OPTS[cmd]:
            assert f in GD.NEW_OPTS[cmd] and (cmd, f) in GD.FIELD_HINTS, (cmd, f)
    for c, flags in (("tadf", ("--balance",)), ("ht-gen", ("--program", "--overlap", "--nroots")),
                     ("ht-read", ("--overlap", "--overlap-method"))):
        for f in flags:
            assert f in GD.NEW_OPTS[c] and (c, f) in GD.FIELD_HINTS, (c, f)
    assert ("orca-read", "files") in GD.FILE_TYPES and "*.hess" in GD.FILE_TYPES[("tadf", "--s1")][0][1]
    assert sum(1 for n in GD.NEWS if n[0] == "2.11") == 6
    from mobility_tool import i18n
    i18n.set_lang("en")
    for s in [GD.LABELS[c] for c in CMDS] + [n[2] for n in GD.NEWS if n[0] == "2.11"] + \
            [v for (c, f), v in GD.FIELD_HINTS.items() if c in CMDS + ("tadf", "ht-gen", "ht-read")] + \
            ["绝热能级 (定义 B)", "跨构型态匹配", "全部态一一对应 (顺序不变)", "自旋–轨道耦合 (平方和开根号)", "TADF 速率",
             "倒置能隙：ΔE_ST = -40 meV (S1 < T1)，tadf 将按细致平衡计算并输出诊断"]:
        assert not i18n._HAN.search(i18n.tr(s)), (s, i18n.tr(s))
    i18n.set_lang("zh")
    from mobility_tool import gui, gui_extras as GX
    gui.CONFIG = TMP / "config.json"
    gui.CONFIG.write_text('{"overview_seen": true}', encoding="utf-8")
    app = gui.App()
    app.sync = True
    try:
        d = app.open_command("dh-energies")
        flags = {f for a, k, v, f in d.widgets}
        assert {"--at-s0", "--at-s1", "--at-t1"} <= flags, flags
        det = {"definition": "B", "geometries": {"S0": {}, "S1": {}, "T1": {}}, "E_from": {"S1": "S1", "T1": "T1"},
               "E_S1": 2.80, "E_T1": 2.84, "compare_S1": {"S0": 2.90, "S1": 2.80, "T1": 2.81},
               "compare_T1": {"S0": 2.95, "S1": 2.86, "T1": 2.84}, "dEST": -0.04}
        (TMP / "energies.json").write_text(json.dumps({"E_S1": 2.80, "E_T1": 2.84, "dEST": -0.04,
                                                       "source": "double-hybrid", "details": det}), encoding="utf-8")
        GX.after_run(d, [TMP / "energies.json"])
        txt = d.text.get("1.0", "end")
        assert abs(d.dh_dest + 0.04) < 1e-12 and "倒置能隙" in txt, txt
        s = app.open_command("state-match")
        flags = {f for a, k, v, f in s.widgets}
        assert {"--a-wfn", "--a-states", "--b-wfn", "--b-states"} <= flags, flags
        sm = {"map_B_to_A": {"S1": "S2", "S2": "S1"}, "pairs": {"S": [
            {"A": "S1", "B": "S2", "overlap": -0.97, "E_A_eV": 3.0, "E_B_eV": 3.1, "composition": [["S2", -0.97]],
             "flags": []},
            {"A": "S2", "B": "S1", "overlap": 0.95, "E_A_eV": 3.4, "E_B_eV": 3.0, "composition": [["S1", 0.95]],
             "flags": []}], "T": []}}
        (TMP / "state_match.json").write_text(json.dumps(sm), encoding="utf-8")
        GX.after_run(s, [TMP / "state_match.json"])
        assert s.sm_pairs == 2 and "S1↔S2" in s.text.get("1.0", "end")
        o = app.open_command("orca-soc")
        (TMP / "x_soc.csv").write_text("singlet,triplet,rss_cm-1,ReZ,ImZ,ReX,ImX,ReY,ImY\nS0,T1,5.1,0,1,0,3,0,4\n"
                                       "S1,T1,0.5,0.3,0,0,0.4,0,0\n", encoding="utf-8")
        GX.after_run(o, [TMP / "x_soc.csv"])
        assert o.soc_rows == 2 and "⟨S1|H_SO|T1⟩ = 0.5 cm⁻¹" in o.text.get("1.0", "end")
        t = app.open_command("tadf")
        assert "--balance" in {f for a, k, v, f in t.widgets}
        (TMP / "tadf.json").write_text(json.dumps({"dE_ST_eV": -0.08, "results": [
            {"T": 300.0, "k_r_S1": 1e7, "k_ISC": 2e3, "k_RISC": 1e6, "invest": {
                "regime": "inverted", "Phi_EL_internal": 0.9, "delayed_share_optical": 0.01}}]}), encoding="utf-8")
        GX.after_run(t, [TMP / "tadf.json"])
        assert t.tadf_regime == "inverted" and "电激发内量子产率 0.90" in t.text.get("1.0", "end")
        app.open_command("orca-read")
    finally:
        app.destroy()
    print("test_gui_v2110 ok")


if __name__ == "__main__":
    main()
