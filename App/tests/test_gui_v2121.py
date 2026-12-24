# -*- coding: utf-8 -*-
"""v2.13.0 interface: tadf-snap and tadf-ens in the optics domain (group "薄膜无序与延迟荧光"), photo-bench in the
calibration centre; labels, main options, new marks, hints, file filters, news and English texts; the command windows
open with their fields; the result views show the snapshot statistics, the mean rate against the rate at the mean gap
with the stretched exponent, and the k_RISC calibration with the predictions. Only the new parts are tested."""
import json
import os
import sys
import tempfile
from pathlib import Path

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.dirname(HERE))
os.environ.setdefault("MPLBACKEND", "Agg")
TMP = Path(tempfile.mkdtemp())
CMDS = ("tadf-snap", "tadf-ens", "photo-bench")


def main():
    from mobility_tool import gui_domains as GD
    grp = [g for key, *_, groups in GD._RAW if key == "optics" for g in groups if "tadf-ens" in g[2]]
    assert grp and grp[0][0] == "薄膜无序与延迟荧光" and {"tadf-snap", "tadf-ens"} <= set(grp[0][2])
    assert GD.domain_of_command("photo-bench").key == "compare"
    assert any("photo-bench" in g[2] and g[0] == "校准中心" for key, *_, groups in GD._RAW for g in groups)
    for cmd in CMDS:
        assert GD.LABELS[cmd], cmd
        for f in GD.KEY_OPTS[cmd]:
            assert f in GD.NEW_OPTS[cmd] and (cmd, f) in GD.FIELD_HINTS, (cmd, f)
    assert ("tadf-ens", "--exp-trpl") in GD.FILE_TYPES and ("photo-bench", "--predict") in GD.FILE_TYPES
    assert sum(1 for n in GD.NEWS if n[0] == "2.13") == 4
    from mobility_tool import i18n
    i18n.set_lang("en")
    for s in [GD.LABELS[c] for c in CMDS] + [n[2] for n in GD.NEWS if n[0] == "2.13"] + ["薄膜无序与延迟荧光"] + \
            [v for (c, f), v in GD.FIELD_HINTS.items() if c in CMDS] + \
            ["快照上的激发态 (嵌入)", "k_RISC：按平均 ΔE_ST 代入", "拉伸指数 β", "模型 / 新分子", "覆盖率"]:
        assert not i18n._HAN.search(i18n.tr(s)), (s, i18n.tr(s))
    i18n.set_lang("zh")
    from mobility_tool import gui, gui_extras as GX
    gui.CONFIG = TMP / "config.json"
    gui.CONFIG.write_text('{"overview_seen": true}', encoding="utf-8")
    app = gui.App()
    app.sync = True
    try:
        d = app.open_command("tadf-snap")
        flags = {f for a, k, v, f in d.widgets}
        assert {"--gro", "--species", "--res", "--embed", "--read"} <= flags, flags
        (TMP / "snapshots_states.csv").write_text("site,frame,S1,T1,T2,dEST,soc_s1t1,soc_s1t2,fosc\n"
                                                  "0,0,2.9,2.8,3.0,0.10,0.4,1.0,0.1\n0,1,2.92,2.8,3.0,0.12,0.5,1.0,0.1\n",
                                                  encoding="utf-8")
        GX.after_run(d, [TMP / "snapshots_states.csv"])
        assert d.snap_n == 2 and "ΔE_ST = 110 ± 10 meV" in d.text.get("1.0", "end")
        e = app.open_command("tadf-ens")
        flags = {f for a, k, v, f in e.widgets}
        assert {"", "--nominal", "--gap-mean", "--exp-trpl"} <= flags, flags
        (TMP / "ens.json").write_text(json.dumps({
            "jensen_ratio": 1.8, "k_RISC_at_mean": 1e5, "k_RISC_mean": 1.8e5, "k_RISC_app": 6e4,
            "tau_delayed_s": 2e-5, "tau_delayed_single_s": 8e-6, "gap_mean_eV": 0.1, "gap_sigma_eV": 0.03,
            "kww": {"beta": 0.62, "tau_mean_s": 1.5e-5}, "trpl_compare": {"kww_exp": {"beta": 0.7, "tau_mean_s": 1.2e-5},
                                                                          "rms_log10": 0.12}}), encoding="utf-8")
        GX.after_run(e, [TMP / "ens.json"])
        txt = e.text.get("1.0", "end")
        assert e.ens_ratio == 1.8 and e.ens_beta == 0.62 and "1.80 倍" in txt and "β = 0.62" in txt, txt
        p = app.open_command("photo-bench")
        flags = {f for a, k, v, f in p.widgets}
        assert {"--list", "--calibrate", "--predict", "--calc"} <= flags, flags
        loo = {"mae": 0.3, "within3": 0.7}
        (TMP / "pb.json").write_text(json.dumps({
            "quantity": "k_RISC", "n_train": 27, "selected": "ridge", "baseline_kind": "marcus",
            "models": {"raw": {"loo": {"mae": 1.1, "within3": 0.2}, "loo_coverage": 0.8},
                       "ridge": {"loo": loo, "loo_coverage": 0.8}},
            "predictions": [{"name": "new", "mu_pred": 3e5, "lo": 2e4, "hi": 4e6}]}), encoding="utf-8")
        GX.after_run(p, [TMP / "pb.json"])
        txt = p.text.get("1.0", "end")
        assert p.pb_selected == "ridge" and "12.59 → 2.00" in txt, txt
    finally:
        app.destroy()
    print("test_gui_v2121 ok")


if __name__ == "__main__":
    main()
