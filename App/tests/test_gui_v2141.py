# -*- coding: utf-8 -*-
"""v2.14.1 interface: diagnose --eht-scale in the command window (marked new, field hint), the coupling scale of the
diagnosis window (default bench; hc4 reaches the diagnose result; a wrong value is refused before the run), news
entries and English for the new texts. Only the new parts are tested."""
import os
import sys
import tempfile
from pathlib import Path

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
sys.path.insert(0, ROOT)
os.environ.setdefault("MPLBACKEND", "Agg")
TMP = Path(tempfile.mkdtemp())


def main():
    from mobility_tool import gui_domains as GD
    assert "--eht-scale" in GD.NEW_OPTS["diagnose"] and ("diagnose", "--eht-scale") in GD.FIELD_HINTS
    news = [n for n in GD.NEWS if n[0] == "2.14.1"]
    assert [n[1] for n in news] == ["diagnose", "eht-scale-fit"]
    assert "2.27" in GD.FIELD_HINTS[("crystal-bench", "--eht-scale")] and "hc4" in GD.FIELD_HINTS[("cif-audit", "--eht-scale")]
    from mobility_tool import i18n
    from mobility_tool import gui                           # before gui_bench (circular import)
    from mobility_tool import gui_bench as GB
    i18n.set_lang("en")
    texts = [n[2] for n in news] + [GD.FIELD_HINTS[(c, "--eht-scale")] for c in ("diagnose", "crystal-bench", "cif-audit")] + \
        ["EHT 耦合缩放", "bench = 19 个晶体 B3LYP 校准 (k_h 2.27, k_e 2.67)；hc4 = 2.14.0 及以前 (2.87 / 2.14)；"
                       "也可填 'k_h,k_e' 或模型 JSON 路径"]
    for s in texts:
        assert not i18n._HAN.search(i18n.tr(s)), (s, i18n.tr(s))
    i18n.set_lang("zh")
    assert GB.SCALE_CHOICES[0] == "bench" and "hc4" in GB.SCALE_CHOICES

    errors = []
    gui.CONFIG = TMP / "config.json"
    gui.CONFIG.write_text('{"overview_seen": true}', encoding="utf-8")
    gui._messagebox.showerror = lambda *a, **k: errors.append(a)
    gui._messagebox.showinfo = lambda *a, **k: None
    app = gui.App()
    app.sync = True
    app.config_data["workdir"] = str(TMP)
    try:
        d = app.open_command("diagnose")
        flags = {f for a, k, v, f in d.widgets}
        assert "--eht-scale" in flags, flags
        val = [v for a, k, v, f in d.widgets if f == "--eht-scale"][0]
        assert val.get() == "bench"
        d.destroy()
        cif = os.path.join(ROOT, "tests", "data", "naphthalene_benchmark.cif")
        dlg = GB.DiagnoseDialog.open(app)
        assert dlg.scale.get() == "bench"
        dlg.cif.var.set(cif)
        dlg.lam_h.set("0.187")
        dlg.lam_e.set("0.255")
        dlg.phon.set(False)
        dlg.uq.set(False)
        dlg.scale.set("hc4")
        dlg.run()
        assert not errors, errors
        assert app.diag["eht_scale"]["hole"] == 2.87 and not app.diag["eht_scale"]["default"]
        assert "--eht-scale hc4" in app.diag["carriers"]["hole"]["command"]
        assert "k_h = 2.87" in dlg.text.get("1.0", "end")
        dlg.scale.set("bench")
        dlg.run()
        assert app.diag["eht_scale"]["default"] and app.diag["eht_scale"]["electron"] == 2.67
        dlg.scale.set("abc")
        try:
            dlg.run()
            raise AssertionError("wrong scale accepted")
        except ValueError as e:
            assert "--eht-scale" in str(e)
        assert app.diag["eht_scale"]["default"]                 # the earlier result is kept
        i18n.set_lang("en")
        try:
            GB.DiagnoseDialog.open(app).show()
        finally:
            i18n.set_lang("zh")
        assert not errors, errors
    finally:
        app.destroy()
    print("gui ok")


if __name__ == "__main__":
    main()
