# -*- coding: utf-8 -*-
"""v2.25 interface of the multi-resonance TADF tools: groups, labels, hints, English texts, forms, and the result views
filled by real runs of the commands on synthetic outputs."""
import json
import os
import sys
import tempfile
from pathlib import Path

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path[:0] = [os.path.dirname(HERE), HERE]
os.environ.setdefault("MPLBACKEND", "Agg")
TMP = Path(tempfile.mkdtemp())
os.environ["MRTADF_KEEP"] = str(TMP)
NEW = ("dh-decomp", "dh-check", "triplet-minima", "spin-frag", "carrier-fig")


def check_tables():
    from mobility_tool import gui_domains as GD, i18n
    from mobility_tool.gui import CommandTab
    subs = CommandTab._subparsers()
    for c in NEW:
        assert GD.LABELS[c] and GD.domain_of_command(c), c
    cmds = NEW + ("dh-energies", "risc-rank", "eqe-series", "state-track")
    for c in cmds:
        have = {f for a in subs[c][0]._actions for f in a.option_strings or [a.dest]}
        assert set(GD.KEY_OPTS[c]) <= have, (c, set(GD.KEY_OPTS[c]) - have)
        assert any(n[0] == "2.25.0" and n[1] == c for n in GD.NEWS), c
    kinds = {(c, a.dest): CommandTab._kind(a) for c in cmds for a in subs[c][0]._actions}
    assert kinds["dh-energies", "methods"] == kinds["risc-rank", "methods"] == "file"
    i18n.set_lang("en")
    for s in [GD.LABELS[c] for c in cmds] + [n[2] for n in GD.NEWS if n[0] == "2.25.0"] + \
            [v for (c, f), v in GD.FIELD_HINTS.items() if c in cmds]:
        assert not i18n._HAN.search(i18n.tr(s)), (s, i18n.tr(s))
    i18n.set_lang("zh")


def main():
    check_tables()
    import test_mrtadf as T
    T.test_methods()
    T.test_single_and_reference()
    T.test_rank()
    T.test_minima()
    T.test_check()
    T.test_spin()
    T.cli("dh-decomp", "t.csv", "--out", "dd")
    r = json.loads((TMP / "dd.json").read_text(encoding="utf-8"))
    assert len(r["molecules"]) == 8 and r["molecules"][0]["molecule"] == "M1 wB2GP-PLYP"
    rec = json.loads((TMP / "dd_run.json").read_text(encoding="utf-8"))
    assert rec["command"].endswith("dh-decomp t.csv --out dd") and len(rec["inputs_sha256"]) == 9, rec
    from mobility_tool import gui, gui_extras as GX, i18n
    gui.CONFIG = TMP / "config.json"
    gui.CONFIG.write_text('{"overview_seen": true}', encoding="utf-8")
    errors = []
    gui._messagebox.showerror = lambda t, m, **k: errors.append(f"{t}: {m}")
    for lang in ("zh", "en"):
        i18n.set_lang(lang)
        gui.CONFIG.write_text(json.dumps({'overview_seen': True, 'lang': lang}), encoding='utf-8')
        app = gui.App()
        app.sync = True
        app.config_data["workdir"] = str(TMP)
        try:
            for c, f, n, word in (("dh-energies", "cmp", 8, ("泛函", "functional")), ("dh-decomp", "dd", 8, ("(D)", "(D)")),
                                  ("dh-check", "chk", 3, ("错误", "errors")), ("triplet-minima", "tm", 1, ("更低", "lower")),
                                  ("spin-frag", "sf", 2, ("93%", "93%")), ("risc-rank", "rk", 6, ("随机", "chance"))):
                d = app.open_command(c)
                assert not (set(a.option_strings[0] for a, *_ in d.widgets if a.option_strings) & {None})
                GX.after_run(d, [TMP / (f + ".json"), TMP / (f + "_run.json")])
                txt = d.text.get("1.0", "end")
                assert word[lang == "en"] in txt, (c, lang, txt)
                assert len(d.res_rows) == n, (c, d.res_rows)
                if lang == "en":
                    top = [x.cget("text") for x in d.res.winfo_children() if x.winfo_class() == "TLabelframe"]
                    assert top and not i18n._HAN.search(" ".join(top) + txt), (c, top, txt)
            # a run from the form
            d = app.open_command("carrier-fig")
            w = {(f or a.dest): v for a, k, v, f in d.widgets}
            (TMP / "c.csv").write_text("molecule,lambda_h_eV,lambda_e_eV\nA,0.1,0.2\nB,0.2,0.1\n", encoding="utf-8")
            w["table"].var.set(str(TMP / "c.csv"))
            w["--out"].var.set(f"c_{lang}.png")
            argv = d.argv()
            assert argv[0] == "carrier-fig" and str(TMP / "c.csv") in argv, argv
            d.run()
            assert any(p.name == f"c_{lang}.png" for p in TMP.rglob("*.png")), d.text.get("1.0", "end")
            assert not errors, errors
        finally:
            app.destroy()
    i18n.set_lang("zh")


if __name__ == "__main__":
    main()
    print("test_gui_mrtadf ok")
