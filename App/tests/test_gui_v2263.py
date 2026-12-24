"""v2.26.3 window of the job packages: forms in both languages, packing from a command window, run, stop, continue."""
import json
import os
import sys
import tempfile
import time
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE.parent), str(HERE)]
os.environ.update(MPLBACKEND="Agg", PYTHONUTF8="1")
HAN = __import__("re").compile(r"[\u4e00-\u9fff]")


def wait(win, cond, limit=90):
    t = time.time()
    while not cond():
        assert time.time() - t < limit, win.text.get("1.0", "end")[-1500:]
        win.update()
        win.pump()
        time.sleep(0.05)


def main():
    from mobility_tool import gui, gui_domains as GD, gui_jobs as GJ, i18n
    from mobility_tool._i18n_table import ZH_EN
    tmp = Path(tempfile.mkdtemp())
    gui.CONFIG = tmp / "config.json"
    gui.CONFIG.write_text('{"overview_seen": true}', encoding="utf-8")
    for c in ("job-pack", "job-run"):
        assert GD.domain_of_command(c).key == "jobs" and ZH_EN[GD.LABELS[c]]
    old = i18n.LANG
    app = gui.App()
    app.sync = True
    try:
        for lang in ("en", "zh"):
            i18n.set_lang(lang)
            for c in ("job-pack", "bulk-run", "film-run"):
                app.__dict__.pop("_cmd_subs", None)
                d = gui.CommandDialog(app, c)
                app.update()
                words = [a.help for a, k, v, f in d.widgets if f in ("--nt", "--max-hours", "--zip", "--md")]
                assert words and all(bool(HAN.search(w)) == (lang == "zh") for w in words), (lang, c, words)
                hints = [gui.FIELD_HINTS_GET(c, f or a.dest) for a, k, v, f in d.widgets]
                assert lang == "zh" or not any(HAN.search(gui.T(h)) for h in hints if h), hints
                nt = next(v for a, k, v, f in d.widgets if f == "--nt")
                assert nt.get() == "auto"
                d.destroy()
        i18n.set_lang("en")
        # packed from a filled-in command window
        d = app.open_command("cif-audit")
        cif = HERE.parent / "examples" / "pentacene.cif"
        next(v for a, k, v, f in d.widgets if a.dest == "cif").var.set(str(cif))
        out = next(v for a, k, v, f in d.widgets if f == "--out")
        (out.var if hasattr(out, "var") else out).set(str(tmp / "audit"))
        root = GJ.pack_command(d, tmp)
        w = app.open_command("job-run")
        assert isinstance(w, GJ.JobWindow) and Path(w.folder.get()) == root and (root / "inputs" / "pentacene.cif").exists()
        w.start(False)
        wait(w, lambda: w.proc is None)
        text = w.text.get("1.0", "end")
        assert "All finished" in text and (root / f"{json.loads((root / 'job.json').read_text())['name']}_upload.zip").exists(), text
        rows = [w.table.item(i, "values")[0] for i in w.table.get_children()]
        assert rows == ["done"], rows
        # stop button
        from mobility_tool import jobpack as JP
        p2 = JP.pack(tmp / "long", commands=[f"kmc {cif} --lam 0.1 --steps 200000 --walkers 20000 --json k.json"], echo=lambda s: None)
        w.set_folder(p2)
        w.start(False)
        wait(w, lambda: "> mobilis kmc" in w.text.get("1.0", "end"))
        w.stop()
        wait(w, lambda: w.proc is None, 40)
        assert [w.table.item(i, "values")[0] for i in w.table.get_children()] == ["stopped"]
        assert not list(p2.glob("*_upload.zip")) and not (p2 / "STOP").exists()
        w.start(True)
        wait(w, lambda: w.proc is None)
        assert "Ready" in w.text.get("1.0", "end")
        if os.environ.get("SHOT"):
            w.set_folder(root)
            w.start(False)
            wait(w, lambda: w.proc is None)
            w.lift()
            w.update()
            time.sleep(0.5)
            w.update()
            os.system(f"import -window root {os.environ['SHOT']}")
    finally:
        i18n.set_lang(old)
        app.destroy()
    print("test_gui_v2263 ok")


if __name__ == "__main__":
    main()
