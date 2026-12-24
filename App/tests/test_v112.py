# -*- coding: utf-8 -*-
"""v1.69.0: transport-regime diagnosis as a gate for the mobility methods, and the benchmark / diagnostics summary.

Independent checks: the status of every method family in the four regimes (with and without the probabilities of
--uq), the warnings that lower "ok" to "caution", the combination over carriers; the coupling statistics of the
summary recover an exact scale factor (r = 1, error 0), CSV round trips of compare-ti and kmc-validate, the
classification of result files, the 2×2 figure and the error table; bench-summary in both languages; with a display,
the real window: diagnosis of pentacene, greyed-out menu entries, the guard of the command dialogs, the override,
the banner of the Marcus page and the benchmark page."""
import csv
import json
import os
import subprocess
import sys
import tempfile
from pathlib import Path

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
sys.path.insert(0, ROOT)
sys.path.insert(0, HERE)
os.environ["PYTHONIOENCODING"] = "utf-8"  # _WINENV
os.environ.setdefault("MOBILIS_LANG", "en")
os.environ.setdefault("MPLBACKEND", "Agg")

from mobility_tool import benchpanel as BP  # noqa: E402
from mobility_tool import methodgate as MG  # noqa: E402

TMP = Path(tempfile.mkdtemp())


def carrier(r, s=None, J=50.0, inter=0.5, regime=None, uq=None):
    if regime is None:
        regime = ("hopping" if r < 0.6 else "intermediate (x)" if r < 1.5 else
                  "band-like (weak dynamic disorder)" if (s is not None and s < 0.1) else "transient localization")
    c = {"J_max_meV": J, "pair_of_J_max": 1, "two_J_over_lambda": r, "sigma_rel": s, "interlayer_ratio": inter,
         "regime": regime, "command": "", "warnings": []}
    if uq:
        c["uq"] = {"probabilities": uq, "two_J_over_lambda_median": r, "two_J_over_lambda_90": [0.8 * r, 1.2 * r]}
    return c


def diag(h, e, T=300.0):
    return {"cif": "x.cif", "T": T, "Z": 2, "lambda": {"hole": 0.1, "electron": 0.15}, "pairs": [],
            "carriers": {"hole": h, "electron": e}}


def st(g, name):
    return MG.status_of(g, name)["status"]


def check_gate():
    # hopping crystal (both carriers), small J: Marcus fine, TLT and band theory not
    g = MG.gate(diag(carrier(0.3, 0.2, J=20), carrier(0.2, 0.2, J=15)))
    assert st(g, "kmc") == st(g, "mobility") == st(g, "迁移率") == MG.OK
    assert st(g, "tlt") == MG.UNSUITABLE and st(g, "dp") == MG.UNSUITABLE
    assert st(g, "diagnose") == st(g, "kmc-validate") == MG.OK
    assert MG.is_blocked(g, "tlt") and not MG.is_blocked(g, "tlt", override=True) and not MG.is_blocked(g, "kmc")
    assert MG.status_of(g, "tadf") is None and not MG.is_blocked(g, "tadf") and not MG.is_blocked(None, "kmc")
    # band-like: deformation potential fine, hopping not, TLT tends to band transport (ok)
    g = MG.gate(diag(carrier(3.0, 0.05), carrier(2.5, 0.06)))
    assert st(g, "dp") == MG.OK and st(g, "kmc") == MG.UNSUITABLE and st(g, "tlt") == MG.OK
    # transient localization with sizeable dynamic disorder: band theory unsuitable
    g = MG.gate(diag(carrier(2.0, 0.4), carrier(2.0, 0.4)))
    assert st(g, "tlt") == MG.OK and st(g, "dp") == MG.UNSUITABLE and st(g, "kmc") == MG.UNSUITABLE
    # undecided range: hopping and TLT both "caution"
    g = MG.gate(diag(carrier(1.0, 0.3), carrier(1.0, 0.3)))
    assert st(g, "kmc") == st(g, "tlt") == MG.CAUTION and st(g, "dp") == MG.UNSUITABLE
    # probabilities of --uq decide when present (0.37 hopping → caution, 0.0 → unsuitable, 0.95 → ok)
    h = carrier(2.0, 0.44, uq={"hopping": 0.0, "transient localization": 1.0, "band-like": 0.0})
    e = carrier(1.05, 0.31, uq={"hopping": 0.37, "transient localization": 0.63, "band-like": 0.0})
    g = MG.gate(diag(h, e))
    assert st(g, "kmc") == MG.CAUTION and st(g, "tlt") == MG.OK            # best of the two carriers
    assert MG.gate(diag(h, e), ("hole",))["commands"]["kmc"]["status"] == MG.UNSUITABLE
    assert MG.gate(diag(h, e), ("electron",))["commands"]["kmc"]["status"] == MG.CAUTION
    e2 = carrier(0.4, 0.2, uq={"hopping": 0.95, "transient localization": 0.05, "band-like": 0.0}, J=20)
    assert MG.gate(diag(h, e2), ("electron",))["commands"]["kmc"]["status"] == MG.OK
    # warnings: J_max > 2kT in the hopping range, weak interlayer coupling (3D tensor only), σ_J/|J| > 1
    g = MG.gate(diag(carrier(0.5, 0.2, J=60), carrier(0.5, 0.2, J=60)))
    assert st(g, "kmc") == MG.CAUTION and "2k_BT" in g["commands"]["kmc"]["reason"]
    g = MG.gate(diag(carrier(0.3, 0.2, J=20, inter=0.05), carrier(0.3, 0.2, J=20, inter=0.05)))
    assert st(g, "mobility3d") == MG.CAUTION and st(g, "mobility2d") == MG.OK
    g = MG.gate(diag(carrier(0.3, 1.4, J=20), carrier(0.3, 1.4, J=20)))
    assert st(g, "kmc") == MG.CAUTION and st(g, "hopping") == MG.OK      # ⟨J²⟩ rates are the remedy
    # the reasons name both carriers and the ratios; rows ordered ok → caution → unsuitable
    rows = MG.table_rows(MG.gate(diag(h, e)), {"kmc": "KMC"})
    assert [MG.RANK[r[3]] for r in rows] == sorted(MG.RANK[r[3]] for r in rows)
    k = next(r for r in rows if r[0] == "kmc")
    assert k[1] == "KMC" and "空穴" in k[4] and "电子" in k[4] and "2|J|/λ = 2.00" in k[4]
    try:
        MG.gate({"T": 300, "carriers": {}})
        raise AssertionError("empty diagnosis accepted")
    except ValueError:
        pass
    # regime text of diagnose
    assert MG.regime_key("intermediate (hopping limit 2|J|/λ = 1 within the EHT uncertainty)") == "intermediate"
    assert MG.regime_key("band-like (weak dynamic disorder)") == "band-like"
    # the comparison page (compare._verdict) uses the same 2J/λ thresholds as diagnose and the gate
    from mobility_tool import compare as CMP
    for r, hop, tlt in ((0.5, "适用", "边界"), (1.2, "边界", "边界"), (1.6, "不适用", "适用")):
        reg = {"ratio_2J_lam": r, "sigma_kT": 0.0, "sigmaJ_rel": 0.3}
        assert CMP._verdict("kmc_marcus", reg)[0] == hop and CMP._verdict("tlt", reg)[0] == tlt, r
        g = MG.gate(diag(carrier(r, 0.3, J=20), carrier(r, 0.3, J=20)))
        assert {"适用": MG.OK, "边界": MG.CAUTION, "不适用": MG.UNSUITABLE}[hop] == st(g, "kmc"), r
    print("gate ok")


def check_bench():
    from mobility_tool.validation import write_csv
    k = 2.5
    rng = np.random.default_rng(1)
    dft_h, dft_e = rng.uniform(5, 80, 6), rng.uniform(5, 60, 6)
    rows = [{"label": f"G{i + 1}", "multiplicity": 2, "EHT": {"hole": dft_h[i] / k, "electron": -dft_e[i] / k},
             "Gaussian": {"hole": dft_h[i], "electron": dft_e[i]}, "ADF": None} for i in range(6)]
    d = TMP / "study"
    (d / "al" / "pen").mkdir(parents=True)
    BP.write_ticompare_csv(rows, d / "dimers_ticompare.csv")
    back = BP.read_ticompare_csv(d / "dimers_ticompare.csv")
    assert back[0]["ADF"] is None and abs(back[2]["Gaussian"]["hole"] - dft_h[2]) < 1e-3
    s = BP.coupling_stats(back)["Gaussian"]
    for car in ("hole", "electron"):
        assert abs(s[car]["scale_k"] - k) < 1e-3 and abs(s[car]["pearson_r"] - 1) < 1e-6
        assert s[car]["mean_rel_err_after_scaling"] < 1e-4 and s[car]["n"] == 6
    kv = [("A chain", 1.0, 1.02, 0.01, 2.0, 2.0), ("B 2D", 0.5, 0.49, 0.01, -2.0, -1.0)]
    write_csv(kv, d / "kmcv.csv")
    assert BP.read_kmcv_csv(d / "kmcv.csv")[1][5] == -1.0
    u = {"mean": 50.0, "std": 20.0, "std_lo": 19.0, "std_hi": 21.5, "mean_lo": 49, "mean_hi": 51, "std_rel": 0.06}
    state = {"name": "pen", "pairs": [1, 2], "centers": {}, "history": [
        [{"gid": 1, "n": 10, "hole": u, "electron": u}],
        [{"gid": 1, "n": 24, "hole": u, "electron": dict(u, std=12.0, std_lo=11.0, std_hi=13.5)}, {"gid": 2, "n": 30, "hole": u}]]}
    (d / "al" / "pen" / "pen.json").write_text(json.dumps(state), encoding="utf-8")
    dg = diag(carrier(2.0, 0.44, uq={"hopping": 0.0, "transient localization": 1.0, "band-like": 0.0}),
              carrier(1.05, 0.31, uq={"hopping": 0.37, "transient localization": 0.63, "band-like": 0.0}))
    dg["pairs"] = [{"gid": 1, "r": 4.8, "vector": [1, 0, 0], "mult": 2, "J_hole": 90.0, "sigma_hole": 36.0,
                    "J_electron": 68.0, "sigma_electron": 19.0}]
    (d / "pen_diagnose.json").write_text(json.dumps(dg), encoding="utf-8")
    (d / "unrelated.json").write_text(json.dumps({"a": 1}), encoding="utf-8")
    (d / "other.csv").write_text("x,y\n1,2\n", encoding="utf-8")
    data = BP.collect(d)
    assert [len(data[k_]) for k_ in ("diagnose", "al", "ticompare", "kmc_validate")] == [1, 1, 1, 1]
    post = BP.al_posterior(state)                                   # last round only
    assert len(post) == 3 and post[1][4] == 12.0
    tab = BP.error_table(data)
    cats = {r[0] for r in tab}
    assert cats == {"couplings", "sigma_V", "kmc", "regime", "reference"}
    kk = [r for r in tab if r[1] == "EHT vs Gaussian: scale factor k" and r[2] == "hole"][0]
    assert kk[3] == f"{k:.3f}"
    assert any(r[1] == "largest |z| of all tests" and r[3] == "2.00" for r in tab)
    BP.write_table(tab, d / "t.csv")
    assert next(csv.reader(open(d / "t.csv", encoding="utf-8-sig"))) == BP.TABLE_COLS
    fig = BP.figure(data, d / "sum.png")
    assert (d / "sum.png").stat().st_size > 20000 and len(fig.axes) == 4
    BP.figure({}, d / "empty.pdf")                                  # nothing found: still a figure with hints
    nodft = dict(data, ticompare=[], al=[])
    BP.figure(nodft, d / "nodft.svg")
    try:
        BP.collect(d / "missing")
        raise AssertionError("missing folder accepted")
    except FileNotFoundError:
        pass
    # command line, both languages
    for lang in ("en", "zh"):
        env = dict(os.environ, MOBILIS_LANG=lang, PYTHONIOENCODING="utf-8", MPLBACKEND="Agg")
        r = subprocess.run([sys.executable, "-m", "mobility_tool", "bench-summary", str(d), "--out",
                            str(d / f"cli_{lang}")], cwd=ROOT, capture_output=True, text=True, encoding="utf-8",
                           env=env, timeout=300)
        assert r.returncode == 0, r.stderr[-2000:]
        assert (d / f"cli_{lang}.png").is_file() and (d / f"cli_{lang}_errors.csv").is_file()
        assert "pen_diagnose.json" in r.stdout
    print("bench ok")
    return d


def check_gui(study):
    try:
        import tkinter as tk
    except ImportError:
        print("gui skipped (no tkinter)")
        return
    if sys.platform.startswith("linux") and not os.environ.get("DISPLAY"):
        print("gui skipped (no display)")
        return
    try:
        tk.Tk().destroy()
    except tk.TclError:
        print("gui skipped (no window)")
        return
    from mobility_tool import gui
    from mobility_tool import gui_bench as GB
    gui.CONFIG = TMP / "config.json"
    errors, asked = [], []
    gui._messagebox.showerror = lambda t, m, **k: errors.append(f"{t}: {m}")
    gui._messagebox.showinfo = lambda *a, **k: None
    gui._messagebox.askyesno = lambda *a, **k: asked.append(a) or False
    app = gui.App()
    app.sync = True
    app.config_data["workdir"] = str(study)
    try:
        app.update()
        cif = os.path.join(ROOT, "examples", "pentacene.cif")
        app.struct_tab.open_path(cif)
        assert app.gate is None and "①" in str(app._diag_btn.cget("text"))
        assert app.mob_tab.gate_lab.cget("text")                       # hint to diagnose first
        dlg = GB.DiagnoseDialog.open(app)
        assert dlg.cif.var.get() == cif
        dlg.lam_h.set("0.06")         # v2.14.1: clear TL case (with 0.092 the 19-crystal EHT error leaves P(TL) < 0.9)
        dlg.lam_e.set("0.13")
        dlg.phon.set(False)                                            # fast: no lattice dynamics
        dlg.cars.set("仅空穴")
        dlg.run()
        assert not errors, errors
        assert app.gate is not None and app.gate["carriers"] == ["hole"]
        assert (study / "pentacene_diagnose.json").is_file()
        assert len(dlg.tree.get_children()) == len(MG.FAMILY)
        assert MG.is_blocked(app.gate, "kmc")
        # the real menu: KMC greyed out with the mark, TLT enabled
        found = {}
        menubar = app.nametowidget(app["menu"])
        def walk(m):
            for i in range((m.index("end") or -1) + 1):
                if m.type(i) == "cascade":
                    walk(app.nametowidget(m.entrycget(i, "menu")))
                elif m.type(i) == "command":
                    found[m.entrycget(i, "label")] = str(m.entrycget(i, "state"))
        walk(menubar)
        kmc = [v for k_, v in found.items() if "晶体 KMC 迁移率" in k_]
        tlt = [(k_, v) for k_, v in found.items() if "瞬态局域化 (TLT) 迁移率" in k_]
        assert kmc == ["disabled"], kmc
        assert tlt and tlt[0][1] == "normal" and "✓" in tlt[0][0], tlt
        assert any(k_.startswith("诊断结果") for k_ in found)
        # guard of the command dialogs: refused (askyesno → False), allowed after the override
        assert app.open_command("kmc") is None and asked
        assert str(app.mob_tab.compute_btn.cget("state")) == "disabled"
        assert "✗" in app.mob_tab.gate_lab.cget("text")
        app.gate_override.set(True)
        GB.refresh(app)
        assert str(app.mob_tab.compute_btn.cget("state")) == "normal"
        assert GB.allow(app, "kmc")
        app.gate_override.set(False)
        # both carriers: electron borderline → KMC no longer greyed
        dlg.cars.set("两种载流子")
        dlg.apply_cars()
        assert not MG.is_blocked(app.gate, "kmc") and str(app.mob_tab.compute_btn.cget("state")) == "normal"
        # v1.69.0 bug (Windows): the window closed while the diagnosis runs → the result arrives for a destroyed
        # Treeview. Closing now hides the window; a destroyed one is skipped and the next open makes a new one.
        dlg.protocol("WM_DELETE_WINDOW")
        app.tk.call(dlg.protocol("WM_DELETE_WINDOW"))
        assert dlg.winfo_exists() and GB.DiagnoseDialog.open(app) is dlg
        jobs = []
        app.run_bg = lambda label, work, done: jobs.append((work, done))
        dlg.run()
        dlg.destroy()
        work, done = jobs.pop()
        app.gate = None
        done(work())                                                   # must not raise TclError
        assert app.gate is not None and not errors, errors
        del app.run_bg
        dlg = GB.DiagnoseDialog.open(app)
        assert dlg.winfo_exists() and len(dlg.tree.get_children()) == len(MG.FAMILY)
        # a new structure resets the diagnosis
        app.struct_tab.open_path(cif)
        assert app.gate is None and str(app.mob_tab.compute_btn.cget("state")) == "normal"
        # benchmark page
        tab = app.show_page("基准/诊断")
        tab.folder.var.set(str(study))
        tab.scan()
        assert not errors, errors
        assert tab.data["diagnose"] and len(tab.plot.fig.axes) == 4
        assert "kmc" in tab.text.get("1.0", "end")
        gui.i18n.set_lang("en")
        try:
            GB.DiagnoseDialog.open(app).show()
        finally:
            gui.i18n.set_lang("zh")
        assert not errors, errors
    finally:
        app.destroy()
    print("gui ok")


if __name__ == "__main__":
    check_gate()
    study = check_bench()
    check_gui(study)
    print("test_v112 ok")
