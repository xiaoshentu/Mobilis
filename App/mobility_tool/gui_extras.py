"""Finding and discovering functions (v1.75): a search window over every page and command (Ctrl+K), the "what is
new" window built from gui_domains.NEWS, and small helpers of the command windows (open the output folder, list the
files a run wrote, remember the last values of a command)."""
import os
import re
import subprocess
import sys

from pathlib import Path

from .gui import PALETTE, T, safe, tk, ttk


# ---------------------------------------------------------------------------------------------- helpers
def open_folder(path):
    """Open a folder in the file manager of the system."""
    p = Path(path)
    if not p.exists():
        raise FileNotFoundError(f"文件夹不存在：{p}")
    if p.is_file():
        p = p.parent
    if sys.platform.startswith("win"):
        os.startfile(str(p))  # noqa: S606
    elif sys.platform == "darwin":
        subprocess.Popen(["open", str(p)])
    else:
        subprocess.Popen(["xdg-open", str(p)])


def open_file(path):
    """Open a file with the program the system associates with it."""
    p = Path(path)
    if not p.is_file():
        raise FileNotFoundError(f"文件不存在：{p}")
    if sys.platform.startswith("win"):
        os.startfile(str(p))  # noqa: S606
    elif sys.platform == "darwin":
        subprocess.Popen(["open", str(p)])
    else:
        subprocess.Popen(["xdg-open", str(p)])


REF_DOC = next(iter(sorted((Path(__file__).resolve().parent.parent / "docs" / "benchmark").glob("*.md"))),
               Path("docs/benchmark/README.md"))


def new_files(dirs, t0, limit=40):
    """Files written in `dirs` (not recursive) since t0, newest first."""
    out = []
    for d in {Path(x) for x in dirs if x}:
        try:
            out += [q for q in d.iterdir() if q.is_file() and q.stat().st_mtime >= t0 - 1]
        except OSError:
            continue
    return sorted(set(out), key=lambda q: -q.stat().st_mtime)[:limit]


def remember(app, name, values):
    """Last values of a command window: {dest: value}; kept in the configuration."""
    from .gui import save_config
    store = app.config_data.setdefault("cmd_last", {})
    store[name] = values
    if len(store) > 200:                               # keep the configuration small
        for k in list(store)[:-200]:
            store.pop(k, None)
    try:
        save_config(app.config_data)
    except Exception:  # noqa: BLE001
        pass


def recall(app, name):
    return dict(app.config_data.get("cmd_last", {}).get(name, {}))


# ---------------------------------------------------------------------------------------------- search
def search_entries(app):
    """[(kind, key, label, domain title, group)] for every interactive page and command of the interface."""
    from .gui_domains import DOMAINS, LABELS, page_title
    subs = app.__dict__.get("_cmd_subs")
    if subs is None:
        from .gui import CommandTab
        subs = app._cmd_subs = CommandTab._subparsers()
    rows, seen = [], set()
    for d in DOMAINS:
        for grp, pages, cmds in d.groups:
            for pg in pages:
                if pg not in seen:
                    rows.append(("page", pg, page_title(pg), d.title, grp))
                    seen.add(pg)
            for c in cmds:
                if c in subs and c not in seen:
                    rows.append(("cmd", c, LABELS.get(c, c), d.title, grp))
                    seen.add(c)
    for c in sorted(subs):
        if c not in seen and c != "gui":
            rows.append(("cmd", c, LABELS.get(c, c), "", ""))
    if "结构/晶体" not in seen:
        rows.append(("page", "结构/晶体", page_title("结构/晶体"), "结构与建模", "晶体结构与二聚体"))
    return rows


def match(rows, query, helps=None):
    """Rows whose name, label (Chinese or English), group or help contain every word of the query; best first."""
    q = [w for w in query.lower().split() if w]
    if not q:
        return list(rows)
    helps = helps or {}
    scored = []
    for r in rows:
        kind, key, label, dom, grp = r
        names = f"{key} {label} {T(label)}".lower()
        extra = f"{dom} {T(dom)} {grp} {T(grp)} {helps.get(key, '')}".lower()
        if all(w in names or w in extra for w in q):
            score = sum(2 if w in names else 1 for w in q) + (1 if names.startswith(q[0]) or key.startswith(q[0])
                                                                else 0)
            scored.append((-score, label, r))
    return [r for _, _, r in sorted(scored)]


from .gui_screen import ScreenWindow


class SearchWindow(ScreenWindow):
    """Find a function by name: type, ↑ ↓ to choose, Enter to open (pages and command windows)."""

    @classmethod
    def open(cls, app):
        w = getattr(app, "_search_win", None)
        try:
            if w is not None and w.winfo_exists():
                w.deiconify()
                w.lift()
                w.entry.focus_set()
                w.entry.select_range(0, "end")
                return w
        except Exception:  # noqa: BLE001
            pass
        app._search_win = cls(app)
        return app._search_win

    def __init__(self, app):
        super().__init__(app)
        self.app = app
        self.title(T("查找功能") + " — Mobilis")
        try:
            from .theme import px
            self.geometry(f"{min(px(1050),int(self.winfo_screenwidth()*.91))}x{min(px(590),int(self.winfo_screenheight()*.85))}")
            self.configure(background=PALETTE["bg"])
            self.transient(app)
        except Exception:  # noqa: BLE001
            pass
        self.rows = search_entries(app)
        subs = app._cmd_subs
        self.helps = {k: (h or "") for k, (p, h) in subs.items()}
        self.flags = {}
        for k, (p, h) in subs.items():
            try:
                self.flags[k] = " ".join(o.lstrip("-") for a in p._actions for o in a.option_strings)
            except Exception:  # noqa: BLE001
                self.flags[k] = ""
        self.search_text = {k: f"{h} {self.flags.get(k, '')}" for k, h in self.helps.items()}
        top = ttk.Frame(self, padding=10)
        top.pack(fill="x")
        header = ttk.Frame(top)
        header.pack(fill="x")
        self.screen_control(header, True)
        hint = ttk.Label(header, text="输入功能名称、命令名或关键词 (中文 / 英文均可)，回车打开", wraplength=400)
        hint.pack(side="left", expand=True, fill="x")
        hint.bind("<Configure>", lambda e: hint.configure(wraplength=max(60,e.width-6)))
        self.q = tk.StringVar()
        self.entry = ttk.Entry(top, textvariable=self.q)
        self.entry.pack(fill="x", pady=(4, 0))
        cols = ("label", "where", "cmd")
        self.help = ttk.Label(self, text="", foreground=PALETTE["muted"], wraplength=680, padding=(10, 0, 10, 8))
        self.help.pack(side="bottom", fill="x")
        self.help.bind("<Configure>",lambda e:self.help.configure(wraplength=max(80,e.width-24)))
        results = ttk.Frame(self)
        results.pack(fill="both", expand=True, padx=10, pady=(0,6))
        results.columnconfigure(0, weight=1)
        results.rowconfigure(0, weight=1)
        self.tree = ttk.Treeview(results, columns=cols, show="headings", height=10)
        for c, t_, w in (("label", "功能", 260), ("where", "位置", 300), ("cmd", "命令", 140)):
            self.tree.heading(c, text=t_)
            from tkinter import font
            from .theme import px
            f = font.nametofont("TkDefaultFont")
            samples = [T(row[2]) if c=="label" else (T(row[3])+" › "+T(row[4])+"  ("+T("页面")+")" if c=="where" else row[1]) for row in self.rows]
            need = max([px(w)]+[(f.measure(item) or 0)+26 for item in set(samples)])
            self.tree.column(c, width=need, minwidth=need, stretch=c!="cmd")
        self.tree.grid(row=0,column=0,sticky="nsew")
        vb = ttk.Scrollbar(results,orient="vertical",command=self.tree.yview)
        hb = ttk.Scrollbar(results,orient="horizontal",command=self.tree.xview)
        vb.grid(row=0,column=1,sticky="ns")
        hb.grid(row=1,column=0,sticky="ew")
        self.tree.configure(yscrollcommand=vb.set,xscrollcommand=hb.set)
        try:
            self.q.trace_add("write", lambda *a: self.refresh())
        except Exception:  # noqa: BLE001
            pass
        for seq, fn in (("<Return>", lambda e: self.choose()),
                        ("<Down>", lambda e: self.move(1)), ("<Up>", lambda e: self.move(-1))):
            self.bind(seq, fn)
        self.tree.bind("<Double-1>", lambda e: self.choose())
        self.tree.bind("<<TreeviewSelect>>", lambda e: self.show_help())
        self.protocol("WM_DELETE_WINDOW", self.withdraw)
        self.refresh()
        self.entry.focus_set()

    def refresh(self):
        self.tree.delete(*self.tree.get_children())
        self.found = match(self.rows, self.q.get(), self.search_text)
        for i, (kind, key, label, dom, grp) in enumerate(self.found[:200]):
            where = (f"{T(dom)} › {T(grp)}" if dom else T("命令面板")) + ("" if kind == "cmd" else f"  ({T('页面')})")
            self.tree.insert("", "end", iid=str(i), values=(T(label), where, key if kind == "cmd" else ""))
        if self.found:
            self.tree.selection_set("0")
            self.tree.see("0")
        self.show_help()

    def move(self, step):
        sel = self.tree.selection()
        n = len(self.tree.get_children())
        if not n:
            return
        i = (int(sel[0]) + step) % n if sel else 0
        self.tree.selection_set(str(i))
        self.tree.see(str(i))

    def show_help(self):
        sel = self.tree.selection()
        if not sel:
            self.help.configure(text="")
            return
        kind, key, *_ = self.found[int(sel[0])]
        txt = self.helps.get(key, "") if kind == "cmd" else self.app.PAGE_INFO.get(key, "")
        self.help.configure(text=T(txt))

    def selected(self):
        sel = self.tree.selection()
        return self.found[int(sel[0])] if sel else None

    def choose(self):
        r = self.selected()
        if r is None:
            return None
        kind, key = r[0], r[1]
        self.withdraw()
        if kind == "page":
            return self.app.show_page(key)
        return self.app.open_command(key)


# ---------------------------------------------------------------------------------------------- what is new
class NewsWindow(ScreenWindow):
    """What is new in recent versions, one row per function, each with a button that opens it."""

    @classmethod
    def open(cls, app):
        w = getattr(app, "_news_win", None)
        try:
            if w is not None and w.winfo_exists():
                w.deiconify()
                w.lift()
                return w
        except Exception:  # noqa: BLE001
            pass
        app._news_win = cls(app)
        return app._news_win

    def __init__(self, app):
        super().__init__(app)
        from .gui_domains import LABELS, NEWS, domain_of_command
        self.app = app
        S = safe(app)
        self.title(T("新功能导览") + " — Mobilis")
        try:
            self.geometry("860x600")
            self.configure(background=PALETTE["bg"])
            self.transient(app)
        except Exception:  # noqa: BLE001
            pass
        head = ttk.Frame(self, style="PageHead.TFrame", padding=(16, 10, 16, 6))
        head.pack(fill="x")
        self.screen_control(head, False)
        ttk.Label(head, text="新功能导览", style="PageTitle.TLabel").pack(anchor="w")
        ttk.Label(head, text="最近几个版本新增的功能与参数；点击“打开”进入对应窗口，新参数在窗口中标有“新”。",
                  style="PageDesc.TLabel", wraplength=800).pack(anchor="w")
        subs = app.__dict__.get("_cmd_subs")
        if subs is None:
            from .gui import CommandTab
            subs = app._cmd_subs = CommandTab._subparsers()
        from .theme import ScrollPanel
        sp = ScrollPanel(self, width=820)
        sp.pack(fill="both", expand=True, padx=8, pady=(0, 8))
        body = sp.inner
        body.columnconfigure(2, weight=1)
        self.rows = [r for r in NEWS if r[1] in subs]
        last = None
        row = 0
        for ver, cmd, desc in self.rows:
            if ver != last:
                ttk.Label(body, text=f"v{ver}", style="CardGroup.TLabel").grid(row=row, column=0, sticky="w",
                                                                              pady=(8, 2))
                row += 1
                last = ver
            d = domain_of_command(cmd)
            tk.Frame(body, width=4, height=18, background=d.colour if d else PALETTE["muted"]).grid(
                row=row, column=0, sticky="e", padx=(0, 6))
            ttk.Label(body, text=T(LABELS.get(cmd, cmd)) + f"  ({cmd})").grid(row=row, column=1, sticky="w",
                                                                              padx=(0, 10))
            ttk.Label(body, text=T(desc), foreground=PALETTE["muted"], wraplength=440, justify="left").grid(
                row=row, column=2, sticky="w")
            ttk.Button(body, text="打开", width=6, command=S(lambda c=cmd: app.open_command(c))).grid(
                row=row, column=3, padx=4, pady=1)
            row += 1
        self.protocol("WM_DELETE_WINDOW", self.withdraw)




# ---------------------------------------------------------------------------------------------- command in a page
class EmbeddedCommand:
    """A few options of a command laid out inside an interactive page, run like the command window; the output goes
    to the page's text box and the newest figure to its plot (v1.75: EOM-CCSD reference and level comparison on the
    IP/EA page). extra() returns arguments taken from the page (for example the reorganization directory)."""

    def __init__(self, app, parent, name, flags, text=None, plot=None, extra=None, button="运行"):
        from .gui import CommandDialog, CommandTab
        self.app, self.name = app, name
        self.cmd = tk.StringVar(value=name)
        self.widgets = []
        self.text, self.plot, self.extra = text, plot, extra
        subs = app.__dict__.get("_cmd_subs")
        if subs is None:
            subs = app._cmd_subs = CommandTab._subparsers()
        p, _ = subs[name]
        acts = [a for f in flags for a in p._actions if f in a.option_strings]
        self.frame = ttk.Frame(parent)
        self.frame.pack(fill="x")
        CommandDialog._rows(self, self.frame, acts)
        ttk.Button(parent, text=button, command=safe(app)(self.run)).pack(fill="x", pady=(2, 0))

    def argv(self):
        from .gui import CommandTab
        out = CommandTab.argv(self)
        if self.extra:
            out += [x for x in self.extra() if x]
        return out

    def values(self):
        from .gui import CommandDialog
        return CommandDialog.values(self)

    def run(self):
        from .gui import CommandTab
        self.argv()
        remember(self.app, self.name, {**recall(self.app, self.name), **self.values()})
        if self.text is None:
            self.text = tk.Text(self.frame)
        return CommandTab.run(self)

    def show_new_image(self, t0):
        self.files = new_files([getattr(self, "rundir", None) or Path.cwd()], t0)
        if self.files and self.text is not None:
            self.text.insert("end", "\n" + T("本次写出的文件：") + "\n" + "\n".join(f"  {q}" for q in self.files) + "\n")
        imgs = [q for q in self.files if q.suffix.lower() == ".png"]
        if imgs and self.plot is not None:
            import matplotlib.image as mpimg
            ax = self.plot.new_axes()
            ax.imshow(mpimg.imread(str(imgs[0])))
            ax.set_axis_off()
            ax.set_title(imgs[0].name, fontsize=8)
            self.plot.draw()


# ---------------------------------------------------------------------------------------------- result views (v1.77)
def _newest(files, suffix):
    return next((q for q in files if q.name.endswith(suffix)), None)


def _banner(dlg, text, warn):
    """A coloured line on top of the output of a command window."""
    t = dlg.text
    try:
        t.tag_configure("mob_warn", foreground="#b3261e", font=("TkDefaultFont", 11, "bold"))
        t.tag_configure("mob_ok", foreground="#1e7b34", font=("TkDefaultFont", 11, "bold"))
    except Exception:  # noqa: BLE001
        pass
    t.insert("1.0", T(text) + "\n\n", "mob_warn" if warn else "mob_ok")


def _table(dlg, columns, rows, title):
    """A table under the output (replaces the table of the previous run)."""
    old = getattr(dlg, "_res_table", None)
    if old is not None:
        try:
            old.destroy()
        except Exception:  # noqa: BLE001
            pass
    box = ttk.LabelFrame(dlg.res, text=T(title))
    box.pack(fill="x", pady=(4, 0))
    tv = ttk.Treeview(box, columns=[c for c, _ in columns], show="headings", height=min(10, max(3, len(rows))))
    for c, w in columns:
        tv.heading(c, text=T(c))
        tv.column(c, width=w, anchor="w")
    for r in rows:
        tv.insert("", "end", values=r)
    tv.pack(fill="x")
    dlg._res_table, dlg.res_rows = box, rows
    return tv


def _view_state_track(dlg, files):
    import json
    q = _newest(files, "_track.json")
    if q is None:
        return
    r = json.loads(q.read_text(encoding="utf-8"))
    if r.get("flips"):
        fl = r["flips"][0]
        msg = f"发现根翻转 (第 {fl['step']} 步起优化的根不再是跟踪的态)"
        if r.get("restart"):
            msg += f" → 已写重启输入 {r['restart']['file']} (第 {r['restart']['step']} 步，root={r['restart']['root']})"
        else:
            msg += " → 建议加 --write-restart 从翻转前一步重启"
        _banner(dlg, msg, True)
    else:
        _banner(dlg, "未发现根翻转：优化的根在每一步保持同一性质", False)


def _char(dq):
    a = abs(dq)
    return "电荷转移" if a > 1.4 else ("部分电荷转移" if a > 0.5 else "局域激发")


def _view_diabat(dlg, files):
    import json
    q = _newest(files, "_diabat.json")
    if q is None:
        return
    r = json.loads(q.read_text(encoding="utf-8"))
    rows = []
    for meth, d in r.get("methods", {}).items():
        for i, (e, dq) in enumerate(zip(d["E_diabatic_eV"], d["delta_q_diabatic"])):
            rows.append((meth.upper(), f"d{i + 1}", f"E = {e:.3f} eV", f"Δq = {dq:+.2f}  {T(_char(dq))}"))
        for cp in d["couplings"]:
            rows.append((meth.upper(), f"d{cp['i']}–d{cp['j']}", f"|V| = {cp['V_meV']:.1f} meV", T("透热耦合")))
    if "two_state_fcd_meV" in r:
        rows.append(("FCD", T("两态"), f"|V| = {r['two_state_fcd_meV']:.1f} meV", ""))
    _table(dlg, [("方法", 70), ("透热态 / 耦合", 110), ("数值", 130), ("性质", 200)], rows,
           "透热态与耦合 (Δq ≈ 0 局域，≈ ±2 电荷转移)")


def _range_title():
    from ._errorrange_text import gui_msg
    return gui_msg("g_col")


def _range_cell(e, mu=None):
    from .errorrange import cell
    return cell(e, mu)


def _range_banner(dlg, ranges):
    """2.26.4: numerical error range, order-of-magnitude warning and the known deviation from experiment, on top."""
    from .errorrange import banner
    dlg.error_ranges = {c: e for c, e in ranges.items() if e}
    old = getattr(dlg, "_range_box", None)
    if old is not None:
        try:
            old.destroy()
        except Exception:  # noqa: BLE001
            pass
    dlg._range_box = None
    if not dlg.error_ranges:
        return
    for car, e in dlg.error_ranges.items():
        _banner(dlg, *banner(e, car))
    if getattr(dlg, "res", None) is None:              # adapters without a window
        return
    # the output text can be pushed out of sight by tables and figures: a box of its own above them
    first = next((c for c in dlg.res.pack_slaves()), None)
    box = tk.Frame(dlg.res, background="#ffffff", highlightthickness=1, highlightbackground="#c6d8df")
    box.pack(fill="x", pady=(4, 0), **({"before": first} if first is not None else {}))
    dlg._range_box = box
    for car, e in dlg.error_ranges.items():
        text, warn = banner(e, car)
        rows = text.split("\n")
        for k, line in enumerate(rows):
            strong = warn and k == (1 if e.get("low") is not None else 0)
            lab = tk.Label(box, text=line, justify="left", anchor="w", background="#ffffff",
                           foreground="#b3261e" if strong else "#1b3046" if k == 0 else "#50677a",
                           font=("TkDefaultFont", 10, "bold") if strong or k == 0 else ("TkDefaultFont", 9))
            lab.pack(fill="x", padx=8, pady=1)
            lab.bind("<Configure>", lambda ev: ev.widget.configure(wraplength=max(200, ev.width - 8)))


def _view_film_network(dlg, files):
    import json
    q = _newest(files, "_network.json")
    if q is None:
        return
    r = json.loads(q.read_text(encoding="utf-8"))
    rows, bad = [], []
    for car, d in r.get("carriers", {}).items():
        name = T({"hole": "空穴", "electron": "电子"}.get(car, car))
        for s in d.get("sizes", []):
            rng = _range_cell(d.get("error_range")) if s is d["sizes"][-1] else ""
            rows.append((name, f"{s['L_A'] / 10:.1f} nm", str(s["sites"]), f"{s['mu']:.3g}", rng))
        rows.append((name, "∞", "", f"{d['mu_inf']:.3g}", ""))
        if not d.get("converged"):
            bad.append(name)
    _table(dlg, [("载流子", 70), ("盒子长度", 100), ("位点数", 90), ("μ / cm²V⁻¹s⁻¹", 150), (_range_title(), 200)],
           rows, "迁移率随盒子尺寸")
    if bad:
        _banner(dlg, f"{'、'.join(bad)}：μ 尚未收敛，加入更大的尺寸 (--sizes)", True)
    else:
        _banner(dlg, "μ 已随盒子尺寸收敛 (两个最大尺寸相差 < 10%)", False)
    fr, beta = [], []
    for car, d in r.get("carriers", {}).items():                 # v2.20.8: μ(F) of the largest networks
        name = T({"hole": "空穴", "electron": "电子"}.get(car, car))
        fr += [(name, f"{x['F']:.3g}", f"{x['mu']:.3g}", f"{x['ratio']:.2f}", _range_cell(d.get("error_range"), x["mu"]))
               for x in d.get("mu_F") or []]
        if d.get("beta_PF"):
            beta.append(f"{name} {d['beta_PF']['beta_cm_V_half']:.2e}")
    if fr:
        _table(dlg, [("载流子", 70), ("场强 / V/cm", 100), ("μ / cm²V⁻¹s⁻¹", 150), ("μ(F)/μ(0)", 90),
                     (_range_title(), 200)], fr, "迁移率随场强")
        if beta:
            _banner(dlg, "Poole–Frenkel 斜率 / (cm/V)^½：" + "；".join(beta), False)
    cr = []
    for car, d in r.get("carriers", {}).items():                 # v2.21.0: μ at the conditions of a measurement
        name = T({"hole": "空穴", "electron": "电子"}.get(car, car))
        tof = {f"{x['F']:.6g}": x for x in (d.get("tof") or {}).get("rows", [])}
        for x in d.get("conditions") or []:
            t = tof.get(f"{x['F']:.6g}")
            cr.append((name, "—" if x.get("V") is None else f"{x['V']:.3g}", f"{x['F']:.3g}", f"{x['density_cm3']:.2g}",
                       f"{x['mu']:.3g}", f"{t['mu_tangent']:.3g}" if t else "—", f"{t['mu_half']:.3g}" if t else "—",
                       f"{t['slopes'][0]:.2f} / {t['slopes'][1]:.2f}" if t else "—",
                       _range_cell(d.get("error_range"), t["mu_tangent"] if t else x["mu"])))
    if cr:
        _table(dlg, [("载流子", 60), ("电压 / V", 70), ("场强 / V/cm", 90), ("载流子浓度 / cm⁻³", 130), ("稳态 μ", 90),
                     ("μ (切线交点)", 100), ("μ (t½)", 80), ("两段斜率", 110), (_range_title(), 180)], cr,
               "实验条件下的迁移率 / cm²V⁻¹s⁻¹ (飞行时间实验请比较切线交点一列)")
    fits = []
    for car, d in r.get("carriers", {}).items():                 # v2.0: μ(T) of the largest networks
        ft = d.get("mu_T_fit") or {}
        if "sigma_GDM_eV" in ft:
            fits.append(f"{T({'hole': '空穴', 'electron': '电子'}.get(car, car))}：GDM σ {1000 * ft['sigma_GDM_eV']:.0f} meV，"
                        f"E_a {1000 * ft['Ea_arrhenius_eV']:.0f} meV")
    dlg.net_mu_t = fits
    if fits:
        _banner(dlg, "大网络 μ(T) 按实验做法拟合：" + "；".join(fits), False)
    _range_banner(dlg, {c: d.get("error_range") for c, d in r.get("carriers", {}).items()})


def _view_film_kmc_mc(dlg, files):
    import json
    q = next((x for x in files if x.suffix == ".json" and "_mc_" in x.name), None)
    if q is None:
        return
    r = json.loads(q.read_text(encoding="utf-8"))
    if r.get("carrier") == "both":
        return _view_bipolar(dlg, r)
    rows = []
    for x in r.get("rows", []):
        c = x.get("coulomb")
        rows.append((f"{x['fraction']:.3g}", str(x["carriers"]),
                     f"{c['mu_cm2_Vs']:.3g} ± {c.get('mu_err') or 0:.2g}" if c else "—",
                     f"{x['exclusion']['mu_cm2_Vs']:.3g}", f"{x['mean_field']:.3g}" if "mean_field" in x else "—"))
    _table(dlg, [("n/N", 70), ("载流子数", 80), ("μ 库仑", 140), ("μ 仅互斥", 110), ("μ 平均场", 110)], rows,
           "迁移率随载流子浓度 (cm²V⁻¹s⁻¹)")
    msg = f"单载流子 μ = {r.get('mu_single_cm2_Vs', float('nan')):.3g} cm²V⁻¹s⁻¹"
    last = (r.get("rows") or [{}])[-1]
    if last.get("coulomb") and last.get("exclusion", {}).get("mu_cm2_Vs", 0) > 0:
        ratio = last["coulomb"]["mu_cm2_Vs"] / last["exclusion"]["mu_cm2_Vs"]
        msg += f"；最高浓度下 库仑 / 仅互斥 = {ratio:.2f}"
        warn = abs(ratio - 1) > 0.2
    else:
        warn = False
    _banner(dlg, msg, warn)


def _view_bipolar(dlg, r):
    """film-kmc-mc --carrier both: μ of both carriers, recombination γ vs Langevin, where excitons form."""
    rows = []
    for x in r.get("rows", []):
        rows.append((f"{x['fraction']:.3g}", f"{x['density_cm3']:.3g}",
                     f"{x['mu_hole_cm2_Vs']:.3g} ± {x.get('mu_hole_err') or 0:.2g}",
                     f"{x['mu_electron_cm2_Vs']:.3g} ± {x.get('mu_electron_err') or 0:.2g}",
                     str(x.get("recombinations", "")), f"{x['gamma_cm3_s']:.3g}", f"{x['gamma_ratio']:.3g}"))
    _table(dlg, [("n/N", 60), ("n / cm⁻³", 90), ("μ 空穴", 120), ("μ 电子", 120), ("复合次数", 70),
                 ("γ / cm³s⁻¹", 90), ("γ / γ_L", 70)], rows, "双极输运与复合")
    lines, warn = [], False
    if r.get("rows"):
        g = r["rows"][-1]["gamma_ratio"]
        lines.append(f"最高浓度下 γ / γ_Langevin = {g:.2g}" + ("  (低于朗之万复合：复合受限)" if g < 0.5 else ""))
    ex = r.get("exciton_sites") or {}
    if ex:
        top = sorted(ex.items(), key=lambda kv: -kv[1])[:4]
        lines.append("激子形成位置 (空穴所在 / 电子所在分子)：" + "，".join(f"{k} {100 * v:.0f}%" for k, v in top))
        dlg.exciton_sites = dict(top)
    if (r.get("capture_radius_A") or 0) > (r.get("r_cut_A") or 1e9):
        lines.append("俘获半径大于库仑截断：增大 --tile")
        warn = True
    for ln in reversed(lines):
        _banner(dlg, ln, warn)


def _view_torsion_fit(dlg, files):
    import json
    q = next((x for x in files if x.suffix == ".json"), None)
    if q is None:
        return
    r = json.loads(q.read_text(encoding="utf-8"))
    conf = r.get("conformers") or {}
    rows = [(f"{m['phi']:.0f}°", f"{m['E_kJ']:.2f}", f"{100 * m['population']:.1f}%") for m in conf.get("minima", [])]
    if "barrier_kJ" in conf:
        rows.append((f"{T('势垒')} {conf.get('phi_max', 0):.0f}°", f"{conf['barrier_kJ']:.2f}", ""))
    _table(dlg, [("φ", 120), ("E / kJ mol⁻¹", 120), ("布居", 100)], rows, "极小值与势垒")
    itp = "\n".join(r.get("itp") or [])
    old = getattr(dlg, "_itp_box", None)
    if old is not None:
        old.destroy()
    box = ttk.LabelFrame(dlg.res, text=T("itp 行 (粘贴到拓扑文件)"))
    box.pack(fill="x", pady=(4, 0))
    txt = tk.Text(box, height=min(8, itp.count("\n") + 2), font=("TkFixedFont", 9))
    txt.insert("1.0", itp)
    txt.pack(fill="x", side="left", expand=True)
    ttk.Button(box, text="复制", command=lambda: (dlg.clipboard_clear(), dlg.clipboard_append(itp))).pack(
        side="right", padx=4)
    dlg._itp_box, dlg.itp_text = box, itp
    if conf.get("barrier_kJ", 99) < 10:
        _banner(dlg, "势垒低于 10 kJ/mol：柔性扭转，薄膜中构象无序大 (位点能分布更宽、光谱更宽)", True)


def _lam_split_text(js, carrier):
    """RES=λ1,λ2 for every species of a film-lambda JSON that has four-point values for the carrier."""
    out = []
    for res, d in (js.get("species") or {}).items():
        x = (d or {}).get(carrier) or {}
        if "lambda1_eV" in x and "lambda2_eV" in x:
            out.append(f"{res}={x['lambda1_eV']:.4f},{x['lambda2_eV']:.4f}")
    return " ".join(out)


def _film_lambda_written(dlg, files):
    import json
    q = next((x for x in files if x.suffix == ".json"), None)
    if q is None:
        return
    js = json.loads(q.read_text(encoding="utf-8"))
    film = dlg.app.config_data.setdefault("film_last", {})
    film["lambda_json"] = str(q)
    film["lam_split"] = {c: _lam_split_text(js, c) for c in ("hole", "electron")}


def fill_film_inputs(dlg):
    """Fill empty fields of a film transport window from the files and λ1 / λ2 written last."""
    fill_cg_inputs(dlg)
    fill_film_setup(dlg)
    fill_backmap_top(dlg)
    fill_tltmap_adp(dlg)
    film = dlg.app.config_data.get("film_last", {})
    if not film:
        return
    w = {f: (a, v) for a, k, v, f in dlg.widgets}
    if dlg.cmd.get() in ("theta", "refractive") and "--film" in w and film.get("film_gro"):
        v = w["--film"][1]
        var = v.var if hasattr(v, "var") else v
        if not str(var.get()).strip():
            var.set(film["film_gro"])
    if "--lambda-json" in w and film.get("lambda_json"):
        v = w["--lambda-json"][1]
        var = v.var if hasattr(v, "var") else v
        if not str(var.get()).strip():
            var.set(film["lambda_json"])
    if "--lam-split" not in w or not film.get("lam_split"):
        return
    v = w["--lam-split"][1]
    var = v.var if hasattr(v, "var") else v
    car = w.get("--carrier") or w.get("--carriers")

    def carrier():
        c = str(car[1].get()).split() if car else []
        return c[0] if c and c[0] in ("hole", "electron") else "hole"

    def update(*_):
        cur = str(var.get()).strip()
        if not cur or cur in film["lam_split"].values():   # never overwrite what the user typed
            var.set(film["lam_split"].get(carrier(), ""))
    update()
    if car is not None:
        try:
            car[1].trace_add("write", update)
        except Exception:  # noqa: BLE001
            pass


def _figure(dlg):
    """The figure of a command window (created under the output when the window has none yet)."""
    if getattr(dlg, "plot", None) is None:
        from .gui import PlotPanel
        dlg.plot = PlotPanel(dlg.res, figsize=(5.6, 3.4))
        dlg.plot.pack(fill="both", expand=True, pady=(4, 0))
    fig = dlg.plot.fig
    fig.clf()
    return fig


def _view_refractive(dlg, files):
    import json
    q = next((x for x in files if x.suffix == ".json"), None)
    if q is None:
        return
    r = json.loads(q.read_text(encoding="utf-8"))
    if r.get("method") == "thole":                     # v2.10: per-molecule Thole, tensor Clausius–Mossotti
        _view_refractive_thole(dlg, r)
    disp, prof = r.get("dispersion") or [], r.get("depth_profile") or []
    if not disp and not prof:
        return
    fig = _figure(dlg)
    n = bool(disp) + bool(prof)
    k = 1
    if disp:
        ax = fig.add_subplot(1, n, k)
        L = [d["lambda_nm"] for d in disp]
        ax.plot(L, [d["n_o"] for d in disp], color="#3C5DA8", label="n_o")
        ax.plot(L, [d["n_e"] for d in disp], color="#C8553D", label="n_e")
        ax.set_xlabel("λ / nm")
        ax.set_ylabel("n")
        sos = r.get("sos") or {}
        extra = ""
        if sos.get("lineshape"):
            extra += "  " + T({"gauss": "高斯线形", "lorentz": "洛伦兹线形"}.get(sos["lineshape"], sos["lineshape"]))
        if sos.get("td_shift_eV"):
            extra += f"  ΔE {float(sos['td_shift_eV']):+.2f} eV"
        dlg.res_sos = extra.strip()
        ax.set_title(T("色散") + (f" (E0 = {r['E0_eV']:g} eV)" if "E0_eV" in r else "") + extra, fontsize=9)
        if "k_o" in disp[0]:                          # absorption from the excited states (--td)
            ax2 = ax.twinx()
            ax2.plot(L, [d["k_o"] for d in disp], "--", color="#3C5DA8", lw=1, label="k_o")
            ax2.plot(L, [d["k_e"] for d in disp], "--", color="#C8553D", lw=1, label="k_e")
            ax2.set_ylabel("k")
            ax2.legend(frameon=False, fontsize=8, loc="center right")
            dlg.res_k = True
        ax.legend(frameon=False, fontsize=8)
        k += 1
    if prof:
        ax = fig.add_subplot(1, n, k)
        zc = [(p["z0"] + p["z1"]) / 2 for p in prof]
        ax.plot([p["n_o"] for p in prof], zc, "o-", color="#3C5DA8", ms=3, label="n_o")
        ax.plot([p["n_e"] for p in prof], zc, "s-", color="#C8553D", ms=3, label="n_e")
        ax.set_xlabel("n")
        ax.set_ylabel("z / Å")
        ax.set_title(T("深度分布"), fontsize=9)
        ax.legend(frameon=False, fontsize=8)
    fig.tight_layout()
    dlg.plot.canvas.draw_idle()
    dlg.res_plot = (len(disp), len(prof))
    if disp:
        d = min(disp, key=lambda x: abs(x["lambda_nm"] - 550))
        _banner(dlg, f"λ = {d['lambda_nm']:.0f} nm：n_o = {d['n_o']:.3f}，n_e = {d['n_e']:.3f}，Δn = {d['birefringence']:+.3f}",
                False)


def _view_cg_map(dlg, files):
    import json
    q = next((x for x in files if x.name.endswith("_mapping.json")), None)
    if q is None:
        return
    mp = json.loads(q.read_text(encoding="utf-8"))
    rows = [(b["name"], b.get("type", ""), str(len(b["atoms"])), f"{b['mass']:.1f}",
             _ranges([i + 1 for i in b["atoms"]])) for b in mp.get("beads", [])]
    _table(dlg, [("珠子", 70), ("类型", 70), ("原子数", 70), ("质量", 80), ("原子 (编号)", 300)], rows, "粗粒化珠子")
    cg = dlg.app.config_data.setdefault("cg_last", {})
    cg["mapping"] = str(q)
    gro = next((x for x in files if x.suffix == ".gro"), None)
    if gro is not None:
        cg["gro"] = str(gro)


def _ranges(ids):
    out, start, prev = [], None, None
    for i in sorted(ids):
        if start is None:
            start = prev = i
        elif i == prev + 1:
            prev = i
        else:
            out.append(f"{start}" if start == prev else f"{start}-{prev}")
            start = prev = i
    if start is not None:
        out.append(f"{start}" if start == prev else f"{start}-{prev}")
    return ",".join(out)


def _view_cg_bonded(dlg, files):
    import json
    q = next((x for x in files if x.name.endswith("_bonded.json")), None)
    if q is None:
        return
    r = json.loads(q.read_text(encoding="utf-8"))
    rows, bimodal = [], 0
    for b in r.get("bonds", []):
        rows.append((T("键") + f" {b['i'] + 1}-{b['j'] + 1}", f"r0 = {b['r0_nm']:.4f} nm",
                     f"k = {b['k_kJ_nm2']:.0f} kJ mol⁻¹ nm⁻²", T("双峰") if b.get("bimodal") else ""))
        bimodal += bool(b.get("bimodal"))
    for t in r.get("angles", []):
        rows.append((T("键角") + f" {t['i'] + 1}-{t['j'] + 1}-{t['k'] + 1}", f"θ0 = {t['theta0_deg']:.1f}°",
                     f"k = {t['k_kJ_rad2']:.1f} kJ mol⁻¹ rad⁻²", T("双峰") if t.get("bimodal") else ""))
        bimodal += bool(t.get("bimodal"))
    _table(dlg, [("项", 120), ("平衡值", 130), ("力常数", 190), ("提示", 70)], rows, "键长与键角参数")
    itp = q.with_name(q.name.replace("_bonded.json", ".itp"))
    if itp.is_file():
        cg_ = dlg.app.config_data.setdefault("cg_last", {})
        cg_["itp"] = cg_["itp_bonded"] = str(itp)
    if bimodal:
        _banner(dlg, f"{bimodal} 项分布为双峰：简谐势不够，建议改用表格势", True)


def _ibi_state(dlg, files):
    q = next((x for x in files if x.name == "ibi_state.json"), None)
    if q is not None:
        return q
    w = {f: (v.var if hasattr(v, "var") else v) for a, k, v, f in dlg.widgets}
    cands = []
    out = str(w.get("--out").get()).strip() if "--out" in w else ""
    base = Path(getattr(dlg, "rundir", None) or Path.cwd())
    if out:
        cands.append(Path(out) if Path(out).is_absolute() else base / out)
    st = str(w.get("--state").get()).strip() if "--state" in w else ""
    if st:
        cands.append(Path(st).parent)
    cands.append(base / "cg_ibi")
    for d in cands:
        if (d / "ibi_state.json").is_file():
            return d / "ibi_state.json"
    return None


def _view_cg_ibi(dlg, files):
    import json
    q = _ibi_state(dlg, files)
    if q is None:
        return
    st = json.loads(q.read_text(encoding="utf-8"))
    cg = dlg.app.config_data.setdefault("cg_last", {})
    cg["state"] = str(q)
    if (q.parent / "nonbond_params.itp").is_file():
        cg["nonbond"] = str(q.parent / "nonbond_params.itp")
    r = st.get("r_A") or []
    fig = _figure(dlg)
    ax1, ax2, ax3 = fig.add_subplot(1, 3, 1), fig.add_subplot(1, 3, 2), fig.add_subplot(1, 3, 3)
    for k, g in (st.get("target") or {}).items():
        ax1.plot(r, g, label=k)
    ax1.set_xlabel("r / Å")
    ax1.set_ylabel(T("目标") + " g(r)")
    ax1.legend(frameon=False, fontsize=7)
    for k, U in (st.get("U") or {}).items():
        ax2.plot(r, U, label=k)
    ax2.set_xlabel("r / Å")
    ax2.set_ylabel("U(r) / kJ mol⁻¹")
    ax2.set_ylim(-5, 10)
    hist = st.get("history") or []
    for k in (st.get("U") or {}):
        it = [h["iteration"] for h in hist if k in h.get("rdf_error", {})]
        ax3.plot(it, [h["rdf_error"][k] for h in hist if k in h.get("rdf_error", {})], "o-", ms=3, label=k)
    ax3.set_xlabel(T("迭代"))
    ax3.set_ylabel(T("RDF 偏差"))
    fig.tight_layout()
    dlg.plot.canvas.draw_idle()
    dlg.ibi_iteration = st.get("iteration", 0)
    for a, k, v, f in dlg.widgets:                     # ready for the next iteration in the same window
        var = v.var if hasattr(v, "var") else v
        if f == "--state":
            var.set(str(q))
        elif f in ("--mapping", "--target", "--current"):
            var.set("")
    msg = f"IBI 第 {st.get('iteration', 0)} 轮：重复运行 (加 --current 新的 CG 轨迹) 直到 RDF 偏差不再下降、密度正确"
    if len(hist) >= 2:
        last = sum(hist[-1]["rdf_error"].values())
        prev = sum(hist[-2]["rdf_error"].values())
        if last >= prev * 0.98:
            msg = f"IBI 第 {st.get('iteration', 0)} 轮：RDF 偏差不再下降，检查密度后可以停止"
    _banner(dlg, msg, False)


CG_FILL = {"cg-bonded": {"--mapping": "mapping", "--gro": "gro"},
           "cg-lj": {"--mapping": "mapping", "--itp": "itp_bonded", "--target": "gro"},
           "cg-ibi": {"--mapping": "mapping", "--target": "gro", "--state": "state"}}


def _out_dir(dlg, default):
    w = {f: (v.var if hasattr(v, "var") else v) for a, k, v, f in dlg.widgets}
    out = str(w["--out"].get()).strip() if "--out" in w else ""
    base = Path(getattr(dlg, "rundir", None) or Path.cwd())
    out = out or default
    return Path(out) if Path(out).is_absolute() else base / out


def _view_cg_lj(dlg, files):
    """cg-lj: all-atom vs CG RDF of the best iteration and the density history; the fitted itp and nonbond file
    are remembered for film-setup --cg."""
    import json
    q = next((x for x in files if x.name == "cg_lj.json"), None)
    if q is None:
        d = _out_dir(dlg, "cg_lj")
        q = d / "cg_lj.json" if (d / "cg_lj.json").is_file() else None
    if q is None:
        return
    r = json.loads(q.read_text(encoding="utf-8"))
    b = r.get("best") or {}
    cg = dlg.app.config_data.setdefault("cg_last", {})
    base = Path(r.get("itp", "cg.itp")).stem
    lj = q.parent / (base + "_lj.itp")
    if lj.is_file():
        cg["itp"] = str(lj)                          # film-setup --guest-itp takes the fitted molecule
    if (q.parent / "nonbond_params.itp").is_file():
        cg["nonbond"] = str(q.parent / "nonbond_params.itp")
    if r.get("mapping"):
        cg["mapping"] = r["mapping"]
    keys = sorted(r.get("target") or {})
    rr = r.get("r_A") or []
    fig = _figure(dlg)
    ax1, ax2 = fig.add_subplot(1, 2, 1), fig.add_subplot(1, 2, 2)
    for i, k in enumerate(keys):
        line, = ax1.plot(rr, r["target"][k], lw=1.2, label=k)
        if k in (r.get("best_rdf") or {}):
            ax1.plot(rr, r["best_rdf"][k], "--", lw=1, color=line.get_color())
    ax1.set_xlabel("r / Å")
    ax1.set_ylabel("g(r)")
    ax1.set_title(T("实线 全原子，虚线 粗粒化"), fontsize=9)
    ax1.legend(frameon=False, fontsize=7)
    hist = r.get("history") or []
    ax2.plot([h["iteration"] for h in hist], [h["density_g_cm3"] for h in hist], "o-", ms=3, color="#3C5DA8")
    if r.get("target_density_g_cm3"):
        ax2.axhline(r["target_density_g_cm3"], color="0.4", ls="--")
    ax2.set_xlabel(T("迭代"))
    ax2.set_ylabel("ρ / g cm⁻³")
    fig.tight_layout()
    dlg.plot.canvas.draw_idle()
    err = b.get("rdf_error") or {}
    e = sum(err.values()) / len(err) if err else 0.0
    rho, rho_t = b.get("density_g_cm3", 0.0), r.get("target_density_g_cm3", 0.0)
    dev = abs(rho / rho_t - 1) if rho_t else 0.0
    dlg.lj_best = (b.get("iteration"), rho, e)
    _banner(dlg, f"最佳第 {b.get('iteration', 0)} 轮：密度 {rho:.3f} g/cm³ (目标 {rho_t:.3f})，RDF 偏差 {e:.3f}；"
                 f"打开 film-setup 勾选 --cg 时会自动填入拟合后的 itp 与 --nonbond", dev > 0.03 or e > 0.1)


def fill_cg_inputs(dlg):
    """cg-map → cg-bonded / cg-ibi → next cg-ibi: fill empty fields with the files written last."""
    cg = dlg.app.config_data.get("cg_last", {})
    want = CG_FILL.get(dlg.cmd.get(), {})
    if not cg or not want:
        return
    for a, k, v, f in dlg.widgets:
        key = want.get(f)
        if key and cg.get(key):
            var = v.var if hasattr(v, "var") else v
            if not str(var.get()).strip():
                if dlg.cmd.get() == "cg-ibi" and cg.get("state") and f in ("--mapping", "--target"):
                    continue                          # later iterations continue from the state
                var.set(cg[key])


def _json_pair(files, key):
    """(path, dict) of the first JSON among files that has key (the later _json_with returns the dict only)."""
    import json
    for q in files:
        if q.suffix == ".json":
            try:
                r = json.loads(q.read_text(encoding="utf-8"))
            except Exception:  # noqa: BLE001
                continue
            if isinstance(r, dict) and key in r:
                return q, r
    return None, None


def _view_cg_speedup(dlg, files):
    q, r = _json_pair(files, "speedup")
    if r is None:
        return
    cg = dlg.app.config_data.setdefault("cg_last", {})
    ea = r.get("msd_exponent_aa")
    if ea is not None and float(ea) < 0.7:              # the all-atom run is glassy: no diffusive regime
        cg.pop("speedup", None)
        _banner(dlg, f"全原子 MSD 指数 {float(ea):.2f} < 0.7：全原子是玻璃态，时间标度因子不可用 (不会自动填入 --speedup)；"
                     f"请用更高温度的全原子轨迹或更长的模拟", True)
        return
    cg["speedup"] = float(r["speedup"])
    _banner(dlg, f"粗粒化时间标度 = {r['speedup']:.2f} (D_全原子 {r.get('D_aa_A2_ps', 0):.3g}，D_粗粒化 "
                 f"{r.get('D_cg_A2_ps', 0):.3g} Å²/ps)；打开 film-setup 时会自动填入 --speedup", False)


def _view_cg_backmap(dlg, files):
    import json
    q = next((x for x in files if x.name == "backmap.json"), None)
    if q is None:
        w = {f: (v.var if hasattr(v, "var") else v) for a, k, v, f in dlg.widgets}
        out = str(w["--out"].get()).strip() if "--out" in w else "backmap"
        base = Path(getattr(dlg, "rundir", None) or Path.cwd())
        d = Path(out) if Path(out).is_absolute() else base / (out or "backmap")
        q = d / "backmap.json" if (d / "backmap.json").is_file() else None
    if q is None:
        return
    r = json.loads(q.read_text(encoding="utf-8"))
    rows = [(rn, str(d.get("n", "")), str(d.get("conformers", ""))) for rn, d in (r.get("per_species") or {}).items()]
    _table(dlg, [("物种", 90), ("分子数", 90), ("所用构象数", 110)], rows, "回映射结果")
    relax = q.parent / "relax.gro"
    lines = [f"{r.get('molecules', 0)} 个分子；珠子拟合 RMSD 平均 {r.get('rmsd_mean_A', 0):.2f} Å，最大 {r.get('rmsd_max_A', 0):.2f} Å"]
    warn = (r.get("rmsd_max_A") or 0) > 1.5 or bool(r.get("clashing_molecules"))
    if r.get("clashing_molecules"):
        lines.append(f"{r['clashing_molecules']} 个分子有原子重叠：能量最小化会消除")
    if r.get("clashing_molecules_first") is not None and r.get("clashing_molecules") is not None:
        lines.append(f"重叠分子数 (首轮 → 最终)：{r['clashing_molecules_first']} → {r['clashing_molecules']}"
                     f" (仍有重叠时可加大 --k-best 或 --max-conf)")
    lines.append(("下一步：用 " + str(relax) + " 做 theta、refractive、film-sites") if relax.is_file()
                 else "下一步：运行 run_backmap 脚本 (或勾选 --run)，再用 relax.gro 做 theta、refractive、film-sites")
    if relax.is_file():
        dlg.app.config_data.setdefault("film_last", {})["film_gro"] = str(relax)
    for ln in reversed(lines):
        _banner(dlg, ln, warn)


def _view_gsp(dlg, files):
    q, r = _json_pair(files, "slope_mV_nm")
    if r is None:
        return
    if r.get("n_seeds", 1) > 1:
        dlg.gsp_seeds = r["n_seeds"]
        _banner(dlg, f"{r['n_seeds']} 张薄膜：表面电势斜率 {r['slope_mV_nm']:+.1f} ± {r.get('slope_mV_nm_sd') or 0:.1f} mV/nm，"
                     f"偶极取向序 {r.get('dipole_order', 0):+.3f}", False)
        return
    _banner(dlg, f"表面电势斜率 {r['slope_mV_nm']:+.1f} mV/nm，P_z = {r.get('P_z_mC_m2', 0):+.2f} mC/m²，"
                 f"偶极取向序 {r.get('dipole_order', 0):+.3f} (正值：偶极背离衬底；开尔文探针的符号约定可能相反)", False)


def _view_tsl(dlg, files):
    q, r = _json_pair(files, "T_peak_K")
    if r is None:
        return
    rows = [(T("计算"), f"{r['T_peak_K']:.0f}", f"{r.get('fwhm_K', 0):.0f}", f"{r.get('E_initial_rise_eV', 0):.3f}")]
    ex = r.get("exp") or {}
    if ex.get("T_peak_K") is not None:
        rows.append((T("实测"), f"{ex['T_peak_K']:.0f}", "", ""))
    _table(dlg, [("", 80), ("峰温 / K", 90), ("半高宽 / K", 90), ("初始上升法 E / eV", 140)], rows, "热释光")
    if ex.get("T_peak_K") is not None:
        d = r["T_peak_K"] - ex["T_peak_K"]
        msg = f"计算 − 实测峰温 = {d:+.0f} K"
        if ex.get("sigma_gauss_eV") is not None:
            msg += f"；按实测峰温反推高斯无序 σ ≈ {ex['sigma_gauss_eV'] * 1000:.0f} meV"
        _banner(dlg, msg, abs(d) > 30)


def fill_film_setup(dlg):
    """film-setup: when --cg is ticked, fill the CG files written last (itp, mapping, nonbond, speedup)."""
    if dlg.cmd.get() != "film-setup":
        return
    w = {f: v for a, k, v, f in dlg.widgets}
    if "--cg" not in w:
        return
    cg = dlg.app.config_data.get("cg_last", {})

    def fill(*_):
        if not bool(w["--cg"].get()):
            return
        for flag, key in (("--guest-itp", "itp"), ("--guest-geom", "mapping"), ("--nonbond", "nonbond"),
                          ("--speedup", "speedup")):
            if flag in w and cg.get(key) is not None:
                var = w[flag].var if hasattr(w[flag], "var") else w[flag]
                if not str(var.get()).strip():
                    var.set(str(cg[key]))
    try:
        w["--cg"].trace_add("write", fill)
    except Exception:  # noqa: BLE001
        pass
    fill()


FILM_WRITERS = {"film-outer", "film-workflow", "site-disorder", "site-conf", "film-couplings", "film-units"}
def _view_reliability(dlg, files):
    import json
    cmd = dlg.cmd.get()
    suffix = {"film-uq":"_uq.json","film-ensemble":"_ensemble.json","film-outer":"_lambda.json"}[cmd]
    q = _newest(files, suffix)
    if q is None:
        return
    obj = json.loads(q.read_text(encoding="utf-8"))
    stats = obj.get("summary",obj)
    fields = [(k,str(v)) for k,v in stats.items() if k not in ("audit","error_range")]
    if stats.get("error_range"):
        fields.insert(1,(_range_title(),_range_cell(stats["error_range"])))
    _table(dlg, [("Parameter / 参数",190),("Value / 数值",410)],fields,cmd)
    if obj.get("by_field"):
        _table(dlg,[("Observable",120),("V/cm",110),("cm²/Vs",110),(_range_title(),260)],
               [(r["observable"],r["field_V_cm"],"%.5g"%r["mu"],"—" if not r["ci95"] else "%.3g – %.3g"%tuple(r["ci95"]))
                for r in obj["by_field"]], "μ(F)")
    if stats.get("flags"):
        _banner(dlg,", ".join(stats["flags"]),True)
    _range_banner(dlg, {stats.get("carrier","hole"): stats.get("error_range")})


RESULT_VIEWS = {"film-uq":_view_reliability, "film-ensemble":_view_reliability,
                "film-outer":_view_reliability, "cg-lj": _view_cg_lj, "cg-speedup": _view_cg_speedup, "cg-backmap": _view_cg_backmap, "gsp": _view_gsp,
                "tsl": _view_tsl, "cg-map": _view_cg_map, "cg-bonded": _view_cg_bonded, "cg-ibi": _view_cg_ibi,
                "torsion-fit": _view_torsion_fit, "refractive": _view_refractive, "film-kmc-mc": _view_film_kmc_mc, "film-lambda": _film_lambda_written,
                "state-track": _view_state_track, "diabat": _view_diabat, "film-network": _view_film_network}


def fill_backmap_top(dlg):
    """cg-backmap: when the film frames are chosen and --ff-top is empty, take the topol.top next to them (the film-setup
    / film-run folder or its parent)."""
    if dlg.cmd.get() != "cg-backmap":
        return
    w = {(f or a.dest): (v.var if hasattr(v, "var") else v) for a, k, v, f in dlg.widgets}
    if "--ff-top" not in w or "film" not in w:
        return

    def fill(*_):
        if str(w["--ff-top"].get()).strip():
            return
        film = str(w["film"].get()).strip()
        if not film:
            return
        d = Path(film).parent
        for c in (d / "topol.top", d.parent / "topol.top"):
            if c.is_file():
                w["--ff-top"].set(str(c))
                return
    try:
        w["film"].trace_add("write", fill)
    except Exception:  # noqa: BLE001
        pass
    fill()


WARN_LINE = re.compile(r"\[(警告|warning)\]", re.I)


def mark_warnings(dlg):
    """Warning lines of the output in red, so that they are not lost in a long table."""
    t = getattr(dlg, "text", None)
    if t is None:
        return 0
    try:
        t.tag_configure("mob_warnline", foreground="#b3261e")
        n = 0
        for i, ln in enumerate(t.get("1.0", "end").splitlines(), start=1):
            if WARN_LINE.search(ln):
                t.tag_add("mob_warnline", f"{i}.0", f"{i}.end")
                n += 1
        return n
    except Exception:  # noqa: BLE001
        return 0


def _view_reorg_decomp(dlg, files):
    txt = dlg.text.get("1.0", "end")
    if re.search(r"(两个极小点结构相差|two\sminima\sdiffer)", txt):
        _banner(dlg, "中性与离子极小点的构象不同 (RMSD 过大)：谐振分解不成立，λ 不可信；请从中性结构重新优化离子，"
                     "或用四点法单点能", True)


RESULT_VIEWS["reorg-decomp"] = _view_reorg_decomp


def _view_bench_ref(dlg, files):
    """bench-ref: one row per compared value; values outside the measured range in red. With --detail and --write,
    the per-value sources table."""
    import csv
    import json
    q = None
    for x in files:
        if x.suffix == ".json":
            try:
                r = json.loads(x.read_text(encoding="utf-8"))
            except Exception:  # noqa: BLE001
                continue
            if isinstance(r, dict) and r and all(isinstance(v, dict) and "rows" in v for v in r.values()):
                q = r
                break
    fmt = lambda v: "" if v is None else f"{v:.3g}"  # noqa: E731
    if q is not None:
        rows, bad = [], []
        for name, v in q.items():
            for r in v["rows"]:
                rng = r.get("exp_range")
                ok = r.get("in_range")
                rows.append((name, r["name"], fmt(r.get("mobilis")), fmt(r.get("exp")),
                             f"{rng[0]:.3g} – {rng[1]:.3g}" if rng else "", fmt(r.get("lit_sim")),
                             "" if ok is None else (T("在实测范围内") if ok else T("超出实测范围"))))
                bad.append(ok is False)
        tv = _table(dlg, [("物理量", 90), ("分子", 70), ("Mobilis", 80), ("实验值", 80), ("实测范围", 110),
                          ("文献模拟值", 80), ("判断", 80)], rows, "与实验参考值对比")
        try:
            tv.tag_configure("mob_out", foreground="#b3261e")
            for iid, b in zip(tv.get_children(), bad):
                if b:
                    tv.item(iid, tags=("mob_out",))
        except Exception:  # noqa: BLE001
            pass
        dlg.ref_outside = sum(bad)
        if any(r[6] for r in rows):
            _banner(dlg, f"{len(rows) - dlg.ref_outside} / {len(rows)} 个值落在实测范围内" +
                    ("；红色行超出实测范围" if dlg.ref_outside else ""), bool(dlg.ref_outside))
        return
    src = next((x for x in files if x.name.startswith("ref_") and x.name.endswith("_sources.csv")), None)
    if src is not None:
        with open(src, encoding="utf-8") as fh:
            rows = [(r["name"], r["quantity"], r["value"], f"{r['lo']} – {r['hi']}" if r.get("lo") else "",
                     r["source"]) for r in csv.DictReader(fh)]
        _table(dlg, [("分子", 70), ("物理量", 100), ("参考值", 80), ("实测范围", 110), ("参考出处", 380)], rows, "实验参考值与出处")


RESULT_VIEWS["bench-ref"] = _view_bench_ref


def after_run(dlg, files):
    """After a command window ran: remember film files for later forms, then the result view of the command."""
    film = {}
    for q in (files if dlg.cmd.get() in FILM_WRITERS else []):
        if q.name.endswith("_sites.csv") and "sites" not in film:
            film["sites"] = str(q)
        elif q.name.endswith("_pairs.csv") and "pairs" not in film:
            film["pairs"] = str(q)
        elif q.name.endswith("_lambda.json") and dlg.cmd.get() in ("film-units","film-outer"):   # v2.3: unit λ for film-kmc
            film["lambda_json"] = str(q)
    if film:
        dlg.app.config_data.setdefault("film_last", {}).update(film)
    view = RESULT_VIEWS.get(dlg.cmd.get())
    if view is not None:
        view(dlg, files)
    mark_warnings(dlg)


# ---------------------------------------------------------------------------------------------- what to do (v1.82)
ACTION_LABELS = {"programs": "程序路径设置…", "structure": "打开结构 / 晶体…", "folder": "打开输出文件夹",
                 "settings": "设置工作目录…"}


def page_names(app):
    return [r[1] for r in search_entries(app) if r[0] == "page"]


def action_label(act):
    kind = act[0]
    if kind == "page":
        from .gui_domains import page_title
        return T("打开") + f"“{T(page_title(act[1]))}”"
    if kind == "flag":
        return T("转到") + f" {act[1]}"
    if kind == "pip":
        return T("复制安装命令")
    return T(ACTION_LABELS.get(kind, kind))


def run_action(app, act, dlg=None):
    """Carry out one action of errorhelp.diagnose."""
    kind = act[0]
    if kind == "page":
        return app.show_page(act[1])
    if kind == "programs":
        from .gui import ProgramsDialog
        return ProgramsDialog(app)
    if kind == "structure":
        app.show_page("结构/晶体")
        return app.struct_tab.open_file()
    if kind == "settings":
        return app.set_workdir()
    if kind == "folder":
        return open_folder(getattr(dlg, "rundir", None) or app.config_data.get("workdir") or Path.cwd())
    if kind == "pip":
        app.clipboard_clear()
        app.clipboard_append(f"pip install {act[1]}")
        return app.log(T("已复制：") + f"pip install {act[1]}")
    if kind == "flag" and dlg is not None:
        return focus_flag(dlg, act[1])


def focus_flag(dlg, flag):
    """Show the field of an option in a command window: unfold, scroll to it, focus it and mark its label."""
    for a, kind, var, f in dlg.widgets:
        if f != flag:
            continue
        w = var if isinstance(var, tk.Widget) else None
        if w is None:                                   # StringVar / BooleanVar: find the entry bound to it
            for child in _walk(dlg):
                try:
                    if str(child.cget("textvariable")) == str(var) or str(child.cget("variable")) == str(var):
                        w = child
                        break
                except Exception:  # noqa: BLE001
                    continue
        if w is None:
            return None
        try:
            if not w.winfo_ismapped():                  # folded: open the "other options" box
                for b in _walk(dlg):
                    if b.winfo_class() == "TButton" and "▾" in str(b.cget("text")):
                        b.invoke()
            w.focus_set()
            info = w.grid_info()
            for lab in w.master.grid_slaves(row=int(info.get("row", 0)), column=0):
                lab.configure(foreground="#b3261e")
        except Exception:  # noqa: BLE001
            pass
        dlg.focused_flag = flag
        return w
    return None


def _walk(w):
    for c in w.winfo_children():
        yield c
        yield from _walk(c)


class HelpBox(ttk.LabelFrame):
    """"怎么办": cause, next step and one button per action, under the output of a failed run or in an error window."""

    def __init__(self, parent, app, helps, dlg=None):
        super().__init__(parent, text=T("怎么办"), padding=(10, 6))
        self.buttons = []
        for h in helps:
            ttk.Label(self, text=f"• {T(h['why'])}：{T(h['todo'])}", wraplength=620, justify="left").pack(anchor="w")
            if h["actions"]:
                row = ttk.Frame(self)
                row.pack(anchor="w", pady=(2, 4), padx=(14, 0))
                for act in h["actions"]:
                    b = ttk.Button(row, text=action_label(act),
                                   command=safe(app)(lambda a=act: run_action(app, a, dlg)))
                    b.pack(side="left", padx=(0, 6))
                    self.buttons.append((act, b))


def show_command_help(dlg, txt):
    """After a failed run of a command window: the advice under the output (replaces the previous one)."""
    from .errorhelp import diagnose
    old = getattr(dlg, "_help_box", None)
    if old is not None:
        try:
            old.destroy()
        except Exception:  # noqa: BLE001
            pass
        dlg._help_box = None
    helps = diagnose(txt, page_names(dlg.app))
    dlg.helps = helps
    if not helps:
        return None
    box = HelpBox(dlg.res, dlg.app, helps, dlg)
    first = [w for w in dlg.res.pack_slaves() if w is not box]
    if first:
        box.pack(fill="x", pady=(4, 4), before=first[0])
    else:
        box.pack(fill="x", pady=(4, 4))
    dlg._help_box = box
    return box


class ErrorWindow(tk.Toplevel):
    """An error with what to do about it (used instead of a plain message box when the advice has actions)."""

    def __init__(self, app, title, message, helps):
        super().__init__(app)
        self.title(T(title))
        try:
            self.configure(background=PALETTE["bg"])
            self.transient(app)
        except Exception:  # noqa: BLE001
            pass
        top = ttk.Frame(self, padding=12)
        top.pack(fill="both", expand=True)
        ttk.Label(top, text=T(message), wraplength=620, justify="left",
                  foreground="#b3261e").pack(anchor="w", pady=(0, 8))
        self.box = HelpBox(top, app, helps)
        self.box.pack(fill="x")
        bar = ttk.Frame(top)
        bar.pack(fill="x", pady=(10, 0))
        ttk.Button(bar, text="关闭", command=self.destroy).pack(side="right")
        ttk.Button(bar, text="复制错误信息", command=lambda: (self.clipboard_clear(),
                                                        self.clipboard_append(str(message)))).pack(side="right", padx=6)


# ---------------------------------------------------------------------------------------------- figure panels (v1.86)
def recent_images(app, limit=30):
    """Newest PNG figures of the output folder (and its sub-folders one level down)."""
    from .gui import default_output_dir
    base = Path(default_output_dir(app.config_data))
    found = []
    for pat in ("*.png", "*/*.png"):
        try:
            found += [q for q in base.glob(pat) if q.is_file()]
        except OSError:
            continue
    return sorted(set(found), key=lambda q: -q.stat().st_mtime)[:limit]


class FigurePanelWindow(ScreenWindow):
    """File → 论文多面板图: several result figures in one figure with (a), (b) … at a journal width."""

    @classmethod
    def open(cls, app):
        w = getattr(app, "_figpanel_win", None)
        try:
            if w is not None and w.winfo_exists():
                w.deiconify()
                w.lift()
                return w
        except Exception:  # noqa: BLE001
            pass
        app._figpanel_win = cls(app)
        return app._figpanel_win

    def __init__(self, app):
        from .figpanel import WIDTHS_CM
        super().__init__(app)
        self.app = app
        self.paths = []
        self.title(T("论文多面板图") + " — Mobilis")
        try:
            self.geometry("1040x640")
            self.configure(background=PALETTE["bg"])
        except Exception:  # noqa: BLE001
            pass
        self.protocol("WM_DELETE_WINDOW", self.withdraw)
        self.screen_control()
        left = ttk.Frame(self, padding=10)
        left.pack(side="left", fill="y")
        ttk.Label(left, text="按顺序排列的分图 (a, b, c …)").pack(anchor="w")
        self.lb = tk.Listbox(left, width=44, height=14, exportselection=False)
        self.lb.pack(fill="y", expand=True)
        bar = ttk.Frame(left)
        bar.pack(fill="x", pady=4)
        S = safe(app)
        for text, fn in (("添加图片…", self.add_files), ("加入最近的结果图", self.add_recent), ("上移", lambda: self.move(-1)),
                         ("下移", lambda: self.move(1)), ("删除", self.remove)):
            ttk.Button(bar, text=text, command=S(fn)).pack(side="left", padx=(0, 3))
        opt = ttk.LabelFrame(left, text="版式", padding=(8, 4))
        opt.pack(fill="x", pady=(6, 0))
        self.width = tk.StringVar(value="双栏 17.8 cm")
        self.cols = tk.StringVar(value="0")
        self.label = tk.StringVar(value="(a)")
        self.dpi = tk.StringVar(value="600")
        rows = (("期刊宽度", ttk.Combobox(opt, textvariable=self.width, values=list(WIDTHS_CM), state="readonly", width=16)),
                ("列数 (0 = 自动)", ttk.Spinbox(opt, from_=0, to=6, textvariable=self.cols, width=6)),
                ("分图标号", ttk.Combobox(opt, textvariable=self.label, values=["(a)", "a", "A", "a)", ""], state="readonly",
                                      width=6)),
                ("分辨率 / dpi", ttk.Combobox(opt, textvariable=self.dpi, values=["300", "600", "1200"], width=6)))
        for r, (lab, w) in enumerate(rows):
            ttk.Label(opt, text=lab).grid(row=r, column=0, sticky="w", pady=2)
            w.grid(row=r, column=1, sticky="w", pady=2)
        act = ttk.Frame(left)
        act.pack(fill="x", pady=8)
        ttk.Button(act, text="预览", command=S(self.preview)).pack(side="left")
        ttk.Button(act, text="导出 (PNG / TIFF / PDF)…", command=S(self.export)).pack(side="left", padx=6)
        self.info = ttk.Label(left, text="", foreground=PALETTE["muted"], wraplength=320)
        self.info.pack(anchor="w")
        from .gui import PlotPanel
        self.plot = PlotPanel(self, figsize=(6.4, 5.2))
        self.plot.pack(side="left", fill="both", expand=True, padx=(0, 10), pady=10)

    def _refresh(self):
        self.lb.delete(0, "end")
        from .figpanel import panel_labels
        labs = panel_labels(len(self.paths), self.label.get() or "(a)") if self.paths else []
        for lab, p in zip(labs, self.paths):
            self.lb.insert("end", f"{lab}  {Path(p).name}")

    def add(self, paths):
        for p in paths:
            if str(p) not in self.paths:
                self.paths.append(str(p))
        self._refresh()

    def add_files(self):
        from .gui import filedialog
        ps = filedialog.askopenfilenames(parent=self, filetypes=[("PNG", "*.png"), ("所有文件", "*.*")],
                                         initialdir=self.app.config_data.get("workdir") or None)
        self.add(list(ps or []))

    def add_recent(self):
        imgs = recent_images(self.app, 6)
        if not imgs:
            raise ValueError("输出文件夹中还没有结果图")
        self.add(list(reversed(imgs)))

    def move(self, d):
        sel = self.lb.curselection()
        if not sel:
            return
        i = sel[0]
        j = i + d
        if 0 <= j < len(self.paths):
            self.paths[i], self.paths[j] = self.paths[j], self.paths[i]
            self._refresh()
            self.lb.selection_set(j)

    def remove(self):
        for i in reversed(self.lb.curselection()):
            del self.paths[i]
        self._refresh()

    def _compose(self, out, dpi):
        from .figpanel import WIDTHS_CM, compose
        return compose(self.paths, out, WIDTHS_CM[self.width.get()], int(self.cols.get() or 0), self.label.get(),
                       dpi)

    def preview(self):
        import tempfile
        import matplotlib.image as mpimg
        out = Path(tempfile.mkdtemp()) / "preview.png"
        r = self._compose(out, 150)
        fig = self.plot.fig
        fig.clf()
        ax = fig.add_subplot(111)
        ax.imshow(mpimg.imread(str(out)))
        ax.set_axis_off()
        fig.tight_layout()
        self.plot.canvas.draw_idle()
        self.info.configure(text=f"{r['rows']} × {r['cols']}，{r['size_cm'][0]:.1f} × {r['size_cm'][1]:.1f} cm")
        self.last = r
        return r

    def export(self, path=None):
        from .gui import filedialog
        if not self.paths:
            raise ValueError("没有选择图片")
        p = path or filedialog.asksaveasfilename(parent=self, defaultextension=".png", initialfile="figure_panels.png",
                                                 filetypes=[("PNG", "*.png"), ("TIFF", "*.tif"), ("PDF", "*.pdf")])
        if not p:
            return None
        r = self._compose(p, int(self.dpi.get() or 600))
        self.app.log(T("已导出多面板图：") + f"{p} ({r['size_cm'][0]:.1f} × {r['size_cm'][1]:.1f} cm)")
        self.last = r
        return r


# ---------------------------------------------------------------------------------------------- v1.94 lattice views
def _json_named(dlg, files, suffix, default=None):
    """The JSON a run wrote: among the listed files, else <--out>.json or default next to the main input."""
    import json
    q = next((x for x in files if x.name.endswith(suffix)), None)
    if q is None:
        w = {(f or a.dest): (v.var if hasattr(v, "var") else v) for a, k, v, f in dlg.widgets}
        out = str(w["--out"].get()).strip() if "--out" in w else ""
        base = Path(getattr(dlg, "rundir", None) or Path.cwd())
        cands = []
        if out:
            cands.append(Path(out + ".json") if Path(out).is_absolute() else base / (out + ".json"))
        if default:
            cands.append(default(w))
        q = next((c for c in cands if c is not None and c.is_file()), None)
    if q is None:
        return None, None
    return q, json.loads(q.read_text(encoding="utf-8"))


def _beside(w, key, suffix):
    v = str(w[key].get()).strip() if key in w else ""
    return Path(os.path.splitext(v)[0] + suffix) if v else None


CAR = {"hole": "空穴", "electron": "电子"}


def _view_adp_disorder(dlg, files):
    q, r = _json_named(dlg, files, "_adp.json", lambda w: _beside(w, "cif", "_adp.json"))
    if r is None:
        return
    rows = []
    for g in r.get("groups") or []:
        for car in ("hole", "electron"):
            c = g.get(car)
            if not c:
                continue
            sh = sorted((c.get("shares") or {}).items(), key=lambda kv: -kv[1])[:2]
            rows.append((str(g.get("id", "")), T(CAR[car]), f"{c['J0_meV']:.1f}", f"{c['sigma_meV']:.1f}",
                         f"{c['sigma_lib_meV']:.1f}", "" if c.get("sigma_lin_meV") is None else f"{c['sigma_lin_meV']:.1f}",
                         ", ".join(f"{k} {100 * v:.0f}%" for k, v in sh)))
    _table(dlg, [("二聚体组", 70), ("载流子", 60), ("J0 / meV", 80), ("σ / meV", 80), ("σ_lib / meV", 90),
                 ("σ_lin / meV", 90), ("主要运动", 200)], rows, "转移积分的动态无序")
    summ = r.get("summary") or {}
    adp = dlg.app.config_data.setdefault("adp_last", {})
    adp.update({"json": str(q), "cif": str(r.get("cif", "")),
                "sigma": {car: s["sigma_over_J_mid"] for car, s in summ.items() if s}})
    parts = [f"{T(CAR.get(car, car))} σ/J̄ = {s['sigma_over_J_lib']:.2f} … {s['sigma_over_J']:.2f} "
             f"(几何平均 {s['sigma_over_J_mid']:.2f})" for car, s in summ.items() if s]
    tl = r.get("tlt") or {}
    for car, t in tl.items():
        parts.append(f"{T(CAR.get(car, car))} μ_TLT {t['mu_lower_sigma']:.3g} … {t['mu_upper_sigma']:.3g} cm²/Vs")
    if parts:
        _banner(dlg, "；".join(parts), False)
    old = getattr(dlg, "_adp_bar", None)
    if old is not None:
        old.destroy()
    bar = ttk.Frame(dlg.res)
    bar.pack(fill="x", pady=(4, 0))
    for car, s in summ.items():
        if s:
            ttk.Button(bar, text=T("用 σ/J̄ 跑 tlt") + f" ({T(CAR.get(car, car))})",
                       command=safe(dlg.app)(lambda c=car: tlt_from_adp(dlg.app, c))).pack(side="left", padx=(0, 4))
    dlg._adp_bar = bar


def tlt_from_adp(app, carrier):
    """Open tlt with the CIF, the carrier and σ/J̄ (geometric mean of the bounds) of the last adp-disorder run."""
    adp = app.config_data.get("adp_last", {})
    d = app.open_command("tlt")
    w = {(f or a.dest): (v.var if hasattr(v, "var") else v) for a, k, v, f in d.widgets}
    sig = (adp.get("sigma") or {}).get(carrier)
    if sig is not None and "--sigma" in w:
        w["--sigma"].set(f"{sig:.3f}")
    if "--carrier" in w:
        w["--carrier"].set(carrier)
    if adp.get("cif") and "cif" in w:
        w["cif"].set(adp["cif"])
    return d


def fill_tltmap_adp(dlg):
    """tlt-map: --adp-json from the _adp.json next to the CIF (or of the last adp-disorder run on the same CIF)."""
    if dlg.cmd.get() != "tlt-map":
        return
    w = {(f or a.dest): (v.var if hasattr(v, "var") else v) for a, k, v, f in dlg.widgets}
    if "--adp-json" not in w or "cif" not in w:
        return
    adp = dlg.app.config_data.get("adp_last", {})

    def fill(*_):
        if str(w["--adp-json"].get()).strip():
            return
        cif = str(w["cif"].get()).strip()
        if not cif:
            return
        c = _beside(w, "cif", "_adp.json")
        if c is not None and c.is_file():
            w["--adp-json"].set(str(c))
        elif adp.get("json") and adp.get("cif") and Path(adp["cif"]).resolve() == Path(cif).resolve():
            w["--adp-json"].set(adp["json"])
    try:
        w["cif"].trace_add("write", fill)
    except Exception:  # noqa: BLE001
        pass
    fill()


def _view_tlt_map(dlg, files):
    q, r = _json_named(dlg, files, "_tltmap.json", lambda w: _beside(w, "cif", "_tltmap.json"))
    if r is None:
        return
    rows, frus = [], []
    for car, c in (r.get("carriers") or {}).items():
        m, g = c.get("map") or {}, c.get("tlt") or {}
        loop = "" if not m.get("loop") else (T("回路受挫") if m.get("frustrated") else T("回路不受挫"))
        rows.append((T(CAR.get(car, car)), f"{m.get('J_a', 0):.1f}", f"{m.get('J_b', 0):.1f}", f"{m.get('J_c', 0):.1f}",
                     f"{m.get('J_bar', 0):.1f}", f"{m.get('theta', 0):.3f}", f"{m.get('phi', 0):.3f}", loop or T("一维 (无回路)"),
                     f"{g['actual']['mu_mean']:.3g}" if g else "", f"×{g['gain_ideal']:.2f}" if g else ""))
        if m.get("frustrated"):
            frus.append(T(CAR.get(car, car)))
    tv = _table(dlg, [("载流子", 60), ("J_a", 60), ("J_b", 60), ("J_c", 60), ("J̄ / meV", 70), ("Θ", 60), ("φ", 60),
                      ("回路符号", 90), ("μ̄ (模型)", 80), ("理想增益", 80)], rows, "能带各向异性")
    try:
        tv.tag_configure("mob_out", foreground="#b3261e")
        for iid, row in zip(tv.get_children(), rows):
            if row[7] == T("回路受挫"):
                tv.item(iid, tags=("mob_out",))
    except Exception:  # noqa: BLE001
        pass
    dlg.tltmap_frustrated = frus
    if frus:
        _banner(dlg, "、".join(frus) + "：回路受挫 (能带边有一个反键耦合，Θ > π/2)，迁移率受限；改变堆积使三个耦合同号可大幅提高",
                True)
    elif rows:
        _banner(dlg, "回路不受挫；Θ、φ 越接近理想值 (各向同性)，迁移率越高", False)


def _view_tlt(dlg, files):
    """tlt --optcond: μ(ω) with the displaced Drude peak."""
    import json
    q = next((x for x in files if "_optcond_" in x.name and x.suffix == ".json"), None)
    if q is None:
        return
    r = json.loads(q.read_text(encoding="utf-8"))
    fig = _figure(dlg)
    ax = fig.add_subplot(1, 1, 1)
    ax.plot(r.get("omega_THz") or [], r.get("mu_omega") or [], color="#3C5DA8")
    if r.get("displaced_drude"):
        ax.axvline(r["peak_THz"], color="#C8553D", ls=":")
    ax.set_xlabel(T("频率") + " / THz")
    ax.set_ylabel("μ(ω) / cm² V⁻¹ s⁻¹")
    fig.tight_layout()
    dlg.plot.canvas.draw_idle()
    dlg.optcond_peak = r.get("peak_THz") if r.get("displaced_drude") else None
    if r.get("displaced_drude"):
        _banner(dlg, f"位移 Drude 峰 {r['peak_THz']:.2f} THz：瞬态局域化的标志，可与太赫兹光电导实验对照", False)
    else:
        _banner(dlg, "μ(ω) 的最大值在 ω = 0 (计算范围内类 Drude)", False)


def _view_fet_check(dlg, files):
    q, r = _json_named(dlg, files, "_fet.json", lambda w: _beside(w, "transfer", "_fet.json"))
    if r is None:
        return
    rows = [(T("报告的峰值迁移率"), f"{r['mu_claimed']:.3g}"), (T("可靠性因子 r"), f"{r['r']:.2f}"),
            (T("有效迁移率 r·μ"), f"{r['mu_eff']:.3g}"), ("V_th / V", f"{r['Vth']:.2f}")]
    tl = r.get("tlm")
    if tl:
        rows += [(T("接触电阻 R_c·W / Ω cm"), f"{tl['Rc_W_ohm_cm']:.3g}"), (T("本征迁移率 (TLM)"), f"{tl['mu_intrinsic']:.3g}")]
    _table(dlg, [("检查项", 200), ("数值 / cm²/Vs", 120)], rows, "FET 迁移率检查")
    warn = r.get("warnings") or []
    dlg.fet_warn = len(warn)
    for w_ in reversed(warn):
        _banner(dlg, w_, True)
    _banner(dlg, f"r = {r['r']:.2f}：有效迁移率 {r['mu_eff']:.3g} cm²/Vs" +
            ("；与计算比较时用有效迁移率" if r["r"] < 0.9 else ""), r["r"] < 0.5)


def _view_mu_t(dlg, files):
    q, r = _json_named(dlg, files, "mu_t.json", lambda w: Path(getattr(dlg, "rundir", None) or Path.cwd()) / "mu_t.json")
    if r is None:
        return
    rows = []
    for s in r.get("series") or []:
        f = s.get("fit") or {}
        rows.append((s["name"], T("计算") if s.get("kind") == "calc" else T("实测"), f"{f.get('n', 0):.2f}",
                     f"{1000 * f.get('Ea_eV', 0):.0f}", str(f.get("signature", ""))))
    _table(dlg, [("数据系列", 160), ("类型", 60), ("n (μ ∝ T⁻ⁿ)", 100), ("E_a / meV", 90), ("温度特征", 120)], rows,
           "迁移率–温度拟合")
    comps = r.get("comparisons") or []
    diff = [c for c in comps if not c.get("same_signature")]
    dlg.mut_diff = len(diff)
    for c in reversed(comps):
        _banner(dlg, f"{c['calc']} 与 {c['exp']}：Δn = {c['delta_n']:+.2f}，ΔE_a = {c['delta_Ea_meV']:+.0f} meV" +
                ("，温度特征不同 (器件中的陷阱、晶界或接触可用 fet-check 检查)" if not c.get("same_signature") else ""),
                not c.get("same_signature"))


RESULT_VIEWS.update({"adp-disorder": _view_adp_disorder, "tlt-map": _view_tlt_map, "tlt": _view_tlt,
                     "fet-check": _view_fet_check, "mu-t": _view_mu_t})


# ---------------------------------------------------------------------------------------------- v1.96 ff-build
def _itp_dihedral(itp, j, k):
    """i, j, k, l of the first proper dihedral of the itp around the bond j–k (atom numbers from 1)."""
    sec = ""
    try:
        lines = Path(itp).read_text(encoding="utf-8", errors="replace").splitlines()
    except OSError:
        return None
    for ln in lines:
        s = ln.split(";")[0].strip()
        if s.startswith("["):
            sec = s.strip("[] ").lower()
            continue
        if sec != "dihedrals" or not s:
            continue
        p = s.split()
        try:
            a, b, c, d = (int(x) for x in p[:4])
        except ValueError:
            continue
        if (b, c) == (j, k):
            return a, b, c, d
        if (b, c) == (k, j):
            return d, c, b, a
    return None


def _view_ff_build(dlg, files):
    q, r = _json_named(dlg, files, "_ffbuild.json")
    if r is None:
        w = {(f or a.dest): (v.var if hasattr(v, "var") else v) for a, k, v, f in dlg.widgets}
        out = str(w["--out"].get()).strip() if "--out" in w else ""
        base = Path(getattr(dlg, "rundir", None) or Path.cwd())
        d = (Path(out) if Path(out).is_absolute() else base / out) if out else base
        q = next(iter(sorted(d.glob("*_ffbuild.json"))), None) if d.is_dir() else None
        if q is None:
            return
        import json
        r = json.loads(q.read_text(encoding="utf-8"))
    rows = [(T("原子数"), str(r.get("atoms", ""))),
            (T("键 / 键角 / 二面角"), f"{r.get('bonds', 0)} / {r.get('angles', 0)} / {r.get('dihedrals', 0)}"),
            (T("原子类型"), ", ".join(f"{k}×{v}" for k, v in (r.get("types") or {}).items())),
            (T("电荷来源"), str(r.get("charges", ""))),
            (T("总电荷 / 偶极矩"), f"{r.get('total_charge', 0):+.3f} e / {r.get('dipole_D', 0):.2f} D")]
    _table(dlg, [("项目", 150), ("内容", 420)], rows, "生成的力场")
    itp, gro = r.get("itp"), r.get("gro")
    if itp and not Path(itp).is_absolute():
        itp = str(q.parent / Path(itp).name)
    if gro and not Path(gro).is_absolute():
        gro = str(q.parent / Path(gro).name)
    dlg.app.config_data["ff_last"] = {"itp": itp, "gro": gro}
    w = {(f or a.dest): (v.var if hasattr(v, "var") else v) for a, k, v, f in dlg.widgets}
    struct = str(w["structure"].get()).strip() if "structure" in w else ""
    old = getattr(dlg, "_ff_bar", None)
    if old is not None:
        old.destroy()
    bar = ttk.Frame(dlg.res)
    bar.pack(fill="x", pady=(4, 0))
    S = safe(dlg.app)
    ttk.Button(bar, text=T("用此力场做 bulk-setup"), command=S(lambda: bulk_from_ff(dlg.app))).pack(anchor="w")
    tors = r.get("torsions_to_fit") or []
    dlg.ff_torsions = []
    if tors:
        ttk.Label(bar, text=T("通用势垒的柔性二面角 (建议用 torsion-gen 扫描后 torsion-fit 拟合)：")).pack(anchor="w",
                                                                                                 pady=(4, 0))
        for t in tors[:12]:
            j, k = t["bond"]
            dih = _itp_dihedral(itp, j, k) if itp else None
            dlg.ff_torsions.append(dih)
            lab = f"{T('扫描')} {j}–{k} ({'–'.join(t.get('types', []))})"
            ttk.Button(bar, text=lab, command=S(lambda d_=dih: torsion_from_ff(dlg.app, struct, d_))).pack(anchor="w")
    dlg._ff_bar = bar
    _banner(dlg, f"力场已写出：{Path(itp).name if itp else ''}；{len(tors)} 个柔性二面角用通用势垒" +
            ("，正式计算前建议拟合" if tors else ""), bool(tors))


def bulk_from_ff(app):
    ff = app.config_data.get("ff_last", {})
    d = app.open_command("bulk-setup")
    w = {(f or a.dest): (v.var if hasattr(v, "var") else v) for a, k, v, f in d.widgets}
    for flag, key in (("--itp", "itp"), ("--geom", "gro")):
        if flag in w and ff.get(key):
            w[flag].set(ff[key])
    return d


def torsion_from_ff(app, structure, dih):
    d = app.open_command("torsion-gen")
    w = {(f or a.dest): (v.var if hasattr(v, "var") else v) for a, k, v, f in d.widgets}
    if structure and "structure" in w:
        w["structure"].set(structure)
    if dih and "--atoms" in w:
        w["--atoms"].set(",".join(str(x) for x in dih))
    return d


RESULT_VIEWS["ff-build"] = _view_ff_build


# ---------------------------------------------------------------------------------------------- v1.97 site-conf
CONF_KIND = {"map": "EHT→DFT 映射", "gauss": "DFT 静态 σ (高斯)", "none": "构象项未加入"}


def _view_site_conf(dlg, files):
    import json
    q = None
    for x in files:
        if x.suffix == ".json":
            try:
                r = json.loads(x.read_text(encoding="utf-8"))
            except Exception:  # noqa: BLE001
                continue
            if isinstance(r, dict) and "fits" in r:
                q = r
                break
    if q is None:
        return
    rows, none = [], []
    for res, f in (q.get("fits") or {}).items():
        for k in ("IP", "EA"):
            if k not in f:
                continue
            d = f[k]
            kind = ((f.get("model") or {}).get(k) or {}).get("kind", "")
            sp = ((q.get("sigma") or {}).get(res) or {}).get(k) or {}
            sig = sp.get("sigma_static_corr_eV", sp.get("sigma_total_eV"))
            rows.append((res, k, f"{d.get('b', 0):.2f}", "—" if d.get("R2") is None else f"{d['R2']:.2f}",
                         f"{1000 * d.get('rmse_eV', 0):.0f}", T(CONF_KIND.get(kind, kind)),
                         "" if sig is None else f"{1000 * sig:.0f}"))
            if kind == "none":
                none.append(f"{res} {k}")
    _table(dlg, [("残基名", 70), ("物理量", 60), ("拟合斜率", 70), ("R²", 60), ("残差 / meV", 90), ("构象项模型", 150),
                 ("静态 σ / meV", 100)], rows, "构象无序校准")
    dlg.conf_none = none
    scr = []                                                   # v2.0: gas phase → in the film
    for res, d in (q.get("screening") or {}).items():
        for k, x in d.items():
            scr.append(f"{res} {k} {1000 * x['gas']['sigma_static_corr_eV']:.0f} → "
                       f"{1000 * x['env']['sigma_static_corr_eV']:.0f} meV")
    dlg.conf_screening = scr
    if q.get("conf_source") == "env" and scr:
        _banner(dlg, "环境中的构象项 (静态 σ，气相 → 薄膜中)：" + "；".join(scr), False)
    if none:
        _banner(dlg, "、".join(none) + "：构象项未加入 (映射 R² 太低，且没有同一分子多帧的 DFT 静态 σ)", True)
    few, ok = [], []                                           # v2.2: is the conformer sample large enough?
    for res, d in (q.get("sampling") or {}).items():
        for k, x in d.items():
            txt = (f"{res} {k} {1000 * x['sigma_eV']:.0f} ± {1000 * (x.get('se_eV') or 0):.0f} meV "
                   f"({x['molecules']} {T('个分子')})")
            if x.get("molecules_needed"):
                few.append(txt + f" → {T('约需')} {x['molecules_needed']} {T('个分子')}")
            else:
                ok.append(txt)
    dlg.conf_sampling_few, dlg.conf_sampling_ok = few, ok
    if few:
        _banner(dlg, "构象样本不足 (自举标准误差)：" + "；".join(few) + "。可用 --extend-molecules 补新分子", True)
    elif ok:
        _banner(dlg, "构象样本足够：" + "；".join(ok), False)
    pol = []
    for res, d in (q.get("polarize") or {}).items():
        for k, x in d.items():
            pol.append(f"{res} {k} σ {x['sigma_meV']:.0f} meV")
    dlg.conf_polarize = pol
    if pol:
        _banner(dlg, "构象专属电荷的极化修正 (构象间)：" + "；".join(pol), False)
    rl = []
    for res, d in (q.get("relax") or {}).items():
        for k, x in d.items():
            rl.append(f"{res} {k} {1000 * x['md']['sigma_static_corr_eV']:.0f} → "
                      f"{1000 * x['relax']['sigma_static_corr_eV']:.0f} meV")
    dlg.conf_relax = rl
    if rl:
        _banner(dlg, "局部弛豫后的静态构象 σ (MD 几何 → 弛豫)：" + "；".join(rl), False)


RESULT_VIEWS["site-conf"] = _view_site_conf


# ---------------------------------------------------------------------------------------------- v2.0 film-kmc
def _view_film_kmc(dlg, files):
    """The mobility to quote: direct solution, non-dispersive extrapolation and the range (v2.0 mu_report)."""
    import json
    q = None
    for x in sorted(files, key=lambda p: p.name):
        if x.suffix != ".json":
            continue
        try:
            r = json.loads(x.read_text(encoding="utf-8"))
        except Exception:  # noqa: BLE001
            continue
        if isinstance(r, dict) and isinstance(r.get("carriers"), dict) and "rate" in r:
            q = r
            break
    if q is None:
        return
    rows, small, ranges = [], [], {}
    for car in ("hole", "electron"):
        rr = q["carriers"].get(car)
        if not rr or not isinstance(rr, list):
            continue
        m = rr[0].get("mu_report")
        if not m:
            continue
        name = T({"hole": "空穴", "electron": "电子"}[car])
        ex = m.get("extrapolated")
        rng = f"{m['low']:.2e} – {m['high']:.2e}" if m["low"] != m["high"] else f"{m['mu']:.2e}"
        rows.append((name, f"{m['mu']:.2e}", "—" if ex is None else f"{ex:.2e}", rng, f"{m['n_eff_sites']:.0f}",
                     f"{m['sigma_kT']:.1f}", _range_cell(rr[0].get("error_range"))))
        ranges[car] = rr[0].get("error_range")
        if not m["converged"]:
            small.append(name)
    if not rows:
        return
    _table(dlg, [("载流子", 70), ("直接解", 100), ("非色散外推", 110), ("报告区间 / cm²V⁻¹s⁻¹", 190),
                 ("有效占据位点", 100), ("σ/kT", 60), (_range_title(), 200)], rows, "迁移率结论")
    dlg.kmc_small = small
    if small:
        _banner(dlg, f"{'、'.join(small)}：薄膜太小，单个数值不收敛；与实验比较时用区间 (或用“迁移率随盒子尺寸外推”)", True)
    elif not any(e and e["order_of_magnitude"] for e in ranges.values()):
        _banner(dlg, "有效占据位点数足够，直接解可以直接与实验比较", False)
    _range_banner(dlg, ranges)


RESULT_VIEWS["film-kmc"] = _view_film_kmc


# ---------------------------------------------------------------------------------------------- v2.1 views
def _json_with(files, key):
    import json
    for x in sorted(files, key=lambda p: p.name):
        if x.suffix != ".json":
            continue
        try:
            r = json.loads(x.read_text(encoding="utf-8"))
        except Exception:  # noqa: BLE001
            continue
        if isinstance(r, dict) and key in r:
            return r
    return None


def _view_film_units(dlg, files):
    """Units per species: localization of the unit orbitals, J_intra, unit energy gap, localized fraction."""
    r = _json_with(files, "report")
    if r is None or "units" not in r:
        return
    rows, split, keep = [], [], []
    for key, d in r["report"].items():
        res, car = key.split(":")
        name = f"{res} {T({'hole': '空穴', 'electron': '电子'}.get(car, car))}"
        fr = d.get("frac_localized")
        rows.append((name, str(d["units"]), f"{100 * d['population_mean']:.0f}%",
                     "—" if "rms_J_intra_meV" not in d else f"{d['rms_J_intra_meV']:.1f}",
                     "—" if "median_gap_meV" not in d else f"{d['median_gap_meV']:.0f}",
                     "—" if fr is None else f"{100 * fr:.0f}%"))
        if fr is not None:
            (split if fr >= 0.5 else keep).append(name)
    _table(dlg, [("分子 / 载流子", 120), ("单元数", 60), ("轨道在本单元", 100), ("分子内耦合 / meV", 120),
                 ("单元能差中位数 / meV", 140), ("定域在一个单元", 110)], rows, "分子内跳跃单元")
    dlg.units_split, dlg.units_keep = split, keep
    if split:
        _banner(dlg, f"{'、'.join(split)}：载流子多数定域在一个单元上，用单元网络计算迁移率 (位点与近邻对文件已填入下一步)", False)
    if keep:
        _banner(dlg, f"{'、'.join(keep)}：载流子多数在各单元间共享，整个分子作为一个位点更合适", True)
    ind = []                                                   # v2.3: induction of the localized charge
    for key, d in r["report"].items():
        if "mean_E_ind_meV" in d:
            ind.append(f"{key.split(':')[0]} {d['mean_E_ind_meV']:.0f} meV (σ {d['sigma_E_ind_meV']:.0f})")
    dlg.units_induction = ind
    if ind:
        _banner(dlg, "电荷定域在单元上的诱导能 (平均，σ)：" + "；".join(ind), False)
    lam = []
    for res, d in ((r.get("unit_lambda") or {}).get("lambda_eV") or {}).items():
        for car, vv in d.items():
            lam.append(f"{res} " + "/".join(f"{v:.3f}" for v in vv) + " eV")
    dlg.units_lambda = lam
    if lam:
        _banner(dlg, "单元重组能 λ：" + "；".join(lam) + "；单元 λ 文件已填入下一步的 film-kmc", False)


RESULT_VIEWS["film-units"] = _view_film_units


# ---------------------------------------------------------------------------------------------- v2.4 exp-compare
EXP_KIND_GUI = {"absorption": "吸收谱", "ple": "激发谱 (PLE)", "emission": "PL 发射", "phosphorescence": "磷光谱"}


def _view_exp_compare(dlg, files):
    """Measured against calculated: band table (peak, FWHM, overlap), Stokes shift, decay lifetimes and rates, n."""
    r = _json_with(files, "metrics")
    if r is None or "bands" not in r:
        return
    rows, far, good = [], [], []
    for kind, d in (r.get("bands") or {}).items():
        name = T(EXP_KIND_GUI.get(kind, kind))
        if "calc" in d and "exp" in d and "d_peak_meV" in d:
            rows.append((name, f"{d['calc']['peak_nm']:.1f}", f"{d['exp']['peak_nm']:.1f}", f"{d['d_peak_meV']:+.0f}",
                         f"{d['calc']['fwhm_meV']:.0f} / {d['exp']['fwhm_meV']:.0f}", f"{d['overlap_shifted']:.2f}"))
            (far if abs(d["d_peak_meV"]) >= 100 else good).append(f"{name} {d['d_peak_meV']:+.0f} meV")
        else:
            lab = "calc" if "calc" in d else "exp"
            m = d[lab]
            rows.append((name, f"{m['peak_nm']:.1f}" if lab == "calc" else "—",
                         f"{m['peak_nm']:.1f}" if lab == "exp" else "—", "—", f"{m['fwhm_meV']:.0f}", "—"))
    dec = r.get("decay")
    if dec:
        f = next((x for x in dec["fits"] if x["n"] == dec["preferred"]), dec["fits"][0])
        rows.append((T("寿命 τ / ns"), "—", " / ".join(f"{v:.3g}" for v in f["tau_ns"]), "—", "—", "—"))
    for k, v in (r.get("rates") or {}).items():
        rows.append((k, f"{v['calc']:.3g}", f"{v['exp']:.3g}", f"log {v['log10_ratio']:+.2f}", "—", "—"))
    nk = r.get("nk") or {}
    if "o" in nk:
        for L, v in nk["o"].get("probe", {}).items():
            rows.append((f"n_o ({L} nm)", f"{v['calc']:.3f}", f"{v['exp']:.3f}", f"{v['calc'] - v['exp']:+.3f}", "—", "—"))
    if not rows:
        return
    _table(dlg, [("项目", 110), ("计算", 90), ("实测", 90), ("峰位差 / meV", 100), ("半峰宽 计算/实测 / meV", 160),
                 ("对齐后线形重叠", 110)], rows, "计算与实测对比")
    dlg.exp_far, dlg.exp_good = far, good
    if far:
        _banner(dlg, "峰位偏差较大：" + "；".join(far) + "。线形另看“对齐后线形重叠”；按输出中的建议平移激发能后再比较", True)
    elif good:
        _banner(dlg, "峰位与实测相差在 100 meV 以内：" + "；".join(good), False)
    st = [v for k, v in r.items() if k.startswith("stokes_")]
    if st and "exp" in st[0]["stokes_meV"]:
        s_ = st[0]["stokes_meV"]
        _banner(dlg, f"Stokes 位移：实测 {s_['exp']:.0f} meV" + (f"，计算 {s_['calc']:.0f} meV" if "calc" in s_ else ""), False)
    kin = (dec or {}).get("kinetics")
    if kin and kin.get("model") == "prompt+delayed":
        _banner(dlg, f"由寿命与 PLQY：k_r = {kin['k_r_S1']:.2e}，k_ISC ≤ {kin['k_ISC']:.2e}，k_RISC = {kin['k_RISC']:.2e} s⁻¹", False)


RESULT_VIEWS["exp-compare"] = _view_exp_compare

# ---------------------------------------------------------------------------------------------- v2.5 solvato / pl-aniso
def _view_solvato(dlg, files):
    """Peaks and Stokes shift per solvent / host, ΔE_ST against polarity, Δμ fitted from a measured series."""
    r = _json_with(files, "lm_slope_cm")
    if r is None:
        return
    rows = []
    for x in r.get("rows", []):
        fa = f"{x['E_abs_nm']:.1f}" if x.get("E_abs_nm") else f"{x['shift_abs_meV']:+.0f} meV"
        fp = f"{x['E_em_nm']:.1f}" if x.get("E_em_nm") else f"{x['shift_em_meV']:+.0f} meV"
        rows.append((x["medium"], f"{x['eps']:.2f}", f"{x['delta_f']:.3f}", fa, fp,
                     f"{x['stokes_cm']:.0f}" if "stokes_cm" in x else "—",
                     f"{x['dEST_meV']:+.0f}" if "dEST_meV" in x else "—"))
    if not rows:
        return
    _table(dlg, [("溶剂 / 主体", 120), ("ε", 60), ("Δf", 70), ("吸收 / nm", 90), ("发射 / nm", 90),
                 ("Stokes / cm⁻¹", 100), ("ΔE_ST / meV", 100)], rows, "溶剂与主体中的峰位")
    dest = [x for x in r.get("rows", []) if "dEST_meV" in x]
    dlg.solv_dest = None
    if dest:
        lo, hi = min(dest, key=lambda x: x["eps"]), max(dest, key=lambda x: x["eps"])
        dlg.solv_dest = (lo["dEST_meV"], hi["dEST_meV"])
        _banner(dlg, f"ΔE_ST 随极性：{lo['medium']} {lo['dEST_meV']:+.0f} meV → {hi['medium']} {hi['dEST_meV']:+.0f} meV",
                hi["dEST_meV"] < 0 < lo["dEST_meV"])
    ex = r.get("exp") or {}
    fit = ex.get("fit") or {}
    dlg.solv_ratio = ex.get("dmu_ratio")
    if "dmu_D" in fit and ex.get("dmu_ratio") is not None:
        q = ex["dmu_ratio"]
        _banner(dlg, f"Δμ：计算 {r['dmu_D']:.2f} D，实测溶剂系列拟合 {fit['dmu_D']:.2f} D (比值 {q:.2f})" +
                ("；两者一致" if 0.8 <= q <= 1.2 else "；偏差超过 20%，见输出中的建议"), not 0.8 <= q <= 1.2)
    else:
        _banner(dlg, f"Δμ = {r['dmu_D']:.2f} D，Lippert–Mataga 斜率 {r['lm_slope_cm']:.0f} cm⁻¹", False)


RESULT_VIEWS["solvato"] = _view_solvato


def _view_pl_aniso(dlg, files):
    """r₀ and β, Perrin values per solvent, film series against concentration, fitted Förster radius."""
    r = _json_with(files, "r0")
    if r is None or "beta_deg" not in r:
        return
    rows = [("r₀", f"{r['r0']:.3f}", f"β = {r['beta_deg']:.1f}°")]
    for x in r.get("solution", []):
        rows.append((x["medium"], f"{x['r']:.3f}", f"θ_rot = {x['theta_ns']:.3g} ns"))
    for x in r.get("film", []):
        rows.append((f"{x['wt_percent']:g} wt%", f"{x['r']:.3f}", f"P(self) = {x['P_self']:.2f}"))
    _table(dlg, [("样品", 120), ("r (计算)", 90), ("说明", 200)], rows, "荧光偏振各向异性")
    dlg.aniso_r0 = r["r0"]
    if r["r0"] < 0:
        _banner(dlg, "r₀ < 0：吸收与发射不是同一个激发态 (激发到 S2 或更高的谱带)", True)
    else:
        _banner(dlg, f"基本各向异性 r₀ = {r['r0']:.3f} (β = {r['beta_deg']:.1f}°)", False)
    ex = r.get("exp") or {}
    if ex.get("r0_homo_fit_nm"):
        _banner(dlg, f"由实测浓度系列拟合的同分子 Förster 半径 R₀ = {ex['r0_homo_fit_nm']:.2f} nm", False)


RESULT_VIEWS["pl-aniso"] = _view_pl_aniso


CAL_QUALITY_GUI = {"good": "可靠", "fair": "一般", "poor": "差"}


def _view_film_couplings(dlg, files):
    """Calibration of the EHT couplings against DFT dimers: k, R², quality, robust k, outliers (v2.1)."""
    r = _json_with(files, "calibration")
    cal = (r or {}).get("calibration") or {}
    adv = cal.get("advice") or {}
    if not adv:
        return
    rows, poor = [], []
    for car, d in adv.items():
        name = T({"hole": "空穴", "electron": "电子"}.get(car, car))
        rows.append((name, f"{d['k']:.2f}", f"{d['k_median']:.2f}", "—" if d["R2"] is None else f"{d['R2']:.2f}",
                     str(d["n"]), T(CAL_QUALITY_GUI[d["quality"]]), str(len(d["outliers"]))))
        if d["quality"] == "poor" or "outliers" in d["advice"]:
            poor.append(name)
    _table(dlg, [("载流子", 70), ("k (最小二乘)", 100), ("k (中位数)", 90), ("R²", 60), ("参照对", 70), ("质量", 70),
                 ("偏差 > 3 倍", 90)], rows, "转移积分校准")
    dlg.calib_poor = poor
    if poor:
        _banner(dlg, f"{'、'.join(poor)}：校准不可靠，输出中列出了偏差大的二聚体和下一步建议", True)
    else:
        _banner(dlg, "校准可靠", False)


RESULT_VIEWS["film-couplings"] = _view_film_couplings


# ---------------------------------------------------------------------------------------------- v2.6 cif-substitute
def _view_cif_substitute(dlg, files):
    """New structures of a series: cell change, density, lattice energy, contacts and confidence per group."""
    r = _json_with(files, "parent_cell")
    if r is None:
        import json
        import time
        base = Path(getattr(dlg, "rundir", None) or Path.cwd())
        found = sorted(base.rglob("*_cifsubst.json"), key=lambda q: -q.stat().st_mtime)
        if found and time.time() - found[0].stat().st_mtime < 3600:
            r = json.loads(found[0].read_text(encoding="utf-8"))
    if not r or not r.get("results"):
        return
    from . import i18n
    from ._cli_i18n_v2 import CONF_ZH
    conf = CONF_ZH if i18n.LANG == "zh" else {}
    rows = []
    for x in r["results"]:
        rows.append((x["group"], x["formula"], f"{x['dV_pct']:+.1f}", f"{x['density']:.3f}", f"{x['E_latt']:.1f}",
                     x["contact"], conf.get(x["confidence"], x["confidence"])))
    _table(dlg, [("基团", 90), ("分子式", 100), ("ΔV / %", 70), ("密度 / g cm⁻³", 100), ("E_latt / kcal mol⁻¹", 120),
                 ("最短接触", 120), ("可信度", 60)], rows, "同构替换得到的晶体结构")
    dlg.subst_conf = [x["confidence"] for x in r["results"]]
    low = [x["group"] for x in r["results"] if x["confidence"] == "low"]
    if low:
        _banner(dlg, "可信度低 (堆积可能改变，结果只作定性参考)：" + ("、" if i18n.LANG == "zh" else ", ").join(low), True)
    else:
        _banner(dlg, "全部结构通过同构检查，可直接用于转移积分与迁移率计算", False)
    if "parent_model_dV_pct" in r:
        _banner(dlg, f"母体晶体的力场晶胞误差 {r['parent_model_dV_pct']:+.1f} % 已从新结构中扣除", False)


RESULT_VIEWS["cif-substitute"] = _view_cif_substitute


# ---------------------------------------------------------------------------------------------- v2.7 ml-calib
def _view_ml_calib(dlg, files):
    """Leave-one-out errors of every model, the selected model, error factor before / after, interval coverage."""
    r = _json_with(files, "selected")
    if r is None or "models" not in r:
        return
    rows = []
    for k, m in r["models"].items():
        x = m["loo"]
        rows.append((k + (" ✓" if k == r["selected"] else ""), f"{x['mae']:.3f}", f"{x['rmse']:.3f}",
                     f"{x['spearman']:.2f}", f"{x['within3']:.0%}", f"{m['loo_coverage']:.0%}"))
    if r.get("cv") == "group":
        rows = [x + (f"{r['models'][x[0].replace(' ✓', '')]['group_cv']['rmse']:.3f}",) for x in rows]
        _table(dlg, [("模型", 80), ("MAE (log)", 80), ("RMSE (log)", 80), ("Spearman", 80), ("×3 以内", 70),
                     ("区间覆盖", 70), ("按家族留出 RMSE", 110)], rows, "留一交叉验证与按家族留出交叉验证")
    else:
        _table(dlg, [("模型", 80), ("MAE (log)", 80), ("RMSE (log)", 80), ("Spearman", 80), ("×3 以内", 70),
                     ("区间覆盖", 70)], rows, "留一交叉验证")
    m0, m1 = r["models"]["raw"]["loo"], r["models"][r["selected"]]["loo"]
    dlg.ml_selected = r["selected"]
    dlg.ml_gain = (10 ** m0["mae"], 10 ** m1["mae"])
    if r["n_train"] < 10:
        _banner(dlg, f"只有 {r['n_train']} 个实测值：结论以留一交叉验证为准，模型只用常数偏移或线性", True)
    if r["selected"] == "raw":
        _banner(dlg, "不校正的物理模型已经最好：数据中没有可以去掉的系统误差，请检查误差最大的材料", False)
    else:
        _banner(dlg, f"选用 {r['selected']}：误差倍数 {10 ** m0['mae']:.2f} → {10 ** m1['mae']:.2f}，"
                     f"×3 以内 {m0['within3']:.0%} → {m1['within3']:.0%}", False)


RESULT_VIEWS["ml-calib"] = _view_ml_calib


# ---------------------------------------------------------------------------------------------- v2.8 crystal-bench
_CB_ROLE = {"core": "校准", "crosscheck": "交叉验证", "excluded": "仅计算"}


def _view_crystal_bench(dlg, files):
    """Per-crystal TLT / hopping / measured table, agreement of each model, then the ml-calib view."""
    r = _json_with(files, "crystals")
    if r is None:
        return
    rows = []
    for c in r["crystals"]:
        ref, x = c["reference"], c["calc"]
        f = lambda v: "—" if v is None else f"{v:.3g}"
        d = "avg" if ref.get("direction") == "avg" else "max"
        rows.append((ref["name"] + (" *" if x.get("disorder") == "ensemble" else ""), ref["carrier"], x.get("plane", ""),
                     f(x.get("sigma_over_J")),
                     f(x.get(f"mu_tlt_{d}")), f(x.get(f"mu_hop_{d}")), f(x.get("j_over_lambda")), f(ref.get("mu_exp")),
                     ref.get("level") or "", T(_CB_ROLE.get(ref.get("role", "core"), ""))))
    _table(dlg, [("晶体", 120), ("载流子", 70), ("平面", 50), ("σ/J", 60), ("TLT", 70), ("跳跃", 70), ("2J/λ", 60),
                 ("实测", 70), ("等级", 50), ("用途", 70)], rows, "计算与实测迁移率 (cm²/Vs)")
    if any(c["calc"].get("disorder") == "ensemble" for c in r["crystals"]):
        _banner(dlg, "* 含无序的晶体：耦合按无序变体系综平均 (跳跃用 √⟨J²⟩，瞬态局域化叠加静态涨落)", False)
    summ = r.get("summary", {})
    dlg.cb_summary = summ.get("core", {}) if "core" in summ or "crosscheck" in summ else summ
    cross = summ.get("crosscheck") if isinstance(summ.get("crosscheck"), dict) else None
    if cross:
        b = min(cross.items(), key=lambda kv: kv[1]["factor"])
        _banner(dlg, f"交叉验证晶体 (已发表论文中的晶体)：{b[0]} 误差倍数 {b[1]['factor']:.2f}", False)
    best = min(dlg.cb_summary.items(), key=lambda kv: kv[1]["factor"]) if dlg.cb_summary else None
    if best:
        _banner(dlg, f"与实测最接近：{best[0]}，误差倍数 {best[1]['factor']:.2f} (共 {best[1]['n']} 个实测值)", False)
    if r.get("n_calibration", 0) < 2:
        _banner(dlg, "可用于校准的实测值不足 2 个：补充晶体结构，或勾选 --include-b / --include-max", True)
    ml = r.get("mlcalib")
    if ml:
        from pathlib import Path
        cand = [q for q in files if q.name == Path(ml).name] or [Path(ml)]
        m = _json_with(cand, "selected")
        if m and "models" in m:
            m0, m1 = m["models"]["raw"]["loo"], m["models"][m["selected"]]["loo"]
            dlg.ml_selected = m["selected"]
            dlg.ml_gain = (10 ** m0["mae"], 10 ** m1["mae"])
            _banner(dlg, f"机器学习校准选用 {m['selected']}：留一误差倍数 {10 ** m0['mae']:.2f} → "
                         f"{10 ** m1['mae']:.2f} (共 {m['n_train']} 个校准值)", m["n_train"] < 10)


RESULT_VIEWS["crystal-bench"] = _view_crystal_bench


# ---------------------------------------------------------------------------------------------- v2.10 deposition scan
def _view_refractive_thole(dlg, r):
    """refractive --thole: n_o, n_e, Δn per film and their mean ± standard deviation."""
    rows = [(f.get("label", ""), f"{f['molecules_per_frame']:.0f}", f"{f['S_long_alpha']:+.3f}", f"{f['n_o']:.4f}",
             f"{f['n_e']:.4f}", f"{f['birefringence']:+.4f}") for f in r.get("films", [])]
    _table(dlg, [("薄膜", 140), ("内部分子数", 90), ("S (长轴)", 80), ("n_o", 70), ("n_e", 70), ("Δn", 80)], rows,
           "逐分子 Thole 极化率 + 张量 Clausius–Mossotti")
    sd = r.get("birefringence_sd")
    lam = r.get("wavelength_nm")
    dlg.thole_dn = r.get("birefringence")
    _banner(dlg, (f"λ = {lam:.0f} nm：" if lam else "长波极限：") + f"Δn = {r['birefringence']:+.4f}"
            + (f" ± {sd:.4f}" if sd and r.get("n_seeds", 1) > 1 else "")
            + f"，n_o = {r['n_o']:.4f}，n_e = {r['n_e']:.4f}" + (" (负值：分子平躺)" if r["birefringence"] < 0 else ""),
            False)
    if not lam:
        _banner(dlg, "没有给 --td 或 --e0：结果是长波极限，与可见光椭偏数据比较时请给出 TD 输出", True)


def _view_order(dlg, files):
    r = _json_with(files, "S_normal")
    if r is None:
        return
    if r.get("n_seeds", 1) > 1:
        rows = [(x.get("label", ""), f"{x['S_normal']:+.3f}", f"{x['S_long']:+.3f}", str(x.get("n_molecules", "")))
                for x in r.get("seeds", [])]
        _table(dlg, [("薄膜", 140), ("S_z (平面法线)", 110), ("S (长轴)", 90), ("分子数", 70)], rows, "各种子的取向序参量")
        dlg.order_seeds = r["n_seeds"]
        _banner(dlg, f"{r['n_seeds']} 张薄膜：S_z = {r['S_normal']:+.3f} ± {r.get('S_normal_sd') or 0:.3f} "
                     "(正值：分子平躺；负值：直立)", False)
    else:
        _banner(dlg, f"S_z = {r['S_normal']:+.3f}，S (长轴) = {r['S_long']:+.3f} (正值：分子平躺；负值：直立)", False)


def _view_dep_scan(dlg, files):
    """dep-scan report: one row per substrate temperature, the rate model, the comparison with measured values."""
    r = _json_with(files, "rows")
    if r is None:
        import json
        import time
        base = Path(getattr(dlg, "rundir", None) or Path.cwd())
        found = sorted(base.rglob("depscan_report.json"), key=lambda q: -q.stat().st_mtime)
        if found and time.time() - found[0].stat().st_mtime < 3600:
            r = json.loads(found[0].read_text(encoding="utf-8"))
    if not r or "rows" not in r:
        return

    def f(x, k, d):
        v, e = x.get(k), x.get(k + "_sd")
        return "—" if v is None else (f"{v:+.{d}f}" + (f" ± {e:.{d}f}" if e else ""))
    rows = [(f"{x['T_sub_K']:.0f}", f"{x['T_over_Tg']:.2f}", f"{x['T_cg_K']:.0f}", f(x, "S_z", 3), f(x, "dn", 4),
             f(x, "theta", 3), f(x, "gsp_mV_nm", 1)) for x in r["rows"]]
    _table(dlg, [("T_sub / K", 70), ("T/Tg", 50), ("T_CG / K", 70), ("S_z", 110), ("Δn", 120), ("Θ", 110),
                 ("表面电势 / mV nm⁻¹", 130)], rows, "基底温度扫描 (均值 ± 标准差)")
    dlg.depscan_rows = len(rows)
    m = r.get("rate_model")
    if m:
        _banner(dlg, f"取向速率模型：S_f {m['S_f']:+.3f}，S_u {m['S_u']:+.3f}，ΔU {m['dU_eV']:.3f} eV", False)
    elif len([x for x in r["rows"] if x.get("S_z") is not None]) < 3:
        _banner(dlg, "取向速率模型需要至少三个基底温度的 S_z", True)
    for c in r.get("comparison", [])[:6]:
        _banner(dlg, f"实测对比 {c['quantity']} @ {c['T_sub_K']:.0f} K：计算 {c['calc']:+.3f}，实测 {c['exp']:+.3f}",
                abs(c["diff"]) > 0.1 * max(abs(c["exp"]), 0.05))
    try:
        fig = _figure(dlg)
        keys = [(k, lab) for k, lab in (("S_z", "S_z"), ("dn", "Δn"), ("gsp_mV_nm", "GSP / mV nm⁻¹"))
                if any(x.get(k) is not None for x in r["rows"])]
        for i, (k, lab) in enumerate(keys):
            ax = fig.add_subplot(1, len(keys), i + 1)
            pts = [(x["T_over_Tg"], x[k], x.get(k + "_sd") or 0) for x in r["rows"] if x.get(k) is not None]
            ax.errorbar([p[0] for p in pts], [p[1] for p in pts], yerr=[p[2] for p in pts], fmt="o-", ms=3,
                        capsize=2, color="#2E6DB5")
            ex = [(e["T_sub_K"] / r["Tg_exp_K"], e[k]) for e in r.get("exp", []) if k in e]
            if ex:
                ax.plot([p[0] for p in ex], [p[1] for p in ex], "ks", mfc="none", ms=4)
            ax.set_xlabel("T_sub / Tg")
            ax.set_ylabel(lab)
        fig.tight_layout()
        dlg.plot.canvas.draw_idle()
    except Exception:  # noqa: BLE001
        pass


RESULT_VIEWS["dep-scan"] = _view_dep_scan
RESULT_VIEWS["order"] = _view_order


# ---------------------------------------------------------------------------------------------- v2.11 ORCA / INVEST / state match
def _view_dh_energies(dlg, files):
    """Adiabatic energies with the values at the three geometries; inverted gap banner."""
    c = _json_with(files, "kinds")
    if c is not None:
        _view_dh_methods(dlg, c)
        return
    r = _json_with(files, "details")
    if r is None or "E_S1" not in r:
        return
    det = r["details"]
    geoms = list(det.get("geometries", {}))
    rows = []
    for X in ("S1", "T1", "T2", "T3"):
        if f"E_{X}" not in det:
            continue
        cmp_ = det.get(f"compare_{X}", {})
        rows.append((X, f"{det[f'E_{X}']:.3f}", det["E_from"].get(X, ""),
                     " / ".join(f"{cmp_[g]:.3f}" if cmp_.get(g) is not None else "—" for g in geoms),
                     f"{det[f'E00_{X}']:.3f}" if f"E00_{X}" in det else "—"))
    _table(dlg, [("态", 60), ("绝热能量 / eV", 110), ("取自结构", 80), ("三结构对照 / eV", 200), ("E00 / eV", 90)], rows,
           "绝热能级 (定义 " + str(det.get("definition", "B")) + ")")
    dlg.dh_dest = r["dEST"]
    if r["dEST"] < 0:
        _banner(dlg, f"倒置能隙：ΔE_ST = {1000 * r['dEST']:.0f} meV (S1 < T1)，tadf 将按细致平衡计算并输出诊断", True)
    else:
        _banner(dlg, f"ΔE_ST = {1000 * r['dEST']:.0f} meV ({r.get('source', '')})", False)


def _view_state_match(dlg, files):
    """Pairs of states with signed overlaps; mixed / weak pairs flagged."""
    r = _json_with(files, "map_B_to_A")
    if r is None:
        return
    rows, flagged = [], 0
    for m in ("S", "T"):
        for p in r.get("pairs", {}).get(m, []):
            fl = "，".join({"weak": "弱", "mixed": "混合"}[f] for f in p["flags"])
            flagged += bool(p["flags"])
            comp = " + ".join(f"{v:+.2f}·{lab}" for lab, v in p["composition"])
            rows.append((p["A"], p["B"], f"{p['overlap']:+.3f}", f"{p['E_A_eV']:.3f} / {p['E_B_eV']:.3f}", comp, fl))
    if not rows:
        return
    _table(dlg, [("A 的态", 70), ("B 的态", 70), ("重叠", 80), ("能量 A / B (eV)", 130), ("组成", 220), ("标记", 80)], rows,
           "跨构型态匹配")
    dlg.sm_pairs = len(rows)
    swapped = [p for m in ("S", "T") for p in r.get("pairs", {}).get(m, []) if p["A"] != p["B"]]
    if flagged:
        _banner(dlg, f"{flagged} 个态为混合或弱重叠：按主导组态配对不可靠，见组成列", True)
    elif swapped:
        _banner(dlg, "态的顺序在两个结构之间改变：" + "，".join(f"{p['A']}↔{p['B']}" for p in swapped[:4]), True)
    else:
        _banner(dlg, "全部态一一对应 (顺序不变)", False)


def _view_orca_soc(dlg, files):
    """SOC table written by orca-soc."""
    import csv
    tab = [q for q in files if q.name.endswith("_soc.csv") or (q.suffix == ".csv" and "soc" in q.name.lower())]
    if not tab:
        return
    rows = []
    with open(tab[0], encoding="utf-8") as fh:
        for rec in csv.reader(fh):
            if rec and not rec[0].startswith(("#", "singlet")) and len(rec) >= 3:
                rows.append((rec[0], rec[1], f"{float(rec[2]):.4g}"))
    if not rows:
        return
    _table(dlg, [("单重态", 80), ("三重态", 80), ("SOC / cm⁻¹", 110)], rows, "自旋–轨道耦合 (平方和开根号)")
    dlg.soc_rows = len(rows)
    s1t1 = [r_ for r_ in rows if r_[0] == "S1" and r_[1] == "T1"]
    if s1t1:
        _banner(dlg, f"⟨S1|H_SO|T1⟩ = {s1t1[0][2]} cm⁻¹；表格可直接用于 tadf --soc-file", False)


def _view_tadf(dlg, files):
    """Rates per temperature; banner for inverted gaps and fixed spin-vibronic signs."""
    r = _json_with(files, "results")
    if r is None or "dE_ST_eV" not in r:
        return
    rows = []
    for x in r["results"]:
        ms = x.get("multistate") or {}
        rows.append((f"{x['T']:.0f}", f"{x['k_r_S1']:.2e}", f"{x['k_ISC']:.2e}", f"{x['k_RISC']:.2e}",
                     f"{ms.get('tau_delayed_s', x.get('tau_delayed_s', 0)) * 1e6:.3g}",
                     f"{ms.get('PLQY_total', x.get('PLQY_total', 0)):.3f}"))
    _table(dlg, [("T / K", 60), ("k_r", 90), ("k_ISC", 90), ("k_RISC", 90), ("τ_延迟 / μs", 90), ("PLQY", 70)], rows,
           "TADF 速率")
    last = r["results"][-1]
    dg = last.get("invest")
    dlg.tadf_regime = dg["regime"] if dg else "normal"
    if dg and dg["regime"] == "inverted":
        _banner(dlg, f"倒置能隙 ΔE_ST = {1000 * r['dE_ST_eV']:.0f} meV：电激发内量子产率 {dg['Phi_EL_internal']:.2f}，"
                     f"光激发延迟发光份额 {100 * dg['delayed_share_optical']:.1f}%", True)
    elif dg:
        _banner(dlg, f"S1、T1 近简并 (ΔE_ST = {1000 * r['dE_ST_eV']:.0f} meV)：结果对 ΔE_ST 很敏感", True)
    else:
        _banner(dlg, f"ΔE_ST = {1000 * r['dE_ST_eV']:.0f} meV，k_RISC = {last['k_RISC']:.2e} s⁻¹", False)


RESULT_VIEWS.update({"dh-energies": _view_dh_energies, "state-match": _view_state_match, "orca-soc": _view_orca_soc,
                     "tadf": _view_tadf})


# ---------------------------------------------------------------------------------------------- v2.12 calib
_CAL_MARK = {"calibrated": "✓", "above_target": "△", "compared": "○", "ready": "·", "needs_data": "✗"}


def _view_calib(dlg, files):
    """Calibration status of every property: status mark, error against target, materials used / built in."""
    from . import calibhub as C, i18n
    r = _json_with(files, "properties")
    if r is None:
        return
    zh = (lambda s: i18n.tr_cli_zh(s)) if i18n.LANG == "zh" else (lambda s: s)
    rows = [(_CAL_MARK.get(p["status"], ""), zh(C.AREAS.get(p["area"], p["area"])), zh(p["property"]),
             zh(C.STATUS.get(p["status"], p["status"])), C.fmt_value(p), C.fmt_target(p), p["n_used"],
             p["n_builtin"]) for p in r["properties"]]
    _table(dlg, [("", 30), ("领域", 80), ("性质", 220), ("状态", 200), ("误差", 80), ("目标", 90), ("材料数", 60),
                 ("内置实测", 70)], rows, "各性质的校准状态")
    s = r["summary"]
    dlg.calib_summary = s
    _banner(dlg, f"{s['total']} 个性质：已校准达标 {s['calibrated']}，未达标 {s['above_target']}，只对比 "
                 f"{s['compared']}，可直接运行 {s['ready']}，缺实测数据 {s['needs_data']}",
            s["calibrated"] == 0)


RESULT_VIEWS["calib"] = _view_calib


# ---------------------------------------------------------------------------------------------- v2.13 film TADF ensemble
def _view_tadf_snap(dlg, files):
    """Snapshot table of tadf-snap --read: ΔE_ST and SOC statistics."""
    import csv
    import math
    tab = [q for q in files if q.name.endswith("_states.csv") or q.name == "snapshots_states.csv"]
    if not tab:
        return
    g, v = [], []
    with open(tab[0], encoding="utf-8") as fh:
        for rec in csv.DictReader(fh):
            try:
                g.append(float(rec["dEST"]))
                x = float(rec.get("soc_s1t1", "nan"))
                if math.isfinite(x):
                    v.append(x)
            except (KeyError, ValueError):
                continue
    if not g:
        return
    import numpy as np
    rows = [("ΔE_ST / meV", f"{1000 * np.mean(g):.0f}", f"{1000 * np.std(g):.0f}", f"{len(g)}")]
    if v:
        rows.append(("SOC(S1,T1) / cm⁻¹", f"{np.mean(v):.3g}", f"{np.std(v):.3g}", f"{len(v)}"))
    _table(dlg, [("量", 140), ("平均", 90), ("标准差", 90), ("构型数", 70)], rows, "快照上的激发态 (嵌入)")
    dlg.snap_n = len(g)
    _banner(dlg, f"ΔE_ST = {1000 * np.mean(g):.0f} ± {1000 * np.std(g):.0f} meV；下一步：tadf-ens {tab[0].name}", False)


def _view_tadf_ens(dlg, files):
    """Mean of the rates vs rate at the mean gap, delayed lifetimes, stretched exponent, TRPL comparison."""
    r = _json_with(files, "jensen_ratio")
    if r is None:
        return
    f = lambda v, s=".3g": "—" if v is None else format(v, s)
    k = r.get("kww") or {}
    rows = [("k_RISC：按平均 ΔE_ST 代入", f(r["k_RISC_at_mean"]), "s⁻¹"),
            ("k_RISC：各分子平均", f(r["k_RISC_mean"]), "s⁻¹"),
            ("k_RISC：按实验方法从瞬态提取", f(r.get("k_RISC_app")), "s⁻¹"),
            ("τ_延迟 (系综)", f(r["tau_delayed_s"] * 1e6 if r.get("tau_delayed_s") else None), "μs"),
            ("τ_延迟 (平均参数的单一分子)", f(r["tau_delayed_single_s"] * 1e6 if r.get("tau_delayed_single_s") else None), "μs"),
            ("拉伸指数 β", f(k.get("beta"), ".2f"), ""), ("⟨τ⟩ (拉伸指数)", f(k["tau_mean_s"] * 1e6 if k else None), "μs")]
    tc = r.get("trpl_compare") or {}
    if tc.get("kww_exp"):
        rows.append(("实测 TRPL β", f(tc["kww_exp"]["beta"], ".2f"), ""))
        rows.append(("实测 TRPL ⟨τ⟩", f(tc["kww_exp"]["tau_mean_s"] * 1e6), "μs"))
    if "rms_log10" in tc:
        rows.append(("rms log10(实测/计算)", f(tc["rms_log10"], ".2f"), ""))
    _table(dlg, [("量", 220), ("值", 100), ("单位", 60)], rows,
           f"ΔE_ST 分布 ({1000 * r['gap_mean_eV']:.0f} ± {1000 * r['gap_sigma_eV']:.0f} meV) 上平均的速率")
    dlg.ens_ratio = r["jensen_ratio"]
    dlg.ens_beta = k.get("beta")
    _banner(dlg, f"平均速率是按平均 ΔE_ST 代入值的 {r['jensen_ratio']:.2f} 倍" +
            (f"；延迟荧光非单指数 (β = {k['beta']:.2f})" if k and k["beta"] < 0.9 else ""),
            bool(k and k["beta"] < 0.9))


def _view_photo_bench(dlg, files):
    """k_RISC calibration: LOO errors of every model and the predictions with intervals."""
    r = _json_with(files, "models")
    if r is None or r.get("quantity") != "k_RISC":
        return
    rows = [(k, f"{10 ** m['loo']['mae']:.2f}", f"{m['loo']['within3']:.0%}", f"{m['loo_coverage']:.0%}")
            for k, m in r["models"].items()]
    rows += [(p["name"], f"{p['mu_pred']:.3g}", f"{p['lo']:.2g}–{p['hi']:.2g}" if p.get("lo") and p.get("hi") else "—",
              "预测") for p in r.get("predictions", [])]
    _table(dlg, [("模型 / 新分子", 160), ("误差倍数 / k_RISC", 120), ("3 倍以内 / 区间", 120), ("覆盖率", 70)], rows,
           f"k_RISC 校准 ({r['n_train']} 条实测值，留一法)")
    m0, m1 = r["models"]["raw"]["loo"], r["models"][r["selected"]]["loo"]
    dlg.pb_selected = r["selected"]
    _banner(dlg, f"选用 {r['selected']}：误差倍数 {10 ** m0['mae']:.2f} → {10 ** m1['mae']:.2f}" +
            ("；物理基线为由实测 ΔE_ST 的半经验 Marcus 速率" if r.get("baseline_kind") == "marcus" else ""),
            r.get("baseline_kind") == "marcus")


RESULT_VIEWS.update({"tadf-snap": _view_tadf_snap, "tadf-ens": _view_tadf_ens, "photo-bench": _view_photo_bench})


# ---------------------------------------------------------------------------------------------- v2.14 cif-audit / eht-scale-fit
def _view_cif_audit(dlg, files):
    """Per CIF and carrier: disorder variants, frontier orbital check, D_eff; advice as banners."""
    import json
    reps = None
    for x in sorted(files, key=lambda p: p.name):
        if x.suffix != ".json":
            continue
        try:
            r = json.loads(x.read_text(encoding="utf-8"))
        except Exception:  # noqa: BLE001
            continue
        if isinstance(r, list) and r and isinstance(r[0], dict) and "frontier" in r[0]:
            reps = r
            break
    if not reps:
        return
    from pathlib import Path
    rows, n_adv = [], 0
    for r in reps:
        var = r.get("variants") or []
        for c, lab in (("hole", "HOMO"), ("electron", "LUMO")):
            ch = r["frontier"][c]
            hop = (r.get("disorder_summary") or {}).get(c, {}).get("hop_ratio")
            orb = lab + (f"{ch['shift']:+d}" if ch["shift"] else "") + (" (孤对)" if ch["lone_pair"] else "")
            rows.append((Path(r["cif"]).name, T("空穴" if c == "hole" else "电子"), str(len(var) or 1),
                         "—" if hop is None else f"{hop:.2f}", orb, str(len(ch["set"])),
                         "—" if r["D_eff"][c] is None else f"{r['D_eff'][c]:.1f}"))
        n_adv += len(r.get("advice", []))
    _table(dlg, [("晶体", 150), ("载流子", 60), ("无序变体", 70), ("跳跃耦合变化", 90), ("所用轨道", 110),
                 ("轨道数", 60), ("D_eff", 60)], rows, "晶体结构体检")
    dlg.audit_rows = rows
    if n_adv:
        _banner(dlg, f"共有 {n_adv} 条建议 (见输出中的 advice 行)：含无序、孤对轨道或准一维输运的晶体请用 crystal-bench 的默认设置", True)
    else:
        _banner(dlg, "未发现需要特别处理的无序、孤对轨道或近简并轨道", False)


def _view_eht_scale_fit(dlg, files):
    """Fitted coefficients per carrier and the cross-validated error factor against one constant."""
    r = _json_with(files, "carriers")
    if r is None or r.get("kind") != "mobilis-eht-scale":
        return
    import math
    rows = []
    for c in ("hole", "electron"):
        p, cv = r["carriers"][c], r.get("cv", {}).get(c, {})
        f = lambda v: "—" if v is None else f"{v:.2f}"  # noqa: E731
        rows.append((T("空穴" if c == "hole" else "电子"), str(cv.get("n", "")), f"{math.exp(p['a0']):.2f}",
                     ", ".join(f"{k} {v:+.2f}" for k, v in p.get("a", {}).items()) or "—", f"{p.get('b', 0):+.2f}",
                     f(cv.get("factor_cv_group")), f(cv.get("factor_cv_constant"))))
    _table(dlg, [("载流子", 60), ("二聚体数", 70), ("k (碳氢)", 70), ("元素系数", 160), ("距离系数", 70),
                 ("自适应误差倍数", 100), ("常数误差倍数", 100)], rows, "自适应 EHT 耦合缩放 (按晶体留出交叉验证)")
    worse = any((r.get("cv", {}).get(c, {}).get("factor_cv_group") or 0) >
                (r.get("cv", {}).get(c, {}).get("factor_cv_constant") or 1e9) for c in ("hole", "electron"))
    _banner(dlg, "自适应缩放的交叉验证误差不小于单一常数：数据还不够，继续使用 bench" if worse else
            "可用 --eht-scale <模型 JSON> 用于 crystal-bench、cif-audit、tlt、kmc", worse)


RESULT_VIEWS.update({"cif-audit": _view_cif_audit, "eht-scale-fit": _view_eht_scale_fit})


def tail_demo(dlg):
    base=Path(__file__).resolve().parent/'cases'/'mcp'/'reference'
    dlg.reset_defaults()
    for action,kind,var,flag in dlg.widgets:
        if action.dest in ('sites','pairs'):
            var.var.set(str(base/('mcp_sd_sites.csv' if action.dest=='sites' else 'mcp_cpl_pairs.csv')))
        elif action.dest=='lam':
            var.set('0.15')


def _view_energy_tail(dlg,files):
    p=_newest(files,'summary.json')
    if p is None:
        return
    import json
    s=json.loads(p.read_text(encoding='utf8'))
    if dlg.cmd.get()=='film-time':
        msg=(f"{T('动态展宽')} {s['dynamic_meV']:.2f} meV    {T('相邻帧保留率')} {s['adjacent']:.1%}"
             f"    {T('乱序期望')} {s['time_shuffle_expected']:.1%}")
        _banner(dlg,msg,s['frames']<10 or s['tail_size']<5)
    else:
        _banner(dlg,f"{T('尾部占据率')} {s['tail_occupation']:.2%}    {T('截尾与等宽比值')} {s['clip_vs_scaled']:.3g}",False)


RESULT_VIEWS.update({'film-time':_view_energy_tail,'film-tail':_view_energy_tail})


def experiment_inputs(dlg):
    cmd=dlg.cmd.get()
    if cmd=='exp-validate':
        vals=getattr(dlg.app,'_experiment_files',{})
        if not {'frozen','database'}<=vals.keys():
            raise ValueError(T('请先导入实验表并冻结预测，或手动选择文件。'))
    else:
        base=Path(__file__).resolve().parent/'cases'/'experiment'
        vals={k:base/(k+'.csv') for k in ('registry','measurements','predictions')}
        vals['model_id']='synthetic-v1'
    dlg.reset_defaults()
    for action,kind,var,flag in dlg.widgets:
        if action.dest in vals:
            (var.var if kind=='file' else var).set(str(vals[action.dest]))


def _view_experiment(dlg,files):
    import json
    p=_newest(files,'summary.json')
    if p is None:
        return
    s=json.loads(p.read_text(encoding='utf8'))
    refs=dlg.app.__dict__.setdefault('_experiment_files',{})
    if 'ready' in s:
        refs['database']=p.parent/'mobility.sqlite'
        msg=f"{T('可用记录')} {s['ready']} / {s['points']}"
    elif 'matched' in s:
        msg=f"{T('已匹配')} {s['matched']} / {s['planned']}"
        if s['matched']:
            msg+=f"    MAE {s['macro_MAE_dex']:.3g} dex"
    else:
        refs['frozen']=p.parent/'frozen.json'
        msg=f"{T('留出材料数')} {s['holdout_materials']}"
    if s.get('synthetic'):
        msg=T('演示数据')+'   '+msg
    _banner(dlg,msg,bool(s.get('excluded')))


RESULT_VIEWS.update({k:_view_experiment for k in ('exp-db','exp-freeze','exp-validate')})


# ---------------------------------------------------------------------------------------------- v2.25 multi-resonance TADF
def _view_dh_methods(dlg, c):
    from ._mrtadf_text import gui_msg as G
    f = lambda v: "—" if v is None else f"{1000 * v:+.0f}"  # noqa: E731
    low, hl = c["kinds"].get("lowest", {}), c["kinds"].get("HL", {})
    rows = [(n, m, f(v), f(hl.get(n, {}).get(m)), f(c["molecules"][n].get("dest_exp"))) for n, g in low.items()
            for m, v in g.items()]
    _table(dlg, [("分子", 90), ("方法", 170), ("最低三重态 / meV", 120), ("H→L 三重态 / meV", 120), ("实验 / meV", 90)], rows,
           "多方法绝热 ΔE_ST (定义 B)")
    for p in reversed(c["pairs"].get("lowest", [])):
        if p["sd"] is not None:
            _banner(dlg, G("g_pair", a=p["a"], b=p["b"], m=f(p["mean"]), s=f"{1000 * p['sd']:.0f}", n=p["n"]), False)
    inv = c["inversion"].get("lowest", {})
    some, full = ([n for n, v in inv.items() if v["status"] == k] for k in ("some", "all"))
    if full:
        _banner(dlg, G("g_all", mols=", ".join(full)), True)
    if some:
        _banner(dlg, G("g_some", mols=", ".join(some)), True)
    if not some and not full:
        _banner(dlg, G("g_none"), False)


def _view_dh_decomp(dlg, files):
    from ._mrtadf_text import gui_msg as G
    r = _json_with(files, "triplet")
    if r is None or "molecules" not in r:
        return
    rows = [(d["molecule"], f"{1000 * d['dEST_TDA']:+.0f}", f"{1000 * d['dEST']:+.0f}",
             *(f"{d['dterms'][k]:+.3f}" for k in ("v_ext", "v_int", "v3", "u"))) for d in r["molecules"]]
    _table(dlg, [("分子", 120), ("校正前 ΔE_ST", 100), ("校正后 ΔE_ST", 100), ("v(ext)", 70), ("v(int)", 70), ("v(3)", 70),
                 ("u", 70)], rows, "(D) 校正的单重态 − 三重态差 / eV")
    inv = [d["molecule"] for d in r["molecules"] if d["dEST_TDA"] > 0 > d["dEST"]]
    _banner(dlg, G("g_dd", mols=", ".join(inv)) if inv else G("g_ddok"), bool(inv))


def _view_dh_check(dlg, files):
    from ._mrtadf_text import gui_msg as G
    r = _json_with(files, "dh_check")
    if r is None:
        return
    rows = [(os.path.basename(x["file"]), x.get("functional") or "—", f"{x['iajb_GB']:.0f}" if "iajb_GB" in x else "—",
             f"{x['hours']:.1f}" if "hours" in x else "—", "; ".join(t for _, t in x["issues"]) or "—") for x in r["dh_check"]]
    _table(dlg, [("输入", 150), ("泛函", 110), ("(ia|jb) / GB", 80), ("用时 / h", 60), ("问题", 320)], rows, "提交前检查")
    t = r["total"]
    _banner(dlg, G("g_err", e=t["errors"], n=t["n"]) if t["errors"] else G("g_ok", n=t["n"], h=f"{t['hours']:.1f}"),
            bool(t["errors"]))


def _view_triplet_minima(dlg, files):
    from ._mrtadf_text import gui_msg as G
    r = _json_with(files, "triplet_minima")
    if r is None:
        return
    rows = []
    for x in r["triplet_minima"]:
        d = x.get("dE_td_minus_uks_eV")
        rows.append((x["molecule"], f"{x['rmsd_heavy_A']:.3f}", x["lower"].upper() if d is not None else "—",
                     f"{1000 * abs(d):.0f}" if d is not None else "—", "; ".join(x["warnings"]) or "—"))
        _banner(dlg, G("g_min", mol=x["molecule"], g=x["lower"].upper(), d=f"{1000 * abs(d):.0f}") if d is not None
                else G("g_minno", mol=x["molecule"]), bool(x["warnings"]) or d is None)
    _table(dlg, [("分子", 90), ("重原子 RMSD / Å", 110), ("较低构型", 80), ("能量差 / meV", 90), ("问题", 320)], rows,
           "三重态极小点")


def _view_spin_frag(dlg, files):
    from ._mrtadf_text import gui_msg as G
    r = _json_with(files, "spin_frag")
    if r is None:
        return
    rows = []
    for x in r["spin_frag"]:
        for sch, p in x["populations"].items():
            h = p["halves"]
            rows.append((x["label"], sch, ", ".join(f"{k} {v:.2f}" for k, v in p["share"].items()),
                         f"{h['half A']:.2f} / {h['half B']:.2f}"))
        p = x["populations"].get("loewdin") or next(iter(x["populations"].values()))
        big = max(p["halves"].values())
        _banner(dlg, G("g_spin", ion=x["label"], x=f"{100 * big:.0f}"), big > 0.8)
    _table(dlg, [("离子", 100), ("布居", 80), ("片段占比", 320), ("两半", 110)], rows, "离子自旋分布")


def _view_risc_rank(dlg, files):
    from ._mrtadf_text import gui_msg as G
    r = _json_with(files, "sensitivity")
    if r is None:
        return
    s = r["sensitivity"]
    rows = []
    for m, x in s["sets"].items():
        for lam in x["rho"]:
            q = x.get("noise", {}).get(lam)
            rows.append((m, lam, f"{x['rho_gap']:+.2f}", f"{min(x['rho'][lam]):+.2f} … {max(x['rho'][lam]):+.2f}",
                         f"{q['median']:+.2f} ({q['p05']:+.2f} … {q['p95']:+.2f})" if q else "—"))
    _table(dlg, [("能量方案", 170), ("λ / eV", 60), ("ρ (按 ΔE_ST)", 90), ("平移扫描 ρ 范围", 130), ("随机误差下 ρ 中位数", 170)],
           rows, "排序稳健性")
    _banner(dlg, G("g_rank", n=len(s["molecules"]), p=f"{s['p_min']:.3f}"), len(s["molecules"]) < 5)


RESULT_VIEWS.update({"dh-decomp": _view_dh_decomp, "dh-check": _view_dh_check, "triplet-minima": _view_triplet_minima,
                     "spin-frag": _view_spin_frag, "risc-rank": _view_risc_rank})
