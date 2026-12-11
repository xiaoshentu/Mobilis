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


class SearchWindow(tk.Toplevel):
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
            self.geometry("720x460")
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
        ttk.Label(top, text="输入功能名称、命令名或关键词 (中文 / 英文均可)，回车打开").pack(anchor="w")
        self.q = tk.StringVar()
        self.entry = ttk.Entry(top, textvariable=self.q)
        self.entry.pack(fill="x", pady=(4, 0))
        cols = ("label", "where", "cmd")
        self.help = ttk.Label(self, text="", foreground=PALETTE["muted"], wraplength=680, padding=(10, 0, 10, 8))
        self.help.pack(side="bottom", fill="x")
        self.tree = ttk.Treeview(self, columns=cols, show="headings", height=10)
        for c, t_, w in (("label", "功能", 260), ("where", "位置", 300), ("cmd", "命令", 140)):
            self.tree.heading(c, text=t_)
            self.tree.column(c, width=w, stretch=(c == "where"))
        self.tree.pack(fill="both", expand=True, padx=10, pady=(0, 6))
        try:
            self.q.trace_add("write", lambda *a: self.refresh())
        except Exception:  # noqa: BLE001
            pass
        for seq, fn in (("<Return>", lambda e: self.choose()), ("<Escape>", lambda e: self.withdraw()),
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
class NewsWindow(tk.Toplevel):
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
            rows.append((name, f"{s['L_A'] / 10:.1f} nm", str(s["sites"]), f"{s['mu']:.3g}"))
        rows.append((name, "∞", "", f"{d['mu_inf']:.3g}"))
        if not d.get("converged"):
            bad.append(name)
    _table(dlg, [("载流子", 70), ("盒子长度", 100), ("位点数", 90), ("μ / cm²V⁻¹s⁻¹", 150)], rows,
           "迁移率随盒子尺寸")
    if bad:
        _banner(dlg, f"{'、'.join(bad)}：μ 尚未收敛，加入更大的尺寸 (--sizes)", True)
    else:
        _banner(dlg, "μ 已随盒子尺寸收敛 (两个最大尺寸相差 < 10%)", False)
    fits = []
    for car, d in r.get("carriers", {}).items():                 # v2.0: μ(T) of the largest networks
        ft = d.get("mu_T_fit") or {}
        if "sigma_GDM_eV" in ft:
            fits.append(f"{T({'hole': '空穴', 'electron': '电子'}.get(car, car))}：GDM σ {1000 * ft['sigma_GDM_eV']:.0f} meV，"
                        f"E_a {1000 * ft['Ea_arrhenius_eV']:.0f} meV")
    dlg.net_mu_t = fits
    if fits:
        _banner(dlg, "大网络 μ(T) 按实验做法拟合：" + "；".join(fits), False)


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


def _json_with(files, key):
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
    q, r = _json_with(files, "speedup")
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
    q, r = _json_with(files, "slope_mV_nm")
    if r is None:
        return
    _banner(dlg, f"表面电势斜率 {r['slope_mV_nm']:+.1f} mV/nm，P_z = {r.get('P_z_mC_m2', 0):+.2f} mC/m²，"
                 f"偶极取向序 {r.get('dipole_order', 0):+.3f} (正值：偶极背离衬底；开尔文探针的符号约定可能相反)", False)


def _view_tsl(dlg, files):
    q, r = _json_with(files, "T_peak_K")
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


FILM_WRITERS = {"film-workflow", "site-disorder", "site-conf", "film-couplings"}
RESULT_VIEWS = {"cg-lj": _view_cg_lj, "cg-speedup": _view_cg_speedup, "cg-backmap": _view_cg_backmap, "gsp": _view_gsp,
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


class FigurePanelWindow(tk.Toplevel):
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
    rows, small = [], []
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
                     f"{m['sigma_kT']:.1f}"))
        if not m["converged"]:
            small.append(name)
    if not rows:
        return
    _table(dlg, [("载流子", 70), ("直接解", 100), ("非色散外推", 110), ("报告区间 / cm²V⁻¹s⁻¹", 190),
                 ("有效占据位点", 100), ("σ/kT", 60)], rows, "迁移率结论")
    dlg.kmc_small = small
    if small:
        _banner(dlg, f"{'、'.join(small)}：薄膜太小，单个数值不收敛；与实验比较时用区间 (或用“迁移率随盒子尺寸外推”)", True)
    else:
        _banner(dlg, "有效占据位点数足够，直接解可以直接与实验比较", False)


RESULT_VIEWS["film-kmc"] = _view_film_kmc
