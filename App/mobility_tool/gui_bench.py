"""Transport-regime diagnosis as the first step of a crystal study, and the benchmark / diagnostics page (v1.69).

DiagnoseDialog runs `diagnose` on the open CIF; its result (methodgate.gate) greys out the mobility methods that do
not suit the crystal in the menus, guards the command dialogs and shows a banner on the Marcus page. BenchTab
collects the error evidence of a study folder (benchpanel) into one 2×2 figure and an error table."""
import os
from pathlib import Path

from . import benchpanel as BP
from . import methodgate as MG
from .gui import (PALETTE, FileEntry, PlotPanel, SectionPanel, T, default_output_dir, field, filedialog, messagebox,
                  safe, tk, ttk)
from .theme import styled_text

STATUS_ZH = {MG.OK: "适用", MG.CAUTION: "边界 / 参考", MG.UNSUITABLE: "不适用"}
STATUS_COL = {MG.OK: "#2E9D6A", MG.CAUTION: "#B7791F", MG.UNSUITABLE: "#C0392B"}
CARRIER_SETS = {"两种载流子": ("hole", "electron"), "仅空穴": ("hole",), "仅电子": ("electron",)}


# ---------------------------------------------------------------------------------------------- app state
def init_state(app):
    app.diag = None
    app.diag_path = None
    app.gate = None
    app.gate_carriers = "两种载流子"
    app.gate_override = tk.BooleanVar(value=False)


def is_crystal(app):
    p = getattr(app, "current_structure", None)
    return bool(p) and str(p).lower().endswith(".cif")


def reset(app):
    """A new structure is opened: the previous diagnosis no longer applies."""
    had = app.gate is not None
    app.diag = app.diag_path = app.gate = None
    refresh(app, menus=had)


def set_diagnosis(app, d, path=None):
    app.diag, app.diag_path = d, path
    recompute(app)
    s = app.gate["summary"] if app.gate else ""
    app.log(T("输运区间诊断：") + s + ("  →  " + str(path) if path else ""))


def recompute(app):
    if app.diag is None:
        app.gate = None
    else:
        app.gate = MG.gate(app.diag, CARRIER_SETS.get(app.gate_carriers, ("hole", "electron")))
    refresh(app)


def refresh(app, menus=True):
    """Menus, the toolbar button and the banner of the Marcus page after the diagnosis or the override changed."""
    if menus:
        try:
            app.build_menu()
        except Exception:  # noqa: BLE001
            pass
    b = getattr(app, "_diag_btn", None)
    if b is not None:
        try:
            pending = is_crystal(app) and app.gate is None
            b.configure(style="Accent.TButton" if pending else "Tool.TButton",
                        text=T("① 诊断传输机制") if pending else T("诊断传输机制"))
        except Exception:  # noqa: BLE001
            pass
    tab = app._tabs.get("迁移率")
    if tab is not None and hasattr(tab, "apply_gate"):
        try:
            tab.apply_gate()
        except Exception:  # noqa: BLE001
            pass


def menu_label(app, name, label):
    """(label, state) of a menu entry of a command or page under the current diagnosis."""
    e = MG.status_of(app.gate, name)
    if not e:
        return label, "normal"
    if e["status"] == MG.UNSUITABLE:
        blocked = not app.gate_override.get()
        return f"{label}   ✗ {T('不适用')}", ("disabled" if blocked else "normal")
    if e["status"] == MG.CAUTION:
        return f"{label}   ⚠", "normal"
    return f"{label}   ✓", "normal"


def allow(app, name):
    """Guard of the command dialogs and buttons: True to go on. Unsuitable methods ask (or refuse) with the reason."""
    e = MG.status_of(app.gate, name)
    if not e or e["status"] != MG.UNSUITABLE or app.gate_override.get():
        return True
    return bool(messagebox.askyesno(
        T("诊断认为此方法不适用"),
        T("输运区间诊断认为该方法不适用于当前晶体：") + "\n\n" + T(e["reason"]) + "\n\n"
        + T("仍要使用吗？(可在“诊断传输机制”窗口中勾选“仍然允许使用不适用的方法”)")))


def fill_gate_menu(app, menu):
    """First entries of the "晶体迁移率" cascade: the diagnosis and its summary."""
    S = safe(app)
    if app.gate is None:
        lab = T("① 诊断传输机制 (先做这一步，不适用的方法会置灰)…") if is_crystal(app) else T("诊断传输机制…")
    else:
        lab = T("诊断结果：") + app.gate["summary"] + "  —  " + T("查看理由…")
    menu.add_command(label=lab, command=S(lambda: DiagnoseDialog.open(app)))
    menu.add_checkbutton(label=T("仍然允许使用不适用的方法"), variable=app.gate_override,
                         command=lambda: refresh(app))
    menu.add_separator()


# ---------------------------------------------------------------------------------------------- dialog
def _alive(w):
    """False once the window was destroyed (closing it while a diagnosis runs in the background, v1.69.0 bug)."""
    try:
        return bool(w.winfo_exists())
    except Exception:  # noqa: BLE001
        return False


SCALE_CHOICES = ("bench", "hc4", "adaptive", "1")     # diagnose --eht-scale shortcuts in the dialog


from .gui_screen import ScreenWindow


class DiagnoseDialog(ScreenWindow):
    """Transport-regime diagnosis of the open crystal and the resulting status of every mobility method."""

    @classmethod
    def open(cls, app):
        w = getattr(app, "_diag_dialog", None)
        if w is not None and _alive(w):
            try:
                w.deiconify()
                w.lift()
                w.show()
                return w
            except Exception:  # noqa: BLE001
                pass
        app._diag_dialog = cls(app)
        return app._diag_dialog

    def __init__(self, app):
        super().__init__(app)
        self.app = app
        S = safe(app)
        self.title(T("诊断传输机制") + " — Mobilis")
        try:
            self.geometry("980x680")
            self.configure(background=PALETTE["bg"])
            self.transient(app)
        except Exception:  # noqa: BLE001
            pass
        top = ttk.Frame(self, padding=8)
        top.pack(fill="x")
        self.screen_control(top, False)
        ttk.Label(top, text="由 CIF 与重组能判断输运区间 (软件内 EHT + 刚体晶格动力学，约 5–30 s)，"
                            "再据此标出适用、边界与不适用的迁移率方法。", foreground=PALETTE["muted"],
                  wraplength=900).pack(anchor="w")
        self.cif = FileEntry(top, "晶体 CIF", filetypes=[("CIF", "*.cif")], width=60)
        self.cif.pack(fill="x", pady=2)
        g = ttk.Frame(top)
        g.pack(fill="x")
        lam_h, lam_e = self._lambdas()
        self.lam_h = field(g, 0, "空穴重组能 λh / eV", lam_h, width=8)
        self.lam_e = field(g, 1, "电子重组能 λe / eV", lam_e, width=8)
        self.temp = field(g, 0, "温度 / K", 300, width=8, col=2)
        self.cars = field(g, 1, "关注的载流子", app.gate_carriers, values=list(CARRIER_SETS), width=12, col=2)
        # v2.14.1: coupling scale (same values as diagnose --eht-scale; bench = k_h 2.27, k_e 2.67)
        self.scale = field(g, 2, "EHT 耦合缩放", "bench", values=list(SCALE_CHOICES), width=14)
        ttk.Label(g, text="bench = 19 个晶体 B3LYP 校准 (k_h 2.27, k_e 2.67)；hc4 = 2.14.0 及以前 (2.87 / 2.14)；"
                          "也可填 'k_h,k_e' 或模型 JSON 路径", foreground=PALETTE["muted"]).grid(
            row=2, column=2, columnspan=3, sticky="w", padx=6)
        self.phon = tk.BooleanVar(value=True)
        self.uq = tk.BooleanVar(value=True)
        ttk.Checkbutton(g, text="热涨落 σ_J (晶格动力学)", variable=self.phon).grid(row=0, column=4, sticky="w", padx=6)
        ttk.Checkbutton(g, text="不确定度 (区间概率)", variable=self.uq).grid(row=1, column=4, sticky="w", padx=6)
        b = ttk.Frame(top)
        b.pack(fill="x", pady=4)
        ttk.Button(b, text="运行诊断", style="Accent.TButton", command=S(self.run)).pack(side="left")
        ttk.Button(b, text="读取已有诊断 JSON…", command=S(self.load)).pack(side="left", padx=4)
        ttk.Button(b, text="应用载流子选择", command=S(self.apply_cars)).pack(side="left", padx=4)
        ttk.Checkbutton(b, text="仍然允许使用不适用的方法", variable=app.gate_override,
                        command=lambda: refresh(app)).pack(side="left", padx=12)
        ttk.Button(b, text="基准/诊断面板…", command=S(lambda: app.show_page("基准/诊断"))).pack(side="right")
        ttk.Button(b, text=T("导出网络报告"), command=S(self.export_network)).pack(side="left")
        self.summary = ttk.Label(self, text="", padding=(8, 0), font=("", 10, "bold"))
        self.summary.pack(fill="x")
        pw = ttk.PanedWindow(self, orient="vertical")
        pw.pack(fill="both", expand=True, padx=8, pady=6)
        self.tree = ttk.Treeview(pw, columns=("cmd", "family", "status", "reason"), show="headings", height=12)
        for c, t_, w in (("cmd", "方法", 170), ("family", "类别", 130), ("status", "判断", 90), ("reason", "理由", 560)):
            self.tree.heading(c, text=t_)
            self.tree.column(c, width=w, stretch=(c == "reason"))
        for st, col in STATUS_COL.items():
            try:
                self.tree.tag_configure(st, foreground=col)
            except Exception:  # noqa: BLE001
                pass
        self.text = styled_text(pw, app.mono, height=10, size=9)
        pw.add(self.tree, weight=3)
        pw.add(self.text, weight=2)
        if is_crystal(app):
            self.cif.var.set(str(app.current_structure))
        try:                                    # closing only hides the window: a running diagnosis can still show
            self.protocol("WM_DELETE_WINDOW", self.withdraw)
        except Exception:  # noqa: BLE001
            pass
        self.show()

    def _lambdas(self):
        tab = self.app._tabs.get("迁移率")
        if tab is not None:
            try:
                return float(tab.lam_h.get()), float(tab.lam_e.get())
            except (ValueError, AttributeError):
                pass
        if self.app.diag:
            return self.app.diag["lambda"]["hole"], self.app.diag["lambda"]["electron"]
        return 0.10, 0.15

    def run(self):
        cif = self.cif.var.get().strip()
        if not cif:
            raise ValueError("先打开或选择晶体 CIF")
        if not Path(cif).is_file():
            raise FileNotFoundError(f"文件不存在：{cif}")
        lam_h, lam_e, T_ = float(self.lam_h.get()), float(self.lam_e.get()), float(self.temp.get())
        if lam_h <= 0 or lam_e <= 0:
            raise ValueError("重组能必须为正 (单位 eV)")
        phon, uq = bool(self.phon.get()), bool(self.uq.get())
        scale = (self.scale.get() or "bench").strip()
        from . import ehtscale as ES
        ES.parse(scale)                          # a wrong value stops here with the message of --eht-scale
        out = Path(default_output_dir(self.app.config_data)) / f"{Path(cif).stem}_diagnose.json"
        self.app.gate_carriers = self.cars.get()

        def work():
            from .diagnose import diagnose, write_json
            d = diagnose(cif, lam_h, lam_e, T=T_, phonons=phon, uq=uq, eht_scale=scale)
            write_json(d, out)
            return d

        def done(d):
            set_diagnosis(self.app, d, str(out))   # menus and banner first: they do not need this window
            self.show()
        self.app.run_bg("输运区间诊断", work, done)

    def load(self):
        p = filedialog.askopenfilename(title="诊断结果 JSON", filetypes=[("JSON", "*.json"), ("所有文件", "*.*")])
        if not p:
            return
        import json
        d = json.loads(Path(p).read_text(encoding="utf-8"))
        if BP._kind_json(d) != "diagnose":
            raise ValueError(f"{Path(p).name} 不是 diagnose 的 JSON 结果")
        self.app.gate_carriers = self.cars.get()
        set_diagnosis(self.app, d, p)
        self.show()

    def export_network(self):
        from .network_html import from_diagnosis, page
        if not self.app.diag:
            raise ValueError(T("请先运行新版诊断"))
        content = page(from_diagnosis(self.app.diag))
        filename = filedialog.asksaveasfilename(parent=self, defaultextension=".html",
                       initialfile=Path(self.app.diag["cif"]).stem+"_network.html",
                       filetypes=[("HTML","*.html")])
        if filename:
            Path(filename).write_text(content, encoding="utf-8")

    def apply_cars(self):
        self.app.gate_carriers = self.cars.get()
        recompute(self.app)
        self.show()

    def show(self):
        app = self.app
        if not _alive(self) or not _alive(self.tree):
            return
        self.tree.delete(*self.tree.get_children())
        self.text.delete("1.0", "end")
        if app.gate is None:
            self.summary.configure(text=T("尚未诊断"))
            return
        from .gui_domains import LABELS
        self.summary.configure(text=T("诊断结果：") + app.gate["summary"])
        for cmd, lab, fam, st, why in MG.table_rows(app.gate, LABELS):
            self.tree.insert("", "end", values=(f"{T(lab)} ({cmd})", T(fam), T(STATUS_ZH[st]), T(why)), tags=(st,))
        try:
            from .diagnose import format_report
            from . import collective, i18n
            zh = i18n.LANG == "zh"
            for car, rec in app.diag.get("carriers", {}).items():
                if "collective" in rec:
                    label = {"hole":"空穴","electron":"电子"}.get(car,car) if zh else car
                    self.text.insert("end", label + " | " + collective.summary(rec["collective"],zh) + "\n")
            self.text.insert("end", format_report(app.diag))
        except Exception:  # noqa: BLE001
            pass


# ---------------------------------------------------------------------------------------------- benchmark page
class BenchTab(ttk.Frame):
    """基准/诊断：当前项目的误差证据汇总 (EHT 对比 DFT、σ_V 后验、KMC 对比精确解、输运区间)。"""

    def __init__(self, parent, app):
        super().__init__(parent, style="Bg.TFrame")
        self.app = app
        self.data = None
        S = safe(app)
        panel = SectionPanel(self, width=480)
        panel.pack(side="left", fill="y", padx=(10, 6), pady=10)
        left = panel.inner
        s = ttk.LabelFrame(left, text="结果文件夹")
        s.pack(fill="x")
        self.folder = FileEntry(s, "文件夹", mode="dir", width=30)
        self.folder.pack(fill="x")
        self.folder.var.set(str(default_output_dir(app.config_data)))
        ttk.Label(s, text="自动查找：diagnose 的 JSON、compare-ti --csv 对比表、ceds al 状态文件、kmc-validate CSV "
                          "(向下三层子目录)。", foreground=PALETTE["muted"], wraplength=440).pack(anchor="w")
        b = ttk.Frame(s)
        b.pack(fill="x", pady=3)
        ttk.Button(b, text="扫描并汇总", style="Accent.TButton", command=S(self.scan)).pack(side="left", fill="x",
                                                                                     expand=True)
        ttk.Button(b, text="导出汇总图…", command=S(self.export_fig)).pack(side="left", fill="x", expand=True)
        ttk.Button(b, text="导出误差表 CSV…", command=S(self.export_csv)).pack(side="left", fill="x", expand=True)

        a = ttk.LabelFrame(left, text="补充证据")
        a.pack(fill="x", pady=3)
        ttk.Button(a, text="诊断传输机制 (diagnose)…", command=S(lambda: DiagnoseDialog.open(app))).pack(fill="x")
        ttk.Button(a, text="EHT 对比 DFT：选择二聚体目录 (compare-ti)…", command=S(self.run_ticompare)).pack(fill="x")
        ttk.Button(a, text="KMC 自检 (kmc-validate，约 3 s)", command=S(self.run_kmcv)).pack(fill="x")
        ttk.Label(a, text="结果写入上面的文件夹，完成后自动重新汇总。σ_V 后验来自 批量扫描工作流 → CEDS 主动学习。",
                  foreground=PALETTE["muted"], wraplength=440).pack(anchor="w")

        r = ttk.LabelFrame(left, text="方法回测 (文献 / 更新日志)")
        r.pack(fill="x", pady=3)
        ref = styled_text(r, app.mono, height=12, size=8)
        ref.pack(fill="both", expand=True)
        for m, v, src in BP.REFERENCE:
            ref.insert("end", f"• {m}\n    {v}   [{src}]\n")

        right = ttk.Frame(self)
        right.pack(side="left", fill="both", expand=True, padx=(0, 10), pady=10)
        self.found = ttk.Label(right, text="", foreground=PALETTE["muted"], wraplength=900)
        self.found.pack(fill="x")
        self.plot = PlotPanel(right, figsize=(7.2, 5.8))
        self.plot.pack(fill="both", expand=True)
        self.text = styled_text(right, app.mono, height=9, size=9)
        self.text.pack(fill="x")

    def _folder(self):
        f = self.folder.var.get().strip()
        if not f:
            raise ValueError("先选择结果文件夹")
        return f

    def scan(self):
        folder = self._folder()
        extra = [self.app.diag_path] if self.app.diag_path and os.path.isfile(self.app.diag_path) else []

        def work():
            return BP.collect(folder, extra=extra)

        def done(data):
            self.data = data
            self.found.configure(text=BP.summary_text(data))
            BP.figure(data, fig=self.plot.fig, title=Path(folder).name)
            self.plot.canvas.draw_idle()
            rows = BP.error_table(data)
            self.text.delete("1.0", "end")
            for c, m, car, v, u, src in rows:
                if c != "reference":
                    self.text.insert("end", f"{c:10s} {car:9s} {m}: {v} {u}   [{src}]\n")
            if all(r[0] == "reference" for r in rows):
                self.text.insert("end", T("文件夹中没有可汇总的结果：先运行诊断、compare-ti --csv 或 KMC 自检。") + "\n")
        self.app.run_bg("基准/诊断汇总", work, done)

    def export_fig(self):
        if self.data is None:
            raise ValueError("先点击“扫描并汇总”")
        p = filedialog.asksaveasfilename(title="导出汇总图", defaultextension=".png",
                                         initialfile="mobilis_benchmark.png",
                                         filetypes=[("PNG", "*.png"), ("PDF", "*.pdf"), ("SVG", "*.svg")])
        if p:
            BP.figure(self.data, p, title=Path(self._folder()).name)
            self.app.log(f"已写出 {p}")

    def export_csv(self):
        if self.data is None:
            raise ValueError("先点击“扫描并汇总”")
        p = filedialog.asksaveasfilename(title="导出误差表", defaultextension=".csv",
                                         initialfile="mobilis_benchmark_errors.csv", filetypes=[("CSV", "*.csv")])
        if p:
            BP.write_table(BP.error_table(self.data), p)
            self.app.log(f"已写出 {p}")

    def run_ticompare(self):
        d = filedialog.askdirectory(title="含 dimers.json 的二聚体目录")
        if not d:
            return
        if not (Path(d) / "dimers.json").is_file():
            raise FileNotFoundError(f"{d} 中没有 dimers.json (由 晶体 → 近邻二聚体 导出)")
        out = Path(self._folder()) / f"{Path(d).name}_ticompare.csv"

        def work():
            from .ticompare import compare_dir
            rows = compare_dir(d)
            BP.write_ticompare_csv(rows, out)
            return rows

        def done(rows):
            self.app.log(f"已写出 {out}")
            self.scan()
        self.app.run_bg("转移积分方法对比", work, done)

    def run_kmcv(self):
        out = Path(self._folder()) / "kmc_validate.csv"

        def work():
            from .validation import kmc_validation, write_csv
            rows = kmc_validation(quick=True)
            write_csv(rows, out)
            return rows

        def done(rows):
            self.app.log(f"已写出 {out}")
            self.scan()
        self.app.run_bg("KMC 自检", work, done)
