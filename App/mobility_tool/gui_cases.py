"""文件 → 打开示例案例… (v1.98.0): the built-in example cases (cases.py). Choose a case, copy it into a folder (which
becomes the working directory), then open every step in its command window with the fields already filled in, run all
built-in steps at once, and put the results next to the measured values."""
import threading
from pathlib import Path

from . import cases as C
from .gui import PALETTE, T, safe, tk, ttk

TIER_TEXT = {"builtin": "软件内", "md": "需要 GROMACS", "qc": "需要 Gaussian"}
TIER_COLOUR = {"builtin": "#2e7d32", "md": "#ef6c00", "qc": "#c62828"}
TRACK_TEXT = {"demo": "演示版", "formal": "正式版", "all": "全部"}


def L(d, key):
    """Text of a case.json field in the interface language: key_en in English when present, else T(key)."""
    from . import i18n
    if i18n.LANG == "en" and d.get(key + "_en"):
        return d[key + "_en"]
    return T(d.get(key, ""))


def prefill(dlg, args, folder=None):
    """Fill the fields of a command window from a command line (list of arguments), keeping the text as written.
    Relative paths that exist in folder become absolute. Returns the number of fields set."""
    args = [str(a) for a in args]

    def absolute(a):
        if folder is None:
            return a
        return str(Path(folder) / a) if not a.startswith("-") and "=" not in a and (Path(folder) / a).exists() \
            else _abs_species(a, folder)
    by_flag = {}
    for a, kind, var, flag in dlg.widgets:
        for f in a.option_strings:
            by_flag[f] = (a, kind, var)
    positional = [(a, kind, var) for a, kind, var, flag in dlg.widgets if not a.option_strings]
    values, pos, i = [], [], 0
    while i < len(args):
        t = args[i]
        if t.startswith("--") and t in by_flag:
            j = i + 1
            while j < len(args) and not (args[j].startswith("--") and args[j] in by_flag):
                j += 1
            values.append((by_flag[t], args[i + 1:j]))
            i = j
        else:
            pos.append(t)
            i += 1
    for w, v in zip(positional, pos):
        values.append((w, [v]))
    n = 0
    for (a, kind, var), vals in values:
        if kind not in ("choice", "flag"):          # v2.26.2: a choice such as --geometry md is not a path
            vals = [absolute(v) for v in vals]
        try:
            if kind == "flag":
                var.set(True)
            elif kind in ("file", "save", "dir"):
                var.var.set(" ".join(vals))
            else:
                var.set(" ".join(vals))
            n += 1
        except Exception:  # noqa: BLE001
            pass
    return n


def _abs_species(a, folder):
    """NAME=relative/path → NAME=absolute path when the path exists in the case folder."""
    if "=" in a and not a.startswith("-"):
        k, v = a.split("=", 1)
        if v and (Path(folder) / v).exists():
            return f"{k}={Path(folder) / v}"
    return a


from .gui_screen import ScreenWindow


class CaseWindow(ScreenWindow):
    """Cases on the left; title, folder, steps (tier, command, open) and buttons on the right."""

    @classmethod
    def open(cls, app):
        w = getattr(app, "_case_win", None)
        try:
            if w is not None and w.winfo_exists():
                w.deiconify()
                w.lift()
                return w
        except Exception:  # noqa: BLE001
            pass
        app._case_win = cls(app)
        return app._case_win

    def __init__(self, app):
        super().__init__(app)
        self.app = app
        S = safe(app)
        self.title(T("示例案例") + " — Mobilis")
        try:
            self.geometry("1080x700")
            self.configure(background=PALETTE["bg"])
        except Exception:  # noqa: BLE001
            pass
        self.screen_control()
        self.protocol("WM_DELETE_WINDOW", self.withdraw)
        ttk.Label(self, text=T("真实分子的完整算例：输入文件、每一步的参考结果和实验值都已附带。复制到一个文件夹后，"
                               "可以逐步打开命令窗口 (参数已填好)，或一次运行全部软件内步骤，再与实验值对比。"),
                  padding=(12, 10, 12, 4), wraplength=1040, justify="left").pack(anchor="w")
        body = ttk.Frame(self, padding=(12, 0, 12, 12))
        body.pack(fill="both", expand=True)
        self.keys = C.available()
        self.lst = tk.Listbox(body, width=24, exportselection=False, activestyle="none")
        for k in self.keys:
            self.lst.insert("end", L(C.load(k), "short") or k)
        self.lst.pack(side="left", fill="y")
        self.lst.bind("<<ListboxSelect>>", lambda e: self.show(self.lst.curselection()[0]
                                                                if self.lst.curselection() else 0))
        right = ttk.Frame(body, padding=(12, 0, 0, 0))
        right.pack(side="left", fill="both", expand=True)
        self.head = ttk.Label(right, text="", style="PageTitle.TLabel", wraplength=780, justify="left")
        self.head.pack(anchor="w")
        self.desc = ttk.Label(right, text="", wraplength=780, justify="left")
        self.desc.pack(anchor="w", pady=(2, 6))
        fr = ttk.Frame(right)
        fr.pack(fill="x")
        ttk.Label(fr, text=T("工作文件夹")).pack(side="left")
        self.folder = tk.StringVar(value="")
        ttk.Entry(fr, textvariable=self.folder).pack(side="left", fill="x", expand=True, padx=6)
        ttk.Button(fr, text=T("选择…"), command=S(self.choose)).pack(side="left")
        ttk.Button(fr, text=T("复制案例到此文件夹"), style="Accent.TButton", command=S(self.copy)).pack(side="left", padx=(6, 0))
        tb = ttk.Frame(right)
        tb.pack(fill="x", pady=(8, 0))
        ttk.Label(tb, text=T("计算版本")).pack(side="left")
        self.track = tk.StringVar(value="demo")
        self.track_box = ttk.Frame(tb)
        self.track_box.pack(side="left", padx=6)
        self.track_note = ttk.Label(right, text="", wraplength=780, justify="left", foreground=PALETTE["muted"])
        self.track_note.pack(anchor="w", pady=(2, 0))
        self.steps_box = ttk.Frame(right)
        self.steps_box.pack(fill="x", pady=(8, 4))
        bar = ttk.Frame(right)
        bar.pack(fill="x", pady=(4, 4))
        ttk.Button(bar, text=T("运行全部软件内步骤"), command=S(self.run_all)).pack(side="left")
        ttk.Button(bar, text=T("与实验值对比"), command=S(self.compare)).pack(side="left", padx=6)
        ttk.Button(bar, text=T("打开教程"), command=S(self.open_tutorial)).pack(side="left")
        ttk.Button(bar, text=T("打开文件夹"), command=S(self.open_folder)).pack(side="left", padx=6)
        from .gui import styled_text
        self.out = styled_text(right, app.mono, height=12, wrap="none", size=9)
        self.current = None
        if self.keys:
            self.lst.selection_set(0)
            self.show(0)

    # ------------------------------------------------------------------------------------------------ display
    def case(self):
        return C.load(self.keys[self.current])

    def show(self, i):
        self.current = i
        c = self.case()
        self.head.configure(text=L(c, "title") or c["key"])
        self.desc.configure(text=L(c, "summary"))
        for w in self.track_box.winfo_children():
            w.destroy()
        trs = C.tracks(c)
        if self.track.get() not in trs + ["all"]:
            self.track.set(trs[0] if trs else "demo")
        if len(trs) > 1:
            for t in trs + ["all"]:
                ttk.Radiobutton(self.track_box, text=T(TRACK_TEXT.get(t, t)), value=t, variable=self.track,
                                command=safe(self.app)(lambda: self.show(self.current))).pack(side="left", padx=(0, 8))
        self.show_steps(c)

    def show_steps(self, c):
        tr = self.track.get()
        info = c.get("tracks", {}).get(tr, {})
        note = L(info, "note") if info else ""
        ens = c.get("ensemble")
        if ens and tr in ("formal", "all"):
            ms = ens.get("morphologies", [])
            done = sum(1 for m in ms if m.get("status") == "done")
            note += ("\n" if note else "") + T("独立形貌") + f": {done}/{len(ms)} " + T("个完成") + \
                ((" (" + T("预计") + f" {ens['expected']})") if ens.get("status") == "pending" and ens.get("expected") else "")
        self.track_note.configure(text=note)
        wd = self.app.config_data.get("workdir") or str(Path.home())
        if not self.folder.get():
            self.folder.set(str(Path(wd) / c.get("folder", c["key"])))
        for w in self.steps_box.winfo_children():
            w.destroy()
        for r, s in enumerate(C.steps(c, track=tr)):
            tier = s.get("tier", "builtin")
            tk.Label(self.steps_box, text=f" {T(TIER_TEXT.get(tier, tier))} ", foreground="white",
                     background=TIER_COLOUR.get(tier, "#555")).grid(row=r, column=0, sticky="w", padx=(0, 6), pady=1)
            pend = ("  [" + T("结果待补") + "]") if s.get("pending") else ""
            ttk.Label(self.steps_box, text=f"{r + 1}. {L(s, 'title')}{pend}").grid(row=r, column=1, sticky="w")
            ttk.Label(self.steps_box, text=f"mobilis {s['cmd']}", foreground=PALETTE["muted"]).grid(
                row=r, column=2, sticky="w", padx=8)
            ttk.Button(self.steps_box, text=T("打开"), width=6,
                       command=safe(self.app)(lambda s=s: self.open_step(s))).grid(row=r, column=3, sticky="e")
        self.steps_box.columnconfigure(1, weight=1)

    def log(self, text):
        self.out.insert("end", text + "\n")
        self.out.see("end")

    # ------------------------------------------------------------------------------------------------ actions
    def choose(self):
        from tkinter import filedialog
        d = filedialog.askdirectory(parent=self, title=T("选择存放案例的文件夹"))
        if d:
            self.folder.set(str(Path(d) / self.case().get("folder", self.case()["key"])))

    def _folder(self, need=True):
        f = Path(self.folder.get().strip() or ".")
        if need and not (f / "case.json").is_file():
            raise ValueError(T("先点“复制案例到此文件夹”") + f": {f}")
        return f

    def copy(self):
        f = self._folder(need=False)
        dest = C.copy_case(self.case()["key"], f, overwrite=True)
        self.app.set_workdir(str(dest))
        self.log(T("已复制到") + f": {dest}")
        self.log(T("工作目录已切换到该文件夹；点每一步的“打开”进入命令窗口，参数已填好。"))

    def open_step(self, s):
        f = self._folder()
        dlg = self.app.open_command(s["cmd"])
        if dlg is None:
            return
        n = prefill(dlg, s.get("args", []), f)
        if s.get("tier") != "builtin":
            msg = T("这一步需要外部程序；案例中已附带它的结果") + (f": {L(s, 'bundled')}" if s.get("bundled") else "")
            self.log(f"{s['cmd']}: {msg}")
        self.log(f"{s['cmd']}: {n} " + T("个参数已填好"))

    def post(self, fn, *args):
        """Call fn in the window's thread; does nothing when the window was closed in the meantime."""
        try:
            self.after(0, fn, *args)
        except (RuntimeError, tk.TclError):
            pass

    def run_all(self):
        f = self._folder()
        c = self.case()
        tr = self.track.get()
        todo = C.steps(c, "builtin", track=None if tr == "all" else tr)
        self.log(T("开始运行全部软件内步骤") + f" ({T(TRACK_TEXT.get(tr, tr))}, {len(todo)})")

        def work():
            for i, s in enumerate(todo, 1):
                self.post(self.log, f"[{i}/{len(todo)}] {C.command_line(s)}")
                rc, dt = C.run_step(s, f, lang="zh", log=lambda ln: self.post(self.log, "    " + ln))
                self.post(self.log, f"[{i}/{len(todo)}] {s['key']}: " + (T("完成") if rc == 0 else T("失败"))
                           + f" ({dt:.0f} s)")
                if rc != 0:
                    return
            self.post(self.compare)
        threading.Thread(target=work, daemon=True).start()

    def compare(self):
        c = self.case()
        tr = self.track.get()
        for t in (C.tracks(c) if tr == "all" else [tr]):
            self.compare_track(c, t)

    def compare_track(self, c, tr):
        f = Path(self.folder.get().strip() or ".")
        rows = C.compare(c["key"], f if f.is_dir() else None, track=tr)
        spec = C.compare_spec(c, tr)
        units = spec.get("units", {})
        names = spec.get("labels_en" if self._en() else "labels", {}) or spec.get("labels", {})
        head = T("计算与实验对比 (实验值来自 bench-ref exp4)")
        if len(C.tracks(c)) > 1:
            head = f"[{T(TRACK_TEXT.get(tr, tr))}] " + head
        self.log(head + ":")
        for r in rows:
            q = r["quantity"]
            lg = q.startswith("log10_")
            mine = f"{10 ** r['mobilis']:.2e}" if lg else f"{r['mobilis']:.3g}"
            exp = "—" if r["exp"] is None else (f"{10 ** r['exp']:.2e}" if lg else f"{r['exp']:.3g}")
            extra = (T("计算/实验") + f" = {r['factor']:.2g}") if "factor" in r else \
                ((T("计算−实验") + f" = {r['diff']:+.3g}") if "diff" in r else "")
            src = "" if r["source"] != "bundled reference" else "  [" + T("附带的参考结果") + "]"
            self.log(f"  {T(names.get(q, q))} {units.get(q, '')}: {T('计算值')} {mine}   {T('实验值')} {exp}   {extra}{src}")
        miss = [q for q in spec.get("quantities", {}) if q not in {r["quantity"] for r in rows}]
        if miss and any(r["source"] != "bundled reference" for r in rows):
            self.log("  " + T("还没有结果") + ": " + ", ".join(T(names.get(q, q)) for q in miss))
        note = L(spec, "note")
        if note:
            self.log("  " + note)

    @staticmethod
    def _en():
        from . import i18n
        return i18n.LANG == "en"

    def open_tutorial(self):
        from .gui_extras import open_file
        c = self.case()
        root = Path(C.__file__).resolve().parent.parent
        p = root / c.get("tutorial", "")
        if not p.is_file():
            p = C.case_dir(c["key"]) / "README.md"
        open_file(str(p))

    def open_folder(self):
        from .gui_extras import open_file
        open_file(str(self._folder(need=False)))
