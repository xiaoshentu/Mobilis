# -*- coding: utf-8 -*-
"""Window of the job packages: check and speed test, run / continue, stop, state of every step (command job-run).
The jobs run in a process of their own; the window only reads its messages and state.json."""
import json
import os
import queue
import subprocess
import sys
import threading
from pathlib import Path
from tkinter import filedialog, messagebox

from . import i18n
from ._jobs_text import gui_msg as M
from .gui import APP_NAME, App, PALETTE, safe, styled_text, tk, ttk
from .gui_screen import ScreenWindow


class JobWindow(ScreenWindow):
    def __init__(self, app):
        super().__init__(app)
        from .theme import px
        S = safe(app)
        self.app, self.proc, self.lines = app, None, queue.Queue()
        self.cmd = tk.StringVar(master=self, value="job-run")
        self.title(f"{M('w_title')} — {APP_NAME}")
        App.set_icon(self)
        w, h = min(px(860), int((self.winfo_screenwidth() or 1280) * .9)), min(px(640), int((self.winfo_screenheight() or 800) * .85))
        self.geometry(f"{w}x{h}")
        self.configure(background=PALETTE["bg"])
        self.folder = tk.StringVar(master=self, value=app.config_data.get("job_folder", ""))
        self.nt = tk.StringVar(master=self, value="auto")
        self.hours = tk.StringVar(master=self, value="168")
        self.gmx = tk.StringVar(master=self, value=app.config_data.get("gmx_path", ""))
        top = ttk.Frame(self, style="Bg.TFrame", padding=(12, 10, 12, 4))
        top.pack(fill="x")
        top.columnconfigure(1, weight=1)
        ttk.Label(top, text=M("w_folder")).grid(row=0, column=0, sticky="w")
        ttk.Entry(top, textvariable=self.folder).grid(row=0, column=1, columnspan=4, sticky="we", padx=6)
        ttk.Button(top, text=M("w_browse"), command=S(self.browse)).grid(row=0, column=5)
        ttk.Button(top, text=M("w_new"), command=S(lambda: app.open_command("job-pack"))).grid(row=0, column=6, padx=(6, 0))
        ttk.Label(top, text=M("w_gmx")).grid(row=1, column=0, sticky="w", pady=4)
        ttk.Entry(top, textvariable=self.gmx).grid(row=1, column=1, sticky="we", padx=6)
        ttk.Label(top, text=M("w_nt")).grid(row=1, column=2)
        ttk.Entry(top, textvariable=self.nt, width=7).grid(row=1, column=3, padx=6)
        ttk.Label(top, text=M("w_max")).grid(row=1, column=4, sticky="e")
        ttk.Entry(top, textvariable=self.hours, width=7).grid(row=1, column=5, padx=6, sticky="w")
        ttk.Label(top, text=M("w_hint"), style="PageDesc.TLabel").grid(row=2, column=0, columnspan=7, sticky="w")
        bar = ttk.Frame(self, style="Bg.TFrame", padding=(12, 2))
        bar.pack(fill="x")
        self.b_check = ttk.Button(bar, text=M("w_check"), command=S(lambda: self.start(True)))
        self.b_run = ttk.Button(bar, text=M("w_run"), style="Accent.TButton", command=S(lambda: self.start(False)))
        self.b_stop = ttk.Button(bar, text=M("w_stop"), command=S(self.stop), state="disabled")
        for b in (self.b_check, self.b_run, self.b_stop):
            b.pack(side="left", padx=(0, 6))
        ttk.Button(bar, text=M("w_open"), command=S(self.open_dir)).pack(side="left")
        self.screen_control(bar)
        self.table = ttk.Treeview(self, columns=("state", "note"), show="tree headings", height=7)
        for c, k, wd in (("#0", "w_step", 260), ("state", "w_state", 100), ("note", "w_note", 420)):
            self.table.heading(c, text=M(k))
            self.table.column(c, width=px(wd), stretch=c == "note")
        self.table.pack(fill="x", padx=12, pady=6)
        box = ttk.Frame(self, style="Bg.TFrame", padding=(12, 0, 12, 10))
        box.pack(fill="both", expand=True)
        self.text = styled_text(box, app.mono, height=14, wrap="word", size=9)
        self.text.pack(fill="both", expand=True)
        self.protocol("WM_DELETE_WINDOW", self.close)
        self.after(300, self.poll)
        self.refresh()

    def path(self):
        p = Path(self.folder.get().strip())
        if not self.folder.get().strip() or not (p / "job.json").is_file():
            raise ValueError(M("no_job", path=p))
        return p

    def set_folder(self, p):
        if self.proc is not None:
            raise ValueError(M("busy"))
        self.folder.set(str(p))
        self.refresh()

    def browse(self):
        d = filedialog.askdirectory(parent=self, title=M("w_folder"))
        if d:
            self.set_folder(d)

    def open_dir(self):
        from .gui_extras import open_folder
        open_folder(self.path())

    def argv(self, check):
        a = [sys.executable, "-u", "-m", "mobility_tool", "job-run", str(self.path())]
        if check:
            a.append("--check")
        for flag, v in (("--nt", self.nt), ("--max-hours", self.hours), ("--gmx", self.gmx)):
            if v.get().strip():
                a += [flag, v.get().strip()]
        g = self.app.config_data.get("gaussian_exe", "")
        return a + (["--gaussian-dir", str(g)] if g else [])

    def start(self, check):
        if self.proc is not None:
            raise ValueError(M("busy"))
        from .gui import save_config
        from .mdguard import nt_arg
        nt_arg(self.nt.get())
        float(self.hours.get() or 0)
        a = self.argv(check)
        self.app.config_data.update(job_folder=self.folder.get().strip(), gmx_path=self.gmx.get().strip())
        save_config(self.app.config_data)
        env = dict(os.environ, PYTHONUTF8="1", MOBILIS_LANG=i18n.LANG, MPLBACKEND="Agg")
        env["PYTHONPATH"] = str(Path(__file__).resolve().parents[1]) + os.pathsep + env.get("PYTHONPATH", "")
        self.text.delete("1.0", "end")
        flags = 0x08000000 if sys.platform == "win32" else 0                  # no console window
        self.proc = subprocess.Popen(a, env=env, stdin=subprocess.DEVNULL, stdout=subprocess.PIPE,
                                     stderr=subprocess.STDOUT, creationflags=flags)
        self.running = self.path()
        self.buttons(True)
        p = self.proc

        def read():
            for ln in p.stdout:
                self.lines.put(ln.decode("utf-8", "replace"))
            self.lines.put(p.wait())
        threading.Thread(target=read, daemon=True).start()

    def buttons(self, busy):
        for b in (self.b_check, self.b_run):
            b.configure(state="disabled" if busy else "normal")
        self.b_stop.configure(state="normal" if busy else "disabled")

    def stop(self):
        if self.proc is not None:
            (self.running / "STOP").write_text("", encoding="ascii")
            self.b_stop.configure(state="disabled")
            self.lines.put(M("w_stopping") + "\n")

    def pump(self):
        """Take over the messages that have arrived."""
        new = False
        while True:
            try:
                x = self.lines.get_nowait()
            except queue.Empty:
                break
            new = True
            if isinstance(x, int):
                self.proc = None
                self.buttons(False)
                x = "\n" + M("w_exit", code=x) + "\n"
            self.text.insert("end", x)
            self.text.see("end")
        if new:
            self.refresh()

    def poll(self):
        try:
            self.pump()
        except tk.TclError:
            return
        self.after(500, self.poll)

    def refresh(self):
        self.table.delete(*self.table.get_children())
        try:
            p = self.path()
            job = json.loads((p / "job.json").read_text(encoding="utf-8"))
            st = json.loads((p / "state.json").read_text(encoding="utf-8")) if (p / "state.json").is_file() else {}
        except (ValueError, OSError):
            return
        for s in job["steps"]:
            r = st.get("steps", {}).get(s["id"], {})
            k = r.get("status", "waiting")
            if k == "running" and self.proc is None:
                k = "stopped"
            self.table.insert("", "end", text=f"{s['id']}  {s['title']}", values=(M("s_" + k), " ".join(str(r.get("note", "")).split())))

    def close(self):
        if self.proc is not None:
            if not messagebox.askyesno(APP_NAME, M("w_close"), parent=self):
                return
            self.stop()
        self.withdraw()


def can_pack(name):
    from .jobpack import NOT_IN_PACKAGE
    return name in ("bulk-run", "film-run", "run") or name not in NOT_IN_PACKAGE


def pack_command(dialog, parent=None):
    """The filled-in command window as a job package; opens it in the job window."""
    from . import jobpack as JP
    argv = dialog.argv()
    name = argv[0]
    kw = {}
    if name in ("bulk-run", "film-run", "run"):
        d = next(str(v.var.get()).strip() for a, k, v, f in dialog.widgets if a.dest == "dir")
        kw = {"gaussian" if name == "run" else "md": [d]}
        label = Path(d).name
    else:
        out = JP._out_value(argv)
        if not out:
            raise ValueError(M("pk_out", cmd=name))
        kw = {"commands": [argv]}
        label = f"{name}_{Path(out).name}"
    parent = parent or filedialog.askdirectory(parent=dialog, title=M("w_folder"))
    if not parent:
        return None
    base, k = Path(parent) / JP._name(label + "_job"), 1
    root = base
    while root.exists():
        k += 1
        root = base.with_name(f"{base.name}_{k}")

    def work():
        old = i18n.CLI_LANG
        i18n.CLI_LANG = i18n.LANG
        try:
            return JP.pack(root, echo=lambda s: None, **kw)
        finally:
            i18n.CLI_LANG = old

    def done(p):
        dialog.text.insert("end", M("w_packed", path=p) + "\n")
        dialog.app.open_command("job-run").set_folder(p)
    dialog.app.run_bg("job-pack", work, done)
    return root
