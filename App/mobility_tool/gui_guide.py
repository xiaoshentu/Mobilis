"""Guided workflows (v1.84): from a structure to a result that can be put next to a measurement. One guide per
experimental quantity (single-crystal mobility, film TOF / SCLC mobility, TADF rates, OLED out-coupling / EQE, glass
transition, energy levels). Each guide lists its steps in order with the page or command that does the step, what the
step gives, and how the final number is compared with the experiment. Steps are ticked by hand or found from the
files in the output folder; the first open step is marked as the next one."""
import glob
from pathlib import Path

from .gui import PALETTE, T, safe, tk, ttk

# step: (title, what it gives / how, kind "page" | "cmd", target, file patterns that mark it done)
GUIDES = [
    {"key": "crystal", "title": "单晶迁移率 (FET / SCLC)",
     "goal": "由晶体结构得到沿各晶向的空穴 / 电子迁移率，并判断该用哪种输运模型。",
     "experiment": "单晶 FET 测的是沿沟道方向的迁移率：选与器件相同的晶面与方向比较 (迁移率页给出各方向的值)。"
                   "接触电阻会让器件值偏低；带状输运 (μ 随温度降低而升高) 时跳跃模型会低估。",
     "steps": [
         ("打开晶体结构", "打开 CIF，检查分子完整、无溶剂；搜索近邻二聚体", "page", "结构/晶体", []),
         ("重组能 λ", "生成并运行中性 / 离子的优化与频率，读取四点法 λ 与模式分解", "page", "重组能", ["*reorg*.json"]),
         ("转移积分 J", "对每个近邻二聚体计算 J (DFT 投影或软件内快速方法)", "page", "转移积分", ["*coupling*.csv", "*_J*.csv"]),
         ("选择输运模型", "按 λ、J、热无序判断适用跳跃、瞬态局域还是能带模型", "cmd", "diagnose", ["*diagnose*.json"]),
         ("计算迁移率", "各向异性迁移率张量、沿晶向的值与温度依赖", "page", "迁移率", []),
         ("方法对比与基准", "同一体系多种方法并列，查看误差与可信度", "page", "迁移率方法对比", []),
     ]},
    {"key": "film", "title": "无定形薄膜迁移率 (TOF / SCLC)",
     "goal": "由分子出发得到蒸镀薄膜的迁移率随电场、载流子浓度和温度的变化，可直接与 TOF、SCLC 曲线比较。",
     "experiment": "TOF：比较相同电场下的 μ 与 Poole–Frenkel 斜率 (ln μ 对 √F)；SCLC：比较相同载流子浓度下的 μ(n)。"
                   "薄膜厚度、陷阱与杂质会让实验值偏低，先比较趋势和数量级。",
     "steps": [
         ("建立薄膜", "生成掺杂 / 纯膜的 MD 盒子 (分子拓扑与电荷)", "cmd", "film-setup", ["*.gro", "*.top"]),
         ("MD 退火与取帧", "运行 MD，得到多帧平衡薄膜", "cmd", "film-run", ["*.xtc", "*.trr"]),
         ("一键薄膜输运", "位点能、近邻耦合、重组能与 KMC 一次完成 (可选典型预设)", "cmd", "film-workflow",
          ["*_sites.csv", "*_pairs.csv"]),
         ("四点法重组能", "各物种的 λ1、λ2 与外重组能 (mlj2 速率需要)", "cmd", "film-lambda", ["film_lambda.json", "*lambda*.json"]),
         ("迁移率、TOF 与 SCLC", "μ(F)、瞬态光电流与 SCLC 的 μ(n)", "cmd", "film-kmc", ["*_kmc*.json", "*_mu_n.csv"]),
         ("尺寸外推", "检查盒子尺寸是否足够，给出 μ∞", "cmd", "film-network", ["*_network.json"]),
         ("与文献比较", "常见主体材料的参考数据与你的结果对比", "cmd", "bench-ref", []),
     ]},
    {"key": "tadf", "title": "TADF 发光 (ΔE_ST、k_RISC、光谱)",
     "goal": "得到单重态–三重态能隙、反系间窜越与辐射速率、发射光谱，用于筛选与解释 TADF 分子。",
     "experiment": "ΔE_ST 对应 77 K 荧光与磷光光谱起始的差 (不是峰值差)；k_RISC 对应瞬态 PL 的延迟组分；"
                   "溶液与掺杂薄膜的极性不同，比较时用相近的介电常数 (ω 调节可加 ε)。",
     "steps": [
         ("激发态计算", "生成并读取 TD-DFT 激发态 (S1、T1、T2…)", "cmd", "excited-gen", ["*td*.gjf", "*td*.inp"]),
         ("ω 调节", "长程校正泛函的 ω 调节，可加入介电常数", "cmd", "omega-gen", []),
         ("电荷转移性质", "S1、T1 的电荷转移数与近简并三重态判据", "cmd", "ct-number", []),
         ("TADF 速率", "k_ISC、k_RISC、k_r 与延迟荧光比例", "cmd", "tadf", []),
         ("振动分辨速率与光谱", "含 Duschinsky 的速率与发射光谱", "cmd", "tvcf", []),
         ("发光体报告", "汇总能级、速率与光谱，便于与实验并列", "cmd", "emitter-report", []),
     ]},
    {"key": "oled", "title": "OLED 出光与 EQE",
     "goal": "由分子取向与薄膜折射率得到出光效率与外量子效率，拆解 EQE 的各项损失。",
     "experiment": "取向 Θ 对应角分辨 PL 拟合的水平偶极比；EQE 与器件测量比较时，PLQY、单重态比例和电荷平衡要与实验一致。",
     "steps": [
         ("取向 Θ", "由薄膜 MD 求跃迁偶极的水平比 Θ", "cmd", "theta", []),
         ("用实验校准 Θ (可选)", "已有实测 Θ 时校准计算值", "cmd", "theta-calib", []),
         ("薄膜折射率", "n_o、n_e 与色散，写出 n k 表", "cmd", "refractive", ["refractive*.json"]),
         ("出光效率", "偶极取向与多层结构的出光比例", "cmd", "outcouple", []),
         ("EQE 拆解", "各项效率相乘并扫描单重态比例", "cmd", "eqe-series", []),
     ]},
    {"key": "tg", "title": "玻璃化温度 Tg",
     "goal": "由体相 MD 降温曲线求 Tg，并用实测值校准，预测新分子的形貌稳定性。",
     "experiment": "DSC 的升温速率比 MD 慢很多个数量级，MD 的 Tg 系统偏高；用几种已知材料校准 (tg-calib) 后再比较新分子。",
     "steps": [
         ("建立体相盒子", "生成无定形体相 MD 输入", "cmd", "bulk-setup", []),
         ("降温 MD", "逐级降温得到 ρ(T)", "cmd", "bulk-run", ["bulk*.json"]),
         ("拟合 Tg", "双线、R²–T 与双曲线三种方法，bootstrap 误差", "cmd", "tg-fit", []),
         ("用实测值校准", "已知材料的实测 Tg 校准，留一法误差", "cmd", "tg-calib", []),
     ]},
    {"key": "levels", "title": "能级 (IP / EA，对应 UPS / IPES / CV)",
     "goal": "由气相 IP / EA 加上固态极化得到薄膜或晶体中的能级与能量无序，用于器件能级排列。",
     "experiment": "UPS / IPES 给出薄膜中的起始值，对应固态 IP / EA 减去约 σ 的展宽 (site-disorder 的起始值系数)；"
                   "CV 在溶液中测得，需要换算参考电极，只适合比较趋势。",
     "steps": [
         ("气相 IP / EA", "DFT 或 EOM-CCSD 的垂直 / 绝热 IP、EA", "page", "IP/EA", []),
         ("晶体中的极化能", "P+、P− 与固态能级 (可用分布多极)", "page", "极化位点能", []),
         ("薄膜中的能级与无序", "位点能分布 σ、固态能级与起始值", "cmd", "site-disorder", ["*_sites.csv"]),
     ]},
]


def step_done_by_files(step, folders):
    """Files in the output folders that mark a step as done (first match), else ""."""
    for pat in step[4]:
        for d in folders:
            try:
                hits = sorted(glob.glob(str(Path(d) / pat)))
            except OSError:
                hits = []
            if hits:
                return hits[0]
    return ""


def _wrap(label, margin=4):
    def resize(event):
        if event.width > margin:
            label.configure(wraplength=event.width - margin)
    label.bind("<Configure>", resize)
    label.configure(wraplength=260, justify="left", anchor="w")
    return label


def _column(parent, index):
    canvas = tk.Canvas(parent, width=1, height=1, highlightthickness=0,
                       background=PALETTE["card"], yscrollincrement=16)
    bar = ttk.Scrollbar(parent, orient="vertical", command=canvas.yview)
    canvas.configure(yscrollcommand=bar.set)
    canvas.grid(row=0, column=index, sticky="nsew")
    bar.grid(row=0, column=index+1, sticky="ns")
    inner = ttk.Frame(canvas, padding=6)
    item = canvas.create_window(0, 0, anchor="nw", window=inner)
    canvas.bind("<Configure>", lambda e: canvas.itemconfigure(item, width=e.width))
    inner.bind("<Configure>", lambda e: canvas.configure(scrollregion=canvas.bbox("all")))
    return canvas, inner


from .gui_screen import ScreenWindow


class GuideWindow(ScreenWindow):
    """Help → 引导式流程: goals on the left, the steps of the chosen goal on the right."""

    @classmethod
    def open(cls, app):
        w = getattr(app, "_guide_win", None)
        try:
            if w is not None and w.winfo_exists():
                w.deiconify()
                w.lift()
                return w
        except Exception:  # noqa: BLE001
            pass
        app._guide_win = cls(app)
        return app._guide_win

    def __init__(self, app):
        super().__init__(app)
        self.app = app
        self.title(T("引导式流程") + " — Mobilis")
        from .theme import px
        self.geometry(f"{min(px(1070),int(self.winfo_screenwidth()*.92))}x{min(px(690),int(self.winfo_screenheight()*.85))}")
        self.configure(background=PALETTE["bg"])
        self.protocol("WM_DELETE_WINDOW", self.withdraw)
        top = ttk.Frame(self, padding=(12, 6))
        top.pack(fill="x")
        self.screen_control(top, False)
        for label, action in (("A+", lambda: app.change_font(1)), ("A−", lambda: app.change_font(-1))):
            ttk.Button(top, width=4, text=label, command=action).pack(side="right", padx=2)
        _wrap(ttk.Label(top, text="选一个想和实验比较的量，按顺序完成各步；每步的“打开”直接进入对应页面或命令。")).pack(fill="x", expand=True)
        body = ttk.Frame(self, padding=(8, 0, 8, 8))
        body.pack(fill="both", expand=True)
        body.rowconfigure(0, weight=1)
        body.columnconfigure(0, weight=3, uniform="guide")
        body.columnconfigure(2, weight=7, uniform="guide")
        self.nav, left = _column(body, 0)
        self.view, self.right = _column(body, 2)
        self.choice = tk.IntVar(self, value=-1)
        for i, g in enumerate(GUIDES):
            btn = tk.Radiobutton(left, text=T(g["title"]), variable=self.choice, value=i,
                command=lambda k=i:self.show(k), indicatoron=False, font="TkDefaultFont",
                relief="flat", offrelief="flat", borderwidth=1, padx=8, pady=8,
                background=PALETTE["card"], foreground=PALETTE["text"],
                activebackground=PALETTE["select"], activeforeground=PALETTE["text"],
                selectcolor=PALETTE["select"])
            _wrap(btn, 26).pack(fill="x", pady=1)
        def scroll(e):
            target = self.nav if e.x_root < self.view.winfo_rootx() else self.view
            up = e.num == 4 or (e.num != 5 and e.delta > 0)
            target.yview_scroll(-3 if up else 3, "units")
            return "break"
        for event in ("<MouseWheel>", "<Button-4>", "<Button-5>"):
            self.bind(event, scroll)
        self.current, self.rows = None, []
        last = app.config_data.get("guide_last", 0)
        self.show(last if 0 <= last < len(GUIDES) else 0)

    def _done_store(self, key):
        return set(self.app.config_data.setdefault("guide_done", {}).setdefault(key, []))

    def _save_done(self, key, done):
        from .gui import save_config
        self.app.config_data.setdefault("guide_done", {})[key] = sorted(done)
        try:
            save_config(self.app.config_data)
        except Exception:  # noqa: BLE001
            pass

    def folders(self):
        from .gui import default_output_dir
        out = [default_output_dir(self.app.config_data)]
        wd = self.app.config_data.get("workdir")
        if wd:
            out.append(Path(wd))
        return list(dict.fromkeys(str(x) for x in out))

    def show(self, i):
        g = GUIDES[i]
        if i != self.current:
            self.view.yview_moveto(0)
        self.current = i
        self.app.config_data["guide_last"] = i
        self.choice.set(i)
        for w in self.right.winfo_children():
            w.destroy()
        _wrap(ttk.Label(self.right, text=T(g["title"]), style="GuideTitle.TLabel")).pack(fill="x")
        _wrap(ttk.Label(self.right, text=T(g["goal"]))).pack(fill="x", pady=(3, 9))
        exp = ttk.LabelFrame(self.right, text="与实验比较", padding=(10, 6))
        exp.pack(fill="x", pady=(0, 8))
        _wrap(ttk.Label(exp, text=T(g["experiment"]))).pack(fill="x")
        steps = ttk.Frame(self.right)
        steps.pack(fill="both", expand=True)
        done = self._done_store(g["key"])
        folders = self.folders()
        self.rows = []
        nxt = None
        for k, st in enumerate(g["steps"]):
            found = step_done_by_files(st, folders)
            is_done = k in done or bool(found)
            if not is_done and nxt is None:
                nxt = k
            row = ttk.Frame(steps, padding=(0, 3))
            row.pack(fill="x")
            var = tk.BooleanVar(value=is_done)
            ttk.Checkbutton(row, variable=var, command=lambda kk=k, v=var: self.toggle(kk, v.get())).pack(side="left")
            txt = ttk.Frame(row)
            head = f"{k + 1}. {T(st[0])}"
            lab = ttk.Label(txt, text=head, style="GuideStep.TLabel")
            _wrap(lab).pack(fill="x", pady=(3, 2))
            info = T(st[1]) + (f"   ✓ {T('已检测到')} {Path(found).name}" if found else "")
            _wrap(ttk.Label(txt, text=info, foreground=PALETTE["muted"])).pack(fill="x", pady=(0, 4))
            b = ttk.Button(row, text="打开", command=safe(self.app)(lambda s=st: self.open_step(s)))
            b.pack(side="right")
            txt.pack(side="left", fill="x", expand=True, padx=(4, 8))
            self.rows.append({"step": st, "var": var, "label": lab, "found": found, "button": b})
        self.next_step = nxt
        if nxt is not None:
            self.rows[nxt]["label"].configure(text=self.rows[nxt]["label"].cget("text") + "   ← " + T("下一步"),
                                              foreground=PALETTE.get("accent", "#2F6DB5"))
        else:
            _wrap(ttk.Label(self.right, text="全部完成：把结果与上面的实验量并列比较。", foreground=PALETTE["ok"])).pack(fill="x")

    def toggle(self, k, value):
        key = GUIDES[self.current]["key"]
        done = self._done_store(key)
        (done.add if value else done.discard)(k)
        self._save_done(key, done)
        self.show(self.current)

    def open_step(self, st):
        kind, target = st[2], st[3]
        if kind == "page":
            return self.app.show_page(target)
        return self.app.open_command(target)


# ---------------------------------------------------------------------------------------------- FAQ (v1.86)
FAQ = [
    ("计算的迁移率比实验高或低一个数量级以上，先查什么？",
     "1) 先用“诊断传输机制”(diagnose) 看所用模型是否适用：J 接近或大于 λ/2、热无序大时跳跃模型不适用；"
     "2) 外重组能 λ_out 与能量无序 σ 对薄膜迁移率影响很大，在 σ = 50–100 meV 范围内 σ 每增加 25 meV，室温 μ 约降一个数量级 (高斯无序模型)；"
     "3) 薄膜结果用尺寸外推 (film-network) 检查是否收敛；4) 实验值受接触电阻、陷阱与杂质影响，通常偏低。", ("cmd", "diagnose")),
    ("该用哪种迁移率方法？",
     "打开“基准/诊断”页：程序按 λ、J 与热无序给出各方法的适用区间，不适用的方法会变灰；同一体系可在“迁移率方法对比”页并列比较。",
     ("page", "基准/诊断")),
    ("ΔE_ST 与实验相差很大？",
     "实验 ΔE_ST 通常取 77 K 荧光与磷光光谱起始值之差，而不是峰值差；计算应用各自优化的 S1、T1 结构 (绝热值)，"
     "长程校正泛函先做 ω 调节，掺杂薄膜中可加入介电常数 (omega-gen --eps)。", ("cmd", "omega-gen")),
    ("晶体迁移率的方向怎样与器件对应？",
     "单晶 FET 测的是沟道方向：在迁移率页选与器件相同的晶面，读取该面内沿沟道方向的值；各向异性大的晶体，方向不同可差数倍。",
     ("page", "迁移率")),
    ("薄膜要算多少帧、多大的盒子？",
     "外重组能与动态无序建议 ≥ 20 帧平衡 MD 快照；盒子是否够大用 film-network 看 μ 随盒子长度是否收敛 (两个最大尺寸相差 < 10%)。",
     ("cmd", "film-network")),
    ("MD 得到的 Tg 比 DSC 高很多？",
     "MD 降温速率比 DSC 快很多个数量级，Tg 系统偏高 (常见几十 K)；用几种已知材料的实测 Tg 校准 (tg-calib)，再预测新分子。",
     ("cmd", "tg-calib")),
    ("IP / EA 和 UPS、IPES、CV 对不上？",
     "气相值要加上固态极化 (极化位点能页或 site-disorder --gas) 才对应薄膜；UPS / IPES 给的是起始值，约比平均值浅 σ 量级；"
     "CV 在溶液中测，只适合比较趋势。", ("page", "极化位点能")),
    ("需要安装哪些外部程序？",
     "Gaussian 和 ADF 在“计算作业 → 程序路径设置”中指定位置。薄膜与体相 MD 用 GROMACS，在相应命令的 --gmx 中填写命令名或完整路径。ORCA 作业自行提交，算完后用“ORCA 结果检查”读取输出。"
     "没有这些程序时，软件内的快速方法 (EHT、ZINDO/MOO、刚性 MD) 也能完成筛选级的计算。", ("programs",)),
    ("计算太慢怎么办？",
     "筛选阶段先用软件内的快速转移积分与较小的团簇半径；确定候选后再用 DFT。长任务可在“任务管理器”中排队运行。", ("cmd", "eht-ti")),
    ("运行出错了怎么办？",
     "错误窗口和命令窗口的“怎么办”会给出原因、下一步和可点击的操作；完整信息写在用户目录下的 .mobility_tool_errors.log，报告问题时附上该文件。",
     None),
    ("结果文件在哪里？",
     "默认在“文档/Mobilis_results”或“文件 → 设置工作目录”指定的文件夹；命令窗口运行后可点“打开输出文件夹”。", ("folder",)),
    ("怎样做论文用的组图？",
     "“文件 → 论文多面板图…”：把几张结果图按顺序排好，自动加 (a)(b)(c) 标号，按单栏 / 双栏宽度导出 600 dpi 的 PNG、TIFF 或 PDF；"
     "命令窗口的图片栏也可以“加入多面板图”。", ("figpanel",)),
    ("从哪里开始？",
     "“帮助 → 引导式流程”按想和实验比较的量列出步骤；Ctrl+K 可按名称查找任意功能；“新功能导览”列出最近版本的新增功能。", ("guide",)),
]


def faq_match(query):
    q = [w for w in str(query).lower().split() if w]
    out = []
    for i, (qq, a, act) in enumerate(FAQ):
        text = f"{qq} {a} {T(qq)} {T(a)}".lower()
        if all(w in text for w in q):
            out.append(i)
    return out


class FAQWindow(ScreenWindow):
    """Help → 常见问题: questions on the left (searchable), the answer and one action button on the right."""

    @classmethod
    def open(cls, app):
        w = getattr(app, "_faq_win", None)
        try:
            if w is not None and w.winfo_exists():
                w.deiconify()
                w.lift()
                return w
        except Exception:  # noqa: BLE001
            pass
        app._faq_win = cls(app)
        return app._faq_win

    def __init__(self, app):
        super().__init__(app)
        self.app = app
        self.title(T("常见问题") + " — Mobilis")
        try:
            self.geometry("960x520")
            self.configure(background=PALETTE["bg"])
        except Exception:  # noqa: BLE001
            pass
        self.protocol("WM_DELETE_WINDOW", self.withdraw)
        top = ttk.Frame(self, padding=(12, 10, 12, 4))
        top.pack(fill="x")
        self.screen_control(top, False)
        ttk.Label(top, text="搜索").pack(side="left")
        self.q = tk.StringVar()
        e = ttk.Entry(top, textvariable=self.q)
        e.pack(side="left", fill="x", expand=True, padx=6)
        self.q.trace_add("write", lambda *_: self.fill())
        body = ttk.Frame(self, padding=(12, 0, 12, 12))
        body.pack(fill="both", expand=True)
        self.lb = tk.Listbox(body, width=42, exportselection=False, activestyle="none")
        self.lb.pack(side="left", fill="y")
        self.lb.bind("<<ListboxSelect>>", lambda e: self.show())
        right = ttk.Frame(body, padding=(12, 0, 0, 0))
        right.pack(side="left", fill="both", expand=True)
        self.title_lab = ttk.Label(right, text="", style="GuideTitle.TLabel", wraplength=480, justify="left")
        self.title_lab.pack(anchor="w")
        self.answer = ttk.Label(right, text="", wraplength=480, justify="left")
        self.answer.pack(anchor="w", pady=(6, 10))
        self.btn = ttk.Button(right, text="", command=safe(app)(self.do_action))
        self.shown = []
        self.fill()

    def fill(self):
        self.shown = faq_match(self.q.get())
        self.lb.delete(0, "end")
        for i in self.shown:
            self.lb.insert("end", T(FAQ[i][0]))
        if self.shown:
            self.lb.selection_set(0)
            self.show()

    def show(self):
        sel = self.lb.curselection()
        if not sel:
            return
        self.current = self.shown[sel[0]]
        qq, a, act = FAQ[self.current]
        self.title_lab.configure(text=T(qq))
        self.answer.configure(text=T(a))
        self.btn.pack_forget()
        if act:
            self.btn.configure(text=self.action_label(act))
            self.btn.pack(anchor="w")

    @staticmethod
    def action_label(act):
        from .gui_extras import action_label
        if act[0] == "cmd":
            from .gui_domains import LABELS
            return T("打开") + f"“{T(LABELS.get(act[1], act[1]))}”"
        if act[0] == "figpanel":
            return T("论文多面板图…")
        if act[0] == "guide":
            return T("引导式流程…")
        return action_label(act)

    def do_action(self):
        act = FAQ[self.current][2]
        if not act:
            return None
        if act[0] == "cmd":
            return self.app.open_command(act[1])
        if act[0] == "figpanel":
            return self.app.open_figpanel()
        if act[0] == "guide":
            return self.app.open_guide()
        from .gui_extras import run_action
        return run_action(self.app, act)
