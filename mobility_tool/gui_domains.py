"""Property domains of the interface: every page and
every command belongs to one domain; menus, toolbar, command panel and the module overview are built from this
table, so the charge-transport and the optical (emission) functions are never mixed."""

# (key, title, colour, one-line description, [(group, interactive pages, commands)])
# Grouped by what the user wants to obtain (v1.88 reorganisation): structure and models → charge transport →
# emission → films → devices → jobs → results compared with experiment. Every command is in exactly one group.
_RAW = [
    ("structure", "结构与建模", "#5B6B7F",
     "分子与晶体结构、近邻二聚体、分子间作用、波函数分析、力场参数化与分子动力学建模",
     [("晶体结构与二聚体", ["结构/晶体"], ["cif-clean", "crystal", "cif2gro", "rmsd", "geom-diff", "shape"]),
      ("分子间作用与晶体环境", ["分子间相互作用能"], ["hirshfeld", "embed-gen", "oniom-gen"]),
      ("轨道、电荷与多极", ["波函数分析"], ["orbitals", "orbital-fig", "orbcomp", "multipole"]),
      ("力场与分子动力学", [], ["ff-build", "torsion-gen", "torsion-fit", "ff-charges", "md-setup", "bulk-setup", "bulk-run"])]),
    ("transport", "电荷输运", "#2F6DB5",
     "重组能、转移积分、输运区间诊断，晶体中的跳跃 / KMC / 瞬态局域化 / 能带迁移率，动态无序与固态极化",
     [("能级与重组能", ["IP/EA", "重组能", "分解/黄昆因子"],
       ["ipea", "reorg-gen", "reorg-analyze", "reorg-decomp", "fcht-gen", "fcht-read"]),
      ("转移积分", ["转移积分", "耦合代理模型与堆积设计"],
       ["ti-gen", "ti-calc", "adf-gen", "adf-read", "eht-ti", "zindo", "compare-ti"]),
      ("晶体迁移率", ["迁移率", "迁移率方法对比", "基准/诊断"],
       ["diagnose", "mobility", "mobility2d", "mobility3d", "kmc", "kmc-validate", "hopping", "tunneling", "isotope"]),
      ("瞬态局域化与能带", ["输运理论与光物理扩展"], ["tlt", "tlt-map", "dp-gen", "dp", "strain-scan"]),
      ("动态无序与固态极化", ["极化位点能"], ["ceds", "adp-disorder", "polar", "db"])]),
    ("optics", "发光与激发态", "#B0417A",
     "激发态与能级校正、激发态性质、TADF / 磷光速率、振动分辨光谱、聚集体激子与能量转移、手性与非线性光谱",
     [("激发态计算", ["激发态/光谱"],
       ["excited-gen", "excited-read", "omega-gen", "omega-read", "hl-gen", "hl-energies", "state-track"]),
      ("激发态性质", [], ["hole-electron", "ct-number", "fmo-ratio", "diabat"]),
      ("发光速率 (TADF / 磷光)", [], ["tadf", "tvcf", "ht-gen", "ht-read", "modes", "phosphor", "risc-rank",
                                    "emitter-report"]),
      ("光谱与线宽", [], ["spectrum", "vibronic", "lowmode-env"]),
      ("聚集体、激子与能量转移", [], ["aggregate", "exciton", "fret", "hyperfluor"]),
      ("手性与非线性光谱", [], ["chiral", "rraman", "tpa"])]),
    ("film", "薄膜与形貌", "#2E9D6A",
     "蒸镀与粗粒化成膜、取向与形貌、玻璃化温度、位点能与能量无序、薄膜迁移率 (TOF / SCLC)、激子扩散",
     [("蒸镀成膜 (全原子)", [], ["film-setup", "film-run"]),
      ("粗粒化成膜", [], ["cg-map", "cg-bonded", "cg-lj", "cg-ibi", "cg-speedup", "cg-backmap"]),
      ("取向与形貌", ["无定形形貌 (MD)"], ["theta", "theta-calib", "order", "order-model", "film-density",
                                          "film-dipoles", "gsp"]),
      ("玻璃化温度", [], ["tg-fit", "tg-calib"]),
      ("位点能与能量无序", [], ["site-charges-gen", "dma", "film-sites", "site-disorder", "site-conf", "tsl", "morph"]),
      ("薄膜迁移率", [], ["film-workflow", "film-couplings", "film-lambda", "film-kmc", "film-network", "film-kmc-mc"]),
      ("激子扩散", [], ["film-exciton"])]),
    ("device", "器件与光学", "#3F8F8A",
     "出光与外量子效率、效率滚降与色度、薄膜光学常数、器件能级、光电导、材料稳定性与蒸镀",
     [("出光与效率", [], ["outcouple", "eqe-series", "rolloff", "color"]),
      ("光学常数与能级", [], ["refractive", "device-diagram"]),
      ("光电导", ["光电导"], ["photocond"]),
      ("材料稳定性与蒸镀", [], ["bde-gen", "bde-read", "evap"])]),
    ("jobs", "计算作业", "#9A6B12",
     "批量生成 Gaussian / ORCA 作业、作业状态与合并、本机运行、二聚体参数批量扫描、项目文件",
     [("批量作业", [], ["batch1-gen", "batch2-gen", "reopt-gen", "inline-geom", "status", "run", "project"]),
      ("批量扫描", ["批量扫描工作流"], ["scan", "bench-gen", "bench-run"])]),
    ("compare", "汇总与实验对比", "#7A5BA6",
     "多分子 / 多晶体汇总、分子筛选、基准与可信度、与文献和实验数据对比",
     [("汇总与筛选", [], ["screen", "series", "optoel"]),
      ("基准与文献对比", [], ["case", "bench-summary", "bench-ref", "fet-check", "mu-t"])]),
]
# short names for the menu bar
SHORT = {"structure": "结构与建模", "transport": "电荷输运", "optics": "发光与激发态", "film": "薄膜与形貌",
         "device": "器件与光学", "jobs": "计算作业", "compare": "汇总与对比"}

# names shown for the interactive pages (the keys stay the same for projects and settings)
PAGE_TITLES = {
    "结构/晶体": "结构与晶体", "重组能": "重组能 λ (四点法)", "IP/EA": "IP / EA 与前线轨道",
    "分解/黄昆因子": "重组能分解与黄昆因子", "激发态/光谱": "激发态与光谱", "转移积分": "转移积分 J",
    "迁移率": "晶体迁移率 (Marcus / KMC)", "输运理论与光物理扩展": "瞬态局域化与能带理论",
    "分子间相互作用能": "分子间相互作用能", "耦合代理模型与堆积设计": "堆积设计 (耦合代理模型)",
    "波函数分析": "波函数分析", "批量扫描工作流": "二聚体参数批量扫描", "极化位点能": "固态极化与位点能",
    "无定形形貌 (MD)": "无定形形貌 KMC (MD)", "光电导": "光电导", "基准/诊断": "基准与可信度诊断",
    "迁移率方法对比": "迁移率方法对比", "命令面板 (光物理 / 固态 / 光电)": "全部命令 (表单)",
}


def page_title(name):
    return PAGE_TITLES.get(name, name)


class Domain(tuple):
    """(key, title, colour, description, pages, groups); groups = [(name, pages, commands)]."""

    def __new__(cls, key, title, colour, desc, groups):
        pages = [p for _, pg, _ in groups for p in pg]
        return super().__new__(cls, (key, title, colour, desc, pages, groups))

    key = property(lambda s: s[0])
    title = property(lambda s: s[1])
    colour = property(lambda s: s[2])
    desc = property(lambda s: s[3])
    pages = property(lambda s: s[4])
    groups = property(lambda s: s[5])
    short = property(lambda s: SHORT.get(s[0], s[1]))
    commands = property(lambda s: [c for _, _, cs in s[5] for c in cs])


DOMAINS = [Domain(*d) for d in _RAW]

# short names of the commands for menus and lists (the parser help is the long description)
LABELS = {
    # 结构与建模
    "cif-clean": "清理晶体 (拆分溶剂合物)", "crystal": "近邻二聚体与计算输入", "cif2gro": "晶体超胞转 GROMACS 结构",
    "rmsd": "结构比对 (RMSD)", "geom-diff": "态间结构变化", "shape": "分子形状描述符",
    "hirshfeld": "Hirshfeld 表面与指纹图", "embed-gen": "晶体场中的激发能：生成输入", "oniom-gen": "ONIOM 晶体簇：生成输入",
    "orbitals": "前线轨道能级", "orbital-fig": "前线轨道图 (投稿用)", "orbcomp": "轨道的片段组成",
    "multipole": "偶极矩与四极矩 (Qπ)",
    "torsion-gen": "二面角扫描：生成输入", "torsion-fit": "二面角势能拟合 (写入 itp)", "ff-charges": "力场电荷 (写入 itp)",
    "ff-build": "力场：由优化结构生成 (无需外部程序)",
    "md-setup": "晶体 MD：生成输入", "bulk-setup": "无定形体相 MD：生成输入", "bulk-run": "无定形体相 MD：运行与降温",
    # 电荷输运
    "ipea": "IP / EA 与重组能", "reorg-gen": "四点法重组能：生成输入", "reorg-analyze": "四点法重组能：读取结果",
    "reorg-decomp": "重组能分解：按模式与内坐标", "fcht-gen": "FCHT 振动重叠：生成输入", "fcht-read": "FCHT 振动重叠：读取结果",
    "ti-gen": "转移积分：生成 Gaussian 输入", "ti-calc": "转移积分：投影法 (fchk)", "adf-gen": "转移积分：生成 ADF 片段输入",
    "adf-read": "转移积分：读取 ADF 结果", "eht-ti": "转移积分：软件内 EHT", "zindo": "转移积分：软件内 ZINDO/MOO",
    "compare-ti": "转移积分：方法对比",
    "diagnose": "输运区间诊断 (选择模型)", "mobility": "迁移率：Marcus 跳跃", "mobility2d": "迁移率：二维角分辨",
    "mobility3d": "迁移率：三维各向异性", "kmc": "迁移率：晶体 KMC", "kmc-validate": "KMC 自检",
    "hopping": "迁移率：含动态无序的跳跃", "tunneling": "迁移率：核隧穿跳跃", "isotope": "同位素效应 (核隧穿)",
    "tlt": "迁移率：瞬态局域化 (TLT)", "dp-gen": "形变势：生成应变晶胞", "dp": "迁移率：形变势能带",
    "strain-scan": "迁移率随应变扫描", "tlt-map": "能带各向异性图 (Θ, φ, 回路符号)",
    "adp-disorder": "动态无序：由实验原子位移参数", "fet-check": "实验 FET 迁移率可靠性检查",
    "mu-t": "迁移率–温度：计算与实验对比",
    "ceds": "动态无序 (CEDS 耦合曲面)", "polar": "固态极化能与位点能", "db": "耦合曲面数据库",
    # 发光与激发态
    "excited-gen": "激发态 S0 / S1 / T1：生成输入", "excited-read": "激发态与光谱：读取结果",
    "omega-gen": "ω 最优调节：生成输入", "omega-read": "ω 最优调节：读取结果", "hl-gen": "高精度能级 (STEOM)：生成输入",
    "hl-energies": "高精度校正的绝热能级", "state-track": "激发态跟踪 (根翻转检测)",
    "hole-electron": "空穴–电子分析", "ct-number": "激发态电荷转移数", "fmo-ratio": "前线轨道比 (给体 / 受体)",
    "diabat": "局域激发 / 电荷转移透热耦合",
    "tadf": "TADF 速率与多态动力学", "tvcf": "激发态衰减速率 (TVCF)", "ht-gen": "Herzberg–Teller：生成位移输入",
    "ht-read": "Herzberg–Teller：读取导数", "modes": "逐模诊断 (λ 与黄昆因子)", "phosphor": "磷光：三重态子能级与寿命",
    "risc-rank": "系列分子 k_RISC 排序检验", "emitter-report": "发光分子一键汇总",
    "spectrum": "振动分辨吸收 / 发射光谱", "vibronic": "振动分辨磷光与能隙律", "lowmode-env": "环境中的低频模 (MD)",
    "aggregate": "晶体激子光谱", "exciton": "单重态激子输运", "fret": "Förster 能量转移半径", "hyperfluor": "超荧光薄膜能量转移",
    "chiral": "圆二色与圆偏振发光 (ECD / CPL)", "rraman": "共振拉曼光谱", "tpa": "双光子吸收截面",
    # 薄膜与形貌
    "film-setup": "蒸镀薄膜 MD：生成输入", "film-run": "蒸镀薄膜 MD：运行",
    "cg-map": "粗粒化映射", "cg-bonded": "粗粒化键参数", "cg-lj": "粗粒化非键拟合 (LJ，推荐)", "cg-ibi": "粗粒化非键表格势 (IBI，旧版 GROMACS)",
    "cg-speedup": "粗粒化时间标度", "cg-backmap": "粗粒化薄膜回映射到全原子",
    "theta": "跃迁偶极取向 Θ", "theta-calib": "取向 Θ：实验校准", "order": "分子取向序参量 S", "order-model": "取向随沉积温度的模型 S(T)",
    "film-density": "薄膜密度剖面", "film-dipoles": "薄膜中的分子偶极分布", "gsp": "表面电势 (自发取向极化)",
    "tg-fit": "玻璃化温度 Tg：拟合", "tg-calib": "玻璃化温度 Tg：实验校准",
    "site-charges-gen": "位点能电荷：生成输入", "dma": "分布多极 (DMA)", "film-sites": "薄膜位点能与能量无序", "site-disorder": "能量无序 σ 与空间相关",
    "site-conf": "构象能级无序", "tsl": "热释光曲线 (态密度)", "morph": "MD 形貌 → 位点能 → KMC",
    "film-workflow": "薄膜迁移率一键流程", "film-couplings": "薄膜近邻转移积分 (多帧)", "film-lambda": "薄膜重组能 (内 + 外)",
    "film-kmc": "薄膜迁移率、TOF 与 SCLC", "film-network": "迁移率随盒子尺寸外推", "film-kmc-mc": "多载流子 KMC：μ 随浓度与复合",
    "film-exciton": "薄膜激子扩散",
    # 器件与光学
    "outcouple": "出光效率与 EQE", "eqe-series": "多分子 EQE 拆解", "rolloff": "效率滚降", "color": "色度与视角色偏",
    "refractive": "薄膜折射率与消光系数", "device-diagram": "器件能级图", "photocond": "光电导：稳态与脉冲衰减",
    "bde-gen": "键解离能：生成输入", "bde-read": "键解离能：读取结果", "evap": "真空蒸镀：升华与热分解",
    # 计算作业
    "batch1-gen": "第一批作业 (S0 / S1 / T1 / 离子)", "batch2-gen": "第二批作业 (SOC / NAC / 四点 / STEOM)",
    "reopt-gen": "虚频结构重新优化", "inline-geom": "去掉 chk 依赖的输入改写", "status": "作业状态与合并",
    "run": "本机依次运行 Gaussian", "project": "项目文件", "scan": "二聚体扫描：建立、检查与汇总",
    "bench-gen": "速率基准集：生成输入", "bench-run": "速率基准集：评估",
    # 汇总与实验对比
    "screen": "分子筛选与排序", "series": "多晶体汇总", "optoel": "晶体光电一体化汇总",
    "bench-summary": "基准与可信度汇总图", "bench-ref": "与文献参考数据对比",
    "case": "示例案例：真实分子完整算例",
}


def domain_of_command(name):
    for d in DOMAINS:
        if name in d.commands:
            return d
    return None


def group_of_command(name):
    for d in DOMAINS:
        for g, _, cmds in d.groups:
            if name in cmds:
                return g
    return None


def domain_of_page(name):
    for d in DOMAINS:
        if name in d[4]:
            return d
    return None


def ordered_commands(names):
    """Commands of the parser ordered by domain and group; unknown ones (new commands) at the end."""
    seen, out = set(), []
    for d in DOMAINS:
        for c in d.commands:
            if c in names and c not in seen:
                out.append(c)
                seen.add(c)
    return out + sorted(n for n in names if n not in seen)


def nav():
    """(domain title, pages) for the breadcrumbs and the page list."""
    return [(d[1], d[4]) for d in DOMAINS if d[4]]


# options shown first in the command windows ("常用参数"); flags missing from a parser are skipped
KEY_OPTS = {
    "film-setup": ["--cg", "--nonbond", "--dt", "--speedup", "--tg-exp", "--tg-model"],
    "cg-speedup": ["--resname", "--dt-aa", "--dt-cg", "--out"],
    "cg-backmap": ["--library", "--ff-top", "--expand", "--frame", "--contact", "--max-conf", "--k-best", "--relax-ps",
                   "--run", "--out"],
    "cg-lj": ["--mapping", "--itp", "--target", "--temp", "--density", "--state2", "--iter", "--ns", "--out"],
    "gsp": ["--film-dir", "--charges", "--eps", "--thickness", "--out"],
    "tsl": ["--sigma", "--energies", "--column", "--flip", "--n0", "--beta", "--exp", "--out"],
    "ff-charges": ["--kind", "--scale", "--total", "--no-sym", "--out"],
    "cg-map": ["--mapping", "--ring-beads", "--size", "--gro", "--resname", "--out"],
    "cg-bonded": ["--temp", "--name", "--k-max", "--out"],
    "cg-ibi": ["--mapping", "--target", "--state", "--current", "--temp", "--alpha", "--pressure", "--p-target", "--out"],
    "torsion-gen": ["--atoms", "--step", "--level", "--out"],
    "torsion-fit": ["--qm", "--atoms", "--mm", "--terms", "--temp", "--out"],
    "ff-build": ["--name", "--charges", "--out"],
    "tlt": ["--carrier", "--sigma", "--htau", "--plane", "--temp", "--optcond", "--omega-max", "--out"],
    "dp": ["--temp", "--density", "--out"],
    "adp-disorder": ["--temp", "--samples", "--tlt", "--plane", "--htau", "--out"],
    "tlt-map": ["--plane", "--adp-json", "--ref", "--sigma", "--htau", "--carrier", "--out"],
    "fet-check": ["--mode", "--length", "--width", "--ci", "--eps", "--thickness", "--tlm", "--vg-tlm", "--out"],
    "mu-t": ["--calc", "--exp", "--tmin", "--tmax", "--out"],
    "theta": ["--log", "--state", "--film", "--resname", "--fit-atoms", "--max-rmsd", "--out"],
    "refractive": ["--film", "--fit-atoms", "--max-rmsd", "--e0", "--td", "--lineshape", "--td-shift", "--gamma", "--e-bg", "--lam", "--profile",
                   "--write-nk", "--write-nk-e"],
    "state-track": ["--select", "--write-restart", "--root", "--ref"],
    "diabat": ["--states", "--frag", "--method", "--ground"],
    "film-network": ["--lambda-json", "--lam", "--lam-out", "--rate", "--lam-split", "--sizes", "--seeds", "--temperatures"],
    "film-kmc-mc": ["--lam", "--lam-out", "--rate", "--lam-split", "--carrier", "--k-rec", "--lam-electron", "--fractions",
                    "--field", "--direction", "--eps-r"],
    "isotope": ["--sub", "--temps", "--carrier", "--cif", "--decompose-t"],
    "film-kmc": ["--rate", "--lam-split", "--sclc-fracs", "--nondispersive", "--no-auto-range"],
    "film-sites": ["--multipoles"],
    "outcouple": ["--singlet-fraction"],
    "eqe-series": ["--singlet-fraction"],
    "site-disorder": ["--multipoles", "--reference", "--gas", "--onset-k"],
    "site-conf": ["--gro", "--species", "--export", "--extend-frames", "--n-conf", "--embed", "--calibrate", "--conf-model",
                  "--conf-source", "--seed", "--sites", "--out"],
    "film-lambda": ["--charged-sites", "--charged-mol", "--shell"],
    "film-workflow": ["--preset", "--rate", "--lam-split"],
    "omega-gen": ["--eps", "--eps-inf"],
    "omega-read": ["--j-form"],
    "polar": ["--multipoles", "--pair", "--pair-only", "--pair-dmax", "--pair-r", "--pair-center"],
    "morph": ["--site-energy", "--multipoles"],
    "ipea": ["--eom-ip", "--eom-ea", "--eom-ea-sign", "--compare", "--ref"],
    "tg-fit": ["--prefer", "--bootstrap", "--window"],
    "tg-calib": ["--ref", "--predict"],
    "order": ["--resname", "--slabs", "--T"],
    "order-model": ["--T-pred", "--rate-factor"],
    "screen": ["--preset", "--collect", "--table", "--sort", "--top"],
    "bench-ref": ["--dataset", "--results", "--detail", "--write", "--list", "--out"],
    "case": ["--to", "--dir", "--only", "--reference", "--out"],
    "theta-calib": ["--ref", "--predict", "--model", "--write-dir"],
    "ct-number": ["--frag", "--states"],
    "film-density": ["--bulk"],
    "film-dipoles": ["--charges", "--gas"],
}
# options added in recent versions: marked "新" in the command windows
NEW_OPTS = {
    "refractive": {"--e0", "--lam", "--profile", "--write-nk-e", "--td", "--gamma", "--e-bg", "--fit-atoms", "--max-rmsd", "--lineshape", "--td-shift"},
    "film-setup": {"--cg", "--nonbond", "--dt", "--speedup", "--tg-exp", "--tg-model"},
    "film-kmc": {"--sclc-fracs", "--lam-split", "--nondispersive", "--nd-temps", "--nd-neff", "--no-auto-range"}, "film-sites": {"--multipoles"}, "outcouple": {"--singlet-fraction"}, "eqe-series": {"--singlet-fraction"},
    "site-disorder": {"--reference", "--gas", "--onset-k", "--multipoles"}, "film-lambda": {"--charged-sites", "--charged-mol", "--shell"},
    "film-workflow": {"--preset", "--rate", "--lam-split"}, "omega-gen": {"--eps", "--eps-inf"}, "omega-read": {"--j-form"},
    "polar": {"--multipoles", "--pair", "--pair-only", "--pair-dmax", "--pair-r", "--pair-center", "--pair-max"},
    "morph": {"--multipoles"},
    "state-track": {"--select", "--write-restart", "--root", "--ref"},
    "diabat": {"--states", "--frag", "--method", "--ground"},
    "film-network": {"--lam", "--lam-out", "--sizes", "--seeds", "--lam-split", "--lambda-json", "--temperatures"},
    "film-kmc-mc": {"--fractions", "--field", "--eps-r", "--r-cut", "--tile", "--k-rec", "--lam-electron"},
    "ipea": {"--eom-ip", "--eom-ea", "--eom-ea-sign", "--compare", "--ref"},
    "cg-backmap": {"--max-conf", "--k-best", "--ff-top", "--expand"},
    "bench-ref": {"--dataset", "--detail"},
    "case": {"--to", "--dir", "--only", "--reference"},
    "site-conf": {"--conf-model", "--seed", "--conf-source", "--extend-frames"},
    "ff-build": {"--name", "--charges", "--kind", "--scale", "--total", "--no-sym", "--out"},
    "tlt": {"--optcond", "--omega-max", "--out"},
    "dp": {"--density"},
    "theta": {"--fit-atoms", "--max-rmsd"},
}
# file chooser filters of single options: (command, flag) → filetypes
FILE_TYPES = {("ff-build", "structure"): [("结构 / Gaussian 输出", "*.xyz *.gjf *.log *.out *.fchk *.pdb"), ("所有文件", "*.*")],
              ("site-disorder", "--multipoles"): [("GDMA punch / itp", "*.punch *.itp"), ("所有文件", "*.*")],
              ("film-sites", "--multipoles"): [("GDMA punch / itp", "*.punch *.itp"), ("所有文件", "*.*")],
              ("adp-disorder", "cif"): [("CIF", "*.cif"), ("所有文件", "*.*")],
              ("tlt-map", "--adp-json"): [("adp-disorder JSON", "*_adp.json *.json"), ("所有文件", "*.*")],
              ("fet-check", "transfer"): [("表格", "*.csv *.txt *.dat"), ("所有文件", "*.*")],
              ("gsp", "--charges"): [("itp / Gaussian 输出", "*.itp *.log *.out"), ("所有文件", "*.*")],
              ("cg-backmap", "--ff-top"): [("GROMACS topol.top", "*.top"), ("所有文件", "*.*")]}
# what is new (Help → 新功能导览): (version, command, one-line description); commands missing from the parser are hidden
NEWS = [
    ("2.0", "site-conf", "环境中的构象项 (--conf-source env)：嵌入单点减去静电位移，得到薄膜中被邻居屏蔽后的构象无序"),
    ("2.0", "film-kmc", "迁移率结论：薄膜太小 (有效占据位点 < 20) 时自动做非色散外推，并给出区间 (直接解 – 外推值)"),
    ("2.0", "film-network", "读入 film-lambda 的 λ 与 λ_out (--lambda-json)；大网络的 μ(T) 与 GDM σ、E_a (--temperatures)"),
    ("1.98", "film-kmc", "非色散区外推 (--nondispersive)：高温下求解冻结薄膜，外推到室温的大体系极限"),
    ("1.98", "dma", "由 fchk 直接计算分布多极，写成 punch 文件，供位点能 --multipoles 使用"),
    ("1.98", "site-conf", "构象单点加帧 (--extend-frames)：已有作业不变，每个分子再加几帧"),
    ("1.98", "case", "内置 mCP 示例案例：输入、每步参考结果与实验值齐全；文件 → 打开示例案例"),
    ("1.97", "site-conf", "构象项模型 (--conf-model)：EHT 与 DFT 相关性弱时改用 DFT 直接的静态 σ"),
    ("1.96", "ff-build", "由优化结构直接生成 GROMACS 力场，不需要外部拓扑程序"),
    ("1.95", "film-sites", "--multipoles 也接受 MD 的 itp：用力场电荷替换中性分子的电荷"),
    ("1.94", "adp-disorder", "由单晶 CIF 的实验原子位移参数 (U_ij) 求转移积分的动态无序 σ_J，可直接接瞬态局域化"),
    ("1.94", "tlt-map", "能带各向异性图：Θ、φ 与回路符号 (受挫 / 不受挫)，与高迁移率材料对照"),
    ("1.94", "tlt", "太赫兹光电导 μ(ω) (--optcond)：位移 Drude 峰是瞬态局域化的标志"),
    ("1.94", "fet-check", "实验 FET 迁移率可靠性检查：r 因子、有效迁移率、TLM 接触电阻"),
    ("1.94", "mu-t", "迁移率–温度：计算与实验的 μ ∝ T⁻ⁿ / 活化能对比"),
    ("1.94", "dp", "二维 Lang 公式与 Hall / Seebeck (--density)"),
    ("1.93", "bench-ref", "四个常用 OLED 材料的实验参考值（带出处）与你的结果对比"),
    ("1.92", "refractive", "--td 的线形 (--lineshape gauss 透明区无吸收拖尾) 与按实测吸收峰平移激发能 (--td-shift)"),
    ("1.90", "cg-backmap", "--ff-top (原子类型在 topol.top 中时)、--expand (粗粒化膜偏密时先放大)，软核预最小化，去除整膜漂移"),
    ("1.90", "theta", "--fit-atoms：柔性分子用刚性核心确定取向；--max-rmsd 放宽叠合偏差"),
    ("1.90", "refractive", "--fit-atoms / --max-rmsd：柔性分子薄膜按刚性核心叠合"),
    ("1.89", "cg-lj", "粗粒化非键 LJ 参数拟合 (全原子 RDF + 密度，可加第二个状态点)，适用于新版 GROMACS"),
    ("1.89", "cg-backmap", "回映射构象挑选：--max-conf、--k-best，报告首轮与最终重叠分子数"),
    ("1.87", "film-setup", "粗粒化薄膜 (--cg、--nonbond、--speedup) 与按 T/Tg 换算沉积温度 (--tg-exp、--tg-model)"),
    ("1.87", "cg-speedup", "粗粒化模型的时间标度 (质心扩散比)"),
    ("1.87", "cg-backmap", "粗粒化薄膜回映射为全原子薄膜并弛豫"),
    ("1.87", "refractive", "由激发态求消光系数 k(λ) 与色散 (--td)"),
    ("1.87", "gsp", "沉积薄膜的自发取向极化与表面电势斜率 (mV/nm)"),
    ("1.87", "tsl", "由态密度计算热释光曲线，与实测峰位比较"),
    ("1.85", "ff-charges", "量子化学电荷写入力场 itp：原子匹配、对称平均、缩放与整数总电荷"),
    ("1.85", "cg-map", "粗粒化映射：环与重原子组 → 珠子，全原子帧映射为粗粒化帧"),
    ("1.85", "cg-bonded", "粗粒化键长、键角参数 (玻尔兹曼反演)，写出 itp"),
    ("1.85", "cg-ibi", "粗粒化非键势的迭代玻尔兹曼反演，可加压力校正"),
    ("1.83", "torsion-gen", "二面角松弛扫描的 Gaussian 输入"),
    ("1.83", "torsion-fit", "二面角势能拟合：写出 itp 的 [ dihedrals ] 行，给出势垒与构象布居"),
    ("1.82", "film-kmc-mc", "空穴与电子同时输运并复合 (--carrier both)：复合系数与 Langevin 值之比、激子在主体还是客体上形成"),
    ("1.82", "film-workflow", "一键批处理可选 mlj2 速率，λ1、λ2 自动取自 film-lambda"),
    ("1.81", "refractive", "折射率色散 n_o(λ)、n_e(λ) (--e0) 与薄膜深度分布 (--profile)，结果区画出两张图"),
    ("1.79", "site-disorder", "薄膜位点能按残基使用分布多极 (--multipoles RES=FILE，可给多个)"),
    ("1.79", "film-sites", "薄膜位点能按残基使用分布多极 (--multipoles RES=FILE)"),
    ("1.80", "film-kmc-mc", "显式多载流子 KMC，含位点互斥与库仑排斥，与平均场 μ(n) 对照"),
    ("1.78", "film-kmc", "mlj2 速率：主客体薄膜中不同分子之间正反向重组能不同 (--rate mlj2 --lam-split RES=λ1,λ2)"),
    ("1.78", "film-network", "大尺度网络同样支持 mlj2 速率与 --lam-split"),
    ("1.77", "polar", "分布多极 (电荷 + 偶极 + 四极) 用于永久静电场 (--multipoles，也在极化位点能页；不影响电子–空穴对结合能)"),
    ("1.77", "morph", "无定形形貌位点能使用分布多极 (--multipoles，配合 --site-energy polar)"),
    ("1.76", "state-track", "激发态优化的根翻转检测，在正确的态上写重启输入"),
    ("1.76", "diabat", "局域激发 / 电荷转移透热态与耦合 (片段电荷差、广义 Mulliken–Hush)"),
    ("1.76", "film-network", "大尺度随机网络：迁移率随盒子尺寸的收敛与外推值 μ∞"),
    ("1.72", "polar", "电子–空穴对结合能随距离的曲线 (--pair、--pair-only)，结果区显示曲线"),
    ("1.72", "ipea", "EOM-CCSD 高精度 IP/EA 参考值与多层级对比 (也在 IP/EA 页)"),
    ("1.71", "tg-fit", "由降温 ρ(T) 求玻璃化温度 (双线、R²–T 山顶、双曲线)，bootstrap 误差"),
    ("1.71", "tg-calib", "用实测 Tg 校准计算值 (留一法误差)"),
    ("1.71", "order", "薄膜中分子轴的序参量 S_z 与深度剖面"),
    ("1.71", "order-model", "沉积取向速率模型 S(T)，预测其它温度与沉积速率"),
    ("1.71", "multipole", "分子坐标系中的偶极与四极矩 Qπ"),
    ("1.71", "film-dipoles", "MD 薄膜中分子偶极的构象展宽"),
    ("1.71", "ct-number", "激发态在片段之间的电荷转移数与近简并三重态判据"),
    ("1.71", "fmo-ratio", "给体 / 受体前线轨道比"),
    ("1.71", "screen", "按规则筛选与排序分子 (IE/EA 窗口、ΔE_ST、偶极、Qπ)"),
    ("1.71", "bench-ref", "无定形 OLED 材料的文献参考数据与你的结果对比"),
    ("1.71", "omega-gen", "ω 调节加入介电常数 (--eps、--eps-inf)"),
    ("1.71", "site-disorder", "固态能级：气相 IP/EA 与起始值系数 (--gas、--onset-k)"),
    ("1.70", "site-disorder", "能级参照 (--reference)"),
    ("1.70", "film-lambda", "带电 / 中性两套构象求外重组能 (--charged-sites 等)"),
    ("1.70", "film-workflow", "典型参数预设 (--preset)"),
    ("1.70", "isotope", "量子核隧穿跳跃的同位素效应 (D、13C、指定原子)"),
    ("1.70", "film-kmc", "SCLC 中迁移率随载流子浓度 μ(n) 的导出 (--sclc-fracs)"),
    ("1.70", "outcouple", "单重态比例扫描 (--singlet-fraction)"),
    ("1.69", "bench-summary", "基准/诊断汇总图与误差表"),
    ("1.69", "theta-calib", "用实验 Θ 校准计算的水平偶极比"),
]

# one-line hints shown beside a field of a command window: (command, option) → text
FIELD_HINTS = {
    ("film-setup", "--cg"): "开启后 itp 填粗粒化 itp、geom 填 cg-map 的 _mapping.json",
    ("film-setup", "--speedup"): "cg-speedup 的结果",
    ("film-setup", "--tg-model"): "力场或粗粒化模型的 Tg，与 --tg-exp 一起按 T/Tg 换算温度",
    ("cg-backmap", "film"): "film-run --cg 的 final_frames.gro",
    ("cg-backmap", "--species"): "NAME=mapping.json,aa.itp[,aa_geometry]",
    ("gsp", "--charges"): "NAME=电荷文件，可给多个",
    ("tsl", "--flip"): "深能级要为正值时勾选",
    ("refractive", "--gamma"): "吸收峰展宽 / eV",
    ("cg-lj", "--target"): "cg-map --gro 输出的映射帧",
    ("cg-lj", "--itp"): "cg-bonded 写出的粗粒化 itp",
    ("cg-lj", "--state2"): "另一温度的全原子 T:密度，约束内聚 (如 450:0.95)",
    ("cg-lj", "--iter"): "每轮约 1 分钟 (需要 GROMACS)",
    ("cg-backmap", "--ff-top"): "itp 不含 [ atomtypes ] 时必填；默认取薄膜目录的 topol.top",
    ("cg-backmap", "--expand"): "粗粒化膜偏密时取 (ρ_CG/ρ_全原子)^(1/3)，如 1.05",
    ("theta", "--fit-atoms"): "柔性分子用刚性核心确定取向 (从 1 编号，如 1-24)",
    ("refractive", "--fit-atoms"): "柔性分子用刚性核心确定取向 (从 1 编号，如 1-24)",
    ("theta", "--max-rmsd"): "叠合偏差上限 / Å，默认 1.5",
    ("site-conf", "--conf-model"): "需配合 --calibrate；EHT 与 DFT 相关性弱时用 DFT 静态 σ (gauss)",
    ("site-conf", "--conf-source"): "env：用嵌入单点 (导出时 --embed 15) 减去 site-disorder 位移，需同时填 --sites",
    ("site-conf", "--extend-frames"): "与 --export 已有文件夹一起用：每个分子再加几帧",
    ("film-kmc", "--no-auto-range"): "默认：有效占据位点 < 20 时自动外推并报告区间",
    ("film-kmc", "--nondispersive"): "高温求解后外推到目标温度 (大体系极限)",
    ("film-network", "--lambda-json"): "film-lambda 的 JSON：自动取 λ 与 λ_out (推荐)",
    ("film-network", "--temperatures"): "最大网络的 μ(T)，拟合 GDM σ 与 E_a，例如 250 275 300 325 350",
    ("site-conf", "--seed"): "需配合 --calibrate 与 gauss 模型：随机数种子",
    ("ff-build", "--charges"): "默认 Gasteiger 快速电荷；正式计算选 Gaussian ESP 输出或 .chg 电荷表",
    ("ff-build", "structure"): "先优化的结构；原子顺序就是 itp 的顺序",
    ("site-disorder", "--multipoles"): "RES=文件：GDMA punch，或 MD 的 itp (用力场电荷替换中性电荷)",
    ("film-sites", "--multipoles"): "RES=文件：GDMA punch，或 MD 的 itp (用力场电荷替换中性电荷)",
    ("adp-disorder", "cif"): "需含各向异性位移参数 U_ij 的单晶 CIF",
    ("adp-disorder", "--tlt"): "同时用每个键的 σ 跑瞬态局域化 (上下两个界)",
    ("tlt-map", "--adp-json"): "adp-disorder 的 _adp.json；取 σ/J̄ 的几何平均",
    ("tlt-map", "--ref"): "文献材料，如 rubrene、pentacene、C8-BTBT；all 列出全部",
    ("tlt", "--optcond"): "太赫兹光电导 μ(ω)：位移 Drude 峰",
    ("dp", "--density"): "Seebeck 用的载流子浓度 / cm⁻³ (二维：cm⁻²)",
    ("fet-check", "transfer"): "转移曲线表：V_G (V), I_D (A)",
    ("fet-check", "--tlm"): "不同沟道长度器件的 L_um, R_on_ohm 表",
    ("fet-check", "--ci"): "栅电容 / nF cm⁻²；或改填 --eps 与 --thickness",
    ("mu-t", "--calc"): "计算的系列：[名称=]文件 (T, μ)",
    ("mu-t", "--exp"): "实测的系列：[名称=]文件 (T, μ)，可多个",
    ("case", "action"): "list 列出 / open 复制到文件夹 / run 运行软件内步骤 / compare 与实验对比",
    ("case", "name"): "案例名，例如 mcp",
    ("case", "--dir"): "案例的工作文件夹 (open 复制到的位置)",
    ("bench-ref", "--dataset"): "exp4 = TAPC、NPB、CBP、mCP 的实验值（带出处）；mondal2021/scherer2024/lin2021tadf = 文献表",
    ("bench-ref", "--detail"): "逐条列出参考值、测量方法和出处；配合 --write 写出 ref_exp4_sources.csv",
    ("refractive", "--lineshape"): "需配合 --td；高斯带在透明区无吸收拖尾",
    ("refractive", "--td-shift"): "需配合 --td；实测吸收峰减计算吸收峰 / eV",
    ("refractive", "--max-rmsd"): "叠合偏差上限 / Å，默认 1.5",
    ("gsp", "--charges"): "NAME=文件：itp、Gaussian 输出或每行一个电荷",
    ("cg-backmap", "--k-best"): "每个分子试几个最佳构象，越大重叠越少",
    ("cg-ibi", "--target"): "第一轮：cg-map 的粗粒化帧",
    ("cg-ibi", "--state"): "之后各轮：上一轮的 ibi_state.json",
    ("cg-ibi", "--current"): "之后各轮：用上一轮表格跑出的 CG 轨迹",
    ("cg-map", "structure"): "原子顺序要与 MD 相同",
    ("ff-charges", "--scale"): "CM5 用于凝聚相时常取 1.2",
    ("film-kmc", "--lam-split"): "留空则取 film-lambda 的 λ1、λ2",
    ("film-kmc-mc", "--k-rec"): "仅 --carrier both；0 = 相遇即复合",
    ("film-kmc-mc", "--lam-electron"): "仅 --carrier both；可不填",
    ("film-kmc-mc", "--direction"): "只能选薄膜的周期方向 (通常 x / y)",
    ("film-network", "--lam-split"): "仅 --rate mlj2",
    ("torsion-fit", "--mm"): "可选：去掉这一项后的力场曲线 (kJ/mol)",
}
