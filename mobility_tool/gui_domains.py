"""Property domains of the interface (as the property modules of MedeA or the task panels of AMS): every page and
every command belongs to one domain; menus, toolbar, command panel and the module overview are built from this
table, so the charge-transport and the optical (emission) functions are never mixed."""

# (key, title, colour, one-line description, [(group, interactive pages, commands)])
_RAW = [
    ("structure", "结构与晶体", "#5B6B7F",
     "分子与晶体结构、近邻二聚体、溶剂合物处理、Hirshfeld 表面、晶体中的分子与 MD 建模",
     [("结构处理", ["结构/晶体"], ["cif-clean", "crystal", "cif2gro", "rmsd", "geom-diff", "shape"]),
      ("晶体环境", ["分子间相互作用能"], ["hirshfeld", "embed-gen", "oniom-gen", "md-setup"]),
      ("电子结构", ["波函数分析"], [])]),
    ("transport", "电荷传输 (迁移率)", "#2F6DB5",
     "重组能、转移积分、Marcus / KMC / TLT / 能带迁移率、动态无序、极化位点能与无定形形貌",
     [("能级与重组能", ["重组能", "IP/EA"],
       ["ipea", "orbitals", "reorg-gen", "reorg-analyze", "reorg-decomp", "fcht-gen", "fcht-read"]),
      ("转移积分", ["转移积分", "耦合代理模型与堆积设计"],
       ["ti-gen", "ti-calc", "adf-gen", "adf-read", "eht-ti", "zindo", "compare-ti"]),
      ("迁移率模型", ["迁移率", "输运理论与光物理扩展", "迁移率方法对比"],
       ["diagnose", "mobility", "mobility2d", "mobility3d", "hopping", "tunneling", "kmc", "kmc-validate", "tlt",
        "dp-gen", "dp", "strain-scan"]),
      ("无序与形貌", ["极化位点能", "无定形形貌 (MD)", "批量扫描工作流"], ["ceds", "polar", "morph", "scan", "db"])]),
    ("optics", "光物理 (发光 / TADF)", "#B0417A",
     "激发态与能级校正、SOC / NAC、TVCF 速率与多态动力学、振动分辨光谱、谱线宽度与环境、晶体激子",
     [("激发态与能级", ["激发态/光谱"],
       ["excited-gen", "excited-read", "omega-gen", "omega-read", "hl-gen", "hl-energies", "hole-electron",
        "orbital-fig", "orbcomp"]),
      ("速率与动力学", [], ["tadf", "tvcf", "ht-gen", "ht-read", "modes", "emitter-report", "risc-rank"]),
      ("光谱与线宽", ["分解/黄昆因子"], ["spectrum", "lowmode-env", "vibronic", "aggregate", "exciton"])]),
    ("device", "薄膜与器件", "#2E9D6A",
     "掺杂薄膜 MD、薄膜中的位点能与激子扩散、薄膜输运 (无序、耦合、重组能、迁移率、TOF / SCLC)、取向 Θ、出光与 EQE 拆解、效率滚降、光电导",
     [("薄膜", [], ["film-setup", "film-run", "site-charges-gen", "film-sites", "film-exciton", "theta"]),
      ("薄膜输运", [], ["film-workflow", "site-disorder", "film-couplings", "film-lambda", "film-kmc"]),
      ("器件", ["光电导"], ["outcouple", "rolloff", "eqe-series", "photocond"])]),
    ("jobs", "计算作业与汇总", "#9A6B12",
     "批量生成 Gaussian / ORCA 作业、作业状态与合并、本机运行、项目文件、基准集与多分子汇总",
     [("作业", [], ["batch1-gen", "batch2-gen", "reopt-gen", "status", "run", "project"]),
      ("汇总与基准", [], ["optoel", "series", "bench-gen", "bench-run"])]),
]
# short names for the menu bar
SHORT = {"structure": "结构", "transport": "电荷传输", "optics": "光物理", "device": "薄膜与器件", "jobs": "计算作业"}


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
    "cif-clean": "溶剂合物拆分与清理", "crystal": "近邻二聚体与输入", "cif2gro": "晶体超胞 → GROMACS .gro",
    "rmsd": "两个结构的 RMSD", "geom-diff": "态间结构变化", "shape": "分子形状描述符",
    "hirshfeld": "Hirshfeld 表面与指纹图", "embed-gen": "晶体场背景电荷激发能", "oniom-gen": "ONIOM 晶体簇",
    "md-setup": "晶体 MD (GROMACS)",
    "ipea": "IP / EA 与重组能", "orbitals": "前线轨道能级", "reorg-gen": "四点法重组能输入",
    "reorg-analyze": "四点法重组能结果", "reorg-decomp": "重组能分解 / 黄昆因子", "fcht-gen": "FCHT 输入",
    "fcht-read": "FCHT 结果", "ti-gen": "转移积分输入 (Gaussian)", "ti-calc": "转移积分 (fchk 投影法)",
    "adf-gen": "转移积分输入 (ADF 片段法)", "adf-read": "读取 ADF 转移积分", "eht-ti": "软件内 EHT 转移积分",
    "zindo": "ZINDO/MOO 转移积分", "compare-ti": "转移积分方法对比", "diagnose": "输运区间诊断",
    "mobility": "Marcus 迁移率", "mobility2d": "二维角分辨迁移率", "mobility3d": "三维各向异性迁移率",
    "hopping": "动态无序跳跃迁移率", "tunneling": "核隧穿跳跃迁移率", "kmc": "晶体 KMC 迁移率",
    "kmc-validate": "KMC 自检", "tlt": "瞬态局域化 (TLT) 迁移率", "dp-gen": "形变势应变晶胞", "dp": "形变势能带迁移率",
    "strain-scan": "应变扫描迁移率", "ceds": "CEDS 动态无序", "polar": "极化位点能 P± 与 σ",
    "morph": "无定形形貌 KMC", "scan": "批量扫描工作流", "db": "耦合曲面数据库",
    "excited-gen": "S0 / S1 / T1 激发态输入", "excited-read": "激发态与光谱结果", "omega-gen": "ω 最优调节输入",
    "omega-read": "ω 最优调节结果", "hl-gen": "STEOM 高精度能级输入", "hl-energies": "高精度校正的绝热能级",
    "hole-electron": "空穴–电子分析", "orbital-fig": "前线轨道论文图", "orbcomp": "轨道片段组成",
    "tadf": "TADF 速率与多态动力学", "tvcf": "TVCF 激发态衰减速率", "ht-gen": "Herzberg–Teller 位移输入",
    "ht-read": "Herzberg–Teller 导数", "modes": "逐模诊断 (λ、黄昆因子)", "emitter-report": "发光分子一键汇总", "risc-rank": "系列 k_RISC 排序检验",
    "spectrum": "振动分辨光谱", "lowmode-env": "环境中的低频模 (MD)", "vibronic": "振动分辨磷光与能隙律",
    "aggregate": "晶体激子光谱", "exciton": "单重态激子输运",
    "film-setup": "蒸镀掺杂薄膜 MD 设置", "film-run": "运行蒸镀 MD", "site-charges-gen": "位点能电荷输入 (17–21)",
    "film-sites": "薄膜位点能与无序", "film-exciton": "薄膜激子扩散", "theta": "取向 Θ",
    "site-disorder": "能量无序 σ 与空间相关", "film-couplings": "近邻转移积分 (多帧)",
    "film-lambda": "重组能 (内 + 外)", "film-kmc": "薄膜迁移率、TOF 与 SCLC", "film-workflow": "薄膜输运一键批处理",
    "outcouple": "出光与 EQE", "rolloff": "效率滚降", "eqe-series": "多分子 EQE 拆解", "photocond": "光电导",
    "batch1-gen": "第一批作业 (S0/S1/T1/离子)", "reopt-gen": "虚频重优化", "batch2-gen": "第二批作业 (SOC/NAC/四点/STEOM)",
    "status": "作业状态与合并", "run": "本机依次运行 Gaussian", "project": "项目文件",
    "optoel": "晶体光电一体化", "series": "多晶体汇总", "bench-gen": "速率基准集输入", "bench-run": "速率基准集评估",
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
