"""What to do about an error (v1.82): turns an error message or the output of a failed command into a short cause, the
next step, and actions the interface can take for the user (open the page named in the message, focus the missing
option, open the program path settings, copy an install command, open the structure file dialog …).

Pure functions, no Tk: the interface (gui.report_error, command windows) shows the result."""
import re

# each rule: regular expression (case-insensitive) on the message, cause, next step, actions
# actions: ("page", name), ("programs",), ("structure",), ("pip", package), ("flag", option), ("folder",),
#          ("settings",)
RULES = [
    (r"没有找到\s*(xtb|ADF|Gaussian|ORCA|GROMACS|g16|gmx)|(xtb|gaussian|orca|gromacs|gmx|g16)\b.*not found",
     "外部程序没有找到", "在“计算作业 → 程序路径设置”中指定程序位置，或把程序所在文件夹加入 PATH", [("programs",)]),
    (r"No module named '?([A-Za-z0-9_.]+)'?", "缺少 Python 模块",
     "在命令行中安装该模块后重新启动 Mobilis", []),
    (r"请先打开\s*CIF|请先打开结构文件|主窗口中还没有结构|PDB 中没有 CRYST1",
     "还没有载入合适的结构", "在“结构/晶体”页打开晶体 CIF (或带晶胞的 PDB)", [("structure",)]),
    (r"Error termination|没有\s*正常结束|not terminate normally|did not terminate",
     "量子化学计算没有正常结束",
     "打开输出文件查看末尾的报错：常见原因是内存或磁盘不够、SCF 不收敛 (可试 SCF=XQC) 或几何优化步数用完 (从最后结构重新优化)",
     [("folder",)]),
    (r"imaginary|虚\s*频", "结构不是能量极小点 (有虚频)",
     "沿虚频方向微调结构后重新优化 (Opt=CalcFC 或 Tight)，再做频率计算", []),
    (r"SCF.*(not converge|未\s*收敛)|convergence failure", "SCF 没有收敛",
     "换初始猜测或用 SCF=(XQC,MaxCycle=512)；离子态可先从中性波函数读入", []),
    (r"MemoryError|Unable to allocate|内存\s*不足", "内存不够",
     "减小团簇半径、超胞或帧数，或关闭其它程序后再试", []),
    (r"UnicodeDecodeError|codec can.t decode", "文件编码无法识别",
     "用文本编辑器把文件另存为 UTF-8 编码 (Windows 记事本：另存为 → 编码 UTF-8)", []),
    (r"Permission denied|PermissionError|拒绝访问|没有\s*写入权限", "没有写入权限",
     "换一个可写的输出文件夹 (如“文档”下的文件夹)，或关闭正在占用该文件的程序 (如 Excel)", [("settings",)]),
    (r"No such file|FileNotFoundError|(文件|文件夹|路径)\s*不存在|找不到文件|cannot find|does not exist", "文件不存在",
     "检查路径是否拼写正确、文件是否已移动；相对路径相对于输出文件夹", [("folder",)]),
    (r"no frame in common|没有\s*共同的帧", "位点能与转移积分来自不同的轨迹",
     "_sites.csv 与 _pairs.csv 要来自同一条 MD 轨迹 (用薄膜一键批处理一次生成两者)", []),
    (r"not periodic along", "所选方向不是薄膜的周期方向",
     "把电场方向 (--direction) 改为 x 或 y (薄膜法向 z 通常不周期)", [("flag", "--direction")]),
    (r"anisotropic displacement parameters (\(|in the CIF)|没有\s*各向异性位移", "CIF 中没有各向异性位移参数 (U_ij)",
     "换用含各向异性位移参数的单晶 CIF (单晶衍射数据库中的原始结构)，或改用 ceds / hopping 由分子动力学求动态无序", []),
    (r"(mapping|叠合)\s*RMSD", "分子叠合偏差过大 (柔性分子或原子顺序不同)",
     "柔性分子：在 --fit-atoms 填刚性核心的原子编号 (如 1-24)，或放宽 --max-rmsd", [("flag", "--fit-atoms"),
                                                                              ("flag", "--max-rmsd")]),
    (r"atom(s)? (count|number)|原子数\s*.*不(同|一致)|组成.*不同|atom order", "原子数目或顺序不一致",
     "几个文件要来自同一个分子、同一原子顺序 (用同一个输入文件生成各步计算)", []),
    (r"UFF\s*参数", "力场缺少该元素的参数", "改用 xtb 或 DFT 优化，或去掉该元素", []),
]

FLAG = re.compile(r"(?<![\w-])(--[a-z][a-z0-9-]*)")
REQUIRED = re.compile(r"(?:the following arguments are required|以下参数是\s*必需的|缺少必填参数|missing required argument)"
                      r"[:：]\s*(.+)", re.I)
INVALID = re.compile(r"argument (--[a-z][a-z0-9-]*)(?:/-\w)?: (?:invalid|expected|ambiguous)[^\n]*", re.I)
NEEDS = re.compile(r"(?:needs? (--[a-z][a-z0-9-]*)|需要\s(--[a-z][a-z0-9-]*)|give (--[a-z][a-z0-9-]*)|"
                   r"给出\s(--[a-z][a-z0-9-]*))", re.I)
PAGE = re.compile(r"[“「\"]([^”」\"]{2,24})[”」\"]\s*页")


def diagnose(text, pages=()):
    """[{why, todo, actions}] for an error message or the output of a failed command; best first, no duplicates."""
    text = str(text or "")
    out = []
    req = REQUIRED.search(text)
    if req:
        flags = FLAG.findall(req.group(1)) or [x.strip() for x in req.group(1).split(",") if x.strip()]
        out.append({"why": "缺少必填参数", "todo": "填写标“*”的参数：" + "、".join(flags),
                    "actions": [("flag", f) for f in flags if f.startswith("--")]})
    bad = list(dict.fromkeys(INVALID.findall(text)))
    if bad:
        out.append({"why": "参数取值不对", "todo": "检查 " + "、".join(bad) + " 的格式 (数字、单位、可选值见提示)",
                    "actions": [("flag", f) for f in bad]})
    need = [next(g for g in m.groups() if g) for m in NEEDS.finditer(text)]
    if need:
        out.append({"why": "这个选项需要另一个参数", "todo": "填写 " + "、".join(dict.fromkeys(need)),
                    "actions": [("flag", f) for f in dict.fromkeys(need)]})
    named = [p for p in dict.fromkeys(PAGE.findall(text)) if p in set(pages)]
    if named:
        out.append({"why": "需要先在另一个页面完成前一步", "todo": "打开 " + "、".join(f"“{p}”" for p in named) + " 页完成后再回来",
                    "actions": [("page", p) for p in named]})
    for pat, why, todo, actions in RULES:
        m = re.search(pat, text, re.I)
        if not m:
            continue
        acts = list(actions)
        if why == "缺少 Python 模块":
            mod = m.group(1).split(".")[0]
            pkg = {"sklearn": "scikit-learn", "skimage": "scikit-image", "PIL": "pillow", "yaml": "pyyaml",
                   "rdkit": "rdkit", "scm": "plams"}.get(mod, mod)
            todo = f"{todo}：pip install {pkg}"
            acts = [("pip", pkg)]
        out.append({"why": why, "todo": todo, "actions": acts})
    seen, uniq = set(), []
    for h in out:
        if h["why"] not in seen:
            seen.add(h["why"])
            uniq.append(h)
    return uniq


def summary(helps):
    """Plain text of the advice (for message boxes and the log)."""
    return "\n".join(f"• {h['why']}：{h['todo']}" for h in helps)
