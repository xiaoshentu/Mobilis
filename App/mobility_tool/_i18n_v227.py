"""Texts of v2.17–v2.26 that had no translation (v2.27.0): workbench, material database, 3D transport, sampling,
film design and experiment database. BILINGUAL holds messages written as 'English / 中文' or '中文 / English'."""
import re

from ._i18n_v228 import BILINGUAL_V228, EN_ZH_V228, ZH_EN_V228

ZH_EN_V227 = {
 "    仅检查样本内精度，未证明总体代表性：标准误差 ≤ ":
  "    Only the precision within the sample was checked, not that it represents the population: standard error ≤ ",
 " meV\n全网周期秩 ":
  " meV\nPeriodic rank of the full network ",
 " 个分子；建议在独立目录按分子随机验证；估计只反映抽样精度":
  " molecules; verify with a random choice of molecules in a separate folder; the estimate reflects sampling precision only",
 " 个探针，随机迹张量标准误 ":
  " probes, standard error of the random-trace tensor ",
 " 个构象的 Gaussian 单点 (":
  " Gaussian single points for conformers (",
 " 个样本\n":
  " samples\n",
 " 位点，":
  " sites, ",
 " 条记录，打开时重新校验":
  " records. Verified when opened.",
 " 条键，排除权重 ":
  " bonds, excluded weight ",
 " 组，错误 ":
  " rows, errors ",
 " 项。":
  ".",
 "02   核心参数":
  "02   Parameters",
 "EHT 耦合校准":
  "EHT scale",
 "三维":
  "3D",
 "三维全网":
  "Full 3D network",
 "三维周期输运":
  "Periodic 3D transport",
 "三维尺寸扫描":
  "3D size scan",
 "三维尺寸收敛与外推（独立文件）":
  "3D size convergence and extrapolation (separate files)",
 "三维尺寸收敛扫描":
  "3D size convergence scan",
 "三维模式需要带有符号耦合的完整晶体，请选择结构页晶体":
  "The 3D modes need a complete crystal with signed couplings. Choose the crystal of the structure page.",
 "三维输运网络":
  "3D network",
 "专业模式":
  "Expert mode",
 "二维对照":
  "Compare with 2D",
 "仅使用可信共享目录。所有节点安装相同版本。每个接收进程同时处理一个项目。":
  "Use a trusted shared folder and matching releases. One project per agent.",
 "仅图示":
  "Visual",
 "仅归档已保存的运行。请使用本机磁盘。":
  "Archive saved runs on a local disk.",
 "体检":
  "Check",
 "体检未通过":
  "Check failed",
 "体检通过":
  "Check passed",
 "使用含轨道系数的 fchk / fch。精绘与三维图共用等值，前者细化网格。":
  "Use an fchk / fch with MO coefficients. Print output refines the grid.",
 "使用文件中的网络，双载流子，自动尺寸，4 种子 × 4 构型。静态 CIF 使用 300 K、相对无序 0.30，MD 使用文件温度及涨落。ℏ/τ = 5 meV。本次不读取上方单次计算参数。":
  "Uses the networks in the file, both carriers, automatic sizes, 4 seeds × 4 realizations. A static CIF uses 300 K and relative disorder 0.30, MD uses the temperature and fluctuations of the file. ℏ/τ = 5 meV. The parameters of the single run above are not used.",
 "保存三维结果（取消可跳过）":
  "Save the 3D result (Cancel to skip)",
 "保存快照":
  "Save snapshot",
 "保存报告和缓存，选择原目录可续算":
  "Folder for report and cache; choose the same folder to resume",
 "停用":
  "Off",
 "全晶体输运网络审计":
  "Transport network audit of whole crystals",
 "全部重算":
  "Fresh run",
 "共享目录":
  "Shared folder",
 "分布多极 (可选，multipole punch)":
  "Distributed multipoles (optional, multipole punch)",
 "初筛":
  "Screen",
 "前线轨道与制图":
  "Orbital figures",
 "单图宽 / px":
  "Panel width / px",
 "单组分周期薄膜。选择与末尾帧完全对应、帧号从 0 开始的近邻表。":
  "Single-species periodic film. Match the last frames with zero-based pair indices.",
 "参数与来源":
  "Parameters and provenance",
 "参数与环境差异":
  "Parameter and environment differences",
 "参数来源（文献、文件或假设）":
  "Sources / assumptions",
 "双击核验记录。按 Ctrl 选择两条记录比较参数。":
  "Double-click to verify. Select two with Ctrl to compare.",
 "可用磁盘":
  "Free disk",
 "启动本机接收":
  "Start worker",
 "周期三维输运":
  "Periodic 3D transport",
 "周期键 ":
  "Periodic bonds ",
 "图宽 / cm":
  "Width / cm",
 "填写两种载流子的重组能。初筛不含声子，KMC 使用跳跃模型。可先停用 KMC。":
  "Enter both λ values. Screening omits phonons. Disable KMC to review first.",
 "外部程序":
  "external program",
 "外重组能":
  "Outer λ",
 "多帧 GRO":
  "GRO trajectory",
 "多机队列":
  "Server queue",
 "多面板制图":
  "Compose figures",
 "存档完整性通过。尚未验证实验一致性。":
  "Archive verified. Experimental agreement not established.",
 "完成当前任务后退出":
  "Drain worker",
 "尺寸扫描完成 ":
  "Size scan finished: ",
 "层内 μ₁ 相对全网 ":
  "Layer μ₁ against the full network ",
 "层内对照":
  "Layer for comparison",
 "展开高级参数":
  "Advanced settings",
 "工作流   ·   拖动节点调整位置，按横向顺序运行。双击启用或停用。":
  "Workflow   ·   Drag left to right to order. Double-click to toggle.",
 "已保存":
  "Saved",
 "已收回":
  "Released",
 "已核验复用":
  "Reused",
 "并五苯教学参数，非测量值。点击运行，完成后在运行与结果中双击三维输运网络。":
  "Pentacene with illustrative parameters. Run and double-click 3D network under Runs.",
 "归档当前项目":
  "Archive project",
 "待核实":
  "to be verified",
 "恢复到新项目":
  "Restore project",
 "所需空闲 GiB":
  "Min GiB",
 "打开「运行与结果」查看各步骤。":
  "Open Runs and results for stage files.",
 "批次与步骤":
  "Run / stage",
 "批量审计 CIF 输运网络":
  "Audit transport networks of many CIF files",
 "把计算进程已经消失的任务退回等待队列，已完成的步骤会保留。仍在运行的任务不受影响。继续？":
  "Return jobs whose worker is gone to the waiting list? Finished stages are kept, running jobs are not touched.",
 "排版列数":
  "Columns",
 "接触截断 / Å":
  "Cutoff / Å",
 "提交当前项目":
  "Queue project",
 "收回掉线任务":
  "Release lost jobs",
 "教学假设，非测量值":
  "Illustrative assumptions",
 "新建":
  "New",
 "新建项目后选择输入，先运行体检。复用按参数和文件内容判断。":
  "Create a project, choose inputs and check before running.",
 "无序机制与分子设计":
  "Disorder mechanism and molecular design",
 "晶体示例":
  "Example",
 "晶体输运":
  "Crystal transport",
 "暂停":
  "Paused",
 "最少能量帧":
  "Min. energy frames",
 "有限簇，无周期贯通路径。":
  "Finite cluster, no periodic path.",
 "未知":
  "unknown",
 "末尾帧数":
  "Last frames",
 "本步后暂停":
  "Pause after step",
 "机制初筛":
  "Screening",
 "材料":
  "Material",
 "材料 / 任务 / 日期":
  "Material / goal / date",
 "材料库与可信度":
  "Materials & evidence",
 "材料编号（归档本项目全部历史，请区分晶型）":
  "Material ID for all runs. Distinguish polymorphs.",
 "查看结果":
  "View result",
 "核验 / 对比":
  "Verify / compare",
 "核验或操作失败\n":
  "Operation failed\n",
 "检索":
  "Search",
 "正在保存输入快照…":
  "Saving inputs…",
 "正在处理，请稍候…":
  "Working…",
 "此目录中的待处理项目会自动计算。确认是可信共享目录并启动？":
  "Process jobs in this trusted shared folder automatically?",
 "残基名称":
  "Residue name",
 "每个项目对应一个研究目标，切换前请新建。":
  "Create a new project to switch goals.",
 "气相与嵌入电离能任务":
  "Gas-phase and embedded IP jobs",
 "没有运行记录":
  "No runs",
 "流程":
  "Goal",
 "独立分析 · 选择 CIF、输入网络 JSON 或清单 CSV":
  "Separate analysis · choose a CIF, network JSON or manifest CSV",
 "独立扫描":
  "Separate scan",
 "研究目标":
  "Study",
 "稀疏三维":
  "Sparse 3D",
 "稀疏三维，":
  "Sparse 3D, ",
 "等待":
  "Pending",
 "网格 / Å":
  "Spacing / Å",
 "网络审计完成，成功 ":
  "Network audit finished, succeeded ",
 "自动三维":
  "Auto 3D",
 "自动为原二维模式。自动三维在 1500 位点以上使用稀疏法。L=0 自动定尺寸。":
  "Auto is the 2D mode as before. Auto 3D uses the sparse engine above 1500 sites. L=0 sets the size automatically.",
 "自适应":
  "Adaptive",
 "节点":
  "Nodes",
 "薄膜外重组能":
  "Film λ out",
 "论文排版":
  "Figure layout",
 "评价":
  "Review",
 "请从完整发行包打开示例":
  "Open the example from the full distribution",
 "请先新建或打开项目":
  "Create or open a project first",
 "请打开已保存的项目":
  "Open a saved project",
 "请打开新项目重新运行\n":
  "Open the new project and run\n",
 "请选择一条或两条记录":
  "Select one or two records",
 "请选择一条记录":
  "Select one record",
 "请选择共享目录":
  "Select shared directory",
 "轨迹数":
  "Walkers",
 "轨道精绘":
  "Orbital PNG",
 "输运网络审计":
  "Transport network audit",
 "运行 / 续算":
  "Run / resume",
 "运行时间":
  "Run",
 "近邻表 CSV":
  "Pairs CSV",
 "进程上限 / 最少核数":
  "Capacity / min cores",
 "进程数":
  "Workers",
 "选择 CIF 文件夹（含子目录）":
  "Choose the folder with CIF files (subfolders included)",
 "选择审计报告保存位置":
  "Choose where to save the audit report",
 "选择材料库":
  "Select database",
 "选择示例工作目录":
  "Example parent folder",
 "选择项目的上级目录":
  "Select parent directory",
 "配对电离能归档":
  "Paired IP archive",
 "重排":
  "Reset layout",
 "需复核":
  "Review",
 "，保留 ":
  ", kept ",
 "，候选层 ":
  ", layer ",
 "，半峰值子网 ":
  ", half-peak subnetwork ",
 "，重标记 ":
  ", relabelled ",
}

EN_ZH_V227 = {
 " incomplete or invalid pairs. No mixed network written.":
  " 对不完整或无效。未写出混合网络。",
 "--exclude needs --sampling random or stratified":
  "--exclude 需要 --sampling random 或 stratified",
 "--full-dft requires fresh Gaussian --export-dimers without preselection, calibration or pi selection":
  "--full-dft 只能用于新导出的 Gaussian --export-dimers，不能与预选、校准或 π 轨道选择合用",
 "--outer-auto requires --lam and excludes --lambda-json and --lam-out":
  "--outer-auto 需要 --lam，且不能与 --lambda-json 和 --lam-out 合用",
 "--sample-holes requires probability sampling":
  "--sample-holes 只能用于概率抽样",
 "10.0000 is reserved for demonstrations":
  "10.0000 只用于演示",
 ": different physical protocols; split the scan":
  "：物理设置不同，请分开扫描",
 "A common outer lambda requires a neat film":
  "统一的外重组能只适用于单组分薄膜",
 "At least three frames required":
  "至少需要三帧",
 "Audit molecule selection against matched MD frames":
  "对照相同 MD 帧检查分子抽样是否有代表性",
 "CIF atom cutoff in angstrom":
  "CIF 原子距离截断 / Å",
 "CIF file or directory, manifest CSV or networks.json":
  "CIF 文件或文件夹、清单 CSV 或 networks.json",
 "CIF minimum-atom distance cutoff in angstrom":
  "按原子最短距离判断近邻的截断 / Å",
 "CIF, directory, manifest or signed network JSON":
  "CIF、文件夹、清单或带签名的网络 JSON",
 "CIF, folder, history CSV manifest or signed inputs.json":
  "CIF、文件夹、历史清单 CSV 或带签名的 inputs.json",
 "Check orbital isovalue and grid spacing":
  "请检查轨道等值和网格间距",
 "Check outer energy scale before use":
  "使用前请核对外重组能的数值",
 "Check queue and resources":
  "检查队列与资源",
 "Choose a dedicated project folder":
  "请选择专用的项目文件夹",
 "Collect all projected Gaussian dimers from a sealed full export":
  "由封存的完整导出收集全部 Gaussian 投影二聚体",
 "Compare frozen predictions with matched experimental observations":
  "把冻结的预测与条件匹配的实验值比较",
 "DOI and precise data location required":
  "需要 DOI 和数据的准确位置",
 "Deduplicate and check existing G405-v1 reports":
  "对已有的 G405-v1 报告去重并检查",
 "Duplicate frame/site or changing molecular identity":
  "帧或位点重复，或分子种类前后不一致",
 "Duplicate sites or missing input fingerprints. Recompute film-network with 2.21.3":
  "位点重复或缺少输入指纹。请用 2.21.3 重新计算 film-network",
 "Dynamic disorder and low-energy site persistence in a molecular trajectory":
  "分子轨迹中的动态无序与低能位点的持续时间",
 "Estimate a width from a sealed probability sample":
  "由封存的概率样本估计展宽",
 "Ewald split parameter in inverse Angstrom":
  "Ewald 分割参数 / Å⁻¹",
 "Expected distinct lattice axes from 0, 1, 2":
  "晶轴只能取 0、1、2 且不能重复",
 "Expected three integer lattice coordinates":
  "晶格坐标需要三个整数",
 "Factorial hole transport, IP statistics and morphology size checks":
  "空穴输运的四组对照、电离能统计和形貌尺寸检查",
 "Frame, molecule or species mismatch in pairs":
  "近邻表中的帧、分子或种类不匹配",
 "Freeze a scaffold-separated mobility prediction plan before evaluation":
  "在评价之前冻结按骨架划分的迁移率预测方案",
 "Full 3D TLT finite-size and extrapolation diagnostics":
  "完整三维 TLT 的有限尺寸与外推诊断",
 "GDM sensitivity requires one species":
  "GDM 敏感性分析只能用一种分子",
 "HOMO rank strata for stratified sampling":
  "分层抽样时按 HOMO 高低分成的层数",
 "Invalid carrier or spin":
  "载流子或自旋无效",
 "Invalid outer energy scale. Verify energies before transport.":
  "外重组能数值无效。计算输运前请核对能量。",
 "Isovalue exceeds orbital amplitude. Try a smaller value.":
  "等值超过轨道振幅，请减小数值。",
 "Join two normalized CSV files on explicit keys":
  "按指定键合并两个规范化的 CSV 文件",
 "K, default 300 for CIF, fixed at source T for CEDS_MD":
  "K，CIF 默认 300，CEDS_MD 固定为来源温度",
 "Matched red/blue HOMO and LUMO plates, PNG only, fixed 600 dpi. Uses iso, spacing, width, transparent and spin.":
  "配套的红蓝 HOMO 与 LUMO 图版，只输出 PNG，固定 600 dpi。使用 iso、spacing、width、transparent 和 spin 的设置。",
 "Need strictly increasing network sizes":
  "网络尺寸必须严格递增",
 "Need unique morphology directories and one distinct MD seed per directory":
  "形貌文件夹不能重复，且每个文件夹对应一个不同的 MD 种子",
 "Network must be inside the morphology folder":
  "网络文件必须在形貌文件夹内",
 "Non-finite transfer integral":
  "转移积分为非有限值",
 "Non-periodic edge: a lattice translation is required":
  "该键没有周期性：需要一个晶格平移",
 "Occupied and vacant orbitals required":
  "需要占据轨道和空轨道",
 "Open the example from the full distribution":
  "请从完整发行包打开示例",
 "Outer energy file lacks requested carrier":
  "外重组能文件中没有所选载流子",
 "Periodic layer audit of CIF files, CEDS history or exported graphs":
  "对 CIF 文件、CEDS 历史记录或导出网络做周期选层审计",
 "Periodic network dimension and matched 3D vs layer TLT":
  "周期网络维度，以及三维与层内 TLT 的配对比较",
 "Precision does not establish representativeness. Check sampling flags before interpreting the width.":
  "误差小不代表样本有代表性。解释展宽之前请先查看抽样标记。",
 "Ranked calibration includes extremes. Do not infer population width from its spread.":
  "按大小挑选的校准样本含极端值，不能用它的离散程度推断总体展宽。",
 "Read matched gas and embedded IP. Pass --g16 to execute missing input jobs.":
  "读取成对的气相与嵌入电离能。加 --g16 可运行缺少的作业。",
 "Rotate to landscape or reduce export width":
  "请转为横向排版或减小导出宽度",
 "SQLite with pairs and Jeff2h or Jeff2e":
  "含 pairs 表及 Jeff2h 或 Jeff2e 的 SQLite 文件",
 "Sample an MD trajectory and prepare four vertical-IP jobs per conformer":
  "从 MD 轨迹抽样，为每个构象准备四个垂直电离能作业",
 "Sites and contacts must cover identical frames":
  "位点与接触必须覆盖相同的帧",
 "Spatial disorder and tail transport controls on one orthorhombic bulk graph":
  "同一正交体相网络上的空间无序与能量尾部输运对照",
 "Studio panel width in pixels":
  "图版中每幅图的宽度 / 像素",
 "Tolerance must be between 0 and 1":
  "容差必须在 0 和 1 之间",
 "absolute field tolerance in V/cm":
  "电场的绝对容差 / V/cm",
 "absolute temperature tolerance in K":
  "温度的绝对容差 / K",
 "absolute thickness tolerance in nm":
  "厚度的绝对容差 / nm",
 "all three independent bulk image directions required":
  "需要三个相互独立的体相镜像方向",
 "ambiguous or duplicate image: ":
  "镜像有歧义或重复：",
 "at least two molecules and two common frames required":
  "至少需要两个分子和两个共同帧",
 "auto selects sparse above 1500 sites, dense otherwise":
  "auto 在 1500 个位点以上用稀疏法，否则用稠密法",
 "average energies by molecule or use graph frame":
  "按分子平均能量，或使用网络所在帧的能量",
 "axis permutation changed rank":
  "轴排列改变了周期秩",
 "bad CSV width at line ":
  "CSV 列数不对，行号",
 "bond vector does not match cell":
  "键矢量与晶胞不匹配",
 "carrier energy convention":
  "载流子能量的符号约定",
 "cells per axis, min 3, default near 512 total sites":
  "每个轴的晶胞数，至少 3，默认总位点数约 512",
 "check CIF, cutoff and group G":
  "请检查 CIF、截断和组 G",
 "check archive format, draws and seed":
  "请检查存档格式、抽样次数和种子",
 "check carrier, tolerance, realizations and workers":
  "请检查载流子、容差、样本数和进程数",
 "check temperature, energy, disorder, count and seed":
  "请检查温度、能量、无序、样本数和种子",
 "check workers and g16.exe path":
  "请检查进程数和 g16.exe 路径",
 "choose a new directory for --full-dft":
  "--full-dft 请选择新的文件夹",
 "choose a new output directory to preserve existing audit files":
  "请选择新的输出文件夹，以免覆盖已有审计文件",
 "choose a positive bin width giving 2 to 10000 bins in half a box":
  "请选择大于 0 的区间宽度，使半个盒子内有 2 到 10000 个区间",
 "choose a positive history temperature":
  "历史温度必须大于 0",
 "comma-separated distinct seeds":
  "用逗号分隔的不同种子",
 "conf_model must be map or gauss":
  "conf_model 只能是 map 或 gauss",
 "conformers.csv with res,mol,frame":
  "含 res、mol、frame 列的 conformers.csv",
 "constant energies have undefined spatial correlation":
  "能量全部相同，空间相关没有定义",
 "cores per job":
  "每个作业的核数",
 "coupling frames do not match":
  "耦合的帧不匹配",
 "cutoff must be positive":
  "截断必须大于 0",
 "declare both development and holdout":
  "开发集和留出集都必须声明",
 "dimensionless propagation cutoff, 10 to 32":
  "无量纲传播截断，10 到 32",
 "directory generated by film-couplings --full-dft":
  "film-couplings --full-dft 生成的文件夹",
 "disconnected or no resolvable in-plane transport":
  "网络不连通，或面内输运无法分辨",
 "disorder samples per seed":
  "每个种子的无序样本数",
 "duplicate edge or on-site term":
  "键重复或含同位点项",
 "duplicate frame and molecule":
  "帧和分子重复",
 "duplicate or incomplete site grid, or fewer than four sites":
  "位点表重复或不完整，或少于四个位点",
 "duplicate or invalid carrier":
  "载流子重复或无效",
 "duplicate or missing site records":
  "位点记录重复或缺失",
 "duplicate or reversed image":
  "镜像重复或反向重复",
 "duplicate site or pair file; independent morphologies required":
  "位点或近邻文件重复，需要彼此独立的形貌",
 "duplicate source and conditions: ":
  "来源与条件重复：",
 "duplicate/reverse pair, species mismatch or nonfinite coupling":
  "近邻对重复或反向重复、分子种类不符，或耦合非有限值",
 "each stratum needs >=2 distinct observations and valid population size":
  "每层需要至少 2 个不同的观测值和有效的总体数",
 "embedding radius in Angstrom":
  "嵌入半径 / Å",
 "empty database or mixed demonstration and literature data":
  "数据库为空，或混有演示数据与文献数据",
 "empty or duplicate ":
  "为空或重复：",
 "empty or duplicate key: ":
  "键为空或重复：",
 "empty, mixed or duplicated conformers":
  "构象为空、混杂或重复",
 "expected a CIF directory, CIF, CSV manifest or network JSON":
  "需要 CIF 文件夹、CIF 文件、清单 CSV 或网络 JSON",
 "expected mlj or marcus":
  "只能是 mlj 或 marcus",
 "expected one static shift per molecule":
  "每个分子只能有一个静态位移",
 "explicit fitted neutral charges required for embedding":
  "嵌入需要明确给出拟合的中性电荷",
 "export every enumerated Gaussian pair to a new directory and seal inputs":
  "把列出的全部 Gaussian 二聚体导出到新文件夹，并封存输入",
 "fchk method or basis differs from plan: ":
  "fchk 的方法或基组与计划不同：",
 "film-couplings CSV from the same structure":
  "同一结构的 film-couplings CSV",
 "finite component without periodic transport":
  "有限分量，没有周期输运",
 "fixed graph and position frame":
  "固定网络和位置的帧",
 "frames per molecule":
  "每个分子的帧数",
 "frontier window exceeds orbital space":
  "前线轨道窗口超出轨道空间",
 "identical point and multipole inputs":
  "点电荷与多极矩的输入相同",
 "image displacement tolerance in Angstrom":
  "镜像位移的容差 / Å",
 "incompatible species or molecule index":
  "分子种类或编号不相容",
 "incomplete batch, check errors.csv":
  "批次未全部完成，请查看 errors.csv",
 "incomplete conformers; see paired.csv":
  "构象未全部完成，见 paired.csv",
 "incomplete prediction conditions: ":
  "预测条件不完整：",
 "incomplete sample: finish all selected pairs before estimating":
  "样本不完整：请先完成全部选中的作业再估计",
 "incomplete scan, see report.html":
  "扫描未全部完成，见 report.html",
 "inconsistent fchk levels":
  "fchk 的计算级别不一致",
 "inconsistent frame, nonorthogonal cell or invalid hop vectors":
  "帧不一致、盒子非正交，或跃迁矢量无效",
 "inconsistent image shifts around a cycle":
  "环路上的镜像位移不一致",
 "inconsistent projected norms":
  "投影模长不一致",
 "inelastic energy in meV":
  "非弹性能量 / meV",
 "insufficient effective thermal samples":
  "有效热采样不足",
 "interval must bracket prediction":
  "区间必须包含预测值",
 "invalid alpha or delta_q":
  "alpha 或 delta_q 无效",
 "invalid audit settings":
  "审计设置无效",
 "invalid box or Ewald settings":
  "盒子或 Ewald 设置无效",
 "invalid carrier or mode":
  "载流子或分析方式无效",
 "invalid cutoff, loss threshold, trials or replay parameters":
  "截断、权重阈值、测试次数或复算参数无效",
 "invalid extraction type":
  "数据提取方式无效",
 "invalid job directory":
  "作业文件夹无效",
 "invalid measurement or condition: ":
  "测量值或条件无效：",
 "invalid mobility reference":
  "迁移率参考值无效",
 "invalid mobility tensor":
  "迁移率张量无效",
 "invalid network metadata":
  "网络信息无效",
 "invalid neutral charges":
  "中性电荷无效",
 "invalid or absent bond disorder":
  "键无序缺失或无效",
 "invalid or altered freeze archive":
  "冻结存档无效或被改动",
 "invalid or duplicate molecule/frame":
  "分子或帧无效或重复",
 "invalid orbital count":
  "轨道数无效",
 "invalid physical parameters":
  "物理参数无效",
 "invalid projected overlap":
  "投影重叠无效",
 "invalid reference cell":
  "参考晶胞无效",
 "invalid relative disorder":
  "相对无序无效",
 "invalid shape or nonfinite embedding data":
  "嵌入数据的维度不对或含非有限值",
 "invalid source metadata":
  "来源信息无效",
 "invalid spectral width":
  "谱宽无效",
 "invalid thermal statistics":
  "热涨落统计量无效",
 "invalid transport solution":
  "输运解无效",
 "legacy EHT graph lacks site phase metadata; reload the CIF":
  "旧的 EHT 网络缺少位点相位信息，请重新读取 CIF",
 "linearly dependent frontier orbitals":
  "前线轨道线性相关",
 "lower-tail fraction before ties":
  "低能尾部的比例（并列值处理前）",
 "manifest entry must be a file below its directory":
  "清单中的条目必须是清单所在文件夹内的文件",
 "manifest requires cif,md_csv,T_K":
  "清单需要 cif,md_csv,T_K 三列",
 "material bootstrap draws from 100 to 50000":
  "按材料自助抽样的次数，100 到 50000",
 "max lag must be 1 through number of frames minus one":
  "最大间隔必须在 1 到帧数减一之间",
 "maximum lag in frames, default min(100, frames minus one)":
  "最大间隔（帧），默认取 100 与帧数减一中的较小值",
 "maximum relative residual":
  "最大相对残差",
 "maximum solver iterations":
  "求解器最大迭代次数",
 "memory per job":
  "每个作业的内存",
 "merged pairs or nonfinite network":
  "近邻对合并后有重复，或网络含非有限值",
 "minimum free memory in GiB for enqueue":
  "入队要求的最少空闲内存 / GiB",
 "missing bonds or invalid Cartesian displacement":
  "缺少键，或笛卡尔位移无效",
 "missing or mismatched reverse bond":
  "反向键缺失或不匹配",
 "missing or nonfinite energy":
  "能量缺失或非有限值",
 "missing pairs table":
  "缺少 pairs 表",
 "missing temperature or carrier":
  "缺少温度或载流子",
 "mixed molecular species require a supplied graph":
  "含多种分子时必须提供现成的网络",
 "mobilities must be positive and finite":
  "迁移率必须为有限正数",
 "molecule overlap across history files":
  "不同历史文件中的分子有重叠",
 "need a complete common frame grid for at least two molecules":
  "至少两个分子需要有完整的共同帧",
 "need at least three consecutive frames":
  "至少需要三个连续帧",
 "need at least two finite symmetric block tensors":
  "至少需要两个有限的对称分块张量",
 "need at least two matching frames":
  "至少需要两个匹配的帧",
 "need at least two sampled molecules per stratum":
  "每层至少需要抽到两个分子",
 "need data and 0 < tolerance < 1":
  "需要数据，且容差在 0 和 1 之间",
 "need exactly one .out or .log per state":
  "每个电荷态需要且只能有一个 .out 或 .log",
 "need exactly one mobility reference at this temperature":
  "该温度下需要且只能有一个迁移率参考值",
 "need frame, mol, res and ":
  "需要 frame、mol、res 列和 ",
 "need heavy atoms":
  "需要重原子",
 "need single-species sites including requested frame":
  "需要单组分位点表，且包含所选帧",
 "neutral periodic embedding JSON":
  "中性周期嵌入 JSON",
 "new input folder":
  "新的输入文件夹",
 "new report directory":
  "新的报告文件夹",
 "no common enabled pairs: verify ID offsets, displacement convention and units":
  "没有共同的有效近邻对：请核对编号偏移、位移约定和单位",
 "no embedding charges inside radius":
  "半径内没有嵌入电荷",
 "no input networks found":
  "没有找到输入网络",
 "no matching species in history":
  "历史记录中没有匹配的分子种类",
 "no neighbours at this cutoff":
  "该截断内没有近邻",
 "no nonzero coupling or fluctuation":
  "没有非零的耦合或涨落",
 "no pairs for requested frame":
  "所选帧没有近邻对",
 "no site pairs inside half box":
  "半个盒子内没有位点对",
 "non-finite coupling or invalid disorder":
  "耦合为非有限值，或无序无效",
 "number of draws":
  "抽样次数",
 "number of molecules sampled without replacement":
  "无放回抽取的分子数",
 "numeric fields in common units":
  "单位相同的数值列",
 "one residue name":
  "一个残基名",
 "one species, >=2 molecules and frames, positive radius and cores required":
  "需要一种分子、至少 2 个分子和 2 帧，半径和核数大于 0",
 "optional g16.exe path for missing jobs":
  "运行缺少的作业时使用的 g16.exe 路径，可不填",
 "optional model file":
  "可选的模型文件",
 "ordered radii in Angstrom":
  "依次增大的半径 / Å",
 "ordered stage IDs separated by commas":
  "依次执行的步骤编号，用逗号分隔",
 "paired energy to analyze":
  "要分析的成对能量",
 "pairs. EHT output remains a baseline. Use film-dft-read after all jobs finish.":
  "对。EHT 结果只作基线。全部作业完成后运行 film-dft-read。",
 "partial audit: see errors.csv":
  "审计未全部完成，见 errors.csv",
 "per seed and size":
  "每个种子和尺寸",
 "periodic atom collision":
  "周期镜像中有原子重叠",
 "periodic bonds alias in this supercell; increase --size":
  "该超胞中周期键发生混叠，请增大 --size",
 "periodic image invariance failure":
  "周期镜像不变性检查失败",
 "periodic image tests per carrier":
  "每种载流子的周期镜像测试次数",
 "permanent cell must be neutral to 1e-6 e":
  "永久电荷的总和必须为零（误差小于 1e-6 e）",
 "permutations per control":
  "每组对照的置换次数",
 "place inputs below manifest folder":
  "输入文件要放在清单所在文件夹内",
 "plan one species at a time using random or stratified":
  "用 random 或 stratified 时每次只安排一种分子",
 "positive couplings must form one connected 3D spanning network":
  "正耦合必须构成一个连通的三维贯通网络",
 "positive sampling target required":
  "抽样数必须大于 0",
 "positive temperature and lambda, 0<q<0.5, 20..10000 draws and nonnegative seed required":
  "温度和重组能需大于 0，0<q<0.5，抽样 20..10000 次，种子不能为负",
 "positive threshold required":
  "阈值必须大于 0",
 "predictions must cover exactly the holdout materials":
  "预测必须正好覆盖全部留出材料",
 "prior conformers.csv, exclude entire molecules":
  "以前的 conformers.csv，其中的分子整体排除",
 "probability sample export":
  "概率抽样的导出文件夹",
 "probability samples require fixed MD geometries":
  "概率抽样要求使用固定的 MD 构型",
 "probability sampling requires a separate new --export directory":
  "概率抽样需要单独的新 --export 文件夹",
 "protected sample: use sampling-read, not calibration or extension":
  "该样本受保护：请用 sampling-read，不能用于校准或扩充",
 "proxy column in eV":
  "代理量所在列（eV）",
 "quadrupoles must be symmetric and traceless":
  "四极矩必须对称且无迹",
 "quantile must be in (0, 0.5) and spacing must be positive":
  "分位数必须在 (0, 0.5) 内，帧间隔必须大于 0",
 "radial shell width in Angstrom":
  "径向壳层宽度 / Å",
 "random trace probes per realization":
  "每个样本的随机迹探针数",
 "ranked for calibration, probability samples for sampling-read":
  "ranked 用于校准，概率抽样用于 sampling-read",
 "rate overflow or underflow":
  "速率上溢或下溢",
 "read a scalar contrast table":
  "读取数值对照表",
 "reference CSV with matched units":
  "单位一致的参考 CSV",
 "reference displacement unit":
  "参考位移的单位",
 "relative EHT bond disorder, MD uses exported widths":
  "EHT 键的相对无序，MD 使用导出的展宽",
 "relative bond fluctuation":
  "键的相对涨落",
 "relative size tolerance":
  "相对尺寸容差",
 "relative tolerance, default .05":
  "相对容差，默认 .05",
 "requested molecule or frame count outside eligible range (minimum 2)":
  "要求的分子数或帧数超出可用范围（至少 2）",
 "require CEDS_MD statistics, positive energy and sample count":
  "需要 CEDS_MD 统计量、正的能量和样本数",
 "require positive thermal scales, >=2 probes, 10<=tail<=32, basis N<=128":
  "需要正的热能尺度、至少 2 个探针、10<=tail<=32、基组 N<=128",
 "residue or coordinate mismatch":
  "残基或坐标不匹配",
 "residue=batch folder with fitted charges":
  "残基名=含拟合电荷的计算文件夹",
 "reuse the same folder to resume cached blocks":
  "使用同一文件夹可接着已缓存的部分续算",
 "review threshold for excluded fraction of J squared":
  "触发复核的 J² 排除比例阈值",
 "sampling manifest changed: ":
  "抽样清单已改变：",
 "scaffold identity required":
  "需要填写骨架类别",
 "select one species using --res":
  "请用 --res 指定一种分子",
 "select one species with --res":
  "请用 --res 指定一种分子",
 "site standard deviation in meV":
  "位点能标准差 / meV",
 "sizes must be increasing distinct integers >=3":
  "尺寸必须是不小于 3 且递增的不同整数",
 "sizes must increase":
  "尺寸必须递增",
 "source changed during audit":
  "审计过程中源文件发生了变化",
 "source pairs changed or missing":
  "源近邻对已改变或缺失",
 "sparse workspace estimate ":
  "稀疏法预计内存 ",
 "squared coupling unit":
  "耦合平方的单位",
 "standard deviation of site energies in meV":
  "位点能的标准差 / meV",
 "supercell too large for automatic dense replay":
  "超胞过大，无法自动做稠密复算",
 "tail not resolved at selected quantile":
  "所选分位数下无法分辨能量尾部",
 "temperature mismatch with CEDS_MD":
  "温度与 CEDS_MD 不一致",
 "termination or coordinates":
  "没有正常结束或缺少坐标",
 "thermal polynomial too large":
  "热多项式阶数过高",
 "three cell counts >=3 required":
  "需要三个不小于 3 的晶胞数",
 "tolerance must lie between 0 and 1":
  "容差必须在 0 和 1 之间",
 "tolerance on last two energy changes in meV":
  "最后两次能量变化的容差 / meV",
 "too many lattice images for reference solver":
  "晶格镜像过多，参考求解器无法处理",
 "transport analysis mode":
  "输运分析方式",
 "trusted shared directory for enqueue":
  "入队用的可信共享文件夹",
 "unbalanced trajectory or too few molecules":
  "轨迹各分子的帧数不一致，或分子太少",
 "unique condition and identity columns":
  "唯一确定条件和对象的列",
 "unknown mobility unit: ":
  "未知的迁移率单位：",
 "unknown network model":
  "未知的网络模型",
 "unmatched sites or incomplete frame grid":
  "位点不匹配，或帧不完整",
 "unresolved tail or tied boundary, change quantile or use more precise energies":
  "能量尾部无法分辨或边界有并列值，请更换分位数或使用更精确的能量",
 "unstable thermal filter":
  "热滤波不稳定",
 "unsupported input model":
  "不支持的输入模型",
 "unsupported schema or coupling unit":
  "文件格式或耦合单位不受支持",
 "use at least two distinct unsigned 32-bit seeds":
  "至少需要两个不同的无符号 32 位种子",
 "use increasing positive radii, iteration count and tolerance":
  "半径需为递增正数，迭代次数和容差需大于 0",
 "verified spacing between stored frames in ps":
  "已核实的相邻存储帧间隔 / ps",
 "worker process limit or minimum cores to enqueue":
  "计算进程上限，或入队要求的最少核数",
 "worker processes (molecules of all frames shared out; same result as 1). Windows cap 61. Set MOBILIS_MAX_WORKERS for a lower limit":
  "计算进程数（所有帧的分子分给各进程，结果与 1 个进程相同）。Windows 上限 61。可用 MOBILIS_MAX_WORKERS 设更低的上限",
 "worker: claim at most one job":
  "接收端：最多只接一个任务",
}

BILINGUAL = [
 ("Keep project and queue separate",
  "队列与项目目录必须分开"),
 ("Project changed",
  "请重新打开项目"),
 ("Incomplete network",
  "输运网络不完整"),
 ("No orbital at this level",
  "请减小等值"),
 ("Archive checksum mismatch",
  "存档数据损坏 "),
 ("Choose a Mobilis database",
  "请选择材料库文件"),
 ("Choose a material ID and a local database outside the project",
  "填写材料编号，数据库放在项目外"),
 ("Choose a new folder",
  "目标目录必须不存在"),
 ("Conflicting run or material",
  "历史记录或材料标识冲突"),
 ("EHT 耦合已乘校准因子",
  "Calibrated EHT couplings: "),
 ("Incomplete project",
  "项目记录不全"),
 ("Missing or damaged record",
  "记录不存在或已损坏"),
 ("Result changed",
  "输出校验失败 "),
 ("Revision mismatch",
  "历史参数被修改"),
 ("Run unavailable",
  "运行尚未结束或记录无效"),
 ("Source changed during import",
  "归档时源文件发生变化"),
 ("Stage signature mismatch",
  "计算参数不匹配 "),
 ("不含声子。请核对主导二聚体耦合",
  "No phonons. Check dominant couplings"),
 ("参数来源未填写",
  "Parameter sources missing"),
 ("同一自旋的轨道能差，不能直接当作光学带隙",
  "Orbital separation, not optical gap"),
 ("外重组能中位数不包含内重组能",
  "Outer contribution only"),
 ("少于 20 帧，短轨迹",
  "Short trajectory (<20 frames)"),
 ("帧数不等于独立样本数。检查时间相关与独立形貌",
  "Check autocorrelation and independent films"),
 ("无可评价的数值",
  "No scalar result"),
 ("旧记录缺少完整快照摘要",
  "Legacy snapshot, partial verification"),
 ("未缩放 EHT 耦合，迁移率约低 5–7 倍",
  "Unscaled EHT couplings, mobility about 5–7 times low"),
 ("核对外重组能、帧数和近邻覆盖",
  "Review λ, frames and pair coverage"),
 ("核对轨道占据和自旋",
  "Check occupation and spin"),
 ("检查迁移率与误差",
  "Check mobility and uncertainty"),
 ("示例路径不用于估计迁移率",
  "Illustrative walk only"),
 ("误差来自本次模拟。改变种子和轨迹长度检验收敛",
  "Vary seeds and trajectory length"),
 ("跳跃近似需复核",
  "Review hopping assumption"),
 ("轨迹未完成",
  "Unfinished trajectories"),
 ("运行未完成，禁止作为最终结果",
  "Incomplete run"),
 (" input changed",
  "输入被修改，请重新导入"),
 (" requires",
  "缺少前置节点 "),
 ("Check pair frames, indices and species",
  "核对近邻表帧号、分子编号和残基"),
 ("Empty directory",
  "空目录 "),
 ("Empty file",
  "空文件 "),
 ("External jobs may load another release",
  "外部作业版本不匹配或未安装，请运行 Tools/Install.bat"),
 ("Flexible molecule, MD coordinates used: outer λ also counts intramolecular vibrations (upper bound)",
  "柔性分子使用了 MD 坐标，外重组能含分子内振动，只能作上限："),
 ("Incomplete sites",
  "位点数不完整"),
 ("Inconsistent single-species trajectory",
  "残基或数量不一致"),
 ("Inconsistent trajectory topology or coordinates",
  "分子顺序或坐标异常"),
 ("Insufficient disk",
  "磁盘空间不足"),
 ("Invalid input",
  "输入路径不正确 "),
 ("Invalid or duplicate site",
  "位点无效或重复"),
 ("Invalid or duplicate stages",
  "任务节点无效"),
 ("Invalid value",
  "参数无效 "),
 ("KMC is a hopping model. Review diagnosis",
  "KMC 假定跳跃输运，请核对机制诊断"),
 ("Low free memory or disk",
  "内存或磁盘余量低"),
 ("Missing charge state",
  "缺少电荷态 "),
 ("Missing input",
  "缺少输入 "),
 ("Missing or linked input",
  "文件缺失或为链接 "),
 ("Missing output",
  "缺少结果 "),
 ("Missing parameter",
  "参数未填写 "),
 ("Missing residue",
  "请指定残基名"),
 ("No beta channel",
  "无独立 beta 轨道"),
 ("No eligible pairs",
  "未找到满足要求的近邻对"),
 ("Not enough frames",
  "轨迹帧数不足"),
 ("Path outside project",
  "路径超出项目目录"),
 ("Project busy",
  "项目正在运行或目录不支持锁定"),
 ("Reopen the project",
  "项目已变化，请重新打开"),
 ("Short trajectory",
  "短轨迹不足以证明统计收敛"),
 ("Snapshot changed",
  "输入快照已变化，请重新导入"),
 ("Unscaled EHT couplings, mobility about 5–7 times low. Set EHT scale to bench",
  "耦合未校准，迁移率约低 5–7 倍，建议把“EHT 耦合校准”改为 bench"),
 ("Use an empty project directory",
  "请使用空目录"),
 ("Workers adjusted",
  "并行上限调整 %s → %s"),
 ("Workspace changed",
  "请重新打开项目"),
]

BILINGUAL += BILINGUAL_V228
ZH_EN_V227.update(ZH_EN_V228)
EN_ZH_V227.update(EN_ZH_V228)


_HAN = re.compile("[\u4e00-\u9fff]")
for _a, _b in BILINGUAL:           # one language of each message; the other half is dropped
    if _HAN.search(_a):
        ZH_EN_V227[_a + " / "] = ""
        EN_ZH_V227[" / " + _b.rstrip()] = ""
    else:
        _zh = _b.split("%")[0].rstrip()
        ZH_EN_V227[" / " + _zh] = ":" if _zh.endswith("：") else ""
        EN_ZH_V227[_a + " / "] = " " if _a.startswith(" ") else ""
ZH_EN_V227["RES=文件：multipole punch，或 MD 的 itp (用力场电荷替换中性电荷)"] = \
    "RES=file: multipole punch file, or the itp of the MD (force-field charges replace the neutral charges)"
EN_ZH_V227["[network] intermediate"] = "[网络] 中间区"
ZH_EN_V227[" (先运行 case run "] = " (first run: case run "
ZH_EN_V227["教程…"] = "Tutorials…"
ZH_EN_V227["demo 演示版 (默认) / formal 正式版 / all 两个版本"] = "demo (default) / formal: production inputs / all: both"
ZH_EN_V227["内置 mCP 案例新增正式版：生产级输入，按飞行时间实验的膜厚和场强逐点比较"] = \
    "Built-in mCP case with a formal version: production inputs, compared with time-of-flight data at the measured thickness and fields"
ZH_EN_V227["作业包、误差范围与 mCP 正式版合并为一个版本；英文界面、说明书和教程补齐"] = \
    "Job packages, error ranges and the formal mCP case in one version; English interface, manual and tutorials completed"
