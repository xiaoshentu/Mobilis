"""Texts of v2.28.0 to v2.30.0: home page, 3D studio, cell editor, flow canvas and import of earlier results."""

ZH_EN_V228 = {
 # v2.30.0
 "mCP 正式版案例改为 4 个独立形貌的平均：为实验的 0.76–0.84 倍，95% 范围 0.2–3 倍":
  "The formal mCP case averages 4 independent morphologies: 0.76–0.84 of the measurement, 95% range 0.2–3",
 "mCP 案例附带 4 个独立形貌的结果，可直接汇总成均值和 95% 范围":
  "The mCP case includes the results of 4 independent morphologies, ready to combine into a mean and a 95% range",
 "可用 DFT 耦合表代替快速耦合，并给出 DFT 值所占的比例":
  "A table of DFT couplings can replace the fast couplings; the share with a DFT value is printed",
 # DFT coupling table of crystal-bench
 "DFT 耦合表 (CSV：name、xyz 或 group、J_hole、J_electron，meV)；表中的二聚体用 DFT 值，其余仍用快速耦合":
  "Table of DFT couplings (CSV: name, xyz or group, J_hole, J_electron in meV); dimers in the table use DFT values, the others stay fast couplings",
 # v2.29.0
 "“运行与结果”先给主要数值、误差范围和与实验的对比；首页可按研究问题进入；深色主题覆盖首页、三维视图和流程图":
  "Runs and results starts with the main value, its error range and the measured value; Home starts from research questions; the dark theme covers Home, 3D view and flow charts",
 "前线轨道长什么样？":
  "What do the orbitals look like?",
 "发光分子的速率和 ΔE_ST？":
  "Rates and ΔE_ST of an emitter?",
 "按研究问题进入":
  "Start from a question",
 "薄膜能量无序有多强？":
  "Energetic disorder of a film?",
 "计算与实测光谱差多少？":
  "Calculated against measured spectra?",
 "这个晶体的迁移率有多大？":
  "Mobility of this crystal?",
 "这种薄膜的迁移率有多大？":
  "Mobility of this film?",
 "例如":
  "Example",
 "原项目已保存。运行时会询问新项目的位置。":
  "The previous project is saved. A new folder is asked for when you run.",
 "填写实验值":
  "Measured value",
 "实测能量无序 σ":
  "Measured disorder σ",
 "实验来源  ":
  "Source of the measurement  ",
 "当前项目正在运行，结束后再切换。":
  "The current project is running. Switch when it has finished.",
 "批次  ":
  "Run  ",
 "轨道计算没有可直接比较的实验值":
  "Orbital energies have no directly comparable measurement",
 "还没有运行。设置计算流程后点击运行，结论会显示在这里。":
  "No runs yet. The conclusion appears here after a run.",
 "这次运行没有可用的结论，请查看下面的文件。":
  "No conclusion for this run, see the files below.",
 "，后面写来源。清空则删除。":
  ", then the source. Empty removes it.",
 "95% 误差范围  {a:.0f} – {b:.0f} meV（{n} 个分子的统计）":
  "95% error range  {a:.0f} – {b:.0f} meV ({n} molecules)",
 "与实验一致":
  "agrees with experiment",
 "只有图形，没有数值结论":
  "Figures only, no numerical conclusion",
 "可用于初步筛选":
  "Suitable for first screening",
 "外重组能 λ_out = {x:.0f} meV（{n:.0f} 对近邻的中位数）":
  "Outer λ = {x:.0f} meV (median of {n:.0f} pairs)",
 "实验  {v} {u}{best}，{w}{t}":
  "Measured  {v} {u}{best}; {w}{t}",
 "是实验值的 1/{f}":
  "1/{f} of the measured value",
 "是实验值的 {f} 倍":
  "{f} times the measured value",
 "最大耦合 J = {j:.0f} meV，2|J|/λ = {r:.2f}":
  "Largest coupling J = {j:.0f} meV, 2|J|/λ = {r:.2f}",
 "最快方向":
  "fastest direction: ",
 "最快方向 μ = {x}":
  "Fastest direction μ = {x}",
 "有数值，但请先看下面的提醒":
  "Result available, read the remarks first",
 "模拟的 95% 误差范围  {a} – {b}，不含耦合 J 和重组能 λ 的误差":
  "95% simulation error  {a} – {b}, without the errors of J and λ",
 "比实验低 {p:.0f}%":
  "{p:.0f}% below experiment",
 "比实验高 {p:.0f}%":
  "{p:.0f}% above experiment",
 "电子能量无序":
  "Electron energetic disorder",
 "空穴能量无序":
  "Hole energetic disorder",
 "落在实验范围内":
  "within the measured range",
 "请先写数值或范围，再写来源，例如 1.2 OFET 295 K":
  "Write a value or range, then the source, e.g. 1.2 OFET 295 K",
 "轨道能差 {x:.2f} eV，不等于光学带隙":
  "Orbital gap {x:.2f} eV, not the optical gap",
 "运行未完成，数值不能作为结果":
  "Run not finished, not a final result",
 "这次运行的参数记录缺失，无法给出结论。":
  "The parameters of this run are missing, no conclusion.",
 "（各方向平均）":
  " (average of all directions)",
 "（最好器件）":
  " (best device)",
 "保存图片":
  "Save image",
 "mCP 薄膜  ·  与实验对比":
  "mCP film vs experiment",
 "三维示例":
  "Examples",
 "主窗口研究工作台、三维示例、TADF 与历史导入":
  "Workspace in the main window, 3D examples, TADF tools and import of earlier results",
 "从“添加项目”开始，选择已保存的 work.json":
  "Choose Project and select an existing work.json",
 "使用指南":
  "Guided tour",
 "使用解析后的完整晶胞，按 P1 编辑。输出不保留原对称约束、无序组和部分占有率。":
  "Edit the expanded P1 cell. Original symmetry constraints, disorder and partial occupancies are not preserved.",
 "依赖 ":
  "Requires ",
 "保存图":
  "Save",
 "保持分数坐标 · a b c (Å) α β γ (°)":
  "Fixed fractional positions · a b c (Å) α β γ (°)",
 "修改材料编号":
  "Change ID",
 "元素与坐标":
  "Element and XYZ",
 "全屏":
  "Full screen",
 "全选已识别":
  "Select recognized",
 "分子与材料计算":
  "Molecular materials",
 "分数坐标":
  "Fractional XYZ",
 "切换到分子结构后选原子":
  "Choose Structure to pick atoms",
 "单击节点查看依赖与输出":
  "Select a stage to inspect requirements",
 "历史数据导入预览":
  "Historical import preview",
 "历史计算导入":
  "Historical import",
 "原子拖动、周期晶胞编辑与自由连线工作流":
  "Atom dragging, periodic cell editing and the flow canvas",
 "发光与动力学":
  "Emission and kinetics",
 "另存 P1 CIF…":
  "Save P1 CIF…",
 "另存 XYZ…":
  "Save XYZ…",
 "启用 / 停用":
  "Toggle",
 "周期晶体 · P1":
  "Periodic crystal · P1",
 "坐标修改尚未另存。确定放弃吗？":
  "Discard unsaved coordinates?",
 "完整算例":
  "Complete example",
 "导入所选":
  "Import selected",
 "屏幕平面":
  "Screen plane",
 "左键旋转   右键平移\n滚轮缩放   双击适配":
  "Drag to rotate · Right drag to pan\nScroll to zoom · Double-click to fit",
 "已导出历史原件与来源记录\n":
  "Original and metadata exported\n",
 "常用窗口全屏切换、功能查找滚动与菜单精简":
  "Full screen for task windows, scrolling in the function search, simpler menus",
 "并五苯  ·  输运网络":
  "Pentacene network",
 "并五苯示例":
  "Pentacene",
 "建立超胞":
  "Supercell",
 "开始研究":
  "Get started",
 "引导式流程字号同步与窄窗自动换行":
  "Guide follows the font scale and wraps in narrow windows",
 "快速示例":
  "Quick examples",
 "恢复 / 导出":
  "Restore / export",
 "所选文件的材料编号":
  "Material ID for selected files",
 "打包或运行长时间作业":
  "Pack or run long jobs",
 "打开周期 CIF…":
  "Open periodic CIF…",
 "打开图":
  "Load",
 "打开文件后会显示在这里":
  "Opened files will appear here",
 "打开项目并选择节点":
  "Open a project and select a stage",
 "拖动原子或选组":
  "Move atoms / group",
 "放弃尚未另存的坐标？":
  "Discard unsaved coordinates?",
 "放弃未保存的画布？":
  "Discard unsaved graph?",
 "放弃未保存的连线图？":
  "Discard unsaved flow?",
 "文件或 ZIP":
  "File or ZIP",
 "时间 / 文件":
  "Time / file",
 "最近结构":
  "Recent structures",
 "未保存副本":
  "Unsaved copy",
 "本步后停":
  "Stop after node",
 "材料库":
  "Library",
 "材料编号":
  "Material ID",
 "查找  Ctrl+K":
  "Find  Ctrl+K",
 "查看产物":
  "Outputs",
 "查询结果与导入历史文件":
  "Find results and import files",
 "检查连线":
  "Validate",
 "正在检查项目与输入…":
  "Checking projects and inputs…",
 "此节点还没有历史产物":
  "No prior output for this stage",
 "汇总节点可连接多份结果。":
  "Summary accepts multiple results.",
 "沿主轴展开":
  "Align long axis",
 "添加原子":
  "Add atom",
 "添加已保存项目，从右侧圆点拖到下游节点。右击连线删除，双击节点改参数。":
  "Add a saved project. Drag the right port onto a node. Right-click a wire to remove. Double-click to configure.",
 "添加节点":
  "Add",
 "添加项目":
  "Project",
 "激发态与耦合":
  "Excited states",
 "点击 1–4 个原子测量 · Esc 清空":
  "Pick 1–4 atoms · Esc clears",
 "甲酰胺  ·  HOMO / LUMO":
  "Formamide orbitals",
 "甲酰胺  ·  前线轨道":
  "Formamide · orbitals",
 "甲酰胺示例":
  "Formamide",
 "界面沿用 2.27.2，与作业包、误差范围、mCP 正式版和英文教程合并为一个版本":
  "The interface of 2.27.2 combined with job packages, error ranges, the formal mCP case and the English tutorials",
 "示例    晶体项目   →   机制初筛   →   KMC 迁移率   →   结果汇总":
  "Example    Crystal project   →   Screening   →   KMC   →   Summary",
 "示例跳跃步":
  "Sample hop",
 "移动第二个原子，目标距离（Å）":
  "Move only atom 2 to distance (Å)",
 "红正蓝负":
  "red + / blue −",
 "结构 / 晶体查看器。鼠标：滚轮缩放，右键拖动旋转，中键平移，左键点选分子（Ctrl/Shift 多选）。":
  "Structure / crystal viewer. Mouse: wheel zooms, right drag rotates, middle drag pans, left click selects molecules (Ctrl/Shift for several).",
 "结构与测量":
  "Structure",
 "结果汇总":
  "Summary",
 "绿线 |J| · 橙线为示意路径":
  "Green |J| · orange sample path",
 "编辑独立坐标副本，原计算结果不会转移。":
  "Edit a separate geometry without calculated results.",
 "自由流程正在运行，请先在画布中停止。":
  "Stop the active flow first.",
 "自由连线":
  "Flow canvas",
 "自由连线工作流":
  "Flow canvas",
 "薄膜与快照":
  "Films and snapshots",
 "薄膜迁移率与误差范围":
  "Film mobility and error range",
 "覆盖参数，逗号分隔。留空继承。":
  "Comma-separated overrides, blank to inherit.",
 "视角":
  "View",
 "计算 FCHK 轨道面…":
  "FCHK surfaces…",
 "计算轨道面中…":
  "Building orbital surfaces…",
 "设置计算流程":
  "Set up a workflow",
 "识别成功 %d / %d    请核对材料编号，按 Ctrl 或 Shift 多选":
  "Recognized %d / %d    Check IDs and select with Ctrl or Shift",
 "诊断输运机制":
  "Diagnose transport",
 "请使用新文件名":
  "Use a new file name",
 "请依次选两个原子":
  "Pick two atoms",
 "请先切换到分子结构":
  "Switch to Structure first",
 "请核对参数名和值":
  "Invalid key or value",
 "请用“打开周期 CIF”载入":
  "Use Open periodic CIF",
 "请选择一个原子":
  "Pick one atom",
 "请选择已识别记录":
  "Select recognized records",
 "调整原子间距":
  "Set distance",
 "载入当前结构":
  "Use active structure",
 "输运网络":
  "Network",
 "运行全图":
  "Run",
 "退出全屏":
  "Exit full screen",
 "适合窗口  ·  F":
  "Fit to view  ·  F",
 "适配":
  "Fit",
 "长时间作业":
  "Long jobs",
 "首页":
  "Home",
 "首页、原生分辨率三维绘制、坐标编辑与节点检查":
  "Home page, 3D view at native resolution, coordinate editing and stage inspection",
}

EN_ZH_V228 = {
 " Å, the crystal group ": " Å，晶体中该组为 ",
 " Å; the table belongs to another structure": " Å；这张表对应的是另一个结构",
 ": every row needs name and group (or xyz = <name>/G<group>.xyz)": "：每行都要有 name 和 group (或 xyz = <名称>/G<组号>.xyz)",
 ": the DFT dimer has a centroid distance of ": "：DFT 二聚体的质心距离为 ",
 "Orbital energies have no directly comparable measurement": "轨道计算没有可直接比较的实验值",
 "The parameters of this run are missing, no conclusion.": "这次运行的参数记录缺失，无法给出结论。",
 "Write a value or range, then the source, e.g. 1.2 OFET 295 K": "请先写数值或范围，再写来源，例如 1.2 OFET 295 K",
 "Distance must be positive": "距离必须大于 0",
 "Image search too large": "镜像搜索范围过大",
 "Invalid frame or row": "帧号或数据行无效",
 "Invalid key or value": "参数名或数值无效",
 "Use a new file name": "请使用新文件名",
}

# messages written as "one language / the other"
BILINGUAL_V228 = [
 ("CIF 回读不一致",
  "Round-trip mismatch"),
 ("周期原子重叠",
  "Periodic collision"),
 ("晶胞参数无效",
  "Invalid cell"),
 ("晶胞过于倾斜",
  "Ill-conditioned lattice"),
 ("晶胞退化",
  "Degenerate cell"),
 ("每轴 1–12，最多 4000 个原子",
  "Supercell limit"),
 ("距离超过最近镜像范围",
  "Outside nearest-image range"),
 ("选择一个原子",
  "Pick one atom"),
 (" 参数无效",
  "Invalid parameters"),
 (" 缺少输入连线",
  "Missing connection"),
 (" 需要唯一上游",
  "Needs one"),
 (" 项目已变化，请重新添加",
  "Project changed"),
 (" 项目未连线",
  "Unconnected project"),
 ("上游结果不一致",
  "Upstream mismatch"),
 ("存在循环依赖",
  "Cycle detected"),
 ("画布需要 1–200 个节点",
  "1–200 nodes required"),
 ("结果目录必须在源项目外",
  "Keep outputs outside source projects"),
 ("请连接计算产物",
  "Expected result"),
 ("重复、自连或节点不存在",
  "Invalid connection"),
 ("项目只能作为起点",
  "Project is a source"),
 ("请打开周期 CIF",
  "Open periodic CIF"),
 ("请选择一个原子",
  "Pick one atom"),
 (" 样本覆盖不足",
  "Limited coverage"),
 ("Changed since preview",
  "预览后文件已改变"),
 ("Database must be outside source",
  "材料库须放在源目录外"),
 ("Duplicate ZIP path",
  "压缩包内重名"),
 ("KMC 未确认完成",
  "KMC incomplete"),
 ("Missing or invalid V unit",
  "耦合数值或单位不明"),
 ("Multiple V blocks",
  "多组耦合，请拆分"),
 ("Non-finite result",
  "非有限值"),
 ("Unknown format",
  "未识别"),
 ("Unsafe ZIP path",
  "非法路径"),
 ("Unsupported source",
  "不支持的文件"),
 ("Use Archive project",
  "请用归档当前项目"),
 ("只统计表内覆盖，缺帧与重复近邻需复核",
  "Coverage only"),
 ("带符号有效耦合 V",
  "Signed effective coupling"),
 ("无法从单文件确认整项任务成功",
  "Job completion unverified"),
 ("末步 SCF 能量，不代表相关后能量",
  "Final-step SCF only"),
 ("末步报错或缺少结束标志",
  "Failed or unconfirmed termination"),
 ("独立历史文件，未核验完整运行环境和输入",
  "Standalone output, incomplete provenance"),
 ("短轨迹",
  "Short sample"),
 ("短轨迹，未确认收敛",
  "Short sample"),
 ("轨道能量，需结合日志确认终止状态",
  "Check corresponding log"),
 ("请选中部分原子",
  "Select a subset"),
 ("请选择两个原子",
  "Pick two atoms"),
 ("Standalone file: use export",
  "独立文件请用 export 导出"),
]
