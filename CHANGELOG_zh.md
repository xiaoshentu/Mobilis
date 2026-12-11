# Mobilis 更新日志

按版本从新到旧排列。使用说明见 [README_zh.md](README_zh.md) 与 [docs/tutorials](docs/tutorials/README.md)。

## v2.0.0 (Mobilis 2：结果给出可信区间，构象项在环境中计算)

2.0 是大版本：把 1.69–1.98 积累的非晶薄膜全流程 (从分子、力场、体相玻璃到位点能、转移积分、重组能、迁移率和按实验方法提取)
作为主线固定下来。完整说明见 [docs/Mobilis_2.0_更新说明.md](docs/Mobilis_2.0_更新说明.md)。本版新增：

- **site-conf --conf-source env (新)**：构象项改用嵌入单点计算。对每个有嵌入单点的构象，取嵌入 DFT 的 IP (EA) 减去
  site-disorder 对同一帧、同一分子算出的静电与诱导位移，剩下的是薄膜中 (被邻居屏蔽后) 的构象变化，静电部分不重复计算；
  输出气相与薄膜中的静态 / 动态 σ 及其比值 (JSON 键 `screening`)。需要导出时加 `--embed` 并给出 `--sites`。默认仍为气相 (`gas`)。
- **film-kmc 迁移率结论 (新)**：有效占据位点数小于 20 时自动做非色散区外推 (不必加 `--nondispersive`)，并在最后给出
  “结论”：μ 在直接解与外推值之间的区间 (z 周期时也给 μ_zz 区间)；位点数足够时直接给出数值。JSON 键 `mu_report`
  (mu、low、high、extrapolated、n_eff_sites、sigma_kT、converged)。`--no-auto-range` 关闭自动外推。
- **film-network --lambda-json (新)**：与 film-kmc 一样从 film-lambda 的 JSON 读每种载流子的 λ、λ_out 与气相能级，`--lam` 不再必填；
  没有给出 λ_out 时仍用 0.1 eV，但会提示 (film-lambda 通常给出 0.02–0.09 eV，0.1 eV 会让速率偏慢、温度依赖偏强)。
- **film-network --temperatures (新)**：在最大尺寸的随机网络上计算 μ(T) (各随机网络几何平均)，按实验做法拟合 GDM σ 与 Arrhenius
  E_a，不含原始薄膜的有限尺寸误差；每个尺寸同时列出有效占据位点数。
- **修正**：site-conf 只有阳离子 (或只有阴离子) 单点时，`--sites` 写位点文件时出错 (KeyError) 或找不到分子；现在没有构象项的
  一种载流子保持原值。film-kmc 的 `--lambda-json` 不是 film-lambda 的结果时，给出一行说明而不是报错堆栈。
- **界面**：site-conf 的 `--conf-source`、`--extend-frames`、`--embed`，film-kmc 的 `--nondispersive`、`--no-auto-range`，
  film-network 的 `--lambda-json`、`--temperatures` 进入常用参数并有提示；film-kmc 运行后显示“迁移率结论”表 (直接解、外推值、
  报告区间、有效占据位点、σ/kT；不收敛时红色提示)；film-network 结果区显示大网络 μ(T) 的拟合；site-conf 结果区显示气相 → 薄膜中的
  静态 σ；新功能导览加入 2.0 与 1.98 的条目 (分布多极、非色散外推、构象单点加帧)。
- 测试 tests/test_v159.py、tests/test_gui_v200.py。

## v1.98.5 (构象单点加帧)
- **site-conf --extend-frames N (新)**：与已有构象文件夹的 `--export` 一起用，同样的分子每个再加 N 帧 (尚未用过的帧，离已有帧最远)，写成接续编号的 conf_xxx 并追加到 conformers.csv；已算完的作业不变。用于更准地分开 DFT 构象无序的静态与动态部分 (每个分子帧数越多，静态宽度扣除的有限帧部分越可靠)。
- **tools/flat_jobs.py**：`--unfinished` 只平铺没有正常结束的作业 (作业编号仍按全部作业计，不会重名)；DIMERS 写 `-` 表示没有二聚体。
- 测试 tests/test_v158.py。

## v1.98.4 (分布多极 dma、非色散区外推、柔性分子的多极)
- **film-kmc --nondispersive (新)**：室温下有效占据位点很少时，在 300–1000 K 求解冻结的薄膜，取有效占据位点数 ≥ 20 (`--nd-neff`) 的最低 5 个温度，用 ln μ = a − (2σ/3kT)² 拟合并外推到 `--temperature` 和 `--temperatures`，给出大体系 (非色散) 极限的迁移率 (Lukyanov 和 Andrienko 2010；Mondal 等 2021)。同时列出直接解；外推跨度大时给出提示。JSON 键 `nondispersive`。
- **dma (新)**：直接从 Gaussian fchk 计算分布多极 (Stone 的 GDMA 2.3 算法的 Python 实现，GPL-3.0)：原子上的电荷、偶极、四极……，写成 GDMA punch 文件，供 site-disorder / film-sites / polar --multipoles 使用；不再需要另装 GDMA。默认与 GDMA 相同 (Switch 4、Limit 4、H 为 Limit 1、半径 0.65 / 0.325 Å)；格点部分用 --jobs 个进程。支持 s、p、sp、笛卡尔 d 和球谐 d、f。与 GDMA 自带的 4 个参考算例 (C2H4、CO、H2O、甲酰胺；Switch 4 与 0；笛卡尔 d 与球谐 d、f) 逐项一致到 1e-10。引用 A. J. Stone, J. Chem. Theory Comput. 1, 1128 (2005)。
- **分布多极 (site-disorder --multipoles，GDMA)**：MD 坐标上的柔性分子，每个原子的偶极、四极按它自己的局部坐标系 (原子及其成键近邻) 旋转，跟随扭转；以前整个分子用一个旋转，臂转动后局部多极的方向不对。刚性分子结果不变。
- **tools/add_xqc.py (新)**：在本机原文件夹里运行的作业 (run_all_conf.bat / run_all_dimers.bat)，给没有正常结束的作业加 `scf=xqc` (`--all`：全部作业，第一次运行前用)；保留换行符，已有的 `scf=` 合并。bat 会跳过已结束的作业，所以再运行一次只重算这些作业。
- docs/COMMANDS*.md 重新生成 (v1.98.3 的 batch1-gen --xqc 也写进去了)；教程 11 第 5 节、用户手册相应补充。
- 测试 tests/test_v156.py、test_v157.py (GDMA 参考算例在 tests/data/gdma_examples)。

## v1.98.3 (残基名、离子作业的 SCF、作业平铺)
- **MD 残基名去掉作业后缀**：Sobtop 按输入文件命名分子 (`CBP_01_S0_optfreq`)，bulk-setup / film-setup 以前取前 5 个字符得到 `CBP_0`，与 `--species CBP=…` 对不上。现在先去掉 batch1-gen 的作业后缀 (`_01_S0_optfreq`) 再取前 5 个字符：`CBP`、`mCP`、`MTDAT`；没有后缀的名字不变 (NPB、TAPC)。bulk-setup 打印 MD 中的残基名。已有的体相、薄膜不受影响 (残基名已写在 gro 中)。
- **site-disorder / film-couplings 等**：`--species` 的名字在帧中一个也找不到时，报错并列出帧中实际的残基名 (以前在后面的步骤才失败)。
- **batch1-gen --transport --xqc (新)**：离子作业 (04、05、08、09、20、21) 加 `scf=xqc`。前线轨道近简并的分子 (mCP：LUMO 间隔 4 meV；MTDATA) 的离子 SCF 会振荡，默认 DIIS 128 圈后 `Convergence failure`。
- **tools/flat_jobs.py --xqc (新)**：平铺时给构象作业加 `scf=xqc`，已有的 `scf=` 选项合并 (`scf=(tight,xqc)`)；二聚体作业不改。
- **教程 11 第 10 节**：`--species` 用残基名的说明、两处 `--xqc`，以及常见错误表新增 4 行 (离子 SCF 不收敛、优化中能量交替、`--species` 名字不对、找不到 gmx)。
- 测试 tests/test_v155.py。

## v1.98.2 (教程 11 的实际操作清单)
- **教程 11 第 10 节 (新)**：按实际操作顺序写出一个材料从头到迁移率的全过程 (以 CBP 400 分子体相玻璃为例，论文中 TAPC、NPB、mCP、CBP、MTDATA 的流程)：文件夹与路径要求；batch1-gen 作业的提交顺序、要保留的 fchk 与 log、01 作业的检查 (虚频、前线轨道间隔决定 1 个或 2 个轨道)；Multiwfn CHELPG 电荷与 Sobtop 拓扑的逐个按键与 itp 检查 (mSeminario 键与键角、prebuilt 二面角、电荷总和) 及必须引用的文献；400 分子体相玻璃与取 21 帧；位点能、两种轨道数的耦合、重组能；校准二聚体与构象单点的导出、平铺上传与还原；校准、构象项与迁移率；实测耗时；实际遇到过的错误及处理。
- **教程 11 第 2 节**：`--geometry` 改为推荐默认的 auto，说明柔性分子不要强制 qm (以前示例命令带 `--geometry qm`)。
- **tools/flat_jobs.py、tools/restore_jobs.py (新)**：把 film-couplings --export-dimers 与 site-conf --export 写出的作业平铺为 D###.gjf / C###.gjf (各自的 %chk 名、LF 换行、job_map.csv) 以便在计算节点上提交，算完后把 log / fchk 拷回原来的文件夹并列出缺失与未正常结束的作业。
- 测试 tests/test_v154.py。

## v1.98.1 (示例案例的修正)
- **命令行中文界面不再改写选项名**：界面翻译按片段替换时，"only "、"carriers" 等片段会把 `--only`、`--sigma-only`、`--pair-only`、`--embed-carriers` 改成 `--只有`、`--embed-载流子` (自 v1.94 起，影响 case、project、ceds、polar、site-conf 的帮助与用法行)。现在片段不在选项名内部替换。
- **case**：英文界面不再翻译教程文件路径 (以前显示为不存在的 `12_mCPExample cases: …`)；复制到的文件夹路径同样原样显示。在案例副本文件夹中运行 `case run` / `case compare` 时不必再加 `--dir .` (当前文件夹有该案例的 case.json 时默认用它)。
- **教程 12**：第 1 节说明案例是快速演示的简化流程，并列出与正式流程 (MLJ、film-lambda、100 K/ns、21 帧、ESP 力场电荷、DFT 校准、构象项) 的区别；第 9 节不再预告校准后“正好补上差距” (TAPC、NPB 校准后都偏高)，增加构象项与速率模型两条。
- 说明：v1.98.0 中“μh 2.3e-4 (TOF 5e-4)”是 250 分子盒子的值；`case compare` 报告的是尺寸外推的 μ∞ = 8.8e-5，比实验低约 6 倍。
- 测试 tests/test_v153.py。

## v1.98.0 (内置示例案例 mCP 与教程 12)
- **case (新)**：内置的真实分子算例。`case list` 列出案例，`case info` 列出步骤，`case open mcp` 把输入文件和参考结果复制到工作文件夹，`case run` 依次运行全部软件内步骤 (`--only` 选步骤)，`case compare` 把文件夹中的结果与实测值 (bench-ref exp4) 并列，没有结果时用附带的参考结果，`--out` 写出 bench-ref 能读的 csv。命令行原样显示，不被界面翻译改动。
- **mCP 案例** (mobility_tool/cases/mcp，约 3 MB)：手绘起始结构、半经验优化的中性 / 离子结构、B3LYP/6-31G(d) ESP 电荷表、λ 与 IP / EA 估计、ff-build 力场、250 个分子的非晶体相 MD (300 K 密度 1.107 g/cm³，4 帧)，以及耦合、位点能、迁移率的参考输出。需要 GROMACS / Gaussian 的两步附带结果，其余步骤在本机几分钟内完成。
- 结果与实测对比：σh 117 meV (TSL 140)，薄膜 IE 起始值 5.72 eV (UPS 5.9)，250 分子盒子的 μh(300 K) 2.3e-4 cm²/Vs (TOF 5e-4)；尺寸外推后 μ 降到 1e-4 量级 (见教程 12 第 7、9 节)。
- **界面**：文件 → 打开示例案例… (另有工具栏“示例案例”、帮助 → 示例案例)：选择文件夹并复制案例 (工作目录随之切换)，每一步的“打开”进入对应命令窗口且参数已填好 (路径换成绝对路径)，“运行全部软件内步骤”，“与实验值对比”，“打开教程”。case 命令放在 汇总与实验对比 → 基准与文献对比。
- **教程 12** (docs/tutorials/12_mCP示例案例：非晶主体的迁移率与实验对比.md)：从手绘结构到与实验对比的全过程、每步的耗时与检查点、偏差来源与改进办法、换成自己分子的方法；教程目录与命令依赖等级表同步更新。案例只用非晶流程：之前测试用的人造 P1 晶胞只用来检查程序，不作为结果。
- 安装包 (pip 与 Windows 打包) 包含案例数据。
- 测试 tests/test_v152.py、tests/test_gui_v1980.py。

## v1.97.1 (界面版本)
- site-conf：--conf-model (auto / map / gauss) 与 --seed 进常用参数并标「(新)」，提示两者需配合 --calibrate；结果视图列出每个残基 IP / EA 的拟合斜率、R²、残差、构象项模型 (EHT→DFT 映射 / DFT 静态 σ / 未加入) 与静态 σ，未加入时顶部警告。
- 测试 tests/test_gui_v1971.py。

## v1.97.0 (由 DFT 构象计算构象无序)
- **site-conf --calibrate**：IP 拟合使用所有有中性与阳离子能量的构象 (只算空穴时没有阴离子作业；以前只用三种电荷态齐全的构象)；没有阴离子结果时不加 EA 项。
- **--conf-model auto (默认) / map / gauss，--seed**：EHT 能级跟不上 DFT 电离能 (R² < 0.5) 时，每个分子取一个静态偏移，来自 DFT 构象 (同一分子多帧) 的静态 σ 的高斯分布，各帧不变；既没有这个 σ、映射又弱时不加构象项。例：TAPC (47 个 ωB97X-D 构象，R² 0.35) → 静态 σ 66 meV。
- 测试 tests/test_v151.py。

## v1.96.1 (界面版本)
- **ff-build** 放在 结构与建模 →「力场与分子动力学」最前面，所有参数标「(新)」并带提示。结果视图汇总原子数、键/键角/二面角数、原子类型、电荷来源、总电荷与偶极矩；按钮“用此力场做 bulk-setup”填好 --itp 与 --geom；每个用通用势垒的柔性二面角各有一个按钮，打开 torsion-gen 并按 itp 填好 --atoms (i,j,k,l)。
- 测试 tests/test_gui_v1961.py。

## v1.96.0 (不依赖外部拓扑程序的力场生成、薄膜计算提速与 NPB 非晶对标)
- **ff-build (新)**：由优化结构直接生成单个分子的 GROMACS 力场 (itp + gro)，不需要外部拓扑程序。键长和键角取自几何结构，力常数按键类别给出；按连接图判断 amber 型原子类型 (ca/ha/c3/hc/nh/nb/na/os/ss 等)；二面角按中心键类别给势垒 (芳环和 C=C 保持平面，芳基–芳基、芳基–N 为软势垒，sp3 为三重)；平面 sp2 中心加反常二面角。默认用快速的 Gasteiger–Marsili 电荷，--charges 可读 Gaussian ESP 输出或 'element x y z q' 电荷表 (按坐标对应原子，对称分子不会错位)。报告中列出需要用 torsion-gen / torsion-fit 精修的软二面角。NPB 单分子能量最小化后 RMSD 0.10 Å。
- **批处理文件夹的快捷用法**：site-disorder、film-sites、film-couplings 等可以读 <名称>_01_S0_optfreq.xyz 作参考结构，以及 *_chelpg.chg 电荷表 (任何电荷程序输出的 element x y z q)。
- **薄膜与量化计算的原子顺序可以不同**：Gaussian 作业的原子顺序和 MD 力场不一致时，以前直接报错；现在按键连接图自动对应 (对称分子取空间上最接近的一种)，并在说明里注明。
- **film-couplings 提速**：EHT 单体缓存改为按内存上限 (768 MB) 的最近最少使用缓存，以前缓存满 64 个就全部清空。柔性分子的薄膜 (每个分子构象不同) 不再反复重算：250 个 NPB 分子 4 帧 5808 对用时 94 s (约 16 ms/对)。
- NPB 非晶对标 (Mondal 2021) 的全部数据、图和说明在项目文件 mobilis/npb_benchmark/。
- 测试 tests/test_v140.py。

## v1.95.1 (界面版本，含 v1.94.0 与 v1.95.0 的接口)
- **adp-disorder** (电荷输运 → 动态无序与固态极化)：CIF 选择器只列 .cif；结果表列出每组二聚体的 J0、σ、σ_lib、σ_lin 与主要运动，顶部给出 σ/J̄ 上下界与几何平均 (加 --tlt 时还有 TLT 迁移率范围)；按钮“用 σ/J̄ 跑 tlt”打开 tlt 并填好 CIF、载流子与 --sigma。CIF 没有各向异性位移参数时，错误面板提示换用单晶 CIF。
- **tlt-map** (电荷输运 → 瞬态局域化与能带)：--adp-json 自动取 CIF 同目录的 _adp.json；结果表列出 J_a/J_b/J_c/J̄、Θ、φ、回路符号、模型迁移率与理想增益，回路受挫时标红并说明。
- **tlt**：--optcond、--omega-max、--out 进常用参数并标「(新)」；结果视图画 μ(ω)，标出位移 Drude 峰。**dp**：--density 标「(新)」。
- **fet-check**、**mu-t** (汇总与对比 → 基准与文献对比)：分别显示 r 因子、有效迁移率、阈值电压、TLM 接触电阻与本征迁移率 (警告标红)，以及各系列的 n、E_a、温度特征和计算–实验对比 (特征不同时标红)。
- **site-disorder / film-sites**：--multipoles 的文件选择器同时列 GDMA punch 与 itp，并提示可用 MD 力场电荷。
- 新功能导览补充 v1.94、v1.95 条目。测试 tests/test_gui_v1941.py。

## v1.95.0 (位点能使用 MD 力场电荷)
- **site-disorder / film-sites --multipoles RES=mol.itp**：用 MD 的力场电荷 (如 RESP) 替换中性电荷，与薄膜一致；各态的电荷变化 Δq 保留；检查原子顺序。
- 读取开壳层 Gaussian 输出的电荷 ("Mulliken charges and spin densities"，如阳离子 opt+freq)；以前离子会退回到前线轨道 Δq。
- 测试 tests/test_v150.py。

## v1.94.0 (晶格动力学、能带各向异性与实验数据检查)
- **adp-disorder (新)**：由单晶 CIF 中实测的各向异性原子位移参数 U_ij 直接求转移积分的动态无序。按对称操作展开每个原子的 U，刚体 TLS 拟合 (平动 T、转动 L、耦合 S)，从测量温度按 T/T_meas 缩放到目标温度，抽样两个分子的刚体运动并用软件内 EHT 计算每对二聚体的 ⟨J⟩ 与 σ_J。给出上下限 (分子独立运动为上限，只计转动为下限)、线性估计及按长轴 / 短轴 / 法向平动与转动的分解，σ/J̄ 可直接用于 tlt --sigma；--tlt 用每条键的 σ 计算两种限下的瞬态局域化迁移率。不需要力场或声子计算，几秒完成。
- **tlt-map (新)**：输运层的能带各向异性图。由最强的三角回路给出 J̄、Θ、φ 和回路符号 (受挫 / 不受挫，与轨道相位约定无关)；在同几何的模型格子上计算瞬态局域化迁移率，给出改为不受挫和改为各向同性理想结构 (Θ₀ = 0.955, φ = π/4) 的增益，并指出改进方向 (堆积各向异性或动态无序)。附 20 组高迁移率材料的文献计算值 (红荧烯、并五苯、DNTT、C8-BTBT 等) 作对照。红荧烯 Θ = 0.24、φ = 0.785、不受挫，并五苯回路受挫，均与文献一致。
- **tlt --optcond (新)**：用同一批瞬态局域化哈密顿量按 Kubo 公式计算光电导 μ(ω)，给出位移 Drude 峰的位置 (THz / cm⁻¹)，可与太赫兹和红外光谱比较；ω → 0 时与 TLT 迁移率完全一致。
- **dp**：二维计算 (--dim 2) 同时给出 a、b 两个方向时，输出各向异性形变势 (Lang 2016) 迁移率，并与原来的单方向公式对照 (单方向公式忽略另一方向声子的散射)；紧束缚能带上的玻尔兹曼输运新增 Hall 因子、Hall 迁移率与给定载流子浓度 (--density) 的 Seebeck 系数；新增形变势常见误用检查 (应变点数、应变范围、E₁ 未对齐真空能级、能带边拟合质量)。
- **fet-check (新)**：与计算比较之前检查实测晶体管迁移率：μ(V_G) 曲线、阈值电压、可靠性因子 r 与有效迁移率 μ_eff = r·μ、扭折 (接触电阻) 警告；给出多个沟道长度的电阻时用传输线法求接触电阻 R_c W 与本征迁移率。
- **mu-t (新)**：计算与实测迁移率的温度依赖：幂律指数 n (μ ∝ T^−n)、Arrhenius 活化能、带状 / 热活化判定，计算与实验的差异及原因提示。
- 界面：四个新命令已加入对应菜单分组 (界面细节由界面版本完善)。
- 测试 tests/test_adp_disorder.py、tests/test_tlt_map.py、tests/test_exp_checks.py。

## v1.93.1 (界面版本)
- bench-ref：--dataset (新增 exp4) 与 --detail 标「(新)」并带提示，--detail / --write / --out 进常用参数。结果视图把每个对比值列成表 (Mobilis、实验值、实测范围、文献模拟值)，超出实测范围的行标红并在顶部汇总；--detail --write 写出的出处表直接显示。
- 帮助菜单新增「实验参考值表 (TAPC / NPB / CBP / mCP)」，打开随包的参考值文档。
- 测试 tests/test_gui_v1931.py。

## v1.93.0 (四分子实验参考值)
- **bench-ref --dataset exp4**：TAPC、NPB (α-NPD)、CBP、mCP 的实验参考值，取自多篇文献：空穴/电子迁移率、空穴 σ、薄膜电离能、T1、ΔE_ST、Tg、取向序参数 S、表面电势斜率。每个值带方法、条件、出处和核实级别 (A：读到原文或摘要/表格；B：他人论文转引)；来源不一致时给出中心值和范围；查不到可核实来源的量留空，不填猜测值。
- **bench-ref --detail**：逐条列出参考值及出处；与 --write 一起写出 ref_exp4_sources.csv。对比结果时，若该量有实测范围，额外报告你的值是否落在范围内 (迁移率按对数)。
- 完整的中文参考表与 CSV (含每个量 Mobilis 用哪个命令计算、是否已能计算)：docs/benchmark/四分子实验参考值表.md、四分子实验参考值_v1.csv。
- 测试 tests/test_v146.py。

## v1.92.1 (界面版本)
- refractive：--lineshape (gauss / lorentz)、--td-shift 进常用参数并标「(新)」，带提示 (两者需配合 --td)；色散图标题显示所用线形与激发能平移。
- 测试 tests/test_gui_v1921.py。

## v1.92.0 (吸收带不再有洛伦兹拖尾)
- **refractive --td --lineshape gauss (新默认)**：每个激发态为半高全宽 --gamma 的高斯吸收带，配以 Kramers–Kronig 对应的实部 (Dawson 函数)。透明区的 k 现在为零，不再有洛伦兹拖尾 (330 nm 吸收带在 550 nm 处曾给出 k ≈ 0.008)；这对把 n k 表交给 outcouple --nk 很重要。--lineshape lorentz 保留旧行为。
- **refractive --td-shift**：所有激发态能量整体平移 (例如实测吸收峰减计算吸收峰)。
- 测试 tests/test_v145.py (数值 Kramers–Kronig 检验、求和规则、透明区 k)。

## v1.90.1 (界面版本)
- cg-backmap：--ff-top、--expand 进常用参数并标「(新)」；选好薄膜帧后自动填入同目录 (或上一级) 的 topol.top；--ff-top 的文件选择器只列 .top。
- gsp：--charges 的文件选择器加 itp / Gaussian 输出过滤。
- theta、refractive：--fit-atoms、--max-rmsd 进常用参数并标「(新)」；叠合偏差过大的报错在错误面板里给出“填 --fit-atoms / 放宽 --max-rmsd”并可直接跳到该参数。
- 所有命令窗口：输出中的“[警告]”行标红；reorg-decomp 检测到中性与离子极小点构象不同时，在结果顶部给出醒目提示。
- 测试 tests/test_gui_v1901.py。

## v1.90.0 (用真实力场文件回映射；柔性分子取向)
- **cg-backmap --ff-top**：分子 itp 不含原子类型时，从全原子 topol.top 读取 [ defaults ] / [ atomtypes ] (自动去掉其中的 #include 行)；运行前检查未定义的原子类型。**--expand F**：把粗粒化薄膜横向及衬底以上按 F 放大 (例如 (ρ_CG/ρ_全原子)^(1/3))，便于原子放下。
- **回映射运行流程**：先做软核能量最小化 (分子间为软核 LJ、不带电荷，原子重叠不会产生无穷大的力)，再做完整最小化和弛豫。弛豫时去除薄膜 (索引组 FILM) 的质心运动：之前被冻结衬底推开时，整片薄膜会以约 2 Å/ps 漂移。
- **gsp**：--charges 接受 RES=文件.itp；薄膜厚度和内部区域逐帧确定 (各帧之间整体移动的薄膜不再被当作一片很厚的膜)。
- **refractive / theta --film**：新增 --fit-atoms (用刚性核心确定柔性分子的取向，例如 1-24) 和 --max-rmsd。
- **reorg-decomp**：离子与中性分子构象不同 (RMSD > 0.5 Å 或 λ > 2 eV) 时给出警告：此时简谐分析不成立，请从中性几何重新优化离子，或用四点能量法。
- 测试 tests/test_v139.py。

## v1.89.1 (界面版本：重新分类与统一命名)
- **菜单重新分类**：按“要得到的结果”分为 7 个领域，每个领域一个菜单和一种颜色：结构与建模 → 电荷输运 → 发光与激发态 → 薄膜与形貌 → 器件与光学 → 计算作业 → 汇总与对比。原来混在“薄膜与器件”里的成膜、取向、Tg、位点能、薄膜迁移率单独成为「薄膜与形貌」；出光、折射率、光电导、稳定性留在「器件与光学」；筛选、基准、文献对比归入「汇总与对比」。
- **菜单栏**：文件 / 编辑 / 视图 / 结构与建模 / 电荷输运 / 发光与激发态 / 薄膜与形貌 / 器件与光学 / 计算作业 / 汇总与对比 / 窗口 / 帮助。原「构建」并入「结构与建模」顶部；原「计算」「任务」合并为「计算作业」(Gaussian / ADF、批量作业与扫描、流程图、任务管理器、程序路径)；原「分析」成为「汇总与对比 → 读取已完成的计算」。快捷键不变。
- **分组按目的命名**：如「能级与重组能」「转移积分」「晶体迁移率」「瞬态局域化与能带」「动态无序与固态极化」「激发态计算」「激发态性质」「发光速率 (TADF / 磷光)」「蒸镀成膜 (全原子)」「粗粒化成膜」「玻璃化温度」「位点能与能量无序」「薄膜迁移率」等；每个命令只在一个分组中。
- **统一命名**：成对的命令统一为「对象：生成输入 / 读取结果」，迁移率模型统一为「迁移率：…」，转移积分统一为「转移积分：…」；命令名不再与交互页面重名。交互页面显示新名称 (如“重组能分解与黄昆因子”“瞬态局域化与能带理论”“基准与可信度诊断”)，项目文件与设置不受影响；查找功能 (Ctrl+K) 仍能用旧名称找到。全部新名称都有对应英文。
- 提示文字中的菜单路径同步更新 (如“计算作业 → 程序路径设置”)；用户手册的界面一节重写。
- **粗粒化接入 (v1.89.0)**：cg-lj 进入「粗粒化成膜」，排在 cg-ibi 前并标“推荐”；cg-ibi 改名“粗粒化非键表格势 (IBI，旧版 GROMACS)”。cg-lj 自动填入 cg-map / cg-bonded 的文件；结果视图显示最佳一轮的全原子与粗粒化 RDF、密度随迭代的变化，并把拟合后的 itp 与 nonbond_params.itp 记下，film-setup 勾选 --cg 时自动填入。cg-speedup 在全原子 MSD 指数 < 0.7 时提示“全原子是玻璃态，时间标度因子不可用”，不再自动填 --speedup。cg-backmap 的 --max-conf、--k-best 放进常用参数并标「(新)」，结果中显示首轮与最终的重叠分子数。
- 测试 tests/test_gui_menus.py、tests/test_gui_v1891.py。

## v1.89.0
用 Skj 提供的 TAPC 全原子 MD (400 分子，300 K，ρ = 1.013 g/cm³) 实际跑通了整条粗粒化链：cg-map → cg-bonded → 非键拟合 → 粗粒化体相 MD → 降温求 Tg → 蒸镀成膜 (200 分子，约 9 分钟) → 回映射。发现并修正：
- **新命令 cg-lj**：新版 GROMACS (Verlet 方案) 不能用 cg-ibi 的表格势，而 −kT ln g 的 12-6 拟合几乎没有吸引 (TAPC：ε ≈ 0.001 kJ/mol)，无法用于有真空表面的蒸镀。cg-lj 直接迭代 12-6 参数 (σ 对齐 RDF 接触位置，ε 对齐第一峰与 1 bar 密度)，自动调用 GROMACS 跑短 NPT；输出 nonbond_params.itp 和带同类对参数的 CG itp (衬底作用走组合规则)。TAPC：第 2 轮密度 1.014 g/cm³ (全原子 1.013)，每轮约 50 s。`--state2 T:ρ` 可加第二个全原子状态点约束内聚。
- **cg-speedup 玻璃态检查**：全原子 TAPC 在 300 K 是玻璃 (MSD ∝ t^0.25)，扩散比 (≈ 6600) 没有意义；现在会提示，并不再建议 --speedup。
- **cg-backmap 避免碰撞**：碰撞的分子会改试珠子 RMSD 次优的若干构象 (`--k-best`)，构象库默认 2000 个 (`--max-conf`)。TAPC 薄膜：碰撞分子 52 → 0，珠子 RMSD 平均 0.76 Å。
- film-setup：按 Tg 换算后的温度保留一位小数；--cg 时结束提示改为 cg-backmap。film-run 粗粒化完成后提示回映射。cg-ibi 的提示指向 cg-lj。
- 测试 test_v138 (cg-lj 迭代方向与收敛、第二状态点、玻璃态判断)。

## v1.87.1 (界面版本)
- cg-speedup、cg-backmap 进入「粗粒化」，gsp 进入「薄膜」，tsl 进入「无序与形貌」。
- 结果视图：cg-speedup 显示时间标度；cg-backmap 列出各物种分子数与构象数、RMSD 与原子重叠，并提示下一步；
  gsp 显示表面电势斜率、P_z 与偶极取向序 (含符号说明)；tsl 列出计算与实测峰温、半高宽、初始上升法能量，
  并给出反推的高斯无序 σ；refractive 的色散图加入 k_o(λ)、k_e(λ) 第二坐标轴。
- 自动填入：film-setup 勾选 --cg 后自动填入 cg-bonded 的 itp、cg-map 的 _mapping.json、cg-ibi 的 nonbond_params.itp
  与 cg-speedup 的时间标度；回映射弛豫后的 relax.gro 自动填入 theta、refractive 的 --film。
- film-setup 的 --cg、--nonbond、--dt、--speedup、--tg-exp、--tg-model 与 refractive 的 --td、--gamma、--e-bg 放进常用参数并标「(新)」。
- 测试 tests/test_gui_v1871.py。

## v1.87.0
- **粗粒化蒸镀成膜** (`film-setup --cg`)：用 cg-map / cg-bonded / cg-ibi 得到的粗粒化分子沉积薄膜。`--guest-itp` / `--host-itp` 给粗粒化 itp，`--guest-geom` / `--host-geom` 给 `_mapping.json`；`--nonbond` 把 cg-ibi 的 `[ nonbond_params ]` 写进 topol.top；mdp 不含电荷与约束，默认步长 10 fs。粗粒化表面松弛更快，可缓解全原子蒸镀分子过于平躺的偏差。film-run 用法不变。
- **按 Tg 换算温度** (`film-setup --tg-exp --tg-model`)：衬底温度与降温终点按实验的 T/Tg 换算到模型中 (全原子与粗粒化都可用)，让模拟的表面迁移能力与实验相当。
- **粗粒化时间标度** (`cg-speedup`)：同温度下粗粒化与映射后全原子轨迹的质心扩散之比 s = D_CG/D_AA；`film-setup --cg --speedup s` 报告每批相当于多少全原子时间。
- **回映射到全原子** (`cg-backmap`)：每个粗粒化分子从全原子构象库 (`--library` MD 帧，或单一几何) 中选与珠子最吻合的构象并叠合；保留衬底；写出 backmap.gro、topol.top、能量最小化与弛豫 mdp、运行脚本 (`--run` 直接调用 GROMACS)。之后 theta、refractive、film-sites 可直接用于结果。
- **由激发态得到 n(λ) 与吸收 k(λ)** (`refractive --td`)：读 TD 输出的激发能与跃迁偶极 (自动旋转到极化率坐标系)，按洛伦兹振子求和，激发态未覆盖的静态 α 用一个背景振子表示；按薄膜取向 (--film / --S / --theta) 分别给出面内 n_o、k_o 与面外 n_e、k_e，可与椭偏直接对照；`--write-nk` / `--write-nk-e` 写出含 k 的表供 outcouple 使用。凝聚相中强吸收带因局域场红移，这一效应自然包含在内。
- **自发取向极化与表面电势** (`gsp`)：由沉积薄膜 MD 帧和力场电荷计算 P_z (mC m⁻²)、偶极取向度 ⟨μ_z⟩/⟨|μ|⟩、表面电势斜率 (mV/nm，用电子介电常数 ε_r ≈ n² 屏蔽) 和本膜厚的表面电势 (两种方法：内部偶极、电荷分布两次积分)，以及 P_z 的深度分布；`--film-dir` 直接读 film-setup 目录中的电荷。可与开尔文探针测得的巨表面电势对照，用于判断注入势垒偏移与界面电荷积累。
- **热释光 (TSL) 曲线** (`tsl`)：由计算的位点能 (film-sites / site-disorder 输出，平滑直方图，保留非高斯带尾) 或高斯 σ 得到态密度；输运能级模型 + 多次俘获与复合，模拟低温激发、等待、恒速升温的发光曲线，给出峰温、半高宽、初始上升法表观激活能；`--exp` 叠加实测曲线并由实测峰温反推等效高斯 σ。比单个 σ 更严格地检验计算的无序。
- cg-bonded 写出的 itp 中 nrexcl 改为 3 (cg-ibi 的势只描述分子间作用)。
- 测试 test_v134 (粗粒化成膜、温度换算、时间标度、回映射)、test_v135 (refractive --td)、test_v136 (gsp)、test_v137 (tsl)。

## v1.85.2 (界面版本)
- **论文多面板图** (文件 → 论文多面板图…，新模块 figpanel.py)：把几张结果图按顺序排成组图，自动加 (a)(b)(c) 标号，
  按期刊单栏 8.5 cm / 1.5 栏 11.4 cm / 双栏 17.8 cm 宽度排版 (高度按图片比例)，可预览，导出 300–1200 dpi 的 PNG、TIFF 或 PDF。
  命令窗口的图片栏新增“加入多面板图”，可一键加入“最近的结果图”。
- **常见问题** (帮助 → 常见问题…)：13 个常见问题，可搜索，每条附一个直接操作的按钮；重点是计算结果怎样与实验比较
  (迁移率偏差排查、方法选择、ΔE_ST 起始值、晶向对应、薄膜帧数与盒子、MD 的 Tg 偏高、IP/EA 与 UPS/CV)。
- 测试 tests/test_gui_figpanel.py，tests/test_gui_guide.py 增加常见问题部分。

## v1.85.1 (界面版本)
- **引导式流程** (帮助 → 引导式流程…，工具栏“引导”)：按想和实验比较的量选目标 (单晶迁移率、无定形薄膜 TOF / SCLC 迁移率、
  TADF 发光、OLED 出光与 EQE、玻璃化温度、IP / EA 能级)，按顺序列出各步、每步做什么和“打开”按钮；输出文件夹中已有的
  结果自动勾选，也可手动勾选 (记在设置中)，第一个未完成的步骤标为“下一步”。每个目标都写明怎样与实验量比较
  (如 77 K 光谱起始差、TOF 的 Poole–Frenkel 斜率、DSC 与 MD 降温速率差异、UPS 起始值与 σ)。
- **粗粒化与力场电荷**：ff-charges 进入「力场与 MD 准备」，cg-map、cg-bonded、cg-ibi 进入新分组「粗粒化」。cg-map 列出珠子表；
  cg-bonded 列出键长 / 键角参数，双峰分布提示改用表格势；cg-ibi 画出目标 g(r)、U(r) 与各轮 RDF 偏差，并提示是否可以停止。
  cg-map 的输出自动填入 cg-bonded、cg-ibi，cg-ibi 运行后窗口自动准备好下一轮 (--state)。
- 位置参数也可显示字段提示。测试 tests/test_gui_guide.py、tests/test_gui_cg.py。

## v1.85.0
- **力场电荷写入 itp** (`ff-charges`)：读 Gaussian 输出 (ESP / CM5 / Mulliken) 或每行 "元素 x y z q" 的原子电荷文件，按键连图
  同构对应到 itp 原子 (计算的原子顺序不必相同)，对称等价原子取平均，可缩放 (`--scale`)，总电荷取整 (均匀平移)，并比较新电荷
  与 QM 的偶极；写出新的 itp，其它行与注释保持不变。依赖中加入 networkx (md-setup 原本就需要)。测试 test_v131。
- **粗粒化模型第一步** (`cg-map`、`cg-bonded`、`cg-ibi`)：
  - `cg-map`：自动映射 (每个环 1–3 个珠子，其余重原子按键连图每 ≤ 4 个一组，氢跟随重原子) 或映射文件；把全原子 MD 帧映射为
    粗粒化帧 (质心)。
  - `cg-bonded`：由映射后的键长、键角分布做玻尔兹曼反演，给出谐振参数 (双峰分布会标出)，写出粗粒化 itp 与分布图。
  - `cg-ibi`：珠子 RDF 的迭代玻尔兹曼反演 (可加压强线性修正)，每个珠子类型对写出 GROMACS 表格势，并给出 12-6 LJ 拟合
    (`nonbond_params.itp`，适用于不支持表格势的截断方案)。每次迭代：运行粗粒化 MD → `cg-ibi --state … --current …`。
  测试 test_v132、test_v133。下一步：粗粒化气相沉积与反映射。

## v1.83.1 (界面版本)
- **出错时告诉你怎么办** (新模块 errorhelp.py)：把报错与失败命令的输出归纳为“原因 + 下一步”，并给出可一键执行的操作：
  转到需要填写的参数 (自动展开、定位并标红)、打开报错中提到的页面、打开程序路径设置、打开结构文件、复制 pip 安装命令、
  打开输出文件夹。覆盖缺少必填参数、参数格式不对、选项依赖、外部程序未找到、缺少 Python 模块、量子化学计算未正常结束、
  虚频、SCF 不收敛、内存不够、文件编码、写入权限、文件不存在、位点能与耦合来自不同轨迹、原子顺序不一致等情况。
  命令窗口缺少必填参数时直接定位到该输入框，不再弹窗。
- **字段提示**：部分参数旁显示一行说明 (如 film-kmc 的 --lam-split “留空则取 film-lambda 的 λ1、λ2”、film-kmc-mc 的 --direction)。
- **film-kmc-mc --carrier both**：双极输运与复合表 (μ 空穴 / 电子、复合次数、γ、γ/γ_L)，顶部显示 γ/γ_Langevin 与激子形成位置，
  俘获半径大于库仑截断时提示增大 --tile；--k-rec、--lam-electron 放进常用参数。
- **二面角扫描与拟合**：torsion-gen、torsion-fit 进入新分组「力场与 MD 准备」；torsion-fit 结果区列出极小值、布居与势垒，
  itp 行可一键复制，势垒低于 10 kJ/mol 时提示构象无序。
- 测试 tests/test_gui_v1831.py。

## v1.83.0
- **二面角扫描与力场拟合** (`torsion-gen`、`torsion-fit`)：
  - `torsion-gen 结构 --atoms i,j,k,l`：写出 Gaussian 柔性扫描输入 (默认每 10° 一个点，共 36 个点)。
  - `torsion-fit --qm 扫描.log --atoms i,j,k,l [--mm 去掉该项的力场能量表]`：由每个优化点的几何算二面角，拟合傅里叶项
    (≤ 5 项时同时给出 RB C0…C5)，写出可直接放入 itp 的 `[ dihedrals ]` 行 (函数 3 或 9)；给出势垒、各构象的玻尔兹曼布居与
    柔软度提示。力场的扭转项决定 MD 薄膜中的构象分布，进而影响位点能无序、转移积分分布和光谱展宽。也接受 φ、E 两列表格
    (其他程序的扫描结果)。测试 test_v130。

## v1.82.0
- **空穴与电子同时输运并复合** (`film-kmc-mc --carrier both`)：在计算薄膜上同时放入等量的空穴和电子，异号相吸、同号相斥
  (最小像，截断默认取半个盒长)。电子与空穴到达相邻分子即复合 (或按 `--k-rec` 给定的速率复合)，复合后在随机空位重新放入
  一对，浓度保持不变 (稳态注入)。输出空穴、电子各自的迁移率，复合系数 γ = R/(n_h n_e)，它与 Langevin 值
  e(μ_h + μ_e)/(ε₀ε_r) 之比 γ/γ_L (OLED 复合效率和电荷平衡的关键量)，以及激子在哪种分子上形成 (按“空穴所在分子 /
  电子所在分子”分类)：主客体薄膜中可以直接看出复合发生在客体发光分子上还是主体上。库仑俘获半径超过截断时给出提示。
  电子重组能可用 `--lam-electron` 单独给出。
- **一键批处理可选 mlj2** (`film-workflow --rate mlj2`，可加 `--lam-split`)：`film-kmc --rate mlj2` 在没有 `--lam-split`
  的物种上自动使用 `--lambda-json` (film-lambda) 中的四点法 λ1、λ2，并打印所用的 λ2/λ1。
- 测试 test_film_kmc_bipolar：无库仑时一对载流子的 μ 与单载流子精确解一致 (2%)；ε_r = 3 时 γ/γ_L 为 1 的量级；有限复合速率
  的复合次数少于相遇即复合；含 10% 双重陷阱客体的薄膜中多数激子形成在客体上；命令中英文输出；mlj2 从 film-lambda 读取
  λ1、λ2 与显式 --lam-split 结果相同；film-workflow 把 --rate mlj2 --lam-split 写进批处理。

## v1.81.1 (界面版本)
- **薄膜折射率** (refractive)：命令窗口把 --film、--e0、--lam、--profile、--write-nk、--write-nk-e 放进常用参数，新参数标「(新)」；
  结果区画出色散 n_o(λ)、n_e(λ) 与深度分布 n_o(z)、n_e(z) 两张图，顶部显示 550 nm 附近的 n_o、n_e 与 Δn。
- 测试 tests/test_gui_v1811.py。

## v1.81.0
- **折射率色散与深度分布** (`refractive`)：
  - `--e0 振子能量/eV --lam 380:800:20`：单振子模型 α(ω) = α(0)/(1 − (ħω/E0)²) 给出 n̄、n_o、n_e、Δn 随波长的变化，可直接
    与椭偏测量的 n(λ) 对照；E0 取第一个强吸收附近，只适用于吸收边以下。
  - `--write-nk` 在给出 `--e0` 时写出 n_o(λ) 表，`--write-nk-e` 写出 n_e 表 (供 outcouple 使用)。
  - `--film 薄膜.gro --profile 层厚/Å`：沿薄膜法向分层给出局部数密度、n_o、n_e、Δn (写出 `_profile.csv`)，用于观察表面层与
    沉积过程中取向随深度的变化。测试 test_v129。

## v1.80.1 (界面版本)
- **多载流子库仑 KMC** (film-kmc-mc)：结果区用表格列出各浓度的载流子数、μ (库仑 ± 误差)、μ (仅互斥) 与平均场 μ，顶部显示单载流子 μ
  和最高浓度下库仑 / 仅互斥的比值 (偏离 1 超过 20% 时醒目提示)；曲线图照常显示。--lam-split、--direction 放进常用参数。
- **自动填入**：film-lambda 运行后，film-kmc 的 --lambda-json 自动填为它的结果；film-kmc、film-network、film-kmc-mc 的 --lam-split
  自动填为各物种四点法的 λ1、λ2，并随所选载流子 (空穴 / 电子) 切换，用户自己填写的值不会被覆盖。--sites / --pairs 同样自动填入。
- 测试 tests/test_gui_v1801.py。

## v1.80.0
- **多载流子库仑 KMC** (`film-kmc-mc`)：在计算得到的薄膜网络上同时放入许多载流子，每个载流子显式跳跃，含位点互斥和库仑
  排斥 (最小像、截断、按 ε_r 屏蔽)，跳跃速率与 film-kmc 相同 (Marcus、Miller–Abrahams、MLJ、mlj2)。对一组载流子浓度
  n/N (默认 10⁻³–3×10⁻²，即 OLED 传输层和 SCLC 器件的范围) 给出三条曲线：显式载流子含库仑、显式载流子仅互斥、平均场
  μ(n)，并标出该电场下的单载流子精确值。由此可直接看出平均场 μ(n) 在什么浓度下可信、库仑排斥使迁移率降低多少。
  漂移速度取每个构型期望速度 Σk·Δx 的时间平均 (与实际位移同一平均值，低场下噪声小得多)，误差由时间分块给出；
  薄膜太小时自动取超胞，保证最低浓度下至少 8 个载流子。只计同号载流子 (不含双极复合)。
- 测试 test_film_kmc_mc：单载流子与精确解一致 (1%)；无无序时仅互斥的 μ = μ₁(1 − n/N)，平均场一致；库仑在高浓度显著降低 μ，
  ε_r → ∞ 时回到仅互斥；电子迁移率为正；mlj2 速率表与 film-kmc 一致；命令中英文输出。
- 界面：菜单「薄膜输运」加入该命令 (常用参数 --fractions、--field、--eps-r)，新功能导览加入 1.80 条目。

## v1.79.1 (界面版本)
- film-kmc、film-network 命令窗口把 --rate 与 --lam-split 放进常用参数，--lam-split 标「(新)」；选 mlj2 时在同一处填写各物种的 λ1、λ2。
- site-disorder、film-sites 命令窗口把 --multipoles (按残基的分布多极，一行可填多个 RES=FILE) 放进常用参数并标「(新)」。
- 新功能导览加入 1.78、1.79 条目。测试 tests/test_gui_v1791.py。

## v1.79.0
- **薄膜位点能使用分布多极** (`site-disorder`、`film-sites` 的 `--multipoles 残基=文件.punch`)：按残基读入中性分子的
  分布多极 (GDMA punch)，电荷代替中性电荷，偶极与四极按每个分子的取向加到永久电场与载流子处的电势中 (static 与 full 两种
  模式都适用；full 模式外层区的一阶诱导仍只用电荷)。用于偶极为零、无序主要来自四极的主体材料。测试 test_v128。

## v1.78.0
- **主客体之间正反向不同的跳跃速率** (`film-kmc --rate mlj2 --lam-split RES=λ1,λ2`，`film-network` 同样可用)：四点法的两半
  重组能 λ1 (失去电荷后中性态弛豫) 与 λ2 (得到电荷后离子态弛豫) 不相等，说明有效振动模在中性和离子态频率不同。mlj2 给每个
  物种一个有效模 (ħω_N = ħω (λ1/λ2)^¼，ħω_C = ħω (λ2/λ1)^¼)，用位移–畸变谐振子的精确 Franck–Condon 因子和热分布计算
  “给体放电 + 受体充电”的振动谱，再与经典部分 (λ_out 与经典内重组能) 卷积。不同分子之间正向重组能为 λ1_i + λ2_j，反向为
  λ1_j + λ2_i，而不是其它模型中两者的平均。振动配分函数之比 (频率变化与零点能，相当于几 meV 的自由能) 对称地除去，速率
  与位点能严格满足细致平衡，零场精确解、外场稳态解和 KMC 都可直接使用。λ1 = λ2 时与有限温度 MLJ 相同。
  测试 test_rate_mlj2 (Franck–Condon 因子的 Poisson 极限与完备性、与 MLJ 一致、原始速率的配分函数比与零点能解析值一致)。
- 新参数的界面入口随下一个界面版本加入。

## v1.77.1 (界面版本)
- **激发态跟踪** (state-track)：运行后在结果区顶部醒目提示是否发生根翻转，发生时给出翻转步数和已写的重启输入；曲线图照常显示。
- **透热耦合** (diabat)：结果区用表格列出每种方法的透热态能量、Δq 与性质 (局域激发 / 部分电荷转移 / 电荷转移) 以及各透热耦合 |V|。
- **大尺度网络迁移率** (film-network)：表格列出各盒子长度的 μ 与外推值 μ∞，未收敛时提示加入更大的尺寸；
  薄膜一键批处理、位点能、耦合等命令写出的 _sites.csv / _pairs.csv 会自动填进 film-network 与 film-kmc 的输入框。
- **分布多极**：极化位点能页的「原子电荷」栏加入分布多极文件 (GDMA punch)，用于晶体极化与 MD 快照的位点能和固态能级 (电子–空穴对结合能中永久场的贡献相互抵消，不使用多极)，
  并在结果区显示多极总电荷、偶极和原子对应 RMSD；polar、morph 命令窗口把 --multipoles 列入常用参数并标「(新)」。
- 新功能导览加入 1.76、1.77 条目。测试 tests/test_gui_v1771.py。

## v1.77.0
- **分布多极** (`polar --multipoles`、`morph --site-energy polar --multipoles`，MD 快照同样适用)：读入中性分子以原子为中心的
  多极 (GDMA punch 文件，使用电荷、偶极、四极；位置为 bohr，除非文件中写明 Units angstrom)，按原子对应与最佳叠合转到每个分子
  的取向，在永久电场与环境电势中代替中性电荷 (静电项与交叉项)；载流子仍用 Δq 电荷。适用于偶极为零、位点能分布主要来自四极的分子
  (如 Mondal 2021 中的 TMBT)。程序打印多极总电荷、偶极与原子对应 RMSD。测试 test_v127 (球谐 → 笛卡尔四极逐项检验、场 = −∇φ、
  与等效点电荷的静电能一致)。

## v1.76.0
- **激发态跟踪** (`state-track`)：激发态优化按能量顺序跟踪“第 n 个根”，两个态交叉时根会换成另一个性质的态 (根翻转)，
  之后的 S1 / T1 结构、Stokes 位移和速率都建立在错误的势能面上。新命令用相邻两步激发矢量的重叠 |Σ c_ia c'_ia| 和最优匹配
  给出跨越交叉连续的态标签，指出发生翻转的步骤以及原来的态在新一步对应哪个根，并可用 `--write-restart` 在翻转前一步的
  结构上写出 `TD(root=m)` 的重启输入。也可读按顺序排列的多个输出 (扫描、MD 帧)。`--select` 在最后一组态中挑选最低、最低
  亮态、最亮、与参考态最匹配 (`--ref 文件:N`)、电荷转移数最大或最小 (`--fchk --frag`) 的态。输出 JSON、CSV 与能量–步数图。
- **局域激发 / 电荷转移的透热耦合** (`diabat`)：由同一个 TD 输出及其 fchk 构造各态的差分密度和态间跃迁密度 (TDA 形式)，
  用 Löwdin 原子布居得到片段电荷差 Δq 与点电荷偶极，分别按片段电荷差法 (FCD) 和广义 Mulliken–Hush 法 (GMH) 求透热态、
  透热能量和耦合，不需要额外打印跃迁偶极；也可读入完整的态偶极 / 跃迁偶极表。Δq 相同的透热态 (如两个局域激发) 在其子空间
  内再对角化，避免任意混合。`--ground` 给出与基态的耦合。两态时同时给出解析式结果。
- **大尺度随机网络** (`film-network`)：计算的薄膜只有几千个分子，迁移率随盒子大小变化 (深能级位点少、能量地形被周期边界
  重复)。新命令把薄膜的跳跃网络按 N × N (z 方向周期时 N × N × N) 平铺，位点能按测得的平均值、宽度和空间关联
  C(r) = a·exp(−r/ξ) 重新生成相关高斯随机场，耦合按物种对、跳跃距离和相对膜法线的取向重新抽取，用精确的零场主方程解
  给出 μ 随盒子尺寸的变化、外推值 μ∞ 与收敛判断，并与无关联能量的对照和原始薄膜比较。
- **测试只跑受影响的部分**：`python tests/run_all.py --changed 文件` 或 `--since 旧版本文件夹或 zip` 由模块导入关系和命令
  → 模块对应关系自动选出受改动影响的测试 (命令文件按改动的命令细分)，`--only` 指定测试，`--list` 只列出。`tests/golden.py`
  提供参考数据比较 (MOBILIS_UPDATE_GOLDEN=1 重写)；`pytest tests -m "not slow and not gui"` 也可运行全部测试脚本。
  新测试按功能命名：test_testmap、test_cli_docs、test_state_track、test_diabat、test_film_network。
- **命令参考自动生成**：`docs/COMMANDS.md` 与 `docs/COMMANDS_zh.md` 由 `python tools/gen_cli_docs.py` 从命令行解析器生成，
  列出每条命令的用途、用法和全部参数 (默认值、可选值、说明)；测试检查文件与程序一致。
- 新命令的界面入口随下一个界面版本加入。

## v1.75.0 (界面版本)
让 v1.69–1.72 新增的计算都能在界面里直接找到、填写和查看结果，并整理命令窗口。
- **菜单**：16 个新命令进入对应领域。电子结构加 multipole；激发态与能级加 ct-number、fmo-ratio；薄膜加 theta-calib；
  新分组「取向与形貌」(order、order-model、film-density、film-dipoles) 与「体相与玻璃化温度」(bulk-setup、bulk-run、
  tg-fit、tg-calib)；作业加 inline-geom；汇总与基准加 bench-ref (文献参考数据对比) 与 screen (分子筛选与排序)。
- **命令窗口**：必填参数在最上面，接着是「常用参数」(按每个命令最常改动的选项排序)，其余参数折叠在「其它可选参数」中；
  最近版本新增的参数标「(新)」；记住每个命令上次填写的值，可一键「恢复默认值」；运行结束后列出新写出的文件，
  「打开输出文件夹」按钮可用，多张图可用下拉框切换。
- **查找功能 (Ctrl+K)**：按中文名、英文名、命令名、参数名或关键词查找页面和命令，↑ ↓ 选择，回车打开。
- **新功能导览** (帮助菜单)：按版本列出新增功能，每项一个「打开」按钮。
- **IP/EA 页**：新增「EOM-CCSD 参考值」(读取 IP/EA-EOM-CCSD 输出并与 DFT 对比) 与「多层级 IP/EA 对比」两栏，
  自动使用本页已读取的重组能目录。
- **极化位点能页**：新增「电子–空穴对结合能」栏，直接使用本页的晶体、单体和电荷文件计算 E_bind(d) 曲线。
- 表单修正：列表默认值不再显示成 ['D']；数值参数不再误判为文件；无类型的位置参数带「浏览」按钮。
- 界面与引用文字只保留 Mobilis 需要调用的外部程序名。
- 测试 tests/test_gui_v175.py。

## v1.72.1
- 命令帮助中 ct-number 的说明去掉了其他程序名。

## v1.72.0
- **电子–空穴对结合能** (`polar --pair` / `--pair-only`)：晶体中两个分子分别带空穴和电子时，结合能随质心距离的变化
  E_bind(d) = E_静电 + E_诱导。线性响应下两个载流子的静电项与交叉项相互抵消，只剩两组电荷的直接库仑作用与诱导偶极的屏蔽；
  团簇半径以外的诱导按 +(1 − 1/ε)e²/R 补上 (ε 取 Lorentz–Lorenz 估计，CSV 中保留未补的团簇值)。给出屏蔽库仑拟合的有效
  介电常数；给出气相 IP、EA 时还给出 E_CT(d) = IE_固态 − EA_固态 + E_结合(d)。输出 `<out>_pairs.csv` 与 `_pairs.png`。
  测试 test_v125 (与总能量差的直接计算一致)。
- **高精度 IP / EA 与多层级对比** (`ipea --eom-ip --eom-ea --compare --ref`)：读 ORCA IP- / EA-EOM-CCSD 输出 (含 PNO 版本)
  的最低根作为垂直 IP / EA；`--compare` 把多个泛函的 reorg-gen 目录与 EOM 结果列在一张表中，并给出相对实验或参考值的偏差，
  `--out` 写出 CSV。测试 test_v126。
- 说明文字整理：更新说明、说明书和命令帮助中只保留 Mobilis 需要调用或读取的外部程序名。
- 新参数的界面入口随界面版本加入。

## v1.71.2
对照 Mobilis 2 论文稿核查程序时发现的问题：
- **film-kmc `--rate mlj0`**：T = 0 Jortner 速率不满足细致平衡，但零场精确解按满足细致平衡的方式把速率对称化，结果几乎
  等于有限温度 MLJ。现在 `exact_mobility` 拒绝不满足细致平衡的速率；mlj0 的零场迁移率张量 (以及两个对照和 μ(T)) 改为
  定态主方程的线性响应 (`linear_response_mobility`)，输出网络在无外场时的漂移速度，有场迁移率按 v(F) − v(0) 计算。
  20³ 格子 (σ = 60 meV，λ = 0.2 / 0.05 eV，ħω = 0.2 eV) 上 mlj0 的迁移率比 mlj 低 1.5–4.5 倍，而不是几乎相同。mlj、
  Marcus、Miller–Abrahams 的结果不变。
- **film-density**：跨 x / y 周期边界接触的空洞团簇改用并查集合并。以前一个空洞若跨边界同时接触另外两个，只会并上其中
  一个，最大空洞可能被低估。
- **tg-fit** 读 bulk-run 结果：优先读 bulk.json 旁未分箱的冷却曲线 (按 5 K 分箱)，不再只用 25 K 表；R²–T 窗口在温度范围
  内窗口太少时缩小到 范围/2.5 (取整数个点间距) 并给出提示；双曲线拟合加了边界约束，T0 落在数据端点时说明原因。对 bulk-run
  的 TAPC 表，R²–T 法现在给出 459 K (窗口 100 K)，以前无结果。测试 test_v124。

## v1.71.1
用真实分子 (mCP，GaussView 导出的 PDB) 测试时发现的易用性问题：
- **单分子结构支持 PDB** (`gaussian_io.read_pdb`)：reorg-gen、excited-gen、batch1-gen、omega-gen、hl-gen、bde-gen、shape 等所有读
  单分子结构的命令以及界面“打开结构”都可直接读 .pdb (GaussView、Avogadro、Chem3D 导出)。读第一个 MODEL 的 ATOM / HETATM
  记录，所有残基合成一个分子 (GaussView 会把一个分子拆成多个残基)；元素取第 77–78 列，没有时由原子名推断。hl-gen 以前只认 xyz，
  现在与其他命令使用同一个读取函数 (也接受 gjf、log、pdb)。
- **命令行错误只显示一行**：输入问题 (ValueError、文件不存在等) 显示为 `Error (命令): 原因`，退出码 2，不再打印 Python
  traceback；设置环境变量 `MOBILIS_DEBUG=1` 时保留完整 traceback。从 Python 中调用 `cli.main([...])` 时异常照常抛出。
- **tlt 的输运区间检查** (`tlt --lam λ` 或 `--diagnose diagnose.json`)：与界面的方法适用性 (methodgate, v1.69) 相同的判据；
  电荷局域 (2|J|/λ < 0.6，用与 diagnose 相同的基准缩放 EHT 耦合) 时警告 TLT 不适用、建议改用跳跃 / KMC，边界区给出提醒。只警告，
  TLT 照常计算；两者都未给出时提示可以检查。测试 test_v123。

## v1.71.0
对标五篇论文 (Scherer AEM 2024、Lin npj 2021、Lin Front. Chem. 2021、Markina AEM 2021、Mondal Chem. Phys. Rev. 2021)
新增的描述符、筛选与基准层 (说明见 docs/USER_MANUAL.md 末节)：
- **Tg 拟合** (`tg-fit`，模块 `tgfit.py`)：从 ρ(T) (bulk-run JSON、GROMACS xvg、CSV) 用双直线、R²–T 山顶法 (窗口 a，默认
  200 K) 与 Patrone 双曲线三种方法求 Tg，残差 bootstrap 误差与作图。`tg-calib`：多个分子的 Tg_exp = a + b·Tg_sim 线性校准，
  给出留一法误差 (MD 冷却速率下模拟 Tg 通常偏高 50–100 K)。
- **取向序参数** (`order`，模块 `filmorder.py`)：长轴、短轴与平面法向沿 z 的 S = ½⟨3cos²θ − 1⟩，深度分布，可去除表面层。
  `order-model`：拟合 Scherer 速率模型 S(T) = [S_f + ηS_u]/(1 + η)，η = A·exp(−ΔU/kT)，并预测其他沉积速率下的 S。
- **多极矩** (`multipole`，模块 `multipole.py`)：从 Gaussian log (电子密度) 或电荷求偶极与 Buckingham 四极矩 (质心、主轴、
  Qπ = Θ_法向)；`film-dipoles`：薄膜中每个分子的偶极与取向、净偶极。
- **CT 数** (`ct-number`，模块 `ctnumber.py`)：Löwdin CT 数与参与数 (fchk + TD log，给定给体 / 受体片段)，ΔE_ST
  与近简并三重态规则；`fmo-ratio`：前线轨道比值 (负数写成 `--donor=-5.5,-1.0`)。
- **屏蔽 ω 调参**：`omega-gen --eps --eps-inf` 写通用 PCM；`omega-read --j-form l1` 使用 |J_IP| + |J_EA|。
- **规则筛选** (`screen`，模块 `screen.py`)：对 JSON / CSV 结果按规则筛选与排序，预设 `tadf-single-layer`、`trap-free-film`；
  未知量只在 `--strict` 下判为不通过。
- **文献基准数据** (`bench-ref`，模块 `benchref.py`)：Mondal 2021 表 I–III (表 II 丢失的符号已按一致性恢复，残差 ≤ 0.01 eV)、
  Scherer 2024 表 1、Lin 2021 CzDBA；写出参考表，并把你的结果与实验和文献模拟比较。
- **固态能级表** (`site-disorder --gas RES:IP=…,EA=… --onset-k 2`)：按 Mondal 2021 表 II 给出静电与诱导偏移、平均能级、σ
  与起始值 IE − kσ / EA + kσ，可直接与 UPS / PESA / IPES 比较；JSON 中新增 `levels`。
- 新命令暂未接入 GUI。测试 test_v117–test_v122。

## v1.70.1
- **热无序引起的位点能均值偏移** (`site-disorder --reference 参考结构.gro`)：用同一模型计算参考结构 (如能量最小化的晶体或
  0 K 薄膜) 的位点能，按残基给出 Δ⟨E⟩ = ⟨E⟩_MD − ⟨E⟩_参考 及两者的宽度。整体平移不改变单组分薄膜的迁移率，但影响陷阱深度、
  注入势垒与实验 IP / EA 的比较。
- **双系综外重组能** (`film-lambda --charged-sites --charged-mol`)：读一个分子带电的 MD 帧的位点能，对带电分子 `--shell` Å 内的
  近邻给出 λ_2ens = ⟨ΔE⟩_带电 − ⟨ΔE⟩_中性，与中性 MD 的线性响应 λ_LR = ⟨δΔE²⟩/2kT 比较，并给出第一壳层质心距离的变化；
  相差超过 20% 时提示环境响应非线性 (如第一壳层收缩，Landi 等 J. Mater. Chem. C 2025)。带电 MD 需要用户自己运行。
- **实验条件预设** (`film-workflow --preset tof-typical sclc-oled`)：TOF 1 与 3 μm、1e5–1e6 V/cm；SCLC 100 与 200 nm、
  ε_r 3.0、势垒 0.2 eV；只填未显式给出的参数，并在需要时设 `--z-period auto`。
- **跳跃—离域区间** (迁移率方法对比页，模块 `compare.py`)：给出跳跃极限 (FGR / MLJ / Marcus 中可用的第一个) 与离域极限
  (CEDS / TLT) 构成的数值区间；有诊断 (`--uq`) 概率时给出按概率加权的对数平均，并注明只是决策参考、不是预测值。不使用经验插值
  公式 (PCCP 2017 的综述未给出混合规则)。CSV 导出包含区间。测试 test_v116。

## v1.70.0
贴近实验的可观测量：
- **同位素效应** (新命令 `isotope`，模块 `isotope.py`)：读中性 / 离子的频率计算 (fchk、Gaussian log、ORCA hess，与
  `reorg-decomp` 相同)，按 Born–Oppenheimer 近似保持 Hessian 与位移 Δx 不变、只换原子质量，重新对角化质量加权 Hessian 后
  把 Δx 投影到新的简正模，得到取代分子的 (ω, S)；所有模式重新混合，不需要手工挑选 "C–H 模"。输出各温度下量子核隧穿 (FGR)
  速率比 k(取代)/k(天然)、迁移率比 μ(天然)/μ(取代)、同位素效应 (%)，Marcus 比值恒为 1 (λ 与质量无关)；`--cif` 给出晶体迁移率。
  取代方式 `--sub`：`D`、`T`、`13C`、`15N`、`18O`、`34S`、`37Cl`，位点 `D@aromatic` / `D@alkyl` / `D@N` / `D@O` / `D@S`，
  原子序号 `13C@1,3,7-12`，指定质量 `X@5=2.5`，用 `+` 组合 (如 `D@alkyl+13C`)，可一次比较多种 (全氘代与部分氘代)。
  逐模贡献表：把天然分子的每个模式换成取代分子中重叠最大的模式，给出 Δln k，标出强混合模式，并与完整计算比较。
  `--write-modes` 写出取代分子的模式文件，可直接用于 `tunneling --modes` 与 `kmc --rate fgr`。
  未包含：两个势能面之间的频率变化与 Duschinsky 转动、零点振动对晶格与转移积分的影响、非谐性。测试 test_v114。
- **μ 随载流子密度的导出** (`film-kmc`，模块 `filmsclc.py`)：SCLC 计算已有的 μ(F, n) 表写入 `<out>_mu_n.csv`
  (n/N、n / cm⁻³、F、μ、Einstein 增强因子 g(n))，最高电压下器件内的 n(x)、F(x)、μ(x) 写入 `<out>_mu_n_profile.csv`；
  `--sclc-fracs` 指定密度网格。平均场 + 位点排斥，不含载流子间库仑作用与掺杂离子的额外无序，n/N 超过约 0.05 只作趋势参考。
- **单重态比例** (`outcouple --singlet-fraction`，可用逗号给出多个值扫描)：带 `--tadf` 时进入激子动力学；不带 `--tadf` 时按荧光
  发光体处理 (χ = 单重态比例)。JSON 中记录速率与比例，`eqe-series --singlet-fraction` 可对整个系列重新计算 η_激子。
  默认 0.25，结果与以前相同。测试 test_v115。

## v1.69.0
结果可信度与方法选择：
- **诊断作为前置步骤，不适用的迁移率方法置灰** (模块 `methodgate.py`、`gui_bench.py`)：工具栏新增“诊断传输机制”。打开 CIF
  后按钮高亮为“① 诊断传输机制”；诊断 (diagnose，可带热涨落与 `--uq` 区间概率) 完成后，电荷传输 → 迁移率模型 菜单中的每个方法
  标为 ✓ 适用 / ⚠ 边界 / ✗ 不适用，不适用的置灰；诊断窗口逐个列出理由 (2|J|/λ、σ_J/|J|、P(适用区间)、层间耦合等)。
  规则：有 `--uq` 时按适用区间的概率 (≥ 0.9 适用，≥ 0.1 边界，否则不适用)，否则按 diagnose 的阈值 (2|J|/λ < 0.6 跳跃，
  0.6–1.5 未定，≥ 1.5 TLT / 能带)；J_max > 2k_BT、层间耦合弱 (三维张量)、σ_J/|J| > 1 (单一 J 的速率) 把“适用”降为“边界”。
  可选“两种载流子 / 仅空穴 / 仅电子”；方法对所选的全部载流子都不适用时才置灰。从命令面板或模块总览打开不适用的命令时
  先给出理由并询问；勾选“仍然允许使用不适用的方法”即可解除。迁移率 (Marcus) 页顶部显示诊断结论，不适用时“计算迁移率”
  与“运行 KMC”按钮置灰。打开新结构时诊断自动清除。
- **基准/诊断面板** (新页面，模块 `benchpanel.py`；命令 `bench-summary`)：自动扫描结果文件夹中的 diagnose JSON、
  `compare-ti --csv` 对比表、`ceds al` 状态文件与 `kmc-validate` CSV，生成一张 2×2 汇总图：(a) EHT×k 对 DFT 的 J parity 图
  (Pearson r、比例因子 k、标定后平均相对误差)，(b) GP 曲面 σ_V 的 95% 后验区间，(c) KMC 对无规行走精确解 (对数坐标，统计误差)，
  (d) 输运区间概率与 2|J|/λ 的 90% 区间；缺少某类数据时显示内置四晶体基准与谐振声子 ±15% 作为参照。导出 PNG / PDF / SVG
  与误差表 CSV；页面左侧列出并五苯 / 红荧烯回测 (原来只在更新日志中)。面板内可直接运行 compare-ti 与 KMC 自检。
- “迁移率方法对比”页的适用性判断改用与 diagnose 相同的阈值 (2J/λ < 0.6 跳跃适用，0.6–1.5 边界，≥ 1.5 跳跃不适用；
  TLT 在 0.6–1.5 内为边界)，原来为 0.3 / 1.0。
- `compare-ti --csv`：写出 EHT / Gaussian / ADF 对比表。测试 test_v112。
- 诊断窗口关闭时只隐藏；诊断在后台运行期间关闭窗口不再报 TclError (invalid command name …treeview)。

### Θ 校准、EHT 比例与修正
- **Θ 校准** (`theta-calib`，模块 `thetacalib.py`)：用同系列有实验 Θ 的发光分子校准蒸镀 MD 的 Θ。按序参数 S = 1 − 3Θ/2，
  默认 S_exp = k·S_calc (Θ_cal = 2/3 + k(Θ_calc − 2/3)，保持各向同性，1 个参照即可)，`--model linear` 拟合 S_exp = a + b·S_calc
  (≥ 4 个参照)；留一法误差作为校准值的不确定度，Spearman ρ；取向饱和、留一法误差相对实验分布不够小时给出提示；
  `--write-dir` 为每个分子写出 `<名称>_theta_cal.json` 供 `outcouple --theta-json` 读入。
- **统一的 EHT 耦合比例** (`--eht-scale`，模块 `ehtscale.py`)：`tlt`、`kmc`、`ceds` (内置 EHT 曲面) 共用 `--eht-scale 1|bench|k|k_h,k_e`。
  默认 1 与以前的结果相同；`bench` 乘 k_h = 2.87、k_e = 2.14，即 `diagnose` 一直使用的、由四晶体 B3LYP 基准标定的比例。
  `diagnose` 的报告注明表中 J 为 EHT × k，并记录未缩放的 J (`J_hole_eht`、`J_electron_eht`)。
- 修正：`hyperfluor --seed`、`color --gamut` 与 `device-diagram` 的 emitter / host 参数缺少帮助文本 (tests/test_v35 在 1.68.0 上失败)。
- `examples/test_run/expected_output` 用 1.69.0 重新生成 (原来的期望输出早于 v1.49 的有限温度 MLJ 速率，比较时报告 441 处差异)。
- 测试 test_v113。

### 文档 (同一版本)
- **教程体系** (`docs/tutorials`)：README 增加“五分钟纯内置体验”、“按任务找教程”、教程依赖总图 (Mermaid + 文字表) 与每篇
  “演示文件可跑通的步骤 / 需要真实计算的步骤”两栏；每篇开头加“前置 / 外部程序 / 产出给后续教程”，末尾加“检查点”
  (演示文件的数值在 1.68.0 上实测)。
- 新增 `命令依赖等级.md` (🟢 纯内置 / 🟡 免费程序 / 🔴 商业程序) 与 `基准与验证.md` (KMC 精确解、EHT/ZINDO 与 B3LYP 耦合、
  并五苯 Δ-学习曲面回测、TVCF 态求和、薄膜精确解)。
- 教程 01：跨平台注意事项 (路径、`.bat` / `.sh`、GBK 控制台、WSL 的 bash.exe)；wheel 文件名改为 1.68.0；`--lang` 的位置。
- 教程 02：修正 `mobility --path pen_dimers` 为 `mobility --dimers pen_dimers`；说明 EHT 与 DFT 耦合的比例。
- 教程 04：写明 `tvcf_demo` 覆盖第 2–4 步，PySOC 表格、高精度能量与 HT 在教程 07。
- 教程 05：`--mass 1.5` 是配合演示表格的示例值。教程 08：`aggregate --conc` 随机稀释模型的适用边界。
- 教程 09：新增第 3.1 节“跳跃模型不适用时转入 TLT”(`ceds traj` 已含 TLT 迁移率；EHT 与 DFT 耦合曲面；`ceds al`；
  无 GROMACS 时的 `ceds md --source eht` 最小示例与实测值)。
- 教程 10：新增第 3.1 节“Θ 的校准”(序参数 S = 1 − 3Θ/2，S_exp ≈ k·S_calc，留一法误差，校准脚本) 与第 6 节“常见异常与处理”。
- 教程 11：`--export-dimers` 与 `--calib-pairs` 的关系、校准的拟合方式；`--r-dd` 与绝对固态 IP/EA 分开写；新增第 6.1 节
  “常见异常与处理”。
- README / README_zh 只保留介绍、安装、文档导航与基准摘要；版本记录移到 `CHANGELOG_zh.md` (完整) 与 `CHANGELOG.md` (英文摘要)。

## v1.68.0
面向 OLED 的新增功能：
- **色度** (`color`，模块 `colorimetry.py`)：CIE 1931 (x, y) 与 1976 (u', v')、主波长与色纯度、光视效能、最近的 BT.2020 /
  DCI-P3 / sRGB / NTSC 原色；输入实测光谱或 `spectrum` 的某一列 (每能量光子数换算为每 nm 功率)。给 `--stack` (写法同
  outcouple) 时由平面波展开计算器件的角度分辨发射：x、y、Δu'v'(θ)、相对 0° 与相对朗伯体的亮度。已验证 ∫I dΩ 等于 outcouple
  的出射通道。
- **键解离能** (`bde-gen`、`bde-read`，模块 `bde.py`)：非环单键 (`--with-h` 含 X–H)，拓扑等价的键合并；自由基 / 阳离子 /
  阴离子碎片写成独立 gjf 与 run_bde.bat；S0、S1、T1、M⁺、M⁻ 的 BDE (电子能或焓，所有输出统一选择) 及安全余量
  BDE(S0) − 2E(T1)、BDE(M±) − E(T1)。
- **薄膜折射率** (`refractive`，模块 `refractive.py`)：由极化率 (Gaussian polar 输出或 fchk、ORCA)、密度与取向按
  Lorentz–Lorenz / Vuks 求 n̄、n_o、n_e；取向可用 MD 薄膜 (对叠合后的每个分子精确平均张量) 或极化率长轴的序参数；
  `--write-nk` 供 outcouple 使用。
- **真空蒸镀** (`evap`，模块 `evaporation.py`)：由体相与气相 MD 势能得内聚能、ΔH_sub、CED 与 Hildebrand δ；给出 ΔS_sub 或一个
  实测升华点时，计算不同蒸发源蒸气压下的升华温度；最弱键 (bde-read) 的均裂温度。
- **器件能级图** (`device-diagram`，模块 `devicestack.py`)：结构 'ITO | … | EML(主体:发光体) | … | 阴极'，内置典型能级 (或
  `--levels` 自己的表)；空穴与电子的台阶 (电荷产生层按 LUMO，电极台阶按真空能级对齐列出)、发光体陷阱、三重态限域；作图。
- **磷光子能级** (`phosphor`，模块 `phosphor.py`)：由 ORCA SOC-TDDFT 输出 (ORCA 4–6 表格) 或给定能级得零场分裂与子能级辐射
  速率，玻尔兹曼平均的 k_r(T)、τ(T)、PLQY(T)；用实测 τ(T) 拟合零场分裂与三个子能级的衰减速率。
- `outcoupling.dipole_power` 另返回按面内波矢的出射功率 (`P_air`)。测试 test_v111。

## v1.67.0
新增的光物理功能：
- **Förster 能量转移与超荧光** (`fret`、`hyperfluor`，模块 `fret.py`)。`fret`：给体发射 (实测，或 `spectrum` 输出的
  fluorescence 列) 与受体吸收 (实测 ε、按 f 或 ε_max 换算的谱带形状、或 Gaussian TD 的垂直单重态) 的谱重叠 J 与 Förster
  半径 R0。`hyperfluor`：主体 : 敏化剂 : 终端发光体薄膜，按 wt%、摩尔质量与密度放在格点上；r_c 内逐个发光体计 FRET
  (之外按连续介质)，每对的 κ² 由偶极取向抽样 (各向同性，或用 `theta` 的水平偶极比 Θ)，Dexter 转移 k0 exp[−β(r − a)]
  作为需扫描的参数；四态动力学 (敏化剂与发光体的 S/T，速率手输或取自 `tadf` 的 JSON) 对每个抽样的敏化剂精确求解：
  η_FRET、Dexter 三重态转移、发光体与敏化剂的发光、PLQY、色纯度及瞬态 (τ_p、τ_d) 随发光体浓度的变化，光激发或电激发
  (25/75)。已与随机受体的 Förster 连续介质解对照。未包含：敏化剂间迁移、反向转移、湮灭。
- **ECD 与 CPL** (`chiral`，模块 `chiroptic.py`)：由 Gaussian TD 输出得到转动强度、g_abs 与 g_lum (R 与 μ·m 的比例和符号取自
  输出中的 R(length))；展宽的电子 ECD / UV 谱 (长度或速度规范)；TVCF 振动分辨 ECD 与 CPL 谱带 (Duschinsky、
  `--curvilinear`、`--duschinsky none`)，可含两种跃迁矩的 Herzberg–Teller 项，给出谱带内 g(E) 与整个谱带的 g_lum。`ht-read`
  另写 `ht_magnetic.csv` (跃迁磁偶极的导数，相位由电偶极确定)。
- **共振拉曼** (`rraman`，模块 `raman.py`)：含时 IMDHO (基态简正模，T = 0)，均匀 Γ 与非均匀 σ：吸收谱、指定激发波长的
  共振拉曼谱 (基频与倍频) 与激发轮廓；输入 S0 / S1 的 freq fchk 或模式表。已与 Kramers–Heisenberg–Dirac 振动态求和对照。
- **双光子吸收** (`tpa`，模块 `tpa.py`)：由所有态之间的跃迁偶极 (例如 Multiwfn 导出) 按态求和得到张量、转动平均 δ、
  σ (GM，N = 4，洛伦兹线型)、每个态的二态模型与光谱。已与二态模型解析式及转动不变性对照。
- 图形界面：光物理下新增“手性与非线性光谱”，薄膜与器件下新增“能量转移与超荧光”。测试 test_v110。

## v1.66.2
- `film-density`：最大连通空洞 (离所有原子 > 0.6 nm 的格点，x、y 周期) 的体积与高度、贯穿膜内区域的空柱比例；膜/体相
  密度比 < 0.9 或最大空洞 > 1 nm³ 时警告 (这样的膜应继续退火或降低沉积速率重新沉积，再做输运计算)。测试 test_v100。

## v1.66.1
- `site-conf --embed R`：另写嵌入单点 (`<state>_emb.gjf`)：R Å 内有原子的所有分子及其周期镜像的中性 ESP 电荷作点电荷
  (最近原子判据；体相玻璃加 `--z-period box`；Gaussian `charge`，静电嵌入、无极化)，电荷态由 `--embed-carriers` 选择。
  `--calibrate` 给出嵌入 IP / EA 的静态 / 动态 σ；给 `--sites` 时还给出它与 Mobilis 相加模型 (气相 DFT IP + site-disorder
  的 E_cation) 在同一分子同一帧上的相关性：用直接计算的总位点能检验拆分。测试 test_v109。

## v1.66.0
- **构象能级无序** (`site-conf`，模块 `filmconf.py`)：site-disorder 给出位点能的静电与诱导部分，每个物种一个气相 IP / EA；
  柔性分子的气相能级还随构象变化。`site-conf` 计算每帧每个分子的 EHT HOMO / LUMO (MD 坐标)，写出 Gaussian 单点
  (中性、阳离子、阴离子；MD 几何下的独立任务；`--n-conf` 个分子按 EHT 能级均匀选取，每个分子 `--repeat-frames` 帧)；
  `--calibrate` 时把垂直 IP / EA 对 −ε_HOMO / −ε_LUMO 线性拟合，映射到所有分子与帧，并写出加上构象项的位点 CSV
  (E_cation += ΔIP，E_anion −= ΔEA；`--sites`)。film-kmc 按帧平均保留静态 (扭转) 部分；力场几何中快速的键振动作为
  动态部分报告。每个分子有多帧时还直接给出 DFT 的静态与动态无序 (不经 EHT 映射)。film-lambda 仍用原来的位点 CSV，
  分子内振动不计入 λ_out。
- `film-workflow`：`--orbitals n` (film-couplings)、`--calib-dir` (第 2 步校准耦合)、`--conf-dir` (film-kmc 前加 site-conf
  一步，film-kmc 读 `<prefix>_conf_sites.csv`)；步骤编号 1/n … n/n。
- 图形界面：命令表单由命令行解析器自动生成，site-conf (“薄膜输运”领域) 以及 film-couplings 的新参数 (`--orbitals`、
  `--engine`、`--adf-style`、`--nproc`、`--mem`) 与 film-workflow 的新参数都已出现在界面中。测试 test_v109。

## v1.65.0
- **薄膜多轨道耦合** (`film-couplings --orbitals n`)：J = √(Σ_ij J_eff,ij² / n²)，对两个分子的 HOMO … HOMO−(n−1) (空穴)
  或 LUMO … LUMO+(n−1) (电子) 求和。由弱耦合生色团组成的分子 (TAPC：两个三芳胺单元，HOMO/HOMO−1、LUMO/LUMO+1
  相差 10–250 meV) 的单轨道 J 取决于前线轨道落在哪一半，EHT 与 DFT 常常落在不同的一半；对轨道组求和则与组内如何混合
  无关 (J 严格、J_eff 到 O(S²))。`--export-dimers` / `--calibrate` 的 Gaussian 参考用同一定义
  (`ti_analysis.block_coupling`)；ADF 参考 (TRANSFERINTEGRALS 只给 HOMO、LUMO) 在 n > 1 时拒绝。近邻对 CSV 记录 n
  (`n_orb`)，用另一个 n 的 CSV 导出或校准时停止。n > 1 时 J ≥ 0，⟨J⟩²/⟨J²⟩ 与单轨道结果不可比，速率只用 ⟨J²⟩。测试 test_v108。

## v1.64.8
- `film-couplings`：有跨 z 周期的近邻对时摘要写“x、y、z 周期” (以前总是“x、y 周期”)，`--pairs` 读入时同样；
  `--pairs` + `--export-dimers` 的 `--z-period` 与 CSV 不一致时给出提示并停止。测试 test_v107。

## v1.64.7
- 修复：`film-couplings --pairs ... --export-dimers` 对 z 周期薄膜 (`--z-period box|auto|<Å>`) 报错 (没有按各帧重建晶胞)，
  且所有残基都用 MD 坐标；现在晶胞与 `--geometry` 的选择按写出 CSV 时的运行重建。测试 test_v107。

## v1.64.6
- `film-couplings --export-dimers --engine adf`：EHT 校准的参考耦合可用 ADF 片段法 (默认 PW91/TZP，`--adf-style ams|classic`)，
  所有近邻对写成一个 `batch_adf.sh` / `.run`；`--calibrate` 读取已完成近邻对的有效 V (仍可读 Gaussian 的 .fchk)。测试 test_v107。

## v1.64.5
- `film-couplings --export-dimers`：`--nproc`、`--mem` 设置二聚体输入的 `%nprocshared` 与 `%mem` (以前固定为 8 与 8GB)；
  新增 `run_all_dimers.bat`，对所有 pair 文件夹依次运行 g16 与 formchk，已完成的跳过 (可续算)。测试 test_v107。

## v1.64.4
- 薄膜位点能：批处理文件夹里有离子 (20/21) 的 ESP 电荷、却没有中性分子 (17) 的，直接报错。以前中性分子会退回力场电荷，离子的
  电荷变化里混进两种电荷模型的差别 (TAPC 玻璃：σ 55 而非 41 meV，λ_out 42 而非 17 meV，空穴迁移率低 2.2 倍)。测试 test_v106。

## v1.64.3
- **`--z-period auto` 按交界接触选周期**（site-disorder、film-couplings）：取最大的周期 L，使顶层分子与（平移 L 后的）底层分子
  的接触数不少于膜内一个平面两侧的接触数，且交界处重原子距离不小于 2.8 Å；以前按密度估计，可能让原子相距 0.9 Å。两个命令打印
  周期、交界接触 / 膜内接触与最短距离；交界接触不足膜内 70% 时给出警告。TAPC 膜（100 分子）表面粗糙，不重叠时交界只有 1–3 个
  接触（膜内 83–93 个），叠层的 μ_zz 与 TOF 被交界限制：z 方向输运用三维周期的体相玻璃（`--z-period box`）。测试 test_v105。

## v1.64.2
- **薄膜：`--geometry auto`（`site-disorder`、`film-couplings` 的新默认值，`film-workflow` 也用它）。** 只有 MD 分子与参考结构
  吻合的残基（叠合 RMSD > 0.5 Å 的分子不超过 10%）才叠合刚性参考结构；柔性分子保留 MD 坐标。TAPC 的叠合 RMSD 为 2.5–5.7 Å，
  用 `--geometry qm` 时叠上去的原子与近邻重叠：位点能错几个 eV，σ_dyn ≈ 1.3 eV，λ_out ≈ 27 eV，随后 TOF 矩阵奇异。两个命令
  现在逐个残基打印 RMSD 与所用几何；`--export-dimers` 写出与 EHT 相同的几何。
- `film-lambda`、`film-kmc` 在 λ_out > 1 eV 或 σ_dyn > 0.3 eV 时给出警告；TOF 失败时给出原因而不是报错堆栈。测试 test_v105。

## v1.64.1
- **局域振动的分界默认改为 `npj`** (ħω_split = max(J_max, 2k_BT))；`--split-cm kT` 恢复 1.63–1.64.0 的做法。
  npj 下红荧烯 (300 K) 与 DNTT (250 K) 的 TLT 空穴迁移率由 88、17.3 降到 16.2、9.1 cm²/Vs，并五苯保持 6.6 cm²/Vs；
  用 kT 时 DNTT 慢模 σ_E ≈ 0，μ 不变。
- 修复：有局域振动但没有耦合曲面 (μ = 0) 时 `ceds` / `tlt` 报 ZeroDivisionError；现在给出提示，不打印比值。
  测试 test_v102、test_v103。

## v1.64.0
- **局域振动：`--split-cm npj` 与 `--min-cm`** (`tlt`、`ceds run / md / traj`)。`--split-cm` 可取数值 (cm⁻¹)、`kT` (1.64.0 的默认，
  k_BT/hc) 或 `npj`：ħω_split = max(J_max, 2k_BT)，即 npj Comput. Mater. (2022), doi:10.1038/s41524-022-00915-3 的判据，J_max 为该载流子耦合网络中
  最大的 |⟨J⟩|。`--min-cm` 剔除低于给定频率的软模 (默认 0：全部保留) 并报告它们携带的 λ；用于几十 cm⁻¹ 的气相扭转模 (如红荧烯
  的苯基扭转)，它们在晶体中受阻，在谐振模型中却主导 σ_E。模式文件中的虚频仍被忽略，现在会给出警告。不用新选项时默认值和结果不变。
  测试 test_v103。

## v1.63.0
- **瞬态局域化理论中的分子内局域振动** (`localmodes.py`；`tlt --local-modes`、`ceds run / md / traj --local-modes-hole /
  --local-modes-electron`、`--split-cm`)。由 reorg-decomp 中性态与带电态的模式文件 (g_m² = 两个文件 S_m/2 之和，
  Σ 2g²ħω = λ)，在 ω_split (1.64.1 起默认 max(J_max, 2k_BT)，即 `--split-cm npj`) 处分开：快模把所有转移积分 (平均值与涨落) 乘以极化子窄化因子
  f = exp[−Σ g_m² coth(ħω_m/2k_BT)]；慢模给出各分子独立的静态位点能无序 σ_E² = Σ g_m² (ħω_m)² coth(ħω_m/2k_BT)
  (经典极限 λ_慢 k_BT)。TLT 同时给出含与不含它们的结果 (逐帧 TLT：新增 `frames_local`，其他几种不变)。未包含分子间静电引起的
  位点能涨落。
- **外源陷阱与接触电阻 (`film-kmc` 的分析选项)**：`--trap-fraction` 生成陷阱格点 (杂质，能量 ⟨ε⟩ − `--trap-depth`，宽度
  `--trap-width`) 并连同网络一起求解；`--trap-conc` (cm⁻³) 把稀陷阱当作与网络平衡 (多重俘获：由计算的位点能得
  μ_eff = μ Z_主体/(Z_主体 + Z_陷阱))，并把陷阱电荷加入 SCLC 器件的泊松方程 (V = 0 时对陷阱浓度做延拓；给出 Lampert V_TFL 供参考)；
  `--rc` (Ω cm²) 加入串联接触电阻，并按 V + J·R_c 重做 Mott–Gurney / Murgatroyd 提取。有序网络上一个显式陷阱格点与稀陷阱公式在
  深度 0.1–0.2 eV 时相差不到 1%。测试 test_v102 (逐帧 TLT 见 test_v40)。

## v1.62.1
- **`bulk-run` 给出力场的玻璃化转变温度**：对降温过程的 ρ(T) 做连续两段直线拟合，在 bulk.json 写出 `Tg_K`、去掉端点时的范围
  `Tg_range_K` 和两段斜率，并提示 `film-setup --T-sub 0.85 Tg --T-final T`。对已完成的目录再次运行 bulk-run 只重做分析。TAPC
  (GAFF，100 K/ns)：ρ(300 K) = 1.009 g/cm³，Tg = 458 K (453–466 K)。
- **`film-setup --T-final` (以及 `--cool-ps`，默认 1000 ps)**：在 `--T-sub` 下沉积，结束后线性降温到 `--T-final`，再在该温度弛豫
  `--final-ps`；final_frames.gro 只含降温后的帧。300 K 下沉积 (每 100 ps 4 个分子) 的 100 分子 TAPC 膜只有体相密度的 0.66；
  由于 MD 中每个分子的时间很短，MD 蒸镀通常在力场 Tg 的 0.85 倍附近进行。
- film-density：帧与空洞两行的措辞。测试 test_v101。

## v1.62.0
- **无定形体相参照 `bulk-setup` / `bulk-run`**：n 个分子 (可多种) 随机放入 0.3 g/cm³ 的周期盒子，依次 EM → T_melt (600 K) NVT →
  1000 bar NPT 压缩 → 1 bar NPT 熔体 → 线性降温到 T (3 ns) → T 下 NPT (2 ns)；C-rescale 控压，DispCorr = EnerPres。bulk-run 可中断
  续算 (某阶段的 .gro 存在即视为完成)，在 bulk.json 写出 T 下的密度 (prod 后一半，5 段块平均给误差) 与降温过程的 ρ(T)。沉积膜的密度
  与同一力场的这个玻璃态比较。
- **`film-density`**：衬底以上的密度剖面、膜内 (离衬底和膜面各 1.5 nm) 密度，以及膜内离最近原子超过 0.4 / 0.6 nm 的体积比例；
  给 `--bulk bulk.json` 时给出膜/体相密度比。
- **找不到域分解时自动减少 rank 数** (film-run、bulk-run)：小盒子配多线程 ("There is no domain decomposition for N ranks …")
  或控压中盒子缩小时，以 -ntmpi 减半重跑直到 1 (有检查点就从检查点续算)，之后沿用能用的 rank 数。
- `film-setup --box 5` 等同 `--box 5,5`。测试 test_v100。

## v1.61.1
- **`film-run` 重新正确读取 GROMACS .gro 的速度。** GROMACS 写速度的字段宽度与坐标相同 (%8.3f / %8.4f)，1.58–1.61 按多一个字符
  判断，所有速度都读成 0：每批沉积开始时整张膜从静止重新开始，尚未落下的分子悬停在半空、只靠热运动漂移，最后的弛豫从 0 K 开始，
  向上运动 (弹走) 的分子也从未被识别。1.58–1.61 做的膜需要重新沉积 (TAPC 400 个分子、8 × 8 nm：密度 0.66 g/cm³，膜内 14% 的体积
  离最近原子超过 0.6 nm)。测试 test_v99。

## v1.61.0
- **非绝热–绝热统一跳跃速率 `--rate marcus-lz`** (`mobility`、`kmc`；`mobility.lz_rate`、`compute_mobility(rate=...)`、
  `mobility_3d`、`angular_mobility_2d`、`run_kmc(method="marcus-lz")`)。k = κ_el ν_n exp(−ΔE‡/kT)，Landau–Zener 透射系数
  κ_el = 2P/(1+P)，P = 1 − exp(−2πγ)，2πγ = π^(3/2) J²/(hν_n√(λkT)) (Brunschwig、Logan、Newton、Sutin 1980；Oberhofer、
  Blumberger 2012)；势垒取二态模型绝热面的精确势垒 (ΔG = 0 时 (λ − 2J)²/4λ，ΔG ≠ 0 数值求解)。J → 0 时即 Marcus 速率；
  2J/λ → 1 时 κ_el → 1，速率不再按 J² 增长。文献式 E²/4λ − Δ 假定势垒顶在交叉点，2J/λ ≈ 0.8 时已把势垒降为 0 (精确值 λ/20)，
  ΔG ≠ 0 时一阶降低也偏大 (取 J，精确为 J√(1 − ΔG²/λ²))。ν_n 用 `--omega-eff` (cm⁻¹) 给出，或由 reorg-decomp 模式文件
  (`--modes`) 取 λ 加权均方根频率。上坡速率满足细致平衡。输出逐路径列出 2J/λ、κ_el、势垒、k/k_Marcus，并给出 Marcus 迁移率
  作对比；没有势垒 (电荷离域) 的路径会标出，应改用 `tlt` / `frame-tlt`。测试 test_v98。

## v1.60.0
- **`film-run` 的膜面只按已落到膜上的分子确定。** 1.58/1.59 取所有分子中最高的原子作膜面，正在下落或刚从衬底弹起的分子
  会把下一批的插入高度和盒子一起抬高 (TAPC 实测：膜面 10.6 → 2.6 → 10.9 nm 跳动)，下一批 100 ps 内落不到膜上，又在下一批开始时
  被当作“弹走”删掉 (前 32 个分子删了 4 个)；盒子只增不减，PME 网格变大、几乎全是真空。现在：分子质心从衬底往上排序，遇到 > 1.5 nm
  的空隙即为膜面以上；膜面以上仍在下落的分子保留，向上运动 (弹走) 或高出膜面 6 nm 以上的才删，删掉的分子补到沉积序列末尾，最终膜
  仍有 `--n` 个分子 (补插总数不超过 1.5 倍)；盒子高度随膜面增减。屏幕输出改为膜内分子数、膜厚 (相对衬底) 与膜面以上的分子数。
  1.58/1.59 建立的目录可直接续算，纯膜会把之前删掉的分子补回。测试 test_v97。
- `film-run --mdrun-args "..."`：把其他选项原样传给 mdrun (沉积与最后的弛豫)，例如一台机器上同时跑几张膜时
  `--mdrun-args "-pin on -pinoffset 0"`、`"-pin on -pinoffset 32"`，避免线程互相挤占 (实测不绑核时同一体系每批耗时相差 30 倍)。

## v1.59.0
- **修复 `film-run` 第 2 批 grompp 报错 “No such moleculetype MOL”。** Mobilis 按残基名识别薄膜里的分子，而 mdrun 输出的 gro
  使用 itp `[ atoms ]` 中的残基名 (Sobtop 默认写 MOL)，于是第 2 批起 `[ molecules ]` 写成了 MOL。现在 `film-setup` 把薄膜目录中
  itp 副本的残基名改为分子名 (moleculetype 名的前 5 个字符，用户自己的 itp 不改)，并提示分子名与 theta 的 `--resname`；
  `film-run` 在每批 mdrun 之后沿用输入的残基名，并自动修复 1.58 建立的目录 (itp 副本与已沉积的分子，按原子名识别)，可直接续算。
  测试 test_v96。

## v1.58.0
- `film-setup` 不给 `--host-itp` / `--host-geom` 时，生成 `--guest-itp` 分子的纯膜 (NPB、TAPC、TPBi 等传输材料)，此时 `--wt` 不起作用。测试 test_v95。

## v1.57.0
- **直线结构的内坐标。** 近直线单元 (C–C≡N、炔) 现在有两个线性弯曲分量；此前这些弯曲被略去，B 矩阵每个单元少两个内部运动，
  导致按内坐标的重组能拆分失真 (CNBN S1→S0：内坐标求和 89 meV 而简正模式为 42 meV，并出现虚假的二面角份额)，曲线坐标
  (`--curvilinear`) 光谱也失真 (CNBN 荧光 FWHM 129 → 48 meV)。不含直线单元的分子结果不变。`reorg-decomp` 给出 B 矩阵的秩，
  两种求和相差 5% 以上时警告。
- `spectrum` 对每个发射谱带给出谱带形状：主峰宽度 (碰到肩峰的一侧用另一侧半宽镜像)、0.55 / 0.45 高度处的宽度、两侧第一个肩峰，
  FWHM 取决于半高线与肩峰交点时给出提示；另给出 200 cm⁻¹ 以下模式的 λ、它们对每条振动峰的展宽、S > 0.5 的软模。
- `inline-geom`：把读 chk 的输入 (%oldchk + geom=check、guess=read、opt=readfc) 改写成直接写出结构的输入，结构取自 %oldchk 所指作业的
  输出或 fchk；保留换行格式与电荷 / 多重度；`--calcfc` 把 readfc 改为 calcfc。改写后作业不需要拷 chk，可以在任何机器上算
  (不同 Gaussian 版本之间 unfchk 可能失败)。
- 修复：`film-setup`、`rolloff`、`outcouple` 加 `-h` 时报错 (帮助中 % 未转义)。新增测试逐个打开所有命令的中英文帮助。

## v1.56.0
- `film-lambda` 比较简谐 (简正模式) λ 与四点法 λ：给出比值、中性与离子结构的 RMSD 和最大位移、贡献最大的三个模式；相差 1.5 倍以上
  提示偏差较大，2 倍以上提示不可信 (大幅度扭转或构象变化，超出简谐近似：NPB 空穴 0.88 对 0.26 eV，TAPC 电子 13 对 0.24 eV)。λ 用四点法，
  来自简谐模式的 MLJ 量子 / 经典拆分只作参考。
- 重组能分解在投影前对离子结构中拓扑等价的原子 (甲基 H、翻转的环) 重新配对 (RMSD 降低且键连关系不变时才采用)。
- `risc-rank`：每个 Spearman ρ 给出单侧置换检验 p 值 (8 个分子以内精确计算；4 个分子时即使 ρ = 1，p 也只有 1/24)；SOC 来自另一个
  计算、两边三重态按编号对不上 (低于 S1 的个数、T2/T3 间隔) 时警告；`--dest-exp` 把实测 ΔE_ST 作为又一个描述符排序。
- `batch1-gen --transport`：输运流程需要的 11 个输入 (01；04/05 离子从 S0 极小点起算；08–11 四点法；12 极化率；17/20/21 CHELPG)，
  后续作业通过 %oldchk 读结构；`--newline lf` 用于 Linux 集群；起始结构对称时加 nosymm。

## v1.55.0
- `reopt-gen`：为有虚频的 Gaussian opt+freq 输出生成重优化输入：最终结构沿虚频模式扰动 (最大原子位移 `--amp`，默认 0.1 Å)，
  `opt=(readfc,tight)` (旧 chk 不在时 `--calcfc`)，其余 route、电荷、多重度、核数、内存保持不变，Windows 输出写 CRLF。
  对称鞍点 (优化保持了被虚频模式破坏的点群对称性，例如晶体中位于反演中心的分子) 自动加 `nosymm`，并提示依赖该结构的作业要重算；
  平坦模式 (C1) 只需重优化这一个结构。
- `batch1-gen` 检查起始结构的对称性 (过质心的反演、C2、镜面)，有对称性时所有输入加 `nosymm` (`--keep-symmetry` 保留)。

## v1.54.0
- `risc-rank`：计算的能级与 S1–Tn SOC 能否给出一个系列实测 k_RISC 的正确排序？每个三重态通道用 Marcus 速率 (三重态预平衡)，
  扫描 λ，给出各通道份额、与实验的 Spearman ρ，并与简单描述符 (−ΔE_ST、−|E(T2) − E(S1)|、SOC(S1–T2)) 比较；文献值可作为
  参考组 (`--ref`)，可设假设值 (`--set`)。能级读 Gaussian TD(50-50)、ORCA TDDFT / STEOM 或表格。
- 程序版本：`status` 显示每个作业的 Gaussian 版本与平台 (从 log 读取) 或 ORCA 版本 (job_status.csv 新增 `version` 列)，
  同一分子混用 Gaussian 版本时提示；`emitter-report` 列出所用每个结果的版本，S0/S1/T1 版本不同时提示。

## v1.53.0
- `film-kmc --temperatures`：冻结薄膜的 μ(T) (每个温度求零场精确解；位点能、⟨J²⟩、λ_out 取 MD 温度的值)，并像实验数据那样
  拟合：GDM σ、相关无序 σ、Arrhenius E_a、三参数 (极化子 + 无序) 拟合，与计算的态密度宽度并列。有效占据位点数 < 20 的低温点
  (少数深位点决定，有限尺寸) 不参与拟合。图 `<前缀>_muT.png`。
- `--rate mlj0`：文献中常见的 T = 0 Jortner 形式 (不满足细致平衡)，仅作对照。
- `site-disorder --jobs N`：多进程并行 (所有帧的分子分给各进程，结果与单进程相同；2 核上 2 个进程快 2.1 倍)。
  `film-workflow --jobs N` 传给 site-disorder。

## v1.52.0
- `film-workflow`：为一个薄膜写出 `run_film.bat` (GBK、CRLF)，依次运行 site-disorder → film-couplings → film-lambda → film-kmc
  (可选 TOF、SCLC)；已完成的步骤自动跳过，写日志。
- 图形界面：“薄膜与器件”下新增“薄膜输运”一组 (film-workflow、site-disorder、film-couplings、film-lambda、film-kmc)。
- 教程 11：无定形薄膜迁移率全流程 (从蒸镀膜到 TOF 与 SCLC)。
- 修正文档示例：film-couplings 要用单独的 `--out` 前缀；与 site-disorder 同名时，它写的 `<前缀>.json` 会覆盖 SCLC 读晶胞用的
  site-disorder JSON (film-kmc 现在会提示)。

## v1.51.0
- **垂直膜面输运**：site-disorder 与 film-couplings 增加 `--z-period none|box|auto|<Å>` 与 `--trim-z` (三维周期 MD 盒子，或去掉
  粗糙表面后沿 z 叠层；报告叠层交界处的最短接触距离)；film-kmc 自动识别 z 周期并给出 μ_zz。
- **TOF** (`film-kmc --tof-thickness ... --tof-fields ...`)：周期单元沿 z 重复到器件厚度，底部注入、顶部收集；精确的首达时间矩
  (平均渡越时间、弥散 σ_t/t̄) 与拉普拉斯反演 (固定 Talbot) 的瞬态光电流；按实验方法取渡越时间 (t½、双对数渐近线交点)；多个电场
  给出 Poole–Frenkel γ；出图。检验：厚器件的 μ_TOF 等于稳态漂移迁移率 (1%)。
- **SCLC** (`film-kmc --sclc-thickness ...`)：含占据排斥的平均场主方程得到 μ(F, n) (格子上严格为 (1 − n/N)；无序时随密度升高)；
  单载流子器件的漂移–扩散 + 泊松方程 (牛顿法、Scharfetter–Gummel、由同一组位点能得到的广义爱因斯坦关系)，欧姆接触；按实验方法
  做 Mott–Gurney 与 Murgatroyd 拟合，并给出其已知偏差 (注入载流子的扩散使常数 μ 时 Mott–Gurney 偏高 10–30%)。ε_r 与接触势垒为
  输入假设 (默认 3.0、0.2 eV)。
- 稳态主方程按连通分量分别求解 (孤立的分子柱)，按平衡占据加权。

## v1.50.0
- **薄膜输运的重组能** (`film-lambda`)：每种分子的内重组能取自批处理文件夹 (有 08–11 单点用四点法，否则用 01 与 04 / 05 的
  简正模式)，拆成 MLJ 的一个有效量子模式 (> 1000 cm⁻¹，ħω_eff = Σλω/Σλ) 与经典部分；同一组能量给出气相绝热 IP / EA。外重组能
  取自近邻分子能隙在各帧间的涨落，λ_out = ⟨δΔE²⟩/2kT (线性响应，平衡 MD 帧)。`film-kmc --lambda-json` 读入全部参数 (每种
  分子的量子 / 经典 λ、λ_out、气相能级)，命令行给的值优先。
- `site-disorder --geometry qm`：位点能用叠合到每个分子上的参考结构计算 (不含力场振动，算 λ_out 用)。
- **含极化位点能提速**：稀疏求解，偶极–偶极相互作用在 `--r-dd` 截断 (电荷场仍完整；site-disorder 默认 10 Å，film-sites 默认
  稠密)；可选两区模型 `--r-pol` (区内自洽，区外用 Clausius–Mossotti 屏蔽的一阶诱导)。密实薄膜上的基准 (10 个位点，参照为
  稠密 R = 25 Å，σ 17 / 9 meV)：稠密 R = 20 Å 每个位点 10.2 s，逐位点偏差 2.5 / 3.3 meV (空穴 / 电子)；r_dd = 10 Å 1.05 s，
  2.8 / 3.2 meV；r_dd = 10 Å 配 R = 25 Å 3.2 s，1.6 / 1.4 meV；r_pol = 15 Å 2.0 s，2.5 / 2.6 meV。截断只使同一电荷的全部位点
  整体平移 (绝对固态能级，至多约 0.1 eV)，不影响决定 σ 和跳跃的能量差。

## v1.49.0
- **薄膜转移积分** (`film-couplings`)：逐帧计算全部近邻对 (最短重原子距离 < 截断，x、y 周期)，主客体一起算；EHT 可用叠合
  的参考结构 (`qm`，只反映堆积) 或 MD 坐标 (`md`，含分子内运动)。给出 log|J| 分布与按对类型 (主–主、主–客) 的 ⟨J²⟩、ln|J| 随
  距离的衰减、非对角无序 std(ln J²) 与 GDM Σ、配位数；多帧时跟踪同一对，给出动态无序 σ_J/|⟨J⟩| 与 ⟨J⟩²/⟨J²⟩。可为代表性
  二聚体写出 Gaussian 输入 (`--export-dimers`)，算完读回拟合 J_DFT ≈ k·J_EHT (`--calibrate`，配合 `--pairs` 不必重算)。
  输出近邻对 CSV，分子序号与 site-disorder 一致，供用计算能量与耦合的 KMC 使用。前线轨道近简并 (苯类主体) 时给出提示。
- **由计算的能量与耦合得到薄膜迁移率** (`film-kmc`)：读入 `_sites.csv` 与 `_pairs.csv`；每种分子的 λ_int、λ_out，主客体
  的气相 IP / EA 差；能量按分子、J² 按对做帧平均 (或逐帧)。速率 MLJ / Marcus / Miller–Abrahams。周期网络的零场迁移率张量
  用精确解 (可逆随机行走的均匀化；已与 Derrida 一维环、稳态主方程核对)，没有 KMC 噪声，也不受陷阱中平衡慢的影响；电场依赖
  用精确稳态主方程；KMC 作为可选检查。对照：无能量无序、同种分子内打乱能量 (同 σ、无空间相关)。给出各种分子上的平衡占据
  (客体陷阱)、平衡能量与 −σ²/kT 的比较、有效占据位点数 (有限尺寸提示)。
- **有限温度的 MLJ 速率** (`kmc --method jortner` 与跳跃模型同样修正)：量子模式既可放出也可吸收声子 (Bose 占据)，满足细致
  平衡。原来的 T = 0 形式缺少吸收热振动量子的上坡通道，ΔE ≫ λ_out 时上坡速率小几个数量级 (下坡与低温不变；无能量无序时
  结果变化 < 0.1%)。

## v1.48.0
- **薄膜能量无序** (`site-disorder`)：用电荷 + Thole 诱导计算薄膜中全部分子 (或指定残基) 的位点能 (`--mode static` 只算永久
  电荷，快)，态为阳离子 / 阴离子 (也可 S1 / T1)。多帧时把 σ 分成静态部分 (各分子帧平均能量的 σ，跳跃载流子感受到的无序)
  与动态部分，并给出静电项、诱导项各自的宽度。空间相关 C(r) = ⟨δE_i δE_j⟩/σ² (x、y 最小镜像)、第一壳层的相关值、相关
  长度，以及近邻位点能量差的宽度 (无相关时为 √2σ)。输出带坐标的各位点能量 CSV (供相关无序 KMC 使用)、JSON 与图。

## v1.47.0
- **Duschinsky 旋转可选** (`--duschinsky full|none`，`emitter-report --vib-model full|mr`)：none 按最大重叠配对模式、不混合；
  软芳基扭转的 MR-TADF 发光体用 `mr` (曲线坐标位移 + 无旋转)，PTZBN1/2/3 FWHM 217 / 230 / 144 meV (实验 212 / 218 / 170)。
- 坐标指示：宽窗口下三个箭头等长；沿视线的轴画成 ⊙ / ⊗，标签放在原点旁 (b、c 标签不再重叠)。
- 结构标题栏的化学式用下标 (C₇₈H₆₉B₂N₅、CH₂Cl₂)；表面分区改名“表面与出图”，按钮紧凑排列。

## v1.46.0
- 菜单改为三级：“电荷传输”“光物理”“薄膜与器件”下先列分组 (如能级与重组能、转移积分、迁移率
  模型、无序与形貌)，每个分组是一个子菜单，内含交互页面与命令；菜单栏用短名。
- **每个命令打开单独的计算窗口**：标签–输入框逐行排列，必填参数在前，可选参数可折叠；运行 / 复制命令行 / 关闭；
  下方显示输出与最新的图；窗口顶部有所属领域的色带。包含全部命令的命令面板仍在“窗口”菜单中。
- 工具栏不再重复领域菜单 (小屏幕上会被截断)，保留“模块总览”。

## v1.43.0
- **界面按性质领域组织**：菜单“电荷传输 (迁移率)”“光物理 (发光 / TADF)”
  “薄膜与器件”“计算”，各自列出交互页面与按分组排列的命令；工具栏带领域色的下拉按钮；**模块总览** (每个领域一张卡片，
  首次启动时显示，之后从工具栏打开)；命令面板可按领域筛选并显示每个命令所属领域；功能窗口顶部有所属领域的色带。
- **环境束缚的低频模** (tadf / spectrum / emitter-report 的 `--env-cage`、`--env-modes`；`lowmode-env`)：沿 S0 低频模
  加谐振束缚，中心为 S0 极小点、各态相同——受束缚的模变硬、态间位移变小 (λ、FWHM、Stokes 位移随之减小)；
  逐模束缚由分子在薄膜中的 MD 得到 (均分定理)，并以同一力场下自由分子的 MD 为参考，抵消力场误差。

## v1.42.0
- **`status`**：作业文件夹中每个 Gaussian / ORCA 作业的状态——完成、有虚频、出错并给出原因 (内存、临时盘、SCF、优化步数、
  内坐标、输入格式、缺 chk、MPI 等)、运行中、中断、未开始；缺少的 fchk；下一步 (formchk、batch2-gen、重新提交)；
  `--merge-from` 把另一台计算机上同一文件夹中已完成的输出 (连同 fchk) 合并过来；表格 `job_status.csv`。
- **`emitter-report`**：单个发光分子从作业文件夹到汇总——用现有最佳能级 (STEOM 校正的 TD-DFT；否则以实验 S1/T1 暂代；
  否则 TD-DFT) 运行 tadf (TVCF 速率、多态动力学、蒙特卡罗区间) 与 spectrum；f(S1) 取 STEOM，SOC 取 ORCA 作业 15，
  NAC 取作业 13；与实验 k_r、k_ISC、k_RISC、τ_p、τ_d、PLQY、峰位、FWHM 对比的表格；log10(计算/实验) 及 68% 区间的图。
- **薄膜中的静态无序** (`tadf --disorder`、`emitter-report --disorder`)：逐位点的 S1、T1、T2 位移 (film-sites JSON、
  表格如 MD 快照的 TD 能量，或带 S1–T1 相关系数的 `sigma:`)；每个位点各自的能隙；系综瞬态按实验方法分析 (瞬时、延迟
  分窗口单指数拟合，按时间分割产率) → 实验提取方式的 k_ISC、k_RISC，并给出延迟衰减非单指数性带来的范围；光谱加上非均匀展宽。
- 用真实输出 (cclib 测试数据) 检验 ORCA 6 的读取：STEOM / EOM / ADC(2) / TDDFT 能量 (先识别 ORCA 再识别 Gaussian)、
  ORCA 6 表格中的振子强度 (STEOM 取左右矩)；tadf 的不确定度增加实验提取方式的 k_ISC 与 τ_瞬时；没有态衰减到 S0 时不再报错。

## v1.41.0
- **ω 调节** (`omega-gen`、`omega-read`)：在一组 ω 上计算中性、阳离子、阴离子单点 (IOp 3/107、3/108)，
  J(ω) = sqrt[(ε_HOMO(N) + IP)² + (ε_HOMO(N+1) + EA)²]，抛物线插值求 ω*，并给出后续批次的 `--method`；ω 沿用到
  batch2-gen 与 ORCA 输入 (`RangeSepMu`)。
- **溶剂** (`batch1-gen --solvent`、`hl-gen --solvent`)：Gaussian PCM，第二批沿用，ORCA 用 CPCM。
- **ORCA SOC 输入** 15 / 16 (TDDFT `dosoc`，S1 与 T1 构型)，由 batch2-gen 生成。
- **变温对比** (`tadf --exp-temp`)：在实验温度下计算速率，计算与实验的 Arrhenius 活化能、rms log10 偏差并作图。
- **掺杂薄膜** (`site-charges-gen`、`film-sites`、`film-exciton`)：S0、S1、T1、阳离子、阴离子的 CHELPG 电荷；MD 薄膜中
  每个分子的位点能 (多组分 Thole 诱导)，给出能量无序 σ、固态 IP / EA、发光分子陷阱深度、发射的非均匀展宽；发光分子之间
  的 Förster (S1) 与 Dexter (T1，EHT 耦合超交换) 跳跃、KMC 扩散、扩散长度及供 `rolloff` 用的扩散控制湮灭常数。

## v1.40.3
- `batch1-gen --method`：b3lyp (默认，B3LYP-D3BJ)、pbe0、wb97xd、cam-b3lyp、m062x 或任意 Gaussian 方法；第二批与 ORCA NAC
  输入沿用第一批的方法 (ωB97X-D 在 ORCA 中对应 wB97X-D3)。
- hole-electron 按 Gaussian 的激发态编号标注 (50-50 计算中单重态、三重态混排)。

## v1.40.2
- **Hirshfeld 论文图** (`hirshfeld` 默认输出)：表面嵌在第一层近邻分子 (细棍状，前方分子剖除) 中；接触百分比条形图；
  按面积均匀采样 40 万点的高密度指纹图 (viridis，可用 --fp-cmap 换)；按接触类型分解的指纹图；各面板单独成文件，
  条形图与指纹图另有 PDF / SVG 矢量图 (字体可编辑)。给出多个 CIF 时另生成每行“表面 | 条形图 | 指纹图”的组图。

## v1.40.1
- 下拉菜单与菜单栏、正文同字号。
- Hirshfeld：溶剂合物的溶剂分子计入环境 (并报告溶剂接触占比)；视野按表面大小自适应；d_norm 色标上限 1.5。

## v1.40.0
- **Hirshfeld 表面** (`hirshfeld`)：由自由原子球对称密度直接从 CIF 计算，不需要量子化学计算；d_norm 着色 (红 = 短于范德华
  半径和的接触)，正反两面视图，二维指纹图及按接触类型分解 (C···H、H···H、C···C π–π 等的面积百分比)，表面积、体积；
  可导出 PLY 网格与逐顶点 CSV。
- **晶体场中的激发能** (`embed-gen`)：环境分子以 CHELPG 背景电荷表示 (Gaussian `charge`)，与同一几何的气相 TD 对比，
  给出 S/T 激发能位移和晶体中的 ΔEST；第 1 步只优化 H 并算 CHELPG。环境分子都是同一单体的对称像，一次 CHELPG 即可。
  与 ONIOM 不同，得到的是普通波函数，可直接做 hole-electron / orbital-fig 分析。
- **结果不再写进软件文件夹**：图形界面启动后的工作目录为“文件 → 设置工作目录”所选文件夹，未设置时为
  `文档\Mobilis_results`；命令面板的结果写在第一个输入文件所在的文件夹，输出区第一行显示输出位置。
  开发脚本移到 `tools/`；测试若在软件文件夹中留下文件即判为失败。
- 下拉菜单字号比正文大 1 磅 (原为 2 磅)。

## v1.39.0
- **前线轨道论文图** (`orbital-fig`，图形界面“波函数”页“论文图：HOMO/LUMO + 能级…”)：格点三次插值加密、梯度法向、
  Taubin 平滑的等值面，带高光的光照；默认等值取包含 80% |ψ|² 的值；各轨道统一视角 (分子平面朝向观察者)；
  能级图与能隙；给出 |φ_H||φ_L| 重叠与 HOMO/LUMO 质心距离；可导出 cube、VMD (.vmd) 与 PyMOL (.pml) 脚本。
- **空穴–电子分析** (`hole-electron`)：由 Gaussian TD 输出与 fchk 计算 Sr、D、H、t、Δσ，判断局域激发 / 短程 CT / CT，
  作空穴 (蓝)、电子 (绿) 分布图 (Liu, Lu, Chen, Carbon 2020)。
- **结构变化** (`geom-diff`)：S0/S1/T1 等结构叠合后的 RMSD、逐原子位移着色图、变化最大的键长。
- 图形界面中轨道等值面也改为平滑曲面。

## v1.38.1
- 测试在中文 Windows 上也能通过：子进程输出统一按 UTF-8 读写；测试不再受图形界面保存的语言影响；
  模拟 GROMACS 的测试改为跨平台；未安装 PyYAML 时跳过 phonopy 测试。
- 多态动力学的 PLQY 严格 ≤ 1 (舍入误差)。

## v1.38.0
- **速率基准测试集** (`bench-gen`、`bench-run`)：蒽 (k_r、k_ISC)、薁 (k_IC)、二苯甲酮 (k_ISC)、4CzIPN 与 DABNA 类 MR-TADF，
  与文章同一计算级别；参考值附出处，并列出文献中的 TVCF 结果；`bench-run` 给出计算/实验的 log10 比值表。
- **第一批作业生成** (`batch1-gen`)：由 CIF (自动取主体分子)、xyz、gjf 或输出文件生成 S0、S1、T1、阳离子、阴离子的
  opt+freq 输入，附 Windows 脚本。`batch2-gen --only 06,07,13` 只生成 SOC 与 NAC 作业，ORCA NAC 输入也可由 S1 的 .out 生成。

## v1.37.1
- 凡是读 freq fchk 的地方 (tvcf、tadf、spectrum、reorg-decomp、ht-gen 等)，现在也直接接受 **Gaussian 频率计算的输出
  (.log / .out，读归档段，不需要 formchk；Windows 版的 | 分隔符同样支持)** 和 **ORCA 的 .hess**。在 PTZBN1 的真实输出上，
  153 个频率与 Gaussian 打印值的偏差 < 0.01 cm⁻¹。
- 修正：多态动力学在速率跨越很多个数量级时 (如 k_TT ~ 10¹¹ 与 RISC ~ 10⁰ 并存)，本征展开的数值误差可使 PLQY 略大于 1；
  现在总量子产率由线性方程直接求解，延迟部分 = 总量 − 瞬时部分。

## v1.37.0
- **消融分析** (`tadf --ablate`，可加 `--exp k_RISC=…`)：从完整模型出发，依次关闭 Duschinsky 混合、HT、自旋–振动耦合、T2/T3
  与高精度能量校正，列出各速率的变化以及与实验的对数偏差。
- **效率滚降** (`rolloff`)：含 TTA、STA 的稳态激子动力学，给出 EQE(J)、J90、J50 与稳态三重态寿命；可由实验点拟合 k_TT。
- **EQE 拆解汇总** (`eqe-series`)：各发光体的 Θ、η_out、η_激子、计算与实验 EQE、隐含的 γ·χ，表格与图。
- **分子形状描述符** (`shape`)：尺寸、长宽比、平面度、跃迁偶极方向与平躺时的 Θ。

## v1.36.0
- **出光与 EQE** (`outcouple`)：器件多层膜中偶极发光的平面波展开，给出出射到空气、衬底模、波导模与吸收、表面等离激元各占多少，
  以及 Purcell 因子；对发射光谱和发光位置取平均；η_out(Θ) 扫描；EQE = γ·η_激子·η_out，η_激子 由 TADF 动力学求得
  (25% 单重态 / 75% 三重态，k_r 乘 Purcell 因子)。
- **水平偶极比 Θ** (`theta`)：跃迁偶极取自 Gaussian TD 输出；取向来自成膜 MD (含深度分布)、晶面 (hkl) 或序参数。
- **蒸镀成膜 MD** (`film-setup`、`film-run`)：主体与发光体按掺杂比例逐批沉积到冻结衬底上 (GROMACS，可中断续算)，
  结束后直接用 `theta --film` 求 Θ。多个 Sobtop itp 的 [atomtypes] 合并写入 topol.top (`md-setup` 同样适用)。

## v1.35.0
- **动态无序下的跳跃迁移率** (`hopping`)：弱耦合晶体 (2|V|/λ ≪ 1，MR-TADF 发光体的典型情形) 的速率用 ⟨V²⟩ = ⟨V⟩² + σ_V²
  (快涨落、非 Condon 极限)，⟨V⟩、σ_V 取自 `ceds mc / md / traj` 的结果；Marcus、MLJ 或 FGR 速率；晶胞内全部分子的晶体图上
  求精确的零场张量，同时给出静态与动态迁移率，可选 KMC 检验。对称性使 ⟨V⟩ ≈ 0 的二聚体只通过 σ_V 传输。
- **溶剂化晶体** (`cif-clean`)：区分主体与溶剂分子，读取 SQUEEZE / Olex2 溶剂掩蔽的空腔 (折合每个主体分子的溶剂数)，
  计算主体晶格的溶剂可及空隙，写出去溶剂的 P1 CIF。
- **GROMACS 晶体 MD** (`md-setup`)：CIF + Sobtop 的 itp/top → 按成键图匹配原子顺序、超胞、约化三斜盒子、topol.top、各温度的
  EM/NVT/NPT/产出 mdp、run_md.bat / run_md.sh；产出轨迹 (每 5 fs 一帧) 直接给 `ceds traj`，再给 `hopping`。
- **第二批作业** (`batch2-gen`)：由第一批的 gjf 生成 S1、T1 极小点的 PySOC TD 计算 (保留 rwf)、四点法单点、极化率、ORCA S1–S0
  NACME 输入，以及 run_pysoc.bat。
- **多晶体汇总** (`series`)：由各晶体 optoel 的 JSON 生成表格、四联图，以及与实验值的秩相关。
- **界面**：新增“命令面板”页，所有命令行功能都有自动生成的表单 (文件框、选项、后台运行、显示生成的图)；菜单与下拉列表字体
  加大。

## v1.34.0
- **经 T2 的自旋–振动 RISC** (`ht-read` → `ht_sv.csv`，`tadf --ht-sv`)：由 HT 作业的三重态能隙求 T1–T2 线性振动耦合
  (LVC 模型)，二阶耦合 V(S1,T2)λ/ΔE 加入 S1–T1 耦合，按随机相对符号给出平均值与范围。
- **混合精度能量** (`hl-gen`、`hl-energies`、`tadf --energies`)：ORCA STEOM-DLPNO-CCSD 输入；由 ORCA STEOM / TDDFT 或任意
  表格的垂直能量校正 DFT 的 S1、T1、T2、T3 绝热能量。
- **固态环境**：`oniom-gen` (由 CIF 建 ONIOM QM:UFF 团簇，UFF 原子类型，可选嵌入电荷)，`tadf` / `spectrum` 的
  `--qm-atoms` (团簇 Hessian 的 QM 块，环境固定)；`aggregate` (晶体的 Holstein 激子光谱，单粒子近似：Davydov 劈裂、H/J
  特征、0–0/0–1 比、相干数、FWHM，掺杂薄膜的稀释，静态与 MD 无序；与 Clark–Spano 公式一致)。
- **低频模** (`modes`、`--curvilinear`、`--freeze-below`)：逐模 λ、大振幅模、逐一去掉模的速率；内坐标位移消除大幅扭转的
  直线坐标假象。
- **不确定度** (`tadf --unc-gap/--unc-soc/--unc-tn/--unc-ktt`)：蒙特卡洛给出 k_ISC、k_RISC、实验提取的 k_RISC、τ_延迟、
  PLQY 的区间，关联函数只算一次。
- **一次计算输运与光物理** (`optoel`，项目模板 `optoelectronic`)：空穴/电子 Marcus 迁移率与输运区间、由 fchk 求 λ、TADF
  速率、发射 FWHM、Davydov 劈裂与聚集体发射。

## v1.33.0
- **读取其他程序的耦合** (`socnac.py`)：SOC 来自 PySOC (Gaussian TDDFT；表格或 CSV)、ORCA (SOCME) 或表格
  (`tadf --soc-file`)；NAC 来自 Gaussian TD 频率作业的输出或 fchk、ORCA 或表格。
- **TADF 动力学加入高位三重态** (`tadf --e-t2/--e-t3`，可选 `--t2/--t3` fchk，`--k-tt`)：TVCF 计算 S1 ⇄ Tn 的 ISC/RISC，
  三重态间内转换按细致平衡，给出本征寿命、量子产率、各三重态在 RISC 通量中的份额、三重态预平衡 k_RISC，以及按实验方法
  (τ/Φ 两态模型) 提取的速率；用文献的 τ、Φ 复现 N[B-N-B]N-2B/4B 报道的 k_r 与 k_RISC。
- **Herzberg–Teller 导数** (`ht-gen`、`ht-read`、`htderiv.py`)：沿选定简正模 ±δ 的 Gaussian 输入 (SOC 取核平面外模)、
  带 PySOC 的 Windows 运行脚本、对齐态符号 (偶极) 或由 |V|² (SOC) 求导；`tadf --ht-soc/--ht-dipole`，RISC 用变换到
  T1 简正模的 SOC 导数 (保持细致平衡)。
- **振动分辨光谱** (`spectrum`、`spectra.py`)：吸收、荧光、磷光，峰位、FWHM (nm、meV)、Stokes 位移、高斯展宽，与实验
  光谱比较 (CSV、PNG、JSON)。
- **TVCF 提速**：每个时间步每个矩阵只做一次 Bunch–Kaufman 分解，时间步由谱宽决定，按阻尼后的被积函数提前结束：大分子快
  10–30 倍 (480 个模每个关联函数 2 核约 2 分钟，0.5 GB)，速率变化 < 10⁻⁵ (`tests/bench_tvcf.py`)。

## v1.32.0
- **CEDS 使用外部 MD 轨迹** (`exttraj.py`，`ceds traj`)：热采样可以来自 GROMACS、OpenMM、LAMMPS、AMBER 等程序，分子可以是
  柔性的、带侧链，力场不限 (GAFF、OPLS-AA、CHARMM、拟合力场)。直接读取 .gro、.pdb 与 LAMMPS 文本 dump (三斜盒子，折回、
  未折回或分数坐标)；.xtc / .trr / .dcd / .nc 经 MDAnalysis 或 mdtraj 读取。按共轭核的质心与取向把分子分配到晶体超胞的
  格点，核原子与参考单体一一对应，每帧拟合参考核，并报告拟合 RMSD (核形变)。NPT 轨迹的盒子涨落不进入二聚体坐标。分析与输出
  与 `ceds md` 相同 (σ_V、τ_c、TLT μ、晶格稳定性检查、`--frame-tlt`)。把刚体 MD 轨迹打乱后写成 GRO、PDB、LAMMPS 文件，
  读回的二聚体坐标在各格式的精度内一致 (`tests/test_v55.py`)。

## v1.31.0
- **热振动关联函数 (TVCF) 激发态速率** (`tvcf.py`)：由两个 freq fchk 建立含频率变化与完整 Duschinsky 转动的谐振态；
  辐射速率与发射光谱 (FC 与 Herzberg–Teller)、内转换 (促进模式，非绝热耦合矢量)、系间窜越与反系间窜越 (旋轨耦合，FC 与
  旋–振耦合)。命令 `tvcf` (单个过程) 与 `tadf` (S0/S1/T1：k_r、k_IC、k_ISC、k_RISC、T1 衰减，再解 S1/T1 动力学，给出瞬时 /
  延迟寿命与量子产率)；界面在“激发态/光谱”页。与精确的振动态求和对比 (一维与二维，频率变化、Duschinsky 转动、HT、
  促进模式；偏差 1e-13 至 3e-5)，并与位移谐振子 FGR 速率和细致平衡对比 (`tests/test_v52.py`)。174 个模式约 2 分钟。
- **形变势能带迁移率** (`dp.py`)：`dp-gen` 写出应变晶胞 (CIF 或 POSCAR) 与应变表格，`dp` 拟合弹性常数 C 与形变势 E₁，
  给出 Bardeen–Shockley 迁移率 (三维与二维) 以及晶体紧束缚能带上按形变势弛豫时间的玻尔兹曼输运 (不假设抛物带)；
  抛物带时玻尔兹曼结果回到 Bardeen–Shockley (`tests/test_v53.py`)。
- **项目文件** (`*.mobilis.json`，`project.py`)：`project new` (模板 crystal / emitter / deformation)、`project check`
  (用真实参数解析检查每一步)、`project run` (每步的日志与状态，`--only`、`--start`、`--set`)、`project show`。
  界面：文件 → 保存项目 / 打开项目，保存全部功能页的设置。
- **分步教程**：`docs/tutorials` 中 6 篇教程，演示文件在 `examples/` (`tests/test_v54.py` 检查每条教程命令的参数，并运行
  使用演示文件的命令)。
- **pip / conda 安装**：wheel 含数据文件 (此前包中缺少原子密度文件)，入口 `mobilis` 与 `mobilis-gui`，可选依赖 `[fast]`、
  `[md]`、`[all]`；`environment.yml` 与 conda-build 配方。

## v1.30.0
- **量子核隧穿 (费米黄金规则，全部振动模式)**：新模块 `tunneling.py`，跳跃速率 k = |V|²/ħ² ∫ dt exp[iΔG t/ħ − G(t)]，
  使用两种电荷态全部分子内模式的黄昆因子 (`reorg-decomp` 输出的两个 `*_modes.csv`)，可加经典部分 (外重组能，或
  `--classical-below` 以下的低频模式)。全部模式取经典时回到 Marcus，单个高频模式时回到 Marcus–Levich–Jortner
  (误差均 < 0.2 %，`tests/test_v51.py`)。
- 新命令 `tunneling --modes X_neutral_modes.csv X_ion_modes.csv --cif X.cif --temps 100,200,300`：各温度下
  k_FGR/k_Marcus、k_MLJ/k_Marcus 与零场迁移率 (解析张量，加 `--kmc` 同时跑 KMC)，写入 CSV。`kmc --rate fgr --modes …`
  在晶体图 KMC 中使用同样的速率 (可加电场与能量无序)。
- 界面的"方法比较"页与 `compare_methods` 可加入"FGR 张量"与"KMC (FGR)"两行 (勾选"加入量子核隧穿")，模式取自分解页。

## v1.29.1
- **一次运行只用一种语言**：中文界面下，原来以英文写的提示与帮助改为中文显示；英文界面下，剩余的中文提示也已翻译
  (新增约 400 条，`_cli_i18n_more.py`，包括 argparse 自身的提示、`diagnose` 与逐帧 TLT 的报告)。`tests/test_v50.py`
  在两种语言下检查代码中的全部提示与帮助，并实际运行 `diagnose` 和两个帮助页面；新加的提示若没有翻译，测试会失败。
- 程序退出时关闭 EHT 工作进程 (Windows 下不再出现 "Exception ignored ... weakref_cb")。

## v1.29.0
- **ORCA 与 xtb 计算层级**：扫描与主动学习可用 ORCA (任意泛函与基组，`scan level --engine orca --method "B3LYP D3BJ"
  --qc-basis def2-SVP`，学术免费) 或 xtb (GFN1/GFN2，每个二聚体数秒) 计算耦合。单体 A 只算一次 (`run_mono.sh` / `.bat`
  → `mono.molden.input`)，每个二聚体算 B 与 AB；耦合由 Molden 文件 (`orca_2mkl -molden`、`xtb --molden`) 的二聚体投影得到，
  B 的轨道相位按 p 系数与参考单体对齐，整个扫描中 V 的符号一致 (与 ADF 冻结片段相同)。生成 bash 与 Windows 批处理；
  预检查、收集、曲面拟合与 `ceds al` 用法与 ADF 层级相同。程序不在 PATH 中时用环境变量 `ORCA_EXE` / `XTB_EXE` 指定。
- **numba 加速 EHT 基线** (可选，`pip install numba`)：分子间重叠块改为编译的循环并筛除可忽略的高斯原函数对，
  结果与原来一致到机器精度；未安装 numba 时仍用 numpy。`python tools/bench_eht.py 晶体.cif` 可在本机比较两者速度。

## v1.28.3
- **并行 EHT 修正线程过载**：工作进程改为每个只用 1 个 BLAS/LAPACK 线程。此前每个工作进程默认开与核数相同的 BLAS 线程
  (MKL / OpenBLAS)，J 个进程同时运行时机器上有 J × J 个线程，并行 EHT 可能比单进程还慢 (红荧烯 MD 耦合统计由
  几十分钟拖到几小时)。5 万个构型以上的批量计算报告进度。数值不变。

## v1.28.2
- **MD 耦合统计显示进度**：`ceds md` 跑完 MD 后，逐个二聚体报告构型数；构型数 ≥ 2 万时报告进度与剩余时间
  (Δ-GP 曲面的每个构型都要算 EHT 基线：红荧烯 1×12×8 超胞每个二聚体 1.4×10^5 个构型)。数值不变。
- **轨迹自动保存与重用**：轨迹默认连同设置 (温度、超胞、MD 参数、力场、电荷、晶格) 保存到当前文件夹的
  `md_traj_<cif>_<超胞>`，再次运行同样的计算时直接读取，不再重跑 MD。`--rerun-md` 强制重跑，`--no-save-traj` 不保存，
  `--save-traj DIR` 指定文件夹。

## v1.28.1
- **逐帧 TLT 提速**：耦合统计 (高斯与 MD 分布抽样、形状、相关) 用约 300 帧 (`--frame-stride K` 指定每 K 帧取 1 帧；30 ps、20 fs 一帧时 K = 5)，
  逐帧哈密顿量仍是同样的 N 帧；每算完一条键报告进度与剩余时间。
- **EHT 基线并行**：Δ-GP 曲面的 EHT 基线在大批量计算 (MD 耦合、逐帧 TLT) 时用多进程 (`--jobs N`，默认全部 CPU 核)。
  红荧烯 1×12×8 超胞的逐帧 TLT 一步由约 13 h 降到 8 核 1 h 以内。

## v1.28.0
- **激子输运 `exciton`**：跃迁电荷由内置 INDO/S–CIS 计算或读取 Gaussian TD-DFT 输出 (`--charges log`，`--write-gjf` 写输入)；
  晶体中全部近邻对的 TrESP 激子耦合 (光学屏蔽 f = 1/n²)、k = 0 Davydov 劈裂、Marcus 激子跳跃速率 (`--lambda`)、扩散张量、
  扩散长度 L = (2Dτ)^1/2 (`--tau`) 与 KMC 检验 (`--kmc`)。`--md-ps` 另做刚体 MD，给出激子耦合的热统计 ⟨V⟩、σ_V。
- **区间校准检查 `ceds al --al-calib-report`**：只报告，不写新一轮。每个近邻对给出两种载流子的 c_LOO、标准化留一残差落在 ±1.96 内的比例，
  以及 c = 1.5、2.0、2.5 与 c_LOO 下 σ_V 的 95% 半宽；写出 `<名称>_calib_report.json`。
- **`ceds md` 晶格稳定性检查**：每个温度检查 U_eq 与 CIF 晶体学值之比 (> 2 倍警告)、采样段后半段与前半段 U_eq 之比 (> 1.3)、
  首末四分之一段分子质心的偏移 (> 0.5 Å)，多个温度时检查 U_eq/T 相对最低温度 (> 1.5 倍；简谐晶格 U_eq ∝ T)。
  失稳的温度在汇总与 CSV (`U_eq_growth`、`drift_max_A`、`lattice_stable`) 中标出。

## v1.27.0
- **光电导 `photocond`**：计算光照下的光生载流子与光电导。输入激光波长、吸收系数、膜厚与反射率、光强 (可给多个值，W cm⁻²) 或脉冲能量密度、
  电场、温度、电子与空穴迁移率 (直接给出，或从 `ceds md` 结果按温度读取)、介电常数、激子结合能 (`--eb`，或 `--et` 与 `--eopt`) 和单重态激子寿命。
  对每个光强与电场输出：激子产生率、自由载流子产率 η (Onsager–Braun 解离与激子衰减 (如单重态裂分) 竞争)、自由载流子产生率 G = η g、
  稳态浓度 n (Langevin 复合，`--zeta` 为缩减因子；`--tau-trap` 加陷阱复合)、载流子寿命、Δσ = e n (μe + μh) 和光电流密度。
  给出多个光强时打印 Δσ ∝ I^k 的局部指数 k (0.5：Langevin 双分子复合；1：单分子复合)。`--fluence` 另给出短脉冲后 Δσ 的衰减。
  图形界面新增“光电导”页（迁移率菜单）：迁移率可手动填写或从 `ceds md` 结果读取，ε 可取极化位点能页的值；结果表含指数 k，
  并绘出 Δσ–光强、η–电场与脉冲后 Δσ(t) 三图，可导出 CSV 与 PNG。
- **区间校准 `ceds al --al-calib loo`**：每个近邻对的校准因子由其 DFT 点的留一法标准化残差给出 (同一点的全部对称像一起留出；固定超参数、
  重新估计基线系数的解析式)。默认仍为固定因子 c = 2.0；两种方式下结果表都列出各对的 c_LOO。
- `ceds md`：每个温度的 MD 每完成 5% 的步数报告一次进度、已用时间与预计剩余时间。

## v1.26.0
- **逐帧 TLT `ceds md --frame-tlt [N]`**：在 MD 超胞上用 N 个 MD 帧 (默认 24) 的哈密顿量计算瞬态局域化迁移率，
  并在同一格子上与两种独立抽样比较：每条键按 N(⟨V⟩, σ_V) 抽样 (通常的 TLT)，以及按该类键的 MD 实际分布抽样。
  三者之差把高斯近似的误差分成"分布形状"与"键间相关"两部分。输出每类键耦合的偏度、峰度，以及共用一个分子的两条键之间的耦合相关系数，
  表格写入 `<out>_frames.csv`。超胞在两个传输方向上至少 8 个晶胞 (建议 12–16，例如 `--supercell 12,12,2`)；含对映异构分子的晶体不适用。
- **耦合曲面数据库 `db add / list / export`**：每个晶体一个文件夹，存放算完的 DFT 二聚体 (`dimers.csv`，列与 `all_results.csv` 相同，含能量分解)、
  坐标 (`structures.xyz`) 和 `record.json` (分子式、点群、晶胞、空间群、CCDC 编号、计算级别、主动学习轮数与各对 DFT 点数、重组能、
  MD 统计、μ(T)、快照检验)。`--no-cif` 只记录晶胞与编号、不复制结构文件；`db export` 把所有晶体的二聚体合并成一张表，供训练模型使用。
- 刚体 MD：邻接表先按分子质心距离筛选 (分子对列表不变，大超胞构建快得多)。

## v1.25.0
- `diagnose --uq`：以概率给出输运区。最大耦合按四晶体基准中 EHT×k 相对 B3LYP 二聚体投影的误差抽样，λ 与声子 σ_J/|J|
  取对数正态分布；输出 P(跳跃)、P(瞬态局域)、P(类能带)、2|J|/λ 的 90 % 区间以及决定不确定度的输入 (`--lam-rel`、`--uq-samples`、`--seed`)。
- 扫描项目：手动删除的扫描文件夹会被跳过并给出警告，`ceds` 不再因此中断。

## v1.24.0
- **命令行默认英文**：全部子命令的帮助与输出信息改为英文 (投稿 Computer Physics Communications 时审稿人需要运行程序)；
  中文用 `python -m mobility_tool --lang zh <子命令> ...` 或环境变量 `MOBILIS_LANG=zh`，图形界面里切换过语言的用户也沿用界面的设置。
- `kmc-validate --cif 晶体.cif`：加入多分子晶胞的晶体图 KMC 与均匀化精确解的比较 (软件内 EHT 转移积分)。
- 新增 `examples/test_run`：不需要 Gaussian / ADF 的完整测试算例 (约 40 s)，含期望输出并自动逐项比较；
  新增英文用户手册 `docs/USER_MANUAL.md` (含全部命令参考)。
- **传输机制诊断 `diagnose`**：由 CIF 与两个重组能，用软件内 EHT 耦合与刚体简谐声子在几秒内给出 2|J|/λ、σ_J/|J|、层间/层内耦合比与前线轨道的 π 成分，
  判断跳跃 / 中间区 / 瞬态局域化，并给出推荐的模型与命令 (阈值见 mobility_tool/diagnose.py 的说明)。
- **π 前线轨道识别**：EHT 计算给出 HOMO/LUMO 的 π 成分 (重原子 p 轨道沿局部法向的分量)，HOMO 或 LUMO 是 N/O 孤对等 σ 轨道时给出警告；
  `eht-ti`、`kmc`、`tlt` 加 `--pi` (Python 中 `pi=True`) 改用最高占据 / 最低空的 π 轨道。四氮杂芘类分子 EHT 的 HOMO 是孤对 σ 轨道 (π-HOMO 为 HOMO-2)。
- CIF 读取：循环表头之间有空行的文件 (部分 CCDC 旧文件) 不再报错。
- **分子坐标系修正**：单体 (如气相优化结构) 按惯量主轴放到晶体分子上偏差较大时 (主惯量近简并的赝对称分子，如 mer-Alq3)，
  改用重原子最小二乘拟合确定坐标系。此前这类分子在晶体中可能被转错几十度，MD 晶格能为正 (β-Alq3：+22 → −27 kcal/mol；用晶体单体 −39)。
- ZINDO：与参考单体只能非真转动叠合的分子 (非平面分子的反演 / 镜像) 改用完整的二聚体 INDO/S 投影，不再中止。

## v1.23.1
- **标量迁移率改用无规行走式**：`mobility` 与界面中的标量 D 改为 D = (1/2n) Σ k r² (n = 3 时等于迁移率张量的迹 / 3)。
  此前默认输出的 Deng–Goddard 式 D = (1/2n) Σ r² k P 多乘了跳跃概率、没有除以停留时间，系统偏小约有效近邻数倍
  (例如蒽电子 0.33 对 1.84 cm²/Vs)；现在只作为对比另行输出 (JSON 键 `mobility_DG_cm2_Vs`)。
  `compare` 的 marcus_scalar 方法保持 Deng–Goddard 式，名称中注明“供对比”。
- `polar` 外推图横坐标单位显示修正。

## v1.23.0
- **声子分辨的动态无序 (`ceds phonons`)**：全晶体刚体晶格动力学 (与 `ceds md` 同一力场) → q 网格上的 6Z 支声子 →
  每支声子对每个二聚体转移积分涨落 σ_V 的贡献，以及去掉这一支时 TLT 迁移率的变化，用来找出限制迁移率的“杀手声子”。
  - 固定实验晶胞的刚体弛豫；力常数只需移动参考晶胞中的 Z 个分子；q 网格与超胞相容 (等价于超胞 Γ 点，已用力常数矩阵
    直接求逆验证)。
  - 非局域电声耦合 g = ∇V · (J_A ε_A + J_B ε_B e^{2πiq·t})：耦合曲面 (DFT 主动学习 GP、扫描曲面或软件内 EHT) 的梯度 ×
    二聚体几何参数对 12 个刚体坐标的雅可比矩阵。经典或量子 (`--ph-quantum`) 振幅。
  - 每支声子的运动成分 (沿长轴 / 短轴 / 法线的平移与转动)，σ² 的频率分布与运动分布；`--ph-gamma` 另给出只用 Γ 点的
    常见做法作对照；`--ph-htau-auto` 用 σ² 加权的平均 ħω 作为 TLT 的 ħ/τ。
  - 输出 CSV (各支、各二聚体、各 q 点) 与谱密度 / Δμ 图。Python 接口：`mobility_tool.phonons`。
  - **外部 DFT 声子** (`--ph-external mesh.yaml`)：读 phonopy 的 mesh.yaml / qpoints.yaml / band.yaml (VASP、QE、CRYSTAL 等
    经 phonopy 接口)，代替力场声子。原子按元素和周期距离自动与 CIF 中的分子对应 (原子顺序、笛卡尔系取向、Å/bohr 均可不同)，
    每个模的原子位移按质量加权投影到各分子的刚体平移和转动上，报告每支的刚体成分 (分子内形变对耦合的影响不计)。
    phonopy 设置：晶胞与 CIF 相同 (`PRIMITIVE_AXIS = 1 0 0 0 1 0 0 0 1`，可以是 DFT 优化后的晶胞)，`MESH = na nb nc`，
    `GAMMA_CENTER = .TRUE.`，`MESH_SYMMETRY = .FALSE.`，`EIGENVECTORS = .TRUE.`。

## v1.22.1
- `polar`（极化位点能 P±）：晶胞中对称等价的分子只算一次，其余直接沿用 (判据：把分子映到分子并保持晶格和全部原子电荷的
  等距变换，含单体自身的对称操作)。萘、蒽、菲、红荧烯等全部分子等价的晶体耗时减为 1/Z；并五苯 (P-1) 的两个分子不等价，照旧分别计算。
  等价分子的位点能差为严格的零，不再带团簇截断的数值噪声。
- 计算包 `collect.py`：子命令的输出直接显示 (可看到 `polar` 的进度)，强制 UTF-8 输出，失败时给出提示。

## v1.22.0
- **角分辨迁移率默认改用修正式**：μ(φ) = e/(2k_BT) Σ W_i r_i² cos²γ_i cos²(θ_i − φ)，即无规行走迁移率张量在 φ 方向的投影。
  Wen 等 (PCCP 2010) 的原式多乘了跳跃概率 P_i 而没有平均停留时间的倒数 ΣW：整体偏低约有效近邻数倍，并按 W_i²
  加权压低弱路径。四个有完整飞行时间数据的晶体 (萘、蒽、α-苝、菲) 上，各分量与实验之比的对数均方根由 1.95 降到 0.71。
  原式保留为选项：命令行 `mobility2d / mobility3d --model wen`，界面“角分辨迁移率”中的“公式”。
- 新增作图函数 `plots.figure_coupling_parity`、`figure_angular_benchmark`、`figure_benchmark_errors`。

## v1.21.2
- 修正 ZINDO/MOO：晶体中由滑移面 / 螺旋轴产生的分子原子顺序可能与参考分子不同，此前按原子序号刚性叠合会得到错误的 J
  (例如蒽、苝中部分二聚体差几倍)。现在按元素和几何自动重新对应原子 (命令行 `zindo pair`、界面与 Python 接口)。
- 迁移率张量按晶体点群平均：`crystal` 导出的 dimers.json 记录点群；每个晶胞多于两个分子 (如 Z = 4 的苝) 时，
  单个参考分子的近邻不满足晶体对称，此前张量出现本应为零的分量。旧的 dimers.json 可用 `mobility --cif` 补上点群。
- 注意：Z > 2 或分子间跳跃不成 ±v 对的晶体，单参考分子的随机行走张量只是近似；精确值用 `kmc`
  (或 Python 接口 `kmc.analytic_equivalent_sites`)。

## v1.21.1
- ADF 二聚体输入的片段映射容差由 0.01 改为 ADF 建议的 0.1：C8-BTBT 的一个构型中 ADF 求出的转动偏差为 0.028
  (片段 B 实为 A 的精确刚体像，误差 5e-11)。已生成的 `.run` 用 `python -m mobility_tool.fix_adf_tol <目录>` 更新
  (默认 --tol 0.1)。

## v1.21.0
- `ceds al --al-goal mu`：以迁移率为目标的主动学习。把各近邻对曲面的后验协方差线性化地传递到 TLT 迁移率
  (dμ/d⟨V⟩、dμ/dσ_V 用中心差分)，每轮在全部近邻对中按 μ 的后验方差共选 `--al-batch` × 对数 个构型；
  μ 的 95% 区间半宽 ≤ `--al-mu-target` (默认 0.01) 时停止。并五苯回测：128 个 DFT 二聚体时两种载流子的 μ
  误差均 < 0.3% (IMSE 168 个)。已有任务可用 `--al-goal sigma / mu` 切换，已算数据全部保留。
- `ceds al --al-budget [N]`：迁移率的误差预算 (曲面后验、热运动样本、TLT 无序实现数、其它 ħ/τ、
  `--al-budget-sigma-e` 给出的位点能无序)，每项只改变一个因素。
- TLT 的速度矩阵改为稀疏计算，并跳过不在平面内的方向 (结果不变)。
- 某一轮的扫描目录被删除时，`ceds al` 按保存的选点重新写出该轮 (构型、编号、批处理不变)。

## v1.20.4
- ADF 二聚体输入改为 `SYMMETRY NOSYM tol=0.01`。ADF 用数值方法求主片段 (mono.t21) 到片段 B 的转动，长分子末端的误差会超过
  默认容差 1e-3 而报 `NO TRANSFORMATION FOUND` (C8-BTBT：最大偏差 0.0045，而 B 与 A 的刚体叠合误差为 6e-11)。
  耦合值不受影响；已生成的 `.run` 可用 `python -m mobility_tool.fix_adf_tol <目录>` 补上容差。
- `polar --gjf` 会先建立输出目录。

## v1.20.3
- 主动学习的区间标定改为沿主动学习路径进行 (此前混入了随机选点的序列)：并五苯 52 次检查中，未放大的 σ_V 95% 区间
  覆盖 DFT 值的比例为 Δ-GP 77%、普通 GP 62%；放大 2.0 倍后为 98% / 96%。两种曲面的放大系数统一为 2.0
  (原来 GP 1.5、Δ-GP 3.4)。按收敛判据自动停止时，四个近邻对共需 138 个 DFT 二聚体 (Δ-GP；普通 GP 218 个)，
  停止时 σ_V 误差 ≤ 1.3%。原来的 3.4 过于保守 (Δ-GP 要 178 个)。曲面本身不变；正在进行的任务下一轮起按新判据收敛。

## v1.20.2
- 修正：迁移率表中给出 x, y, z 的路径，r / θ / γ 一律按矢量与当前传输平面计算。此前若载入的配置文件里同时写了 θ = 0，
  会沿用这个值，角分辨图把所有路径当成同一方向 (μ_min ≈ 0)。更换传输平面时表中的 r / θ / γ 也随之更新。

## v1.20.1
- 界面与文档中不再引用其它商业软件的名称：橄榄色标题栏的配色主题改名为“经典灰”，结构背景改名为“深蓝渐变”。
  旧设置中保存的主题名会自动回到默认主题。

## v1.20.0
**Δ-学习耦合曲面** (`ceds al`，新任务默认开启)：
- GP 的均值不再是常数，而是 β₀ + β₁·V_EHT(q)：软件内 EHT (每个构型约 10 ms) 给出耦合随几何变化的主要形状，
  GP 只学习 DFT 与缩放后的 EHT 之差。β 由数据估计 (通用克里金 / REML)，自动处理 EHT 的整体低估与符号；
  β 的不确定度计入后验方差。EHT 的 B 分子用同一套单体轨道旋转得到，相位与 ADF 片段法一致。
- 并五苯回溯检验 (400 个 MD 快照的直接 ADF 计算作检验集，四个近邻对)：主动学习时每个近邻对 16 个 DFT 点即可使
  耦合 RMSE < 1 meV (普通 GP 需要 40 个)，σ_V 误差 < 5% 需要 24 个 (普通 GP 32 个)，TLT 迁移率误差 < 5% 需要 12 个
  (普通 GP 20 个)。
- 后验区间的标定：Δ-GP 的区间放大 3.4 倍 (CI_INFLATE_DELTA)。v1.20.3 重新标定为 2.0，见上。
- 每轮报告 EHT 基线与已算 DFT 的相关系数；r < 0.8 时提示 (曲面仍然正确，只是优势变小)。
- `--al-delta auto|on|off`：已有任务保持原设置，on / off 可随时切换 (已算的数据全部保留)。

**曲面不确定度 → 迁移率**：收敛后自动把 GP 后验传递到 TLT 迁移率 (`--al-mu-draws`，默认 30 次抽样)，
给出只含耦合曲面误差的 μ 95% 区间。Python 接口 `alsurface.mu_posterior`。

修正：
- smoke_gui 在 Windows 上的两处测试问题：程序路径按规范化路径比较 (/tmp/fakeams 与 C:\tmp\fakeams)；
  本机没有 bash 时跳过运行模拟 ADF 脚本的几项。

## v1.19.1
- 修正：“最近打开的结构”中有已删除的临时文件时，Windows 上 (拒绝访问) 每次打开“文件”菜单都报错。失效记录现在自动清除。
- 测试不再把临时文件写进用户自己的最近文件列表 (smoke_gui 此前在设置隔离配置之前就打开了 t.cif)。
- test_gui_real：先测英文界面再测中文，避免两个主窗口同时存在；Windows 上窗口尚未完成布局 (宽度为 1) 时等待后再测量，不再误报“截断”。

## v1.19.0
**流程图 (任务 → 新建流程…，Ctrl+L，工具栏“流程图”)**：
- 把多个阶段串成一个任务一次运行：Gaussian (结构优化 / 四点法重组能 / 激发态 / 转移积分 / BSSE / ESP / FCHT)、
  ADF (二聚体 / 晶体全部近邻)、软件内 (搜索近邻二聚体 / EHT 转移积分 / Marcus 迁移率 / KMC)。
- 前一阶段的结果自动交给后一阶段：优化后的结构 → 后续 Gaussian 阶段；四点法 λ → 迁移率 / KMC；各二聚体 J → 迁移率。
  完成后 J 与 λ 自动填入“迁移率”页，可继续做角分辨与三维分析；全部结果汇总在 flow_results.json。
- 双击阶段打开设置：Gaussian / ADF 阶段用与“运行 Gaussian / 运行 ADF”完全相同的对话框 (底部改为 确定 / 恢复默认 / 取消)。
- 三个模板：EHT 快速筛选；Gaussian 完整流程 (优化 → 重组能 → 二聚体 → 晶体 J → 迁移率)；Gaussian 重组能 + ADF 晶体 J。
- 运行前检查阶段依赖 (例如迁移率阶段之前没有 J)；任一阶段失败时后续阶段跳过并标红；可随时停止。
- 流程可保存为 *.mflow，服务器上也能运行：`python -m mobility_tool.flow 流程.mflow 工作目录 --cif 晶体.cif`。
- Marcus 迁移率阶段对多分子晶胞同时给出均匀化精确解 (见 v1.18.0)。

**界面字体与配色** (参照常用材料与量子化学建模软件的界面规范)：
- 视图 → 主题配色：专业浅色 (默认)、经典灰、深色。
- 浅灰界面框架 + 白色工作区，只用一种强调色 (按钮、选中项、链接)；绿 / 橙 / 红只用于状态 (完成 / 警告 / 失败)。
- 界面字体 9 pt (Windows：中文 Microsoft YaHei UI，英文 Segoe UI)；日志与输入文件预览用等宽字体；标题只比正文大 3 pt。
- 图始终白底深色文字 (便于直接用于论文)，不随深色主题变化。

其它：
- 输入生成移到 run_inputs.py，不依赖界面 (流程引擎、命令行与测试共用)。
- 关闭主窗口时取消任务管理器 / 流程图的定时刷新 (此前偶尔在终端打印 invalid command name … poll)。

## v1.18.0
界面按计算流程重新组织：
- **主窗口**只显示结构：工具栏 (打开、图片、观察方向、测量、取代、结构面板、近邻二聚体、EHT → μ、Gaussian…、ADF…、迁移率…、任务)，
  橄榄色标题栏显示名称 · 化学式 · 空间群 · 晶胞；显示、取代、显示范围、晶胞缩放、分子列表、二聚体搜索放在右侧可隐藏的结构面板 (Ctrl+B)，按标签页分区。
- **菜单**：文件 / 编辑 / 构建 / 视图 / Gaussian / ADF / 迁移率 / 分析 / 任务 / 窗口 / 帮助。
  “构建”处理模型；“分析”读取已完成的计算；“任务”为任务管理器与程序路径。
- **运行 Gaussian…** (Ctrl+G)：一个对话框完成设置。标签页：计算 (结构优化+频率 / 四点法重组能 / 激发态 S0·S1·T1 / 二聚体转移积分 /
  抵消校正 / ESP 电荷与极化率 / FCHT)、泛函与基组、溶剂、资源、附加输入、预览输入；底部为任务名与“运行 / 写出输入文件 / 恢复默认 / 关闭”。
  结构取自主窗口 (当前分子、选中的两个分子或晶体全部近邻二聚体) 或文件。
- **运行 ADF…**：片段法转移积分 (选中的两个分子 / 二聚体文件) 与晶体全部近邻二聚体批处理，同样的标签页与按钮。
- 其余功能各自在独立窗口中打开，窗口内按分区成标签页，关闭时保留设置与结果；首次使用时才创建，启动更快。
- 界面中去掉 xtb (命令行保留)。

速度：
- 旋转 / 缩放晶体时用轻量预览绘制 (约快 5 倍)，松开鼠标后恢复完整光照；渐变背景改为色带，完整绘制也更快。
- 转移积分 (EHT / ZINDO)、重组能分解改在后台线程计算，界面不再卡住。

修正：
- **“沿 a / b / c 观察”会把晶格矢量原地归一化为 1 Å**，之后的近邻搜索 (近邻距离 1、2、3 Å)、导出二聚体 (原子重叠报错)、应变扫描 (曲线不变) 全部出错。
  角分辨迁移率以晶格矢量为传输平面时也有同样问题。均已修正并加回归测试。
- KMC 精度自检第 D 项 (多分子晶胞) 的“精确解”只在每个分子的跳跃矢量成 ±v 对时成立；DNTT (P2₁) 等不满足，导致 −35% 的假偏差。
  改用周期格子随机行走的均匀化精确解 (修正位移 χ)，DNTT 现为 −2.7%，在统计误差内。
- 转移积分页“结果填入迁移率表”在只算了单个二聚体 (EHT / ZINDO / Gaussian / ADF) 时也能用。
- 测试用的假 Gaussian 在 Windows 上改为 .bat (此前 smoke_gui 在 Windows 上报 WinError 193)。
- matplotlib 字体按字回退：雅黑缺少的上标负号 (cm²V⁻¹s⁻¹) 改用 DejaVu Sans 显示，不再警告。

## v1.17.2
界面整理（高分屏与英文界面）：
- Windows 显示缩放为 125% / 150% 时，字体随之放大而左侧控制栏宽度不变，导致按钮、下拉框和说明文字被截断。现在面板宽度、表格列宽、换行宽度都按屏幕缩放计算，内容放不下时面板自动加宽 (不超过窗口的 42%)。
- 一行放不下的按钮自动折成两行；并排的“标签 + 输入框”表单放不下时改为每行一项；过长的说明文字和选项自动换行。
- 普通按钮加浅色底和边框，与文字标签区分开；复选框随屏幕缩放放大。
- 英文界面：“Browse” 等按钮不再被截成 “Brows”；结构页六个 “Along” 按钮改为 “View along a / b / c / x / y / z”；导航栏两个过长的页名缩短；部分下拉框 (代理模型、取代基团) 显示中文、且选英文选项后读回的值不对，已修正。
- 相互作用能页的结构图与能量图各占一半，不再把能量图挤成一条。
- 新增 `tests/test_gui_real.py`：打开真实窗口，检查中英文 15 个页面无截断、字体缩放，并跑通 CIF → EHT → 迁移率；没有显示器时自动跳过。

## v1.17.1
Windows 兼容性修正（中文 Windows 上 `tests\run_all.py` 的 18 项失败）：
- 中文 Windows 控制台为 GBK，输出 Å、²、⟨⟩、∇ 等字符时报 `UnicodeEncodeError`；现在无法显示的字符以 ? 代替，计算与输出文件不受影响。
- 未装 WSL 发行版时，`C:\Windows\System32\bash.exe` 只是 WSL 启动器；查找 shell 时跳过它，改用 AMS 自带 bash 或 Git-Bash，都没有则提示在 ADFjobs 中运行 .run 文件。
- 未安装 scikit-image 时，测试跳过 ESP 表面部分（等值面功能仍需 `pip install scikit-image`）。
- `tests/run_all.py --ioenc gbk` 可在任何系统上模拟中文控制台；CI 增加此项。

## v1.17.0

**对映体 (手性分子的中心对称晶体)**
- mer-Alq3、Ir(C^N)2(acac) 等手性分子在 P-1、P2₁/n 等中心对称晶体中，一半分子是另一半的镜像，不能只用转动 + 平移重合。
  现在自动识别：这些分子的坐标系取非真转动，二聚体参数只描述真转动部分并加 mirror 标记，B 用镜像单体构建；
  晶体结构的重建误差为 0 (此前 Alq3、Ir-OO 的单体–晶体分子 RMSD 达 1.8–2.4 Å)。
- ADF：对映体二聚体的 B 片段引用镜像单体的片段文件 mono_m.t21 (`scan level --mirror` 生成 mono_m.run；
  批处理与运行前检查会提示)。
- 全晶体刚体 MD：镜像分子用镜像体坐标，取向仍为真转动，积分方法不变 (NVE 能量守恒检验通过)；快照与主动学习构型带 mirror 标记，
  GP 不对对映体对做 A↔B 交换增广；极化位点能的 MD 快照同样处理。
- 力场：增加 Al、Ga、Mg、Li、Be 的 UFF 参数和 Al、Ir、Pt、Cu、Zn、Ru、Os、Au 等原子质量 (此前含 Al / Ir 的晶体无法做 MD)。
- `--md-charges LOG`：MD 静电改用 Gaussian ESP 电荷 (pop=mk，按单体原子顺序自动对应)；含 N、O、金属的分子建议使用。

## v1.16.1

- `ceds al --al-seed SCAN[,SCAN]`：把项目中已有扫描 (如先前的局部扫描) 里已算完的构型作为主动学习的初始训练数据；
  未算完的构型不计入、不阻塞。有足够种子数据的近邻对第 1 轮直接按 IMSE 补点，已收敛的不再计算。
- 红荧烯 (CCDC 605654, 293 K) 模拟检验：π 堆积对 G1 约 22 个、T 形对 G2 约 32 个 DFT 点即收敛 (原局部扫描方案 286 个)。

## v1.16.0

- 主动学习耦合面 (`ceds al`)：高斯过程 (各向异性 SE 核，ML-II 超参) 拟合 DFT 转移积分，利用晶体对称性扩充数据；
  每轮在热运动样本上按积分方差下降 (IMSE) 选出一批构型并写成 ADF 输入，算完 collect 后重新运行同一命令，
  软件重新拟合，并用后验联合采样给出 ⟨V⟩、σ_V 的置信区间，判断是否需要下一轮。全部近邻对收敛后
  `ceds md --al-surfaces NAME` 直接用 GP 耦合面做热涨落统计和 TLT。
- 区间校准：并五苯真实 DFT 回测中未放大的 95% 区间只覆盖 34/52 例，默认放大 1.5 倍 (约 90% 覆盖)。
- 并五苯回测：每对 24–40 个 DFT 点时 σ_V 误差 ≤ 4%、快照 RMSE ≤ 1.1 meV；同样点数随机选点中位误差 4–7%，最差 15–21%；
  原二次拟合用 273 个点，σ 误差最高 8%。

## v1.15.0

- 无定形形貌：DFT 校准。先用 EHT 或 ZINDO 算全部近邻对，按 |J| 分布挑出约 20 对代表性二聚体做 DFT，
  空穴、电子各拟合一个比例系数 k (过原点最小二乘)，全部对 J ← k·J_半经验，有 DFT 值的对直接用 DFT 值。
  也可手动给定 k。界面：“无定形形貌 (MD)”页 → DFT 转移积分与校准；命令行：
  `morph --export-dimers DIR --calib-pairs 20`，算完后 `morph --calibrate DIR` (或 `--calibrate-csv`、`--scale-h/--scale-e`)。
  导出的 _pairs.csv 同时给出校准前的半经验 J。
- `zindo bench`：空穴、电子分开统计 (k、R²、MAE、|J| > 20 meV 的相对误差及按 k 缩放后的相对误差)，图改为两个子图。
  并五苯 18 个构型：ZINDO 相对 B3LYP 空穴 k = 1.10、电子 k = 0.80，合并统计会掩盖这一差别。

## v1.14.3

- 左侧导航栏可隐藏：点左上角 ☰、按 Ctrl+B 或菜单 视图 → 显示 / 隐藏导航栏；状态在下次启动时保持。
- 导航栏宽度按最长的页面名自动确定，长名称不再被截断。

## v1.14.2

- 修正：迁移率方法对比页的 MLJ 栏在同一容器中混用 pack 与 grid，真实 Tk 下界面无法启动。
- 界面测试的模拟控件按真实 Tk 的规则检查布局 (同一容器不能混用 pack 与 grid)，此类错误在发布前即可发现。

## v1.14.1

**极化位点能的外推修正**
- 诱导项默认用最大半径的值加 Born 尾项外推 (ε 取 Lorentz–Lorenz 估计)；1/R 拟合及其斜率对应的 ε 作为对照。
  并五苯检验：从 22–34 Å 出发的 Born 外推相差 < 0.02 eV；小团簇 (≤ 22 Å) 的 1/R 拟合斜率不合理、会高估约 0.2 eV。
- 静电与交叉项在球形截断下条件收敛、随半径摆动：取最大几个半径的平均，摆动幅度作为位点能差的误差；
  位点能差小于两倍误差时给出提示。默认团簇半径 14–30 Å (命令行)；界面默认 14–22 Å 的快速估计。
- 并五苯 (B3LYP/6-31G(d) ESP 电荷，极化率缩放到 DFT 42.8 Å³)：P+ = 1.09 eV，P− = 0.90 eV，和 1.99 eV
  (Tsiper & Soos 2003：2.01 eV)；两套分子的位点能差 ±2 ± 12 meV，与零无显著差别 (此前 ≤ 22 Å 得到的 ±27 meV 是截断假象)。

## v1.14

**三维各向异性迁移率**（迁移率页“三维各向异性迁移率”；命令 `mobility3d`）
- μ(n̂) = n̂ᵀ M n̂ 画成三维曲面 (半径 = 该方向的迁移率)，可用鼠标旋转；两种模型：
  Wen 公式的三维推广 M = e/(2k_BT) Σ m W P r rᵀ (任一平面上的截面与二维极坐标图完全相同)，
  或无规行走迁移率张量 μ = e/(k_BT)·½ Σ m W r rᵀ (与 KMC 一致)。
- 图中标出主轴、晶轴 a、b、c 与传输平面内的截面；文本给出主值、主轴方向及其晶体学方向 [u v w] 与和 a、b、c 的夹角。
- 导出 300 dpi 图片与可在浏览器中旋转的 HTML。
- 出版图的字体按 font.family 逐字回退：拉丁字符用 Arial，中文自动用雅黑 / 黑体 (此前图中的中文可能显示为方框)。

## v1.13

**ZINDO/MOO 转移积分 (轨道投影法)**（模块 `mobility_tool/zindo.py`；命令 `zindo`）
- 软件内 INDO/S (ZINDO/S) 闭壳层自洽场：Zerner 参数 (取自 MOPAC)，Mataga–Nishimoto γ (f_γ = 1.2)，
  σ/π 重叠加权 1.267 / 0.585，Slater 轨道重叠按长椭球坐标精确积分。
- MOO：参考单体的 ZINDO 轨道只算一次，随分子刚性转动、平移，J = c_Aᵀ F_AB c_B，不做二聚体自洽场；
  每对约 2 ms。单体轨道可用软件内 INDO/S，或 Gaussian ZINDO 单体计算的 fchk。
- 二聚体 INDO/S 投影作为检验；并五苯 18 个构型上 MOO 与二聚体投影：斜率 0.985、R² 0.998。
- 转移积分页新增“软件内 ZINDO/MOO”；无定形形貌页与 `morph --coupling zindo` 可用 ZINDO 计算全部近邻对。
- `zindo bench-inputs`：由晶体生成检验集 (晶体近邻对 + 共面 / 滑移 / 转动构型) 的 Gaussian ZINDO 与 DFT 输入；
  `zindo bench`：汇总软件内 MOO、MOO (Gaussian 轨道)、二聚体 INDO/S、Gaussian ZINDO 投影、DFT 投影与 EHT。

**近简并能级的有效耦合**：Gaussian 投影法与 ZINDO 均可设简并阈值，与 HOMO / LUMO 能量差在阈值内的
轨道组 L_A、L_B 的耦合按 J_eff = √(Σ J_ij² / (N_A N_B)) 合并 (与简并轨道的任意组合无关)。

## v1.12

**无定形形貌 (MD → KMC)**（新页面“无定形形貌 (MD)”；模块 `mobility_tool/morphology.py`；命令 `morph`、`cif2gro`）
- 读取 GROMACS .gro (多帧、三斜盒子) 与 .pdb (CRYST1)；装有 MDAnalysis 或 mdtraj 时也读 .xtc / .trr / .dcd。
- 分子按残基拆分，跨周期边界的分子按最小像补齐；原子名自动推断元素 (可给对照表)。
- 每个分子用 DFT 参考单体刚性叠合 (重原子 Kabsch；原子对应关系自动求出，联合原子力场也可)；几何可取叠合后的
  参考单体或 MD 原子坐标。
- 近邻：最短重原子间距 < 截断 (含周期像)。转移积分：软件内 EHT，或导出 Gaussian 投影法输入后读回，或读入 CSV。
- 位点能：原子电荷静电，或静电 + Thole 诱导 (polar 模块)；给出 σ、近邻 ΔE 分布与位点能空间关联 C(r)。
- KMC：整个周期盒子为一个晶胞，位点能逐个分子给出；零场扩散与场迁移率。
- 方法对比页可选“无定形形貌”作为来源：比较只有 J 无序、相关位点能 (形貌给出) 与同 σ 的不相关高斯无序；
  依赖平移对称性的方法 (标量公式、解析张量、TLT、能带) 不再计算。
- `cif2gro`：晶体超胞写成 .gro，可作为 GROMACS 的起始结构。

## v1.11

**极化位点能**（新页面“极化位点能”，位于“迁移率”组；模块 `mobility_tool/polar.py`；命令 `polar`）
- 微静电模型：原子电荷 + Thole 诱导偶极 (线性阻尼，van Duijnen–Swart 原子极化率)。把晶体中一个分子换成带电态，
  计算静电 (电荷–四极)、交叉项与诱导能，诱导项按 1/R 外推到 R → ∞，得到固态极化能 P±、固态 IE / EA 与输运能隙。
- 各晶体学独立分子分别计算，给出子格子之间的位点能差。
- 由全晶体 MD 快照计算位点能的热涨落 σ_E (各子格子分别扣除平均值)。
- 电荷：Gaussian ESP 电荷 (中性 / 阳离子 / 阴离子，原子顺序自动对应)；没有时用 OPLS-AA 芳香 C/H 电荷 +
  EHT 前线轨道布居。可一键生成三个单点输入 (pop=mk，中性任务含 polar)，并把原子极化率缩放到 DFT 分子极化率。
- KMC 支持确定的子格子位点能 (可与高斯无序叠加)；方法对比页新增“Marcus KMC + 极化位点能”。
- 命令行：`python -m mobility_tool polar --cif x.cif [--neutral n.log --cation c.log --anion a.log] [--polar-log n.log]
  [--traj md_300K.npz] --ip-gas 6.59 --ea-gas 1.39 --out pol.csv`；`--gjf 前缀` 只生成 Gaussian 输入。

## v1.10

**迁移率方法对比**（新页面“迁移率方法对比”；模块 `mobility_tool/compare.py`）
- 同一套输入 (近邻图中的 J、重组能 λ、能量无序 σ、耦合涨落 σ_J) 一次算出：Marcus 标量公式、Marcus 无规行走张量、
  Marcus KMC (零场扩散 / 能量无序 / 场迁移率)、Marcus–Levich–Jortner KMC、Miller–Abrahams KMC、Bässler GDM 解析估计、
  瞬态局域化理论 (TLT)、能带 + 常弛豫时间，并可附加 CEDS (局域 MC / 全晶体 MD) 的结果。
- 输入来源：结构页晶体 J、迁移率页路径表，或 CEDS 的 ⟨V⟩ 与逐键 σ_V。
- 每个方法按输运区间给出适用性 (适用 / 边界 / 不适用) 与理由：2J/λ (非绝热跳跃)、σ/kT (静态无序)、σ_J/|J| (动态无序)、
  Ioffe–Regel 极限 (能带)。输出对比表、对数坐标条形图 (不适用的方法以浅色显示) 与 CSV。
- MLJ 的有效量子模 ħω 与经典部分 λ_s 可由重组能分解 (分解页的模式) 自动估计。
- KMC 新增 Miller–Abrahams 速率 (ν0 取该对的 Marcus 零偏速率)。

**界面**：左侧导航按“结构 → 单分子性质 → 电子耦合 → 迁移率”分组，当前页面高亮；内容区上方显示所在分组、页面名称与一句功能说明。

## v1.9

**全晶体刚体 MD**（CEDS 区的“全晶体 MD：σ_V 与 μ(T)”按钮；命令行 `ceds md`；模块 `mobility_tool/rigidmd.py`）
- 晶体超胞 (默认 4×3×2) 中所有分子同时作刚体运动，代替局域 MC 的“邻居固定” (Einstein) 近似，包含声学 (集体) 模式。
- 力场：芳香 C/H 用 OPLS-AA (含原子电荷)，静电用阻尼移位力 (DSF)；其他元素暂用 UFF LJ、电荷 0。
  积分：BAOAB Langevin + 刚体转动的对称分裂 (Dullweber–Leimkuhler–McLachlan)；分子坐标系不是惯量主轴系时自动换算。
- 每帧把超胞中每个晶体二聚体的全部实例换算为 (z, Δx, Δy, γ, θ, φ)，代入与 MC 完全相同的耦合曲面 → ⟨V⟩、σ_V、参数分配；
  平均结构移回实验结构 (可用 `--raw-geometry` 改用力场平均结构)。
- 由耦合的自相关时间 τc 直接给出 ħ/τc，可与 TLT 的 ħ/τ 参数对照；可同时计算多个 ħ/τ (`--htau-list`)。
- 输出：U_eq (扣除超胞整体漂移)、实验结构的晶格能 (与升华焓比较)、平动 / 转动温度、力场平均结构相对实验结构的偏移；
  μ(T)、σ = 0 对照、μ ∝ T^n；CSV、图与 npz 轨迹 (`--save-traj`)。
- 曲面组合 (MC 与 MD 通用)：“局域扫描 + 乘积模型 (T 对)”—— 平行二聚体用局域扫描，T 对用乘积模型 (G 网格 × Δx 扫描)；
  没有 ADF 输出文件时可直接给局域扫描的 results.csv (`--local-csv`)。
- **对称性较低的分子 (如红荧烯，C2h)**：晶体中每个分子的坐标系与参考单体逐原子匹配，刚性单体放回晶体与实际分子重合
  (此前对非 D2h 分子，主轴符号约定可能使部分分子的坐标系转了一个非对称操作的 C2)。并五苯等 D2h 分子结果不变。
- **分子坐标系可选“共轭主体”**（新建扫描项目时选择；命令行 `scan new --frame core`）：原点与坐标轴由最大的稠环体系确定，
  不含苯基等取代基；红荧烯的 π 堆积二聚体给出面间距 3.70 Å、长轴滑移 6.15 Å。
- **局域扫描范围可按全晶体 MD 确定**（`ceds local --md-half`，界面中对应复选框）：±3σ_MD，晶体没有原子位移参数时使用。
- **MD 快照检验**（“MD 快照 → ADF 批处理”与“快照检验：直接计算 vs 曲面”按钮；命令行 `ceds snapshots` / `ceds validate`）：
  从 MD 轨迹中为每个晶体二聚体等间隔取构型 (默认每对 120 个)，写成扫描项目中的 ADF 批处理 (与局域扫描共用 mono.t21)；
  算完后逐点比较直接计算的 V 与耦合曲面在同一几何上的预测，给出 MAE、RMSE、R²、⟨V⟩、σ_V 及 σ 比值的自助法 95% 区间。
  快照扫描只用于检验，不参与曲面拟合。

```bash
python -m mobility_tool ceds snapshots --cif pentacene_RT.cif --project pent_ceds --name md_snap \
    --temps 300 --pairs 1,2,3,7 --n-snap 120            # 也可用 --traj md_300K.npz 直接使用已保存的轨迹
# 在 ADFjobs 中运行 scans/md_snap/batch_md_snap_*.run，然后：
python -m mobility_tool ceds validate --cif pentacene_RT.cif --project pent_ceds --name md_snap \
    --g-csv scan_Gresults.csv --fdx-csv results_roll_dx.csv --out md_snap_validation.csv
```

- 复现并五苯计算结果 (室温晶体)：

```bash
python -m mobility_tool ceds md --cif pentacene_RT.cif --monomer project.json \
    --g-csv scan_Gresults.csv --fdx-csv results_roll_dx.csv --local-csv ceds_P_results.csv \
    --temps "100 150 200 250 300" --htau-list 2,10 --out pentacene_md.csv
python -m mobility_tool ceds run --cif pentacene_RT.cif --g-csv scan_Gresults.csv --fdx-csv results_roll_dx.csv \
    --local-csv ceds_P_results.csv --samples 2000 --out pentacene_mc_einstein.csv            # MC 下限
python -m mobility_tool ceds run ... --ueq-from-cif --out pentacene_mc_calibrated.csv           # MC 上限 (U_eq 校准)
```

## v1.8

**CEDS：耦合–能量双曲面法**（“批量扫描工作流”页的 CEDS 区；命令行 `ceds`）—— 不做分子动力学的动态无序与 μ(T)
- 晶体局域势：二聚体两个分子在晶体环境 (其余近邻固定) 中作刚体运动，对势 UFF (含色散)；Metropolis MC 给出非谐、含 A–B 相关的
  平动 / 转动分布。平均结构取实验晶体结构，势能只决定涨落；输出刚体涨落的 U_eq，可按晶体学 U_eq 缩放对势 (校准涨落幅度)。
- 每个样本换算为二聚体参数 (z, Δx, Δy, γ, θ, φ)，由耦合曲面给出 V：局域扫描的二次多项式 (DFT)、共面网格可分离模型或 EHT。
- 先做 MC (无需 DFT)，按 ±3σ 自动确定每个晶体二聚体的 DFT 局域扫描范围 (“晶体二聚体 → 局域扫描”)，扫描共用同一个 mono.t21。
- 位点轨道相位：每个分子固定一套坐标系，B 需绕自身二重轴 g 才落到扫描区域时 V = χ(g)·V(q·g) (χ 取 DFT 对称检验或 EHT)，
  TLT 中各键符号一致。
- 输出 ⟨V⟩、σ_V、σ_V/|⟨V⟩|、σ_V² 在各参数上的分配 (找出最伤迁移率的运动)、曲面覆盖率；TLT 给出 μ(T) 与 σ = 0 的对照、μ ∝ T^n。
- 测试数据：并五苯晶体 (Mattheus et al., Acta Cryst. C 2001, 90 K；tests/data/pentacene_90K.cif)。

## v1.7

**批量扫描工作流**（新页面“批量扫描工作流”；命令行 `scan`）：为二聚体耦合 / 相互作用能论文批量生产数据
- 扫描项目：单体只读一次并转到分子坐标系 (x 长轴、y 短轴、z 法线；与 make_dimers.py 完全相同)，报告点群、对称操作偏差、平面性。
- 计算层级：每个层级 (泛函 PW91 / PBE / BP86 / BLYP / B3LYP / PBE0，基组 DZ–TZ2P，可选 D3(BJ)) 一个单体片段 mono.t21，
  该层级的所有二聚体共用同一个文件 (V 的符号严格可比)；也可导入已算好的 mono.t21。
- 扫描类型：参数网格 (z、Δx、Δy、γ、θ、φ 任意组合)；随机验证集 (拉丁超立方，内插 / 外推分组，固定种子可重现，接触过近的样本自动补足)；
  对称等价检验 (单体点群全部整体操作 + B 绕自身二重轴的变体)；晶体近邻二聚体 (换算为冻结单体参数并给出 RMSD)。
- 按单体点群约简：对称等价构型只算一次，结果自动展开到全部请求的构型；接触筛选 d/(rA+rB)。
- 分块批处理 (ADFjobs 用 .run，本软件“运行任务”用 .sh)：每个构型完成后写 .done 标记，可随时中断续算；
  运行前检查片段文件、路径 (中文 / 空格)、失败与中断的构型 (自动去掉标记以便重算)、磁盘空间。
- 结果收集：V (大小取 ADF 打印值，符号由 J、S、e1、e2 重算并标出不一致)、J、S、e1、e2 与 ADF 能量分解
  (Pauli、静电、轨道、总成键能，kcal/mol)；写 results.csv。
- 换层级重算：同一批构型换泛函 / 基组；Gaussian 抵消校正 (含 D3) 相互作用能输入与 Gaussian 投影法转移积分输入 (A 只算一次)。
- 报告 (HTML，图 300 dpi)：距离衰减 β；滑移图 (四象限、V = 0 等值线、分子轮廓)；距离与滑移的可分离性 (相邻 z 的逐点比例因子、
  等效 β、按 |Δy| 分箱的比值、变号点；滑移矩阵 SVD 秩一占比)；V = kS 拟合；五参数解析式及标准误差；
  模型 M1 / M2 / M3 与随机验证 (MAE、RMSE 内插 / 外推、最大误差、R²、符号一致率、parity 图)；不同层级的对照；
  相互作用能图与 Boltzmann 加权 <V>、√<V²>、有效构型数；重组能 (四点法目录或手动输入) 与晶体二聚体的 Marcus 速率。
  同时写 model/model.json、model_grid_z*.csv、validation/predictions.csv、validation_summary.txt。
- 归档：all_structures.xyz (每个二聚体一帧，注释行含参数与 V)、all_results.csv、README.txt 与项目全部文件 (可不含 ADF 原始输出)。
- 可导入 make_dimers.py 生成的已有扫描目录，直接参与分析与归档。

## v1.6

**弱相互作用与电子密度拓扑**（“波函数分析”页）
- IGM / IGMH：δg_inter 等值面按 sign(λ2)ρ 着色 (蓝：强吸引；绿：范德华 / π–π；红：位阻)，δG_inter 积分，散点图，cube 导出。
  密度来源：当前 fchk (IGMH，实际密度)、结构页选中的晶体二聚体或结构文件 (IGM，前分子密度，秒级，无需量子化学计算)。
  片段自动按成键划分或指定前 N 个原子；IGMH 提供原文实现与勘误中的数学严格形式。
- AIM：牛顿法搜索键 / 环 / 笼临界点，追踪键径 (分子间加粗)；键临界点的 ρ、∇²ρ、椭圆度、G、V、H 与 Espinosa 估计 E ≈ V/2；
  Poincaré–Hopf 关系自动检查临界点是否找全。
- 密度的解析梯度、Hessian 与动能密度 (s 到 f 基函数)，按空间分块并筛选远处壳层。
- 自由原子密度：自洽求解球对称 LDA (VWN) 原子 (atomdens.py)，H–Xe 及常用重元素预先计算随软件发布，其它元素首次使用时计算并缓存。

## v1.5

**波函数分析**（新页面“波函数分析”；直接由 Gaussian fchk 计算）
- 轨道浏览器：轨道能量、占据、HOMO/LUMO 标注；双击计算轨道格点并显示 ± 等值面；导出标准 cube 文件。
  基函数支持 s / p / sp / 5D / 6D / 7F / 10F，按 Gaussian 的顺序与归一化约定。
- Mulliken 电荷与 Mayer 键级 (含开壳层与赝势)：原子按电荷着色，键上标注键级；也可读取 log 中的 ESP / NPA / Mulliken 电荷。
- 分子表面静电势：电子密度 0.001 a.u. 等值面上的 ESP 色图、表面极值点与统计量 (面积、平均、σ²tot)。
  严格 ESP 由 Gaussian 自带的 cubegen 计算；也可读入已有 cube，或用原子电荷近似 (定性)。
- NBO：二阶微扰能 E(2) 表 (按阈值筛选；二聚体可只看分子间 A↔B 相互作用)、自然电荷。
- 帮助 → 引用文献：各功能依据的方法文献，一键复制。
- 功能思路参考 GXNU-MolStudio (GPLv3)，代码为独立实现，未使用其源代码。
- 依赖新增 scikit-image (等值面)；打包脚本已包含。

## v1.4

**KMC 正确性核对与修正**
- 核对结果：跳跃选择、等待时间、扩散张量估计、外场项均正确；零场布拉维格子、多分子晶胞 (红荧烯 Z=4)、温度依赖、
  弱场漂移迁移率 (Einstein 关系) 与精确解一致。
- 修正：有能量无序时，原实现让载流子在全部位点上均匀出发并按固定步数统计，会混入初始高能暂态，且在遍历性差时偏向慢区域。
  现改为 Boltzmann 平衡起点 + 平衡期 + 固定模拟时间统计 (系综平均)；与一维环能量无序的精确解 (Derrida 1983) 在
  σ = 30 / 60 / 90 meV 下一致。无无序时结果不变。
- 新增“KMC 精度自检”(迁移率页；命令行 kmc-validate)：12 项与精确解的逐项比较，导出 CSV 与 300 dpi 对照图，可作论文补充材料。
- 深入分析：说明 fchk 来源 (Gaussian 转移积分单点 G?_A / G?_B / G?_AB)，选中二聚体 fchk 后自动补全 A、B。

## v1.3

- **按方向选择二聚体**（结构页 → 选择方式 “按方向 (传输平面内，Deng 2015)”）：只保留传输平面 (自动识别分子层，或 ab / bc / ac / 三维)
  内的近邻；同一直线上只保留最近的一个；对称等价但方向不同的二聚体分别列出；命名 P (最近的 π 堆积方向)、T (其它紧密接触方向)、
  L (远程)、I (层间)。红荧烯 (Cmca) 在 bc 分子层得到 P (b)、T1、T2 ((b±c)/2)，质心 15 Å 时另有 L (沿 c 等)，与
  Deng et al., Nat. Protoc. 2015, 10, 632 的二聚体选择方式一致；可在二聚体表中“移除选中组”。EHT 计算、导出与迁移率表沿用该选择。
- **光谱计算出错修复**：Gaussian 不接受 def2-TZVP 这种写法 (QPErr 语法错误)；写出输入时自动转换为 Def2TZVP 等 Gaussian 写法。
  新增 Gaussian 常见错误诊断 (语法错误并显示出错位置、原子过近、SCF 不收敛、磁盘 / 内存不足、电荷与多重度、chk 缺失等)，
  读取激发态结果与运行任务失败时给出原因与建议。
- **开发者信息**：“帮助 → 关于 / 开发者信息”、标题栏、启动画面、命令行 --version、安装包发布者与 exe 文件属性。

## v1.2

**转移积分深入分析**（转移积分页 → 深入分析；按公开方法自行实现）
- 原子自动匹配（思路参考 CATNIP / QC_Tools）：Gaussian 单体与二聚体的原子顺序可以不同，按坐标匹配原子并映射分子轨道系数。
  软件的 Gaussian 转移积分计算统一改用此实现（以前原子顺序不一致时只给警告、结果错误）。
- 多能级转移积分矩阵（思路参考 kndo/ti；Valeev 2006）：H−n…L+n 全部组合的 S、J、J_eff 与正交化后的有效位点能，
  热图显示；检测近简并轨道并提示（简并轨道的单对耦合不唯一）。
- 原子对转移积分分析 APTA（tcal；Ozawa 等, Sci. Technol. Adv. Mater. 2024）：u_αβ 分解，Σu_αβ 严格等于 J_eff；
  三维图按原子贡献着色并用圆柱标出贡献最大的原子对，热图与 CSV 导出。
- 数据来源：软件内 EHT（秒级）或 Gaussian 的 A、B、AB fchk。

**修复与改进**
- 写出 Gaussian / ADF / 抵消校正输入前做几何检查：分子内原子重叠、同一分子选了两次、两分子交叠时拒绝生成并指出原子与距离。
- ADF 批量：原子顺序不同但对称等价的分子 (惯性主轴对齐 + 匈牙利匹配 + Kabsch 检验) 共用同一个单体片段，
  红荧烯由 4 次单体片段计算减为 1 次；新增“ADF 并行核数 (NSCM)”设置；运行时显示“已完成 x / y 个二聚体”；
  大体系 (二聚体 > 100 原子) 导出时提示计算量并建议 DZP 基组。
- 从界面中移除 xtb 方法（转移积分、方法对比、程序路径设置、相互作用能）。

## v1.1

**原子 / 基团取代**（“结构/晶体”页 → 原子取代）
- 打开“取代模式”后在三维图中点击原子选择 (再次点击取消)；“换成元素”弹出完整元素周期表 (118 个元素，
  粗体为软件内 EHT 有参数的元素，悬停显示原子序数与共价半径)；或从下拉框选择基团：
  −F −Cl −Br −I −CH₃ −CF₃ −OH −OCH₃ −NH₂ −CN −NO₂ −C≡CH。
- 调整键长：末端原子沿原键方向按共价半径调整；自动增减氢：价态降低时删除 H (芳环 C–H → N 得到吡啶型 N)，
  价态升高时在键角平分线外侧补 H；基团与母体局部平面共面，四面体基团转到离其它原子最远的取向。
- 晶体：用 CIF 的对称操作找出所有等价位置，先在参考分子上取代、再由对称操作复制到每个分子，结果严格保持
  晶体对称性；分子位于对称元素上 (如反演中心) 时，分子内的等价位置同时取代；也可“仅所选分子” (结果为 P1)。
  取代后检查与相邻分子的最近接触 (含周期像)，原堆积容纳不下时提示需要晶体结构优化。
- 撤销；导出 xyz / gjf / CIF (P1)；“送去重组能计算”把取代后的分子 (晶体中为参考分子) 填入“重组能”页，
  优化后可继续计算 IP/EA、激发态、转移积分；晶体取代后可直接重新搜索二聚体、计算 EHT、迁移率、相互作用能。

**说明**：耦合代理模型与堆积设计页 (第 10 页) 已包含，相关修正待完整扫描数据到位后进行。

## v1.0.1

- 按 ADF2016 真实输出格式读取转移积分 (“V for hole transfer: … eV”、“J(hole) Charge transfer integral …: … eV” 等)，
  同时读取 J、S、e1、e2，并用 V = (J − S(e1+e2)/2)/(1 − S²) 校验；批量结果直接从 G*.out 读入迁移率表。

## v1.0

**新功能**
- **分子间相互作用能**（新页面）：UFF 力场 (秒级，可加 ESP/Mulliken 静电)、xtb GFN2 (半定量)、
  Gaussian Counterpoise=2 (抵消校正 BSSE，供发表；生成全部近邻组输入，运行后自动读取)；
  **能量框架** (参考 CrystalExplorer：圆柱粗细 ∝ |E_int|，蓝=吸引、红=排斥) 与晶格能近似 E_latt ≈ ½ Σ E_int；
  能量与 |J| 并列作图、导出 CSV。
- **结构测量** (参考 GaussView)：测量模式下依次点原子，得到距离 / 键角 / 二面角，图中标注。
- **文件选择**：所有文件框改为下拉框，列出最近使用的同类文件和工作目录 (含下一层) 中的匹配文件，
  右侧显示状态 (✓ 正常结束 / … 未完成 / ✗ 出错或不存在)；“文件”菜单新增“设置工作目录”和“最近打开”。
- **参数提示**：鼠标悬停在常用参数上显示说明 (26 项)。
- **黄昆因子结果导入**：分解页可读取 FCHT 输出或 CSV / TXT / DAT 表格 (其他程序导出的频率与 S 两列，
  自动识别表头和序号列)，用于作图、导出和振动分辨光谱。

**修复**
- **ADF 结果无法读取**：新增直接解析 ADF 文本输出 (.out，与 parse_results.py 相同的途径)；按 文本导出 → .out →
  PLAMS → dmpkf 依次尝试，dmpkf 按节导出为空时改为整体导出；方法对比也传入 ADF 安装信息；全部失败时逐项说明原因。
- **转移积分没有进入迁移率表**：方法对比完成后自动填入；“填入迁移率所用方法”默认“自动 (精度最高)”
  (Gaussian > ADF > xtb > 标定后的 EHT，个别组缺数据时用次一级方法补上)；新增“直接读入迁移率表”，
  一次读入 Gaussian / ADF 目录中全部二聚体的结果。
- **ADF 环境测试**：列出 shell、ADFBIN、程序文件、许可证、临时目录、返回码与 ADF 输出，并生成 adf_env_test.run
  供在 ADFjobs 中对照。
- **FCHT (重组能分解) 出错 “FileIO operation on non-existent file”**：运行前检查两个 chk 是否在任务目录、
  是否来自正常结束的频率计算、是否在计算后被改写；读取失败的 FCHT 输出时给出原因与建议
  (或改用“内置”分解，直接读 fchk)。

## v0.9

- **一次计算全部二聚体**：结构页导出 ADF 时生成一个 `batch_adf.run` (与 make_dimers.py 的 batch_*.run 相同思路)，
  先算单体片段，再依次算全部二聚体；能通过纯转动 + 平移重合的分子共用同一个片段 (如并五苯的 mono/1、mono/2)，
  手性分子的镜像拷贝自动单独计算片段；已完成的步骤自动跳过 (可中断续算)；可按 chunk 拆分为多个文件。
  `.run` 为 GBK 编码，可在 ADFjobs 中直接运行；同名 `.sh` 可在本程序“运行任务”中运行。
- **运行完自动读取结果**：每个二聚体结束后用 dmpkf 导出文本；“运行任务”结束后自动读取各组 Vh / Ve 并填入“迁移率”页。
  在 ADFjobs 中运行时，可点“监视 ADFjobs 结果”，程序每 10 秒检查进度，全部完成后自动读取。
- **修复 `'gbk' codec can't decode byte ...`**：中文 Windows 默认 GBK 编码，而脚本为 UTF-8。现在所有未指定编码的
  文本读写统一按 UTF-8 写入、按 UTF-8 → GBK 依次尝试读取 (以前保存的 GBK 文件也能读)。此问题还曾导致
  Windows 下识别不出 ADF 结果文件标记，一并修复。

## v0.8.1

- **ADF2016 脚本格式**改为与在 ADFjobs 中验证可用的 `.run` 一致：所有文件用绝对路径 (正斜杠)，每步输出写入单独的 `.out`，
  已完成的步骤自动跳过 (可中断后续算)，BASIS 中 `createoutput None`，并加 `NOPRINT LOGFILE`。
  除 `run_*_adf.sh` 外同时生成 `*_adf.run` (GBK 编码)，可在 ADFjobs 中直接打开运行。
- **选择 ADF 安装目录**：文件夹对话框始终显示在当前窗口前面；可直接“选择 adf 程序文件…” (bin 中的 adf / adf.exe)；
  选了上一级目录时向下搜索三层；识别失败时说明检查了哪里、缺什么。运行窗口新增“打开任务文件夹”。
- **左上角**：图标移到左上角，旁边两行显示 “Mobilis 迁跃” 与副标题、版本号，点击图标显示“关于”。

## v0.8 新增

**字体大小**：标题栏 A− / A+ 按钮、菜单“字体”(小 / 标准 / 大 / 特大 / 超大) 或 Ctrl + 加号 / 减号 / 0。
界面文字、表格行高、文本框与侧栏宽度实时缩放，设置自动保存。

**右上角图标**：标题栏右侧显示缩小版 Mobilis 图标，点击查看“关于”。

**ADF2016 等旧版 ADF**：
- 转移积分页 ADF 版本默认“自动”，按检测到的安装生成对应格式（ADF2016 → `$ADFBIN/adf` 旧版输入，含 `End Input`）；
- 运行窗口新增 ADF 设置区：选择安装目录（选上一级目录也能找到）、显示版本与 shell、**测试 ADF 环境**（H2 单点）；
  任务列表标明 Gaussian / ADF，不再重复列出 run_all_adf.sh；
- 以前生成的 AMS 格式脚本在 ADF2016 上运行时自动按旧版格式重新生成；
- 每步计算后检查 TAPE21 / adf.rkf，失败时立即停止并指出是哪一步；
- 结束时用 ADF 自带 dmpkf 导出结果为文本，读取 TAPE21 不再需要 PLAMS（打包后的程序也能读）。

## v0.7 新增

**速度**（真实规模测试：单分子 94 原子、Pbca、晶胞 752 原子）：

| 操作 | v0.6 | v0.7 |
|---|---|---|
| 读取 CIF | 0.83 s | < 0.01 s |
| 软件内 EHT 计算全部二聚体 | 8.3 s | 1.3 s |
| 动态无序 σ_J (30 个构型) | 约 84 s | 5 s |
| 显示 6016 原子 (成键 / 绘制) | 0.08 / 0.48 s 每次 | 0.01 s 仅一次 / 0.31 s |

做法：EHT 只算分子间重叠块并缓存单体（与完整算法结果逐位一致）；刚体转动后 MO 系数用 p/d 轨道转动矩阵直接变换；
CIF 对称去重改用周期 KD-tree；成键按分子模板缓存；着色向量化、大场景自动降低细节；
消除选中分子时的重复绘制，窗口缩放与拖动限帧。耗时计算（EHT、应变扫描、KMC、动态无序、TLT、能带、方法对比）
在后台线程运行，状态栏显示进度条，界面不再卡住。

**图标与启动画面**：`mobility_tool/assets/` 中的 Mobilis 图标（两个分子间的跳跃箭头 + 磷光星点），用于窗口、任务栏、
安装包和快捷方式；打包后首次加载显示启动画面。

**独立安装程序**：`packaging\build_windows.bat` 一键用 Nuitka 把全部代码编译为机器码，再用 Inno Setup 生成
`Mobilis_Setup_0.7.0.exe`（安装向导、开始菜单 / 桌面快捷方式、卸载），发布文件中不含源代码。详见 `packaging/打包说明.md`。

## v0.6 新增

**ADF 任务可以直接运行**：以前 ADF 只生成 .sh 脚本，Windows 不能直接执行，运行窗口也只识别 .gjf，所以“没有反应”。
现在运行窗口同时列出 ADF 任务，由 AMS 自带的 bash（或 Git-Bash / 系统 sh）执行，并自动设置 AMSHOME、AMSBIN、
AMSRESOURCES、SCMLICENSE、SCM_TMPDIR；成功与否以是否生成 adf.rkf / TAPE21 判断，失败时给出日志末尾。
**工具 → 程序路径设置** 可指定或自动检测 Gaussian、ADF/AMS 安装目录 (如 C:\AMS2024.104) 和 xtb。

**全新的结构显示**：自绘渲染器——带明暗与高光的球体、双色圆柱键、深度排序、透视投影、
a/b/c 坐标指示；球棍 / 棍状 / 空间填充 / 线框四种样式，深蓝渐变 / 白色 / 浅灰渐变 / 黑色背景；
左/右键拖动旋转、滚轮缩放、中键平移、左键单击选分子；沿 a/b/c/x/y/z 观察；保存 300 dpi 图片。

**下拉菜单界面**：顶部菜单栏 (文件 / 结构 / 计算 / 分析 / 视图 / 工具 / 语言 / 帮助) 与右上角“页面”下拉框，取代原来的标签页。

**根据 GitHub 上的有机半导体计算工具加入的功能**（新页面“输运理论与光物理扩展”）：

| 参考 | 功能 |
|---|---|
| grimme-lab/xtb (DIPRO) | xtb DIPRO 转移积分，作为第四种方法加入方法对比与批量计算 |
| CiuK1469/TransLoc | 瞬态局域化理论 (TLT) 迁移率：周期超胞 + 热涨落 J，输出平面内迁移率张量与角分布 |
| 动态无序分析 | 用软件内 EHT 对二聚体做刚体热振动采样，得到 σ_J 及 σ/|J|，可直接作为 TLT 输入 |
| lucydot/effmass | 紧束缚能带、带宽、有效质量张量及常弛豫时间能带迁移率 |
| 生成函数法 (Turbomole radless 等) | 由黄昆因子计算振动分辨磷光光谱 (FWHM)，Englman–Jortner 能隙定律给出相对 k_nr |
| OCELOT (堆积描述符) | π 堆积几何：接触区面间距、夹角、滑移距离与堆积类型 |

检验：TLT 在无无序时严格等于 Drude 能带结果；有效质量与带宽与解析值一致；振动光谱重现单模泊松级数；
能隙定律随 ΔE 单调下降；渲染器拾取最前面的原子。

## v0.5 新增

**中英文界面**：右上角 “English / 中文” 按钮切换（窗口自动重建，设置会保存）；也可 `python -m mobility_tool gui --lang en
python -m mobility_tool tlt IrBB.cif --carrier electron --sigma 0.3 --htau 5 --plane ab
python -m mobility_tool vibronic IrBB_fcht_T1_to_S0.log --ev 1.65`。

**软件内计算转移积分 (EHT)**：转移积分页选“软件内计算 EHT”，或结构页“软件内计算全部二聚体 J (EHT)”，
不需要高斯/ADF，单个二聚体通常不到 1 秒。实现：Slater 轨道用 6 个高斯函数拟合 (1−重叠 < 1e-6)，Obara–Saika 解析重叠积分
(s/p/d，Ir/Pt 等 d 轨道为双 ζ)，加权 Wolfsberg–Helmholz Hamiltonian，单体轨道直接投影得到 J_eff，同时给出能级分裂 (ESD)。
内置 H、B、C、N、O、F、Al、Si、P、S、Cl、Se、Br、I、Cu、Ru、Os、Ir、Pt 的 Hoffmann 参数（可在 eht.py 的 EHT_PARAMS 中补充/修改）。
EHT 是半经验方法，适合大批量筛选和看趋势；**定量结论请先用“三种方法对比”与 DFT 核对**。

**三种方法对比**：对一个二聚体目录（crystal 导出的 dimers.json + 各组 Gaussian fchk / ADF 结果）同时给出 EHT、
Gaussian DIPRO、ADF 片段法的 J，画分组柱状图和 EHT–DFT 对照散点图，并给出相关系数和比例因子 k（|J_DFT| ≈ k|J_EHT|）。
可选择用哪种方法（或 “EHT×比例因子”）的结果填入迁移率表：先对几个二聚体做 DFT 标定，其余用标定后的 EHT。

**KMC 模拟（晶体近邻图）**：迁移率页 “KMC 模拟” 区。近邻图可用迁移率表（布拉维格子）或结构页晶体中的全部分子
（每个分子都搜索近邻，按等价二聚体组赋 J）；速率可选 Marcus 或 Jortner（半经典，ħω 可调）；外重组能可用常数或球模型
（Pekar 因子、半径）；可加外电场和高斯能量无序 σ（周期超胞，保证细致平衡）。零场由均方位移得到扩散张量与迁移率张量，
有场时由平均速度得到场迁移率，均附统计误差；布拉维格子、无无序、无场时与解析张量对照（测试中两者在统计误差内一致）。

**晶胞显示与大小调整**：显示范围可按 a、b、c 分别设起止晶胞（可为负，如 −1→2 显示以原点为中心的 3×3×3），可显示每个晶胞的边框；
“晶胞大小调整”按百分比缩放 a、b、c（分子刚性平移、内部几何不变），“应变扫描”沿某方向逐点用 EHT 计算 J 并求迁移率，
画出迁移率–应变曲线。
