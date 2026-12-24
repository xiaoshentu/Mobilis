# 常用命令参考

在发行包根目录运行 Tools\MobilisCLI.bat，输入与输出建议使用绝对路径。选项按公开版使用范围列出。

## 命令一览

| | |
|---|---|
| [`validate-uq`](#cmd-validate-uq) | 基准验证与不确定性量化 |
| [`qc`](#cmd-qc) | 科学计算质量检查与结果追踪 |
| [`reorg-gen`](#cmd-reorg-gen) | 生成四点法重组能高斯输入 |
| [`reorg-analyze`](#cmd-reorg-analyze) | 解析高斯输出得到重组能 |
| [`ti-gen`](#cmd-ti-gen) | 生成转移积分高斯输入 (A, B, AB) |
| [`ti-calc`](#cmd-ti-calc) | 由 fchk 计算转移积分 |
| [`mobility`](#cmd-mobility) | Marcus 理论计算迁移率 |
| [`reorg-decomp`](#cmd-reorg-decomp) | 重组能分解: 振动模式(黄昆因子)/内坐标/原子 |
| [`adf-gen`](#cmd-adf-gen) | 生成 ADF 片段法转移积分输入 |
| [`adf-read`](#cmd-adf-read) | 读取 ADF 转移积分 (adf.rkf / TAPE21 / dmpkf 文本) |
| [`crystal`](#cmd-crystal) | 从 CIF 搜索近邻二聚体并批量生成输入 |
| [`ipea`](#cmd-ipea) | 计算 IP/EA/HEP/EEP/重组能 |
| [`orbitals`](#cmd-orbitals) | 从 fchk/log 读取 HOMO/LUMO |
| [`hirshfeld`](#cmd-hirshfeld) | 由自由原子密度计算分子在晶体中的 Hirshfeld 表面：d_norm 图 (红色 = 短于范德华半径和的接触)、二维指纹图、各类接触百分比 (C···H、H···H、C···C π–π 等)、表面积、体积 |
| [`embed-gen`](#cmd-embed-gen) | 晶体场中的激发能：中心分子 + 以 CHELPG 点电荷表示的环境分子 (Gaussian `charge`)，与同一几何的气相对比；分三步，每个高斯任务算完后用 --out 再运行一次 |
| [`orbital-fig`](#cmd-orbital-fig) | 前线轨道论文图：平滑等值面 (加密格点、梯度法向)，分子平面朝向观察者的统一视角，能级图，HOMO/LUMO 重叠与质心距离；可导出 cube 与外部程序脚本 |
| [`hole-electron`](#cmd-hole-electron) | 由 Gaussian TD 输出及其 fchk 做激发态的空穴–电子分析：Sr、D、H、t、Δσ (局域激发 / 短程 CT / CT)，并作图 |
| [`geom-diff`](#cmd-geom-diff) | 不同电子态之间的结构变化 (S0/S1/T1、阳离子/阴离子)：叠合后的 RMSD、逐原子位移、变化最大的键长；作图 |
| [`fcht-gen`](#cmd-fcht-gen) | 在重组能目录生成 Gaussian FCHT (黄昆因子/Duschinsky) 输入 |
| [`fcht-read`](#cmd-fcht-read) | 解析 FCHT 输出: 重组能分解/黄昆因子/Duschinsky 矩阵 |
| [`mobility2d`](#cmd-mobility2d) | 二维角分辨迁移率: 读取 CSV 表 (name,d,theta,Ve,Vh) |
| [`mobility3d`](#cmd-mobility3d) | 三维各向异性迁移率: 读取 CSV 表 (name,x,y,z,Ve,Vh,count) |
| [`excited-gen`](#cmd-excited-gen) | 生成 S0/S1/T1 优化与 TD 单点输入 |
| [`excited-read`](#cmd-excited-read) | 读取吸收/荧光/磷光、Stokes 位移、RMSD |
| [`rmsd`](#cmd-rmsd) | 两个结构叠合后的 RMSD |
| [`orbcomp`](#cmd-orbcomp) | 轨道片段组成 (SCPA/Mulliken) |
| [`run`](#cmd-run) | 在本机依次运行目录中的高斯任务并 formchk |
| [`eht-ti`](#cmd-eht-ti) | 软件内 EHT 计算转移积分 (无需外部程序) |
| [`compare-ti`](#cmd-compare-ti) | 对比 EHT / Gaussian / ADF 三种方法的转移积分 |
| [`bench-summary`](#cmd-bench-summary) | 基准/诊断汇总：EHT 对比 DFT、σ_V 后验、KMC 对比精确解、输运区间 (2×2 图 + 误差表) |
| [`kmc`](#cmd-kmc) | CIF → EHT 转移积分 → 晶体近邻图 KMC |
| [`tunneling`](#cmd-tunneling) | 含全部分子内振动量子核隧穿的跳跃 (费米黄金规则)：速率随温度与 Marcus、MLJ 的比较；给出 --cif 时计算迁移率张量与 KMC |
| [`isotope`](#cmd-isotope) | 量子核隧穿跳跃的同位素效应：替换质量 (D、13C、15N 等，或指定原子)，重新对角化 Hessian，给出 k_FGR 与迁移率比值随温度的变化及各振动模式的贡献 |
| [`tvcf`](#cmd-tvcf) | 热振动关联函数 (TVCF) 计算激发态衰减速率 (谐振近似，含频率变化与 Duschinsky 转动)：辐射速率与发射光谱 (FC 与 Herzberg–Teller)、内转换 (非绝热耦合) 与系间窜越 (旋轨耦合) |
| [`tadf`](#cmd-tadf) | 由三个 freq fchk 文件计算发光分子 (TADF 或常规) 的 S1/T1 动力学：TVCF 计算 k_r、k_IC、k_ISC、k_RISC 与 T1 衰减，再给出寿命与量子产率 |
| [`spectrum`](#cmd-spectrum) | 由 freq fchk 计算振动分辨的吸收、荧光与磷光光谱 (TVCF、Duschinsky、可选 Herzberg–Teller)：峰位、FWHM、Stokes 位移以及与实验光谱比较 |
| [`ht-gen`](#cmd-ht-gen) | 沿简正模位移的 Gaussian 输入，用于跃迁偶极或 SOC 的 Herzberg–Teller 导数 |
| [`ht-read`](#cmd-ht-read) | 由 ht-gen 完成的作业求 Herzberg–Teller 导数 → tadf / tvcf / spectrum 用的表格 |
| [`hl-gen`](#cmd-hl-gen) | 在一个结构上计算 STEOM-DLPNO-CCSD 单重态与三重态激发能的 ORCA 输入 (用于 hl-energies 的混合精度方案) |
| [`hl-energies`](#cmd-hl-energies) | S1、T1、T2、T3 绝热能量：DFT 绝热能量加上同一结构上高精度与 DFT 垂直能量之差 |
| [`aggregate`](#cmd-aggregate) | 晶体的振动分辨激子光谱 (Holstein 模型，单粒子近似)：Davydov 劈裂、H/J 特征、0–0/0–1 比、FWHM、稀释与无序 |
| [`oniom-gen`](#cmd-oniom-gen) | 由 CIF 建 ONIOM (QM:UFF) 团簇：晶体环境中的分子，用于 S0/S1/T1 优化与频率 (配合 --qm-atoms 得到固态中的速率与光谱) |
| [`modes`](#cmd-modes) | 单个跃迁的逐模诊断：各模 λ、大振幅低频模、Duschinsky 纯度、逐一去掉模的速率、笛卡尔与内坐标 λ 比较 |
| [`optoel`](#cmd-optoel) | 一次计算同一晶体的电荷输运与光物理：空穴/电子迁移率、激子耦合与聚集体发射、TADF 速率与发射 FWHM |
| [`hopping`](#cmd-hopping) | 动态耦合无序下的跳跃迁移率：用 ceds mc / md / traj 的 <V²> = <V>² + σ_V² 计算速率 (Marcus、MLJ 或 FGR)，晶体图上的零场张量，静态与动态对比，可选 KMC 检验 |
| [`cif-clean`](#cmd-cif-clean) | 溶剂化晶体：把晶胞分为主体与溶剂分子，报告 SQUEEZE / 溶剂掩蔽的空腔 (每个主体分子的溶剂数)、主体晶格的溶剂可及空隙，写出去溶剂的 P1 CIF |
| [`md-setup`](#cmd-md-setup) | 由 CIF 与外部程序的 itp/top 建立 GROMACS 晶体 MD：按成键图匹配原子顺序、超胞、三斜盒子、topol.top、各温度的 EM/NVT/NPT/产出 mdp、run_md.bat / run_md.sh；轨迹供 ceds traj 使用 |
| [`batch2-gen`](#cmd-batch2-gen) | 由第一批生成第二批 Gaussian / ORCA 作业 (每个分子文件夹)：S1、T1 极小点的外部程序 TD 计算、四点法单点、极化率、ORCA S1–S0 NACME；run_外部程序.bat |
| [`lowmode-env`](#cmd-lowmode-env) | 由 MD 得到环境中的低频模：分子在薄膜中 (及自由分子参考轨迹中) 的 S0 简正坐标方差 → 供 tadf / spectrum 使用的变硬的受束缚模 (--env-modes) |
| [`risc-rank`](#cmd-risc-rank) | 计算的能级与 S1–Tn 自旋–轨道耦合能否给出一个系列实测 k_RISC 的正确排序？每个三重态通道用 Marcus 速率 (三重态预平衡)，扫描 λ，与实验及简单描述符比较 Spearman ρ |
| [`emitter-report`](#cmd-emitter-report) | 单个发光分子从其作业文件夹到汇总：用找到的最佳能级 (STEOM 校正，否则实验 S1/T1，否则 TD-DFT) 运行 tadf (速率、多态动力学、不确定度) 与 spectrum；SOC 取 ORCA 作业 15 或给定值，NAC 取作业 13；与实验对比的表格和图 |
| [`status`](#cmd-status) | 文件夹中全部 Gaussian / ORCA 作业的状态：完成、有虚频、出错 (附原因)、运行中、中断、未开始；缺少的 fchk；下一步；合并另一台计算机的输出 |
| [`site-charges-gen`](#cmd-site-charges-gen) | Gaussian 输入 17–21：S0 极小点上 S0、S1、T1 (弛豫密度)、阳离子、阴离子的 CHELPG 电荷，供 film-sites 计算位点能 |
| [`film-sites`](#cmd-film-sites) | 掺杂薄膜 (MD .gro)：每个分子在其环境中的能量 (电荷 + Thole 诱导)：S1、T1、阳离子、阴离子；能量无序 σ、固态能级、发光分子的陷阱深度、发射的非均匀展宽 |
| [`dma`](#cmd-dma) | Gaussian fchk 的分布多极分析 (Stone 的外部程序 2.3 算法，已与其参考输出核对)：原子上的电荷、偶极、四极……，写成 multipole punch 文件，供 site-disorder / film-sites / polar --multipoles 使用 |
| [`site-disorder`](#cmd-site-disorder) | 薄膜能量无序 (MD .gro)：用电荷 + Thole 诱导计算每个分子的位点能，σ 分为静态与动态部分，空间相关 C(r)，近邻能量差的宽度；输出各位点 CSV 供 KMC 使用 |
| [`site-conf`](#cmd-site-conf) | 薄膜的构象能级无序：每个分子的 EHT HOMO / LUMO，少数 MD 构象的 DFT IP / EA (Gaussian 单点)，线性映射，加到 site-disorder 的位点能上 |
| [`film-couplings`](#cmd-film-couplings) | 薄膜中全部近邻分子的转移积分 (MD .gro，主体与客体)：逐帧 EHT，按对类型的 J 分布、随距离的衰减、非对角无序 Σ、J 的动态无序 (σ_J/⟨J⟩、⟨J⟩²/⟨J²⟩)、DFT 校准；输出近邻对 CSV 供 KMC 使用 |
| [`film-kmc`](#cmd-film-kmc) | 由计算的位点能 (site-disorder) 与耦合 (film-couplings) 得到薄膜迁移率：MLJ / Marcus / Miller–Abrahams 速率，周期网络的零场精确解，对照 (无能量无序、无空间相关)，带电场的 KMC |
| [`film-lambda`](#cmd-film-lambda) | film-kmc 用的重组能：每种分子的内重组能取自批处理文件夹 (有 08–11 用四点法，否则用 01 与 04 / 05 的简谐法)，拆成 MLJ 的量子模式与经典部分，并给出气相 IP / EA；外重组能取自 MD 各帧中近邻分子能隙的涨落 |
| [`film-workflow`](#cmd-film-workflow) | 写出 run_film.bat (Windows，GBK)：对一个薄膜依次运行 site-disorder → film-couplings → film-lambda → film-kmc；已完成的步骤跳过 |
| [`film-exciton`](#cmd-film-exciton) | 掺杂薄膜中发光分子之间的激子跳跃：Förster (S1) 与 Dexter (T1，EHT 耦合的超交换) 速率，KMC 扩散、扩散长度及供 rolloff 使用的扩散控制湮灭常数 |
| [`omega-gen`](#cmd-omega-gen) | 长程校正参数 ω 的最优调节 (IP 调节)：在一组 ω 上计算中性分子、阳离子、阴离子的 Gaussian 单点 (IOp 3/107、3/108) |
| [`omega-read`](#cmd-omega-read) | 读取 ω 调节结果：J(ω) = sqrt[(ε_HOMO(N) + IP)² + (ε_HOMO(N+1) + EA)²]，最优 ω、作图及后续作业的 IOp |
| [`reopt-gen`](#cmd-reopt-gen) | 为有虚频的 Gaussian opt+freq 输出生成重优化输入：沿虚频模式扰动起始结构，opt=(readfc,tight)；优化保持了被虚频模式破坏的对称性时 (对称鞍点) 加 nosymm |
| [`inline-geom`](#cmd-inline-geom) | 把读 chk 的 Gaussian 输入 (%oldchk + geom=check、guess=read、opt=readfc) 改写成直接写出结构的输入，结构取自 %oldchk 所指作业的输出 (.log / .out) 或 .fchk：作业不再需要 chk，可以在任何机器上算 |
| [`batch1-gen`](#cmd-batch1-gen) | 由 CIF (第一个主体分子)、xyz、gjf 或输出文件生成一个分子的第一批 Gaussian 作业 (S0、S1、T1、阳离子、阴离子 opt+freq)，附 GBK 编码的 Windows 脚本 |
| [`bench-gen`](#cmd-bench-gen) | 速率基准测试集 (蒽 k_r/k_ISC、薁 k_IC、二苯甲酮 k_ISC、4CzIPN 与 DABNA 类 TADF)：作业文件夹、带出处的参考值、脚本 |
| [`bench-run`](#cmd-bench-run) | 评估基准测试：对每个已算完的分子运行 tadf，给出计算与实验速率 (log10 比值) 以及文献 TVCF 值的对照表 |
| [`series`](#cmd-series) | 由 optoel 的 JSON 汇总多个晶体：表格 (csv、markdown)、四联图、与实验值的 Spearman 秩相关 |
| [`outcouple`](#cmd-outcouple) | OLED 出光与 EQE：器件多层膜中的偶极发光 (平面波展开)，空气 / 衬底 / 波导 / 表面等离激元各通道、Purcell 因子、η_out(Θ)，由 TADF 动力学或 PLQY 求 EQE = γ η_激子 η_out |
| [`theta`](#cmd-theta) | S1→S0 跃迁偶极的水平偶极比 Θ：薄膜 (MD 结构或轨迹，如 film-run)、晶面 (hkl) 或由序参数求得 |
| [`film-setup`](#cmd-film-setup) | 掺杂薄膜的蒸镀 MD (GROMACS)：主体与发光体按掺杂比例逐批沉积到冻结衬底上；写出力场、mdp、流程文件与 run_film.bat |
| [`film-run`](#cmd-film-run) | 用 GROMACS 运行 (或续算) film-setup 准备的沉积 |
| [`bulk-setup`](#cmd-bulk-setup) | 力场的无定形体相参照 (GROMACS)：n 个分子松散堆积后熔融、压缩、降温，得到与薄膜比较的玻璃态密度 (film-density --bulk) |
| [`bulk-run`](#cmd-bulk-run) | 用 GROMACS 运行 (或续算) bulk-setup 准备的体相参照 |
| [`job-pack`](#cmd-job-pack) | 把要在另一台电脑上运行几小时以上的计算打成一个文件夹：MD (bulk-setup / film-setup 的文件夹)、Gaussian 输入或任意 Mobilis 命令，带体检、测速和续算 |
| [`job-run`](#cmd-job-run) | 对作业包体检、测速并运行；已完成的步骤会跳过，所有步骤都通过检查才写出结果包 |
| [`film-density`](#cmd-film-density) | 沉积膜 (.gro) 的密度剖面、膜内密度与空洞；给 --bulk 时给出与体相参照的比值 |
| [`rolloff`](#cmd-rolloff) | TADF OLED 的效率滚降：含 TTA 与 STA 的稳态单重态 / 三重态密度，EQE(J)/EQE(0)、J90 与 J50；可由实验点拟合 k_TT |
| [`eqe-series`](#cmd-eqe-series) | 由 outcouple 的 JSON 汇总各发光体的 EQE 拆解：Θ、η_out、η_激子、计算与实验 EQE、隐含的 γ·χ；表格与图 |
| [`shape`](#cmd-shape) | 用于取向与线宽分析的分子形状描述符：尺寸、长宽比、平面度；给出 TD 的 log 时还有跃迁偶极方向和分子平躺时的 Θ |
| [`dp-gen`](#cmd-dp-gen) | 形变势理论的应变晶胞 (周期性 DFT 输入) 与待填写的应变表格 |
| [`dp`](#cmd-dp) | 声学声子散射限制的能带迁移率 (形变势理论)：由应变表格拟合 C 与 E1，Bardeen–Shockley 公式，以及晶体紧束缚能带上的玻尔兹曼输运 |
| [`project`](#cmd-project) | 项目文件 (*.mobilis.json)：保存一项研究的全部设置并可重新运行：new (由模板新建)、show (查看)、check (检查每一步的参数，不运行)、run (运行) |
| [`strain-scan`](#cmd-strain-scan) | 晶胞缩放 (应变) 扫描: EHT 转移积分 → 迁移率 |
| [`db`](#cmd-db) | 耦合曲面数据库：保存晶体的 DFT 二聚体与输运结果 (add)、列出记录 (list)、把全部二聚体合并为一张表 (export) |
| [`photocond`](#cmd-photocond) | 光照下的光电导：激子产生、Onsager–Braun 自由载流子产率、Langevin/陷阱复合、稳态 Δσ 或脉冲衰减 |
| [`exciton`](#cmd-exciton) | 单重态激子输运：跃迁电荷 (INDO/S–CIS 或 Gaussian)、TrESP 耦合、Davydov 劈裂、Marcus 速率、扩散张量与扩散长度、KMC、刚体 MD 给出的耦合热涨落 |
| [`network-audit`](#cmd-network-audit) | 对 CIF 文件、CEDS 历史记录或导出网络做周期选层审计 |
| [`periodic-tlt`](#cmd-periodic-tlt) | 周期网络维度，以及三维与层内 TLT 的配对比较 |
| [`size-scan`](#cmd-size-scan) | 完整三维 TLT 的有限尺寸与外推诊断 |
| [`sampling-audit`](#cmd-sampling-audit) | 对照相同 MD 帧检查分子抽样是否有代表性 |
| [`sampling-read`](#cmd-sampling-read) | 由封存的概率样本估计展宽 |
| [`ref-pairs`](#cmd-ref-pairs) | 把导出的近邻对 SQLite 表与 Mobilis 近邻表逐对匹配 |
| [`transport-compare`](#cmd-transport-compare) | 按指定键合并两个规范化的 CSV 文件 |
| [`embedding-scan`](#cmd-embedding-scan) | 3D permanent Ewald field with a finite self-consistent Thole region |
| [`dipro-audit`](#cmd-dipro-audit) | 对已有的 G405-v1 报告去重并检查 |
| [`film-dft-read`](#cmd-film-dft-read) | 由封存的完整导出收集全部 Gaussian 投影二聚体 |
| [`film-tail`](#cmd-film-tail) | 同一正交体相网络上的空间无序与能量尾部输运对照 |
| [`film-time`](#cmd-film-time) | 分子轨迹中的动态无序与低能位点的持续时间 |
| [`exp-db`](#cmd-exp-db) | Import long-form TOF/SCLC observations into a new SQLite snapshot |
| [`exp-freeze`](#cmd-exp-freeze) | 在评价之前冻结按骨架划分的迁移率预测方案 |
| [`exp-validate`](#cmd-exp-validate) | 把冻结的预测与条件匹配的实验值比较 |
| [`film-ip-export`](#cmd-film-ip-export) | 从 MD 轨迹抽样，为每个构象准备四个垂直电离能作业 |
| [`film-ip`](#cmd-film-ip) | 读取成对的气相与嵌入电离能。加 --g16 可运行缺少的作业。 |
| [`film-design`](#cmd-film-design) | 空穴输运的四组对照、电离能统计和形貌尺寸检查 |
| [`diagnose`](#cmd-diagnose) | 由 CIF 判断输运区间：2\|J\|/λ、声子 σ_J/\|J\|、层间耦合、π 前线轨道 → 推荐的模型与命令 (几秒钟) |
| [`tlt`](#cmd-tlt) | CIF → EHT 转移积分 → 瞬态局域化 (TLT) 迁移率与有效质量 |
| [`vibronic`](#cmd-vibronic) | 由 FCHT 黄昆因子计算振动分辨磷光光谱与能隙定律 |
| [`kmc-validate`](#cmd-kmc-validate) | KMC 精度自检：与精确解逐项比较 (可写出 CSV 与对照图) |
| [`scan`](#cmd-scan) | 批量扫描工作流：项目 / 层级 / 网格 / 验证集 / 对称检验 / 结果 / 报告 / 归档 |
| [`ceds`](#cmd-ceds) | CEDS 动态无序与迁移率–温度 (晶体局域势 MC + 耦合曲面 + TLT) |
| [`polar`](#cmd-polar) | 极化位点能 (原子电荷 + Thole 诱导偶极)：P±、固态 IE/EA、位点能差与 σ_E |
| [`morph`](#cmd-morph) | 无定形 / MD 形貌：GROMACS 形貌 → 分子映射 → 近邻 → 转移积分 → 位点能 → KMC |
| [`zindo`](#cmd-zindo) | ZINDO/MOO 转移积分 (轨道投影法)：单个二聚体、与 Gaussian 对照的检验集 |
| [`cif2gro`](#cmd-cif2gro) | 晶体超胞写成 GROMACS .gro (起始结构 / 形貌流程测试) |
| [`fret`](#cmd-fret) | Förster 能量转移：由给体发射与受体吸收 (实测，或由 spectrum / TD 计算) 求谱重叠 J 与 Förster 半径 R0 |
| [`hyperfluor`](#cmd-hyperfluor) | 超荧光薄膜 主体 : 敏化剂 : 终端发光体：FRET 与 Dexter 转移、PLQY、色纯度与瞬态随发光体浓度的变化 |
| [`chiral`](#cmd-chiral) | ECD 与 CPL：由 Gaussian TD 输出得到转动强度、不对称因子 g_abs / g_lum，电子光谱与振动分辨光谱 (TVCF、Duschinsky、Herzberg–Teller) |
| [`rraman`](#cmd-rraman) | 共振拉曼光谱与激发轮廓 (含时方法，S0 简正模的位移谐振子，T = 0) |
| [`tpa`](#cmd-tpa) | 双光子吸收：由所有态之间的跃迁偶极按态求和得到 δ 与 σ (GM)，二态模型，光谱 |
| [`color`](#cmd-color) | 发射谱的 CIE 1931 / 1976 色坐标、主波长、色纯度与光视效能；给 --stack 时计算 OLED 的视角色偏 |
| [`bde-gen`](#cmd-bde-gen) | 键解离能：为每个非环单键生成自由基 (及离子) 碎片的 Gaussian 输入，等价键合并 |
| [`bde-read`](#cmd-bde-read) | 由碎片作业与母体输出求 S0、S1、T1、阳离子与阴离子的键解离能，以及相对 TTA 与三重态–极化子湮灭的安全余量 |
| [`refractive`](#cmd-refractive) | 由极化率、密度与取向计算无定形薄膜的折射率 n_o (面内) 与 n_e (法向) (Lorentz–Lorenz / Vuks，或逐分子 Thole 加张量 Clausius–Mossotti 关系) |
| [`evap`](#cmd-evap) | 真空蒸镀：由 MD 得内聚能与升华焓，升华温度随蒸气压的变化，最弱键的均裂温度 |
| [`device-diagram`](#cmd-device-diagram) | OLED 能级图；注入台阶、发光体上的陷阱与三重态限域 |
| [`phosphor`](#cmd-phosphor) | 由 T1 三个子能级计算磷光：零场分裂、辐射速率、τ(T) 与 PLQY(T)；拟合实测寿命 |
| [`theta-calib`](#cmd-theta-calib) | 用同系列有实验值的发光分子校准计算的水平偶极比 Θ (蒸镀 MD 偏向平躺)：S = 1 − 3Θ/2，S_exp = k·S_calc，留一法误差，校准后的 Θ 供 outcouple --theta-json 使用 |
| [`tg-fit`](#cmd-tg-fit) | 由降温 ρ(T) 求玻璃化温度：双线拟合、R²–T 山顶法 (Lin 2021) 与双曲线拟合 (Patrone 2016)，bootstrap 误差 |
| [`tg-calib`](#cmd-tg-calib) | 用实测 Tg 校准计算 Tg (线性拟合，留一法误差) |
| [`order`](#cmd-order) | 薄膜中分子轴的序参量 (长轴、平面法线 S_z、深度剖面)，同 Scherer 2024 |
| [`order-model`](#cmd-order-model) | 拟合沉积过程中分子取向的速率模型 S(T) = [S_f + η S_u]/(1 + η)，并预测其它温度与沉积速率下的 S |
| [`multipole`](#cmd-multipole) | 由 Gaussian 输出计算分子坐标系中的偶极矩与四极矩 (沿长轴与 π 平面法线的 Θ，即 Qπ) |
| [`film-dipoles`](#cmd-film-dipoles) | MD 薄膜中分子偶极矩的分布 (构象展宽)，由 MD 坐标与分子的原子电荷计算 |
| [`ct-number`](#cmd-ct-number) | 激发态在片段之间的电荷转移数 (跃迁密度的 Löwdin Ω 分析)、ΔE_ST 与 Lin 2021 的近简并三重态判据 |
| [`fmo-ratio`](#cmd-fmo-ratio) | 给体与受体片段的前线轨道比 R_A、R_D (电荷转移激发与局域激发的竞争) |
| [`screen`](#cmd-screen) | 按规则筛选与排序分子 (IE/EA 窗口、ΔE_ST、近简并三重态判据、偶极、Qπ、EL 估计) |
| [`bench-ref`](#cmd-bench-ref) | 无定形 OLED 材料的文献参考数据 (Mondal 2021、Scherer 2024、Lin 2021) 及与你的结果的对比 |
| [`torsion-gen`](#cmd-torsion-gen) | 二面角柔性扫描的 Gaussian 输入 (供 torsion-fit 使用) |
| [`torsion-fit`](#cmd-torsion-fit) | 拟合二面角势能曲线 (柔性扫描，可减去不含该二面角项的力场) 为傅里叶 / RB 项：itp 行、势垒、构象布居 |
| [`ff-charges`](#cmd-ff-charges) | 把 QM 计算的电荷写入 itp：键连图对应、等价原子平均、缩放、总电荷取整、偶极检查 |
| [`ff-build`](#cmd-ff-build) | 由优化结构直接生成单个分子的力场，不需要外部拓扑程序：键长键角取自几何结构，外部程序型原子类型，按键类别给二面角，快速电荷或 ESP 电荷；写出 itp + gro，可直接用于 bulk-setup / film-setup / md-setup |
| [`cg-map`](#cmd-cg-map) | 分子的粗粒化映射 (环与重原子组 → 珠子)，并把全原子 MD 帧映射为粗粒化帧 |
| [`cg-bonded`](#cmd-cg-bonded) | 由映射后全原子分布的玻尔兹曼反演得到粗粒化成键参数：CG itp、表格、图 |
| [`cg-ibi`](#cmd-cg-ibi) | 由珠子 RDF 的迭代玻尔兹曼反演得到粗粒化非键势 (可加压强修正)：每个珠子类型对一个 GROMACS 表格 |
| [`cg-speedup`](#cmd-cg-speedup) | 粗粒化模型的时间标度因子：同温度下粗粒化与映射后全原子轨迹的质心扩散之比 |
| [`cg-backmap`](#cmd-cg-backmap) | 粗粒化薄膜 → 全原子薄膜：每个分子选与珠子最吻合的全原子构象并叠合；写出拓扑、能量最小化与弛豫输入 |
| [`gsp`](#cmd-gsp) | 由 MD 电荷计算蒸镀薄膜的自发取向极化与表面电势 (mV/nm) |
| [`tsl`](#cmd-tsl) | 由计算的态密度 (位点能或 σ) 模拟热释光 (TSL) 发光曲线，并与实测曲线比较 |
| [`cg-lj`](#cmd-cg-lj) | 用短 NPT 模拟 (GROMACS) 把粗粒化模型的 12-6 对参数拟合到全原子珠子 RDF 与密度；新版 GROMACS 中代替 IBI 表格的解析方案 |
| [`state-track`](#cmd-state-track) | 按激发矢量重叠跟踪优化、扫描或多帧中的激发态：检测根翻转、给出连续的态标签、挑选目标态，并在正确的态上写重启输入 |
| [`diabat`](#cmd-diabat) | 局域激发与电荷转移激发之间的透热态与耦合 (广义 Mulliken–Hush 与片段电荷差方法)，只需一个 TD 输出及其 fchk |
| [`film-network`](#cmd-film-network) | 与计算薄膜具有相同无序统计的大尺度网络的迁移率：薄膜网络周期平铺，位点能按相关随机场重新生成，耦合按跳跃距离重新抽取；给出 μ 随盒子尺寸的变化及极限 μ∞ |
| [`film-units`](#cmd-film-units) | 分子内的跳跃单元：把由弱耦合单元组成的分子 (例如两个三芳胺半边) 拆成单元，计算单元能量、分子内与单元间耦合；输出 film-kmc 用的位点与近邻对 CSV |
| [`film-kmc-mc`](#cmd-film-kmc-mc) | 计算薄膜上的多载流子同时输运：显式载流子，含位点互斥与库仑排斥；给出 μ 随载流子浓度的变化，并与平均场结果和单载流子对照 |
| [`adp-disorder`](#cmd-adp-disorder) | 由 CIF 中实测的原子位移参数求转移积分的动态无序：刚体 TLS 拟合，按目标温度采样，EHT 计算耦合；给出 σ_J 的上下限及各类运动的贡献 |
| [`tlt-map`](#cmd-tlt-map) | 输运层的能带各向异性图：J̄、Θ、φ、三角回路符号 (是否受挫)、各向同性理想结构的瞬态局域化迁移率增益以及文献值 |
| [`fet-check`](#cmd-fet-check) | 与计算比较之前检查实测晶体管迁移率的可靠性：μ(V_G)、可靠性因子 r 与 μ_eff、阈值电压、扭折警告；由多个沟道长度求接触电阻与本征迁移率 |
| [`mu-t`](#cmd-mu-t) | 计算与实测迁移率的温度依赖：幂律指数 n (μ ∝ T^−n)、活化能、带状或热活化，以及两者对比 |
| [`case`](#cmd-case) | 内置示例案例 (真实分子)：复制输入文件、运行软件内步骤、与实验值对比 |
| [`exp-compare`](#cmd-exp-compare) | 实测光学数据与预测对比：PL / 吸收 / PLE / 磷光光谱 (峰位、半峰宽、起始、Stokes 位移、线形重叠)，寿命衰减曲线 (单 / 双指数，结合 PLQY 得到速率常数) 与椭偏 n、k；直接读取仪器导出的文本文件 |
| [`film-uq`](#cmd-film-uq) | 零场迁移率不确定性 |
| [`film-ensemble`](#cmd-film-ensemble) | 独立形貌统计收敛 |
| [`film-outer`](#cmd-film-outer) | 外重组能与来源 |
| [`solvato`](#cmd-solvato) | 溶剂化显色与主体极性：由基态与激发态偶极 (球形空腔反应场) 预测溶剂或刚性主体中的吸收、发射峰、Stokes 位移与 ΔE_ST；拟合实测溶剂系列 (Lippert–Mataga) |
| [`pl-aniso`](#cmd-pl-aniso) | 荧光偏振各向异性：由吸收与发射跃迁偶极夹角得到 r₀，溶液中的 Perrin 去偏振，掺杂膜中能量迁移去偏振随浓度的变化；与实测 r 比较 |
| [`cif-substitute`](#cmd-cif-substitute) | 同构替换：把实测晶体中的侧基换成新基团 (烷基、支化烷基、苯基、环己基、苯烷基… 或 xyz 片段)，用范德华力场搜索基团构象并弛豫基团、分子与晶胞，再用母体晶体做基线校正；得到同系列未合成分子的晶体结构，用于转移积分与迁移率 |
| [`ml-calib`](#cmd-ml-calib) | 计算迁移率对实测值的校准 (log μ 上的 Δ-学习：常数偏移、线性、描述符岭回归、高斯过程)，用留一交叉验证评分，新材料给出 jackknife+ 预测区间；物理基线可用瞬态局域化与跳跃结果按输运区间加权的共识值 |
| [`crystal-bench`](#cmd-crystal-bench) | 分子晶体迁移率基准：CIF 文件夹 → 软件内 EHT 转移积分、由实测原子位移参数得到的动态无序、瞬态局域化与跳跃迁移率 → 与内置实测值对比的表格 → 机器学习校准 |
| [`dep-scan`](#cmd-dep-scan) | 蒸镀薄膜的基底温度扫描 (一个文件夹)：按相同 T/Tg 在多个基底温度、多个种子下做粗粒化沉积 → 回映射 → S_z、Δn、Θ、表面电势 (均值 ± 标准差) → 速率模型与一页报告图 |
| [`orca-read`](#cmd-orca-read) | 检查 ORCA 文件：激发态 (TDA、双杂化加 (D) 校正)、基态能量、自旋–轨道耦合，以及供 spectrum / tadf 使用的 .hess |
| [`orca-soc`](#cmd-orca-soc) | ORCA DOSOC 输出 → tadf --soc-file 用的 SOC 表 (各分量平方和开根号，保留分量) |
| [`dh-energies`](#cmd-dh-energies) | 由 S0、S1、T1 三个结构上的单点 (双杂化 TDA 加 (D)，或其他激发态方法) 组合 S1、T1、T2、T3 绝热能量 → energies.json |
| [`state-match`](#cmd-state-match) | 由带符号的波函数重叠匹配两个计算 (不同结构、程序或方法) 的激发态：CIS 型行列式重叠、跃迁密度重叠或 NTO 重叠 |
| [`calib`](#cmd-calib) | 校准中心：每个预测性质与实验的对应地图 (预测命令、内置实测值、误差目标、缺少的数据)；给出项目文件夹时，从 crystal-bench、ml-calib、theta-calib、tg-calib、bench-ref、bench-run、risc-rank、exp-compare 的输出中汇总校准状态 |
| [`tadf-snap`](#cmd-tadf-snap) | 主客体薄膜 MD 快照上发光分子的激发态：每个分子每一帧的嵌入 TDA + SOC 作业 (环境点电荷)，再得到 S1、T1、T2、SOC 表供 tadf-ens 使用 |
| [`tadf-ens`](#cmd-tadf-ens) | 无序薄膜中发光分子的速率：在 ΔE_ST 与 SOC 分布上平均的 k_RISC (不是平均能隙处的速率)、系综瞬态 PL、延迟荧光的拉伸指数、与实测 TRPL 对比 |
| [`photo-bench`](#cmd-photo-bench) | MR-TADF 与倒置能隙发光分子的实测光物理 (峰位、FWHM、k_r、k_RISC、延迟寿命，附文献、主体、温度与等级)；计算对实验，以及 k_RISC 校准与新分子的预测区间 |
| [`dh-decomp`](#cmd-dh-decomp) | 把双杂化 (D) 校正拆成 v(ext)、v(int)、v(3)、u 四项，单重态、三重态及两者之差分别给出：看倒置能隙来自哪一项 |
| [`dh-check`](#cmd-dh-check) | 提交前检查双杂化激发态输入：泛函名拼写、电子数与多重度、(ia\|jb) 文件大小与剩余磁盘、用时估计、重复扩展名、上次运行留下的锁文件和临时文件 |
| [`triplet-minima`](#cmd-triplet-minima) | 比较两个三重态极小点 (T1 的 UKS 优化与三重态根的 TD 优化)：RMSD、逐步的电子态性质，并用同一方法的单点判断哪个更低 |
| [`spin-frag`](#cmd-spin-frag) | 阴离子或阳离子的未成对电子在母核和各取代基上的占比 (Löwdin 与 Mulliken 自旋布居)：离子是否局域在一侧 |
| [`carrier-fig`](#cmd-carrier-fig) | 系列分子载流子性质四联图：重组能、IP 与 EA、离子的单侧局域性、极化率 |
| [`cif-audit`](#cmd-cif-audit) | 迁移率计算前的晶体结构体检：无序变体组成的二聚体系综 (⟨J⟩、√⟨J²⟩、静态涨落)，前线轨道 (孤对 σ 的 HOMO/LUMO、近简并 π 轨道、元素权重)，有效耦合近邻数 D_eff 与建议；可为 eht-scale-fit 写出最强二聚体的 Gaussian 作业 |
| [`eht-scale-fit`](#cmd-eht-scale-fit) | 按 DFT 二聚体耦合拟合自适应 EHT 缩放 ln(J_DFT/J_EHT) = a0 + Σ a_E ρ_E + b (d_min − 3.6 Å) (ρ_E：前线 π 轨道的元素权重，d_min：最短接触距离)，给出按晶体留出的误差并与单一常数比较 |
| [`gui`](#cmd-gui) | 启动图形界面 |

<a id="cmd-validate-uq"></a>

### `validate-uq`

基准验证与不确定性量化

用法: `mobility_tool validate-uq [-h] [--table TABLE] [--config CONFIG] [--omega-eff OMEGA_EFF] [--j-cv J_CV] [--lam-cv LAM_CV] [--temp-cv TEMP_CV] [--samples SAMPLES] [--seed SEED] [--out OUT]`

| 选项 | 默认值 | 可选值 | 说明 |
|---|---|---|---|
| `--table` |  |  | 实验与模型迁移率 CSV 表 |
| `--config` |  |  | 用于参数传播的迁移率配置 JSON |
| `--omega-eff` |  |  | 同时计算 Marcus-LZ 的有效频率（cm⁻¹） |
| `--j-cv` |  |  | 耦合的相对标准差（默认 0.1） |
| `--lam-cv` |  |  | 重组能的相对标准差（默认 0.1） |
| `--temp-cv` |  |  | 温度的相对标准差（默认 0） |
| `--samples` | 2000 |  | 每项重采样或传播次数 |
| `--seed` | 11 |  | 验证随机种子 |
| `--out` | validation |  | 验证报告输出前缀 |

<a id="cmd-qc"></a>

### `qc`

科学计算质量检查与结果追踪

用法: `mobility_tool qc [-h] [--strict] [--qc-out QC_OUT] input`

| 选项 | 默认值 | 可选值 | 说明 |
|---|---|---|---|
| `input` (必填) |  |  | 迁移率配置或结果 JSON 文件 |
| `--strict` |  |  | 发现复核项时也返回非零退出码 |
| `--qc-out` |  |  | 质控报告前缀（生成 .qc.json 和 .qc.html） |

<a id="cmd-reorg-gen"></a>

### `reorg-gen`

生成四点法重组能高斯输入

用法: `mobility_tool reorg-gen [-h] [-o OUTDIR] [--name NAME] [--carrier {hole,electron,both}] [--charge CHARGE] [--mult MULT] [--ion-mult ION_MULT] [--no-freq] [--sp-method SP_METHOD] [--sp-basis SP_BASIS] [--solvent SOLVENT] [--ecp-basis ECP_BASIS] [--method METHOD] [--basis BASIS] [--nproc NPROC] [--mem MEM] [--extra EXTRA] [--program PROGRAM] geom`

| 选项 | 默认值 | 可选值 | 说明 |
|---|---|---|---|
| `geom` (必填) |  |  | 结构文件 (xyz / gjf / log / pdb) |
| `-o`, `--outdir` | reorg |  | 输出文件夹 |
| `--name` |  |  | 任务名 (生成文件的前缀) |
| `--carrier` | both | hole, electron, both | 载流子 |
| `--charge` |  |  | 分子电荷 (默认 0) |
| `--mult` | 1 |  | 中性分子的自旋多重度 (默认 1) |
| `--ion-mult` |  |  | 离子态多重度 (默认 2) |
| `--no-freq` |  |  | 优化时不做频率计算 |
| `--sp-method` |  |  | 单点能量用的泛函 (默认同优化) |
| `--sp-basis` |  |  | 单点能量用的基组, 如 6-311G(2d,2p) |
| `--solvent` |  |  | PCM 溶剂, 如 dichloromethane |
| `--ecp-basis` | SDD |  | 重原子赝势基组 (Pople 基组 + Ir 等时自动 GenECP) |
| `--method` | B3LYP |  | 泛函/方法 (默认 B3LYP) |
| `--basis` | 6-31G(d) |  | 基组 (默认 6-31G(d)) |
| `--nproc` | 8 |  | 每个高斯任务的核数 (%nprocshared) |
| `--mem` | 8GB |  | 每个高斯任务的内存 (%mem)，如 16GB |
| `--extra` |  |  | 额外关键词, 如 "em=gd3bj" |
| `--program` | g16 |  | 运行脚本中的高斯命令 (g16/g09) |

<a id="cmd-reorg-analyze"></a>

### `reorg-analyze`

解析高斯输出得到重组能

用法: `mobility_tool reorg-analyze [-h] [--json JSON] [--qc-out QC_OUT] dir`

| 选项 | 默认值 | 可选值 | 说明 |
|---|---|---|---|
| `dir` (必填) |  |  | reorg-gen 生成的目录 (含 log 文件) |
| `--json` |  |  | 把结果保存为 json |
| `--qc-out` |  |  | 质控报告前缀（生成 .qc.json 和 .qc.html） |

<a id="cmd-ti-gen"></a>

### `ti-gen`

生成转移积分高斯输入 (A, B, AB)

用法: `mobility_tool ti-gen [-h] [--dimer DIMER] [--na NA] [--mono-a MONO_A] [--mono-b MONO_B] [-o OUTDIR] [--name NAME] [--charge CHARGE] [--mult MULT] [--method METHOD] [--basis BASIS] [--nproc NPROC] [--mem MEM] [--extra EXTRA] [--program PROGRAM]`

| 选项 | 默认值 | 可选值 | 说明 |
|---|---|---|---|
| `--dimer` |  |  | 二聚体结构文件, 前 na 个原子为单体 A |
| `--na` |  |  | 单体 A 的原子数 |
| `--mono-a` |  |  | 单体 A 结构文件 (与 --mono-b 一起使用) |
| `--mono-b` |  |  | 单体 B 结构文件 |
| `-o`, `--outdir` | ti |  | 输出文件夹 |
| `--name` | dimer |  | 任务名 (生成文件的前缀) |
| `--charge` |  |  | 分子电荷 (默认 0) |
| `--mult` | 1 |  | 中性分子的自旋多重度 (默认 1) |
| `--method` | B3LYP |  | 泛函/方法 (默认 B3LYP) |
| `--basis` | 6-31G(d) |  | 基组 (默认 6-31G(d)) |
| `--nproc` | 8 |  | 每个高斯任务的核数 (%nprocshared) |
| `--mem` | 8GB |  | 每个高斯任务的内存 (%mem)，如 16GB |
| `--extra` |  |  | 额外关键词, 如 "em=gd3bj" |
| `--program` | g16 |  | 运行脚本中的高斯命令 (g16/g09) |

<a id="cmd-ti-calc"></a>

### `ti-calc`

由 fchk 计算转移积分

用法: `mobility_tool ti-calc [-h] [--prefix PREFIX] [-a A] [-b B] [-ab AB] [--orbitals ORBITALS] [--json JSON]`

| 选项 | 默认值 | 可选值 | 说明 |
|---|---|---|---|
| `--prefix` |  |  | 例如 ti/dimer → 读取 ti/dimer_A/B/AB.fchk |
| `-a` |  |  | 单体 A 的 fchk |
| `-b` |  |  | 单体 B 的 fchk |
| `-ab` |  |  | 二聚体的 fchk |
| `--orbitals` | HOMO,LUMO |  | 如 HOMO-1,HOMO,LUMO,LUMO+1 |
| `--json` |  |  | 把结果写入此 json 文件 |

<a id="cmd-mobility"></a>

### `mobility`

Marcus 理论计算迁移率

用法: `mobility_tool mobility [-h] [--config CONFIG] [--lam LAM] [--path PATH] [--temp TEMP] [--dim DIM] [--dimers DIMERS] [--table TABLE] [--lam-e LAM_E] [--lam-h LAM_H] [--scale SCALE] [--model {tensor,wen}] [--plane PLANE] [--plot PLOT] [--label LABEL] [--program {gaussian,adf}] [--carrier {hole,electron}] [--cif CIF] [--rate {marcus,marcus-lz}] [--omega-eff OMEGA_EFF] [--modes MODES [MODES ...]] [--json JSON] [--qc-out QC_OUT]`

| 选项 | 默认值 | 可选值 | 说明 |
|---|---|---|---|
| `--config` |  |  | json 配置文件 (见 examples/mobility_config.json) |
| `--lam` |  |  | 重组能 / eV |
| `--path` |  |  | 跳跃路径 'r(Å),J(meV)[,数目]', 可重复 |
| `--temp` |  |  | 温度 / K (默认 298.15；--table 时 300) |
| `--dim` |  |  | D = Σ k r² / 2n 中的维数 n (默认 3) |
| `--dimers` |  |  | crystal 子命令导出的目录 (自动读取各组 J) |
| `--table` |  |  | 由 CSV 表格计算角分辨迁移率：列 name、d、theta、Ve、Vh → 二维；name、x、y、z、Ve、Vh、count → 三维 (取代 mobility2d / mobility3d) |
| `--lam-e` |  |  | --table：电子重组能 / eV |
| `--lam-h` |  |  | --table：空穴重组能 / eV |
| `--scale` | 1.0 |  | 表中 V 的单位换算到 eV 的除数 (meV 用 1000) |
| `--model` |  | tensor, wen | --table：tensor (无规行走张量，默认) 或 wen (文献公式，仅供对比) |
| `--plane` | xy |  | 画出截面的传输平面 (xy / xz / yz) |
| `--plot` |  |  | --table：图的文件名 (二维极坐标图，或三维曲面并写出同名 .html) |
| `--label` |  |  | 图中曲线的标签 |
| `--program` | gaussian | gaussian, adf | --dimers 读入的二聚体结果所用的程序 |
| `--carrier` | hole | hole, electron | 载流子 |
| `--cif` |  |  | --dimers：从这个 CIF 取晶体点群对称化张量 (旧的 dimers.json 没有记录点群时) |
| `--rate` |  | marcus, marcus-lz | 跳跃速率：marcus (非绝热) 或 marcus-lz (Landau–Zener 透射系数 + 绝热势垒，覆盖非绝热到绝热) |
| `--omega-eff` |  |  | --rate marcus-lz：反应坐标的有效频率 / cm⁻¹ |
| `--modes` |  |  | --rate marcus-lz：reorg-decomp 的模式文件；ω_eff 取 λ 加权的均方根频率 |
| `--json` |  |  | 把结果写入此 json 文件 |
| `--qc-out` |  |  | 质控报告前缀（生成 .qc.json 和 .qc.html） |

<a id="cmd-reorg-decomp"></a>

### `reorg-decomp`

重组能分解: 振动模式(黄昆因子)/内坐标/原子

用法: `mobility_tool reorg-decomp [-h] [--bond-scale BOND_SCALE] [--top TOP] [--csv CSV] neutral ion`

| 选项 | 默认值 | 可选值 | 说明 |
|---|---|---|---|
| `neutral` (必填) |  |  | 中性分子 freq 计算的 fchk |
| `ion` (必填) |  |  | 离子 freq 计算的 fchk |
| `--bond-scale` | 1.2 |  | 内坐标成键判断的缩放因子 |
| `--top` | 10 |  | 列出贡献最大的项数 |
| `--csv` |  |  | 导出 CSV 的目录 |

<a id="cmd-adf-gen"></a>

### `adf-gen`

生成 ADF 片段法转移积分输入

| 选项 | 默认值 | 可选值 | 说明 |
|---|---|---|---|
| `--dimer` |  |  | 二聚体结构文件 (前 --na 个原子为单体 A) |
| `--na` |  |  | 二聚体文件中单体 A 的原子数 |
| `--mono-a` |  |  | 单体 A 的结构文件 |
| `--mono-b` |  |  | 单体 B 的结构文件 |
| `-o`, `--outdir` | adf_ti |  | 输出文件夹 |
| `--name` | dimer |  | 任务名 (生成文件的前缀) |
| `--functional` | PW91 |  | ADF 泛函 |
| `--basis` | TZP |  | 基组 |
| `--quality` | Good |  | ADF 数值精度 |

<a id="cmd-adf-read"></a>

### `adf-read`

读取 ADF 转移积分 (adf.rkf / TAPE21 / dmpkf 文本)

用法: `mobility_tool adf-read [-h] file`

| 选项 | 默认值 | 可选值 | 说明 |
|---|---|---|---|
| `file` (必填) |  |  | ADF 输出：adf.rkf、TAPE21 或 dmpkf 文本 |

<a id="cmd-crystal"></a>

### `crystal`

从 CIF 搜索近邻二聚体并批量生成输入

用法: `mobility_tool crystal [-h] [--ref REF] [--cutoff CUTOFF] [--centroid] [-o OUTDIR] [--program {gaussian,adf}] [--method METHOD] [--basis BASIS] [--nproc NPROC] [--mem MEM] cif`

| 选项 | 默认值 | 可选值 | 说明 |
|---|---|---|---|
| `cif` (必填) |  |  | 晶体结构 (CIF) |
| `--ref` | 1 |  | 参考分子序号 (从 1 开始) |
| `--cutoff` | 4.0 |  | 近邻判据：最短原子间距 / Å (默认 4.0) |
| `--centroid` |  |  | 用质心距离判据 (默认最短原子间距) |
| `-o`, `--outdir` |  |  | 输出文件夹 |
| `--program` | gaussian | gaussian, adf | 写出高斯或 ADF 输入 |
| `--method` | B3LYP |  | Gaussian 方法或 ADF 泛函 |
| `--basis` | 6-31G(d) |  | 基组 |
| `--nproc` | 8 |  | 每个高斯任务的核数 (%nprocshared) |
| `--mem` | 8GB |  | 每个高斯任务的内存 (%mem)，如 16GB |

<a id="cmd-ipea"></a>

### `ipea`

计算 IP/EA/HEP/EEP/重组能

用法: `mobility_tool ipea [-h] [--dir DIR] [--energies E E E E E E E] [--orbitals ORBITALS] [--compare [LABEL=DIR ...]] [--eom-ip EOM_IP] [--eom-ea EOM_EA] [--eom-ea-sign {attach,affinity}] [--ref REF] [--out OUT]`

| 选项 | 默认值 | 可选值 | 说明 |
|---|---|---|---|
| `--dir` |  |  | reorg-gen 生成并已算完的目录 |
| `--energies` |  |  | 手动给 7 个能量(Hartree): E0(N) E+(C) E-(A) E+(N) E-(N) E0(C) E0(A) |
| `--orbitals` |  |  | 读取 HOMO/LUMO 的 fchk 或 log |
| `--compare` |  |  | 比较多个计算层级：已算完的 reorg-gen 目录，例如 B3LYP=ip_b3lyp wB97XD=ip_wb97xd |
| `--eom-ip` |  |  | ORCA IP-EOM-CCSD 输出 (最低根 = 垂直 IP) |
| `--eom-ea` |  |  | ORCA EA-EOM-CCSD 输出 |
| `--eom-ea-sign` | attach | attach, affinity | attach：EA-EOM 的根是 E(N+1) − E(N)，EA = −根；affinity：根本身就是 EA |
| `--ref` |  |  | 计算偏差用的参考值，例如 IP=7.10,EA=0.45 (实验或 EOM) |
| `--out` |  |  | 对比表 CSV |

<a id="cmd-orbitals"></a>

### `orbitals`

从 fchk/log 读取 HOMO/LUMO

用法: `mobility_tool orbitals [-h] file`

| 选项 | 默认值 | 可选值 | 说明 |
|---|---|---|---|
| `file` (必填) |  |  | 高斯 fchk 或 log |

<a id="cmd-hirshfeld"></a>

### `hirshfeld`

由自由原子密度计算分子在晶体中的 Hirshfeld 表面：d_norm 图 (红色 = 短于范德华半径和的接触)、二维指纹图、各类接触百分比 (C···H、H···H、C···C π–π 等)、表面积、体积

用法: `mobility_tool hirshfeld [-h] [--radius RADIUS] [--spacing SPACING] [--color {dnorm,rho}] [--fp-cmap FP_CMAP] [--no-neighbours] [--dpi DPI] [--panel PANEL] [--out OUT] cif [cif ...]`

| 选项 | 默认值 | 可选值 | 说明 |
|---|---|---|---|
| `cif` (必填) |  |  | 晶体结构 (CIF)；给出多个时另生成多行组图 |
| `--radius` | 6.0 |  | 环境：任一原子与中心分子距离小于此值的分子 / Å |
| `--spacing` | 0.2 |  | 格点间距 / Å |
| `--color` | dnorm | dnorm, rho | 表面着色：d_norm 或原子叠加密度 |
| `--fp-cmap` | viridis |  | 指纹图的配色 (viridis、rainbow、turbo、jet 等) |
| `--no-neighbours` |  |  | 只画表面，不画周围分子 |
| `--dpi` | 600 |  | 分辨率 |
| `--panel` |  |  | 多分子组图的文件名 (默认 hirshfeld_panel.png) |
| `--out` |  |  | 输出文件前缀 (默认 <cif>_hirshfeld) |

<a id="cmd-embed-gen"></a>

### `embed-gen`

晶体场中的激发能：中心分子 + 以 CHELPG 点电荷表示的环境分子 (Gaussian `charge`)，与同一几何的气相对比；分三步，每个高斯任务算完后用 --out 再运行一次

用法: `mobility_tool embed-gen [-h] [--cif CIF] --out OUT [--radius RADIUS] [--charges CHARGES] [--level-opt LEVEL_OPT] [--level LEVEL] [--nstates NSTATES] [--nproc NPROC] [--mem MEM] [--restart]`

| 选项 | 默认值 | 可选值 | 说明 |
|---|---|---|---|
| `--cif` |  |  | 晶体结构 (第 1 步) |
| `--out` (必填) |  |  | 输入与输出文件夹 |
| `--radius` | 6.0 |  | 环境：任一原子与中心分子距离小于此值的分子 / Å |
| `--charges` |  |  | 单体的原子电荷 (外部程序 .chg 或每行一个数，晶体中的原子顺序)，代替 CHELPG 步骤 |
| `--level-opt` | B3LYP/6-31G(d) em=GD3BJ |  | H 优化与 CHELPG 用的方法 |
| `--level` | B3LYP/6-31G(d) |  | TD 计算的方法 |
| `--nstates` | 10 |  | 单重态与三重态数目 (td=50-50) |
| `--nproc` | 16 |  | 每个高斯任务的核数 (%nprocshared) |
| `--mem` | 16GB |  | 每个高斯任务的内存 (%mem)，如 16GB |
| `--restart` |  |  | 重新写出当前步骤的输入 |

<a id="cmd-orbital-fig"></a>

### `orbital-fig`

前线轨道论文图：平滑等值面 (加密格点、梯度法向)，分子平面朝向观察者的统一视角，能级图，HOMO/LUMO 重叠与质心距离；可导出 cube 与外部程序脚本

| 选项 | 默认值 | 可选值 | 说明 |
|---|---|---|---|
| `fchk` (必填) |  |  | fchk 文件 (S0、S1 或 T1) |
| `--orbitals` | HOMO,LUMO |  | 如 HOMO-1,HOMO,LUMO,LUMO+1 或轨道序号 |
| `--iso` |  |  | 等值 (默认取包含 --iso-frac 比例 \|ψ\|² 的值) |
| `--iso-frac` | 0.8 |  | 等值面内包含的 \|ψ\|² 比例 |
| `--spacing` | 0.2 |  | 三次插值加密 2 倍之前的格点间距 / Å |
| `--style` | stick | stick, ballstick, wireframe | 分子显示样式 |
| `--no-levels` |  |  | 不画能级图 |
| `--cubes` |  |  | 同时写出 cube 与外部程序脚本 |
| `--dpi` | 300 |  | 分辨率 |
| `--out` |  |  | PNG / PDF / SVG (默认 <fchk>_orbitals.png) |
| `--studio` |  |  | 配套的红蓝 HOMO 与 LUMO 图版，只输出 PNG，固定 600 dpi。使用 iso、spacing、width、transparent 和 spin 的设置。 |
| `--width` | 2200 |  | 图版中每幅图的宽度 / 像素 |
| `--transparent` |  |  | Studio transparent background |
| `--spin` | alpha | alpha, beta | Studio spin channel |

<a id="cmd-hole-electron"></a>

### `hole-electron`

由 Gaussian TD 输出及其 fchk 做激发态的空穴–电子分析：Sr、D、H、t、Δσ (局域激发 / 短程 CT / CT)，并作图

用法: `mobility_tool hole-electron [-h] [--state STATE] [--spacing SPACING] [--out OUT] [--cubes] fchk log`

| 选项 | 默认值 | 可选值 | 说明 |
|---|---|---|---|
| `fchk` (必填) |  |  | 该作业的 fchk (与 TD 输出相同的几何与轨道) |
| `log` (必填) |  |  | Gaussian TD 输出 |
| `--state` | 1 |  | 激发态 |
| `--spacing` | 0.25 |  | 格点间距 / Å |
| `--out` |  |  | 空穴 (蓝) 与电子 (绿) 密度的 PNG |
| `--cubes` |  |  | 同时写出空穴 / 电子的 cube |

<a id="cmd-geom-diff"></a>

### `geom-diff`

不同电子态之间的结构变化 (S0/S1/T1、阳离子/阴离子)：叠合后的 RMSD、逐原子位移、变化最大的键长；作图

用法: `mobility_tool geom-diff [-h] [--all-atoms-fit] [--top TOP] [--out OUT] ref others [others ...]`

| 选项 | 默认值 | 可选值 | 说明 |
|---|---|---|---|
| `ref` (必填) |  |  | 参考结构 (fchk / log / xyz / gjf)，如 S0 |
| `others` (必填) |  |  | 要比较的结构，如 S1、T1 |
| `--all-atoms-fit` |  |  | 用全部原子叠合 (默认只用重原子) |
| `--top` | 8 |  | 列出变化最大的键长数目 |
| `--out` |  |  | PNG 图的文件名前缀 |

<a id="cmd-fcht-gen"></a>

### `fcht-gen`

在重组能目录生成 Gaussian FCHT (黄昆因子/Duschinsky) 输入

用法: `mobility_tool fcht-gen [-h] [--nproc NPROC] [--mem MEM] [--clear-low-freq CLEAR_LOW_FREQ] dir`

| 选项 | 默认值 | 可选值 | 说明 |
|---|---|---|---|
| `dir` (必填) |  |  | 计算所在的文件夹 |
| `--nproc` | 8 |  | 每个高斯任务的核数 (%nprocshared) |
| `--mem` | 8GB |  | 每个高斯任务的内存 (%mem)，如 16GB |
| `--clear-low-freq` |  |  | RedDim=ClearLowFreq 的值, 如 100 |

<a id="cmd-fcht-read"></a>

### `fcht-read`

解析 FCHT 输出: 重组能分解/黄昆因子/Duschinsky 矩阵

用法: `mobility_tool fcht-read [-h] [--freq-block FREQ_BLOCK] [-o OUT] log`

| 选项 | 默认值 | 可选值 | 说明 |
|---|---|---|---|
| `log` (必填) |  |  | 高斯输出 (log) |
| `--freq-block` |  |  | 与黄昆因子配对的频率组 (默认 0) |
| `-o`, `--out` |  |  | 导出 csv / Origin 数据和插图的目录 |

<a id="cmd-mobility2d"></a>

### `mobility2d`

二维角分辨迁移率: 读取 CSV 表 (name,d,theta,Ve,Vh)

用法: `mobility_tool mobility2d [-h] [--lam-e LAM_E] [--lam-h LAM_H] [--temp TEMP] [--scale SCALE] [--plot PLOT] [--model {tensor,wen}] [--label LABEL] table`

| 选项 | 默认值 | 可选值 | 说明 |
|---|---|---|---|
| `table` (必填) |  |  | 跳跃路径的 CSV 表 |
| `--lam-e` |  |  | 电子重组能 / eV |
| `--lam-h` |  |  | 空穴重组能 / eV |
| `--temp` | 300 |  | 温度 / K |
| `--scale` | 1.0 |  | 表中 V 的单位换算到 eV 的除数 (meV 用 1000) |
| `--plot` |  |  | 保存极坐标图的文件名 |
| `--model` | tensor | tensor, wen | tensor: 修正式 (无规行走张量的投影，默认)；wen: Wen 原式 (含跳跃概率 P，系统性偏低，仅供与文献对比) |
| `--label` |  |  | 图中曲线的标签 |

<a id="cmd-mobility3d"></a>

### `mobility3d`

三维各向异性迁移率: 读取 CSV 表 (name,x,y,z,Ve,Vh,count)

用法: `mobility_tool mobility3d [-h] [--lam-e LAM_E] [--lam-h LAM_H] [--temp TEMP] [--scale SCALE] [--model {wen,tensor}] [--cif CIF] [--plane PLANE] [--plot PLOT] [--label LABEL] table`

| 选项 | 默认值 | 可选值 | 说明 |
|---|---|---|---|
| `table` (必填) |  |  | 跳跃路径的 CSV 表 |
| `--lam-e` |  |  | 电子重组能 / eV |
| `--lam-h` |  |  | 空穴重组能 / eV |
| `--temp` | 300 |  | 温度 / K |
| `--scale` | 1.0 |  | 表中 V 的单位换算到 eV 的除数 (meV 用 1000) |
| `--model` | tensor | wen, tensor | wen: Wen 公式的三维推广 (与二维图一致)；tensor: 无规行走迁移率张量 |
| `--cif` |  |  | 晶体 (画出晶轴 a、b、c，并给出主轴的晶体学方向) |
| `--plane` | xy |  | 画出截面的传输平面 (xy / xz / yz) |
| `--plot` |  |  | 保存三维图的文件名 (同时写出同名 .html) |
| `--label` |  |  | 图中曲线的标签 |

<a id="cmd-excited-gen"></a>

### `excited-gen`

生成 S0/S1/T1 优化与 TD 单点输入

用法: `mobility_tool excited-gen [-h] [-o OUTDIR] [--name NAME] [--method METHOD] [--basis BASIS] [--sp-basis SP_BASIS] [--solvent SOLVENT] [--nstates NSTATES] [--charge CHARGE] [--mult MULT] [--nproc NPROC] [--mem MEM] geom`

| 选项 | 默认值 | 可选值 | 说明 |
|---|---|---|---|
| `geom` (必填) |  |  | 结构文件 (xyz / gjf / log) |
| `-o`, `--outdir` | excited |  | 输出文件夹 |
| `--name` |  |  | 任务名 (生成文件的前缀) |
| `--method` | B3LYP |  | 方法 (泛函) |
| `--basis` | 6-311G(d,p) |  | 基组 |
| `--sp-basis` | def2-TZVP |  | 单点计算的基组 |
| `--solvent` |  |  | PCM 溶剂 |
| `--nstates` | 10 |  | 激发态数目 |
| `--charge` |  |  | 分子电荷 (默认 0) |
| `--mult` | 1 |  | 中性分子的自旋多重度 (默认 1) |
| `--nproc` | 8 |  | 每个高斯任务的核数 (%nprocshared) |
| `--mem` | 8GB |  | 每个高斯任务的内存 (%mem)，如 16GB |

<a id="cmd-excited-read"></a>

### `excited-read`

读取吸收/荧光/磷光、Stokes 位移、RMSD

用法: `mobility_tool excited-read [-h] dir name`

| 选项 | 默认值 | 可选值 | 说明 |
|---|---|---|---|
| `dir` (必填) |  |  | 计算所在的文件夹 |
| `name` (必填) |  |  | excited-gen 使用的任务名 |

<a id="cmd-rmsd"></a>

### `rmsd`

两个结构叠合后的 RMSD

用法: `mobility_tool rmsd [-h] [--heavy] a b`

| 选项 | 默认值 | 可选值 | 说明 |
|---|---|---|---|
| `a` (必填) |  |  | 第一个结构 |
| `b` (必填) |  |  | 第二个结构 |
| `--heavy` |  |  | 只用重原子 |

<a id="cmd-orbcomp"></a>

### `orbcomp`

轨道片段组成 (SCPA/Mulliken)

用法: `mobility_tool orbcomp [-h] [--frag FRAG] [--orbitals ORBITALS] [--method {scpa,mulliken}] fchk`

| 选项 | 默认值 | 可选值 | 说明 |
|---|---|---|---|
| `fchk` (必填) |  |  | 高斯 fchk 文件 |
| `--frag` |  |  | 如 "Ir:1" 或 "L1:2-30"，可重复；不给则自动划分 |
| `--orbitals` | HOMO-1,HOMO,LUMO,LUMO+1 |  | 要分析的轨道，如 HOMO,LUMO |
| `--method` | scpa | scpa, mulliken | 划分方法：scpa 或 mulliken |

<a id="cmd-run"></a>

### `run`

在本机依次运行目录中的高斯任务并 formchk

用法: `mobility_tool run [-h] [--gaussian GAUSSIAN] [--scratch SCRATCH] [--pattern PATTERN] dir`

| 选项 | 默认值 | 可选值 | 说明 |
|---|---|---|---|
| `dir` (必填) |  |  | 计算所在的文件夹 |
| `--gaussian` |  |  | g16.exe 路径或所在目录 |
| `--scratch` |  |  | 高斯临时文件夹 |
| `--pattern` | *.gjf |  | 输入文件的通配符 (默认 *.gjf) |

<a id="cmd-eht-ti"></a>

### `eht-ti`

软件内 EHT 计算转移积分 (无需外部程序)

用法: `mobility_tool eht-ti [-h] [--dimer DIMER] [--na NA] [--mono-a MONO_A] [--mono-b MONO_B] [--orbitals ORBITALS] [--pi]`

| 选项 | 默认值 | 可选值 | 说明 |
|---|---|---|---|
| `--dimer` |  |  | 二聚体结构文件 (前 --na 个原子为单体 A) |
| `--na` |  |  | 二聚体文件中单体 A 的原子数 |
| `--mono-a` |  |  | 单体 A 的结构文件 |
| `--mono-b` |  |  | 单体 B 的结构文件 |
| `--orbitals` | HOMO,LUMO |  | 要分析的轨道，如 HOMO,LUMO |
| `--pi` |  |  | 用最高占据 / 最低空的 π 轨道代替 HOMO/LUMO (氮杂芳烃等孤对 σ 轨道落在 HOMO 附近时) |

<a id="cmd-compare-ti"></a>

### `compare-ti`

对比 EHT / Gaussian / ADF 三种方法的转移积分

用法: `mobility_tool compare-ti [-h] [--csv CSV] dir`

| 选项 | 默认值 | 可选值 | 说明 |
|---|---|---|---|
| `dir` (必填) |  |  | 含 dimers.json 的二聚体目录 |
| `--csv` |  |  | 写出对比表 CSV (基准/诊断面板读取) |

<a id="cmd-bench-summary"></a>

### `bench-summary`

基准/诊断汇总：EHT 对比 DFT、σ_V 后验、KMC 对比精确解、输运区间 (2×2 图 + 误差表)

用法: `mobility_tool bench-summary [-h] [--files [FILES ...]] [--out OUT] folder`

| 选项 | 默认值 | 可选值 | 说明 |
|---|---|---|---|
| `folder` (必填) |  |  | 项目或结果文件夹 (自动查找 diagnose JSON、compare-ti CSV、ceds al 状态文件、kmc-validate CSV) |
| `--files` |  |  | 另外加入的结果文件 |
| `--out` |  |  | 输出前缀 (默认 文件夹/mobilis_benchmark) |

<a id="cmd-kmc"></a>

### `kmc`

CIF → EHT 转移积分 → 晶体近邻图 KMC

用法: `mobility_tool kmc [-h] --lam LAM [--carrier {hole,electron}] [--rate {marcus,jortner,fgr,marcus-lz}] [--modes MODES [MODES ...]] [--omega-eff OMEGA_EFF] [--classical-below CLASSICAL_BELOW] [--lam-out LAM_OUT] [--hw HW] [--sigma SIGMA] [--supercell SUPERCELL] [--field FIELD] [--temp TEMP] [--cutoff CUTOFF] [--walkers WALKERS] [--steps STEPS] [--pi] [--eht-scale EHT_SCALE] [--seed SEED] [--json JSON] [--qc-out QC_OUT] cif`

| 选项 | 默认值 | 可选值 | 说明 |
|---|---|---|---|
| `cif` (必填) |  |  | 晶体结构 (CIF) |
| `--lam` (必填) |  |  | 内重组能 / eV |
| `--carrier` | hole | hole, electron | 载流子 |
| `--rate` | marcus | marcus, jortner, fgr, marcus-lz | 速率公式：marcus 或 jortner (Marcus–Levich–Jortner) |
| `--modes` |  |  | --rate fgr：reorg-decomp 写出的模式文件 (<前缀>_neutral_modes.csv 与 <前缀>_ion_modes.csv) |
| `--omega-eff` |  |  | --rate marcus-lz：反应坐标的有效频率 / cm⁻¹ |
| `--classical-below` |  |  | --rate fgr：低于此频率 (cm⁻¹) 的模式按经典处理 (默认 0：全部按量子处理) |
| `--lam-out` |  |  | 外重组能 / eV |
| `--hw` | 0.2 |  | MLJ 速率的有效振动能 ħω / eV |
| `--sigma` |  |  | 高斯能量无序 σ / eV |
| `--supercell` | 4 |  | 超胞大小 (每个轴的晶胞数) |
| `--field` | 0 0 0 |  | V/cm, 如 '1e4 0 0' |
| `--temp` | 300 |  | 温度 / K |
| `--cutoff` | 4.0 |  | 近邻判据：最短原子间距 / Å (默认 4.0) |
| `--walkers` | 2000 |  | KMC 行走者数目 |
| `--steps` | 3000 |  | 每个行走者的 KMC 跳跃次数 |
| `--pi` |  |  | 用最高占据 / 最低空的 π 轨道代替 HOMO/LUMO (氮杂芳烃等孤对 σ 轨道落在 HOMO 附近时) |
| `--eht-scale` | 1 |  | 内置 EHT 耦合的比例因子：1 (默认，不缩放)、bench (k_h = 2.27、k_e = 2.67，来自 19 个晶体的 B3LYP 校准，与 diagnose 相同)、hc4 (2.87 / 2.14，v2.14.1 以前的四个稠环芳烃因子)、一个数，或自己 DFT 校准得到的 'k_h,k_e'、adaptive (按元素与接触距离逐个二聚体给出因子) 或 eht-scale-fit 的模型 JSON |
| `--seed` | 1 |  | KMC 随机种子 |
| `--json` |  |  | KMC 结果 JSON 文件 |
| `--qc-out` |  |  | 质控报告前缀（生成 .qc.json 和 .qc.html） |

<a id="cmd-tunneling"></a>

### `tunneling`

含全部分子内振动量子核隧穿的跳跃 (费米黄金规则)：速率随温度与 Marcus、MLJ 的比较；给出 --cif 时计算迁移率张量与 KMC

用法: `mobility_tool tunneling [-h] --modes MODES [MODES ...] [--temps TEMPS] [--lam-out LAM_OUT] [--classical-below CLASSICAL_BELOW] [--cif CIF] [--carrier {hole,electron}] [--cutoff CUTOFF] [--kmc] [--sigma SIGMA] [--pi] [--out OUT]`

| 选项 | 默认值 | 可选值 | 说明 |
|---|---|---|---|
| `--modes` (必填) |  |  | reorg-decomp 写出的模式文件：<前缀>_neutral_modes.csv 与 <前缀>_ion_modes.csv |
| `--temps` | 100,150,200,250,300 |  | 温度 / K，如 100,200,300 |
| `--lam-out` |  |  | 经典 (外) 重组能 / eV |
| `--classical-below` |  |  | 低于此频率 (cm⁻¹) 的模式按经典处理 (默认 0：全部按量子处理) |
| `--cif` |  |  | 晶体：用 EHT 转移积分计算迁移率张量 (FGR 与 Marcus，λ 相同) |
| `--carrier` | hole | hole, electron | 载流子 |
| `--cutoff` | 4.0 |  | 近邻判据：最短原子间距 / Å (默认 4.0) |
| `--kmc` |  |  | --cif：另用 FGR 速率运行 KMC (检验张量) |
| `--sigma` |  |  | --kmc：高斯位点能无序 / eV |
| `--pi` |  |  | 用最高占据 / 最低空的 π 轨道 |
| `--out` |  |  | 把表格写入此 csv 文件 |

<a id="cmd-isotope"></a>

### `isotope`

量子核隧穿跳跃的同位素效应：替换质量 (D、13C、15N 等，或指定原子)，重新对角化 Hessian，给出 k_FGR 与迁移率比值随温度的变化及各振动模式的贡献

用法: `mobility_tool isotope [-h] [--sub SUB [SUB ...]] [--temps TEMPS] [--lam-out LAM_OUT] [--classical-below CLASSICAL_BELOW] [--decompose-t DECOMPOSE_T] [--top TOP] [--no-match] [--cif CIF] [--carrier {hole,electron}] [--cutoff CUTOFF] [--pi] [--out OUT] [--json JSON] [--write-modes WRITE_MODES] neutral ion`

| 选项 | 默认值 | 可选值 | 说明 |
|---|---|---|---|
| `neutral` (必填) |  |  | 中性分子的频率计算 (fchk、Gaussian log 或 ORCA hess) |
| `ion` (必填) |  |  | 离子的频率计算 (原子顺序相同) |
| `--sub` | ['D'] |  | 取代方式，如 D 13C D@alkyl D@aromatic D@N 13C@1,3,7-12 X@5=2.5 D@alkyl+13C (可给多个，逐一比较) |
| `--temps` | 100,150,200,250,300 |  | 温度 / K，如 100,200,300 |
| `--lam-out` |  |  | 经典 (外) 重组能 / eV |
| `--classical-below` |  |  | 低于此频率 (cm⁻¹) 的模式按经典处理 (默认 0：全部按量子处理) |
| `--decompose-t` | 300.0 |  | 逐模贡献表的温度 / K (0：不计算) |
| `--top` | 8 |  | 逐模贡献表的行数 |
| `--no-match` |  |  | 不重排离子中的等价原子 |
| `--cif` |  |  | 晶体：用 EHT 转移积分计算迁移率张量 (FGR 与 Marcus，λ 相同) |
| `--carrier` | hole | hole, electron | 载流子 |
| `--cutoff` | 4.0 |  | 近邻判据：最短原子间距 / Å (默认 4.0) |
| `--pi` |  |  | 用最高占据 / 最低空的 π 轨道 |
| `--out` |  |  | 把表格写入此 csv 文件 |
| `--json` |  |  | 把全部结果 (各取代分子的模式) 写入此 JSON 文件 |
| `--write-modes` |  |  | 取代分子模式文件的输出文件夹 (可作为 tunneling --modes 的输入) |

<a id="cmd-tvcf"></a>

### `tvcf`

热振动关联函数 (TVCF) 计算激发态衰减速率 (谐振近似，含频率变化与 Duschinsky 转动)：辐射速率与发射光谱 (FC 与 Herzberg–Teller)、内转换 (非绝热耦合) 与系间窜越 (旋轨耦合)

用法: `mobility_tool tvcf [-h] [--initial INITIAL] [--final FINAL] [--modes MODES] [--de DE] [--temps TEMPS] [--mu MU] [--mu-debye] [--fosc FOSC] [--e-vert E_VERT] [--ht-dipole HT_DIPOLE] [--nac NAC] [--nac-modes NAC_MODES] [--soc SOC] [--ht-soc HT_SOC] [--triplet-initial] [--n-refr N_REFR] [--floor-cm FLOOR_CM] [--damping-fs DAMPING_FS] [--out OUT]`

| 选项 | 默认值 | 可选值 | 说明 |
|---|---|---|---|
| `--initial` |  |  | 初态的 freq fchk (如 S1 或 T1) |
| `--final` |  |  | 末态的 freq fchk (如 S0；系间窜越时为 T1) |
| `--modes` |  |  | 代替 fchk 文件：频率与黄昆因子表 (位移谐振子，两个态频率相同) |
| `--de` |  |  | 绝热能隙 E_初态 − E_末态 / eV (默认由 fchk 的总能量得到) |
| `--temps` | 300 |  | 温度 / K，如 77,300 |
| `--mu` |  |  | 跃迁偶极 (原子单位 e·a0)：\|μ\| 或 μx,μy,μz → 辐射速率 |
| `--mu-debye` |  |  | --mu (及 --mu-s1 / --mu-t1) 的单位为德拜 |
| `--fosc` |  |  | 振子强度，代替 --mu (配合 --e-vert) |
| `--e-vert` |  |  | --fosc 对应的垂直能量 / eV (默认 --de) |
| `--ht-dipole` |  |  | Herzberg–Teller：表格 '模式, dμx, dμy, dμz' (原子单位 / (√amu·a0)，初态简正模式按频率从低到高) |
| `--nac` |  |  | 初态几何下的非绝热耦合 ⟨Φ_f\|∂Φ_i/∂R⟩，每个原子一行 (bohr⁻¹；ORCA 输出或任意表格) → 内转换 |
| `--nac-modes` |  |  | 每个初态模式的非绝热耦合，表格 '模式, 数值' (原子单位 / (√amu·a0)) |
| `--soc` |  |  | 旋轨耦合 / cm⁻¹ (三重态各子能级 \|⟨S\|H_SO\|T_m⟩\|² 之和的平方根) → 系间窜越 |
| `--ht-soc` |  |  | 旋轨耦合的振动 (HT) 部分：表格 '模式, dSOC' (cm⁻¹ / (√amu·a0)) |
| `--triplet-initial` |  |  | 初态是三重态 (T → S)：对其三个子能级平均 (因子 1/3) |
| `--n-refr` | 1.0 |  | 介质折射率 (k_r ∝ n²) |
| `--floor-cm` |  |  | 低于此值 (cm⁻¹) 的频率提升到此值 |
| `--damping-fs` | 500.0 |  | 高斯阻尼时间 / fs (高斯展宽 σ ≈ 0.93 eV·fs / τ) |
| `--out` |  |  | 输出文件前缀 (<前缀>_rates.csv、<前缀>_spectrum.csv) |

<a id="cmd-tadf"></a>

### `tadf`

由三个 freq fchk 文件计算发光分子 (TADF 或常规) 的 S1/T1 动力学：TVCF 计算 k_r、k_IC、k_ISC、k_RISC 与 T1 衰减，再给出寿命与量子产率

用法: `mobility_tool tadf [-h] --s0 S0 --s1 S1 --t1 T1 [--e-s1 E_S1] [--e-t1 E_T1] [--fosc FOSC] [--e-vert E_VERT] [--mu-s1 MU_S1] [--mu-t1 MU_T1] [--mu-debye] [--soc SOC] [--soc-t1s0 SOC_T1S0] [--soc-file SOC_FILE] [--t2 T2] [--t3 T3] [--e-t2 E_T2] [--e-t3 E_T3] [--soc-t2 SOC_T2] [--soc-t3 SOC_T3] [--ht-dipole HT_DIPOLE] [--ht-soc HT_SOC] [--qm-atoms QM_ATOMS] [--unc-gap UNC_GAP] [--unc-soc UNC_SOC] [--unc-tn UNC_TN] [--unc-ktt UNC_KTT] [--unc-samples UNC_SAMPLES] [--freeze-below FREEZE_BELOW] [--curvilinear] [--duschinsky {full,none}] [--env-cage ENV_CAGE] [--env-modes ENV_MODES] [--env-below ENV_BELOW] [--energies ENERGIES] [--ht-sv HT_SV] [--sv-samples SV_SAMPLES] [--k-tt K_TT] [--nac NAC] [--temps TEMPS] [--n-refr N_REFR] [--floor-cm FLOOR_CM] [--damping-fs DAMPING_FS] [--out OUT] [--ablate] [--exp EXP] [--exp-temp EXP_TEMP] [--disorder DISORDER] [--disorder-samples DISORDER_SAMPLES] [--disorder-res DISORDER_RES] [--t2-shift {none,t1,s1}] [--disorder-center] [--balance {auto,on,off}] [--qc-out QC_OUT]`

| 选项 | 默认值 | 可选值 | 说明 |
|---|---|---|---|
| `--s0` (必填) |  |  | S0 的 freq fchk |
| `--s1` (必填) |  |  | S1 的 freq fchk (TD-DFT opt + freq) |
| `--t1` (必填) |  |  | T1 的 freq fchk |
| `--e-s1` |  |  | S1 相对 S0 的绝热能量 / eV (默认取自 fchk) |
| `--e-t1` |  |  | T1 相对 S0 的绝热能量 / eV (默认取自 fchk) |
| `--fosc` |  |  | S1 → S0 振子强度 |
| `--e-vert` |  |  | --fosc 对应的 S1 垂直能量 / eV (默认 --e-s1) |
| `--mu-s1` |  |  | 代替 --fosc：\|μ(S1→S0)\| / 原子单位 |
| `--mu-t1` |  |  | SOC-TDDFT 得到的 \|μ(T1→S0)\| / 原子单位 → 磷光速率 |
| `--mu-debye` |  |  | --mu-s1 / --mu-t1 的单位为德拜 |
| `--soc` |  |  | S1–T1 旋轨耦合 / cm⁻¹ (or from --soc-file) |
| `--soc-t1s0` |  |  | T1–S0 旋轨耦合 / cm⁻¹ → T1 非辐射衰减 (or from --soc-file) |
| `--soc-file` |  |  | 自旋–轨道耦合：外部程序 (Gaussian；表格或 -c CSV)、ORCA (SOCME 部分) 或表格 'S1, T2, 数值'：从中取 S1–T1、S0–T1、S1–T2、S1–T3 |
| `--t2` |  |  | T2 的 freq fchk (可选：没有时在 --e-t2 能量处使用 T1 的势能面) |
| `--t3` |  |  | T3 的 freq fchk (可选，同 --t2) |
| `--e-t2` |  |  | adiabatic T2 energy above S0 / eV → T2 in the kinetics |
| `--e-t3` |  |  | adiabatic T3 energy above S0 / eV → T3 in the kinetics |
| `--soc-t2` |  |  | S1–T2 spin–orbit coupling / cm⁻¹ (or from --soc-file) |
| `--soc-t3` |  |  | S1–T3 spin–orbit coupling / cm⁻¹ (or from --soc-file) |
| `--ht-dipole` |  |  | 沿 S1 简正模的 Herzberg–Teller dμ/dQ (ht-read 的表格：'模, dμx, dμy, dμz'，a.u. / √amu·a0) → k_r 与光谱 |
| `--ht-soc` |  |  | 沿 S1 简正模的 Herzberg–Teller dSOC(S1,T1)/dQ (ht-read 的表格：'模, dSOC'，cm⁻¹ / √amu·a0) → k_ISC 与 k_RISC |
| `--qm-atoms` |  |  | 团簇 (ONIOM) 的 fchk：前 N 个原子是分子；使用环境固定时它的 Hessian 块 (oniom-gen) |
| `--unc-gap` |  |  | ΔE_ST 的不确定度 / eV (标准差) → 速率、寿命与 PLQY 的区间 |
| `--unc-soc` |  |  | 每个 SOC 的相对不确定度 (对数正态 σ，如 0.3) |
| `--unc-tn` | 0.05 |  | uncertainty of Tn − T1 / eV |
| `--unc-ktt` |  |  | 不确定度中 k_TT 的范围 / s⁻¹，如 1e10,1e12 |
| `--unc-samples` | 1000 |  | 不确定度的蒙特卡洛抽样数 |
| `--freeze-below` |  |  | 把低于此频率 / cm⁻¹ 的模的位移设为零 (固态中受阻的低频扭转) |
| `--curvilinear` |  |  | 两极小点之间的位移按内坐标计算 (外围基团的大幅扭转不产生直线坐标假象) |
| `--duschinsky` | full | full, none | full：直线坐标 Duschinsky 旋转；none：按最大重叠配对模，不混合 (保留频率变化)。含软芳基扭转的发光分子请与 --curvilinear 一起用 none (否则谱带假性变宽) |
| `--env-cage` |  |  | 环境笼：ω_env / cm⁻¹ 按平方和加到低于 --env-below 的 S0 模上，束缚中心为 S0 极小点 (薄膜中受阻的低频模) |
| `--env-modes` |  |  | lowmode-env 给出的逐个 S0 模的环境束缚 (JSON) |
| `--env-below` | 200.0 |  | 受束缚 S0 模的频率上限 / cm⁻¹ (--env-cage) |
| `--energies` |  |  | hl-energies 给出的绝热能量 (JSON)：E_S1、E_T1、E_T2、E_T3 (显式的 --e-* 优先) |
| `--ht-sv` |  |  | 经 T2 的二阶自旋–振动 S1–T1 耦合，沿 S1 简正模 (ht-read 的表格：'模, dV_sv'，cm⁻¹ / √amu·a0) |
| `--sv-samples` | 8 |  | 自旋–振动项的随机相对符号组数 (给出平均值与范围) |
| `--k-tt` | 100000000000.0 |  | 内转换 T(n+1) → T(n) / s⁻¹ (反向速率按细致平衡) |
| `--nac` |  |  | S1 结构上的 S1–S0 非绝热耦合 → 内转换：TD(NAC) 或 TD 频率计算的 Gaussian 输出 / fchk、ORCA 输出或表格 (bohr⁻¹，每个原子一行) |
| `--temps` | 300 |  | 温度 / K，如 100,150,200,250,300 |
| `--n-refr` | 1.0 |  | 介质折射率 (k_r ∝ n²) |
| `--floor-cm` |  |  | 低于此值 (cm⁻¹) 的频率提升到此值 |
| `--damping-fs` | 500.0 |  | 高斯阻尼时间 / fs |
| `--out` |  |  | 把结果写入此 JSON 文件 |
| `--ablate` |  |  | 消融分析：依次关闭 Duschinsky 混合、HT、自旋–振动耦合、T2/T3 与能量校正，列出速率的变化 |
| `--exp` |  |  | --ablate 用的实验值，如 k_RISC=1.0e5,k_r_S1=1.5e8,tau_delayed_s=2.4e-5 → 每个模型的 log10(计算/实验) |
| `--exp-temp` |  |  | 变温实验数据 (CSV：T，然后 k_RISC、k_ISC、k_r、tau_d / μs、tau_p / ns、PLQY)：同时在这些温度下计算速率，给出计算与实验的 Arrhenius 活化能并作图 |
| `--disorder` |  |  | 能级的静态无序 → 系综瞬态及按实验方法得到的速率：film-sites JSON、表格 (每个位点的 dS1、dT1、dT2 [、soc]，如 MD 快照的 TD 能量或 tadf-snap 的结果) 或 sigma:S1=0.05,T1=0.045,T2=0.03,rho=0.9 (eV) |
| `--disorder-samples` | 2000 |  | sigma: 方式抽取的位点数 |
| `--disorder-res` |  |  | film-sites JSON 中发光分子的残基名 |
| `--t2-shift` | none | none, t1, s1 | 使用 film-sites 时 T2 的位移 (没有 T2 电荷)：none (局域 MR 态)，或与 T1 / S1 相同 |
| `--disorder-center` |  |  | 只保留位移的涨落 (能级已对应薄膜，如实验值)，去掉薄膜 − 气相的平均位移 |
| `--balance` | auto | auto, on, off | ISC 与 RISC 的细致平衡：放热方向取自关联函数，吸热方向按细致平衡 (auto：只在倒置能隙 S1 < T1 时；on：总是；off：两个方向都由关联函数计算) |
| `--qc-out` |  |  | 质控报告前缀（生成 .qc.json 和 .qc.html） |

<a id="cmd-spectrum"></a>

### `spectrum`

由 freq fchk 计算振动分辨的吸收、荧光与磷光光谱 (TVCF、Duschinsky、可选 Herzberg–Teller)：峰位、FWHM、Stokes 位移以及与实验光谱比较

用法: `mobility_tool spectrum [-h] --s0 S0 --s1 S1 [--t1 T1] [--e-s1 E_S1] [--e-t1 E_T1] [--fosc FOSC] [--e-vert E_VERT] [--mu MU] [--mu-debye] [--ht-dipole HT_DIPOLE] [--temps TEMPS] [--broaden BROADEN] [--damping-fs DAMPING_FS] [--floor-cm FLOOR_CM] [--exp-abs EXP_ABS] [--exp-fl EXP_FL] [--exp-phos EXP_PHOS] [--qm-atoms QM_ATOMS] [--freeze-below FREEZE_BELOW] [--curvilinear] [--duschinsky {full,none}] [--env-cage ENV_CAGE] [--env-modes ENV_MODES] [--env-below ENV_BELOW] [--shift] [--unit {nm,eV}] [--out OUT]`

| 选项 | 默认值 | 可选值 | 说明 |
|---|---|---|---|
| `--s0` (必填) |  |  | S0 的 freq fchk |
| `--s1` (必填) |  |  | S1 的 freq fchk |
| `--t1` |  |  | T1 的 freq fchk → phosphorescence |
| `--e-s1` |  |  | 绝热 S1 能量 / eV (默认取自 fchk 文件) |
| `--e-t1` |  |  | T1 绝热能量 / eV (默认取自 fchk) |
| `--fosc` |  |  | 振子强度 (仅在使用 --ht-dipole 时需要) |
| `--e-vert` |  |  | vertical energy / eV belonging to --fosc |
| `--mu` |  |  | 代替 --fosc：\|μ(S1→S0)\| / 原子单位 |
| `--mu-debye` |  |  | --mu is in debye |
| `--ht-dipole` |  |  | 沿 S1 简正模的 dμ/dQ (ht-read 的表格) |
| `--temps` | 300 |  | 温度 / K，如 100,150,200,250,300 |
| `--broaden` |  |  | 额外的高斯展宽，FWHM / meV (非均匀展宽：溶剂、薄膜) |
| `--damping-fs` | 500.0 |  | 高斯阻尼时间 / fs (均匀线宽) |
| `--floor-cm` |  |  | 低于此值 (cm⁻¹) 的频率提升到此值 |
| `--exp-abs` |  |  | 实验吸收光谱 (两列：nm 或 eV，强度) |
| `--exp-fl` |  |  | 实验荧光 (PL) 光谱 |
| `--exp-phos` |  |  | 实验磷光光谱 |
| `--qm-atoms` |  |  | 团簇 (ONIOM) 的 fchk：前 N 个原子是分子 |
| `--freeze-below` |  |  | 把低于此频率 / cm⁻¹ 的模的位移设为零 |
| `--curvilinear` |  |  | 两极小点间的位移用内坐标 |
| `--duschinsky` | full | full, none | full：直线坐标 Duschinsky 旋转；none：按最大重叠配对模，不混合 (保留频率变化)。含软芳基扭转的发光分子请与 --curvilinear 一起用 none (否则谱带假性变宽) |
| `--env-cage` |  |  | 环境笼：ω_env / cm⁻¹ 按平方和加到低于 --env-below 的 S0 模上，束缚中心为 S0 极小点 (薄膜中受阻的低频模) |
| `--env-modes` |  |  | lowmode-env 给出的逐个 S0 模的环境束缚 (JSON) |
| `--env-below` | 200.0 |  | 受束缚 S0 模的频率上限 / cm⁻¹ (--env-cage) |
| `--shift` |  |  | 比较与作图前把计算谱平移到实验峰位 |
| `--unit` | nm | nm, eV | 图的横坐标 |
| `--out` |  |  | 输出文件前缀 (<前缀>_<T>K.csv / .png、_summary.json) |

<a id="cmd-ht-gen"></a>

### `ht-gen`

沿简正模位移的 Gaussian 输入，用于跃迁偶极或 SOC 的 Herzberg–Teller 导数

用法: `mobility_tool ht-gen [-h] --fchk FCHK [--kind {soc,dipole}] [--modes MODES] [--top TOP] [--step STEP] [--fmin FMIN] [--fmax FMAX] [--temp TEMP] [--route ROUTE] [--nproc NPROC] [--mem MEM] [--charge CHARGE] [--mult MULT] --out OUT [--program {gaussian,orca}] [--overlap] [--nroots NROOTS]`

| 选项 | 默认值 | 可选值 | 说明 |
|---|---|---|---|
| `--fchk` (必填) |  |  | 初态的 freq fchk (发射与 ISC 用 S1) |
| `--kind` | soc | soc, dipole | soc：SOC 的导数 (配合外部程序)；dipole：跃迁偶极的导数 |
| `--modes` | auto |  | auto、all 或模的编号 (从 1 开始，频率递增)，如 1-20,35 |
| `--top` | 40 |  | auto：选取的模数 (soc：共轭核平面外位移 × 热振幅最大者；dipole：频率最低者) |
| `--step` |  |  | 各模的无量纲位移 (默认 dipole 为 1，soc 为 0.5) |
| `--fmin` |  |  | 只取高于此频率的模 / cm⁻¹ |
| `--fmax` |  |  | 只取低于此频率的模 / cm⁻¹ |
| `--temp` | 300.0 |  | 热振幅的温度 / K |
| `--route` |  |  | Gaussian route line (default: TD-B3LYP-D3(BJ)/6-31G(d), nosymm; soc: 50-50 with 6d 10f gfinput for 外部程序) |
| `--nproc` | 16 |  | 每个高斯任务的核数 (%nprocshared) |
| `--mem` | 48GB |  | 每个高斯任务的内存 (%mem)，如 16GB |
| `--charge` |  |  | 分子电荷 (默认 0) |
| `--mult` | 1 |  | 中性分子的自旋多重度 (默认 1) |
| `--out` (必填) |  |  | 输入文件的文件夹 |
| `--program` | gaussian | gaussian, orca | 位移作业的程序 (orca：TDA + DOSOC，--kind soc) |
| `--overlap` |  |  | 同时保留态重叠相位所需的文件 (Gaussian：更多组态系数与 fchk；ORCA：打印到 1e-4 的振幅与 Molden 文件) → ht-read --overlap |
| `--nroots` | 10 |  | ORCA：每种多重度的根数 |

<a id="cmd-ht-read"></a>

### `ht-read`

由 ht-gen 完成的作业求 Herzberg–Teller 导数 → tadf / tvcf / spectrum 用的表格

用法: `mobility_tool ht-read [-h] [--state STATE] [--pair PAIR] [--temp TEMP] [--out OUT] [--overlap] [--overlap-method {wf,tden}] dir`

| 选项 | 默认值 | 可选值 | 说明 |
|---|---|---|---|
| `dir` (必填) |  |  | ht-gen 写出的文件夹 (含 manifest.json) |
| `--state` | 1 |  | dipole：跃迁偶极对应的激发态 |
| `--pair` | S1,T1 |  | soc：单重态与三重态，如 S1,T1 或 S1,T2 |
| `--temp` | 300.0 |  | 温度 / K |
| `--out` |  |  | 写出的表格 (默认 <文件夹>/ht_<kind>.csv) |
| `--overlap` |  |  | 由与参考作业的波函数重叠确定 T1–T2 振动耦合的符号 (ht-gen --overlap 的作业) → 符号确定的自旋–振动耦合表 |
| `--overlap-method` | wf | wf, tden | --overlap 使用的态重叠方法 |

<a id="cmd-hl-gen"></a>

### `hl-gen`

在一个结构上计算 STEOM-DLPNO-CCSD 单重态与三重态激发能的 ORCA 输入 (用于 hl-energies 的混合精度方案)

用法: `mobility_tool hl-gen [-h] --geom GEOM [--method {steom,bt-steom}] [--nroots NROOTS] [--nproc NPROC] [--maxcore MAXCORE] [--charge CHARGE] [--mult MULT] [--solvent SOLVENT] --out OUT`

| 选项 | 默认值 | 可选值 | 说明 |
|---|---|---|---|
| `--geom` (必填) |  |  | 结构所在的 fchk、xyz、gjf 或 pdb 文件 (通常为 S0、S1 或 T1) |
| `--method` | steom | steom, bt-steom | 方法 (泛函) |
| `--nroots` | 5 |  | 每种多重度的激发态数 |
| `--nproc` | 16 |  | 每个高斯任务的核数 (%nprocshared) |
| `--maxcore` | 4000 |  | 每核内存 / MB |
| `--charge` |  |  | 分子电荷 (默认 0) |
| `--mult` | 1 |  | 中性分子的自旋多重度 (默认 1) |
| `--solvent` |  |  | 隐式溶剂 (ORCA CPCM)，如 toluene |
| `--out` (必填) |  |  | 写出的 ORCA 输入文件 |

<a id="cmd-hl-energies"></a>

### `hl-energies`

S1、T1、T2、T3 绝热能量：DFT 绝热能量加上同一结构上高精度与 DFT 垂直能量之差

用法: `mobility_tool hl-energies [-h] --dft-vert DFT_VERT --hl-vert HL_VERT [--s0 S0] [--s1 S1] [--t1 T1] [--e-s1 E_S1] [--e-t1 E_T1] [--n-triplets N_TRIPLETS] [--out OUT]`

| 选项 | 默认值 | 可选值 | 说明 |
|---|---|---|---|
| `--dft-vert` (必填) |  |  | DFT 垂直激发能 (Gaussian TD 50-50 输出或表格) |
| `--hl-vert` (必填) |  |  | 同一结构上的高精度垂直激发能 (ORCA STEOM / TDDFT 输出，或表格 'S1 2.84'，如 SCS-CC2) |
| `--s0` |  |  | S0 的 freq fchk (for the DFT adiabatic energies) |
| `--s1` |  |  | S1 的 freq fchk |
| `--t1` |  |  | T1 的 freq fchk |
| `--e-s1` |  |  | DFT 的 S1 绝热能量 / eV (代替 fchk) |
| `--e-t1` |  |  | DFT 的 T1 绝热能量 / eV (代替 fchk) |
| `--n-triplets` | 3 |  | 输出的三重态数 (T1 … Tn) |
| `--out` | energies.json |  | 输出文件 |

<a id="cmd-aggregate"></a>

### `aggregate`

晶体的振动分辨激子光谱 (Holstein 模型，单粒子近似)：Davydov 劈裂、H/J 特征、0–0/0–1 比、FWHM、稀释与无序

用法: `mobility_tool aggregate [-h] --cif CIF [--cutoff CUTOFF] [--charges CHARGES] [--active ACTIVE] [--mu MU] [--screening SCREENING] [--n-refr N_REFR] [--s0 S0] [--s1 S1] [--cut-cm CUT_CM] [--omega OMEGA] [--hr HR] [--e00 E00] [--sigma SIGMA] [--vmax VMAX] [--supercell SUPERCELL] [--r-max R_MAX] [--conc CONC] [--sigma-static SIGMA_STATIC] [--realizations REALIZATIONS] [--md-ps MD_PS] [--md-equil MD_EQUIL] [--temp TEMP] [--seed SEED] [--out OUT]`

| 选项 | 默认值 | 可选值 | 说明 |
|---|---|---|---|
| `--cif` (必填) |  |  | 晶体结构 (CIF) |
| `--cutoff` | 4.0 |  | 二聚体的接触距离 / Å |
| `--charges` | indo |  | 'indo' 或含跃迁电荷的 Gaussian 输出 (同 exciton) |
| `--active` | 12 |  | INDO/S–CIS 活性空间 (占据与空轨道数) |
| `--mu` |  |  | 把跃迁电荷缩放到此跃迁偶极 / D |
| `--screening` |  |  | 库仑耦合的屏蔽因子 |
| `--n-refr` |  |  | 折射率；未给 --screening 时屏蔽 = 1/n² |
| `--s0` |  |  | S0 的 freq fchk (effective mode, S and E00 from S0/S1) |
| `--s1` |  |  | S1 的 freq fchk |
| `--cut-cm` | 800.0 |  | 高于此频率的模组成有效振动模 |
| `--omega` | 170.0 |  | 没有 fchk 时：有效振动模 / meV |
| `--hr` | 1.0 |  | 没有 fchk 时：有效振动模的黄昆因子 |
| `--e00` |  |  | 单体的 0–0 能量 / eV (默认取自 fchk) |
| `--sigma` |  |  | 每条谱线的高斯宽度 / meV (默认由低频模给出) |
| `--vmax` | 4 |  | 有效振动模的振动量子数 |
| `--supercell` | 4,4,2 |  | 激子哈密顿量的周期性超胞 |
| `--r-max` | 25.0 |  | 耦合的范围 / Å |
| `--conc` | 1 |  | 被占据格点的比例 (发光分子浓度)，如 1,0.3,0.05 |
| `--sigma-static` |  |  | static site-energy disorder σ / meV |
| `--realizations` | 10 |  | disorder / dilution realizations |
| `--md-ps` |  |  | 刚体 MD 计算耦合的动态无序 / ps |
| `--md-equil` | 3.0 |  | MD equilibration / ps |
| `--temp` | 300.0 |  | 温度 / K |
| `--seed` | 1 |  | 随机构型的随机数种子 |
| `--out` |  |  | JSON (and PNG) to write |

<a id="cmd-oniom-gen"></a>

### `oniom-gen`

由 CIF 建 ONIOM (QM:UFF) 团簇：晶体环境中的分子，用于 S0/S1/T1 优化与频率 (配合 --qm-atoms 得到固态中的速率与光谱)

用法: `mobility_tool oniom-gen [-h] --cif CIF [--radius RADIUS] [--charges CHARGES] [--level LEVEL] [--nproc NPROC] [--mem MEM] --out OUT`

| 选项 | 默认值 | 可选值 | 说明 |
|---|---|---|---|
| `--cif` (必填) |  |  | 晶体结构 (CIF) |
| `--radius` | 5.0 |  | 环境：任一原子与中心分子距离小于此值的分子 / Å |
| `--charges` |  |  | 单体的原子电荷，按晶体中分子的原子顺序 (外部程序 .chg 或每行一个数) → 静电嵌入 |
| `--level` | b3lyp/6-31g(d) |  | 高层 (QM) 的方法/基组 |
| `--nproc` | 16 |  | 每个高斯任务的核数 (%nprocshared) |
| `--mem` | 48GB |  | 每个高斯任务的内存 (%mem)，如 16GB |
| `--out` (必填) |  |  | 输入文件的文件夹 |

<a id="cmd-modes"></a>

### `modes`

单个跃迁的逐模诊断：各模 λ、大振幅低频模、Duschinsky 纯度、逐一去掉模的速率、笛卡尔与内坐标 λ 比较

用法: `mobility_tool modes [-h] --initial INITIAL --final FINAL [--nac NAC] [--de DE] [--temp TEMP] [--top TOP] [--low-cm LOW_CM] [--floor-cm FLOOR_CM] [--damping-fs DAMPING_FS] [--curvilinear] [--duschinsky {full,none}] [--out OUT]`

| 选项 | 默认值 | 可选值 | 说明 |
|---|---|---|---|
| `--initial` (必填) |  |  | 初态的 freq fchk |
| `--final` (必填) |  |  | 末态的 freq fchk |
| `--nac` |  |  | 非绝热耦合 (同 tadf --nac) → 计算 k_IC 而不是 FC 速率 |
| `--de` |  |  | 绝热能隙 / eV (默认取自 fchk) |
| `--temp` | 300.0 |  | 温度 / K |
| `--top` | 8 |  | 逐一去掉模时考察的候选模数 |
| `--low-cm` | 400.0 |  | 候选模的低频范围 / cm⁻¹ |
| `--floor-cm` |  |  | 低于此值 (cm⁻¹) 的频率提升到此值 |
| `--damping-fs` | 500.0 |  | 高斯阻尼时间 / fs |
| `--curvilinear` |  |  | 内坐标中的位移 |
| `--duschinsky` | full | full, none | full：直线坐标 Duschinsky 旋转；none：按最大重叠配对模，不混合 |
| `--out` |  |  | CSV of the per-mode table |

<a id="cmd-optoel"></a>

### `optoel`

一次计算同一晶体的电荷输运与光物理：空穴/电子迁移率、激子耦合与聚集体发射、TADF 速率与发射 FWHM

用法: `mobility_tool optoel [-h] --cif CIF --s0 S0 --s1 S1 --t1 T1 [--cation CATION] [--anion ANION] [--lam-h LAM_H] [--lam-e LAM_E] [--fosc FOSC] [--soc SOC] [--soc-file SOC_FILE] [--nac NAC] [--e-t2 E_T2] [--energies ENERGIES] [--j-scale J_SCALE] [--cutoff CUTOFF] [--temp TEMP] [--no-exciton] [--out OUT]`

| 选项 | 默认值 | 可选值 | 说明 |
|---|---|---|---|
| `--cif` (必填) |  |  | 晶体结构 (CIF) |
| `--s0` (必填) |  |  | S0 的 freq fchk |
| `--s1` (必填) |  |  | S1 的 freq fchk |
| `--t1` (必填) |  |  | T1 的 freq fchk |
| `--cation` |  |  | 阳离子的 freq fchk → λ_h |
| `--anion` |  |  | 阴离子的 freq fchk → λ_e |
| `--lam-h` |  |  | λ_h / eV instead of --cation |
| `--lam-e` |  |  | λ_e / eV instead of --anion |
| `--fosc` |  |  | S1 → S0 振子强度 |
| `--soc` |  |  | S1–T1 SOC / cm⁻¹ |
| `--soc-file` |  |  | SOC from 外部程序 / ORCA / table (as tadf) |
| `--nac` |  |  | S1–S0 NAC (as tadf) |
| `--e-t2` |  |  | adiabatic T2 energy / eV (with --soc-file) |
| `--energies` |  |  | hl-energies 给出的绝热能量 (JSON) |
| `--j-scale` | 1.0 |  | factor on EHT 的 couplings (e.g. from a DFT calibration) |
| `--cutoff` | 4.0 |  | 近邻判据：最短原子间距 / Å (默认 4.0) |
| `--temp` | 300.0 |  | 温度 / K |
| `--no-exciton` |  |  | 跳过激子耦合与聚集体光谱 |
| `--out` |  |  | 包含全部结果的 JSON |

<a id="cmd-hopping"></a>

### `hopping`

动态耦合无序下的跳跃迁移率：用 ceds mc / md / traj 的 <V²> = <V>² + σ_V² 计算速率 (Marcus、MLJ 或 FGR)，晶体图上的零场张量，静态与动态对比，可选 KMC 检验

用法: `mobility_tool hopping [-h] --cif CIF --stats STATS [--lam LAM] [--lam-h LAM_H] [--lam-e LAM_E] [--model {marcus,mlj,fgr}] [--hw HW] [--f-classical F_CLASSICAL] [--lam-out LAM_OUT] [--modes MODES [MODES ...]] [--classical-below CLASSICAL_BELOW] [--temps TEMPS] [--carrier {hole,electron,both}] [--cutoff CUTOFF] [--kmc] [--out OUT]`

| 选项 | 默认值 | 可选值 | 说明 |
|---|---|---|---|
| `--cif` (必填) |  |  | 晶体结构 (CIF) |
| `--stats` (必填) |  |  | ceds mc / md / traj 的结果 csv (各组、各温度的 <V>、σ_V)，或表格：group、hole、electron、sigma_hole、sigma_electron (meV) |
| `--lam` |  |  | 重组能 / eV (两种载流子) |
| `--lam-h` |  |  | 空穴的 λ / eV |
| `--lam-e` |  |  | 电子的 λ / eV |
| `--model` | marcus | marcus, mlj, fgr | 速率公式 |
| `--hw` | 0.17 |  | MLJ 有效模式 / eV |
| `--f-classical` | 0.3 |  | MLJ：低频模式占 λ 的比例，按经典处理 (默认 0.3) |
| `--lam-out` |  |  | 经典 (外层) λ / eV，加到 λ 上 |
| `--modes` |  |  | FGR：reorg-decomp 写出的模式文件 (<前缀>_neutral_modes.csv、<前缀>_ion_modes.csv) |
| `--classical-below` |  |  | FGR：低于此频率 (cm⁻¹) 的模式按经典处理 |
| `--temps` |  |  | 温度 / K (默认取 --stats 中的温度；普通表格为 300) |
| `--carrier` | both | hole, electron, both | 载流子 |
| `--cutoff` | 4.0 |  | 近邻判据：最短原子间距 / Å (与 ceds 相同) |
| `--kmc` |  |  | 用 KMC 独立检验张量 |
| `--out` |  |  | 各温度、各载流子的 μ_static、μ_dynamic (csv) |

<a id="cmd-cif-clean"></a>

### `cif-clean`

溶剂化晶体：把晶胞分为主体与溶剂分子，报告 SQUEEZE / 溶剂掩蔽的空腔 (每个主体分子的溶剂数)、主体晶格的溶剂可及空隙，写出去溶剂的 P1 CIF

用法: `mobility_tool cif-clean [-h] [--out OUT] [--probe PROBE] [--json JSON] cif`

| 选项 | 默认值 | 可选值 | 说明 |
|---|---|---|---|
| `cif` (必填) |  |  | 晶体结构 (CIF) |
| `--out` |  |  | 去溶剂的 CIF (P1，只含主体分子) |
| `--probe` | 1.2 |  | 计算空隙的探针半径 / Å (默认 1.2，同 PLATON) |
| `--json` |  |  | 报告 (JSON) |

<a id="cmd-md-setup"></a>

### `md-setup`

由 CIF 与外部程序的 itp/top 建立 GROMACS 晶体 MD：按成键图匹配原子顺序、超胞、三斜盒子、topol.top、各温度的 EM/NVT/NPT/产出 mdp、run_md.bat / run_md.sh；轨迹供 ceds traj 使用

用法: `mobility_tool md-setup [-h] --cif CIF --itp ITP [ITP ...] [--outdir OUTDIR] [--name NAME] [--supercell SUPERCELL] [--rc RC] [--temps TEMPS] [--nvt-ps NVT_PS] [--npt-ps NPT_PS] [--prod-ps PROD_PS] [--out-fs OUT_FS] [--keep-solvent]`

| 选项 | 默认值 | 可选值 | 说明 |
|---|---|---|---|
| `--cif` (必填) |  |  | 晶体结构 (CIF) |
| `--itp` (必填) |  |  | 分子的外部程序 .itp / .top (使用 --keep-solvent 时还要溶剂的) |
| `--outdir` | md |  | 输出目录 |
| `--name` |  |  | 体系名称 (默认取 CIF 文件名) |
| `--supercell` |  |  | na,nb,nc (默认：盒子各方向宽度 ≥ 2 (r_c + 0.15 nm)) |
| `--rc` | 1.2 |  | 截断半径 / nm |
| `--temps` | 300 |  | 温度 / K，如 100,150,200,250,300 |
| `--nvt-ps` | 20 |  | NVT 平衡 / ps |
| `--npt-ps` | 200 |  | NPT 晶格平衡 / ps |
| `--prod-ps` | 50 |  | 产出段 / ps (每 --out-fs 存一帧) |
| `--out-fs` | 5 |  | 产出段的存帧间隔 / fs |
| `--keep-solvent` |  |  | 保留显式溶剂分子 (需要其 itp) |

<a id="cmd-batch2-gen"></a>

### `batch2-gen`

由第一批生成第二批 Gaussian / ORCA 作业 (每个分子文件夹)：S1、T1 极小点的外部程序 TD 计算、四点法单点、极化率、ORCA S1–S0 NACME；run_外部程序.bat

用法: `mobility_tool batch2-gen [-h] [--molecules MOLECULES [MOLECULES ...]] [--nstates NSTATES] [--overwrite] [--only ONLY] root`

| 选项 | 默认值 | 可选值 | 说明 |
|---|---|---|---|
| `root` (必填) |  |  | 第一批的文件夹 (每个分子一个子文件夹，含 NAME_01_S0_optfreq.gjf 等) |
| `--molecules` |  |  | 只处理这些分子文件夹 |
| `--nstates` | 10 |  | SOC 作业的 TD 激发态数 |
| `--overwrite` |  |  | 覆盖已有的第二批输入 |
| `--only` |  |  | 只生成这些作业，如 06,07,13 (SOC 与 NAC) |

<a id="cmd-lowmode-env"></a>

### `lowmode-env`

由 MD 得到环境中的低频模：分子在薄膜中 (及自由分子参考轨迹中) 的 S0 简正坐标方差 → 供 tadf / spectrum 使用的变硬的受束缚模 (--env-modes)

用法: `mobility_tool lowmode-env [-h] --s0 S0 --traj TRAJ [TRAJ ...] [--res RES] [--ref [REF ...]] [--ref-res REF_RES] [--frames FRAMES] [--temp TEMP] [--below BELOW] [--out OUT]`

| 选项 | 默认值 | 可选值 | 说明 |
|---|---|---|---|
| `--s0` (必填) |  |  | S0 的 freq fchk (轨迹的原子顺序与之相同) |
| `--traj` (必填) |  |  | 分子在环境中的 MD：.gro (残基 --res 的全部分子) 或多帧 .xyz |
| `--res` |  |  | .gro 文件中该分子的残基名 |
| `--ref` |  |  | 同一力场下自由分子的参考 MD (气相或稀溶液)：抵消力场误差 |
| `--ref-res` |  |  | 参考 .gro 中的残基名 (默认 --res) |
| `--frames` |  |  | 每个文件取最后 N 帧 (0 = 全部) |
| `--temp` | 300.0 |  | MD 的温度 / K |
| `--below` | 200.0 |  | 低于此频率 / cm⁻¹ 的 S0 模受环境束缚 |
| `--out` |  |  | JSON for --env-modes (default lowmode_env.json) |

<a id="cmd-risc-rank"></a>

### `risc-rank`

计算的能级与 S1–Tn 自旋–轨道耦合能否给出一个系列实测 k_RISC 的正确排序？每个三重态通道用 Marcus 速率 (三重态预平衡)，扫描 λ，与实验及简单描述符比较 Spearman ρ

用法: `mobility_tool risc-rank [-h] [--mol ITEM [ITEM ...]] [--k-exp [K_EXP ...]] [--dest-exp [DEST_EXP ...]] [--ref [REF ...]] [--lam LAM [LAM ...]] [--triplets TRIPLETS] [--set [SET ...]] [--temperature TEMPERATURE] [--methods METHODS] [--soc [SOC ...]] [--series SERIES] [--exclude [EXCLUDE ...]] [--shift EV [EV ...]] [--noise NOISE] [--figure] [--out OUT]`

| 选项 | 默认值 | 可选值 | 说明 |
|---|---|---|---|
| `--mol` |  |  | 名称 能级文件 [SOC 文件]：能级取自 Gaussian TD(50-50) / ORCA TDDFT / STEOM 输出或表格 ('S1 2.90')；SOC 取自 ORCA (DOSOC)、外部程序或表格 ('S1, T2, 1.50')；每个分子写一次 |
| `--k-exp` |  |  | 实测 k_RISC / s⁻¹，名称=数值 |
| `--dest-exp` |  |  | 实测 ΔE_ST / eV，名称=数值：作为又一个描述符排序 (实测能隙本身能否给出 k_RISC 的顺序？) |
| `--ref` |  |  | 文献的参考能级与 SOC，名称=表格文件；作为第二组排序，并为没有给 SOC 的分子提供 SOC |
| `--lam` | [0.05, 0.1, 0.2] |  | 扫描的 S1 ↔ Tn 转换重组能 / eV |
| `--triplets` | 3 |  | 考虑的三重态数目 |
| `--set` |  |  | 对计算组设假设值：名称:T2=3.12 (能级 / eV) 或 名称:SOC_T2=0.6 (cm⁻¹)，例如把 T2 放到 77 K 磷光指示的位置 |
| `--temperature` | 300.0 |  | 温度 / K |
| `--methods` |  |  | dh-energies --methods 写出的 JSON，代替 --mol：每种泛函各排一次序，三重态按性质追踪，SOC 按组态重叠对应 |
| `--soc` |  |  | 与 --methods 合用：SOC 输出 名称=文件 (默认取表中 soc 列) |
| `--series` |  |  | 与 --methods 合用：只取这个系列的分子 (series 列) |
| `--exclude` |  |  | 显示但不计入 ρ 的分子，名称=原因 |
| `--shift` |  |  | 把所有分子的 E(S1) 从 MIN 到 MAX 逐步平移 (默认 0 0.3 0.05)，看 ρ 如何变化 |
| `--noise` |  |  | E(S1) 的随机误差 / eV，各分子相互独立：给出 ρ 的分布 (Monte Carlo) |
| `--figure` |  |  | 画图：ρ 随平移的变化、实测 k_RISC 对 ΔE_ST、T1、T2、T3 通道占比 |
| `--out` |  |  | 输出文件前缀 (默认 risc_rank) |

<a id="cmd-emitter-report"></a>

### `emitter-report`

单个发光分子从其作业文件夹到汇总：用找到的最佳能级 (STEOM 校正，否则实验 S1/T1，否则 TD-DFT) 运行 tadf (速率、多态动力学、不确定度) 与 spectrum；SOC 取 ORCA 作业 15 或给定值，NAC 取作业 13；与实验对比的表格和图

用法: `mobility_tool emitter-report [-h] [--name NAME] [--mode {auto,steom,exp,td}] [--levels LEVELS] [--t2-gap T2_GAP] [--soc SOC] [--fosc FOSC] [--e-vert E_VERT] [--exp EXP] [--temps TEMPS] [--unc-gap UNC_GAP] [--unc-soc UNC_SOC] [--unc-tn UNC_TN] [--unc-samples UNC_SAMPLES] [--broaden BROADEN] [--exp-temp EXP_TEMP] [--disorder DISORDER] [--disorder-res DISORDER_RES] [--t2-shift {none,t1,s1}] [--env-cage ENV_CAGE] [--env-modes ENV_MODES] [--env-below ENV_BELOW] [--out OUT] [--vib-model {full,mr}] folder`

| 选项 | 默认值 | 可选值 | 说明 |
|---|---|---|---|
| `folder` (必填) |  |  | 分子 folder (NAME_01_S0_optfreq.fchk …) |
| `--name` |  |  | 分子名 (默认取文件夹名) |
| `--mode` | auto | auto, steom, exp, td | 能级来源 (auto：STEOM 已完成则用 STEOM，否则 --levels，否则 TD-DFT) |
| `--levels` |  |  | 实验绝热能级 / eV，如 S1=2.67,T1=2.51 (T2=… 可选) |
| `--t2-gap` |  |  | 与 --levels 配合的 T2 − S1 / eV (默认取作业 06 的垂直 TD 能量) |
| `--soc` |  |  | SOC / cm⁻¹ when ORCA job 15 is not finished, e.g. S1T1=0.27,S1T2=1.7 |
| `--fosc` |  |  | S1 → S0 振子强度 (default: STEOM, else TD) |
| `--e-vert` |  |  | vertical energy / eV belonging to --fosc |
| `--exp` |  |  | 实验值或文件：k_r、k_ISC、k_RISC (s⁻¹)、tau_p_ns、tau_d_us、PLQY、peak_nm、fwhm_nm、fwhm_meV，如 k_r=5.5e7,k_RISC=1.1e5 |
| `--temps` | 300 |  | 温度 / K (报告取 300 K) |
| `--unc-gap` |  |  | 能隙的 σ / eV (默认 STEOM 0.05、实验 0.03、TD 0.1) |
| `--unc-soc` | 0.3 |  | relative σ of the SOC (lognormal) |
| `--unc-tn` | 0.05 |  | σ of Tn − T1 / eV |
| `--unc-samples` | 200 |  | Monte Carlo samples |
| `--broaden` |  |  | 光谱额外的高斯展宽，FWHM / meV |
| `--exp-temp` |  |  | variable-temperature data (as tadf --exp-temp) |
| `--disorder` |  |  | 薄膜中的静态无序 (同 tadf --disorder)：film-sites JSON、表格或 sigma:…；速率改取系综瞬态，光谱加上非均匀展宽 |
| `--disorder-res` |  |  | film-sites JSON 中发光分子的残基名 |
| `--t2-shift` | none | none, t1, s1 | 使用 film-sites 时 T2 的位移 |
| `--env-cage` |  |  | environment cage ω_env / cm⁻¹ on the low S0 modes (as tadf --env-cage) |
| `--env-modes` |  |  | lowmode-env 给出的逐个 S0 模的环境束缚 (JSON) |
| `--env-below` | 200.0 |  | 受束缚 S0 模的频率上限 / cm⁻¹ (--env-cage) |
| `--out` |  |  | 报告文件名前缀 (默认 <文件夹>/<分子名>_report) |
| `--vib-model` | full | full, mr | full：笛卡尔位移与直线坐标 Duschinsky 旋转；mr：内坐标位移、无 Duschinsky 旋转 (含软芳基扭转的发光分子推荐) |

<a id="cmd-status"></a>

### `status`

文件夹中全部 Gaussian / ORCA 作业的状态：完成、有虚频、出错 (附原因)、运行中、中断、未开始；缺少的 fchk；下一步；合并另一台计算机的输出

用法: `mobility_tool status [-h] [--merge-from MERGE_FROM] [--dry-run] [--running-min RUNNING_MIN] [--csv CSV] root`

| 选项 | 默认值 | 可选值 | 说明 |
|---|---|---|---|
| `root` (必填) |  |  | 作业文件夹 (batch 结构，每个分子一个子文件夹；或直接放输入文件的文件夹) |
| `--merge-from` |  |  | 另一台计算机上的作业文件夹副本：先把比本地更完整的已完成输出 (连同 fchk) 复制过来 |
| `--dry-run` |  |  | 与 --merge-from 配合：只列出将复制的文件 |
| `--running-min` | 30.0 |  | 未完成的输出在这么多分钟内有更新即视为运行中 |
| `--csv` |  |  | table file (default <root>/job_status.csv) |

<a id="cmd-site-charges-gen"></a>

### `site-charges-gen`

Gaussian 输入 17–21：S0 极小点上 S0、S1、T1 (弛豫密度)、阳离子、阴离子的 CHELPG 电荷，供 film-sites 计算位点能

用法: `mobility_tool site-charges-gen [-h] [--molecules MOLECULES [MOLECULES ...]] [--overwrite] root`

| 选项 | 默认值 | 可选值 | 说明 |
|---|---|---|---|
| `root` (必填) |  |  | 各分子文件夹所在目录 (batch1-gen 结构) |
| `--molecules` |  |  | 只处理这些分子文件夹 |
| `--overwrite` |  |  | 覆盖已有的 17–21 输入 |

<a id="cmd-film-sites"></a>

### `film-sites`

掺杂薄膜 (MD .gro)：每个分子在其环境中的能量 (电荷 + Thole 诱导)：S1、T1、阳离子、阴离子；能量无序 σ、固态能级、发光分子的陷阱深度、发射的非均匀展宽

用法: `mobility_tool film-sites [-h] --gro GRO [GRO ...] --species SPECIES [SPECIES ...] [--multipoles [RES=FILE ...]] [--ion-multipoles [RES:STATE=FILE ...]] --guest GUEST [--sample-hosts SAMPLE_HOSTS] [--frames FRAMES] [--radius RADIUS] [--r-dd R_DD] [--r-pol R_POL] [--gas [GAS ...]] [--spectrum SPECTRUM] [--quiet] [--out OUT]`

| 选项 | 默认值 | 可选值 | 说明 |
|---|---|---|---|
| `--gro` (必填) |  |  | 薄膜结构，如 film-run 的帧 |
| `--species` (必填) |  |  | 残基名=分子文件夹 (batch 结构：01 几何、17–21 电荷、12 极化率) 或 残基名=结构文件 |
| `--multipoles` |  |  | 按残基给出中性分子的分布多极 (multipole punch，例如 TMBT=tmbt.punch)：电荷、偶极与四极用于永久电场；或给出 MD 的 itp (RES=mol.itp)：用其力场电荷替换中性电荷 |
| `--ion-multipoles` |  |  | 离子的分布多极 (例如 TAPC:cation=TAPC_cation.punch)：离子的电荷变化以及偶极、四极变化在永久电场中的能量；需要同时给出中性分子的 --multipoles (同一电荷模型) |
| `--guest` (必填) |  |  | 发光分子的残基名 |
| `--sample-hosts` | 10 |  | 每帧抽取的主体分子数 |
| `--frames` |  |  | 每个 .gro 取最后 N 帧 (0 = 全部) |
| `--radius` | 20.0 |  | 团簇半径 / Å |
| `--r-dd` |  |  | 偶极–偶极截断 / Å (稀疏求解，10 Å 时快约 10 倍；0 = 稠密求解，绝对能级精确) |
| `--r-pol` |  |  | 自洽区半径 / Å (0 = 整个团簇) |
| `--gas` |  |  | 气相数值，如 GST:IP=6.0,EA=0.3,S1=2.70,T1=2.61 |
| `--spectrum` |  |  | 要展宽的发光分子计算光谱 (spectrum CSV) |
| `--quiet` |  |  | 减少输出 |
| `--out` |  |  | JSON 与 PNG 文件名前缀 (默认 film_sites) |

<a id="cmd-dma"></a>

### `dma`

Gaussian fchk 的分布多极分析 (Stone 的外部程序 2.3 算法，已与其参考输出核对)：原子上的电荷、偶极、四极……，写成 multipole punch 文件，供 site-disorder / film-sites / polar --multipoles 使用

用法: `mobility_tool dma [-h] [--out OUT] [--limit LIMIT] [--limit-h LIMIT_H] [--radius RADIUS] [--radius-h RADIUS_H] [--switch SWITCH] [--density DENSITY] [--jobs JOBS] fchk`

| 选项 | 默认值 | 可选值 | 说明 |
|---|---|---|---|
| `fchk` (必填) |  |  | 中性分子的格式化 checkpoint (formchk)，例如 NAME_01_S0_optfreq.fchk |
| `--out` |  |  | punch 文件 (默认：fchk 文件名改为 .punch) |
| `--limit` | 4 |  | 重原子上的最高秩 (外部程序 Limit) |
| `--limit-h` | 1 |  | 氢原子上的最高秩；更高的秩移到最近的重原子 (外部程序 Limit 1 H) |
| `--radius` | 0.65 |  | 位点 radius / Å of the 重原子 (外部程序 default) |
| `--radius-h` | 0.325 |  | 位点 radius / Å of hydrogen 原子 (外部程序 default) |
| `--switch` | 4.0 |  | 指数和大于此值的重叠密度用解析法 (原始 DMA)，其余用 Becke 划分的格点积分；0：只用原始 DMA (外部程序 Switch) |
| `--density` | SCF |  | fchk 中的密度 (Total SCF Density；例如 CC、MP2) |
| `--jobs` |  |  | 格点部分的工作进程数 (0：全部核，最多 61) |

<a id="cmd-site-disorder"></a>

### `site-disorder`

薄膜能量无序 (MD .gro)：用电荷 + Thole 诱导计算每个分子的位点能，σ 分为静态与动态部分，空间相关 C(r)，近邻能量差的宽度；输出各位点 CSV 供 KMC 使用

用法: `mobility_tool site-disorder [-h] --gro GRO [GRO ...] --species SPECIES [SPECIES ...] [--multipoles [RES=FILE ...]] [--ion-multipoles [RES:STATE=FILE ...]] [--res [RES ...]] [--states {cation,anion,S1,T1} [{cation,anion,S1,T1} ...]] [--mode {full,static}] [--max-sites MAX_SITES] [--geometry {auto,md,qm}] [--r-dd R_DD] [--r-pol R_POL] [--z-period Z_PERIOD] [--trim-z TRIM_Z] [--frames FRAMES] [--radius RADIUS] [--jobs JOBS] [--r-max R_MAX] [--dr DR] [--r-nn R_NN] [--static-corr] [--reference REFERENCE] [--temperature TEMPERATURE] [--gas [GAS ...]] [--onset-k ONSET_K] [--quiet] [--out OUT]`

| 选项 | 默认值 | 可选值 | 说明 |
|---|---|---|---|
| `--gro` (必填) |  |  | 薄膜结构；多帧时给出 σ_static/σ_dyn |
| `--species` (必填) |  |  | 与 film-sites 相同 |
| `--multipoles` |  |  | 按残基给出中性分子的分布多极 (multipole punch，例如 TMBT=tmbt.punch)：电荷、偶极与四极用于永久电场；或给出 MD 的 itp (RES=mol.itp)：用其力场电荷替换中性电荷 |
| `--ion-multipoles` |  |  | 离子的分布多极 (例如 TAPC:cation=TAPC_cation.punch)：离子的电荷变化以及偶极、四极变化在永久电场中的能量；需要同时给出中性分子的 --multipoles (同一电荷模型) |
| `--res` |  |  | 要计算的残基 (默认：全部) |
| `--states` | ['cation', 'anion'] | cation, anion, S1, T1 | 计算位点能的态 (cation = 空穴，anion = 电子) |
| `--mode` | full | full, static | full：电荷 + Thole 诱导；static：仅永久电荷 (快) |
| `--max-sites` |  |  | 每帧抽样的分子数 (0 = 全部) |
| `--geometry` | auto | auto, md, qm | auto：刚性分子用 qm，柔性分子 (与参考结构 RMSD > 0.5 Å) 用 md；md：MD 坐标；qm：把参考结构叠合到每个分子上 (λ_out 不含力场振动) |
| `--r-dd` | 10.0 |  | 稀疏求解的偶极–偶极截断 / Å (0 = 稠密精确求解；10 Å：快约 10 倍，位点能差别在约 3 meV 以内) |
| `--r-pol` |  |  | 自洽区半径 / Å；其外到 --radius 用带屏蔽的一阶诱导 (0 = 整个团簇) |
| `--z-period` | none |  | z 方向周期：none (薄片)、box (三维周期的 MD 盒子)、auto (叠层：厚度 + 平均间距) 或周期长度 (Å)；site-disorder 与 film-couplings 用同一值 |
| `--trim-z` |  |  | 去掉距膜上下表面该距离 (Å) 以内的分子 (叠层之前)；site-disorder 与 film-couplings 用同一值 |
| `--frames` |  |  | 每个 .gro 取最后 N 帧 (0 = 全部) |
| `--radius` | 20.0 |  | 团簇半径 / Å |
| `--jobs` | 1 |  | 计算进程数（所有帧的分子分给各进程，结果与 1 个进程相同）。Windows 上限 61。可用 MOBILIS_MAX_WORKERS 设更低的上限 |
| `--r-max` | 30.0 |  | C(r) 的最大距离 / Å |
| `--dr` | 1.0 |  | C(r) 的分格宽度 / Å |
| `--r-nn` |  |  | 近邻截断 / Å (0 = g(r) 的第一个极小) |
| `--static-corr` |  |  | 对帧平均能量求相关 (静态无序) |
| `--reference` |  |  | 参考结构 (.gro，取最后一帧；如能量最小化的晶体或分子相同的 0 K 薄膜)：MD 帧的位点能均值相对它的偏移 |
| `--temperature` | 300.0 |  | GDM 估计所用温度 / K |
| `--gas` |  |  | 用于固态能级的气相 IP / EA，例如 CBP:IP=7.10,EA=0.45 |
| `--onset-k` | 2.0 |  | 固态 IE / EA 起始值 = 均值 ∓ k·σ (Mondal 2021：k = 2) |
| `--quiet` |  |  | 减少输出 |
| `--out` |  |  | 输出文件前缀 (默认 site_disorder) |

<a id="cmd-site-conf"></a>

### `site-conf`

薄膜的构象能级无序：每个分子的 EHT HOMO / LUMO，少数 MD 构象的 DFT IP / EA (Gaussian 单点)，线性映射，加到 site-disorder 的位点能上

用法: `mobility_tool site-conf [-h] --gro GRO [GRO ...] --species SPECIES [SPECIES ...] [--res [RES ...]] [--frames FRAMES] [--export EXPORT] [--sample-holes] [--sampling {ranked,random,stratified}] [--exclude EXCLUDE] [--strata STRATA] [--n-conf N_CONF] [--extend-frames EXTEND_FRAMES] [--extend-molecules EXTEND_MOLECULES] [--repeat-frames REPEAT_FRAMES] [--relax] [--level LEVEL] [--nproc NPROC] [--mem MEM] [--embed EMBED] [--embed-carriers {hole,electron} [{hole,electron} ...]] [--z-period Z_PERIOD] [--calibrate CALIBRATE] [--conf-model {auto,map,gauss,combined}] [--seed SEED] [--conf-source {gas,env,relax}] [--conf-polarize] [--pol-ref {mean,species}] [--pol-radius POL_RADIUS] [--pol-inner POL_INNER] [--sampling-target SAMPLING_TARGET] [--sites SITES] [--quiet] [--out OUT]`

| 选项 | 默认值 | 可选值 | 说明 |
|---|---|---|---|
| `--gro` (必填) |  |  | 与 site-disorder 相同的 .gro |
| `--species` (必填) |  |  | as in site-disorder |
| `--res` |  |  | residues (default: all) |
| `--frames` |  |  | 每个 .gro 的最后 N 帧 (0 = 全部；与 site-disorder 相同) |
| `--export` |  |  | 把 --n-conf 个构象的 Gaussian 单点写到此文件夹 |
| `--sample-holes` |  |  | probability export：只找到 neutral/cation pairs |
| `--sampling` | ranked | ranked, random, stratified | ranked 用于校准，概率抽样用于 sampling-read |
| `--exclude` |  |  | 以前的 conformers.csv，其中的分子整体排除 |
| `--strata` | 4 |  | 分层抽样时按 HOMO 高低分成的层数 |
| `--n-conf` | 12 |  | 每个物种的分子 (或构象) 数，在 EHT HOMO 的范围内均匀选取 |
| `--extend-frames` |  |  | 与已有构象文件夹的 --export 一起用：每个分子再加这么多帧 (同样的分子，尚未用过的帧，分布在整个轨迹上)，写成新的 conf_xxx 文件夹；已算完的作业保留。--gro、--species、--frames 和 --level 要与第一次导出相同 |
| `--extend-molecules` |  |  | 与 --export 已有构象文件夹一起用：每个物种再加这么多个新分子 (选在 EHT HOMO 分布空缺最大处)，每个取 --repeat-frames 帧 |
| `--repeat-frames` | 4 |  | 每个分子取几帧 (1：单个构象)；多帧时直接由 DFT 给出静态无序 |
| `--relax` |  |  | 同时导出局部弛豫：中性分子优化、可转动键的二面角冻结在 MD 值，离子在该几何上算单点 (*_rlx 作业；去掉力场键长噪声) |
| `--level` |  |  | 单点的方法/基组 (默认 B3LYP/6-31G(d)) |
| `--nproc` | 8 |  | 单点计算的 %nprocshared |
| `--mem` | 8GB |  | 单点计算的 %mem |
| `--embed` |  |  | 另写嵌入单点：此距离 (Å，如 15) 内所有分子的中性 ESP 电荷作点电荷 |
| `--embed-carriers` | ['hole', 'electron'] | hole, electron | 嵌入任务：hole (中性 + 阳离子)、electron (中性 + 阴离子) |
| `--z-period` | none |  | none 或 box (体相玻璃)：--embed 时沿 z 取周期镜像 |
| `--calibrate` |  |  | 已完成单点的文件夹：IP / EA 对 EHT 能级拟合 |
| `--conf-model` | auto | auto, map, gauss, combined | 构象项：map (EHT → DFT 线性映射)、gauss (每个分子取静态偏移，σ 为 DFT 构象的静态 σ)、auto (映射 R² < 0.5 时用 gauss)、combined (可选：分子间映射加上映射以外的偏移，给出自举区间；建议 12 个以上分子) |
| `--seed` |  |  | --conf-model gauss 或 combined：随机数种子 |
| `--conf-source` | gas | gas, env, relax | 构象项来源：气相单点 (gas)；嵌入单点减去同一分子的 site-disorder 位移 (env：薄膜中实际起作用的构象项，需要 --embed 作业与 --sites)；或局部弛豫单点 (relax：--relax 作业) |
| `--conf-polarize` |  |  | 加入构象专属的离子电荷重新分布在可极化薄膜中的能量：每个构象用自己输出中的 Δq 代替物种平均 Δq，诱导按 site-disorder 的 Thole 模型 |
| `--pol-ref` | mean | mean, species | --conf-polarize 的参照 Δq：各构象的平均 (同一电荷模型) 或 site-disorder 的物种 Δq |
| `--pol-radius` | 20.0 |  | --conf-polarize: 团簇半径 / Å |
| `--pol-inner` | 14.0 |  | --conf-polarize：此距离 (Å) 内的分子带自洽诱导偶极，其余按一阶极化 (0 = 整个团簇，较慢) |
| `--sampling-target` | 10.0 |  | 构象 σ 的目标标准误差 (meV)：报告给出达到它需要多少个分子 |
| `--sites` |  |  | site-disorder 的 _sites.csv：写出加上构象项的 <out>_sites.csv |
| `--quiet` |  |  | 减少输出 |
| `--out` |  |  | output prefix |

<a id="cmd-film-couplings"></a>

### `film-couplings`

薄膜中全部近邻分子的转移积分 (MD .gro，主体与客体)：逐帧 EHT，按对类型的 J 分布、随距离的衰减、非对角无序 Σ、J 的动态无序 (σ_J/⟨J⟩、⟨J⟩²/⟨J²⟩)、DFT 校准；输出近邻对 CSV 供 KMC 使用

| 选项 | 默认值 | 可选值 | 说明 |
|---|---|---|---|
| `--gro` (必填) |  |  | 薄膜结构；多帧时给出动态无序 |
| `--species` (必填) |  |  | 与 film-sites 相同 |
| `--res` |  |  | 计算哪些残基之间的近邻对 (默认：全部) |
| `--frames` |  |  | 每个 .gro 取最后 N 帧 (0 = 全部) |
| `--cutoff` | 4.0 |  | 近邻判据：最短重原子间距 / Å |
| `--geometry` | auto | auto, qm, md | auto：刚性分子用 qm，柔性分子 (与参考结构 RMSD > 0.5 Å) 用 md；qm：叠合的参考结构 (只反映堆积)；md：MD 坐标 (需要 H 原子) |
| `--pi` |  |  | 改用最高占据 / 最低空 π 轨道 |
| `--orbitals` | 1 |  | 每个分子的前线轨道数：J = √(ΣJ_ij²/n²)，对 HOMO…HOMO-(n-1) (LUMO…LUMO+(n-1)) 求和；两个弱耦合生色团的分子 (TAPC) 用 2 |
| `--max-pairs` |  |  | 每帧抽样的近邻对数 (0 = 全部) |
| `--z-period` | none |  | z 方向周期：none (薄片)、box (三维周期的 MD 盒子)、auto (叠层：厚度 + 平均间距) 或周期长度 (Å)；site-disorder 与 film-couplings 用同一值 |
| `--trim-z` |  |  | 去掉距膜上下表面该距离 (Å) 以内的分子 (叠层之前)；site-disorder 与 film-couplings 用同一值 |
| `--pairs` |  |  | 读入之前运行得到的近邻对 CSV，不重新计算 |
| `--export-dimers` |  |  | 写出代表性近邻对 Gaussian 投影法输入的目录 |
| `--full-dft` |  |  | 把列出的全部 Gaussian 二聚体导出到新文件夹，并封存输入 |
| `--calib-pairs` | 20 |  | --export-dimers 写出的对数 |
| `--level` |  |  | 二聚体输入的方法/基组 (默认 B3LYP/6-31G(d)；ADF：PW91/TZP) |
| `--engine` | gaussian | gaussian, adf | --export-dimers 的参考耦合：gaussian (投影法) 或 adf (片段法) |
| `--nproc` | 8 |  | 二聚体输入的 %nprocshared |
| `--mem` | 8GB |  | 二聚体输入的 %mem |
| `--calibrate` |  |  | 已完成的二聚体作业目录：空穴、电子各拟合 J_DFT ≈ k·J_EHT |
| `--calib-no-replace` |  |  | 参考对也用 k·J_EHT |
| `--scale-h` |  |  | 手动给定空穴比例系数 k |
| `--scale-e` |  |  | 手动给定电子比例系数 k |
| `--quiet` |  |  | 减少输出 |
| `--out` |  |  | 输出文件前缀 (默认 film_couplings) |

<a id="cmd-film-kmc"></a>

### `film-kmc`

由计算的位点能 (site-disorder) 与耦合 (film-couplings) 得到薄膜迁移率：MLJ / Marcus / Miller–Abrahams 速率，周期网络的零场精确解，对照 (无能量无序、无空间相关)，带电场的 KMC

用法: `mobility_tool film-kmc [-h] --sites SITES --pairs PAIRS [--lam LAM [LAM ...]] [--lambda-json LAMBDA_JSON] [--outer-auto] [--outer-temperature OUTER_TEMPERATURE] [--lam-out LAM_OUT] [--rate {mlj,mlj2,mlj0,marcus,miller}] [--lam-split [LAM_SPLIT ...]] [--hw HW] [--gas [GAS ...]] [--carriers {hole,electron} [{hole,electron} ...]] [--temperatures [TEMPERATURES ...]] [--nondispersive] [--nd-neff ND_NEFF] [--nd-temps ND_TEMPS [ND_TEMPS ...]] [--frame-mode {average,each}] [--trim TRIM] [--temperature TEMPERATURE] [--fields [FIELDS ...]] [--kmc] [--tof-thickness [TOF_THICKNESS ...]] [--tof-fields [TOF_FIELDS ...]] [--tof-depth TOF_DEPTH] [--tof-no-transient] [--sclc-thickness [SCLC_THICKNESS ...]] [--sclc-voltages [SCLC_VOLTAGES ...]] [--sclc-fracs [SCLC_FRACS ...]] [--eps-r EPS_R] [--sclc-barrier SCLC_BARRIER] [--trap-fraction TRAP_FRACTION] [--trap-conc TRAP_CONC] [--trap-depth TRAP_DEPTH] [--trap-width TRAP_WIDTH] [--trap-seed TRAP_SEED] [--rc RC] [--site-json SITE_JSON] [--verbose] [--walkers WALKERS] [--hops HOPS] [--seed SEED] [--no-error-range] [--no-auto-range] [--out OUT] [--qc-out QC_OUT]`

| 选项 | 默认值 | 可选值 | 说明 |
|---|---|---|---|
| `--sites` (必填) |  |  | _sites.csv of site-disorder (cation and/or anion energies) |
| `--pairs` (必填) |  |  | film-couplings 的 _pairs.csv (同一薄膜与 --species) |
| `--lam` |  |  | 内重组能 / eV：一个值，或每种分子 RES=值 (一对的 λ 取两者平均); overrides --lambda-json |
| `--lambda-json` |  |  | film-lambda 的 JSON：每种分子拆成量子 / 经典部分的 λ_int、λ_out、气相 IP / EA |
| `--outer-auto` |  |  | 确认平衡刚性位点并自动计算外重组能 |
| `--outer-temperature` | 300.0 |  | --outer-auto 所用平衡 MD 的温度 (K)，与输运温度无关 |
| `--lam-out` |  |  | 外重组能 / eV (默认取 --lambda-json，否则为 0) |
| `--rate` | mlj | mlj, mlj2, mlj0, marcus, miller | 跳跃速率模型 (mlj0：文献中常见的 T = 0 Jortner 形式，不满足细致平衡，仅作对照) |
| `--lam-split` |  |  | 与 --rate mlj2 一起使用：每个物种四点法重组能的两半，RES=λ1,λ2 (eV；λ1 为中性态弛豫，λ2 为离子态弛豫)；未列出的物种取 --lambda-json 中的四点法 λ1、λ2，没有时取 λ1 = λ2 |
| `--hw` | 0.2 |  | MLJ 的有效量子模式 / eV |
| `--gas` |  |  | 主客体混合时的气相能级，如 HST:IP=6.1,EA=1.9 GST:IP=5.6,EA=2.6 |
| `--carriers` | ['hole', 'electron'] | hole, electron | 要计算的载流子 |
| `--temperatures` |  |  | μ(T)：温度 / K，对冻结的薄膜求零场迁移率的精确解，并像实验那样拟合 (GDM / 相关无序的 σ、Arrhenius E_a)，例如 200 225 250 275 300 325 350 |
| `--nondispersive` |  |  | 同时外推非色散 (大体系) 极限的迁移率：冻结的薄膜在 300–1000 K 求解，取有效占据位点数至少为 --nd-neff 的最低 5 个温度，用 ln μ = a − (2σ/3kT)² 拟合并外推到 --temperature 和 --temperatures (Lukyanov 和 Andrienko 2010；Mondal 等 2021)。用于室温下有效占据位点很少的薄膜 |
| `--nd-neff` | 20.0 |  | --nondispersive：有效占据位点数达到此值的温度算作非色散区 |
| `--nd-temps` |  |  | --nondispersive：扫描的温度 / K (默认 300 350 … 1000) |
| `--frame-mode` | average | average, each | average：各分子 ⟨E⟩ 与各对 ⟨J²⟩ 按帧平均；each：逐帧分别计算 |
| `--trim` |  |  | 去掉距膜上下表面该距离 (Å) 以内的分子 |
| `--temperature` | 300.0 |  | 温度 / K |
| `--fields` |  |  | 计算沿 x、y 精确稳态迁移率的电场 (V/cm)，如 1e4 1e5 3e5 |
| `--kmc` |  |  | 另用 KMC (零场与 --fields) 检查 |
| `--tof-thickness` |  |  | 垂直膜面的 TOF：器件厚度 / nm (需要 z 周期网络：site-disorder 与 film-couplings 都加 --z-period) |
| `--tof-fields` |  |  | TOF 电场 / V cm⁻¹ (默认 1e5) |
| `--tof-depth` | 10.0 |  | 注入层深度 / Å |
| `--tof-no-transient` |  |  | 只算首达时间的矩 (快；不算 I(t)) |
| `--sclc-thickness` |  |  | SCLC 单载流子器件的厚度 / nm (平均场主方程得到 μ(F, n)，漂移–扩散 J–V，Mott–Gurney / Murgatroyd 提取；需要 z 周期网络) |
| `--sclc-voltages` |  |  | 电压 / V (默认 0.1–20，14 个点) |
| `--sclc-fracs` |  |  | μ(F, n) 表的占据分数 n/N (默认 1e-6 1e-5 1e-4 1e-3 1e-2 5e-2)；该表同时写入 <out>_mu_n.csv |
| `--eps-r` | 3.0 |  | 薄膜的相对介电常数 (假设值) |
| `--sclc-barrier` | 0.2 |  | 接触费米能级低于态密度中心的量 / eV |
| `--trap-fraction` |  |  | 分析选项：这一比例的分子成为陷阱格点 (杂质)，能量 ⟨ε⟩ − --trap-depth；网络连同它们一起求解 (至少要有 1 个陷阱格点) |
| `--trap-conc` |  |  | 分析选项：与网络平衡的稀外源陷阱 / cm⁻³ (例如 1e16)：陷阱限制的零场 μ，以及 SCLC 器件中的陷阱电荷 (需要 --site-json 和 z 周期网络) |
| `--trap-depth` |  |  | 陷阱在态密度中心以下的深度 / eV |
| `--trap-width` |  |  | 陷阱能级的高斯宽度 / eV |
| `--trap-seed` | 1 |  | 陷阱格点随机选取的种子 (--trap-fraction) |
| `--rc` |  |  | SCLC：串联接触电阻 / Ω cm²；J–V 与提取另按 V + J·R_c 给出 |
| `--site-json` |  |  | site-disorder 的 JSON (晶胞尺寸，用于位点密度；默认与 --sites 同名) |
| `--verbose` |  |  | 显示 μ(F, n) 表的计算进度 |
| `--walkers` | 1000 |  | KMC 载流子 |
| `--hops` | 5000 |  | KMC 每个载流子的跳跃次数 |
| `--seed` | 1 |  | 随机数种子 |
| `--no-error-range` |  |  | 不计算、不显示迁移率的数值误差范围 (默认给出) |
| `--no-auto-range` |  |  | 有效占据位点数 < 20 时不自动做非色散区外推 (默认会自动外推，并把结果报告为区间：直接解 – 外推值) |
| `--out` |  |  | JSON 文件前缀 (默认 film_kmc) |
| `--qc-out` |  |  | 质控报告前缀（生成 .qc.json 和 .qc.html） |

<a id="cmd-film-lambda"></a>

### `film-lambda`

film-kmc 用的重组能：每种分子的内重组能取自批处理文件夹 (有 08–11 用四点法，否则用 01 与 04 / 05 的简谐法)，拆成 MLJ 的量子模式与经典部分，并给出气相 IP / EA；外重组能取自 MD 各帧中近邻分子能隙的涨落

用法: `mobility_tool film-lambda [-h] --species SPECIES [SPECIES ...] [--sites SITES] [--pairs PAIRS] [--cutoff-cm CUTOFF_CM] [--min-frames MIN_FRAMES] [--temperature TEMPERATURE] [--charged-sites CHARGED_SITES] [--charged-mol CHARGED_MOL] [--charged-carrier {hole,electron}] [--shell SHELL] [--out OUT]`

| 选项 | 默认值 | 可选值 | 说明 |
|---|---|---|---|
| `--species` (必填) |  |  | RESNAME=batch folder (与 film-sites 相同) |
| `--sites` |  |  | 平衡 MD 帧的 site-disorder _sites.csv (算 λ_out 用) |
| `--pairs` |  |  | 同一组帧的 film-couplings _pairs.csv (算 λ_out 用) |
| `--cutoff-cm` | 1000.0 |  | 高于该频率 (cm⁻¹) 的模式合并为 MLJ 的量子模式 |
| `--min-frames` | 5 |  | 算 λ_out 时一对至少要出现的帧数 |
| `--temperature` | 300.0 |  | MD 的温度 / K |
| `--charged-sites` |  |  | 一个分子带电的 MD 帧的 site-disorder _sites.csv (分子编号与 --sites 相同)：双系综 λ_out 与第一壳层距离，与线性响应比较 |
| `--charged-mol` |  |  | 带电分子的编号 (mol 列) |
| `--charged-carrier` | hole | hole, electron | 带电 MD 的电荷 (hole：阳离子，electron：阴离子) |
| `--shell` | 8.0 |  | 带电分子的近邻：质心距离 / Å |
| `--out` |  |  | JSON 文件前缀 (默认 film_lambda) |

<a id="cmd-film-workflow"></a>

### `film-workflow`

写出 run_film.bat (Windows，GBK)：对一个薄膜依次运行 site-disorder → film-couplings → film-lambda → film-kmc；已完成的步骤跳过

用法: `mobility_tool film-workflow [-h] --gro GRO [GRO ...] --species SPECIES [SPECIES ...] [--lambda-species [LAMBDA_SPECIES ...]] [--outdir OUTDIR] [--prefix PREFIX] [--frames FRAMES] [--z-period Z_PERIOD] [--trim-z TRIM_Z] [--radius RADIUS] [--r-dd R_DD] [--jobs JOBS] [--gas [GAS ...]] [--rate {mlj,mlj2,marcus,miller}] [--lam-split [LAM_SPLIT ...]] [--fields [FIELDS ...]] [--tof-thickness [TOF_THICKNESS ...]] [--tof-fields [TOF_FIELDS ...]] [--sclc-thickness [SCLC_THICKNESS ...]] [--eps-r EPS_R] [--sclc-barrier SCLC_BARRIER] [--preset [{sclc-oled,tof-typical} ...]] [--temperature TEMPERATURE] [--python PYTHON] [--mobilis-dir MOBILIS_DIR] [--orbitals ORBITALS] [--calib-dir CALIB_DIR] [--conf-dir CONF_DIR] [--conf-model {auto,map,gauss,combined}] [--experiment {,tof,sclc}] [--thickness THICKNESS] [--voltages [VOLTAGES ...]] [--nopause]`

| 选项 | 默认值 | 可选值 | 说明 |
|---|---|---|---|
| `--gro` (必填) |  |  | 薄膜结构 (平衡 MD 的帧) |
| `--species` (必填) |  |  | RESNAME=批处理文件夹，与 film-sites 相同 |
| `--lambda-species` |  |  | film-lambda 用的批处理文件夹 (与 --species 不同时) |
| `--outdir` | . |  | run_film.bat 所在文件夹 |
| `--prefix` | film |  | 所有结果文件的前缀 |
| `--frames` |  |  | 每个 .gro 取最后 N 帧 (0 = 全部) |
| `--z-period` | none |  | none、box、auto 或周期长度 (Å)；TOF / SCLC 需要 |
| `--trim-z` |  |  | 去掉距表面该距离 (Å) 以内的分子 |
| `--radius` | 20.0 |  | 位点能团簇半径 / Å |
| `--r-dd` | 10.0 |  | 稀疏求解的偶极–偶极截断 / Å |
| `--jobs` | 1 |  | site-disorder 的并行进程数 (取运行批处理的机器的物理核数左右) |
| `--gas` |  |  | 气相能级 (默认取自 film-lambda)，如 HST:IP=6.1,EA=1.8 |
| `--rate` | mlj | mlj, mlj2, marcus, miller | 跳跃速率模型 (mlj2：各物种中性 / 离子态频率由 film-lambda 的 λ1、λ2 确定) |
| `--lam-split` |  |  | 与 --rate mlj2 一起使用：每个物种 RES=λ1,λ2，代替 film-lambda 的值 |
| `--fields` | [100000.0] |  | 面内精确迁移率的电场 / V cm⁻¹ |
| `--tof-thickness` |  |  | TOF 器件厚度 / nm |
| `--tof-fields` |  |  | TOF 电场 / V cm⁻¹ |
| `--sclc-thickness` |  |  | SCLC 器件厚度 / nm |
| `--eps-r` |  |  | SCLC 的相对介电常数 (假设值；默认 3.0) |
| `--sclc-barrier` |  |  | SCLC 的接触势垒 / eV (假设值；默认 0.2) |
| `--preset` |  | sclc-oled, tof-typical | 实验条件预设：tof-typical (TOF 1 与 3 μm，1e5–1e6 V/cm)，sclc-oled (SCLC 100 与 200 nm，ε_r 3.0，势垒 0.2 eV)；命令行显式给出的参数优先 |
| `--temperature` | 300.0 |  | 温度 / K |
| `--python` | python |  | Windows 上的 Python 命令 |
| `--mobilis-dir` |  |  | Mobilis 未安装时的程序文件夹 (设置外部程序) |
| `--orbitals` | 1 |  | film-couplings 每个分子的前线轨道数 (TAPC 这类双生色团分子用 2) |
| `--calib-dir` |  |  | film-couplings --export-dimers 已完成的二聚体计算：在第 2 步校准耦合 |
| `--conf-dir` |  |  | site-conf --export 已完成的单点：加入构象能级无序 (多一步；film-kmc 用 <prefix>_conf_sites.csv) |
| `--conf-model` | auto | auto, map, gauss, combined | 与 --conf-dir 一起用：构象项模型，见 site-conf |
| `--experiment` |  | , tof, sclc | 附加一步 film-network：大网络在飞行时间 (tof) 或空间电荷限制电流 (sclc) 实验的场强与载流子浓度下的迁移率 |
| `--thickness` |  |  | 实验薄膜厚度 / nm，例如 1200 |
| `--voltages` |  |  | --experiment 的外加电压 / V (已减去内建电压)；不填则用 --fields |
| `--nopause` |  |  | 结束时不暂停 (用于排队) |

<a id="cmd-film-exciton"></a>

### `film-exciton`

掺杂薄膜中发光分子之间的激子跳跃：Förster (S1) 与 Dexter (T1，EHT 耦合的超交换) 速率，KMC 扩散、扩散长度及供 rolloff 使用的扩散控制湮灭常数

用法: `mobility_tool film-exciton [-h] --gro GRO [GRO ...] --species SPECIES [SPECIES ...] --guest GUEST [--sites SITES] [--mu-s1 MU_S1] [--frames FRAMES] [--r-forster R_FORSTER] [--r-dexter R_DEXTER] [--n-refr N_REFR] [--de-ct DE_CT] [--lam-s LAM_S] [--lam-t LAM_T] [--tau-s TAU_S] [--tau-t TAU_T] [--capture CAPTURE] [--temp TEMP] [--walkers WALKERS] [--out OUT]`

| 选项 | 默认值 | 可选值 | 说明 |
|---|---|---|---|
| `--gro` (必填) |  |  | 薄膜结构 |
| `--species` (必填) |  |  | 与 film-sites 相同 |
| `--guest` (必填) |  |  | 发光分子的残基名 |
| `--sites` |  |  | film-sites 的 JSON (发光分子的位点能) |
| `--mu-s1` |  |  | S1 跃迁偶极：发光分子的 Gaussian TD 输出 (原子顺序相同)，或参考结构坐标系中的 x,y,z (a.u.) |
| `--frames` |  |  | 每个 .gro 取最后 N 帧 (0 = 全部) |
| `--r-forster` | 40.0 |  | 偶极耦合的截断距离 / Å |
| `--r-dexter` | 7.0 |  | Dexter 分子对的最短重原子距离 / Å |
| `--n-refr` | 1.7 |  | 折射率 (屏蔽 1/n²) |
| `--de-ct` | 1.0 |  | 超交换中电荷转移态高于 T1 的能量 / eV |
| `--lam-s` | 0.1 |  | S1 转移的重组能 / eV |
| `--lam-t` | 0.15 |  | T1 转移的重组能 / eV |
| `--tau-s` | 5.0 |  | S1 寿命 / ns |
| `--tau-t` | 30.0 |  | T1 (延迟) 寿命 / μs |
| `--capture` | 1.0 |  | 湮灭的俘获半径 / nm |
| `--temp` | 300.0 |  | 温度 / K |
| `--walkers` | 2000 |  | KMC 行走者数目 |
| `--out` |  |  | JSON 文件名前缀 (默认 film_exciton) |

<a id="cmd-omega-gen"></a>

### `omega-gen`

长程校正参数 ω 的最优调节 (IP 调节)：在一组 ω 上计算中性分子、阳离子、阴离子的 Gaussian 单点 (IOp 3/107、3/108)

用法: `mobility_tool omega-gen [-h] --name NAME [--outdir OUTDIR] [--omegas OMEGAS] [--functional FUNCTIONAL] [--basis BASIS] [--solvent SOLVENT] [--eps EPS] [--eps-inf EPS_INF] [--charge CHARGE] [--mult MULT] [--nproc NPROC] [--mem MEM] geom`

| 选项 | 默认值 | 可选值 | 说明 |
|---|---|---|---|
| `geom` (必填) |  |  | 结构 (通常为 S0 极小点)：fchk、log、xyz、gjf、pdb、CIF |
| `--name` (必填) |  |  | 分子名 (文件夹名与文件前缀) |
| `--outdir` | omega_tuning |  | 作业集文件夹 |
| `--omegas` | 0.08:0.30:0.02 |  | ω 网格 / bohr⁻¹：起点:终点:步长 或列表 |
| `--functional` | wb97xd |  | 长程校正泛函 (wb97xd、lc-wpbe、cam-b3lyp 等) |
| `--basis` | 6-31g(d) |  | 基组 |
| `--solvent` |  |  | PCM 溶剂 (通常在气相中调节) |
| `--eps` |  |  | PCM 使用通用介电常数代替具名溶剂，如有机薄膜取 3 (屏蔽调谐) |
| `--eps-inf` |  |  | 通用 PCM 的光学介电常数 (默认等于 --eps) |
| `--charge` |  |  | 分子电荷 (默认 0) |
| `--mult` | 1 |  | 中性分子的自旋多重度 (默认 1) |
| `--nproc` | 32 |  | %nprocshared |
| `--mem` | 40GB |  | %mem |

<a id="cmd-omega-read"></a>

### `omega-read`

读取 ω 调节结果：J(ω) = sqrt[(ε_HOMO(N) + IP)² + (ε_HOMO(N+1) + EA)²]，最优 ω、作图及后续作业的 IOp

用法: `mobility_tool omega-read [-h] [--functional FUNCTIONAL] [--basis BASIS] [--charge CHARGE] [--j-form {l2,l1}] [--out OUT] folder`

| 选项 | 默认值 | 可选值 | 说明 |
|---|---|---|---|
| `folder` (必填) |  |  | 含 *_wNNNN.out 的文件夹 |
| `--functional` | wb97xd |  | 与 omega-gen 相同 (只用于打印 --method) |
| `--basis` | 6-31g(d) |  | as in omega-gen |
| `--charge` |  |  | 中性分子的电荷 |
| `--j-form` | l2 | l2, l1 | J = sqrt(J_IP² + J_EA²) (l2) 或 \|J_IP\| + \|J_EA\| (l1，同 Lin 2021) |
| `--out` |  |  | 图与 JSON 的文件名前缀 (默认 <文件夹>/omega_tuning) |

<a id="cmd-reopt-gen"></a>

### `reopt-gen`

为有虚频的 Gaussian opt+freq 输出生成重优化输入：沿虚频模式扰动起始结构，opt=(readfc,tight)；优化保持了被虚频模式破坏的对称性时 (对称鞍点) 加 nosymm

用法: `mobility_tool reopt-gen [-h] [--amp AMP] [--reverse] [--calcfc] [--nproc NPROC] [--mem MEM] [--outdir OUTDIR] outputs [outputs ...]`

| 选项 | 默认值 | 可选值 | 说明 |
|---|---|---|---|
| `outputs` (必填) |  |  | Gaussian opt+freq outputs (.log / .out) |
| `--amp` | 0.1 |  | 最大原子位移 / Å |
| `--reverse` |  |  | 沿相反方向扰动 |
| `--calcfc` |  |  | 重新计算力常数 (旧 chk 不在时) |
| `--nproc` |  |  | %nprocshared (默认：与输出中相同) |
| `--mem` |  |  | %mem (默认：与输出中相同) |
| `--outdir` |  |  | 新输入的文件夹 (默认：与各输出同目录) |

<a id="cmd-inline-geom"></a>

### `inline-geom`

把读 chk 的 Gaussian 输入 (%oldchk + geom=check、guess=read、opt=readfc) 改写成直接写出结构的输入，结构取自 %oldchk 所指作业的输出 (.log / .out) 或 .fchk：作业不再需要 chk，可以在任何机器上算

用法: `mobility_tool inline-geom [-h] [--source SOURCE] [--calcfc] [--outdir OUTDIR] [--in-place] inputs [inputs ...]`

| 选项 | 默认值 | 可选值 | 说明 |
|---|---|---|---|
| `inputs` (必填) |  |  | Gaussian 输入 (.gjf / .com) |
| `--source` |  |  | 取结构的输出或 fchk (默认：输入旁边与 %oldchk 同名的文件) |
| `--calcfc` |  |  | opt=readfc → calcfc (默认：去掉 readfc) |
| `--outdir` |  |  | 新输入的文件夹 (文件名不变) |
| `--in-place` |  |  | 覆盖原输入 (默认写 <名称>_nochk.gjf) |

<a id="cmd-batch1-gen"></a>

### `batch1-gen`

由 CIF (第一个主体分子)、xyz、gjf 或输出文件生成一个分子的第一批 Gaussian 作业 (S0、S1、T1、阳离子、阴离子 opt+freq)，附 GBK 编码的 Windows 脚本

用法: `mobility_tool batch1-gen [-h] --name NAME [--outdir OUTDIR] [--states STATES] [--nproc NPROC] [--mem MEM] [--method METHOD] [--solvent SOLVENT] [--keep-symmetry] [--transport] [--newline {crlf,lf}] [--xqc] geom`

| 选项 | 默认值 | 可选值 | 说明 |
|---|---|---|---|
| `geom` (必填) |  |  | 结构：CIF、xyz、gjf、pdb、Gaussian log / fchk、ORCA hess |
| `--name` (必填) |  |  | 分子名 (文件夹名与文件前缀) |
| `--outdir` | gaussian_jobs |  | 作业集文件夹 |
| `--states` | S0,S1,T1,cation,anion |  | 要优化的电子态 |
| `--nproc` | 32 |  | %nprocshared |
| `--mem` | 40GB |  | %mem |
| `--method` | b3lyp |  | b3lyp (B3LYP-D3BJ)、pbe0、wb97xd、cam-b3lyp、m062x (均为 6-31G(d))，或 Gaussian 方法，如 wb97xd/def2svp |
| `--solvent` |  |  | 隐式溶剂 (Gaussian PCM)，如 toluene；batch2-gen 与 ORCA 输入 (CPCM) 沿用 |
| `--keep-symmetry` |  |  | 起始结构有对称性 (过质心的反演、C2 或镜面) 时不加 nosymm |
| `--transport` |  |  | 改为写出电荷输运用的作业集：S0 与离子优化、四点法单点、极化率与 CHELPG 电荷 (01、04、05、08–12、17、20、21；后续作业从前一个 chk 读结构) |
| `--newline` | crlf | crlf, lf | 输运输入的换行符 (Linux 集群用 lf) |
| `--xqc` |  |  | --transport：离子作业 (04、05、08、09、20、21) 加 scf=xqc，用于前线轨道近简并、离子 SCF 会振荡的分子 (两三个弱耦合的单元，如 mCP、MTDATA) |

<a id="cmd-bench-gen"></a>

### `bench-gen`

速率基准测试集 (蒽 k_r/k_ISC、薁 k_IC、二苯甲酮 k_ISC、4CzIPN 与 DABNA 类 TADF)：作业文件夹、带出处的参考值、脚本

用法: `mobility_tool bench-gen [-h] [--outdir OUTDIR] [--add ADD [ADD ...]] [--nproc NPROC] [--mem MEM]`

| 选项 | 默认值 | 可选值 | 说明 |
|---|---|---|---|
| `--outdir` | bench |  | 基准测试文件夹 |
| `--add` |  |  | 更多分子 NAME=结构文件 (CIF / xyz)，如 4CzIPN=4CzIPN.cif |
| `--nproc` | 32 |  | %nprocshared |
| `--mem` | 40GB |  | %mem |

<a id="cmd-bench-run"></a>

### `bench-run`

评估基准测试：对每个已算完的分子运行 tadf，给出计算与实验速率 (log10 比值) 以及文献 TVCF 值的对照表

用法: `mobility_tool bench-run [-h] [--T T] [--out OUT] root`

| 选项 | 默认值 | 可选值 | 说明 |
|---|---|---|---|
| `root` (必填) |  |  | 基准测试文件夹 (bench-gen) |
| `--T` | 300.0 |  | 温度 / K |
| `--out` |  |  | JSON / markdown 输出前缀 |

<a id="cmd-series"></a>

### `series`

由 optoel 的 JSON 汇总多个晶体：表格 (csv、markdown)、四联图、与实验值的 Spearman 秩相关

用法: `mobility_tool series [-h] [--exp EXP] [--out OUT] json [json ...]`

| 选项 | 默认值 | 可选值 | 说明 |
|---|---|---|---|
| `json` (必填) |  |  | optoel --out 写出的 JSON (每个晶体一个) |
| `--exp` |  |  | 实验值：csv，列为 name、PLQY_exp、kRISC_exp、peak_exp_nm、fwhm_exp_nm、mu_h_exp、mu_e_exp |
| `--out` | series |  | 输出文件前缀 (.csv、.md、.png) |

<a id="cmd-outcouple"></a>

### `outcouple`

OLED 出光与 EQE：器件多层膜中的偶极发光 (平面波展开)，空气 / 衬底 / 波导 / 表面等离激元各通道、Purcell 因子、η_out(Θ)，由 TADF 动力学或 PLQY 求 EQE = γ η_激子 η_out

用法: `mobility_tool outcouple [-h] --stack STACK [--theta THETA] [--theta-json THETA_JSON] [--lam LAM] [--spectrum SPECTRUM] [--z Z] [--nk NK [NK ...]] [--plqy PLQY] [--tadf TADF] [--gamma GAMMA] [--singlet-fraction SINGLET_FRACTION] [--exp-eqe EXP_EQE] [--name NAME] [--scan-theta] [--out OUT] [--plot PLOT]`

| 选项 | 默认值 | 可选值 | 说明 |
|---|---|---|---|
| `--stack` (必填) |  |  | 从衬底开始的器件结构：'glass / ITO 100 / HATCN 5 / NPB 30 / EML 20 / … / LiF 0.5 / Al' (nm；其中一层名为 EML)，或含此内容的文本文件 |
| `--theta` |  |  | 水平偶极比 Θ (默认 2/3，各向同性) |
| `--theta-json` |  |  | theta --out 给出的 Θ |
| `--lam` |  |  | 发射波长 / nm (代替 --spectrum) |
| `--spectrum` |  |  | PL / EL 光谱 (两列，nm 或 eV)，用于光谱平均 |
| `--z` | 0.2,0.5,0.8 |  | 发光位置在 EML 中的相对位置 (从衬底一侧算起)，取平均 |
| `--nk` |  |  | 实测光学常数：名称=文件 (λ nm, n, k) |
| `--plqy` |  |  | 薄膜的 PLQY (不用 --tadf 时) |
| `--tadf` |  |  | tadf --out 的 JSON：k_r、k_IC、k_ISC、k_RISC、k_nr(T1) → 含 Purcell 效应的 η_激子 |
| `--gamma` | 1.0 |  | 电荷平衡因子 γ |
| `--singlet-fraction` |  |  | 形成单重态激子的比例 (自旋统计 0.25)；用逗号分隔多个值即扫描。带 --tadf 时进入动力学；不带 --tadf 时按荧光发光体处理 (χ = 单重态比例) |
| `--exp-eqe` |  |  | 实验 EQE_max / % (用于对比) |
| `--name` |  |  | 发光体 / 器件名称 (供 eqe-series 使用) |
| `--scan-theta` |  |  | Θ = 0.6 … 1.0 时的 η_out 与 EQE |
| `--out` |  |  | 包含全部结果的 JSON |
| `--plot` |  |  | PNG：功率谱 K(u) 与各通道 |

<a id="cmd-theta"></a>

### `theta`

S1→S0 跃迁偶极的水平偶极比 Θ：薄膜 (MD 结构或轨迹，如 film-run)、晶面 (hkl) 或由序参数求得

用法: `mobility_tool theta [-h] [--log LOG] [--state STATE] [--film FILM] [--resname RESNAME] [--fit-atoms FIT_ATOMS] [--max-rmsd MAX_RMSD] [--zmin ZMIN] [--zmax ZMAX] [--cif CIF] [--hkl HKL] [--S S] [--out OUT]`

| 选项 | 默认值 | 可选值 | 说明 |
|---|---|---|---|
| `--log` |  |  | Gaussian TD 计算的 log (S1 优化)：跃迁偶极与几何 |
| `--state` | 1 |  | 跃迁偶极对应的激发态 |
| `--film` |  |  | 薄膜结构或轨迹 (.gro / .pdb)，法线为 z |
| `--resname` |  |  | --film 中发光体的残基名 |
| `--fit-atoms` |  |  | 用于确定柔性分子取向的刚性核心原子编号 (从 1 开始，例如 1-24；默认：全部重原子) |
| `--max-rmsd` | 1.5 |  | --film 允许的最大叠合 RMSD / Å (默认 1.5) |
| `--zmin` |  |  | 只取质心 z ≥ zmin (Å) 的分子 |
| `--zmax` |  |  | 只取质心 z ≤ zmax (Å) 的分子 |
| `--cif` |  |  | 晶体 (CIF)，用于晶面取向 |
| `--hkl` |  |  | 与衬底接触的晶面，如 001 或 1,0,-1 (默认：扫描低指数晶面) |
| `--S` |  |  | 序参数 S → Θ = (2 − 2S)/3 |
| `--out` |  |  | JSON (供 outcouple --theta-json 使用) |

<a id="cmd-film-setup"></a>

### `film-setup`

掺杂薄膜的蒸镀 MD (GROMACS)：主体与发光体按掺杂比例逐批沉积到冻结衬底上；写出力场、mdp、流程文件与 run_film.bat

用法: `mobility_tool film-setup [-h] --guest-itp GUEST_ITP --guest-geom GUEST_GEOM [--host-itp [HOST_ITP ...]] [--host-geom [HOST_GEOM ...]] [--host-ratio HOST_RATIO] [--wt WT] [--n N] [--box BOX] [--per-cycle PER_CYCLE] [--cycle-ps CYCLE_PS] [--T-sub T_SUB] [--T-final T_FINAL] [--cool-ps COOL_PS] [--T-mol T_MOL] [--v-dep V_DEP] [--final-ps FINAL_PS] [--outdir OUTDIR] [--seed SEED] [--cg] [--nonbond NONBOND] [--dt DT] [--speedup SPEEDUP] [--tg-exp TG_EXP] [--tg-model TG_MODEL] [--insert {random,grid}] [--grid GRID] [--thermostats {1,2}] [--new-cool-ps NEW_COOL_PS] [--seeds SEEDS]`

| 选项 | 默认值 | 可选值 | 说明 |
|---|---|---|---|
| `--guest-itp` (必填) |  |  | 发光体的 GROMACS itp |
| `--guest-geom` (必填) |  |  | 发光体的几何结构，原子顺序与 itp 相同 (fchk / xyz / log / gro) |
| `--host-itp` |  |  | 主体的 GROMACS itp；不填则为 --guest 分子的纯膜 (如传输材料) |
| `--host-geom` |  |  | 主体的几何结构，顺序同上 |
| `--host-ratio` |  |  | 共主体的摩尔比，如 1,1 |
| `--wt` | 3.0 |  | 发光体浓度 / wt% |
| `--n` | 400 |  | 沉积的分子总数 |
| `--box` | 8,8 |  | 盒子横向尺寸 / nm：x,y，或一个数 (正方形) |
| `--per-cycle` | 4 |  | 每批沉积的分子数 |
| `--cycle-ps` | 100.0 |  | 每批的 MD 时间 / ps |
| `--T-sub` | 300.0 |  | 衬底 (薄膜) 温度 / K |
| `--T-final` |  |  | 沉积结束后降温到此温度 / K (例如在 bulk-run 给出的力场 Tg 的 0.85 倍下沉积，再降到 300) |
| `--cool-ps` | 1000.0 |  | 从 T-sub 线性降温到 T-final 的时长 / ps |
| `--T-mol` | 500.0 |  | 到达分子的热运动温度 / K |
| `--v-dep` | 0.1 |  | 分子飞向薄膜的速度 / nm ps⁻¹ |
| `--final-ps` | 1000.0 |  | 成膜后的弛豫 / ps (轨迹用于求 Θ) |
| `--outdir` | film |  | 输出目录 |
| `--seed` | 1 |  | 随机数种子 |
| `--cg` |  |  | 粗粒化薄膜：--guest-itp / --host-itp 为粗粒化 itp (cg-bonded)，--guest-geom / --host-geom 为 cg-map 的 _mapping.json |
| `--nonbond` |  |  | cg-ibi 的 [ nonbond_params ] (nonbond_params.itp)，与 --cg 一起用 |
| `--dt` |  |  | 时间步长 / ps (默认 0.002，--cg 时 0.01) |
| `--speedup` |  |  | cg-speedup 给出的粗粒化时间标度因子 (用于报告等效的全原子时间) |
| `--tg-exp` |  |  | 实验 Tg / K：与 --tg-model 一起使用时，T-sub 与 T-final 换算为模型中相同的 T/Tg |
| `--tg-model` |  |  | 力场或粗粒化模型的 Tg / K (bulk-run、tg-fit) |
| `--insert` | random | random, grid | 新分子落下的位置：random (随机 x、y) 或 grid (落到填充最少的格子上方，薄膜均匀生长) |
| `--grid` | 4 |  | --insert grid 每边的格子数 (4：4 × 4) |
| `--thermostats` | 1 | 1, 2 | 1：整个薄膜处于 T-sub；2：薄膜处于 T-sub，每批新分子从 T-mol 冷却到 T-sub |
| `--new-cool-ps` |  |  | --thermostats 2 时每批新分子的冷却时间 / ps (默认 --cycle-ps) |
| `--seeds` | 1 |  | 相同配方的独立薄膜 (种子) 数，写到 --outdir 下的 seed_01 … |

<a id="cmd-film-run"></a>

### `film-run`

用 GROMACS 运行 (或续算) film-setup 准备的沉积

用法: `mobility_tool film-run [-h] [--gmx GMX] [--nt NT] [--max-hours MAX_HOURS] [--no-speed-test] [--cycles CYCLES] [--mdrun-args MDRUN_ARGS] dir`

| 选项 | 默认值 | 可选值 | 说明 |
|---|---|---|---|
| `dir` (必填) |  |  | film-setup 的目录 |
| `--gmx` | gmx |  | GROMACS 可执行文件 |
| `--nt` | auto |  | mdrun 线程数；auto：测速约 40 秒后自动选择 (Windows 上最多 64) |
| `--max-hours` | 168.0 |  | 测速后预计剩余时间超过这个小时数就停止 (0：不限) |
| `--no-speed-test` |  |  | 不测速直接运行 (--nt 要填数字)，同时关闭降速保护 |
| `--cycles` |  |  | 运行这么多批后停止 (之后可续算) |
| `--mdrun-args` |  |  | 传给 mdrun 的其他选项 (加引号)，例如 "-pin on -pinoffset 0" (一台机器上同时跑多个时，各用不同的 -pinoffset) |

<a id="cmd-bulk-setup"></a>

### `bulk-setup`

力场的无定形体相参照 (GROMACS)：n 个分子松散堆积后熔融、压缩、降温，得到与薄膜比较的玻璃态密度 (film-density --bulk)

用法: `mobility_tool bulk-setup [-h] --itp ITP [ITP ...] --geom GEOM [GEOM ...] [--n N] [--T T] [--T-melt T_MELT] [--rho0 RHO0] [--melt-ps MELT_PS] [--cool-ps COOL_PS] [--prod-ps PROD_PS] [--outdir OUTDIR] [--seed SEED]`

| 选项 | 默认值 | 可选值 | 说明 |
|---|---|---|---|
| `--itp` (必填) |  |  | 外部程序的 itp 文件 |
| `--geom` (必填) |  |  | 与 itp 原子顺序一致的结构 (fchk / xyz / log / gro)，顺序同 --itp |
| `--n` | 100 |  | 分子个数，每个 itp 一个 (例如 90,10) |
| `--T` | 300.0 |  | 玻璃态温度 / K |
| `--T-melt` | 600.0 |  | 熔融温度 / K |
| `--rho0` | 0.3 |  | 初始松散堆积的密度 / g cm⁻³ |
| `--melt-ps` | 1000.0 |  | 压缩与熔体两段各自的时长 / ps |
| `--cool-ps` | 3000.0 |  | 从 T-melt 线性降温到 T 的时长 / ps |
| `--prod-ps` | 2000.0 |  | T 下的 NPT 时长 / ps (密度取后一半) |
| `--outdir` | bulk |  | 输出目录 |
| `--seed` | 1 |  | 随机数种子 |

<a id="cmd-bulk-run"></a>

### `bulk-run`

用 GROMACS 运行 (或续算) bulk-setup 准备的体相参照

用法: `mobility_tool bulk-run [-h] [--gmx GMX] [--nt NT] [--max-hours MAX_HOURS] [--no-speed-test] [--mdrun-args MDRUN_ARGS] dir`

| 选项 | 默认值 | 可选值 | 说明 |
|---|---|---|---|
| `dir` (必填) |  |  | bulk-setup 的目录 |
| `--gmx` | gmx |  | GROMACS 可执行文件 |
| `--nt` | auto |  | mdrun 线程数；auto：测速约 40 秒后自动选择 (Windows 上最多 64) |
| `--max-hours` | 168.0 |  | 测速后预计剩余时间超过这个小时数就停止 (0：不限) |
| `--no-speed-test` |  |  | 不测速直接运行 (--nt 要填数字)，同时关闭降速保护 |
| `--mdrun-args` |  |  | 附加的 mdrun 选项，用引号括起 |

<a id="cmd-job-pack"></a>

### `job-pack`

把要在另一台电脑上运行几小时以上的计算打成一个文件夹：MD (bulk-setup / film-setup 的文件夹)、Gaussian 输入或任意 Mobilis 命令，带体检、测速和续算

用法: `mobility_tool job-pack [-h] [--md DIR [DIR ...]] [--gaussian DIR [DIR ...]] [--command TEXT] [--out OUT] [--name NAME] [--frames FRAMES] [--frame-ps FRAME_PS] [--nt NT] [--max-hours MAX_HOURS] [--zip]`

| 选项 | 默认值 | 可选值 | 说明 |
|---|---|---|---|
| `--md` |  |  | bulk-setup 或 film-setup 的文件夹，依次运行 |
| `--gaussian` |  |  | 放有 Gaussian 输入 (.gjf / .com) 的文件夹 |
| `--command` |  |  | 引号中的一条 Mobilis 命令，要有 --out，例如 "site-disorder --gro film.gro --species NPB=NPB --out npb"；可以给多次 |
| `--out` | jobs |  | 作业包的输出文件夹 |
| `--name` |  |  | 作业包名称 (默认用文件夹名) |
| `--frames` | 20 |  | 从每个 bulk-setup 文件夹的生产段末尾取的帧数 (0：不取) |
| `--frame-ps` | 100.0 |  | 这些帧的间隔 / ps |
| `--nt` | auto |  | mdrun 线程数；auto：由测速决定 |
| `--max-hours` | 168.0 |  | 某一步预计超过这个小时数就停止 (0：不限) |
| `--zip` |  |  | 同时把作业包写成 zip |

<a id="cmd-job-run"></a>

### `job-run`

对作业包体检、测速并运行；已完成的步骤会跳过，所有步骤都通过检查才写出结果包

用法: `mobility_tool job-run [-h] [--check] [--nt NT] [--max-hours MAX_HOURS] [--gmx GMX] [--gaussian-dir GAUSSIAN_DIR] [--only ONLY] [--no-speed-test] folder`

| 选项 | 默认值 | 可选值 | 说明 |
|---|---|---|---|
| `folder` (必填) |  |  | job-pack 写出的文件夹 |
| `--check` |  |  | 只检查输入和程序，并给 MD 测速 |
| `--nt` |  |  | mdrun 线程数或 auto (默认按打包时的设置) |
| `--max-hours` |  |  | 一个步骤的时间上限 / 小时，0：不限 (默认按打包时的设置) |
| `--gmx` |  |  | GROMACS 命令路径 (默认先看环境变量 GMX，再用 gmx) |
| `--gaussian-dir` |  |  | g16 所在文件夹 (默认先看环境变量 G16DIR，再找常见位置) |
| `--only` |  |  | 只运行这些步骤 (编号如 01 或名称，逗号分隔) |
| `--no-speed-test` |  |  | MD 不测速直接运行 |

<a id="cmd-film-density"></a>

### `film-density`

沉积膜 (.gro) 的密度剖面、膜内密度与空洞；给 --bulk 时给出与体相参照的比值

用法: `mobility_tool film-density [-h] [--bulk BULK] [--frame FRAME] [--dz DZ] [--margin MARGIN] [--sub SUB] [--out OUT] gro`

| 选项 | 默认值 | 可选值 | 说明 |
|---|---|---|---|
| `gro` (必填) |  |  | 薄膜 .gro (film_deposited.gro、final.gro 或 final_frames.gro) |
| `--bulk` |  |  | bulk-run 的 bulk.json (参照密度) |
| `--frame` | -1 |  | 轨迹 .gro 中的帧 (默认最后一帧) |
| `--dz` | 0.5 |  | 剖面每层的厚度 / nm |
| `--margin` | 1.5 |  | 膜内区域：离衬底和膜面各留出的距离 / nm |
| `--sub` | SUB |  | 衬底的残基名 |
| `--out` |  |  | JSON |

<a id="cmd-rolloff"></a>

### `rolloff`

TADF OLED 的效率滚降：含 TTA 与 STA 的稳态单重态 / 三重态密度，EQE(J)/EQE(0)、J90 与 J50；可由实验点拟合 k_TT

用法: `mobility_tool rolloff [-h] [--tadf TADF] [--rates RATES] [--d D] [--F F] [--ktt KTT] [--kst KST] [--eqe0 EQE0] [--exp EXP] [--out OUT] [--plot PLOT]`

| 选项 | 默认值 | 可选值 | 说明 |
|---|---|---|---|
| `--tadf` |  |  | tadf --out 的 JSON (k_r、k_IC、k_ISC、k_RISC、k_nr(T1)) |
| `--rates` |  |  | 或直接给出：k_r=1.5e8,k_nrS=1e6,k_isc=3e7,k_risc=1e5,k_nrT=1e3 (s⁻¹) |
| `--d` | 20.0 |  | 复合区宽度 / nm (EML 厚度) |
| `--F` | 1.0 |  | Purcell 因子 (来自 outcouple) |
| `--ktt` | 1e-12 |  | 三重态–三重态湮灭 / cm³ s⁻¹ |
| `--kst` | 1e-11 |  | 单重态–三重态湮灭 / cm³ s⁻¹ |
| `--eqe0` |  |  | 低电流下的 EQE / % (用于给曲线定标) |
| `--exp` |  |  | 实验点 J:EQE (mA cm⁻² : %)，如 0.01:30.4,10:24.5 → 拟合 k_TT (k_ST = 10 k_TT) |
| `--out` |  |  | 曲线 (csv) |
| `--plot` |  |  | EQE(J) 的 PNG |

<a id="cmd-eqe-series"></a>

### `eqe-series`

由 outcouple 的 JSON 汇总各发光体的 EQE 拆解：Θ、η_out、η_激子、计算与实验 EQE、隐含的 γ·χ；表格与图

用法: `mobility_tool eqe-series [-h] [--out OUT] [--singlet-fraction SINGLET_FRACTION] [--waterfall] json [json ...]`

| 选项 | 默认值 | 可选值 | 说明 |
|---|---|---|---|
| `json` (必填) |  |  | outcouple --out 的 JSON (带 --name 与 --exp-eqe) |
| `--out` | eqe_series |  | 输出文件前缀 (.csv、.md、.png) |
| `--singlet-fraction` |  |  | 用此单重态比例重新计算 η_exc (需要 1.70 及以后 outcouple 写出、含 TADF 速率或荧光发光体的 JSON) |
| `--waterfall` |  |  | 每个发光体的损失瀑布图：100% × γ × χ × Φ_PL × η_out |

<a id="cmd-shape"></a>

### `shape`

用于取向与线宽分析的分子形状描述符：尺寸、长宽比、平面度；给出 TD 的 log 时还有跃迁偶极方向和分子平躺时的 Θ

用法: `mobility_tool shape [-h] [--state STATE] [--out OUT] files [files ...]`

| 选项 | 默认值 | 可选值 | 说明 |
|---|---|---|---|
| `files` (必填) |  |  | 几何结构 (fchk / xyz / log / gro / pdb)；Gaussian TD 的 log 同时给出跃迁偶极 |
| `--state` | 1 |  | 跃迁偶极对应的激发态 |
| `--out` |  |  | csv |

<a id="cmd-dp-gen"></a>

### `dp-gen`

形变势理论的应变晶胞 (周期性 DFT 输入) 与待填写的应变表格

用法: `mobility_tool dp-gen [-h] [--strains STRAINS] [--axes AXES] [--format {cif,poscar}] [--out OUT] cif`

| 选项 | 默认值 | 可选值 | 说明 |
|---|---|---|---|
| `cif` (必填) |  |  | 晶体结构 (CIF) |
| `--strains` | -1,-0.5,0,0.5,1 |  | 应变 / %，写作 --strains=-1,-0.5,0,0.5,1 |
| `--axes` | a,b,c |  | 施加应变的晶格矢量，如 a,b |
| `--format` | cif | cif, poscar | 应变晶胞的文件格式 |
| `--out` |  |  | 写出文件的前缀 |

<a id="cmd-dp"></a>

### `dp`

声学声子散射限制的能带迁移率 (形变势理论)：由应变表格拟合 C 与 E1，Bardeen–Shockley 公式，以及晶体紧束缚能带上的玻尔兹曼输运

用法: `mobility_tool dp [-h] [--dim {2,3}] [--size SIZE] [--mass MASS] [--cif CIF] [--cutoff CUTOFF] [--pi] [--kgrid KGRID] [--temp TEMP] [--density DENSITY] [--out OUT] table`

| 选项 | 默认值 | 可选值 | 说明 |
|---|---|---|---|
| `table` (必填) |  |  | 应变表格：axis, strain, energy_eV, vbm_eV, cbm_eV, volume_A3 (二维：area_A2) |
| `--dim` | 3 | 2, 3 | 3：体相晶体 (C 的单位 GPa)；2：单层 (C 的单位 N/m) |
| `--size` |  |  | 未应变晶胞的体积 / Å³ (二维：面积 / Å²)，表中没有时给出 |
| `--mass` |  |  | Bardeen–Shockley 公式的有效质量 / m_e，一个值或表中每个轴一个值 |
| `--cif` |  |  | 晶体：由 EHT 耦合得到紧束缚能带 → 有效质量与玻尔兹曼输运 |
| `--cutoff` | 4.0 |  | 近邻判据：最短原子间距 / Å (默认 4.0) |
| `--pi` |  |  | 用最高占据 / 最低空的 π 轨道 |
| `--kgrid` | 48 |  | 玻尔兹曼输运中每个周期方向的 k 点数 |
| `--temp` | 300.0 |  | 温度 / K |
| `--density` | 1e+18 |  | Seebeck 系数所用载流子浓度 / cm⁻³ (二维：cm⁻²) |
| `--out` |  |  | 把结果写入此 csv 文件 |

<a id="cmd-project"></a>

### `project`

项目文件 (*.mobilis.json)：保存一项研究的全部设置并可重新运行：new (由模板新建)、show (查看)、check (检查每一步的参数，不运行)、run (运行)

用法: `mobility_tool project [-h] [--template {crystal,emitter,optoelectronic,deformation}] [--set NAME=VALUE] [--only ONLY] [--start START] [--keep-going] [--goal {crystal,film,orbital}] [--nodes NODES] [--queue QUEUE] [--capacity CAPACITY] [--ram RAM] [--once] {new,show,check,run,workspace,inspect,resume,fresh,history,enqueue,worker,queue,release} file`

| 选项 | 默认值 | 可选值 | 说明 |
|---|---|---|---|
| `action` (必填) |  | new, show, check, run, workspace, inspect, resume, fresh, history, enqueue, worker, queue, release | 操作 |
| `file` (必填) |  |  | 项目文件，如 pentacene.mobilis.json |
| `--template` | crystal | crystal, emitter, optoelectronic, deformation | new：crystal (EHT 耦合的晶体输运)、emitter (TVCF 的 S1/T1 动力学) 或 deformation (形变势能带迁移率) |
| `--set` |  |  | new / run：设置项目变量，如 --set cif=pentacene.cif |
| `--only` |  |  | run：只运行这些步骤 (逗号分隔的名称) |
| `--start` |  |  | run：从这一步开始 |
| `--keep-going` |  |  | run：某一步失败后继续运行后面的步骤 |
| `--goal` | crystal | crystal, film, orbital | workspace goal |
| `--nodes` |  |  | 依次执行的步骤编号，用逗号分隔 |
| `--queue` |  |  | 入队用的可信共享文件夹 |
| `--capacity` | 1 |  | 计算进程上限，或入队要求的最少核数 |
| `--ram` |  |  | 入队要求的最少空闲内存 / GiB |
| `--once` |  |  | 接收端：最多只接一个任务 |

<a id="cmd-strain-scan"></a>

### `strain-scan`

晶胞缩放 (应变) 扫描: EHT 转移积分 → 迁移率

用法: `mobility_tool strain-scan [-h] [--axis {a,b,c,all}] [--range RANGE] [--lam-e LAM_E] [--lam-h LAM_H] [--temp TEMP] [--cutoff CUTOFF] cif`

| 选项 | 默认值 | 可选值 | 说明 |
|---|---|---|---|
| `cif` (必填) |  |  | 晶体结构 (CIF) |
| `--axis` | c | a, b, c, all | 应变轴 (a、b、c 或 all) |
| `--range` | -3:3:1 |  | 应变范围 起:止:步 (%) |
| `--lam-e` | 0.2 |  | 电子重组能 / eV |
| `--lam-h` | 0.2 |  | 空穴重组能 / eV |
| `--temp` | 300 |  | 温度 / K |
| `--cutoff` | 4.0 |  | 近邻判据：最短原子间距 / Å (默认 4.0) |

<a id="cmd-db"></a>

### `db`

耦合曲面数据库：保存晶体的 DFT 二聚体与输运结果 (add)、列出记录 (list)、把全部二聚体合并为一张表 (export)

用法: `mobility_tool db [-h] [--project PROJECT] [--cif CIF] [--no-cif] [--ccdc CCDC] [--al AL] [--lambda REORG] [--md-csv MD_CSV] [--validation VALIDATION] [--note NOTE] [--overwrite] [--out OUT] {add,list,export} db [key]`

| 选项 | 默认值 | 可选值 | 说明 |
|---|---|---|---|
| `action` (必填) |  | add, list, export | 操作 |
| `db` (必填) |  |  | Database folder |
| `key` (必填) |  |  | add：晶体的记录名，如 rubrene_605654 |
| `--project` |  |  | add：晶体的扫描项目 (含 project.json 的文件夹) |
| `--cif` |  |  | add：晶体结构 (保存晶胞与空间群，并复制文件) |
| `--no-cif` |  |  | add：不复制 CIF (不允许再分发的结构) |
| `--ccdc` |  |  | add：CCDC / COD 编号 |
| `--al` |  |  | add：主动学习任务名 (ceds al --name) |
| `--lambda` |  |  | add：重组能结果 (<name>_lambda.json) |
| `--md-csv` |  |  | add：ceds md 的结果 csv (二聚体统计、迁移率随温度) |
| `--validation` |  |  | add：ceds validate 的结果 csv (曲面与直接快照计算的对照) |
| `--note` |  |  | add：存入记录的备注 |
| `--overwrite` |  |  | add：替换同名的已有记录 |
| `--out` |  |  | export：输出 csv (默认 <db>/all_dimers.csv) |

<a id="cmd-photocond"></a>

### `photocond`

光照下的光电导：激子产生、Onsager–Braun 自由载流子产率、Langevin/陷阱复合、稳态 Δσ 或脉冲衰减

用法: `mobility_tool photocond [-h] [--md-csv MD_CSV] [--mu-e MU_E] [--mu-h MU_H] --eps EPS [--eb EB] [--et ET] [--eopt EOPT] [--tau-s TAU_S] --wavelength WAVELENGTH --alpha ALPHA [--thickness THICKNESS] [--refl REFL] [--intensity INTENSITY] [--field FIELD] [--temp TEMP] [--fluence FLUENCE] [--zeta ZETA] [--tau-trap TAU_TRAP] [--out OUT]`

| 选项 | 默认值 | 可选值 | 说明 |
|---|---|---|---|
| `--md-csv` |  |  | ceds md 的结果 csv：--temp 下的 μe、μh |
| `--mu-e` |  |  | electron mobility / cm² V⁻¹ s⁻¹ |
| `--mu-h` |  |  | hole mobility / cm² V⁻¹ s⁻¹ |
| `--eps` (必填) |  |  | 相对介电常数 (polar：Lorentz–Lorenz) |
| `--eb` |  |  | 激子结合能 / eV |
| `--et` |  |  | 固态输运能隙 / eV (能带边) |
| `--eopt` |  |  | optical gap / eV (E_b = E_t − E_opt) |
| `--tau-s` | 1000.0 |  | 单重态激子寿命 / ps (裂分、辐射与非辐射衰减；默认 1000) |
| `--wavelength` (必填) |  |  | excitation wavelength / nm |
| `--alpha` (必填) |  |  | 该波长的吸收系数 / cm⁻¹ |
| `--thickness` | 100.0 |  | film thickness / nm |
| `--refl` |  |  | reflectance |
| `--intensity` | 0.1 |  | 光强 / W cm⁻²，一个或多个值 |
| `--field` | 1e5 |  | 电场 / V cm⁻¹，一个或多个值 |
| `--temp` | 300.0 |  | 温度 / K |
| `--fluence` |  |  | 脉冲能量密度 / μJ cm⁻² (另算脉冲后 Δσ 的衰减) |
| `--zeta` | 1.0 |  | Langevin 复合的约化因子 |
| `--tau-trap` |  |  | 陷阱 (单分子) 复合寿命 / ns |
| `--out` |  |  | result csv |

<a id="cmd-exciton"></a>

### `exciton`

单重态激子输运：跃迁电荷 (INDO/S–CIS 或 Gaussian)、TrESP 耦合、Davydov 劈裂、Marcus 速率、扩散张量与扩散长度、KMC、刚体 MD 给出的耦合热涨落

用法: `mobility_tool exciton [-h] --cif CIF [--cutoff CUTOFF] [--charges CHARGES] [--state STATE] [--active ACTIVE] [--mu MU] [--screening SCREENING] [--n-refr N_REFR] [--write-gjf WRITE_GJF] [--gauss-state GAUSS_STATE] [--method METHOD] [--basis BASIS] [--lambda LAM] [--tau TAU] [--temp TEMP] [--r-max R_MAX] [--kmc KMC] [--n-show N_SHOW] [--md-ps MD_PS] [--md-equil MD_EQUIL] [--supercell SUPERCELL] [--out OUT]`

| 选项 | 默认值 | 可选值 | 说明 |
|---|---|---|---|
| `--cif` (必填) |  |  | 晶体结构 (CIF) |
| `--cutoff` | 4.0 |  | 二聚体的接触距离 / Å (默认 4.0) |
| `--charges` | indo |  | 'indo' (内置 INDO/S–CIS，默认) 或含 Pop=ESP Density=Transition=n 的 Gaussian 输出 |
| `--state` |  |  | INDO/S 激发态序号，从 0 起 (默认：f ≥ 0.05 的最低态) |
| `--active` | 12 |  | CIS 中的占据与空轨道数 (默认各 12) |
| `--mu` |  |  | 把跃迁电荷缩放到此跃迁偶极 / D |
| `--screening` |  |  | 库仑耦合的屏蔽因子 (默认 1，或 1/n²) |
| `--n-refr` |  |  | 折射率；未给 --screening 时屏蔽 = 1/n² |
| `--write-gjf` |  |  | 只写出跃迁电荷的 Gaussian 输入 (分子取本晶体的坐标系) 后退出 |
| `--gauss-state` | 1 |  | --write-gjf 的激发态 (默认 1) |
| `--method` | B3LYP |  | 方法 (泛函) |
| `--basis` | 6-31G(d) |  | 基组 |
| `--lambda` | 0.15 |  | 激子重组能 / eV |
| `--tau` | 10.0 |  | exciton lifetime / ns |
| `--temp` | 300.0 |  | 温度 / K |
| `--r-max` | 30.0 |  | 耦合与晶格加和的范围 / Å |
| `--kmc` |  |  | 用这么多激子做 KMC 检验 (0 = 不做) |
| `--n-show` | 8 |  | couplings listed |
| `--md-ps` |  |  | MD 采样时间 / ps (0 = 只算静态耦合) |
| `--md-equil` | 5.0 |  | MD equilibration / ps |
| `--supercell` | 4,3,2 |  | 超胞大小 (每个轴的晶胞数) |
| `--out` |  |  | result json |

<a id="cmd-network-audit"></a>

### `network-audit`

对 CIF 文件、CEDS 历史记录或导出网络做周期选层审计

用法: `mobility_tool network-audit [-h] --out OUT [--cutoff CUTOFF] [--trials TRIALS] [--loss-limit LOSS_LIMIT] [--replay] [--htau HTAU] [--realizations REALIZATIONS] [--seed SEED] source`

| 选项 | 默认值 | 可选值 | 说明 |
|---|---|---|---|
| `source` (必填) |  |  | CIF 文件或文件夹、清单 CSV 或 networks.json |
| `--out` (必填) |  |  | new 输出目录 |
| `--cutoff` | 4.0 |  | 按原子最短距离判断近邻的截断 / Å |
| `--trials` | 5 |  | 每种载流子的周期镜像测试次数 |
| `--loss-limit` | 0.05 |  | 触发复核的 J² 排除比例阈值 |
| `--replay` |  |  | recalculate TLT for CEDS_MD records only |
| `--htau` | 5.0 |  | hbar/tau in meV for replay |
| `--realizations` | 16 |  | 每个种子的无序样本数 |
| `--seed` | 1 |  | 随机数种子 |

<a id="cmd-periodic-tlt"></a>

### `periodic-tlt`

周期网络维度，以及三维与层内 TLT 的配对比较

用法: `mobility_tool periodic-tlt [-h] --out OUT [--mode {compare,adaptive,full,classify}] [--carrier {both,hole,electron}] [--size SIZE] [--temp TEMP] [--cutoff CUTOFF] [--htau HTAU] [--sigma SIGMA] [--site-mev SITE_MEV] [--realizations REALIZATIONS] [--seed SEED] [--engine {dense,sparse,auto}] [--probes PROBES] [--tail TAIL] source`

| 选项 | 默认值 | 可选值 | 说明 |
|---|---|---|---|
| `source` (必填) |  |  | CIF、文件夹、历史清单 CSV 或带签名的 inputs.json |
| `--out` (必填) |  |  | 新的报告文件夹 |
| `--mode` | compare | compare, adaptive, full, classify | 输运分析方式 |
| `--carrier` | both | both, hole, electron | carrier type |
| `--size` |  |  | 每个轴的晶胞数，至少 3，默认总位点数约 512 |
| `--temp` |  |  | K，CIF 默认 300，CEDS_MD 固定为来源温度 |
| `--cutoff` | 4.0 |  | CIF 原子距离截断 / Å |
| `--htau` | 5.0 |  | 非弹性能量 / meV |
| `--sigma` | 0.3 |  | EHT 键的相对无序，MD 使用导出的展宽 |
| `--site-mev` |  |  | 位点能的标准差 / meV |
| `--realizations` | 8 |  | 每个种子的无序样本数 |
| `--seed` | 1 |  | 随机数种子 |
| `--engine` | dense | dense, sparse, auto | auto 在 1500 个位点以上用稀疏法，否则用稠密法 |
| `--probes` | 12 |  | 每个样本的随机迹探针数 |
| `--tail` | 16.0 |  | 无量纲传播截断，10 到 32 |

<a id="cmd-size-scan"></a>

### `size-scan`

完整三维 TLT 的有限尺寸与外推诊断

用法: `mobility_tool size-scan [-h] --out OUT [--carrier {both,hole,electron}] [--sizes SIZES] [--seeds SEEDS] [--workers WORKERS] [--tol TOL] [--temp TEMP] [--realizations REALIZATIONS] [--htau HTAU] [--sigma SIGMA] [--site-mev SITE_MEV] [--cutoff CUTOFF] [--engine {dense,sparse,auto}] [--probes PROBES] [--tail TAIL] source`

| 选项 | 默认值 | 可选值 | 说明 |
|---|---|---|---|
| `source` (必填) |  |  | CIF、文件夹、清单或带签名的网络 JSON |
| `--out` (必填) |  |  | 使用同一文件夹可接着已缓存的部分续算 |
| `--carrier` | both | both, hole, electron | carrier type |
| `--sizes` |  |  | increasing L, e.g. 4,5,6,7 |
| `--seeds` | [1, 2, 3, 4] |  | 用逗号分隔的不同种子 |
| `--workers` | 1 |  | parallel jobs |
| `--tol` | 0.05 |  | 相对容差，默认 .05 |
| `--temp` |  |  | temperature in K |
| `--realizations` | 4 |  | 每个种子和尺寸 |
| `--htau` | 5.0 |  | 非弹性能量 / meV |
| `--sigma` | 0.3 |  | 键的相对涨落 |
| `--site-mev` |  |  | 位点能标准差 / meV |
| `--cutoff` | 4.0 |  | cutoff in Angstrom |
| `--engine` | dense | dense, sparse, auto | auto 在 1500 个位点以上用稀疏法，否则用稠密法 |
| `--probes` | 12 |  | 每个样本的随机迹探针数 |
| `--tail` | 16.0 |  | 无量纲传播截断，10 到 32 |

<a id="cmd-sampling-audit"></a>

### `sampling-audit`

对照相同 MD 帧检查分子抽样是否有代表性

用法: `mobility_tool sampling-audit [-h] [--column COLUMN] [--res RES] [--draws DRAWS] [--seed SEED] levels sample`

| 选项 | 默认值 | 可选值 | 说明 |
|---|---|---|---|
| `levels` (必填) |  |  | complete site-conf _conf.csv |
| `sample` (必填) |  |  | 含 res、mol、frame 列的 conformers.csv |
| `--column` | eHOMO_EHT_eV |  | 代理量所在列（eV） |
| `--res` |  |  | 一个残基名 |
| `--draws` | 2000 |  | 抽样次数 |
| `--seed` |  |  | 随机数种子 |

<a id="cmd-sampling-read"></a>

### `sampling-read`

由封存的概率样本估计展宽

用法: `mobility_tool sampling-read [-h] [--key {IP,EA,IP_emb,EA_emb}] [--draws DRAWS] [--seed SEED] folder`

| 选项 | 默认值 | 可选值 | 说明 |
|---|---|---|---|
| `folder` (必填) |  |  | 概率抽样的导出文件夹 |
| `--key` | IP | IP, EA, IP_emb, EA_emb | 要分析的成对能量 |
| `--draws` | 2000 |  | 抽样次数 |
| `--seed` |  |  | 随机数种子 |

<a id="cmd-ref-pairs"></a>

### `ref-pairs`

把导出的近邻对 SQLite 表与 Mobilis 近邻表逐对匹配

用法: `mobility_tool ref-pairs [-h] --carrier {hole,electron} --distance {nm,A} --squared {eV2,meV2} --id-offset ID_OFFSET --frame-offset FRAME_OFFSET [--tol TOL] model database`

| 选项 | 默认值 | 可选值 | 说明 |
|---|---|---|---|
| `model` (必填) |  |  | Mobilis pairs CSV |
| `database` (必填) |  |  | 含 pairs 表及 Jeff2h 或 Jeff2e 的 SQLite 文件 |
| `--carrier` (必填) |  | hole, electron | enabled carrier |
| `--distance` (必填) |  | nm, A | 参考位移的单位 |
| `--squared` (必填) |  | eV2, meV2 | 耦合平方的单位 |
| `--id-offset` (必填) |  |  | reference minus Mobilis 分子 index |
| `--frame-offset` (必填) |  |  | reference minus Mobilis frame index |
| `--tol` | 0.01 |  | 镜像位移的容差 / Å |

<a id="cmd-transport-compare"></a>

### `transport-compare`

按指定键合并两个规范化的 CSV 文件

用法: `mobility_tool transport-compare [-h] --keys KEYS [KEYS ...] --columns COLUMNS [COLUMNS ...] model reference`

| 选项 | 默认值 | 可选值 | 说明 |
|---|---|---|---|
| `model` (必填) |  |  | Mobilis CSV |
| `reference` (必填) |  |  | 单位一致的参考 CSV |
| `--keys` (必填) |  |  | 唯一确定条件和对象的列 |
| `--columns` (必填) |  |  | 单位相同的数值列 |

<a id="cmd-embedding-scan"></a>

### `embedding-scan`

3D permanent Ewald field with a finite self-consistent Thole region

用法: `mobility_tool embedding-scan [-h] --radii RADII [RADII ...] [--tol TOL] [--iterations ITERATIONS] [--threshold THRESHOLD] [--eta ETA] input`

| 选项 | 默认值 | 可选值 | 说明 |
|---|---|---|---|
| `input` (必填) |  |  | 中性周期嵌入 JSON |
| `--radii` (必填) |  |  | 依次增大的半径 / Å |
| `--tol` | 1e-06 |  | 最大相对残差 |
| `--iterations` | 300 |  | 求解器最大迭代次数 |
| `--threshold` | 1.0 |  | 最后两次能量变化的容差 / meV |
| `--eta` | 0.3 |  | Ewald 分割参数 / Å⁻¹ |

<a id="cmd-dipro-audit"></a>

### `dipro-audit`

对已有的 G405-v1 报告去重并检查

用法: `mobility_tool dipro-audit [-h] files [files ...]`

| 选项 | 默认值 | 可选值 | 说明 |
|---|---|---|---|
| `files` (必填) |  |  | JSON reports in meV |

<a id="cmd-film-dft-read"></a>

### `film-dft-read`

由封存的完整导出收集全部 Gaussian 投影二聚体

用法: `mobility_tool film-dft-read [-h] folder`

| 选项 | 默认值 | 可选值 | 说明 |
|---|---|---|---|
| `folder` (必填) |  |  | film-couplings --full-dft 生成的文件夹 |

<a id="cmd-film-tail"></a>

### `film-tail`

同一正交体相网络上的空间无序与能量尾部输运对照

用法: `mobility_tool film-tail [-h] [--carrier {hole,electron}] [--frame FRAME] [--energy {mean,snapshot}] --lam LAM [--temperature TEMPERATURE] [--quantile QUANTILE] [--bin-width BIN_WIDTH] [--draws DRAWS] [--seed SEED] sites pairs`

| 选项 | 默认值 | 可选值 | 说明 |
|---|---|---|---|
| `sites` (必填) |  |  | site-disorder CSV |
| `pairs` (必填) |  |  | 同一结构的 film-couplings CSV |
| `--carrier` | hole | hole, electron | 载流子能量的符号约定 |
| `--frame` |  |  | 固定网络和位置的帧 |
| `--energy` | mean | mean, snapshot | 按分子平均能量，或使用网络所在帧的能量 |
| `--lam` (必填) |  |  | total Marcus 重组能 in eV |
| `--temperature` | 300 |  | temperature in K |
| `--quantile` | 0.05 |  | 低能尾部的比例（并列值处理前） |
| `--bin-width` | 2 |  | 径向壳层宽度 / Å |
| `--draws` | 100 |  | 每组对照的置换次数 |
| `--seed` | 42 |  | 随机数种子 |

<a id="cmd-film-time"></a>

### `film-time`

分子轨迹中的动态无序与低能位点的持续时间

用法: `mobility_tool film-time [-h] [--carrier {hole,electron}] [--quantile QUANTILE] [--dt-ps DT_PS] [--max-lag MAX_LAG] [--draws DRAWS] [--seed SEED] sites`

| 选项 | 默认值 | 可选值 | 说明 |
|---|---|---|---|
| `sites` (必填) |  |  | site-disorder CSV with persistent 分子 IDs |
| `--carrier` | hole | hole, electron | 载流子能量的符号约定 |
| `--quantile` | 0.05 |  | lower-tail quantile |
| `--dt-ps` |  |  | 已核实的相邻存储帧间隔 / ps |
| `--max-lag` |  |  | 最大间隔（帧），默认取 100 与帧数减一中的较小值 |
| `--draws` | 999 |  | whole-frame permutations, 99 through 10000 |
| `--seed` | 42 |  | 随机数种子 |

<a id="cmd-exp-db"></a>

### `exp-db`

Import long-form TOF/SCLC observations into a new SQLite snapshot

用法: `mobility_tool exp-db [-h] [--base BASE] measurements`

| 选项 | 默认值 | 可选值 | 说明 |
|---|---|---|---|
| `measurements` (必填) |  |  | experimental points CSV |
| `--base` |  |  | previous SQLite database file |

<a id="cmd-exp-freeze"></a>

### `exp-freeze`

在评价之前冻结按骨架划分的迁移率预测方案

用法: `mobility_tool exp-freeze [-h] --model-id MODEL_ID [--model-file MODEL_FILE] [--temp-tol TEMP_TOL] [--field-tol FIELD_TOL] [--thickness-tol THICKNESS_TOL] registry predictions`

| 选项 | 默认值 | 可选值 | 说明 |
|---|---|---|---|
| `registry` (必填) |  |  | 材料 registry CSV |
| `predictions` (必填) |  |  | predicted mobility CSV |
| `--model-id` (必填) |  |  | model version |
| `--model-file` |  |  | 可选的模型文件 |
| `--temp-tol` |  |  | 温度的绝对容差 / K |
| `--field-tol` |  |  | 电场的绝对容差 / V/cm |
| `--thickness-tol` |  |  | 厚度的绝对容差 / nm |

<a id="cmd-exp-validate"></a>

### `exp-validate`

把冻结的预测与条件匹配的实验值比较

用法: `mobility_tool exp-validate [-h] [--draws DRAWS] [--seed SEED] frozen database`

| 选项 | 默认值 | 可选值 | 说明 |
|---|---|---|---|
| `frozen` (必填) |  |  | frozen.json in original archive |
| `database` (必填) |  |  | experimental SQLite database file |
| `--draws` | 2000 |  | 按材料自助抽样的次数，100 到 50000 |
| `--seed` | 42 |  | bootstrap seed |

<a id="cmd-film-ip-export"></a>

### `film-ip-export`

从 MD 轨迹抽样，为每个构象准备四个垂直电离能作业

用法: `mobility_tool film-ip-export [-h] --gro GRO --species SPECIES [SPECIES ...] --export EXPORT [--bulk] [--molecules MOLECULES] [--frames FRAMES] [--seed SEED] [--radius RADIUS] [--level LEVEL] [--nproc NPROC] [--mem MEM]`

| 选项 | 默认值 | 可选值 | 说明 |
|---|---|---|---|
| `--gro` (必填) |  |  | MD trajectory GRO |
| `--species` (必填) |  |  | 残基名=含拟合电荷的计算文件夹 |
| `--export` (必填) |  |  | 新的输入文件夹 |
| `--bulk` |  |  | periodic along z as well as x and y |
| `--molecules` | 12 |  | 无放回抽取的分子数 |
| `--frames` | 4 |  | 每个分子的帧数 |
| `--seed` | 1 |  | 随机数种子 |
| `--radius` | 15.0 |  | 嵌入半径 / Å |
| `--level` | wB97XD/6-31G(d) |  | Gaussian method/basis |
| `--nproc` | 8 |  | 每个作业的核数 |
| `--mem` | 8GB |  | 每个作业的内存 |

<a id="cmd-film-ip"></a>

### `film-ip`

读取成对的气相与嵌入电离能。加 --g16 可运行缺少的作业。

用法: `mobility_tool film-ip [-h] [--g16 G16] [--workers WORKERS] folder`

| 选项 | 默认值 | 可选值 | 说明 |
|---|---|---|---|
| `folder` (必填) |  |  | directory containing conformers.csv |
| `--g16` |  |  | 运行缺少的作业时使用的 g16.exe 路径，可不填 |
| `--workers` | 1 |  | parallel jobs |

<a id="cmd-film-design"></a>

### `film-design`

空穴输运的四组对照、电离能统计和形貌尺寸检查

用法: `mobility_tool film-design [-h] [--summary] [--ip-stats IP_STATS] --out OUT [--tol TOL] source`

| 选项 | 默认值 | 可选值 | 说明 |
|---|---|---|---|
| `source` (必填) |  |  | manifest CSV |
| `--summary` |  |  | 读取数值对照表 |
| `--ip-stats` |  |  | per-分子 vertical IP means and SD in CSV format |
| `--out` (必填) |  |  | 输出目录 |
| `--tol` | 0.1 |  | 相对尺寸容差 |

<a id="cmd-diagnose"></a>

### `diagnose`

由 CIF 判断输运区间：2\|J\|/λ、声子 σ_J/\|J\|、层间耦合、π 前线轨道 → 推荐的模型与命令 (几秒钟)

用法: `mobility_tool diagnose [-h] --lam-h LAM_H --lam-e LAM_E [--temp TEMP] [--cutoff CUTOFF] [--supercell SUPERCELL] [--no-phonons] [--uq] [--uq-samples UQ_SAMPLES] [--lam-rel LAM_REL] [--seed SEED] [--eht-scale EHT_SCALE] [--json JSON] [--qc-out QC_OUT] cif`

| 选项 | 默认值 | 可选值 | 说明 |
|---|---|---|---|
| `cif` (必填) |  |  | 晶体结构 (CIF) |
| `--lam-h` (必填) |  |  | 空穴重组能 / eV |
| `--lam-e` (必填) |  |  | 电子重组能 / eV |
| `--temp` | 300.0 |  | 温度 / K |
| `--cutoff` | 4.0 |  | 近邻判据：最短原子间距 / Å |
| `--supercell` |  |  | 晶格动力学的超胞，如 3,3,2 (默认 ≥ 16 Å) |
| `--no-phonons` |  |  | 跳过晶格动力学 (不算 σ_J/\|J\|) |
| `--uq` |  |  | 由 EHT 校准误差、λ 与 σ_J/\|J\| 的不确定度给出各区间的概率 (蒙特卡罗) |
| `--uq-samples` | 20000 |  | --uq 的蒙特卡罗样本数 |
| `--lam-rel` | 0.1 |  | --uq 中 λ 的相对不确定度 |
| `--seed` |  |  | --uq 的随机数种子 |
| `--eht-scale` | bench |  | 内置 EHT 耦合的比例因子：bench (默认：k_h = 2.27、k_e = 2.67，来自 19 个晶体的 B3LYP 校准)、hc4 (2.87 / 2.14，与 v2.14.1 以前相同)、一个数，或自己 DFT 校准得到的 'k_h,k_e'，或 eht-scale-fit 的模型 JSON / adaptive (使用其碳氢因子 exp(a0))；--uq 的误差模型按 ln(k / k_bench) 平移 |
| `--json` |  |  | 把完整结果写入此 JSON 文件 |
| `--qc-out` |  |  | 质控报告前缀（生成 .qc.json 和 .qc.html） |

<a id="cmd-tlt"></a>

### `tlt`

CIF → EHT 转移积分 → 瞬态局域化 (TLT) 迁移率与有效质量

用法: `mobility_tool tlt [-h] [--carrier {hole,electron}] [--sigma SIGMA] [--htau HTAU] [--plane PLANE] [--size SIZE] [--realizations REALIZATIONS] [--temp TEMP] [--cutoff CUTOFF] [--pi] [--local-modes LOCAL_MODES [LOCAL_MODES ...]] [--split-cm SPLIT_CM] [--min-cm MIN_CM] [--eht-scale EHT_SCALE] [--lam LAM] [--diagnose DIAGNOSE] [--optcond] [--omega-max OMEGA_MAX] [--out OUT] cif`

| 选项 | 默认值 | 可选值 | 说明 |
|---|---|---|---|
| `cif` (必填) |  |  | 晶体结构 (CIF) |
| `--carrier` | hole | hole, electron | 载流子 |
| `--sigma` | 0.3 |  | σ_J/\|J\| |
| `--htau` | 5.0 |  | ħ/τ_in / meV |
| `--plane` | ab |  | lattice axes, e.g. ab, ac, bc, or auto |
| `--size` |  |  | TLT 哈密顿量每个轴的晶胞数 (0 = 自动) |
| `--realizations` | 10 |  | 无序实现数 |
| `--temp` | 300 |  | 温度 / K |
| `--cutoff` | 4.0 |  | 近邻判据：最短原子间距 / Å (默认 4.0) |
| `--pi` |  |  | 用最高占据 / 最低空的 π 轨道代替 HOMO/LUMO (氮杂芳烃等孤对 σ 轨道落在 HOMO 附近时) |
| `--local-modes` |  |  | 该载流子的 reorg-decomp 模式文件 (中性与带电态)：再算一次 TLT，快模给出极化子窄化，慢模给出 σ_E |
| `--split-cm` |  |  | --local-modes：快模 / 慢模分界：数值 (cm⁻¹)、npj (默认，max(J_max, 2k_BT)，npj Comput. Mater. 2022) 或 kT (k_BT/hc) |
| `--min-cm` |  |  | --local-modes：剔除低于此频率的软模 / cm⁻¹ (默认 0：全部保留；晶体中受阻的气相扭转模可取 30) |
| `--eht-scale` | 1 |  | 内置 EHT 耦合的比例因子：1 (默认，不缩放)、bench (k_h = 2.27、k_e = 2.67，来自 19 个晶体的 B3LYP 校准，与 diagnose 相同)、hc4 (2.87 / 2.14，v2.14.1 以前的四个稠环芳烃因子)、一个数，或自己 DFT 校准得到的 'k_h,k_e'、adaptive (按元素与接触距离逐个二聚体给出因子) 或 eht-scale-fit 的模型 JSON |
| `--lam` |  |  | 该载流子的重组能 / eV：先检查输运区间 (与 diagnose 相同，用基准缩放后的 EHT 耦合计算 2\|J\|/λ)，TLT 不适用时给出警告 |
| `--diagnose` |  |  | diagnose --json 写出的 JSON：用其中的诊断结果检查区间 (优先于 --lam) |
| `--optcond` |  |  | 同时计算光电导 μ(ω) (用同一批哈密顿量的 Kubo 公式)：太赫兹波段的位移 Drude 峰，可与太赫兹 / 红外光谱比较 |
| `--omega-max` | 60.0 |  | --optcond：最高 ħω / meV |
| `--out` |  |  | --optcond：JSON 与图的文件名前缀 |

<a id="cmd-vibronic"></a>

### `vibronic`

由 FCHT 黄昆因子计算振动分辨磷光光谱与能隙定律

用法: `mobility_tool vibronic [-h] --ev EV [--temp TEMP] [--fwhm FWHM] log`

| 选项 | 默认值 | 可选值 | 说明 |
|---|---|---|---|
| `log` (必填) |  |  | 高斯输出 (log) |
| `--ev` (必填) |  |  | 垂直发射能 / eV |
| `--temp` | 300 |  | 振动分辨光谱的温度 / K |
| `--fwhm` | 0.05 |  | 线宽 (FWHM) / eV |

<a id="cmd-kmc-validate"></a>

### `kmc-validate`

KMC 精度自检：与精确解逐项比较 (可写出 CSV 与对照图)

用法: `mobility_tool kmc-validate [-h] [--quick] [--cif CIF] [--cutoff CUTOFF] [--out OUT]`

| 选项 | 默认值 | 可选值 | 说明 |
|---|---|---|---|
| `--quick` |  |  | 减少行走者与算例 (约 1/3 的时间) |
| `--cif` |  |  | 多分子晶胞：用这个晶体 (软件内 EHT 转移积分) 加一项晶体图 KMC 与均匀化精确解的比较 |
| `--cutoff` | 4.0 |  | 近邻判据：最短原子间距 / Å |
| `--out` |  |  | 输出文件 |

<a id="cmd-scan"></a>

### `scan`

批量扫描工作流：项目 / 层级 / 网格 / 验证集 / 对称检验 / 结果 / 报告 / 归档

用法: `mobility_tool scan [-h] {new,level,grid,valid,check,clone,import,status,precheck,collect,cp,ti,report,archive} ...`

| 选项 | 默认值 | 可选值 | 说明 |
|---|---|---|---|
| `action` (必填) |  | new, level, grid, valid, check, clone, import, status, precheck, collect, cp, ti, report, archive | 操作 |

<a id="cmd-ceds"></a>

### `ceds`

CEDS 动态无序与迁移率–温度 (晶体局域势 MC + 耦合曲面 + TLT)

用法: `mobility_tool ceds [-h] --cif CIF [--project PROJECT] [--monomer MONOMER] [--frame {all,core}] [--name NAME] [--level LEVEL] [--source {project,eht}] [--eht-fallback] [--temps TEMPS] [--samples SAMPLES] [--n-local N_LOCAL] [--htau HTAU] [--cutoff CUTOFF] [--scale SCALE] [--ueq UEQ] [--ueq-from-cif] [--g-csv G_CSV] [--fdx-csv FDX_CSV] [--slip-csv SLIP_CSV] [--dy-line DY_LINE] [--model {grid,r2}] [--gphi-csv [GPHI_CSV ...]] [--local-csv [LOCAL_CSV ...]] [--sigma-only] [--pairs PAIRS] [--out OUT] [--supercell SUPERCELL] [--md-charges MD_CHARGES] [--md-equil MD_EQUIL] [--md-prod MD_PROD] [--md-dt MD_DT] [--md-every MD_EVERY] [--md-rc MD_RC] [--htau-list HTAU_LIST] [--raw-geometry] [--frame-tlt [N_FRAMES]] [--local-modes-hole LOCAL_MODES_HOLE [LOCAL_MODES_HOLE ...]] [--local-modes-electron LOCAL_MODES_ELECTRON [LOCAL_MODES_ELECTRON ...]] [--split-cm SPLIT_CM] [--min-cm MIN_CM] [--frame-stride K] [--jobs JOBS] [--save-traj SAVE_TRAJ] [--no-save-traj] [--rerun-md] [--traj TRAJ] [--n-snap N_SNAP] [--md-half] [--md-k MD_K] [--md-top MD_TOP] [--traj-stride TRAJ_STRIDE] [--skip-ps SKIP_PS] [--skip-frames SKIP_FRAMES] [--dt-frame DT_FRAME] [--timestep TIMESTEP] [--type-map TYPE_MAP] [--core-atoms CORE_ATOMS] [--resname RESNAME] [--traj-supercell TRAJ_SUPERCELL] [--ph-quantum] [--ph-htau-auto] [--ph-gamma] [--ph-real PH_REAL] [--ph-external PH_EXTERNAL] [--ph-structure PH_STRUCTURE] [--ph-length-unit {auto,angstrom,bohr}] [--ph-phase {positions,cell}] [--al-init AL_INIT] [--al-abs AL_ABS] [--al-seed AL_SEED] [--al-batch AL_BATCH] [--al-target AL_TARGET] [--al-pool AL_POOL] [--al-delta {auto,on,off}] [--al-goal {auto,sigma,mu}] [--al-calib {auto,fixed,loo}] [--al-mu-target AL_MU_TARGET] [--al-calib-report] [--al-budget [N_BOOT]] [--al-budget-sigma-e AL_BUDGET_SIGMA_E] [--al-mu-draws AL_MU_DRAWS] [--al-surfaces AL_SURFACES] [--force] [--eht-scale EHT_SCALE] {run,local,md,traj,snapshots,validate,al,phonons}`

| 选项 | 默认值 | 可选值 | 说明 |
|---|---|---|---|
| `action` (必填) |  | run, local, md, traj, snapshots, validate, al, phonons | run: 局域 MC 计算 σ_V 与 μ(T)；local: 为晶体二聚体生成 DFT 局域扫描；md: 全晶体刚体 MD 计算 σ_V 与 μ(T)；snapshots: 从 MD 轨迹取构型，生成逐帧直接计算的 ADF 批处理；validate: 快照结果与耦合曲面比较；al: 主动学习耦合曲面 (第一次运行写第 1 轮 ADF 批处理；算完后再次运行，拟合并写下一轮，直到收敛)；phonons: 刚体晶格动力学，各声子支对 σ_V 与迁移率的贡献 (杀手声子)；traj: 用外部 MD 程序 (GROMACS、外部程序) 的柔性分子轨迹代替刚体 MD |
| `--cif` (必填) |  |  | 晶体结构 (CIF) |
| `--project` |  |  | 扫描项目 (耦合曲面来源 / 局域扫描写入处) |
| `--monomer` |  |  | 刚性单体 (xyz / gjf / log 或 project.json)；默认取扫描项目的单体或晶体中的分子 |
| `--frame` | all | all, core | 没有扫描项目时的分子坐标系定义 (有项目时取项目的设置) |
| `--name` | ceds_local |  | 局域扫描名称 |
| `--level` |  |  | 扫描项目的计算层级 |
| `--source` | project | project, eht | 耦合曲面的来源 |
| `--eht-fallback` |  |  | 没有 DFT 曲面的二聚体使用内置 EHT 曲面 |
| `--temps` | 100 150 200 250 300 |  | 温度 / K，如 100,150,200,250,300 |
| `--samples` | 1500 |  | 每个温度的蒙特卡罗样本数 |
| `--n-local` | 150 |  | 局域扫描的构型数 |
| `--htau` | 5.0 |  | ħ/τ_in / meV |
| `--cutoff` | 4.0 |  | 近邻判据：最短原子间距 / Å (默认 4.0) |
| `--scale` | 1.0 |  | 对势缩放 |
| `--ueq` |  |  | 目标 U_eq / Å² (按晶体学原子位移参数校准涨落幅度) |
| `--ueq-from-cif` |  |  | 从 CIF 读取 U_iso / U_aniso 作为目标 |
| `--g-csv` |  |  | 乘积模型：Δx = 0 的 G(z, Δy, φ) 网格结果表 (results.csv) |
| `--fdx-csv` |  |  | 乘积模型：转动二聚体的 Δx 扫描结果表 (给出 f(Δx)) |
| `--slip-csv` |  |  | 乘积模型：没有 Δx 扫描时，用平行二聚体滑移图 (results.csv 或 slip_full.csv) 的一行给 f(Δx) |
| `--dy-line` | 1.0 |  | 取 f(Δx) 的平行滑移图行 Δy / Å |
| `--model` | grid | grid, r2 | grid: G 网格双三次 × f(Δx)；r2: 转角工作模型 f·g(Δy,φ)·exp[−β(Δy)(z−4.8)] |
| `--gphi-csv` |  |  | r2 模型：加密 φ 扫描的结果表 (与 G 网格一起拟合 g) |
| `--local-csv` |  |  | 局域扫描结果表 (含 group 列的 results.csv)：没有 ADF 输出文件时直接拟合局域曲面 |
| `--sigma-only` |  |  | 只计算 σ_V，不做 TLT |
| `--pairs` |  |  | local / snapshots：只处理这些组，如 "3,7"；"parallel" = 全部平行近邻 (snapshots 默认取全部近邻) |
| `--out` |  |  | 结果 CSV (md 时另存同名 .png) |
| `--supercell` | 4,3,2 |  | 超胞 na,nb,nc |
| `--md-charges` |  |  | MD 静电用的原子电荷：Gaussian 输出 (pop=mk 的 ESP 电荷优先)；含 N/O/金属的分子建议给出 |
| `--md-equil` | 5.0 |  | 每个温度的平衡时间 / ps |
| `--md-prod` | 30.0 |  | 每个温度的采样时间 / ps |
| `--md-dt` | 5.0 |  | 时间步长 / fs |
| `--md-every` | 4 |  | 每隔多少步存一帧 |
| `--md-rc` | 9.0 |  | 非键截断 / Å (LJ 开关从 rc−1 开始) |
| `--htau-list` |  |  | 另外计算这些 ħ/τ (meV) 的 μ，如 "2,10" |
| `--raw-geometry` |  |  | 不把平均结构移回实验结构 (直接用力场平均结构) |
| `--frame-tlt` |  |  | md：用 N_FRAMES 个 MD 帧 (默认 24) 在 MD 超胞上的哈密顿量做 TLT，并与同一晶格上的独立高斯抽样和 MD 分布独立抽样比较。两个输运方向上超胞至少各 8 个晶胞，如 --supercell 12,12,2 (超胞的每一层是一个 TLT 晶格) |
| `--local-modes-hole` |  |  | run / md / traj：空穴的 reorg-decomp 模式文件 (中性与正离子)：另算含快速分子内振动极化子窄化与慢模 σ_E 的 TLT |
| `--local-modes-electron` |  |  | 电子的同样文件 (中性与负离子) |
| `--split-cm` |  |  | --local-modes-*：快模 / 慢模分界：数值 (cm⁻¹)、npj (默认，各温度的 max(J_max, 2k_BT)，npj Comput. Mater. 2022) 或 kT (k_BT/hc) |
| `--min-cm` |  |  | --local-modes-*：剔除低于此频率的软模 / cm⁻¹ (默认 0：全部保留) |
| `--frame-stride` |  |  | md --frame-tlt：每 K 帧取 1 帧计算耦合统计 (默认约 300 帧，30 ps 时 K = 5) |
| `--jobs` |  |  | Δ-GP 曲面的 EHT 基线：大批量计算的进程数 (默认使用全部 CPU 核) |
| `--save-traj` |  |  | 把每个温度的轨迹存为 npz 的目录 |
| `--no-save-traj` |  |  | md：不保存轨迹 (默认保存到当前文件夹的 md_traj_<cif>_<超胞>，再次运行同样的计算时直接读取) |
| `--rerun-md` |  |  | md：即使有设置相同的已保存轨迹也重跑 MD |
| `--traj` |  |  | snapshots：直接使用已保存的轨迹 (npz)，不再运行 MD；traj：外部 MD 轨迹，每个温度一个 (逗号分隔，与 --temps 同序) |
| `--n-snap` | 120 |  | snapshots：每个二聚体取多少个构型 |
| `--md-half` |  |  | local：按全晶体 MD 的涨落 (±k·σ) 确定局域扫描范围 |
| `--md-k` | 3.0 |  | local --md-half：范围取 ±k·σ_MD |
| `--md-top` |  |  | traj：拓扑 / 起始结构 (.gro、.pdb 或外部程序 dump)；--traj 为 .xtc / .dcd 等时必需 |
| `--traj-stride` | 1 |  | traj：每隔多少帧取一帧 |
| `--skip-ps` |  |  | traj：舍去开头的平衡段 / ps (文件中有时间时) |
| `--skip-frames` |  |  | traj：舍去开头的帧数 |
| `--dt-frame` |  |  | traj：帧间隔 / fs (文件中没有时间时必须给出，否则相关时间 τ_c 与 ħ/τ 无意义) |
| `--timestep` |  |  | traj：外部程序时间步长 / fs (把 TIMESTEP 换算成时间) |
| `--type-map` |  |  | traj：原子类型或原子名 → 元素，如 "1:C,2:H,3:S" (外部程序没有 element 列时) |
| `--core-atoms` |  |  | traj：参考单体中用于拟合的原子序号 (从 1 开始)，默认取最大的稠环体系 |
| `--resname` |  |  | traj：只取这个残基名的分子 (含溶剂或掺杂分子时) |
| `--traj-supercell` |  |  | traj：MD 盒子包含的晶胞数 na,nb,nc (默认由盒长判断) |
| `--ph-quantum` |  |  | 声子振幅用量子 (Bose–Einstein) 占据，默认经典 k_BT/ω² |
| `--ph-htau-auto` |  |  | TLT 的 ħ/τ 取声子估计 (σ² 加权的平均 ħω)，代替 --htau |
| `--ph-gamma` |  |  | 另外给出只用 Γ 点的结果作对照 |
| `--ph-real` | 16 |  | TLT 实现数 (各声子支贡献的数值微分用同一组随机数) |
| `--ph-external` |  |  | 外部 (DFT) 声子：phonopy 的 mesh.yaml / qpoints.yaml / band.yaml，需含本征矢 (--eigvecs)；网格需完整 (MESH_SYMMETRY = .FALSE.)，晶胞与 CIF 相同。CRYSTAL、外部程序、QE 等经 phonopy 接口得到 |
| `--ph-structure` |  |  | --ph-external 文件中没有结构时 (qpoints.yaml)，给出 phonopy.yaml |
| `--ph-length-unit` | auto | auto, angstrom, bohr | 外部文件的长度单位 (auto：与 CIF 晶胞比较判断) |
| `--ph-phase` | positions | positions, cell | 本征矢的相位约定：positions = phonopy (含原子分数坐标)；cell = 只含晶胞平移 |
| `--al-init` | 12 |  | 第 1 轮每个近邻对的构型数 |
| `--al-abs` | 0.3 |  | 收敛的绝对下限 / meV：σ_V 区间半宽小于它也算收敛 (弱耦合二聚体) |
| `--al-seed` |  |  | 已有扫描 (逗号分隔) 中算完的构型作为初始训练数据，例如先前的局部扫描 rub_local；只在第一次运行时读取设置，之后每轮自动包含 |
| `--al-batch` | 10 |  | 之后每轮每个未收敛近邻对的构型数 |
| `--al-target` | 0.03 |  | 收敛判据：σ_V 的相对不确定度 (95% 区间半宽) |
| `--al-pool` | 600 |  | 候选池：每个近邻对从 MD 中取多少个构型 |
| `--al-delta` | auto | auto, on, off | Δ-学习：GP 均值取 β₀ + β₁·V_EHT，只学习 DFT 与 EHT 之差 (新任务默认开启；已有任务保持原设置，on / off 可切换) |
| `--al-goal` | auto | auto, sigma, mu | 选点与停止的目标：sigma = 各近邻对 σ_V 的区间 (默认)；mu = TLT 迁移率的区间，在全部近邻对中按 μ 的后验方差选点 (v1.21)。已有任务保持原设置，sigma / mu 可切换 |
| `--al-calib` | auto | auto, fixed, loo | 后验区间的校准：fixed = 固定因子 c = 2.0 (默认，在并五苯上标定)；loo = 每个近邻对由 DFT 点的留一法标准化残差自行给出 c。两种方式都会在结果表中列出 c_LOO。已有任务保持原设置 |
| `--al-mu-target` |  |  | --al-goal mu 的停止判据：μ 的 95% 区间相对半宽 (默认 0.01) |
| `--al-calib-report` |  |  | 报告各近邻对的留一法校准因子 c_LOO 与 c = 1.5/2.0/2.5/c_LOO 下 σ_V 的 95% 区间 (只报告，不改变选点) |
| `--al-budget` |  |  | al：给出迁移率的误差预算 (曲面后验、热运动样本、TLT 实现数、ħ/τ、σ_E 各自的影响)；N_BOOT = 热运动样本的自助抽样次数 (默认 40) |
| `--al-budget-sigma-e` |  |  | --al-budget 中位点能无序 σ_E / meV，空穴、电子 (如 "31,46"，来自 polar) |
| `--al-mu-draws` | 30 |  | 收敛后把曲面不确定度传递到 TLT 迁移率的后验抽样次数 (0 = 不计算) |
| `--al-surfaces` |  |  | run / md：用这个主动学习任务拟合的 GP 曲面 (覆盖其它来源) |
| `--force` |  |  | al：上一轮还有未完成的构型时也继续 |
| `--eht-scale` | 1 |  | 内置 EHT 耦合的比例因子：1 (默认，不缩放)、bench (k_h = 2.27、k_e = 2.67，来自 19 个晶体的 B3LYP 校准，与 diagnose 相同)、hc4 (2.87 / 2.14，v2.14.1 以前的四个稠环芳烃因子)、一个数，或自己 DFT 校准得到的 'k_h,k_e'、adaptive (按元素与接触距离逐个二聚体给出因子) 或 eht-scale-fit 的模型 JSON (run / md / traj / phonons，配合 --source eht 或 --eht-fallback) |

<a id="cmd-polar"></a>

### `polar`

极化位点能 (原子电荷 + Thole 诱导偶极)：P±、固态 IE/EA、位点能差与 σ_E

用法: `mobility_tool polar [-h] --cif CIF [--monomer MONOMER] [--frame {all,core}] [--gjf GJF] [--level LEVEL] [--neutral NEUTRAL] [--cation CATION] [--anion ANION] [--polar-log POLAR_LOG] [--alpha-mean ALPHA_MEAN] [--radii RADII] [--ip-gas IP_GAS] [--ea-gas EA_GAS] [--traj TRAJ] [--md-frames MD_FRAMES] [--md-centers MD_CENTERS] [--md-r MD_R] [--multipoles MULTIPOLES] [--pair] [--pair-only] [--pair-r PAIR_R] [--pair-dmax PAIR_DMAX] [--pair-center PAIR_CENTER] [--pair-max PAIR_MAX] [--out OUT] [--quiet]`

| 选项 | 默认值 | 可选值 | 说明 |
|---|---|---|---|
| `--cif` (必填) |  |  | 晶体结构 (CIF) |
| `--monomer` |  |  | 刚性单体 (xyz / gjf / log 或 project.json)；默认取晶体中的分子 |
| `--frame` | all | all, core | 分子坐标系：全部重原子或共轭主体 |
| `--gjf` |  |  | 只生成 ESP 电荷与极化率的 Gaussian 输入 (给出文件名前缀) |
| `--level` |  |  | --gjf 的方法/基组 (默认 B3LYP/6-31G(d)) |
| `--neutral` |  |  | 中性分子的 Gaussian 输出 (pop=mk 的 ESP 电荷) |
| `--cation` |  |  | 阳离子 (中性几何) 的 Gaussian 输出 |
| `--anion` |  |  | 阴离子 (中性几何) 的 Gaussian 输出 |
| `--polar-log` |  |  | 含 polar 结果的 Gaussian 输出：把原子极化率缩放到 DFT 分子极化率 |
| `--alpha-mean` |  |  | 直接给出目标分子平均极化率 / Å³ |
| `--radii` | 14,18,22,26,30 |  | 团簇半径 / Å (最大半径 ≥ 26 Å 时诱导项按 1/R 拟合外推，否则用 Born 尾项；快速估计可用 14,18,22) |
| `--ip-gas` |  |  | 气相电离能 / eV (给出则计算固态 IE) |
| `--ea-gas` |  |  | 气相电子亲和能 / eV |
| `--traj` |  |  | 全晶体 MD 轨迹 (ceds md --save-traj 的 npz)：计算热涨落 σ_E |
| `--md-frames` | 24 |  | 计算 σ_E 的 MD 帧数 |
| `--md-centers` | 4 |  | 每帧计算的分子数 (各子格子均分) |
| `--md-r` | 14.0 |  | 快照团簇半径 / Å |
| `--multipoles` |  |  | 中性分子的分布多极 (multipole punch 文件，使用到四极)：在永久电场 (静电项与交叉项) 中代替中性电荷 |
| `--pair` |  |  | 同时计算电子–空穴 (CT) 对结合能随距离的变化 (静电 + 诱导) |
| `--pair-only` |  |  | 只计算电子–空穴对曲线 (跳过位点能) |
| `--pair-r` | 22.0 |  | 电子–空穴对计算的团簇半径 / Å |
| `--pair-dmax` | 12.0 |  | 最大电子–空穴质心距离 / Å |
| `--pair-center` | 1 |  | 晶胞中带空穴的分子 (从 1 开始) |
| `--pair-max` | 40 |  | 配对分子数上限 |
| `--out` |  |  | 结果 CSV (另存同名 .png) |
| `--quiet` |  |  | 减少输出 |

<a id="cmd-morph"></a>

### `morph`

无定形 / MD 形貌：GROMACS 形貌 → 分子映射 → 近邻 → 转移积分 → 位点能 → KMC

用法: `mobility_tool morph [-h] --gro GRO [--traj TRAJ] [--frame FRAME] --monomer MONOMER [--resname RESNAME] [--elements ELEMENTS] [--geometry {qm,md}] [--cutoff CUTOFF] [--coupling {eht,zindo,none}] [--zindo-orbitals ZINDO_ORBITALS] [--degeneracy DEGENERACY] [--import-j IMPORT_J] [--export-dimers EXPORT_DIMERS] [--max-pairs MAX_PAIRS] [--collect-dft COLLECT_DFT] [--level LEVEL] [--calib-pairs CALIB_PAIRS] [--calibrate CALIBRATE] [--calibrate-csv CALIBRATE_CSV] [--calib-no-replace] [--scale-h SCALE_H] [--scale-e SCALE_E] [--multipoles MULTIPOLES] [--site-energy {none,static,polar}] [--site-r SITE_R] [--neutral NEUTRAL] [--cation CATION] [--anion ANION] [--lam-h LAM_H] [--lam-e LAM_E] [--temp TEMP] [--field FIELD] [--walkers WALKERS] [--steps STEPS] [--out OUT] [--quiet]`

| 选项 | 默认值 | 可选值 | 说明 |
|---|---|---|---|
| `--gro` (必填) |  |  | 形貌 (.gro 可多帧，或 .pdb)；有 --traj 时作为拓扑 |
| `--traj` |  |  | .xtc / .trr / .dcd 轨迹 (需要外部程序或 mdtraj) |
| `--frame` |  |  | 使用第几帧 (从 0 开始) |
| `--monomer` (必填) |  |  | 参考单体 (DFT 优化结构：xyz / gjf / log / project.json) |
| `--resname` |  |  | 要映射的残基名 (默认：重原子数与单体相同、数量最多的残基) |
| `--elements` |  |  | 原子名到元素的对照，如 "CA=C,HA=H" |
| `--geometry` | qm | qm, md | qm: 叠合后的参考单体；md: MD 原子坐标 |
| `--cutoff` | 4.0 |  | 近邻判据：最短重原子间距 / Å |
| `--coupling` | eht | eht, zindo, none | eht: 软件内 EHT；zindo: ZINDO/MOO (轨道投影法) |
| `--zindo-orbitals` |  |  | ZINDO/MOO 使用 Gaussian ZINDO 单体计算的 fchk (默认软件内 INDO/S) |
| `--degeneracy` |  |  | 近简并能级阈值 / meV (0 = 不合并) |
| `--import-j` |  |  | 读入转移积分 CSV (pair, J_hole_meV, J_electron_meV) |
| `--export-dimers` |  |  | 为近邻对写出 Gaussian 投影法输入的目录 |
| `--max-pairs` |  |  | --export-dimers 只写前 N 对 (0 = 全部) |
| `--collect-dft` |  |  | 读回 --export-dimers 目录中的 Gaussian 结果 (fchk) |
| `--level` |  |  | Gaussian 方法/基组 (默认 B3LYP/6-31G(d)) |
| `--calib-pairs` |  |  | --export-dimers 只写 N 个按 \|J\| 分布挑选的代表性对 (DFT 校准用，常用 15–30) |
| `--calibrate` |  |  | 用该目录中已完成的 Gaussian 二聚体结果校准 EHT / ZINDO：空穴、电子各拟合一个比例 k |
| `--calibrate-csv` |  |  | 同 --calibrate，参考 J 来自 CSV (pair, J_hole_meV, J_electron_meV) |
| `--calib-no-replace` |  |  | 校准后有参考值的对也用 k × 半经验值 (默认直接用参考值) |
| `--scale-h` |  |  | 手动给定空穴比例系数 k (J ← k·J_半经验) |
| `--scale-e` |  |  | 手动给定电子比例系数 k |
| `--multipoles` |  |  | 中性分子的分布多极 (multipole punch 文件)，用于 --site-energy polar |
| `--site-energy` | static | none, static, polar | 位点能：static = 原子电荷静电；polar = 静电 + Thole 诱导 (每个分子约 0.5 s) |
| `--site-r` |  |  | 位点能截断半径 / Å (static 默认 30，polar 默认 14) |
| `--neutral` |  |  | 中性分子的高斯输出 (ESP 电荷) |
| `--cation` |  |  | 阳离子的高斯输出 (ESP 电荷) |
| `--anion` |  |  | 阴离子的高斯输出 (ESP 电荷) |
| `--lam-h` |  |  | 空穴重组能 / eV (给出则运行 KMC) |
| `--lam-e` |  |  | 电子重组能 / eV |
| `--temp` | 300.0 |  | 温度 / K |
| `--field` |  |  | 另算场迁移率的电场 / V cm⁻¹ (沿 x、y、z 平均) |
| `--walkers` | 1000 |  | KMC 行走者数目 |
| `--steps` | 4000 |  | 每个行走者的 KMC 跳跃次数 |
| `--out` |  |  | 输出前缀 (写出 _sites.csv、_pairs.csv 与 .png) |
| `--quiet` |  |  | 减少输出 |

<a id="cmd-zindo"></a>

### `zindo`

ZINDO/MOO 转移积分 (轨道投影法)：单个二聚体、与 Gaussian 对照的检验集

用法: `mobility_tool zindo [-h] [--dimer DIMER] [--na NA] [--orbitals ORBITALS] [--degeneracy DEGENERACY] [--cif CIF] [--monomer MONOMER] [--frame {all,core}] [--cutoff CUTOFF] [--level LEVEL] [--out OUT] [--dir DIR] {pair,bench-inputs,bench}`

| 选项 | 默认值 | 可选值 | 说明 |
|---|---|---|---|
| `action` (必填) |  | pair, bench-inputs, bench | pair: 计算一个二聚体；bench-inputs: 写出检验集的 Gaussian ZINDO 与 DFT 输入；bench: 汇总检验结果 |
| `--dimer` |  |  | pair：二聚体结构 (前 --na 个原子为 A) |
| `--na` |  |  | 二聚体文件中单体 A 的原子数 |
| `--orbitals` |  |  | pair：Gaussian ZINDO 单体 fchk (默认软件内 INDO/S) |
| `--degeneracy` |  |  | 近简并能级阈值 / meV |
| `--cif` |  |  | bench-inputs：晶体 (取全部不等价近邻对) |
| `--monomer` |  |  | bench-inputs：参考单体 (DFT 优化结构) |
| `--frame` | all | all, core | 分子坐标系：全部重原子或共轭主体 |
| `--cutoff` | 4.0 |  | 近邻判据：最短原子间距 / Å (默认 4.0) |
| `--level` |  |  | bench-inputs：DFT 方法/基组 (默认 B3LYP/6-31G(d)) |
| `--out` |  |  | bench-inputs：输出目录；bench：结果 CSV |
| `--dir` |  |  | bench：检验集目录 |

<a id="cmd-cif2gro"></a>

### `cif2gro`

晶体超胞写成 GROMACS .gro (起始结构 / 形貌流程测试)

用法: `mobility_tool cif2gro [-h] --cif CIF [--monomer MONOMER] [--frame {all,core}] [--supercell SUPERCELL] [--resname RESNAME] --out OUT`

| 选项 | 默认值 | 可选值 | 说明 |
|---|---|---|---|
| `--cif` (必填) |  |  | 晶体结构 (CIF) |
| `--monomer` |  |  | 用这个单体 (如 DFT 优化结构) 替换晶体中的分子 |
| `--frame` | all | all, core | 分子坐标系：全部重原子或共轭主体 |
| `--supercell` | 4,3,2 |  | 超胞大小 (每个轴的晶胞数) |
| `--resname` | MOL |  | .gro 文件中的残基名 |
| `--out` (必填) |  |  | 输出文件 |

<a id="cmd-fret"></a>

### `fret`

Förster 能量转移：由给体发射与受体吸收 (实测，或由 spectrum / TD 计算) 求谱重叠 J 与 Förster 半径 R0

用法: `mobility_tool fret [-h] --donor-em DONOR_EM [--acceptor-abs ACCEPTOR_ABS] [--acceptor-f ACCEPTOR_F] [--acceptor-eps-max ACCEPTOR_EPS_MAX] [--acceptor-td ACCEPTOR_TD] [--acceptor-fwhm ACCEPTOR_FWHM] [--acceptor-states ACCEPTOR_STATES] [--n N] [--plqy PLQY] [--kappa2-r0 KAPPA2_R0] [--k-r-donor K_R_DONOR] [--out OUT]`

| 选项 | 默认值 | 可选值 | 说明 |
|---|---|---|---|
| `--donor-em` (必填) |  |  | 给体 (敏化剂) 发射谱：x (nm 或 eV) 与强度两列；'file.csv:列名' 选列，例如 spectrum 输出的 fluorescence 列 |
| `--acceptor-abs` |  |  | 受体吸收谱：x (nm 或 eV) 与 ε (或配合 --acceptor-f / --acceptor-eps-max 的谱带形状) |
| `--acceptor-f` |  |  | 振子强度：把 --acceptor-abs 的谱带形状换算成 ε |
| `--acceptor-eps-max` |  |  | 谱带最大处的实测 ε / M⁻¹cm⁻¹ |
| `--acceptor-td` |  |  | 或者：受体的 Gaussian TD 输出 (垂直单重态，高斯谱带) |
| `--acceptor-fwhm` | 0.25 |  | --acceptor-td：谱带 FWHM / eV |
| `--acceptor-states` |  |  | --acceptor-td：只用前 N 个单重态 |
| `--n` | 1.8 |  | 薄膜折射率 (有机薄膜 1.7–1.8) |
| `--plqy` | 1.0 |  | R0 中的给体量子产率 Φ_D |
| `--kappa2-r0` | 0.6666666666666666 |  | R0 中的 κ² (2/3：各向同性动态平均) |
| `--k-r-donor` |  |  | 给体辐射速率 / s⁻¹：打印 1–5 nm 处的 k_FRET |
| `--out` |  |  | 输出文件前缀 |

<a id="cmd-hyperfluor"></a>

### `hyperfluor`

超荧光薄膜 主体 : 敏化剂 : 终端发光体：FRET 与 Dexter 转移、PLQY、色纯度与瞬态随发光体浓度的变化

用法: `mobility_tool hyperfluor [-h] [--donor-em DONOR_EM] [--acceptor-abs ACCEPTOR_ABS] [--acceptor-f ACCEPTOR_F] [--acceptor-eps-max ACCEPTOR_EPS_MAX] [--acceptor-td ACCEPTOR_TD] [--acceptor-fwhm ACCEPTOR_FWHM] [--acceptor-states ACCEPTOR_STATES] [--n N] [--J J] [--sens SENS] [--sens-json SENS_JSON] [--emit EMIT] [--emit-json EMIT_JSON] [--wt-sens WT_SENS] [--wt-emit WT_EMIT] [--M-host M_HOST] [--M-sens M_SENS] [--M-emit M_EMIT] [--density DENSITY] [--kappa2 KAPPA2] [--theta-d THETA_D] [--theta-a THETA_A] [--dexter-k0 DEXTER_K0] [--dexter-beta DEXTER_BETA] [--dexter-singlet] [--excitation {optical,electrical}] [--direct-emitter DIRECT_EMITTER] [--nconf NCONF] [--cutoff CUTOFF] [--seed SEED] [--out OUT]`

| 选项 | 默认值 | 可选值 | 说明 |
|---|---|---|---|
| `--donor-em` |  |  | 给体 (敏化剂) 发射谱：x (nm 或 eV) 与强度两列；'file.csv:列名' 选列，例如 spectrum 输出的 fluorescence 列 |
| `--acceptor-abs` |  |  | 受体吸收谱：x (nm 或 eV) 与 ε (或配合 --acceptor-f / --acceptor-eps-max 的谱带形状) |
| `--acceptor-f` |  |  | 振子强度：把 --acceptor-abs 的谱带形状换算成 ε |
| `--acceptor-eps-max` |  |  | 谱带最大处的实测 ε / M⁻¹cm⁻¹ |
| `--acceptor-td` |  |  | 或者：受体的 Gaussian TD 输出 (垂直单重态，高斯谱带) |
| `--acceptor-fwhm` | 0.25 |  | --acceptor-td：谱带 FWHM / eV |
| `--acceptor-states` |  |  | --acceptor-td：只用前 N 个单重态 |
| `--n` | 1.8 |  | 薄膜折射率 (有机薄膜 1.7–1.8) |
| `--J` |  |  | 谱重叠 / M⁻¹cm⁻¹nm⁴ (代替光谱) |
| `--sens` |  |  | 敏化剂速率 / s⁻¹：'k_r=…,k_isc=…,k_risc=…,k_nr=…,k_nrT=…' |
| `--sens-json` |  |  | 敏化剂的 tadf JSON (取第一个温度的速率；--sens 可覆盖单个速率) |
| `--emit` |  |  | 终端发光体速率 / s⁻¹，键名同 --sens |
| `--emit-json` |  |  | 终端发光体的 tadf JSON |
| `--wt-sens` | 20.0 |  | 敏化剂 / wt% |
| `--wt-emit` | 0.5,1,2,3,5 |  | 发光体浓度 / wt% |
| `--M-host` | 500.0 |  | 主体摩尔质量 / g mol⁻¹ |
| `--M-sens` | 600.0 |  | 敏化剂摩尔质量 / g mol⁻¹ |
| `--M-emit` | 700.0 |  | 发光体摩尔质量 / g mol⁻¹ |
| `--density` | 1.1 |  | 薄膜密度 / g cm⁻³ |
| `--kappa2` | static |  | 取向因子：static (按刚性薄膜中偶极取向抽样) 或数值 (2/3：动态平均) |
| `--theta-d` |  |  | 敏化剂的水平偶极比 Θ (theta 命令)；默认各向同性 |
| `--theta-a` |  |  | 发光体的水平偶极比 Θ |
| `--dexter-k0` |  |  | 到最近邻发光体的 Dexter 速率 / s⁻¹ (0：关闭；无法由光谱得到，需扫描) |
| `--dexter-beta` | 1.0 |  | Dexter 衰减系数 β / Å⁻¹，k = k0 exp[−β(r − a)] |
| `--dexter-singlet` |  |  | 单重态也做 Dexter 转移 (速率相同) |
| `--excitation` | optical | optical, electrical | optical：敏化剂上的单重态；electrical：25% 单重态、75% 三重态 |
| `--direct-emitter` |  |  | 直接在发光体上形成的激子比例 (电荷陷阱) |
| `--nconf` | 4000 |  | 每个浓度抽样的敏化剂环境数 |
| `--cutoff` |  |  | 显式发光体的半径 / nm (默认 3 R0，至少 4 nm；之外按连续介质) |
| `--seed` | 1 |  | 敏化剂环境抽样的随机数种子 |
| `--out` |  |  | 输出文件前缀 |

<a id="cmd-chiral"></a>

### `chiral`

ECD 与 CPL：由 Gaussian TD 输出得到转动强度、不对称因子 g_abs / g_lum，电子光谱与振动分辨光谱 (TVCF、Duschinsky、Herzberg–Teller)

用法: `mobility_tool chiral [-h] [--td TD] [--cpl-td CPL_TD] [--s0 S0] [--s1 S1] [--state STATE] [--cpl-state CPL_STATE] [--e-s1 E_S1] [--nstates NSTATES] [--fwhm FWHM] [--gauge {length,velocity}] [--ht-dipole HT_DIPOLE] [--ht-magnetic HT_MAGNETIC] [--ht-abs-dipole HT_ABS_DIPOLE] [--ht-abs-magnetic HT_ABS_MAGNETIC] [--temp TEMP] [--broaden BROADEN] [--damping-fs DAMPING_FS] [--floor-cm FLOOR_CM] [--curvilinear] [--duschinsky {full,none}] [--out OUT]`

| 选项 | 默认值 | 可选值 | 说明 |
|---|---|---|---|
| `--td` |  |  | S0 构型下的 Gaussian TD 输出 → ECD / UV 光谱与 g_abs |
| `--cpl-td` |  |  | S1 极小点的 Gaussian TD 输出 (opt td 或 TD 单点) → CPL 与 g_lum |
| `--s0` |  |  | S0 的 freq fchk (振动分辨谱带) |
| `--s1` |  |  | S1 的 freq fchk (振动分辨谱带) |
| `--state` | 1 |  | --td：振动分辨 ECD 谱带对应的激发态 |
| `--cpl-state` | 1 |  | --cpl-td：发光态 |
| `--e-s1` |  |  | 绝热 S1 能量 / eV (默认取自 fchk 文件) |
| `--nstates` |  |  | --td：电子光谱只用前 N 个态 |
| `--fwhm` | 0.25 |  | 电子光谱：高斯 FWHM / eV |
| `--gauge` | length | length, velocity | 电子光谱所用的转动强度 |
| `--ht-dipole` |  |  | CPL：沿 S1 简正模的 dμ/dQ (ht-read 的 ht_dipole.csv) |
| `--ht-magnetic` |  |  | CPL：沿 S1 简正模的 dm/dQ (ht-read 的 ht_magnetic.csv) |
| `--ht-abs-dipole` |  |  | ECD：沿 S0 简正模的 dμ/dQ |
| `--ht-abs-magnetic` |  |  | ECD：沿 S0 简正模的 dm/dQ |
| `--temp` | 300.0 |  | 温度 / K |
| `--broaden` |  |  | 振动分辨谱带的附加高斯展宽，FWHM / meV |
| `--damping-fs` | 500.0 |  | 高斯阻尼时间 / fs (均匀线宽) |
| `--floor-cm` |  |  | 低于此值 (cm⁻¹) 的频率提升到此值 |
| `--curvilinear` |  |  | 两极小点间的位移用内坐标 |
| `--duschinsky` | full | full, none | full：直角坐标 Duschinsky 转动；none：按最大重叠配对简正模 |
| `--out` |  |  | 输出文件前缀 |

<a id="cmd-rraman"></a>

### `rraman`

共振拉曼光谱与激发轮廓 (含时方法，S0 简正模的位移谐振子，T = 0)

用法: `mobility_tool rraman [-h] [--s0 S0] [--s1 S1] [--modes MODES] [--e00 E00] [--gamma-cm GAMMA_CM] [--sigma-inh-cm SIGMA_INH_CM] [--exc EXC] [--top TOP] [--top-profiles TOP_PROFILES] [--raman-fwhm RAMAN_FWHM] [--floor-cm FLOOR_CM] [--curvilinear] [--out OUT]`

| 选项 | 默认值 | 可选值 | 说明 |
|---|---|---|---|
| `--s0` |  |  | S0 的 freq fchk |
| `--s1` |  |  | 共振态 (S1 极小点) 的 freq fchk |
| `--modes` |  |  | 或者：基态的模式表 (频率 / cm⁻¹，黄昆因子 S)，例如来自 reorg-decomp 或 fcht-read |
| `--e00` |  |  | 0–0 能量 / eV (默认取自 fchk 文件) |
| `--gamma-cm` | 300.0 |  | 均匀半宽 Γ / cm⁻¹ (洛伦兹) |
| `--sigma-inh-cm` |  |  | 非均匀宽度 σ / cm⁻¹ (高斯，作用于 E00) |
| `--exc` |  |  | 激发波长 / nm (默认：吸收最大值) |
| `--top` | 8 |  | 每个激发波长列出的谱线数 |
| `--top-profiles` | 6 |  | 写出并作图的激发轮廓数 |
| `--raman-fwhm` | 10.0 |  | 拉曼谱线宽度 / cm⁻¹ |
| `--floor-cm` |  |  | 低于此值 (cm⁻¹) 的频率提升到此值 |
| `--curvilinear` |  |  | 两极小点间的位移用内坐标 |
| `--out` |  |  | 输出文件前缀 |

<a id="cmd-tpa"></a>

### `tpa`

双光子吸收：由所有态之间的跃迁偶极按态求和得到 δ 与 σ (GM)，二态模型，光谱

用法: `mobility_tool tpa [-h] --dipoles DIPOLES [--td TD] [--nstates NSTATES] [--finals FINALS] [--gamma GAMMA] [--damping DAMPING] [--out OUT]`

| 选项 | 默认值 | 可选值 | 说明 |
|---|---|---|---|
| `--dipoles` (必填) |  |  | 所有态之间跃迁偶极的表 'i j μx μy μz [ΔE/eV]' (0 = 基态；i = j：态偶极)，例如由外部程序导出 |
| `--td` |  |  | Gaussian TD 输出：激发能 (否则取自表格) |
| `--nstates` |  |  | 求和中的态数 (默认全部；需检查收敛) |
| `--finals` |  |  | 终态，例如 1-5 (默认全部) |
| `--gamma` | 0.1 |  | 双光子吸收谱带的洛伦兹半宽 / eV |
| `--damping` |  |  | 中间态的阻尼 / eV (0：无) |
| `--out` |  |  | 输出文件前缀 |

<a id="cmd-color"></a>

### `color`

发射谱的 CIE 1931 / 1976 色坐标、主波长、色纯度与光视效能；给 --stack 时计算 OLED 的视角色偏

用法: `mobility_tool color [-h] --spectrum SPECTRUM [--x-unit {auto,nm,ev}] [--quantity {auto,photon,power}] [--gamut {bt2020,dci-p3,srgb,ntsc}] [--white {d65,e,c}] [--stack STACK] [--theta THETA] [--theta-json THETA_JSON] [--z Z] [--nk [NK ...]] [--angles ANGLES] [--wl-points WL_POINTS] [--out OUT]`

| 选项 | 默认值 | 可选值 | 说明 |
|---|---|---|---|
| `--spectrum` (必填) |  |  | 发射谱：x (nm 或 eV) 与强度；'file.csv:列名' 选列 (如 spectrum 输出的 fluorescence 列) |
| `--x-unit` | auto | auto, nm, ev | x 列的单位 |
| `--quantity` | auto | auto, photon, power | 光子数或功率 (auto：按 eV 的谱视为光子数，即 spectrum 的输出；按 nm 的谱视为功率) |
| `--gamut` | bt2020 | bt2020, dci-p3, srgb, ntsc | 报告最近原色所用的色域 |
| `--white` | d65 | d65, e, c | 计算主波长用的白点 |
| `--stack` |  |  | 器件结构，写法同 outcouple (文本或文件)：计算视角色偏 |
| `--theta` |  |  | 水平偶极比 Θ (默认 2/3) |
| `--theta-json` |  |  | theta 命令输出的 JSON |
| `--z` | 0.5 |  | 发光位置 (EML 内自衬底侧起的比例) |
| `--nk` |  |  | 光学常数 名称=文件 (λ n k)，同 outcouple |
| `--angles` |  |  | 观察角 / ° (默认 0–80，步长 5) |
| `--wl-points` | 41 |  | 计算微腔的波长点数 |
| `--out` |  |  | 输出文件前缀 |

<a id="cmd-bde-gen"></a>

### `bde-gen`

键解离能：为每个非环单键生成自由基 (及离子) 碎片的 Gaussian 输入，等价键合并

用法: `mobility_tool bde-gen [-h] [--outdir OUTDIR] [--name NAME] [--states STATES] [--with-h] [--method METHOD] [--nproc NPROC] [--mem MEM] [--no-freq] structure`

| 选项 | 默认值 | 可选值 | 说明 |
|---|---|---|---|
| `structure` (必填) |  |  | 母体结构 (S0 输出 / fchk / xyz / gjf / pdb) |
| `--outdir` | bde |  | 碎片作业的文件夹 |
| `--name` |  |  | 作业名前缀 (默认：文件名) |
| `--states` | cation,anion |  | 要计算的离子碎片：cation、anion (逗号分隔；留空则只算中性自由基) |
| `--with-h` |  |  | 也切断与氢相连的键 |
| `--method` | b3lyp |  | 方法，写法同 batch1-gen (b3lyp、wb97xd、pbe0…或 Gaussian 方法/基组)；应与母体作业相同 |
| `--nproc` | 32 |  | 每个高斯任务的核数 (%nprocshared) |
| `--mem` | 40GB |  | 每个高斯任务的内存 (%mem)，如 16GB |
| `--no-freq` |  |  | 只优化 (电子能 BDE)；默认 opt+freq (焓) |

<a id="cmd-bde-read"></a>

### `bde-read`

由碎片作业与母体输出求 S0、S1、T1、阳离子与阴离子的键解离能，以及相对 TTA 与三重态–极化子湮灭的安全余量

用法: `mobility_tool bde-read [-h] --s0 S0 [--cation CATION] [--anion ANION] [--s1 S1] [--t1 T1] [--e-s1 E_S1] [--e-t1 E_T1] [--energy {auto,electronic,enthalpy}] [--out OUT] folder`

| 选项 | 默认值 | 可选值 | 说明 |
|---|---|---|---|
| `folder` (必填) |  |  | bde-gen 的文件夹 |
| `--s0` (必填) |  |  | 母体 S0 输出 (opt 或 opt+freq) |
| `--cation` |  |  | 母体阳离子输出 (opt / opt+freq) |
| `--anion` |  |  | 母体阴离子输出 |
| `--s1` |  |  | 母体 S1 输出 (TD opt)：绝热 E(S1) |
| `--t1` |  |  | 母体 T1 输出 (TD opt)：绝热 E(T1) |
| `--e-s1` |  |  | E(S1) / eV，代替 --s1 |
| `--e-t1` |  |  | E(T1) / eV，代替 --t1 |
| `--energy` | auto | auto, electronic, enthalpy | auto：所有输出都有频率计算时用焓 |
| `--out` |  |  | 输出文件前缀 (默认 文件夹/bde) |

<a id="cmd-refractive"></a>

### `refractive`

由极化率、密度与取向计算无定形薄膜的折射率 n_o (面内) 与 n_e (法向) (Lorentz–Lorenz / Vuks，或逐分子 Thole 加张量 Clausius–Mossotti 关系)

用法: `mobility_tool refractive [-h] --polar POLAR [--mw MW] [--density DENSITY] [--density-json DENSITY_JSON] [--film [FILM ...]] [--thole] [--thole-fit {iso,full}] [--trim TRIM] [--wavelength WAVELENGTH] [--max-mol MAX_MOL] [--resname RESNAME] [--fit-atoms FIT_ATOMS] [--max-rmsd MAX_RMSD] [--S S] [--theta THETA] [--write-nk WRITE_NK] [--write-nk-e WRITE_NK_E] [--e0 E0] [--lam LAM] [--td TD] [--gamma GAMMA] [--lineshape {gauss,lorentz}] [--td-shift TD_SHIFT] [--e-bg E_BG] [--profile PROFILE] [--out OUT]`

| 选项 | 默认值 | 可选值 | 说明 |
|---|---|---|---|
| `--polar` (必填) |  |  | Gaussian polar 输出 (如 batch1-gen --transport 的 12 号作业) 或 fchk，或 ORCA 极化率输出 |
| `--mw` |  |  | 摩尔质量 / g mol⁻¹ (默认由结构计算) |
| `--density` |  |  | 薄膜密度 / g cm⁻³ |
| `--density-json` |  |  | bulk.json (bulk-run) 或 film-density 的 JSON |
| `--film` |  |  | MD 薄膜 (.gro，film-setup 的原子顺序)：每个分子的取向；配合 --thole 时也可给多个薄膜、薄膜文件夹或种子文件夹 |
| `--thole` |  |  | 按每个分子在膜中的构象计算极化率 (原子 Thole 模型，按 --polar 结果校准)，用张量 Clausius–Mossotti 关系；去掉表面层 |
| `--thole-fit` | full | iso, full | --thole 的校准：iso (平均极化率) 或 full (同时拟合三个主值) |
| `--trim` | 1.0 |  | --thole：去掉薄膜上下表面层的厚度 / nm |
| `--wavelength` | 620.0 |  | --thole：结果对应的波长 / nm，需配合 --td 或 --e0 (椭偏文献常用 620) |
| `--max-mol` |  |  | --thole：每帧最多取这么多分子 (0：全部) |
| `--resname` |  |  | --film：分子的残基名 |
| `--fit-atoms` |  |  | 用于确定柔性分子取向的刚性核心原子编号 (从 1 开始，例如 1-24；默认：全部重原子) |
| `--max-rmsd` | 1.5 |  | --film 允许的最大叠合 RMSD / Å (默认 1.5) |
| `--S` |  |  | 极化率长轴的取向序参数 |
| `--theta` |  |  | 极化率长轴的 Θ = ⟨sin²β⟩ |
| `--write-nk` |  |  | 写出供 outcouple --nk 使用的 n k 表 (n_o) |
| `--write-nk-e` |  |  | 写出 n_e (面外) 的 n k 表 |
| `--e0` |  |  | 计算 n(λ) 的振子能量 / eV：α(ω) = α(0)/(1 − (ħω/E0)²)；约为第一个强吸收峰 |
| `--lam` | 380:800:20 |  | --e0 使用的波长 / nm，起点:终点:步长 或列表 |
| `--td` |  |  | 同一分子的 Gaussian TD 输出：由激发态求和得到面内与面外光的 n(λ) 和吸收 k(λ) |
| `--gamma` | 0.15 |  | --td：每个吸收带的宽度 / eV |
| `--lineshape` | gauss | gauss, lorentz | --td：吸收带线型；gauss (默认)：远离吸收带处没有吸收拖尾，与无定形薄膜一致 |
| `--td-shift` |  |  | --td：所有激发态能量的平移量 / eV，例如实测吸收峰减计算吸收峰 |
| `--e-bg` |  |  | --td：激发态未覆盖的那部分 α 所用振子的能量 / eV (默认最高激发态的 1.5 倍) |
| `--profile` |  |  | --film：按此厚度 (Å) 分层给出 n_o、n_e 的深度分布 (表面层) |
| `--out` |  |  | 输出文件前缀 |

<a id="cmd-evap"></a>

### `evap`

真空蒸镀：由 MD 得内聚能与升华焓，升华温度随蒸气压的变化，最弱键的均裂温度

用法: `mobility_tool evap [-h] [--bulk-xvg BULK_XVG] [--e-bulk E_BULK] [--gas-xvg GAS_XVG] [--e-gas E_GAS] [--n-mol N_MOL] --mw MW [--density DENSITY] [--temp TEMP] [--bulk-json BULK_JSON] [--dS-sub DS_SUB] [--ref-T REF_T] [--ref-p REF_P] [--p-vap P_VAP] [--bde BDE] [--bde-json BDE_JSON] [--A A] [--k-crit K_CRIT] [--out OUT]`

| 选项 | 默认值 | 可选值 | 说明 |
|---|---|---|---|
| `--bulk-xvg` |  |  | 体相生产段的 gmx energy 输出 (Potential) |
| `--e-bulk` |  |  | 体相盒子的平均势能 / kJ mol⁻¹ |
| `--gas-xvg` |  |  | 单个孤立分子的 gmx energy 输出 (相同力场与温度) |
| `--e-gas` |  |  | 单个孤立分子的平均势能 / kJ mol⁻¹ |
| `--n-mol` |  |  | 体相盒子中的分子数 |
| `--mw` (必填) |  |  | 摩尔质量 / g mol⁻¹ |
| `--density` |  |  | 体相密度 / g cm⁻³ |
| `--temp` |  |  | MD 温度 / K |
| `--bulk-json` |  |  | bulk-run 的 bulk.json (密度、温度、分子数) |
| `--dS-sub` |  |  | 1 bar 下的升华熵 / J mol⁻¹ K⁻¹ |
| `--ref-T` |  |  | 在 --ref-p 下实测的升华温度 / K |
| `--ref-p` | 1.0 |  | 参考点的压力 / Pa |
| `--p-vap` | 0.01,0.1,1 |  | 计算升华温度所用的蒸发源蒸气压 / Pa |
| `--bde` |  |  | 最弱键的 BDE(S0) / eV |
| `--bde-json` |  |  | bde-read 的 JSON (取最弱键) |
| `--A` | 1000000000000000.0 |  | 均裂的指前因子 / s⁻¹ |
| `--k-crit` | 1e-05 |  | 视为分解的均裂速率 / s⁻¹ |
| `--out` |  |  | 输出文件前缀 |

<a id="cmd-device-diagram"></a>

### `device-diagram`

OLED 能级图；注入台阶、发光体上的陷阱与三重态限域

用法: `mobility_tool device-diagram [-h] --stack STACK [--levels LEVELS] [--emitter-name EMITTER_NAME] [--emitter-ip EMITTER_IP] [--emitter-ea EMITTER_EA] [--emitter-s1 EMITTER_S1] [--emitter-t1 EMITTER_T1] [--host-name HOST_NAME] [--host-ip HOST_IP] [--host-ea HOST_EA] [--host-t1 HOST_T1] [--barrier-warn BARRIER_WARN] [--trap-warn TRAP_WARN] [--t1-margin T1_MARGIN] [--out OUT]`

| 选项 | 默认值 | 可选值 | 说明 |
|---|---|---|---|
| `--stack` (必填) |  |  | 各层用 \| 分隔，例如 'ITO \| HAT-CN \| TAPC \| EML(mCP:emitter) \| TPBi \| LiF/Al' |
| `--levels` |  |  | 自己的能级表 (JSON 或 CSV，列 name/homo/lumo/t1/s1/wf/role/cgl) |
| `--emitter-name` | emitter |  | 图中发光分子的名称 |
| `--emitter-ip` |  |  | 发光体 HOMO 能级 (固态 IP) / eV |
| `--emitter-ea` |  |  | 发光体 LUMO 能级 (固态 EA) / eV |
| `--emitter-s1` |  |  | emitter S1 energy / eV |
| `--emitter-t1` |  |  | emitter T1 energy / eV (三重态 confinement) |
| `--host-name` | host |  | 图中主体的名称 |
| `--host-ip` |  |  | host HOMO level (solid-state IP) / eV |
| `--host-ea` |  |  | host LUMO level (solid-state EA) / eV |
| `--host-t1` |  |  | host T1 energy / eV |
| `--barrier-warn` | 0.3 |  | 报告大于此值的台阶 / eV |
| `--trap-warn` | 0.3 |  | 报告深于此值的陷阱 / eV |
| `--t1-margin` | 0.1 |  | 报告 T1 比发光体高出不足此值的相邻层 / eV |
| `--out` |  |  | 输出文件前缀 |

<a id="cmd-phosphor"></a>

### `phosphor`

由 T1 三个子能级计算磷光：零场分裂、辐射速率、τ(T) 与 PLQY(T)；拟合实测寿命

用法: `mobility_tool phosphor [-h] [--orca-soc ORCA_SOC] [--levels-cm LEVELS_CM] [--f F] [--kr KR] [--knr KNR] [--n N] [--temps TEMPS] [--exp-tau EXP_TAU] [--out OUT]`

| 选项 | 默认值 | 可选值 | 说明 |
|---|---|---|---|
| `--orca-soc` |  |  | ORCA SOC-TDDFT 输出 (最低三个 SOC 态) |
| `--levels-cm` |  |  | 或者：三个子能级的能量 / cm⁻¹ |
| `--f` |  |  | 配合 --levels-cm：各子能级的振子强度 |
| `--kr` |  |  | 配合 --levels-cm：辐射速率 / s⁻¹ |
| `--knr` |  |  | 各子能级的非辐射速率 / s⁻¹ |
| `--n` | 1.0 |  | 介质折射率 (k_r ∝ n²；1：气相) |
| `--temps` | 4,10,20,50,77,150,200,250,300 |  | 温度 / K |
| `--exp-tau` |  |  | 实测寿命 'T:τ_μs,…'，用于拟合零场分裂与子能级速率 |
| `--out` |  |  | 输出文件前缀 |

<a id="cmd-theta-calib"></a>

### `theta-calib`

用同系列有实验值的发光分子校准计算的水平偶极比 Θ (蒸镀 MD 偏向平躺)：S = 1 − 3Θ/2，S_exp = k·S_calc，留一法误差，校准后的 Θ 供 outcouple --theta-json 使用

用法: `mobility_tool theta-calib [-h] [--ref [REF ...]] [--predict [PREDICT ...]] [--table TABLE] [--model {scale,linear,auto}] [--out OUT] [--write-dir WRITE_DIR]`

| 选项 | 默认值 | 可选值 | 说明 |
|---|---|---|---|
| `--ref` |  |  | 参照分子 '计算=实验'：左边为 theta JSON 或数值，右边为实验 Θ (小数或百分数)，例如 A_theta.json=0.92 B_theta.json=94 |
| `--predict` |  |  | 待预测的分子：theta JSON (theta --out) 或数值 |
| `--table` |  |  | 也可 (或另外) 给 CSV：列 name、theta_calc (数值或 theta JSON)、theta_exp (待预测的分子留空) |
| `--model` | scale | scale, linear, auto | scale：S_exp = k·S_calc (保持各向同性，一个参照分子即可)；linear：S_exp = a + b·S_calc (≥ 4 个参照分子)；auto：≥ 4 个参照分子且计算 S 有跨度时用 linear，否则 scale |
| `--out` |  |  | 写出拟合参数、留一法误差与全部校准值的 JSON |
| `--write-dir` |  |  | 为每个分子写出 <名称>_theta_cal.json 的文件夹 (供 outcouple --theta-json、color --theta-json 使用) |

<a id="cmd-tg-fit"></a>

### `tg-fit`

由降温 ρ(T) 求玻璃化温度：双线拟合、R²–T 山顶法 (Lin 2021) 与双曲线拟合 (Patrone 2016)，bootstrap 误差

用法: `mobility_tool tg-fit [-h] [--window WINDOW] [--bin BIN] [--bootstrap BOOTSTRAP] [--seed SEED] [--prefer {r2,two-line,hyperbola}] [--out OUT] data`

| 选项 | 默认值 | 可选值 | 说明 |
|---|---|---|---|
| `data` (必填) |  |  | bulk-run 的 bulk.json、含 Temperature 与 Density 的 gmx energy xvg，或 T、ρ 两列表格 |
| `--window` | 200 |  | R²–T 方法的窗口 a / K，如 150,200,250 |
| `--bin` |  |  | 按此宽度 (K) 的温度区间平均数据点 |
| `--bootstrap` | 200 |  | 误差估计的 bootstrap 样本数 (0：不计算) |
| `--seed` | 1 |  | bootstrap 随机种子 |
| `--prefer` | r2 | r2, two-line, hyperbola | tg-calib 从 JSON 中取哪种方法的 Tg |
| `--out` |  |  | JSON 与图的文件名前缀 |

<a id="cmd-tg-calib"></a>

### `tg-calib`

用实测 Tg 校准计算 Tg (线性拟合，留一法误差)

用法: `mobility_tool tg-calib [-h] [--ref [REF ...]] [--table TABLE] [--predict [PREDICT ...]] [--out OUT]`

| 选项 | 默认值 | 可选值 | 说明 |
|---|---|---|---|
| `--ref` |  |  | 参考化合物：name=Tg_MD:Tg_exp、Tg_MD=Tg_exp 或 tg-fit.json=Tg_exp (K；加后缀 C 表示 °C) |
| `--table` |  |  | csv：name、Tg_sim、Tg_exp (K) 或 Tg_sim_C、Tg_exp_C (°C) |
| `--predict` |  |  | 新化合物的计算 Tg (K，或加后缀 C) |
| `--out` |  |  | JSON 与图的文件名前缀 |

<a id="cmd-order"></a>

### `order`

薄膜中分子轴的序参量 (长轴、平面法线 S_z、深度剖面)，同 Scherer 2024

用法: `mobility_tool order [-h] [--resname RESNAME] [--atoms ATOMS] [--frames FRAMES] [--trim-bottom TRIM_BOTTOM] [--trim-top TRIM_TOP] [--slabs SLABS] [--T T] [--out OUT] film [film ...]`

| 选项 | 默认值 | 可选值 | 说明 |
|---|---|---|---|
| `film` (必填) |  |  | 薄膜结构 (.gro / .pdb，可含多帧)；可给多个薄膜或 film-setup --seeds 的种子文件夹：各种子的均值 ± 标准差 |
| `--resname` |  |  | 残基名 (默认：数量最多的残基) |
| `--atoms` |  |  | 残基内用于定义分子轴的原子序号，如共轭核 1-24 (默认：重原子) |
| `--frames` |  |  | 帧序号 (从 0 开始)，如 0,5,10 (默认：全部) |
| `--trim-bottom` |  |  | 去掉最低质心以上这么多 nm |
| `--trim-top` |  |  | 去掉最高质心以下这么多 nm |
| `--slabs` | 5 |  | 深度剖面的分层数 |
| `--T` |  |  | 沉积温度 / K (记录下来供 order-model 使用) |
| `--out` |  |  | JSON 文件名前缀 |

<a id="cmd-order-model"></a>

### `order-model`

拟合沉积过程中分子取向的速率模型 S(T) = [S_f + η S_u]/(1 + η)，并预测其它温度与沉积速率下的 S

用法: `mobility_tool order-model [-h] [--Sf SF] [--Su SU] [--T-pred T_PRED] [--rate-factor RATE_FACTOR] [--out OUT] table`

| 选项 | 默认值 | 可选值 | 说明 |
|---|---|---|---|
| `table` (必填) |  |  | 两列表格：T / K、S |
| `--Sf` |  |  | 固定平躺分子的序参量 |
| `--Su` |  |  | 固定直立分子的序参量 |
| `--T-pred` |  |  | 预测用的温度 / K，如 300,320 |
| `--rate-factor` |  |  | 沉积速率按这些倍数改变，如 1e-3,1e-6 |
| `--out` |  |  | JSON 与图的文件名前缀 |

<a id="cmd-multipole"></a>

### `multipole`

由 Gaussian 输出计算分子坐标系中的偶极矩与四极矩 (沿长轴与 π 平面法线的 Θ，即 Qπ)

用法: `mobility_tool multipole [-h] [--source {density,charges}] [--out OUT] logs [logs ...]`

| 选项 | 默认值 | 可选值 | 说明 |
|---|---|---|---|
| `logs` (必填) |  |  | Gaussian 输出 (单点或优化) |
| `--source` | density | density, charges | 使用 Gaussian 打印的矩 (电子密度) 或输出中的原子电荷 |
| `--out` |  |  | JSON (一个文件) 或 csv 前缀 (多个文件) |

<a id="cmd-film-dipoles"></a>

### `film-dipoles`

MD 薄膜中分子偶极矩的分布 (构象展宽)，由 MD 坐标与分子的原子电荷计算

用法: `mobility_tool film-dipoles [-h] --charges CHARGES [--resname RESNAME] [--frames FRAMES] [--gas GAS] [--out OUT] film`

| 选项 | 默认值 | 可选值 | 说明 |
|---|---|---|---|
| `film` (必填) |  |  | 薄膜或体相结构 (.gro / .pdb) |
| `--charges` (必填) |  |  | 含 ESP 电荷的 Gaussian 输出，或按残基原子顺序排列的电荷列表 |
| `--resname` |  |  | 残基名 (默认：数量最多的残基) |
| `--frames` |  |  | 帧序号 (从 0 开始) (默认：全部) |
| `--gas` |  |  | 孤立分子的 Gaussian 输出 (气相偶极矩，用于对比) |
| `--out` |  |  | JSON 与图的文件名前缀 |

<a id="cmd-ct-number"></a>

### `ct-number`

激发态在片段之间的电荷转移数 (跃迁密度的 Löwdin Ω 分析)、ΔE_ST 与 Lin 2021 的近简并三重态判据

用法: `mobility_tool ct-number [-h] --frag FRAG [FRAG ...] [--states STATES] [--tn-window TN_WINDOW] [--tn-dct TN_DCT] [--out OUT] fchk log`

| 选项 | 默认值 | 可选值 | 说明 |
|---|---|---|---|
| `fchk` (必填) |  |  | TD 计算对应基态的 fchk |
| `log` (必填) |  |  | Gaussian TD 输出 (单重态、三重态或 50-50) |
| `--frag` (必填) |  |  | 片段 NAME=原子，如 core=1-24 arms=25-80 (未列出的原子组成片段 rest) |
| `--states` |  |  | 激发态序号，如 1-6 (默认：全部) |
| `--tn-window` | 0.1 |  | \|E(S1) − E(Tn)\| 窗口 / eV |
| `--tn-dct` | 0.5 |  | 判据要求的最小 \|CT(S1) − CT(Tn)\| |
| `--out` |  |  | JSON 文件名前缀 |

<a id="cmd-fmo-ratio"></a>

### `fmo-ratio`

给体与受体片段的前线轨道比 R_A、R_D (电荷转移激发与局域激发的竞争)

用法: `mobility_tool fmo-ratio [-h] --donor DONOR --acceptor ACCEPTOR [--out OUT]`

| 选项 | 默认值 | 可选值 | 说明 |
|---|---|---|---|
| `--donor` (必填) |  |  | 给体片段的 fchk / Gaussian 输出，或 HOMO,LUMO (eV；负数请写成 --donor=-5.5,-1.0) |
| `--acceptor` (必填) |  |  | 受体片段的 fchk / Gaussian 输出，或 HOMO,LUMO |
| `--out` |  |  | JSON file |

<a id="cmd-screen"></a>

### `screen`

按规则筛选与排序分子 (IE/EA 窗口、ΔE_ST、近简并三重态判据、偶极、Qπ、EL 估计)

用法: `mobility_tool screen [-h] [--table [TABLE ...]] [--collect [COLLECT ...]] [--name-regex NAME_REGEX] [--preset [PRESET ...]] [--rule [RULE ...]] [--el-shift EL_SHIFT] [--tn-window TN_WINDOW] [--tn-dct TN_DCT] [--strict] [--sort SORT] [--descending] [--top TOP] [--out OUT]`

| 选项 | 默认值 | 可选值 | 说明 |
|---|---|---|---|
| `--table` |  |  | csv：name 与各物理量 (IE、EA、S1、T1、CT_S1 …) |
| `--collect` |  |  | 含 ct-number、multipole、omega-read JSON 输出的文件夹 (或文件) |
| `--name-regex` |  |  | 从文件名提取分子名的正则表达式 |
| `--preset` |  |  | 规则集：tadf-single-layer、trap-free-film |
| `--rule` |  |  | 规则，如 'IE<=6.2' 'dEST<0.1' 'dipole<2' |
| `--el-shift` |  |  | EL 峰值 = S1 − 平移量 (eV；Lin 2021 取 0.266) |
| `--tn-window` | 0.1 |  | 近简并三重态窗口 / eV |
| `--tn-dct` | 0.5 |  | 近简并三重态要求的最小 \|ΔCT\| |
| `--strict` |  |  | 缺少的物理量按不满足规则处理 |
| `--sort` |  |  | 按此物理量排序，如 dest |
| `--descending` |  |  | 从大到小排序 |
| `--top` | 30 |  | 打印的行数 |
| `--out` |  |  | csv 与图的文件名前缀 |

<a id="cmd-bench-ref"></a>

### `bench-ref`

无定形 OLED 材料的文献参考数据 (Mondal 2021、Scherer 2024、Lin 2021) 及与你的结果的对比

用法: `mobility_tool bench-ref [-h] [--dataset {mondal2021,scherer2024,lin2021tadf,exp4}] [--results RESULTS] [--list] [--write WRITE] [--detail] [--out OUT]`

| 选项 | 默认值 | 可选值 | 说明 |
|---|---|---|---|
| `--dataset` | mondal2021 | mondal2021, scherer2024, lin2021tadf, exp4 | 参考数据集 |
| `--results` |  |  | csv：name 与各物理量 (见 --list) |
| `--list` |  |  | 列出数据集及其物理量 |
| `--write` |  |  | 与 --list 一起使用：把数据集写成 csv 到此文件夹 |
| `--detail` |  |  | 逐条列出参考值及其方法、条件和出处 (exp4：TAPC、NPB、CBP、mCP 的实验值) |
| `--out` |  |  | JSON 与图的文件名前缀 |

<a id="cmd-torsion-gen"></a>

### `torsion-gen`

二面角柔性扫描的 Gaussian 输入 (供 torsion-fit 使用)

用法: `mobility_tool torsion-gen [-h] --atoms ATOMS [--step STEP] [--level LEVEL] [--charge CHARGE] [--mult MULT] [--nproc NPROC] [--mem MEM] [--out OUT] structure`

| 选项 | 默认值 | 可选值 | 说明 |
|---|---|---|---|
| `structure` (必填) |  |  | 优化后的结构 (xyz / gjf / log / fchk / pdb) |
| `--atoms` (必填) |  |  | 二面角 i,j,k,l (原子序号从 1 开始) |
| `--step` | 10.0 |  | 扫描步长 / 度 (默认 10 → 36 个点) |
| `--level` | B3LYP/6-31G(d) EmpiricalDispersion=GD3BJ |  | 方法 / 基组 |
| `--charge` |  |  | 分子电荷 (默认 0) |
| `--mult` | 1 |  | 中性分子的自旋多重度 (默认 1) |
| `--nproc` | 8 |  | 每个高斯任务的核数 (%nprocshared) |
| `--mem` | 8GB |  | 每个高斯任务的内存 (%mem)，如 16GB |
| `--out` |  |  | 输入文件名 |

<a id="cmd-torsion-fit"></a>

### `torsion-fit`

拟合二面角势能曲线 (柔性扫描，可减去不含该二面角项的力场) 为傅里叶 / RB 项：itp 行、势垒、构象布居

用法: `mobility_tool torsion-fit [-h] --qm QM [--atoms ATOMS] [--mm MM] [--unit {auto,hartree,kj,kcal}] [--terms TERMS] [--asym] [--weight-T WEIGHT_T] [--temp TEMP] [--out OUT]`

| 选项 | 默认值 | 可选值 | 说明 |
|---|---|---|---|
| `--qm` (必填) |  |  | Gaussian 柔性扫描 log (配合 --atoms) 或 φ、E 两列表格 |
| `--atoms` |  |  | 二面角 i,j,k,l (从 1 开始)；读 Gaussian log 时需要 |
| `--mm` |  |  | 关闭该二面角项后力场的 φ、E_MM 表 (kJ/mol) |
| `--unit` | auto | auto, hartree, kj, kcal | 表格的能量单位 |
| `--terms` | 4 |  | 傅里叶项数 (≤ 5 时同时给出 RB 形式) |
| `--asym` |  |  | 同时拟合 sin 项 (不对称曲线；不给 RB 形式) |
| `--weight-T` |  |  | 按此温度 (K) 的玻尔兹曼权重拟合 |
| `--temp` | 300.0 |  | 计算构象布居的温度 / K |
| `--out` |  |  | JSON、itp 与图的文件名前缀 |

<a id="cmd-ff-charges"></a>

### `ff-charges`

把 QM 计算的电荷写入 itp：键连图对应、等价原子平均、缩放、总电荷取整、偶极检查

用法: `mobility_tool ff-charges [-h] --itp ITP --charges CHARGES [--kind {auto,esp,cm5,mulliken}] [--scale SCALE] [--total TOTAL] [--no-sym] [--out OUT]`

| 选项 | 默认值 | 可选值 | 说明 |
|---|---|---|---|
| `--itp` (必填) |  |  | 要更新的分子 itp (需要 [ atoms ] 与 [ bonds ]) |
| `--charges` (必填) |  |  | Gaussian 输出 (ESP / CM5 / Mulliken)，或每行为 '元素 x y z q' 的文件 (电荷划分程序给出的原子电荷) |
| `--kind` | auto | auto, esp, cm5, mulliken | 从 Gaussian 输出读取的电荷类型 (auto：依次 ESP、CM5、Mulliken) |
| `--scale` | 1.0 |  | 所有电荷乘以此系数 (例如凝聚相 CM5 用 1.2) |
| `--total` |  |  | 总电荷 (默认取最近的整数) |
| `--no-sym` |  |  | 不对对称等价原子取平均 |
| `--out` |  |  | 新的 itp (默认 <itp>_q.itp) |

<a id="cmd-ff-build"></a>

### `ff-build`

由优化结构直接生成单个分子的力场，不需要外部拓扑程序：键长键角取自几何结构，外部程序型原子类型，按键类别给二面角，快速电荷或 ESP 电荷；写出 itp + gro，可直接用于 bulk-setup / film-setup / md-setup

用法: `mobility_tool ff-build [-h] [--name NAME] [--charges CHARGES] [--kind {auto,esp,cm5,mulliken}] [--scale SCALE] [--total TOTAL] [--no-sym] [--out OUT] structure`

| 选项 | 默认值 | 可选值 | 说明 |
|---|---|---|---|
| `structure` (必填) |  |  | 优化后的结构 (xyz / gjf / log / fchk / pdb) |
| `--name` |  |  | 分子名与残基名 (前 5 个字符作残基名) |
| `--charges` |  |  | Gaussian 输出 (ESP / CM5 / Mulliken) 或每行 'element x y z q' 的电荷表；默认：快速 Gasteiger–Marsili 电荷 |
| `--kind` | auto | auto, esp, cm5, mulliken | 从 Gaussian 输出读取的电荷类型 (auto：依次 ESP、CM5、Mulliken) |
| `--scale` | 1.0 |  | 所有电荷乘以此系数 (例如凝聚相 CM5 用 1.2) |
| `--total` |  |  | 分子总电荷 |
| `--no-sym` |  |  | 不对对称等价原子取平均 |
| `--out` | ff |  | 输出文件夹 |

<a id="cmd-cg-map"></a>

### `cg-map`

分子的粗粒化映射 (环与重原子组 → 珠子)，并把全原子 MD 帧映射为粗粒化帧

用法: `mobility_tool cg-map [-h] [--mapping MAPPING] [--ring-beads RING_BEADS] [--size SIZE] [--gro GRO] [--resname RESNAME] [--out OUT] structure`

| 选项 | 默认值 | 可选值 | 说明 |
|---|---|---|---|
| `structure` (必填) |  |  | 参考分子 (xyz / gjf / log / fchk / pdb)，原子顺序与 MD 相同 |
| `--mapping` |  |  | 映射文件：每行一个珠子 'NAME: 1-6,13,14' (默认自动映射) |
| `--ring-beads` | 1 |  | 自动映射中每个环的珠子数 (1–3) |
| `--size` | 4 |  | 非环珠子最多包含的重原子数 |
| `--gro` |  |  | 要映射的全原子 MD 帧 (.gro) |
| `--resname` |  |  | --gro 中该分子的残基名 |
| `--out` |  |  | 输出文件前缀 |

<a id="cmd-cg-bonded"></a>

### `cg-bonded`

由映射后全原子分布的玻尔兹曼反演得到粗粒化成键参数：CG itp、表格、图

用法: `mobility_tool cg-bonded [-h] --mapping MAPPING --gro GRO [--temp TEMP] [--name NAME] [--eps EPS] [--k-max K_MAX] [--out OUT]`

| 选项 | 默认值 | 可选值 | 说明 |
|---|---|---|---|
| `--mapping` (必填) |  |  | cg-map 输出的 _mapping.json |
| `--gro` (必填) |  |  | cg-map 输出的粗粒化帧 (映射后的全原子 MD) |
| `--temp` | 300.0 |  | 全原子 MD 的温度 / K |
| `--name` | CGMOL |  | itp 中的分子名 |
| `--eps` | 2.0 |  | 珠子 LJ ε 的初始值 / kJ mol⁻¹ |
| `--k-max` |  |  | 键力常数上限 / kJ mol⁻¹ nm⁻² (过硬的键限制时间步长) |
| `--out` |  |  | 输出文件前缀 |

<a id="cmd-cg-ibi"></a>

### `cg-ibi`

由珠子 RDF 的迭代玻尔兹曼反演得到粗粒化非键势 (可加压强修正)：每个珠子类型对一个 GROMACS 表格

用法: `mobility_tool cg-ibi [-h] [--mapping MAPPING] [--target TARGET] [--state STATE] [--current CURRENT] [--temp TEMP] [--alpha ALPHA] [--pressure PRESSURE] [--p-target P_TARGET] [--p-scale P_SCALE] [--r-max R_MAX] [--dr DR] [--table-ext TABLE_EXT] [--out OUT]`

| 选项 | 默认值 | 可选值 | 说明 |
|---|---|---|---|
| `--mapping` |  |  | cg-map 输出的 _mapping.json (第一次迭代) |
| `--target` |  |  | 映射后的全原子帧 (cg-map 的 .gro)：目标 RDF (第一次迭代) |
| `--state` |  |  | 上一次迭代的 ibi_state.json |
| `--current` |  |  | 用上一次表格运行的粗粒化 MD 帧 |
| `--temp` | 300.0 |  | 温度 / K (第一次迭代) |
| `--alpha` | 0.2 |  | IBI 阻尼系数 |
| `--pressure` |  |  | 粗粒化运行的压强 / bar (加线性修正) |
| `--p-target` | 1.0 |  | 目标压强 / bar |
| `--p-scale` | 0.1 |  | 压强修正的大小 / kT |
| `--r-max` | 15.0 |  | 势的截断距离 / Å |
| `--dr` | 0.2 |  | RDF 分箱宽度 / Å |
| `--table-ext` | 1.0 |  | 表格延伸到此距离 / nm |
| `--out` |  |  | 输出文件夹 (默认 cg_ibi 或 --state 所在文件夹) |

<a id="cmd-cg-speedup"></a>

### `cg-speedup`

粗粒化模型的时间标度因子：同温度下粗粒化与映射后全原子轨迹的质心扩散之比

用法: `mobility_tool cg-speedup [-h] --aa AA --cg CG --mapping MAPPING [--resname RESNAME] [--dt-aa DT_AA] [--dt-cg DT_CG] [--out OUT]`

| 选项 | 默认值 | 可选值 | 说明 |
|---|---|---|---|
| `--aa` (必填) |  |  | 映射后的全原子帧 (cg-map --gro 输出的 .gro) |
| `--cg` (必填) |  |  | 粗粒化 MD 帧 (.gro，相同分子与温度) |
| `--mapping` (必填) |  |  | cg-map 输出的 _mapping.json |
| `--resname` |  |  | 残基名 (默认：珠子数相符的全部分子) |
| `--dt-aa` |  |  | 全原子帧间隔 / ps (默认取 gro 标题中的 t=) |
| `--dt-cg` |  |  | 粗粒化帧间隔 / ps (默认取 gro 标题中的 t=) |
| `--out` |  |  | JSON 与图的文件名前缀 |

<a id="cmd-cg-backmap"></a>

### `cg-backmap`

粗粒化薄膜 → 全原子薄膜：每个分子选与珠子最吻合的全原子构象并叠合；写出拓扑、能量最小化与弛豫输入

用法: `mobility_tool cg-backmap [-h] --species SPECIES [SPECIES ...] [--library [LIBRARY ...]] [--frame FRAME] [--contact CONTACT] [--ff-top FF_TOP] [--expand EXPAND] [--max-conf MAX_CONF] [--k-best K_BEST] [--temp TEMP] [--rc RC] [--relax-ps RELAX_PS] [--out OUT] [--run] [--gmx GMX] [--nt NT] film`

| 选项 | 默认值 | 可选值 | 说明 |
|---|---|---|---|
| `film` (必填) |  |  | 粗粒化薄膜帧 (.gro，如 --cg 薄膜 film-run 得到的 final_frames.gro) |
| `--species` (必填) |  |  | 粗粒化薄膜中每个残基名一项：NAME=mapping.json,aa.itp[,全原子几何] |
| `--library` |  |  | 作为构象库的全原子 MD 帧 (.gro)，NAME=文件 表示只用于该物种 |
| `--frame` | -1 |  | 粗粒化薄膜的帧号 (默认最后一帧) |
| `--contact` | 1.0 |  | 视为碰撞的分子间原子距离 / Å |
| `--ff-top` |  |  | 全原子 topol.top：itp 中没有原子类型时，从中取 [ defaults ] / [ atomtypes ] |
| `--expand` | 1.0 |  | 先把粗粒化薄膜按此因子放大，例如粗粒化薄膜较密时取 (ρ_CG/ρ_全原子)^(1/3) |
| `--max-conf` | 2000 |  | 构象库最多保留的构象数 (随机抽取) |
| `--k-best` | 8 |  | 每个碰撞分子尝试的构象数 (按珠子 RMSD 从小到大) |
| `--temp` | 300.0 |  | 弛豫温度 / K |
| `--rc` | 1.2 |  | 截断半径 / nm |
| `--relax-ps` | 50.0 |  | 弛豫时长 / ps |
| `--out` | backmap |  | 输出文件夹 |
| `--run` |  |  | 用 GROMACS 运行能量最小化与弛豫 |
| `--gmx` | gmx |  | GROMACS 命令或完整路径 |
| `--nt` | 8 |  | mdrun 线程数 |

<a id="cmd-gsp"></a>

### `gsp`

由 MD 电荷计算蒸镀薄膜的自发取向极化与表面电势 (mV/nm)

用法: `mobility_tool gsp [-h] [--film-dir FILM_DIR] [--charges [CHARGES ...]] [--eps EPS] [--trim TRIM] [--dz DZ] [--thickness THICKNESS] [--out OUT] [film ...]`

| 选项 | 默认值 | 可选值 | 说明 |
|---|---|---|---|
| `film` (必填) |  |  | 薄膜帧 (.gro；默认 --film-dir 中的 final_frames.gro)；可给多个薄膜或 film-setup --seeds 的种子文件夹：均值 ± 标准差 |
| `--film-dir` |  |  | film-setup 目录：从其中的 itp 读取电荷 |
| `--charges` |  |  | NAME=文件：残基 NAME 的电荷 (itp、Gaussian 输出或每行一个值) |
| `--eps` | 3.0 |  | 屏蔽电势的电子介电常数 (≈ n²，可由 refractive 得到) |
| `--trim` | 10.0 |  | 计算内部极化时薄膜底部与顶部各去掉的厚度 / Å |
| `--dz` | 0.5 |  | 电荷分布的分箱宽度 / Å |
| `--thickness` |  |  | 同时给出该厚度薄膜的表面电势 / nm |
| `--out` |  |  | JSON 与图的文件名前缀 |

<a id="cmd-tsl"></a>

### `tsl`

由计算的态密度 (位点能或 σ) 模拟热释光 (TSL) 发光曲线，并与实测曲线比较

用法: `mobility_tool tsl [-h] [--sigma SIGMA] [--energies ENERGIES] [--column COLUMN] [--flip] [--bw BW] [--n0 N0] [--density DENSITY] [--mw MW] [--alpha ALPHA] [--nu0 NU0] [--beta BETA] [--t0 T0] [--tmax TMAX] [--dT DT] [--dwell DWELL] [--p-rec P_REC] [--exp EXP] [--out OUT]`

| 选项 | 默认值 | 可选值 | 说明 |
|---|---|---|---|
| `--sigma` |  |  | 高斯态密度的宽度 / eV |
| `--energies` |  |  | 位点能 / eV (CSV 或文本，如 film-sites 或 site-disorder 的输出) |
| `--column` |  |  | --energies 中的列名 (默认第一个数值列) |
| `--flip` |  |  | 能量取反号 (深能态须为低能量) |
| `--bw` |  |  | 位点能直方图的平滑宽度 / eV |
| `--n0` | 1e+21 |  | 位点密度 / cm⁻³ |
| `--density` |  |  | 薄膜密度 / g cm⁻³ (与 --mw 一起代替 --n0) |
| `--mw` |  |  | 摩尔质量 / g mol⁻¹ |
| `--alpha` | 2.0 |  | 局域长度 / Å |
| `--nu0` | 1000000000000.0 |  | 跳跃尝试频率 / s⁻¹ |
| `--beta` | 0.1 |  | 升温速率 / K s⁻¹ |
| `--t0` | 5.0 |  | 起始温度 / K |
| `--tmax` | 300.0 |  | 终止温度 / K |
| `--dT` | 0.25 |  | 温度步长 / K |
| `--dwell` | 600.0 |  | 激发到开始升温的时间 / s |
| `--p-rec` | 0.01 |  | 释放出的载流子发生复合的概率 |
| `--exp` |  |  | 实测发光曲线：T / K、强度 |
| `--out` |  |  | 输出文件前缀 (默认 tsl) |

<a id="cmd-cg-lj"></a>

### `cg-lj`

用短 NPT 模拟 (GROMACS) 把粗粒化模型的 12-6 对参数拟合到全原子珠子 RDF 与密度；新版 GROMACS 中代替 IBI 表格的解析方案

用法: `mobility_tool cg-lj [-h] --mapping MAPPING --itp ITP --target TARGET [--start START] [--temp TEMP] [--density DENSITY] [--state2 STATE2] [--iter ITER] [--ns NS] [--every EVERY] [--gmx GMX] [--nt NT] [--out OUT]`

| 选项 | 默认值 | 可选值 | 说明 |
|---|---|---|---|
| `--mapping` (必填) |  |  | cg-map 输出的 _mapping.json |
| `--itp` (必填) |  |  | cg-bonded 的粗粒化 itp |
| `--target` (必填) |  |  | 映射后的全原子帧 (cg-map --gro 输出的 .gro) |
| `--start` |  |  | 粗粒化起始结构 (默认 --target 的第一帧) |
| `--temp` | 300.0 |  | 全原子 MD 的温度 / K |
| `--density` |  |  | 目标密度 / g cm⁻³ (默认由 --target 计算) |
| `--state2` |  |  | 第二个全原子状态点 T:密度 (K:g cm⁻³)，用于约束内聚 |
| `--iter` | 12 |  | 最大迭代次数 |
| `--ns` | 1.0 |  | 每次 NPT 模拟的时长 / ns |
| `--every` | 4 |  | use every n-th target frame |
| `--gmx` | gmx |  | GROMACS 命令或完整路径 |
| `--nt` | 4 |  | mdrun 线程数 |
| `--out` | cg_lj |  | 输出文件夹 |

<a id="cmd-state-track"></a>

### `state-track`

按激发矢量重叠跟踪优化、扫描或多帧中的激发态：检测根翻转、给出连续的态标签、挑选目标态，并在正确的态上写重启输入

用法: `mobility_tool state-track [-h] [--root ROOT] [--min-overlap MIN_OVERLAP] [--select {lowest,bright,brightest,match,ct,le}] [--mult MULT] [--f-min F_MIN] [--ref REF] [--fchk FCHK] [--frag [FRAG ...]] [--color-overlap] [--write-restart WRITE_RESTART] [--charge CHARGE] [--spin-mult SPIN_MULT] [--out OUT] logs [logs ...]`

| 选项 | 默认值 | 可选值 | 说明 |
|---|---|---|---|
| `logs` (必填) |  |  | Gaussian TD 输出：一个优化 log，或按顺序排列的多个输出 |
| `--root` |  |  | 第一步跟踪的根 (默认：输出中标记为优化的根，否则为 1) |
| `--min-overlap` | 0.5 |  | 重叠低于此值时两个态不视为同一个态 |
| `--select` |  | lowest, bright, brightest, match, ct, le | 在最后一组激发态中挑选：最低、最低亮态 (f ≥ --f-min)、最亮、与 --ref 最匹配、电荷转移数最大 / 最小 (需要 --fchk 与 --frag) |
| `--mult` |  |  | 只在 Singlet、Triplet、Doublet … 中挑选 |
| `--f-min` | 0.05 |  | 亮态的振子强度下限 |
| `--ref` |  |  | --select match 的参考态 文件:N，如 fc_td.log:2 |
| `--fchk` |  |  | --select ct / le 所需的最后一个输出对应的 fchk |
| `--frag` |  |  | --select ct / le 的片段 名称=原子，如 D=1-20 A=21-40 |
| `--color-overlap` |  |  | 第二张图：每一步每个态的能量，按与参考态 (--ref，否则为第一步所跟踪的根) 的重叠着色 |
| `--write-restart` |  |  | 在被跟踪的态上写 Gaussian 输入 (取第一次翻转前一步的结构) |
| `--charge` |  |  | 重启输入的电荷 |
| `--spin-mult` | 1 |  | 重启输入的自旋多重度 |
| `--out` |  |  | JSON、CSV 与图的文件名前缀 |

<a id="cmd-diabat"></a>

### `diabat`

局域激发与电荷转移激发之间的透热态与耦合 (广义 Mulliken–Hush 与片段电荷差方法)，只需一个 TD 输出及其 fchk

用法: `mobility_tool diabat [-h] --states STATES --frag FRAG [FRAG ...] [--donor DONOR] [--acceptor ACCEPTOR] [--method {gmh,fcd,both}] [--ground] [--axis AXIS] [--dipoles DIPOLES] [--out OUT] fchk log`

| 选项 | 默认值 | 可选值 | 说明 |
|---|---|---|---|
| `fchk` (必填) |  |  | TD 计算对应基态的 fchk |
| `log` (必填) |  |  | Gaussian TD 输出 (每个态都打印了组态) |
| `--states` (必填) |  |  | 参与混合的激发态，如 1-3 或 1,4 |
| `--frag` (必填) |  |  | 片段 名称=原子，如 D=1-20 A=21-40 (未列出的原子组成片段 rest) |
| `--donor` |  |  | 给体片段 (默认：第一个) |
| `--acceptor` |  |  | 受体片段 (默认：第二个) |
| `--method` | both | gmh, fcd, both | 透热化所用的算符 |
| `--ground` |  |  | 包含基态 (与基态的耦合，如电荷复合) |
| `--axis` |  |  | GMH 的转移方向 x,y,z (默认：给体质心 → 受体质心) |
| `--dipoles` |  |  | GMH 使用的态偶极与跃迁偶极表 'i j μx μy μz' (e bohr)，代替点电荷偶极 |
| `--out` |  |  | JSON 文件名前缀 |

<a id="cmd-film-network"></a>

### `film-network`

与计算薄膜具有相同无序统计的大尺度网络的迁移率：薄膜网络周期平铺，位点能按相关随机场重新生成，耦合按跳跃距离重新抽取；给出 μ 随盒子尺寸的变化及极限 μ∞

用法: `mobility_tool film-network [-h] --sites SITES --pairs PAIRS [--lam LAM [LAM ...]] [--lambda-json LAMBDA_JSON] [--outer-auto] [--outer-temperature OUTER_TEMPERATURE] [--lam-out LAM_OUT] [--rate {mlj,mlj2,marcus,miller}] [--lam-split [LAM_SPLIT ...]] [--hw HW] [--gas [GAS ...]] [--carriers {hole,electron} [{hole,electron} ...]] [--temperature TEMPERATURE] [--sizes SIZES] [--seeds SEEDS] [--seed SEED] [--couplings {resample,keep}] [--corr CORR] [--fields [FIELDS ...]] [--experiment {,tof,sclc}] [--thickness THICKNESS] [--voltages [VOLTAGES ...]] [--density DENSITY] [--eps-r EPS_R] [--tof-films TOF_FILMS] [--trim TRIM] [--no-ablation] [--no-error-range] [--temperatures [TEMPERATURES ...]] [--out OUT]`

| 选项 | 默认值 | 可选值 | 说明 |
|---|---|---|---|
| `--sites` (必填) |  |  | site-disorder 的 _sites.csv (同 film-kmc) |
| `--pairs` (必填) |  |  | film-couplings 的 _pairs.csv (同 film-kmc) |
| `--lam` |  |  | 内重组能 / eV：一个值，或每个物种 RES=值 |
| `--lambda-json` |  |  | film-lambda 的 JSON：每种载流子的 λ、λ_out 与气相能级 (同 film-kmc)；--lam、--lam-out 优先 |
| `--outer-auto` |  |  | 确认平衡刚性位点并自动计算外重组能 |
| `--outer-temperature` | 300.0 |  | --outer-auto 所用平衡 MD 的温度 (K)，与输运温度无关 |
| `--lam-out` |  |  | 外重组能 (经典) / eV；MLJ 需要有限值 (默认取 --lambda-json，否则 0.1) |
| `--rate` | mlj | mlj, mlj2, marcus, miller | 跳跃速率模型 |
| `--lam-split` |  |  | 与 --rate mlj2 一起使用：每个物种 RES=λ1,λ2 (同 film-kmc) |
| `--hw` | 0.2 |  | MLJ 的有效量子模式 / eV |
| `--gas` |  |  | 主客体混合时的气相能级 (同 film-kmc) |
| `--carriers` | ['hole'] | hole, electron | 要计算的载流子类型 |
| `--temperature` | 300.0 |  | 温度 / K |
| `--sizes` | 1,2,3,4 |  | 超胞尺寸 N (N × N；z 方向也周期时为 N × N × N) |
| `--seeds` | 3 |  | 每个尺寸的随机网络数 |
| `--seed` | 1 |  | 随机数种子 |
| `--couplings` | resample | resample, keep | 按跳跃距离重新抽取耦合 (resample)，或随平铺直接复制 (keep) |
| `--corr` |  |  | 直接给出关联参数 a,ξ (ξ 单位 Å)，代替对薄膜的拟合 |
| `--fields` |  |  | 场强 / V/cm：最大网络的 μ(F) 与 Poole–Frenkel 斜率，用于与飞行时间实验在相同场强下比较，例如 1.66e5 2.5e5 3.33e5 4.13e5 |
| `--experiment` |  | , tof, sclc | 按实验条件计算迁移率：由 --thickness 与场强给出飞行时间 (tof，C·V 给出的上限) 或空间电荷限制电流 (sclc) 实验的载流子浓度 |
| `--thickness` |  |  | 实验薄膜厚度 / nm，例如 1200 |
| `--voltages` |  |  | 外加电压 / V (已减去内建电压)，代替 --fields；场强 = 电压 / 厚度 |
| `--density` |  |  | 载流子浓度 / cm⁻³；已知时填写，代替 --experiment 给出的值 |
| `--eps-r` | 3.0 |  | --experiment 用的薄膜相对介电常数 |
| `--tof-films` | 4 |  | 与 --experiment tof 一起用：计算光电流瞬态的全厚度随机薄膜数 (0 = 不算；1 µm 膜每个薄膜、每个场强约半分钟) |
| `--trim` |  |  | 去掉距膜上下表面该距离 (Å) 以内的分子 |
| `--no-ablation` |  |  | 不计算无关联位点能的对照 |
| `--no-error-range` |  |  | 不计算、不显示迁移率的数值误差范围 (默认给出) |
| `--temperatures` |  |  | 在这些温度 / K 下计算最大网络的 μ(T)，按实验的做法拟合 (GDM σ、Arrhenius E_a)，不含薄膜有限尺寸的误差，例如 200 225 250 275 300 325 350 |
| `--out` |  |  | JSON 与图的文件名前缀 |

<a id="cmd-film-units"></a>

### `film-units`

分子内的跳跃单元：把由弱耦合单元组成的分子 (例如两个三芳胺半边) 拆成单元，计算单元能量、分子内与单元间耦合；输出 film-kmc 用的位点与近邻对 CSV

用法: `mobility_tool film-units [-h] --gro GRO [GRO ...] --species SPECIES [SPECIES ...] --units RES=SPEC [RES=SPEC ...] --sites SITES --pairs PAIRS [--frames FRAMES] [--carriers {hole,electron} [{hole,electron} ...]] [--radius RADIUS] [--eps-scale EPS_SCALE] [--z-period {none,box}] [--induction] [--induction-inner INDUCTION_INNER] [--unit-lambda RES=SPEC [RES=SPEC ...]] [--lambda-json LAMBDA_JSON] [--export-fragments EXPORT_FRAGMENTS] [--no-loc] [--quiet] [--out OUT]`

| 选项 | 默认值 | 可选值 | 说明 |
|---|---|---|---|
| `--gro` (必填) |  |  | 与 site-disorder、film-couplings 相同的 .gro |
| `--species` (必填) |  |  | as in site-disorder |
| `--units` (必填) |  |  | 每种残基的单元：RES=auto (在 sp³ 碳处自动拆分) 或原子范围 RES=1-40;41-80 |
| `--sites` (必填) |  |  | site-disorder 的 _sites.csv (分子级) |
| `--pairs` (必填) |  |  | film-couplings 的 _pairs.csv (近邻表与周期像) |
| `--frames` |  |  | 每个 .gro 的最后 N 帧 (0 = 全部；与 site-disorder 相同) |
| `--carriers` | ['hole', 'electron'] | hole, electron | 要计算的载流子类型 |
| `--radius` | 20.0 |  | 定域项的环境半径 / Å |
| `--eps-scale` | 1.0 |  | EHT 单元能量差的缩放 (EHT 通常低估构象引起的能级变化) |
| `--z-period` | none | none, box | box：三维周期的体相玻璃 |
| `--induction` |  |  | 定域项加诱导能：每个单元的电荷放在可极化环境中计算 (Thole，同 site-disorder)，不只用永久电荷的电势 |
| `--induction-inner` | 10.0 |  | --induction：此距离 (Å) 内的分子自洽极化，其余按一阶 |
| `--unit-lambda` |  |  | 单元的重组能：RES=λ (eV，所有单元)、RES=λ1,λ2 (每个单元一个) 或 RES=中性freq输出,离子freq输出 (整分子 λ 的原子分解，按各单元上的离子电荷换算；需要 --lambda-json)。写出给 film-kmc 的 <前缀>_lambda.json |
| `--lambda-json` |  |  | film-lambda 的 JSON (λ、λ_out、气相能级)：在副本 (<前缀>_lambda.json) 中用单元 λ 替换分子 λ |
| `--export-fragments` |  |  | 把带氢封端 (切断的键上加 H) 的单元片段写到这个文件夹，用 reorg-gen 算每个单元的四点法 λ |
| `--no-loc` |  |  | 不加静电定域项 (电荷变化集中在一个单元而不是整个分子)；作对照 |
| `--quiet` |  |  | 减少输出 |
| `--out` |  |  | 输出文件前缀 (默认 film_units) |

<a id="cmd-film-kmc-mc"></a>

### `film-kmc-mc`

计算薄膜上的多载流子同时输运：显式载流子，含位点互斥与库仑排斥；给出 μ 随载流子浓度的变化，并与平均场结果和单载流子对照

用法: `mobility_tool film-kmc-mc [-h] --sites SITES --pairs PAIRS [--lam LAM [LAM ...]] [--lambda-json LAMBDA_JSON] [--lam-out LAM_OUT] [--rate {mlj,mlj2,marcus,miller}] [--lam-split [LAM_SPLIT ...]] [--hw HW] [--gas [GAS ...]] [--carrier {hole,electron,both}] [--lam-electron [LAM_ELECTRON ...]] [--k-rec K_REC] [--temperature TEMPERATURE] [--fractions FRACTIONS] [--field FIELD] [--direction {x,y,z}] [--eps-r EPS_R] [--r-cut R_CUT] [--steps STEPS] [--tile TILE] [--seed SEED] [--trim TRIM] [--no-mean-field] [--out OUT]`

| 选项 | 默认值 | 可选值 | 说明 |
|---|---|---|---|
| `--sites` (必填) |  |  | site-disorder 的 _sites.csv (同 film-kmc) |
| `--pairs` (必填) |  |  | film-couplings 的 _pairs.csv (同 film-kmc) |
| `--lam` |  |  | 内重组能 / eV：一个值，或每个物种 RES=值 |
| `--lambda-json` |  |  | film-lambda 的 JSON：每种载流子的 λ、λ_out 与气相能级 (同 film-kmc)；--lam、--lam-out 优先 |
| `--lam-out` |  |  | 外重组能 (经典) / eV；MLJ 需要有限值 (默认取 --lambda-json，否则 0.1) |
| `--rate` | mlj | mlj, mlj2, marcus, miller | 跳跃速率模型 |
| `--lam-split` |  |  | 与 --rate mlj2 一起使用：每个物种 RES=λ1,λ2 (同 film-kmc) |
| `--hw` | 0.2 |  | MLJ 的有效量子模式 / eV |
| `--gas` |  |  | 主客体混合时的气相能级 (同 film-kmc) |
| `--carrier` | hole | hole, electron, both | 本次计算的载流子类型；both：空穴与电子同时输运并复合 (各自的 μ、复合系数与 Langevin 值之比、激子在哪种分子上形成) |
| `--lam-electron` |  |  | 与 --carrier both 一起使用：电子的重组能 (与 --lam 不同时给出) |
| `--k-rec` |  |  | 与 --carrier both 一起使用：相邻分子上电子–空穴对的复合速率 / s⁻¹ (0 = 相遇即复合) |
| `--temperature` | 300.0 |  | 温度 / K |
| `--fractions` | 0.001,0.003,0.01,0.03 |  | 载流子浓度 n/N (每个位点的载流子数)；OLED 传输层典型值为 10⁻³–10⁻² |
| `--field` | 100000.0 |  | 漂移电场强度 / V cm⁻¹ |
| `--direction` | x | x, y, z | 电场方向 (必须是薄膜盒子的周期方向) |
| `--eps-r` | 3.0 |  | 屏蔽载流子间排斥的相对介电常数 |
| `--r-cut` |  |  | 库仑截断 / Å (默认取 30 Å 与半个盒长中较小者；--carrier both 时取半个盒长) |
| `--steps` | 40000 |  | 每次计算的跳跃步数 (前一半用于弛豫) |
| `--tile` |  |  | 薄膜超胞 N (默认：最低浓度下至少容纳 8 个载流子的最小 N) |
| `--seed` | 1 |  | 随机数种子 |
| `--trim` |  |  | 去掉距膜上下表面该距离 (Å) 以内的分子 |
| `--no-mean-field` |  |  | 跳过平均场对照 |
| `--out` |  |  | JSON 与图的文件名前缀 |

<a id="cmd-adp-disorder"></a>

### `adp-disorder`

由 CIF 中实测的原子位移参数求转移积分的动态无序：刚体 TLS 拟合，按目标温度采样，EHT 计算耦合；给出 σ_J 的上下限及各类运动的贡献

用法: `mobility_tool adp-disorder [-h] [--temp TEMP] [--t-meas T_MEAS] [--scale SCALE] [--samples SAMPLES] [--cutoff CUTOFF] [--min-j MIN_J] [--with-h] [--pi] [--seed SEED] [--tlt] [--plane PLANE] [--htau HTAU] [--size SIZE] [--realizations REALIZATIONS] [--eht-scale EHT_SCALE] [--out OUT] cif`

| 选项 | 默认值 | 可选值 | 说明 |
|---|---|---|---|
| `cif` (必填) |  |  | 含各向异性原子位移参数 (U_ij) 的单晶 CIF |
| `--temp` | 300.0 |  | 目标温度 / K |
| `--t-meas` |  |  | 测量温度 / K (默认取 CIF 中的值，没有则为 293 K) |
| `--scale` |  |  | 振幅缩放因子，代替 T/T_meas (如 1 表示保持实测振幅) |
| `--samples` | 100 |  | 每个二聚体、每种上下限的采样数 |
| `--cutoff` | 4.0 |  | 近邻搜索：最短原子间距 / Å |
| `--min-j` | 2.0 |  | 略去 \|J\| 小于此值的二聚体 / meV |
| `--with-h` |  |  | TLS 拟合中包含氢原子 (各向同性 U) |
| `--pi` |  |  | 用最高占据 / 最低空的 π 轨道 |
| `--seed` | 7 |  | 随机数种子 |
| `--tlt` |  |  | 同时用每条键的 σ 计算瞬态局域化迁移率 (上下限各一次) |
| `--plane` | ab |  | --tlt：输运平面 |
| `--htau` | 5.0 |  | --tlt：ħ/τ / meV |
| `--size` |  |  | --tlt：超胞大小 (0 为自动) |
| `--realizations` | 10 |  | --tlt：无序构型数 |
| `--eht-scale` | 1 |  | --tlt：EHT 耦合的缩放 (与 tlt 相同) |
| `--out` |  |  | JSON 与图的文件名前缀 |

<a id="cmd-tlt-map"></a>

### `tlt-map`

输运层的能带各向异性图：J̄、Θ、φ、三角回路符号 (是否受挫)、各向同性理想结构的瞬态局域化迁移率增益以及文献值

用法: `mobility_tool tlt-map [-h] [--plane PLANE] [--carrier {hole,electron} [{hole,electron} ...]] [--cutoff CUTOFF] [--min-frac MIN_FRAC] [--sigma SIGMA] [--adp-json ADP_JSON] [--htau HTAU] [--temp TEMP] [--size SIZE] [--realizations REALIZATIONS] [--no-tlt] [--eht-scale EHT_SCALE] [--ref REF] [--pi] [--out OUT] cif`

| 选项 | 默认值 | 可选值 | 说明 |
|---|---|---|---|
| `cif` (必填) |  |  | 晶体结构 |
| `--plane` | ab |  | 输运平面 (ab、bc、ac) |
| `--carrier` | ['hole', 'electron'] | hole, electron | 载流子 |
| `--cutoff` | 4.0 |  | 近邻搜索：最短原子间距 / Å |
| `--min-frac` | 0.1 |  | 小于最大耦合此比例的耦合不用于构成三角回路 |
| `--sigma` | 0.3 |  | 模型 TLT 的 σ_J/J |
| `--adp-json` |  |  | 从 adp-disorder 的结果读取 σ_J/J (上下限的几何平均) |
| `--htau` | 5.0 |  | 模型 TLT 的 ħ/τ / meV |
| `--temp` | 300.0 |  | 温度 / K |
| `--size` | 24 |  | 模型格子大小 |
| `--realizations` | 8 |  | 无序构型数 |
| `--no-tlt` |  |  | 只给出各向异性图，不计算模型 TLT |
| `--eht-scale` | bench |  | J̄ 与模型 TLT 所用 EHT 耦合的缩放 (默认 bench：按 DFT 二聚体投影法校准，可与文献值比较；1：不缩放) |
| `--ref` |  |  | 显示该材料的文献值 (如 rubrene、pentacene、C8-BTBT；'all' 显示整张表) |
| `--pi` |  |  | 用最高占据 / 最低空的 π 轨道 |
| `--out` |  |  | JSON 与图的文件名前缀 |

<a id="cmd-fet-check"></a>

### `fet-check`

与计算比较之前检查实测晶体管迁移率的可靠性：μ(V_G)、可靠性因子 r 与 μ_eff、阈值电压、扭折警告；由多个沟道长度求接触电阻与本征迁移率

用法: `mobility_tool fet-check [-h] [--mode {sat,lin}] [--vd VD] --length LENGTH --width WIDTH [--ci CI] [--eps EPS] [--thickness THICKNESS] [--window WINDOW] [--tlm TLM] [--vg-tlm VG_TLM] [--vth VTH] [--out OUT] transfer`

| 选项 | 默认值 | 可选值 | 说明 |
|---|---|---|---|
| `transfer` (必填) |  |  | 转移曲线：表格 V_G (V)、I_D (A) |
| `--mode` | sat | sat, lin | 饱和区或线性区 |
| `--vd` |  |  | 漏极电压 / V (线性区) |
| `--length` (必填) |  |  | 沟道长度 L / μm |
| `--width` (必填) |  |  | 沟道宽度 W / μm |
| `--ci` |  |  | 栅电容 / nF cm⁻² |
| `--eps` |  |  | 栅绝缘层的介电常数 |
| `--thickness` |  |  | 栅绝缘层厚度 / nm |
| `--window` | 2 |  | 平滑求导时每侧使用的点数 |
| `--tlm` |  |  | 不同沟道长度器件的表格 L_um、R_on_ohm |
| `--vg-tlm` | -40.0 |  | --tlm：电阻对应的栅压 / V |
| `--vth` |  |  | --tlm：阈值电压 / V (默认由转移曲线求得) |
| `--out` |  |  | JSON 与图的文件名前缀 |

<a id="cmd-mu-t"></a>

### `mu-t`

计算与实测迁移率的温度依赖：幂律指数 n (μ ∝ T^−n)、活化能、带状或热活化，以及两者对比

用法: `mobility_tool mu-t [-h] [--calc [CALC ...]] [--exp [EXP ...]] [--tmin TMIN] [--tmax TMAX] [--out OUT]`

| 选项 | 默认值 | 可选值 | 说明 |
|---|---|---|---|
| `--calc` |  |  | 计算数据：[名称=]文件 (表格 T、μ 或 JSON 行) |
| `--exp` |  |  | 实测数据：[名称=]文件 (表格 T、μ) |
| `--tmin` |  |  | 拟合的最低温度 / K |
| `--tmax` | 1000000000.0 |  | 拟合的最高温度 / K |
| `--out` |  |  | JSON 与图的文件名前缀 |

<a id="cmd-case"></a>

### `case`

内置示例案例 (真实分子)：复制输入文件、运行软件内步骤、与实验值对比

用法: `mobility_tool case [-h] [--to TO] [--force] [--dir DIR] [--only ONLY] [--keep-going] [--quiet] [--reference] [--out OUT] [--track {,demo,formal,all}] {list,info,open,run,compare} [name]`

| 选项 | 默认值 | 可选值 | 说明 |
|---|---|---|---|
| `action` (必填) |  | list, info, open, run, compare | list：列出案例；info：列出步骤；open：把案例复制到工作文件夹；run：在该文件夹中运行软件内步骤；compare：结果与实验值对比 |
| `name` (必填) |  |  | 案例名，例如 mcp |
| `--to` |  |  | open：目标文件夹 (默认：当前文件夹下以案例命名的文件夹) |
| `--force` |  |  | open：刷新已有文件夹中的案例文件 (保留你自己的输出) |
| `--dir` |  |  | run / compare：案例的工作文件夹 (默认：当前文件夹是该案例的副本时用当前文件夹，否则用案例的文件夹名) |
| `--only` |  |  | run：只运行这些步骤 (步骤名，逗号分隔) |
| `--keep-going` |  |  | run：某一步失败后继续运行后面的步骤 |
| `--quiet` |  |  | run：不显示各步骤的输出 |
| `--reference` |  |  | compare：使用案例附带的参考结果 |
| `--out` |  |  | compare：同时把结果写成 bench-ref 可读的 csv |
| `--track` |  | , demo, formal, all | info / run / compare：demo 演示版 (快速教学路线，run 与 compare 的默认值)、formal 正式版 (生产级输入，按实验测量条件对比) 或 all 全部 |

<a id="cmd-exp-compare"></a>

### `exp-compare`

实测光学数据与预测对比：PL / 吸收 / PLE / 磷光光谱 (峰位、半峰宽、起始、Stokes 位移、线形重叠)，寿命衰减曲线 (单 / 双指数，结合 PLQY 得到速率常数) 与椭偏 n、k；直接读取仪器导出的文本文件

用法: `mobility_tool exp-compare [-h] [--pl PL] [--abs ABS] [--ple PLE] [--phos PHOS] [--decay DECAY] [--irf IRF] [--nk NK] [--plqy PLQY] [--phi-prompt PHI_PROMPT] [--calc-spectrum CALC_SPECTRUM] [--calc-abs CALC_ABS] [--calc-pl CALC_PL] [--calc-phos CALC_PHOS] [--calc-td CALC_TD] [--td-fwhm TD_FWHM] [--td-shift TD_SHIFT] [--calc-rates CALC_RATES] [--temp TEMP] [--calc-nk CALC_NK] [--abs-band {lowest,max}] [--baseline {auto,edge,none}] [--time-unit {,ps,ns,us,ms,s}] [--nexp {1,2}] [--fit-start FIT_START] [--fit-end FIT_END] [--shift] [--unit {nm,eV}] [--out OUT]`

| 选项 | 默认值 | 可选值 | 说明 |
|---|---|---|---|
| `--pl` |  |  | 实测 PL (荧光) 光谱；文件@列号 或 文件@列名 选择列 |
| `--abs` |  |  | 实测吸收光谱 (吸光度或透过率) |
| `--ple` |  |  | 实测 PL 激发谱 (与计算吸收谱比较) |
| `--phos` |  |  | 实测磷光光谱 (低温或延迟门控) |
| `--decay` |  |  | 实测 PL 衰减曲线 (时间, 计数) |
| `--irf` |  |  | 衰减曲线的仪器响应 (同一时间轴)：重卷积拟合 |
| `--nk` |  |  | 实测 n、k (椭偏导出：波长或能量, n, k；或 n_o, k_o, n_e, k_e) |
| `--plqy` |  |  | 实测 PLQY (0–1)：由衰减曲线得到速率常数 |
| `--phi-prompt` |  |  | 实测 PLQY 中的瞬时部分 (默认由拟合的强度份额得到) |
| `--calc-spectrum` |  |  | spectrum 命令输出的 CSV (E_eV、吸收、荧光、磷光) |
| `--calc-abs` |  |  | 计算的吸收谱表格 (x, 强度) |
| `--calc-pl` |  |  | 计算的发射谱表格 (x, 强度) |
| `--calc-phos` |  |  | 计算的磷光谱表格 (x, 强度) |
| `--calc-td` |  |  | Gaussian 或 ORCA 激发态输出：竖直激发展宽为吸收谱 |
| `--td-fwhm` | 0.3 |  | --calc-td: 高斯半高全宽 / eV |
| `--td-shift` |  |  | --calc-td：激发能平移 / eV |
| `--calc-rates` |  |  | tadf、tvcf 或 emitter-report 的 JSON (k_r、k_ISC、k_RISC、τ、PLQY) |
| `--temp` | 300.0 |  | 计算速率对应的温度 / K |
| `--calc-nk` |  |  | refractive 的 JSON (带 --e0 或 --td) 或 n k 表 (--write-nk) |
| `--abs-band` | lowest | lowest, max | 比较哪个吸收谱带：能量最低的谱带 (S0→S1) 或最强的谱带 |
| `--baseline` | auto | auto, edge, none | 实测光谱的基线：auto (发射谱取最低点；吸收谱不扣)、edge (边缘)、none (不扣) |
| `--time-unit` |  | , ps, ns, us, ms, s | 表头没有写明时，衰减曲线的时间单位 |
| `--nexp` | 2 | 1, 2 | 拟合的最多指数项数 |
| `--fit-start` |  |  | 拟合区间起点 / ns (默认取最大值处) |
| `--fit-end` |  |  | 拟合区间终点 / ns |
| `--shift` |  |  | 作图：把每条计算谱带移到实测峰位 |
| `--unit` | nm | nm, eV | 光谱图的横轴 |
| `--out` |  |  | 输出文件前缀 (默认 exp_compare) |

<a id="cmd-film-uq"></a>

### `film-uq`

零场迁移率不确定性

用法: `mobility_tool film-uq [-h] [--carrier {hole,electron}] [--out OUT] --network NETWORK [--sigma-delta SIGMA_DELTA]`

| 选项 | 默认值 | 可选值 | 说明 |
|---|---|---|---|
| `--carrier` | hole | hole, electron | 载流子 |
| `--out` | film_uq |  | 输出前缀 |
| `--network` (必填) |  |  | 网络结果 |
| `--sigma-delta` |  |  | 无序扰动幅度 |

<a id="cmd-film-ensemble"></a>

### `film-ensemble`

独立形貌统计收敛

用法: `mobility_tool film-ensemble [-h] [--carrier {hole,electron}] [--out OUT] --plan PLAN [--filename FILENAME] [--tolerance TOLERANCE]`

| 选项 | 默认值 | 可选值 | 说明 |
|---|---|---|---|
| `--carrier` | hole | hole, electron | 载流子 |
| `--out` | film_ensemble |  | 输出前缀 |
| `--plan` (必填) |  |  | 独立形貌清单 |
| `--filename` | film_network.json |  | 各目录中的网络文件名 |
| `--tolerance` | 0.25 |  | 相对容差 |

<a id="cmd-film-outer"></a>

### `film-outer`

外重组能与来源

用法: `mobility_tool film-outer [-h] [--carrier {hole,electron}] [--out OUT] --sites SITES --pairs PAIRS [--temperature TEMPERATURE] [--min-frames MIN_FRAMES] [--geometry {unknown,qm,md}]`

| 选项 | 默认值 | 可选值 | 说明 |
|---|---|---|---|
| `--carrier` | hole | hole, electron | 载流子 |
| `--out` | film_outer |  | 输出前缀 |
| `--sites` (必填) |  |  | 位点能 |
| `--pairs` (必填) |  |  | 近邻对 |
| `--temperature` | 300.0 |  | Equilibrium MD 温度 / K |
| `--min-frames` | 5 |  | 最少接触帧数 |
| `--geometry` | unknown | unknown, qm, md | 声明位点几何来源 |

<a id="cmd-solvato"></a>

### `solvato`

溶剂化显色与主体极性：由基态与激发态偶极 (球形空腔反应场) 预测溶剂或刚性主体中的吸收、发射峰、Stokes 位移与 ΔE_ST；拟合实测溶剂系列 (Lippert–Mataga)

用法: `mobility_tool solvato [-h] [--s0 S0] [--s1 S1] [--mu-g MU_G] [--mu-e MU_E] [--td-s0 TD_S0] [--td-s1 TD_S1] [--e-abs E_ABS] [--e-em E_EM] [--e-t1 E_T1] [--t1-mode {none,le,ct}] [--mu-t MU_T] [--solvents SOLVENTS] [--host HOST] [--relax RELAX] [--electronic] [--radius RADIUS] [--mass MASS] [--density DENSITY] [--exp EXP] [--out OUT]`

| 选项 | 默认值 | 可选值 | 说明 |
|---|---|---|---|
| `--s0` |  |  | 基态输出 (Gaussian / ORCA)：偶极与几何 |
| `--s1` |  |  | S1 弛豫密度的激发态输出 (TD 优化)：偶极与几何 |
| `--mu-g` |  |  | 基态偶极 / D (\|μ\| 或 x,y,z)，代替 --s0 |
| `--mu-e` |  |  | 激发态偶极 / D (\|μ\| 或 x,y,z)，代替 --s1 |
| `--td-s0` |  |  | S0 几何的 TD 输出：S1 竖直吸收能 |
| `--td-s1` |  |  | S1 几何的 TD 输出：竖直发射能 (及 T1) |
| `--e-abs` |  |  | 气相竖直吸收能 / eV |
| `--e-em` |  |  | 气相竖直发射能 / eV |
| `--e-t1` |  |  | 气相 T1 能量 / eV (用于 ΔE_ST) |
| `--t1-mode` | none | none, le, ct | T1 的偶极：le = 同基态 (局域激发)，ct = 同 S1 (电荷转移) |
| `--mu-t` |  |  | T1 偶极 / D (\|μ\| 或 x,y,z)，优先于 --t1-mode |
| `--solvents` |  |  | 溶剂列表，逗号分隔，或 名称:ε:n (默认环己烷到乙腈 8 种) |
| `--host` |  |  | 刚性薄膜主体：zeonex、ps、pmma 或 名称:ε:n |
| `--relax` | 1.0 |  | 激发态周围取向弛豫的比例 (溶液 1；刚性薄膜 < 1) |
| `--electronic` |  |  | 计入电子极化项 ½(μ_e² − μ_g²)R(n²) (默认归入气相到溶液的常数偏移) |
| `--radius` |  |  | 空腔半径 / Å (默认由摩尔体积估算) |
| `--mass` |  |  | 摩尔质量 / g/mol (默认由几何计算) |
| `--density` | 1.0 |  | 估算空腔体积用的密度 / g/cm³ |
| `--exp` |  |  | 实测系列：CSV，列 solvent、abs、pl (nm 或 eV) [, eps, n] |
| `--out` |  |  | 输出文件前缀 (默认 solvato) |

<a id="cmd-pl-aniso"></a>

### `pl-aniso`

荧光偏振各向异性：由吸收与发射跃迁偶极夹角得到 r₀，溶液中的 Perrin 去偏振，掺杂膜中能量迁移去偏振随浓度的变化；与实测 r 比较

用法: `mobility_tool pl-aniso [-h] [--abs-log ABS_LOG] [--em-log EM_LOG] [--abs-state ABS_STATE] [--beta BETA] [--tau TAU] [--solvents SOLVENTS] [--temp TEMP] [--volume VOLUME] [--mass MASS] [--mol-density MOL_DENSITY] [--wt WT] [--r0-homo R0_HOMO] [--film-density FILM_DENSITY] [--theta THETA] [--walks WALKS] [--seed SEED] [--exp-r EXP_R] [--out OUT]`

| 选项 | 默认值 | 可选值 | 说明 |
|---|---|---|---|
| `--abs-log` |  |  | S0 几何的 TD 输出 (吸收态) |
| `--em-log` |  |  | S1 几何的 TD 输出 (发射态 S1) |
| `--abs-state` | 1 |  | 吸收对应的激发态 (1 = S1，2 = S2 …) |
| `--beta` |  |  | 两个偶极的夹角 / 度，代替输出文件 |
| `--tau` |  |  | 荧光寿命 / ns (瞬时成分) |
| `--solvents` |  |  | 溶剂列表，逗号分隔 (黏度取内置表)，或 名称:ε:n:黏度 |
| `--temp` | 298.15 |  | 温度 / K |
| `--volume` |  |  | 分子体积 / Å³ (默认 M/ρ) |
| `--mass` |  |  | 摩尔质量 / g/mol (默认由几何计算) |
| `--mol-density` | 1.1 |  | 估算分子体积用的密度 / g/cm³ |
| `--wt` |  |  | 薄膜浓度系列 / wt%，逗号分隔 |
| `--r0-homo` |  |  | 同种分子之间的 Förster 半径 / nm (可由 fret 计算) |
| `--film-density` | 1.18 |  | 薄膜密度 / g/cm³ (PMMA 1.18) |
| `--theta` |  |  | 薄膜水平偶极比例 Θ (默认各向同性) |
| `--walks` | 2000 |  | 每个浓度的随机行走次数 |
| `--seed` | 1 |  | 随机数种子 |
| `--exp-r` |  |  | 实测各向异性：CSV，列 sample、r [, wt_percent, viscosity_cP, tau_ns] |
| `--out` |  |  | 输出文件前缀 (默认 pl_aniso) |

<a id="cmd-cif-substitute"></a>

### `cif-substitute`

同构替换：把实测晶体中的侧基换成新基团 (烷基、支化烷基、苯基、环己基、苯烷基… 或 xyz 片段)，用范德华力场搜索基团构象并弛豫基团、分子与晶胞，再用母体晶体做基线校正；得到同系列未合成分子的晶体结构，用于转移积分与迁移率

用法: `mobility_tool cif-substitute [-h] [--ref REF] [--list] [--groups] [--cut CUT] [--group GROUP] [--out OUT] [--name NAME] [--seeds SEEDS] [--relax-seeds RELAX_SEEDS] [--keep KEEP] [--max-iter MAX_ITER] [--fixed-cell] [--no-angles] [--no-baseline] cif`

| 选项 | 默认值 | 可选值 | 说明 |
|---|---|---|---|
| `cif` (必填) |  |  | 实测母体晶体的 CIF |
| `--ref` | 1 |  | 参考分子序号 (从 1 开始)；与它对称等价的分子同样替换 |
| `--list` |  |  | 列出可切断的侧基与原子编号后退出 |
| `--groups` |  |  | 列出基团名称后退出 |
| `--cut` | auto |  | 要切断的键 A-B (参考分子中的原子编号，见 --list；逗号分隔)，或 auto = 最大稠环体系上的侧基 |
| `--group` |  |  | 新基团，逗号分隔：Cn、sec:a,b、br:a,b、tBu、Ph、PhCn、Cy6、ChxCn、4-Hep、2EH… 或含哑原子 X 的 .xyz 片段；每个基团给出一个结构 |
| `--out` |  |  | 输出文件夹 (默认 <cif>_subst) |
| `--name` |  |  | 输出文件名前缀 (默认用 CIF 文件名) |
| `--seeds` | 40 |  | 尝试的随机基团构象数 (另加 30° 网格) |
| `--relax-seeds` | 6 |  | 在固定晶胞中弛豫的最佳初始构象数 |
| `--keep` | 3 |  | 带晶胞一起弛豫的构象数；能量在 1 kcal/mol 以内的备选结构也写出 |
| `--max-iter` | 200 |  | 每次弛豫的最大步数 |
| `--fixed-cell` |  |  | 保持母体晶胞 (只移动基团与分子) |
| `--no-angles` |  |  | 只弛豫晶胞边长 |
| `--no-baseline` |  |  | 不扣除母体晶体上的力场晶胞误差 |

<a id="cmd-ml-calib"></a>

### `ml-calib`

计算迁移率对实测值的校准 (log μ 上的 Δ-学习：常数偏移、线性、描述符岭回归、高斯过程)，用留一交叉验证评分，新材料给出 jackknife+ 预测区间；物理基线可用瞬态局域化与跳跃结果按输运区间加权的共识值

用法: `mobility_tool ml-calib [-h] [--baseline {auto,calc,consensus,tlt,hop}] [--features FEATURES] [--models MODELS] [--coverage COVERAGE] [--cv {loo,group}] [--monotone MONOTONE] [--apply APPLY] [--out OUT] table`

| 选项 | 默认值 | 可选值 | 说明 |
|---|---|---|---|
| `table` (必填) |  |  | CSV：name、mu_exp (待预测的材料留空)、mu_calc 或 mu_tlt + mu_hop (+ p_tlt 或 j_over_lambda)，可加 mu_exp_sd 与描述符列 (J、sigma_J、lambda …) |
| `--baseline` | auto | auto, calc, consensus, tlt, hop | 物理基线：auto = 优先 mu_calc，其次瞬态局域化/跳跃共识，再其次已有的一项 |
| `--features` |  |  | 岭回归 / 高斯过程使用的描述符列 (逗号分隔；默认用全部非保留的数值列) |
| `--models` |  |  | 要比较的模型 (默认全部五种：不校正、常数偏移、线性、岭回归、高斯过程；数据太少的模型自动跳过) |
| `--coverage` | 0.8 |  | 预测区间的名义覆盖率 |
| `--cv` | loo | loo, group | 选择模型用的交叉验证：loo (逐个材料留出) 或 group (按家族整组留出；group / family / scaffold 列) |
| `--monotone` |  |  | 岭回归系数的符号约束，如 'D_eff:+,sigma_over_J:-' (描述符只能按给定方向起作用) |
| `--apply` |  |  | 把以前保存的模型 (ml-calib 的 JSON) 用于该表格 |
| `--out` |  |  | 输出文件前缀 (默认 <表格名>_mlcalib) |

<a id="cmd-crystal-bench"></a>

### `crystal-bench`

分子晶体迁移率基准：CIF 文件夹 → 软件内 EHT 转移积分、由实测原子位移参数得到的动态无序、瞬态局域化与跳跃迁移率 → 与内置实测值对比的表格 → 机器学习校准

用法: `mobility_tool crystal-bench [-h] [--list] [--checklist CHECKLIST] [--exp EXP] [--carrier {auto,hole,electron,both}] [--lambda-dir LAMBDA_DIR] [--lambda-table LAMBDA_TABLE] [--lam LAM] [--planes PLANES] [--temp TEMP] [--cutoff CUTOFF] [--eht-scale EHT_SCALE] [--dft-j DFT_J] [--sigma SIGMA] [--no-adp] [--htau HTAU] [--realizations REALIZATIONS] [--include-b] [--include-max] [--include-crosscheck] [--frontier {auto,pi,plain}] [--disorder {auto,major}] [--min-minor MIN_MINOR] [--cv {group,loo}] [--monotone MONOTONE] [--coverage COVERAGE] [--no-calib] [--out OUT] [folder]`

| 选项 | 默认值 | 可选值 | 说明 |
|---|---|---|---|
| `folder` (必填) |  |  | 每个晶体一个 <名称>.cif 的文件夹 (名称同 --list) |
| `--list` |  |  | 列出内置实测值及来源 |
| `--checklist` |  |  | 与 --list 一起用：写出结构下载清单 (CSV) |
| `--exp` |  |  | 自己的实测值 (CSV：name、carrier、mu_exp、mu_exp_sd、kind、direction、method、T_K、source、level)，覆盖或补充内置值 |
| `--carrier` | auto | auto, hole, electron, both | auto = 参考集中有实测值的载流子 |
| `--lambda-dir` |  |  | 重组能步骤写出的 <名称>_lambda.json 所在文件夹 |
| `--lambda-table` |  |  | CSV：name、lambda_hole、lambda_electron (eV) |
| `--lam` |  |  | 没有重组能的晶体统一使用的值 (eV) |
| `--planes` |  |  | 每个晶体的输运平面，如 'naphthalene=ab,rubrene=bc' (默认：投影耦合最强的平面) |
| `--temp` | 300.0 |  | 温度 (K) |
| `--cutoff` | 4.0 |  | 近邻搜索截断 (Å) |
| `--eht-scale` | bench |  | 软件内 EHT 转移积分的缩放 (默认 bench) |
| `--dft-j` |  |  | DFT 耦合表 (CSV：name、xyz 或 group、J_hole、J_electron，meV；与 eht-scale-fit 读取的表相同)，替换这些二聚体的快速耦合；其余二聚体仍用缩放后的快速耦合 |
| `--sigma` |  |  | 所有晶体统一使用的 σ_J/\|J\|，代替原子位移参数得到的值 |
| `--no-adp` |  |  | 不用原子位移参数 (σ_J/J = 0.3) |
| `--htau` | 5.0 |  | 瞬态局域化模型的 ħ/τ (meV) |
| `--realizations` | 8 |  | 每次瞬态局域化计算的无序样本数 |
| `--include-b` |  |  | 校准时也使用 B 级实测值 |
| `--include-max` |  |  | 校准时也使用最佳器件值 (按 ×1.8 离散) |
| `--include-crosscheck` |  |  | 校准时也使用以前论文中的交叉验证晶体 |
| `--frontier` | auto | auto, pi, plain | 前线轨道：auto = 逐个分子检查 (孤对 σ 的 HOMO/LUMO 换成 π 轨道，近简并 π 轨道用有效耦合)；pi = 只用 π 轨道；plain = 与 v2.14 以前相同，直接用 HOMO/LUMO |
| `--disorder` | auto | auto, major | 含无序的 CIF：auto = 无序变体系综 (跳跃用 ⟨J²⟩，静态涨落叠加到瞬态局域化的无序中)；major = 只取主组分 (与 v2.14 以前相同) |
| `--min-minor` | 0.1 |  | 次要无序组分进入系综所需的最小占有率 (默认 0.10) |
| `--cv` | group | group, loo | 机器学习校准的交叉验证：group = 按家族 (BQQDI、ADT、BTBT …) 整组留出 (默认)；loo = 逐个晶体留出 |
| `--monotone` |  |  | 机器学习校准岭回归的符号约束，如 'D_eff:+' |
| `--coverage` | 0.8 |  | 预测区间的名义覆盖率 |
| `--no-calib` |  |  | 只写表格，不做机器学习校准 |
| `--out` |  |  | 输出文件前缀 (默认 crystal_bench) |

<a id="cmd-dep-scan"></a>

### `dep-scan`

蒸镀薄膜的基底温度扫描 (一个文件夹)：按相同 T/Tg 在多个基底温度、多个种子下做粗粒化沉积 → 回映射 → S_z、Δn、Θ、表面电势 (均值 ± 标准差) → 速率模型与一页报告图

用法: `mobility_tool dep-scan [-h] [--cg-itp CG_ITP] [--mapping MAPPING] [--nonbond NONBOND] [--aa-itp AA_ITP] [--aa-geom AA_GEOM] [--library [LIBRARY ...]] [--ff-top FF_TOP] [--tg-exp TG_EXP] [--tg-aa TG_AA] [--tg-calib TG_CALIB] [--tg-cg TG_CG] [--T-sub T_SUB] [--seeds SEEDS] [--seed SEED] [--n N] [--box BOX] [--per-cycle PER_CYCLE] [--cycle-ps CYCLE_PS] [--final-ps FINAL_PS] [--T-mol T_MOL] [--new-cool-ps NEW_COOL_PS] [--v-dep V_DEP] [--grid GRID] [--speedup SPEEDUP] [--polar POLAR] [--td TD] [--e0 E0] [--wavelength WAVELENGTH] [--charges CHARGES] [--eps EPS] [--fit-atoms FIT_ATOMS] [--trim TRIM] [--max-mol MAX_MOL] [--exp EXP] [--only ONLY] [--stages STAGES] [--partial] [--force] [--gmx GMX] [--nt NT] [--out OUT] {setup,run,scripts,status,report} dir`

| 选项 | 默认值 | 可选值 | 说明 |
|---|---|---|---|
| `action` (必填) |  | setup, run, scripts, status, report | setup：生成扫描；run：运行尚未完成的部分 (可续算)；scripts：集群作业脚本；status：进度；report：表格、速率模型与图 |
| `dir` (必填) |  |  | scan directory |
| `--cg-itp` |  |  | cg-bonded 的粗粒化 itp (或 cg-lj 的 _lj.itp) |
| `--mapping` |  |  | cg-map 输出的 _mapping.json |
| `--nonbond` |  |  | cg-lj 或 cg-ibi 的 nonbond_params.itp |
| `--aa-itp` |  |  | 分子的全原子 itp (回映射，以及表面电势用的电荷) |
| `--aa-geom` |  |  | 全原子结构 (原子顺序与 itp 相同) |
| `--library` |  |  | 全原子 MD 帧作回映射的构象库 (柔性分子推荐给出) |
| `--ff-top` |  |  | itp 中没有 [ defaults ] / [ atomtypes ] 时，给出含这些段的全原子 topol.top |
| `--tg-exp` |  |  | 实测 Tg (K, suffix C for °C) |
| `--tg-aa` |  |  | 新分子代替 --tg-exp：全原子 Tg (K 或 tg-fit JSON)，经 --tg-calib 校准 |
| `--tg-calib` |  |  | tg-calib JSON for --tg-aa |
| `--tg-cg` |  |  | Tg of the CG model (K or tg-fit JSON) |
| `--T-sub` |  |  | experimental substrate 温度 / K, e.g. 280,300,320, or fractions of Tg, e.g. 0.75Tg,0.85Tg (default 0.75–0.95 Tg in five steps) |
| `--seeds` | 3 |  | 每个温度的独立薄膜数 |
| `--seed` | 1 |  | first 随机数种子 |
| `--n` | 600 |  | 每张膜的分子数 |
| `--box` | 10 |  | 横向盒子 / nm (一个值：正方形) |
| `--per-cycle` | 4 |  | 每批分子数 |
| `--cycle-ps` | 2000.0 |  | 每批分子的粗粒化时间 / ps (表面弛豫时间；请确认 S_z 不再随它变化) |
| `--final-ps` | 2000.0 |  | 沉积结束后的弛豫时间 / ps |
| `--T-mol` |  |  | 新分子的温度 / K (默认粗粒化模型 Tg 的 1.25 倍) |
| `--new-cool-ps` |  |  | 每批新分子的冷却时间 / ps (默认 --cycle-ps) |
| `--v-dep` | 0.1 |  | approach velocity / nm ps⁻¹ |
| `--grid` | 4 |  | 插入格点 (每边格子数) |
| `--speedup` |  |  | cg-speedup 的粗粒化时间标度因子 (只用于报告) |
| `--polar` |  |  | Gaussian polar output: Δn with per-分子 Thole polarizabilities |
| `--td` |  |  | Gaussian TD 输出：S1 跃迁偶极的 Θ，以及 --wavelength 处的 Δn |
| `--e0` |  |  | 代替 --td：极化率的振子能量 / eV，用于 --wavelength 处的 Δn |
| `--wavelength` | 620.0 |  | wavelength of Δn / nm |
| `--charges` |  |  | charges，对应 surface potential (default: --aa-itp) |
| `--eps` | 3.0 |  | 屏蔽表面电势的电子介电常数 |
| `--fit-atoms` |  |  | Θ 叠合用的刚性核心 (原子编号，如 1-24) |
| `--trim` | 1.0 |  | 去掉薄膜上下表面层的厚度 / nm |
| `--max-mol` |  |  | Δn：每帧最多取这么多分子 (0：全部) |
| `--exp` |  |  | 实测值：CSV，含 T_sub_K 及 S_z、dn、gsp_mV_nm、theta 中任意几列 (可加 source 列) |
| `--only` |  |  | run：只运行一个温度或一张膜，如 T300 或 T300/seed_01 |
| `--stages` | deposit,backmap,analyse |  | run：运行的步骤，逗号分隔 |
| `--partial` |  |  | run：部分薄膜回映射完成就先分析该温度 |
| `--force` |  |  | run：重新分析 |
| `--gmx` | gmx |  | GROMACS 命令或完整路径 |
| `--nt` | 8 |  | mdrun 线程数 |
| `--out` |  |  | report：报告文件前缀 (默认 DIR/depscan_report) |

<a id="cmd-orca-read"></a>

### `orca-read`

检查 ORCA 文件：激发态 (TDA、双杂化加 (D) 校正)、基态能量、自旋–轨道耦合，以及供 spectrum / tadf 使用的 .hess

用法: `mobility_tool orca-read [-h] [--out OUT] files [files ...]`

| 选项 | 默认值 | 可选值 | 说明 |
|---|---|---|---|
| `files` (必填) |  |  | ORCA 输出和/或 .hess 文件 |
| `--out` |  |  | 把第一个输出的竖直激发能写成 energies.json (tadf --energies；绝热能量用 dh-energies) |

<a id="cmd-orca-soc"></a>

### `orca-soc`

ORCA DOSOC 输出 → tadf --soc-file 用的 SOC 表 (各分量平方和开根号，保留分量)

用法: `mobility_tool orca-soc [-h] [--map MAP] [--out OUT] output`

| 选项 | 默认值 | 可选值 | 说明 |
|---|---|---|---|
| `output` (必填) |  |  | 含自旋轨道耦合矩阵元的 ORCA 输出（TDA，打开 DOSOC） |
| `--map` |  |  | state-match 的 JSON：把这个计算的态标签换成参考计算的标签 |
| `--out` |  |  | 写出的表格 (默认 <output>_soc.csv) |

<a id="cmd-dh-energies"></a>

### `dh-energies`

由 S0、S1、T1 三个结构上的单点 (双杂化 TDA 加 (D)，或其他激发态方法) 组合 S1、T1、T2、T3 绝热能量 → energies.json

用法: `mobility_tool dh-energies [-h] [--at-s0 AT_S0] [--at-s1 AT_S1] [--at-t1 AT_T1] [--definition {B,A}] [--zpe-s0 ZPE_S0] [--zpe-s1 ZPE_S1] [--zpe-t1 ZPE_T1] [--write-zpe] [--n-triplets N_TRIPLETS] [--methods METHODS] [--reference REFERENCE] [--figure] [--figure-note FIGURE_NOTE] [--by-character] [--wfn-s1 WFN_S1] [--wfn-t1 WFN_T1] [--out OUT]`

| 选项 | 默认值 | 可选值 | 说明 |
|---|---|---|---|
| `--at-s0` |  |  | S0 结构上的单点 (ORCA / Gaussian 输出，或表格 'E0 <Eh>'、'S1 <eV>'、'T1 <eV>') |
| `--at-s1` |  |  | S1 结构上的单点 |
| `--at-t1` |  |  | T1 结构上的单点 |
| `--definition` | B | B, A | B：S1、T1 两个结构中的最低值；A：各态取自己的极小点 |
| `--zpe-s0` |  |  | S0 的 Hessian (.hess、fchk 或 freq 输出) → 零点能 |
| `--zpe-s1` |  |  | S1 的 Hessian |
| `--zpe-t1` |  |  | T1 的 Hessian |
| `--write-zpe` |  |  | 把含 ZPE 的 E00 写成 E_S1、E_T1 … (用于与 0–0 带比较；速率计算需要电子能量) |
| `--n-triplets` | 3 |  | 输出的三重态数 (T1 … Tn) |
| `--methods` |  |  | 一次比较多个分子和多个泛函：CSV 表 (列 molecule、method、s0、s1、t1，可选 basis、dest_calc / eV (直接给出的 ΔE_ST，代替输出)、dest_exp / eV、k_exp / s⁻¹、soc、series)，或装有 分子_S1geom_方法 这类命名的输出的文件夹；给出每种方法的 ΔE_ST、方法间差值、相对实验的误差，以及只在部分方法下倒置的能隙 |
| `--reference` |  |  | 与 --methods 合用：表中高精度方法的名称，其他方法的竖直激发能与它比较 |
| `--figure` |  |  | 与 --methods 合用：画计算与实测 ΔE_ST 对比图，以及 S1、T1 构型上的能级图 (第一种方法实线，第二种虚线) |
| `--figure-note` |  |  | 与 --figure 合用：写在计算–实测 ΔE_ST 图下方的一行说明，如数据来源 |
| `--by-character` |  |  | 把按电子态性质从 S1 构型追踪到 T1 构型的三重态写成 E_T1、E_T2 … (默认按各构型上的能量顺序) |
| `--wfn-s1` |  |  | S1 构型单点的波函数 (fchk 或 Molden 文件)：用波函数重叠代替组态来追踪三重态 |
| `--wfn-t1` |  |  | T1 构型单点的波函数 |
| `--out` | energies.json |  | 写出的 energies.json；与 --methods 合用时是输出文件的前缀 (默认 dh_methods) |

<a id="cmd-state-match"></a>

### `state-match`

由带符号的波函数重叠匹配两个计算 (不同结构、程序或方法) 的激发态：CIS 型行列式重叠、跃迁密度重叠或 NTO 重叠

用法: `mobility_tool state-match [-h] --a-wfn A_WFN --a-states A_STATES --b-wfn B_WFN --b-states B_STATES [--method {wf,tden,nto}] [--min-overlap MIN_OVERLAP] [--no-align] [--figure] [--out OUT]`

| 选项 | 默认值 | 可选值 | 说明 |
|---|---|---|---|
| `--a-wfn` (必填) |  |  | 参考计算：Gaussian fchk 或 Molden 文件 (ORCA：orca_2mkl 名称 -molden) |
| `--a-states` (必填) |  |  | 参考计算：Gaussian TD 输出或 ORCA TDA 输出 |
| `--b-wfn` (必填) |  |  | 第二个计算：fchk 或 Molden 文件 |
| `--b-states` (必填) |  |  | 第二个计算：TD / TDA 输出 |
| `--method` | wf | wf, tden, nto | wf：行列式重叠 (带符号)；tden：跃迁密度重叠 (带符号)；nto：主 NTO 对 (无符号) |
| `--min-overlap` | 0.5 |  | \|重叠\| 低于此值的配对标为弱 |
| `--no-align` |  |  | 不把 B 叠合到 A (同一取向) |
| `--figure` |  |  | 画 \|重叠\| 热图 |
| `--out` |  |  | 写出的 JSON (默认 state_match.json) |

<a id="cmd-calib"></a>

### `calib`

校准中心：每个预测性质与实验的对应地图 (预测命令、内置实测值、误差目标、缺少的数据)；给出项目文件夹时，从 crystal-bench、ml-calib、theta-calib、tg-calib、bench-ref、bench-run、risc-rank、exp-compare 的输出中汇总校准状态

用法: `mobility_tool calib [-h] [--list] [--area {,transport,film,optics,device}] [--out OUT] [folder]`

| 选项 | 默认值 | 可选值 | 说明 |
|---|---|---|---|
| `folder` (必填) |  |  | 要扫描校准结果的项目文件夹 (不给时只打印校准地图) |
| `--list` |  |  | 扫描文件夹时也打印校准地图 |
| `--area` |  | , transport, film, optics, device | 只看这一领域 |
| `--out` |  |  | JSON、CSV 与 Markdown 报告的前缀 (默认 <folder>/calib_status) |

<a id="cmd-tadf-snap"></a>

### `tadf-snap`

主客体薄膜 MD 快照上发光分子的激发态：每个分子每一帧的嵌入 TDA + SOC 作业 (环境点电荷)，再得到 S1、T1、T2、SOC 表供 tadf-ens 使用

用法: `mobility_tool tadf-snap [-h] [--gro GRO [GRO ...]] [--species SPECIES [SPECIES ...]] [--res RES] [--frames FRAMES] [--every EVERY] [--n-mol N_MOL] [--program {orca,gaussian}] [--level LEVEL] [--nroots NROOTS] [--embed EMBED] [--gas] [--z-period Z_PERIOD] [--nproc NPROC] [--maxcore MAXCORE] [--mem MEM] [--export EXPORT] [--read READ] [--out OUT] [--json JSON]`

| 选项 | 默认值 | 可选值 | 说明 |
|---|---|---|---|
| `--gro` |  |  | 掺杂薄膜的 MD 帧 (多帧 .gro) |
| `--species` |  |  | 每种残基 RES=文件夹 (与 site-disorder 相同：几何与中性 ESP 电荷) |
| `--res` |  |  | 发光分子的残基名 |
| `--frames` |  |  | 使用最后 N 帧 (0：全部) |
| `--every` | 1 |  | 每隔 n 帧 |
| `--n-mol` |  |  | 发光分子数 (随机，各帧相同；0：全部) |
| `--program` | orca | orca, gaussian | 作业程序 (orca：TDA + DOSOC；gaussian：只有能量) |
| `--level` | wB97X-D3 def2-SVP RIJCOSX def2/J |  | 作业的方法行 |
| `--nroots` | 6 |  | 单重态与三重态根数 |
| `--embed` | 15.0 |  | 点电荷环境半径 / Å (0：只算气相) |
| `--gas` |  |  | 另写同一几何、不带点电荷的作业 (区分构象部分与环境部分) |
| `--z-period` |  |  | 薄膜 z 方向周期，与 site-disorder 相同 |
| `--nproc` | 8 |  | 每个作业的处理器数 |
| `--maxcore` | 3000 |  | ORCA 每核内存 / MB |
| `--mem` | 8GB |  | Gaussian 内存 |
| `--export` |  |  | 作业文件夹 (默认 tadf_snap) |
| `--read` |  |  | 读取该文件夹中已完成的作业 → 表格 |
| `--out` |  |  | --read 写出的表格 (默认 <文件夹>/snapshots_states.csv) |
| `--json` |  |  | 统计结果写成 JSON (与 --read 一起) |

<a id="cmd-tadf-ens"></a>

### `tadf-ens`

无序薄膜中发光分子的速率：在 ΔE_ST 与 SOC 分布上平均的 k_RISC (不是平均能隙处的速率)、系综瞬态 PL、延迟荧光的拉伸指数、与实测 TRPL 对比

用法: `mobility_tool tadf-ens [-h] [--nominal NOMINAL] [--gap-mean GAP_MEAN] [--lam LAM] [--soc SOC] [--soc-scale SOC_SCALE] [--kr KR] [--k-ic K_IC] [--k-t K_T] [--temp TEMP] [--frames-as {auto,static,dynamic}] [--excitation {optical,electrical}] [--samples SAMPLES] [--res RES] [--exp-trpl EXP_TRPL] [--time-unit TIME_UNIT] [--out OUT] table`

| 选项 | 默认值 | 可选值 | 说明 |
|---|---|---|---|
| `table` (必填) |  |  | tadf-snap 的表格 (site、frame、S1、T1、T2、soc_s1t1、soc_s1t2、fosc)、带 dEST (+ soc) 列的任意表格、film-sites JSON，或 sigma:mean=0.12,gap=0.03,soc=0.5,soc_rel=0.3 |
| `--nominal` |  |  | 同一分子的 tadf JSON：逐构型缩放它的速率 (保留完整振动计算)；否则用 Marcus 速率 |
| `--gap-mean` |  |  | 把平均 ΔE_ST 换成此值 / eV (如 dh-energies 的绝热值)，保留分布宽度 |
| `--lam` |  |  | S1↔T1 重组能 / eV (默认取 --nominal，否则 0.15) |
| `--soc` |  |  | 表格没有 SOC 列时的 S1–T1 SOC / cm⁻¹ |
| `--soc-scale` | 1.0 |  | 所有 SOC 乘以此因子 (如理论级别校正) |
| `--kr` | 100000000.0 |  | S1 辐射速率 / s⁻¹ (表格有 fosc 时按 f·E² 逐分子缩放) |
| `--k-ic` |  |  | S1 非辐射速率 / s⁻¹ |
| `--k-t` |  |  | T1 到 S0 的衰减 (磷光 + 非辐射) / s⁻¹ |
| `--temp` | 300.0 |  | 温度 / K |
| `--frames-as` | auto | auto, static, dynamic | auto：同一分子的各帧先平均 (快交换)，分子之间构成静态系综；static：每行都是独立分子；dynamic：全部平均 |
| `--excitation` | optical | optical, electrical | optical (S1) 或 electrical (25% S1、75% T1) |
| `--samples` | 2000 |  | sigma: 抽取的分子数 |
| `--res` |  |  | film-sites JSON 中发光分子的残基名 |
| `--exp-trpl` |  |  | 用于对比的实测瞬态 PL (时间、计数) |
| `--time-unit` |  |  | --exp-trpl 表头未注明时的时间单位 (ns、us、ms) |
| `--out` |  |  | 输出前缀 (默认 tadf_ens) |

<a id="cmd-photo-bench"></a>

### `photo-bench`

MR-TADF 与倒置能隙发光分子的实测光物理 (峰位、FWHM、k_r、k_RISC、延迟寿命，附文献、主体、温度与等级)；计算对实验，以及 k_RISC 校准与新分子的预测区间

用法: `mobility_tool photo-bench [-h] [--list] [--write WRITE] [--class {all,MR,INVEST}] [--grades GRADES] [--calc CALC] [--calibrate] [--predict PREDICT] [--features FEATURES] [--soc SOC] [--lam LAM] [--temp TEMP] [--coverage COVERAGE] [--out OUT]`

| 选项 | 默认值 | 可选值 | 说明 |
|---|---|---|---|
| `--list` |  |  | 列出参考值及来源 |
| `--write` |  |  | 把参考集写成 CSV |
| `--class` | all | all, MR, INVEST | 发光分子类别 |
| `--grades` | AB |  | 使用的等级 (A、AB) |
| `--calc` |  |  | 计算值：CSV name[,host],k_risc,k_r,tau_d_us,peak_nm,fwhm_nm,dEST_eV |
| `--calibrate` |  |  | 学习 k_RISC 的系统偏差 (留一法，预测区间)；没有 --calc 时用由实测 ΔE_ST 的 Marcus 基线 |
| `--predict` |  |  | 新分子：CSV name,k_risc (计算值) 或 dEST_eV、medium、host_heavy |
| `--features` |  |  | 描述符 (默认 dEST_eV,film,host_heavy) |
| `--soc` | 0.5 |  | Marcus 基线的 SOC / cm⁻¹ |
| `--lam` | 0.15 |  | Marcus 基线的 λ / eV |
| `--temp` | 300.0 |  | 行中没有温度时 Marcus 基线的温度 / K |
| `--coverage` | 0.8 |  | 预测区间的名义覆盖率 |
| `--out` |  |  | 输出前缀 (默认 photo_bench) |

<a id="cmd-dh-decomp"></a>

### `dh-decomp`

把双杂化 (D) 校正拆成 v(ext)、v(int)、v(3)、u 四项，单重态、三重态及两者之差分别给出：看倒置能隙来自哪一项

用法: `mobility_tool dh-decomp [-h] [--geometry {S0,S1,T1}] [--triplet {lowest,HL}] [--n-states N_STATES] [--out OUT] files [files ...]`

| 选项 | 默认值 | 可选值 | 说明 |
|---|---|---|---|
| `files` (必填) |  |  | 含三重态的 ORCA 双杂化 TDA 输出，名称=文件 或 文件；也可给 dh-energies --methods 用的 CSV 表或文件夹 |
| `--geometry` | S1 | S0, S1, T1 | 给表或文件夹时，拆分哪个构型上的输出 |
| `--triplet` | lowest | lowest, HL | 与 S1 比较的三重态：最低的，或 HOMO→LUMO 权重最大的 |
| `--n-states` | 5 |  | 每种多重度列出的态数 |
| `--out` | dh_decomp |  | JSON、CSV 和图 (PNG 与 PDF) 的前缀 |

<a id="cmd-dh-check"></a>

### `dh-check`

提交前检查双杂化激发态输入：泛函名拼写、电子数与多重度、(ia\|jb) 文件大小与剩余磁盘、用时估计、重复扩展名、上次运行留下的锁文件和临时文件

用法: `mobility_tool dh-check [-h] [--scratch SCRATCH] [--ref-output REF_OUTPUT] [--out OUT] inputs [inputs ...]`

| 选项 | 默认值 | 可选值 | 说明 |
|---|---|---|---|
| `inputs` (必填) |  |  | ORCA 输入文件 (.inp) 或文件夹 |
| `--scratch` |  |  | 写临时文件的文件夹 (默认与输入相同) |
| `--ref-output` |  |  | 本机已完成的 ORCA 双杂化输出，用来标定用时估计 |
| `--out` | dh_check.json |  | JSON 报告 |

<a id="cmd-triplet-minima"></a>

### `triplet-minima`

比较两个三重态极小点 (T1 的 UKS 优化与三重态根的 TD 优化)：RMSD、逐步的电子态性质，并用同一方法的单点判断哪个更低

用法: `mobility_tool triplet-minima [-h] [--table TABLE] [--mol ITEM [ITEM ...]] [--out OUT]`

| 选项 | 默认值 | 可选值 | 说明 |
|---|---|---|---|
| `--table` |  |  | 表格文件 (CSV)，列 molecule、uks、td、sp_uks、sp_td：一次给出全部分子，代替 --mol |
| `--mol` |  |  | 名称 UKS优化输出 TD优化输出 [UKS构型单点 TD构型单点]：两个优化输出；要判断能量高低，再给两个构型上同一方法的单点；每个分子写一次 |
| `--out` | triplet_minima |  | JSON 与图的文件名前缀 |

<a id="cmd-spin-frag"></a>

### `spin-frag`

阴离子或阳离子的未成对电子在母核和各取代基上的占比 (Löwdin 与 Mulliken 自旋布居)：离子是否局域在一侧

用法: `mobility_tool spin-frag [-h] [--frag [FRAG ...]] [--out OUT] files [files ...]`

| 选项 | 默认值 | 可选值 | 说明 |
|---|---|---|---|
| `files` (必填) |  |  | 离子的 fchk 或输出，标签=文件 或 文件 |
| `--frag` |  |  | 片段 名称=原子号，如 core=1-30 left=31-60 right=61-90 (默认自动识别环状母核和取代基) |
| `--out` | spin_frag |  | JSON、CSV 与图的文件名前缀 |

<a id="cmd-carrier-fig"></a>

### `carrier-fig`

系列分子载流子性质四联图：重组能、IP 与 EA、离子的单侧局域性、极化率

用法: `mobility_tool carrier-fig [-h] [--template] [--out OUT] table`

| 选项 | 默认值 | 可选值 | 说明 |
|---|---|---|---|
| `table` (必填) |  |  | 每行一个分子的 CSV (列见 --template) |
| `--template` |  |  | 把含全部列名的空表写到这个文件 |
| `--out` | carrier_fig.png |  | 图 (PNG，同时写一份 PDF) |

<a id="cmd-cif-audit"></a>

### `cif-audit`

迁移率计算前的晶体结构体检：无序变体组成的二聚体系综 (⟨J⟩、√⟨J²⟩、静态涨落)，前线轨道 (孤对 σ 的 HOMO/LUMO、近简并 π 轨道、元素权重)，有效耦合近邻数 D_eff 与建议；可为 eht-scale-fit 写出最强二聚体的 Gaussian 作业

用法: `mobility_tool cif-audit [-h] [--cutoff CUTOFF] [--eht-scale EHT_SCALE] [--min-minor MIN_MINOR] [--export-calib EXPORT_CALIB] [--n-top N_TOP] [--method METHOD] [--basis BASIS] [--out OUT] cif`

| 选项 | 默认值 | 可选值 | 说明 |
|---|---|---|---|
| `cif` (必填) |  |  | CIF 文件或放有多个 CIF 的文件夹 |
| `--cutoff` | 4.0 |  | 近邻搜索截断 (Å) |
| `--eht-scale` | bench |  | 软件内 EHT 转移积分的缩放 (默认 bench) |
| `--min-minor` | 0.1 |  | 次要无序组分进入系综所需的最小占有率 |
| `--export-calib` |  |  | 耦合最强的二聚体的 Gaussian 投影法作业所在文件夹 (每个晶体一个子文件夹，含 calib.json)，作为 eht-scale-fit 的输入 |
| `--n-top` | 4 |  | 配合 --export-calib：每个晶体导出的二聚体个数 |
| `--method` | B3LYP |  | 配合 --export-calib：DFT 泛函 |
| `--basis` | 6-31G(d) |  | 配合 --export-calib：基组 |
| `--out` |  |  | 输出前缀 (默认 <名称>_audit 或 cif_audit) |

<a id="cmd-eht-scale-fit"></a>

### `eht-scale-fit`

按 DFT 二聚体耦合拟合自适应 EHT 缩放 ln(J_DFT/J_EHT) = a0 + Σ a_E ρ_E + b (d_min − 3.6 Å) (ρ_E：前线 π 轨道的元素权重，d_min：最短接触距离)，给出按晶体留出的误差并与单一常数比较

用法: `mobility_tool eht-scale-fit [-h] [--table TABLE] [--builtin] [--ridge RIDGE] [--no-distance] [--name NAME] [--out OUT] [folder]`

| 选项 | 默认值 | 可选值 | 说明 |
|---|---|---|---|
| `folder` (必填) |  |  | cif-audit --export-calib 的作业文件夹，Gaussian 已算完 (有 fchk 文件) |
| `--table` |  |  | CSV：name、xyz (二聚体，A 在前)、n_a、J_hole、J_electron (DFT，meV) |
| `--builtin` |  |  | 加入软件论文中的四个稠环芳烃基准 |
| `--ridge` | 1.0 |  | 元素系数向 0 收缩的岭回归强度 |
| `--no-distance` |  |  | 不拟合接触距离项 (b = 0) |
| `--name` |  |  | 写入模型的名称 |
| `--out` |  |  | 模型 JSON (默认 eht_scale_model.json) |

<a id="cmd-gui"></a>

### `gui`

启动图形界面

用法: `mobility_tool gui [-h] [--lang {zh,en}]`

| 选项 | 默认值 | 可选值 | 说明 |
|---|---|---|---|
| `--lang` |  | zh, en | 界面语言 (默认使用上次的设置) |
