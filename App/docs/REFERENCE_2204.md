# Mobilis 2.20.4 研究版 | 从抽样到二聚体投影

## 2.20.1　抽到的分子能代表整块薄膜吗？

    Tools\MobilisCLI.bat sampling-audit examples/reference204/levels.csv examples/reference204/sample.csv --draws 2000 --seed 42

打开输出目录的 report.html。人造样本刻意选择两端 8 个分子，代理展宽为 69.525 meV，总体 41 个分子为 32.892 meV。wide_proxy 提醒复查选样。代理变量的偏差不能直接换算成 DFT 偏差。用自己的数据时，levels 表要覆盖总体，sample 表以 res、mol、frame 指定入选行。用 --column 选择 eV 列。

    Tools\MobilisCLI.bat site-conf --gro mobility_tool/cases/mcp/md/mCP_bulk_frames.gro --species mCP=mobility_tool/cases/mcp/mCP --frames 2 --sampling stratified --strata 2 --n-conf 4 --repeat-frames 2 --sample-holes --seed 42 --export holdout_new --out trial
    Tools\MobilisCLI.bat sampling-read holdout_new

第一行生成演示任务。全部中性和阳离子单点完成后再执行第二行。已做过校准时加 --exclude old/conformers.csv 排除旧分子。默认 ranked 用于校准。随机抽样用 random，分层抽样每层至少两个分子，保留权重及选择文件。分子内重复帧用于校正有限帧方差，校正值非正时标记 unresolved。相关帧仍需检查时间间隔。区间仅反映本次抽样，跨形貌误差需独立玻璃。

## 2.20.2　核对同一张邻居表

    Tools\MobilisCLI.bat ref-pairs local_pairs.csv state.sql --carrier hole --distance nm --squared eV2 --id-offset 1 --frame-offset 1 --tol 0.01
    Tools\MobilisCLI.bat transport-compare local.csv reference.csv --keys frame mol --columns E_cation_eV

第一行只读 SQLite pairs 表，要求 frame、seg1、seg2、drx、dry、drz、Jeff2h 和 has_h（电子用 Jeff2e 和 has_e）。启用标记为 1。偏移量是参考编号减本地编号。按周期位移匹配，容差单位 Å，反向边翻转位移。平方耦合只比较绝对值。检查 unmatched.csv 和匹配数量。第二行读取同名同单位列，先统一能量零点、载流子与坐标定义。编号非平移映射时需先重排。接口只读取已导出的表，也未独立复现其完整计算链。

## 2.20.3　检查极化半径

    Tools\MobilisCLI.bat embedding-scan examples/reference204/embedding.json --radii 5 9 13 17 21 25

输入为电中性三维周期胞，晶胞行向量和整分子坐标用 Å，电荷用 e，偶极用 eÅ，四极用无迹对称张量 eÅ²，势约定 rᵀΘr / |r|⁵。alpha_A3 为各向同性极化率体积，中心分子的 delta_q_e 合计为 ±1。永久场使用导体边界 Ewald，诱导偶极采用有限区域 Thole 自洽响应。检查 shells.csv 的静电、交叉、诱导项与残差。末三次区域原子数需不同且两次变化均在阈值内。示例 25 Å 总能量变化项为 0.0199624 eV，末步差 2.139 meV，超过默认 1 meV，标记 partial。增加半径并检查分割参数敏感性。限小体系验证，未实现无限周期自洽极化。

## 2.20.4　完整导出近邻

    Tools\MobilisCLI.bat film-couplings --gro examples/reference204/subset.gro --species mCP=mobility_tool/cases/mcp/mCP --frames 1 --geometry md --z-period box --export-dimers new_pairs --full-dft --orbitals 1 --out baseline --quiet
    Tools\MobilisCLI.bat film-dft-read new_pairs

教学片段截自内置 mCP 首帧前 40 个分子，密度不代表实际薄膜。第一行按默认重原子间距小于 4 Å 导出 31 对、93 个输入。baseline 是 EHT 估算。按所选帧和几何判据全取近邻，未采用刚性片段质心判据。不要同时设置 --max-pairs 或 --pi。默认 B3LYP/6-31G(d)，通过 --level 指定其他方法与基组。

真实计算前先审查输入和资源，在 Windows 单个窗口运行 new_pairs 内 run_all_dimers.bat，默认 C:\G16W，可覆盖 G16DIR。脚本跳过已有 FCHK，结束提示只表示队列遍历完毕。第二行复核输入校验和、日志正常结束、几何、闭壳层、方法和基组。每态保留一个 .out 或 .log 和一个 .fchk。若表头别名不被识别，需复查原始计算设置。缺失或不匹配时检查 status.csv，备份有问题的文件后单独处理，全部通过才生成 dft_pairs.csv。完整网络的 J 列用 meV。单轨道用双态对称正交化，多轨道逐通道计算后取均方根，不能保留块内相位。

    Tools\MobilisCLI.bat dipro-audit report1.json report2.json

读取 G405-v1（meV），输出重复数、完整性、归一化和公式残差。仅核验报告中的投影量，原始波函数需要单独复核。

## 测试记录 · 2026-12-21

Linux 定向回归通过 test_cli_docs、test_conf_sampling、test_film_design、test_film_network、test_result_archive、test_v109、test_v151、test_v159、test_v162、test_reference204 共十个脚本。抽样及新增参考模块各八项测试。包含合成 SQLite、双态代数、点电荷晶格、有限差分场、未收敛拒收和模拟 FCHK 往返。另对上述 31 对空结果运行收集器，返回码 2，记录 31 条缺失且无 DFT 网络。早期 CLI 帮助测试失败，修订后复测通过。未运行全量回归、Windows 批处理或真实 Gaussian、外部参考程序 任务。
