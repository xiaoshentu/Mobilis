# Mobilis 2.20.0 | 非晶有机半导体能量无序分解与分子设计

## Windows 快速开始

运行 Tools/Film_Design.bat 查看合成网络报告。拖入自建清单计算自己的数据。参考 [分步案例](tutorials/13_examples.md)。图形界面的入口位于薄膜与形貌下的位点能与能量无序。

## 1　Gaussian 气相与嵌入环境

将单组分多帧 GRO 拖至 Tools/Export_IP.bat，输入残基名和分子目录绝对路径，体相选择 Y。分子目录名例如 MOL，应包含 MOL_01_S0_optfreq.xyz 和同一几何与元素顺序的 MOL_17_S0_chelpg.chg（每行元素、x、y、z、原子电荷），也兼容原有批量量化目录。必须有中性分子拟合电荷，内置默认电荷会被拒绝。MD 轨迹须保持分子索引和原子顺序，不要混入未建模的第二组分。

默认无放回抽取 12 个分子，均匀选择 4 帧，嵌入半径 15 Å，wB97XD/6-31G(d)。每个构象生成 neutral、cation、neutral_emb、cation_emb 四个单点，共 192 个输入。下列命令仅为示例，请在主目录根据文件位置调整。命令行可通过 --molecules 和 --frames 改变采样数量。

```bat
Tools\MobilisCLI.bat film-ip-export --gro MOL.gro --species MOL=MOL --bulk --export MOL_IP --molecules 12 --frames 4 --nproc 8 --mem 8GB
Tools\MobilisCLI.bat film-ip MOL_IP --g16 "C:\G16W\g16.exe" --workers 4
Tools\MobilisCLI.bat film-ip MOL_IP
```

将生成的任务文件夹拖至 Tools/Run_IP.bat 执行。默认 G16DIR=C:\G16W，同时 4 个任务，每任务 8 核、8 GB；按实际内存和许可设置 MOBILIS_IP_WORKERS。各任务有独立 scratch，检查输出最后一次 SCF 与正常终止，并按输入修改时间重算旧结果。不要并行启动旧 run_all_conf.bat 和新队列。中断后若目录 .paired_ip_running 存在，先确认没有运行进程。仅在确认任务均已退出后移除该空目录。变更结构或方法时用新目录。Tools/Read_IP.bat 仅收集，支持既有 site-conf 的同名任务，不发起计算。

Test_Results 下的 paired.csv 和 paired.json 只对四个状态齐全的构象作配对分析，缺项列为 missing。输出 IP=阳离子能量−中性能量（eV），difference=嵌入−气相，嵌入为固定电荷环境。每个分子至少 2 个配对构象、至少 3 个可用分子才能分解。用分子内残差自由度合并动态方差，从分子均值间方差中扣除动态方差除以平均帧数。这沿用原稿的近似，要求采样帧相关性低。未分辨的静态方差按零截断并标志。不能将嵌入 IP 或差值直接再加到环境位点能上。SCF 正常终止仍需检查自旋、电子态与计算级别。

## 2　生成固定形貌的 A/B/C/D 输入

已有位点 CSV 与耦合文件时直接使用。以下示例采用单组分体相、MD 几何及双轨道，残基名称和轨迹必须一致。DMA punch 由已有 dma 命令生成。请确认与原计算采用相同的电荷和极化模型。

```bat
Tools\MobilisCLI.bat site-disorder --gro MOL.gro --species MOL=MOL --states cation --geometry md --z-period box --out point
Tools\MobilisCLI.bat site-disorder --gro MOL.gro --species MOL=MOL --states cation --geometry md --z-period box --multipoles MOL=MOL.punch --out dma
Tools\MobilisCLI.bat site-conf --gro MOL.gro --species MOL=MOL --calibrate MOL_IP --conf-model gauss --conf-source gas --out gauss
Tools\MobilisCLI.bat film-couplings --gro MOL.gro --species MOL=MOL --geometry md --orbitals 2 --z-period box --out network
Tools\MobilisCLI.bat film-design manifest.csv --out design_results
```

examples/teaching/synthetic/manifest.csv 每行对应独立形貌。所有路径相对于清单所在目录，须位于此目录或其子目录。point 与 multipole 分别填 point_sites.csv、dma_sites.csv。levels 填 gauss_conf.csv 或 map_conf.csv，读取 dE_cation_eV。pairs 填 network_pairs.csv。可选 structure 填 XYZ 或中性 Gaussian 输出。A/C 必须是未添加构象项的位点能，B/D 使用相同的构象偏移。gauss 在各帧保持同一分子静态偏移，map 允许逐帧变化。程序检查分子、坐标、帧和边重复，点电荷与多极矩文件内容不得相同。

T 为 K，lambda_int 是总内重组能，lambda_q 是量子部分，lambda_out 为外重组能，hw 为量子振动能，均以 eV 计。J_scale 为原始耦合缩放系数。若耦合已校准，应设为 1。model 可选 mlj 或 marcus。示例参数用于教学，请按实际体系填写。相同材料做尺寸比较必须保持物理参数与校准模型一致。所有实际网络计算均为单组分、单空穴、零场面内迁移率，单位 cm² V⁻¹ s⁻¹。不能直接替代有限电场 TOF、SCLC 或晶体 TLT。

## 3　结果解释

A 点电荷，B 点电荷加构象，C 多极矩，D 多极矩加构象。以 a、b、c、d 表示 log10 迁移率。

- 构象响应为 b−a、d−c。静电模型响应为 c−a、d−b。每类带符号均值之和等于 d−a。交互项为 d−b−c+a。
- η 使用每类两个响应绝对值的均值，构象占两类之和的比例。两项均无响应则 η 不定义。两种加入顺序都支持同一主导因素且同类响应不反号时给出主导标签，其他为混合。η 是计算模型的敏感性，不能解释为实验误差占比。
- 输出逐方案张量、静态与动态宽度及沿输运边的相关函数。按首帧出现的跃迁向量长度每 2 Å 分箱，均值中心化后按全体位点方差归一；只统计非零耦合的边，非全空间径向相关。结构描述符包括重原子数、重原子几何回转半径、厚度比和几何推断的非环可扭转键数。Gaussian 输出可附偶极矩和无迹四极矩范数。没有经过独立材料验证的预测模型。
- 对同一材料的 D 方案按分子数分组，汇总独立形貌几何平均迁移率和自然对数标准误。末 3 个尺寸各至少 3 个独立形貌、每个有效占据位点数至少 20，且相邻两个尺寸的 |Δln μ| 加两倍合成标准误经 expm1 转换后均不超过 tol（默认 10%）才标记平台。任何输入错误会阻止整批平台判断。文件摘要能排查完全重复的输入，独立性仍需由独立初始构型和制备历史保障。复制周期盒不构成独立形貌。
