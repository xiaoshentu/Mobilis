# Mobilis 2.21.4 · 薄膜迁移率的重复性与参数审计

在「薄膜与形貌 → 薄膜迁移率」中选择外重组能与来源审计、输运不确定性与分级、独立形貌与统计收敛。Windows 解压到可写目录后双击 Examples/Reliability_Demo.bat。下列命令从软件根目录运行。

## 可复现实例

    Examples/Reliability_Demo.bat

程序构造三套合成薄膜数据，每套 48 个位点、20 帧、128 对接触，采用 Marcus 速率和两个超胞尺寸，每个尺寸生成 3 个随机网络。示例不用外部计算程序。结果写到 demo_reliability，重复运行会覆盖同名案例。预期零场几何均值约 0.25045 cm²/(V·s)，三形貌区间约 0.233–0.269。合成数据没有实验含义。

## 1 · 测算外重组能

    Tools\MobilisCLI.bat film-outer --sites sites.csv --pairs pairs.csv --geometry qm --temperature 300 --min-frames 5 --out check
    Tools\MobilisCLI.bat film-network --sites sites.csv --pairs pairs.csv --lam 0.16 --lambda-json check_lambda.json --sizes 1,2,3 --seeds 4 --out film_network

第二行的 0.16 eV 仅为演示。生产计算用目标分子的内重组能。外重组能由位点能差 ΔE 的样本方差除以 2kBT 得到，逐对统计后取中位数。相同分子对在同一帧的反向记录和周期镜像只计一次。仅统计接触存在的帧，旧 film-lambda 则可使用两位点同有能量的全部帧。接触变化频繁时两者会有差异。四分位数表示分子对离散程度。时间相关会减少有效样本数，20 帧只是检查阈值。

使用同一温度的平衡纯膜，分子编号跨帧保持一致。位点能由 site-disorder 的刚性 QM 几何生成，近邻表来自 film-couplings。--geometry 仅声明来源，不会转换几何。--carrier electron 需要 E_anion_eV。混合膜请分类型分析。显式 --outer-auto 等价于确认平衡、刚性条件并直接用本次 CSV 估算，MD 温度由 --outer-temperature 给出（默认 300 K，与输运温度无关），至少 5 帧，与 --lam 配合，不可同时指定 --lambda-json 或 --lam-out。film-network 与 film-kmc 均支持。默认不开启。

核对输出 audit 中的 internal_source、outer_source、lambda_out_eV、flags 和输入文件指纹。manual 指手填，lambda_json 指文件，auto_contact 指自动，default 指沿用原命令默认。手填可覆盖旧参数文件。文件指纹不同应人工核查。程序无法从数值判断手填参数是否借用，也无法证明 MD 已平衡。

## 2 · 单形貌诊断

    Tools\MobilisCLI.bat film-uq --network film_network.json --sigma-delta 5 --out first

以最大尺寸零场迁移率为中心。network_ci95 是最大网络重复的 ln μ 均值 t 区间，反变换回原单位。size_range 是最后两个尺寸的观测范围，另列 mu_inf 外推值。--sigma-delta 单位 meV，单组分采用 GDM 比例 exp[4(σ²−σ′²)/(9(kBT)²)] 评估上下扰动情景。三者不合并，不能解释为真实材料预测误差条。

2.26.4 起，film-network、film-kmc、film-uq 另给一个合成的 95% 数值误差范围 error_range：σ 的统计误差 (直接求解)、随机网络差别和未收敛的尺寸差距在 ln μ 上按平方和合成。它仍然只是单个形貌的计算误差，与实验的偏差另行说明。单形貌的误差范围上下限相差超过 10 倍时，等级也为 C。

## 3 · 独立薄膜与实验条件

在原 film-setup 配方增加 --seeds 3 生成 seeds.json 和独立目录。逐个完成 film-run、位点、耦合和 film-network，每个目录放 film_network.json。给每个形貌指定不同的网络 --seed，保持温度、相同物种与分子数、模型、尺寸序列、内部参数及实验条件一致。film-network --seeds 是随机网络数，不能替代独立沉积。既有目录可仿照示例建立清单，记录真实 MD 种子。请核实三份轨迹确实独立，文件校验只能排除完全相同的输入。旧网络没有指纹需重新运行网络步骤。

    Tools\MobilisCLI.bat film-ensemble --plan seeds.json --filename film_network.json --tolerance 0.25 --out comparison

每个独立形貌权重相同。读取 comparison_convergence.csv 查看逐次加入形貌后的变化。形貌区间采用 ln μ 的双侧 95% Student t 均值区间，依赖独立性及近似对数正态假设。样本少时应保留逐样本值。至少 3 个形貌、区间上限/均值−1 与最近两次累计均值相对变化均不超过容差，才标记形貌稳定。若不稳定，按预先约定的批次增加独立沉积并报告全部样本。

C 表示 σ/kBT ≥ 5、尺寸未收敛或最大尺寸随机实现少于 2，只作数量级参考。尺寸要求原算法收敛且相邻两级相对变化小于 10%。单形貌其余为 B。多形貌若有 C 则整体 C，其他情形有警告或形貌未稳定为 B，全部通过为 A。重复网络种子、每形貌少于 3 个网络、网络区间上限超过中心两倍、默认或手填外重组能等会阻止 A。等级只针对零场数值稳定性，阈值为工程判据，未经实验校准。

comparison_ensemble.json 中 by_field 按场强和观测量独立统计。single 为稀载流子，density 为指定浓度，tof_tangent 为光电流切线交点。对应 film-network --fields 或 --experiment tof/sclc 的输出。不同膜厚、场强清单或测量方案不能合并。没有瞬态输出就不生成切线数据。选材时先约定目标条件，与同方法对照物逐场比较。零场 A 级不能证明高场预测准确。
