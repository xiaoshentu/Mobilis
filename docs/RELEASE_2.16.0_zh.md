# Mobilis 2.16.0 · 迁移率基准验证与不确定性量化

从“汇总与实验对比”下的“校准中心”打开“基准验证与不确定性量化”，或在源码目录运行以下命令。迁移率单位均为 cm²/(V·s)。

## 从一组可复现实例入手

```bash
python -m mobility_tool --lang zh validate-uq --table examples/ml_calib_demo/crystals_tlt_vs_exp.csv --config examples/mobility_config.json --omega-eff 1000 --samples 2000 --seed 11 --out reports/demo
```

打开 reports/demo.html 查看对数坐标一致性图和结果表。reports/demo.json 保存逐样本残差、组外误差、配置、版本、输入 SHA-256、随机种子和区间。reports/demo_catalog.csv 导出有来源的晶体参考记录。请为不同试验指定不同前缀，重复运行会更新同名前缀的文件。

本例展示两个独立分析。CSV 的六个空穴迁移率来自原项目示例（Vong 等，J. Phys. Chem. Lett. 13, 5530, 2022，表 1）。配置是单独的示范路径，不代表六个材料中的某一种。程序不会把配置计算结果强行匹配到 CSV。

示例的平均绝对对数误差为 0.42774，等效误差倍数为 2.678，六项中五项在三倍以内。BTBT 的模型值与实验值为 0.82 和 0.024。仅有三个骨架组，区间适合作为演示。不要据此声称达到了通用实验精度。

## 基准数据与多模型比较

只运行 validate-uq --out reference 即可导出原项目 crystal-bench 内置的 19 条记录。默认 8 条符合原筛选标准。保留材料、载流子、方向、结构标识、方法、实验值及来源。该库沿用项目内记录，本版未重新核查论文。结构面板与实验参考库的覆盖范围不同。

1. 可直接用 crystal-bench 生成的 *_all.csv，或自行准备 CSV。第一行含 name、mu_exp，预测列支持 mu_calc、mu_hop、mu_tlt、mu_kmc、mu_marcus 和 mu_lz。可附 carrier、T_K、direction、source、group 和 mu_exp_sd。请只提供要比较的预测列。
2. 若表头完全省略 mu_exp，程序用 name 和 carrier（hole 或 electron）连接内置参考库。若给出 T_K 或 direction，则必须与内置记录一致。存在 mu_exp 列时只使用表中值，空值不自动补齐。自带实验值时请自行核实温度、取向、制样及测量方法的一致性。
3. 内置连接遵循 crystal-bench 的默认筛选。用户自带表中，若提供角色与等级，排除非 core、B 级和 kind=max 的样本。各模型只在共同有数据的行上比较，排除原因写入报告。重复材料与载流子组合、非正或非有限迁移率会报错。不同温度、晶型和测量条件请分表计算。
4. 请用 group 指定骨架族，未填写时按软件内映射推断，未知材料按名称分组。务必人工检查映射。近似名称、衍生物、别名可能影响分组。mu_exp_sd 只作描述，不参与加权。
5. 原始残差为 log₁₀(预测/实验)。MAE 用原单位，MAE_log10 是对数残差绝对值均值，factor 是 10 的 MAE_log10 次方。配对差值 A−B 为负时 A 的平均绝对对数误差较低。若差值区间跨零，不能凭点估计断定优劣。
6. 每次有放回抽取相同数量的整组材料，所有模型共享同一组重采样。按材料行计算误差，95% 区间取第 2.5 和 97.5 百分位数。少于 3 组不提供区间。至少 2 组时，LOFO 在组外训练集估计平均对数偏移，应用于留出组。它只检验这一步校正，无法消除外部预测器原有的训练数据重叠。报告没有对底层物理模型重新拟合。

## 输入不确定性与局部敏感性

```bash
python -m mobility_tool --lang zh validate-uq --config examples/mobility_config.json --j-cv 0.10 --lam-cv 0.10 --temp-cv 0 --out reports/transport
```

使用标量迁移率 JSON，lambda_eV 为 eV，J_meV 与 J_eV 只能填一种，温度为 K。默认计算 Marcus。配置带 omega_eff_cm 或命令行指定 --omega-eff 时，同时计算 Marcus-LZ。请使用有依据的频率。传播前执行 v2.15 质控，硬错误会阻止计算。

三个相对标准差按小数填写，范围 0 至 1。默认分别为 10%、10%、0，仅为情景假设。按各自均值为 1 的独立对数正态乘子缩放，所有路径共用一个耦合乘子。各温度和模型复用抽样。未纳入路径独立误差、参数间相关性、实验偏差或模型失配。零耦合导致标称迁移率为零时对数敏感性无定义，不能进行本分析。

S_J、S_lambda、S_T 用对数步长 0.001 的中心差分计算局部对数弹性。S_J=2 表示所有耦合增加约 1% 时标称迁移率局部增加约 2%。p025 与 p975 是输入假设下的输出分位数，不能当作实验值的置信区间。建议使用不同种子和更多样本检查区间稳定性。样本数范围 100 至 100000。

## 服务器面板与复测

源码目录执行以下命令可生成独立双程序测试包，并运行专项测试。请给新面板使用尚不存在的目录。

```bash
python tools/crystal_panel/build.py my_panel
python tests/test_v180.py
```

[服务器操作说明](../tools/crystal_panel/README_zh.md) 列出首轮任务与回传方法。面板包括萘、蒽、菲、苝、并五苯两套结构、红荧烯、pyrazinacene、TAPy-CF₂CF₃、β-Alq₃。共 10 套几何结构、9 种材料。首个参考分子周围的 71 组二聚体只用于转移积分检查，不能替代完整晶体网络。用户须在有授权的服务器执行 Gaussian 与 ADF。软件没有内置这批任务的真实量化输出。
