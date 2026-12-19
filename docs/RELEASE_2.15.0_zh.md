# Mobilis 2.15.0 · 科学计算质量控制与自动诊断

## 三步使用

在解压目录运行。只想检查已有文件时，第一条命令不会调用求解器。

```bash
python -m mobility_tool --lang zh qc examples/mobility_config.json --qc-out reports/input
python -m mobility_tool --lang zh mobility --config examples/mobility_config.json --json mu.json --qc-out reports/run
python -m mobility_tool --lang zh qc mu.json --strict --qc-out reports/recheck
```

示例中主导耦合为 55 meV，重组能为 0.18 eV，2|J|/λ 约为 0.611。它落在过渡区，前两条命令成功并提示复核。第三条启用严格模式，报告写出后按预期返回非零退出码。每个前缀对应 .qc.html 离线报告和 .qc.json 机器可读记录。不同批次请使用不同前缀，以免覆盖早先报告。

在迁移率界面选择“计算前检查”，或运行迁移率计算后选择“导出质控报告…”。编辑输入后请重新检查再导出。选择“检查已有结果…”可打开 qc 命令窗口。

## 判断与处置

| 状态 | 含义 | 后续处理 |
|---|---|---|
| pass | 已执行的检查未触发异常 | 还需验证模型、参数来源与实验可比性 |
| review | 存在需解释的信号 | 默认允许继续。查阅每个代码及观测值，用独立样本或其他模型复核 |
| error | 输入、记录格式或结果存在严重异常 | 返回非零退出码，修复后重算。请勿直接引用已有输出 |

- 迁移率配置检查温度、维度、重组能、耦合单位、路径长度和等价近邻数。全矢量输入还检查非零耦合方向的秩。结果若提供 P 和 count，核对 Σ count × P 与 1 的偏差是否超过 10⁻⁸。对三维迁移率张量检查有限性、对称性和半正定性。
- 沿用 diagnose 的输运分区。2|J|max/λ 在 [0.6, 1.5) 触发 CROSS，达到 1.5 触发 STRONG。低于 0.6 时，若 |J|max 超过 2kBT，触发 THERMAL。温度扫描按最低温筛查。建议对照 TLT 并核实耦合来源。
- KMC 检查模拟是否完成、MSD 末点是否突然归零、时间序列是否递增。报告标准误除以迁移率绝对值超过 20% 时提示增加采样。负的场漂移估计需检查场方向与采样噪声。薄膜有效位点少于 20 时复核尺寸效应，零场估计与网络解相差超过 3 个报告标准误时复算。阈值只用于筛查，不能推导置信水平。统计误差未包含 EHT 耦合偏差和模型系统误差。
- 重组能检查失败步骤与结果的正值。TADF 检查量子产率范围、寿命和速率，三个发光分量齐备时检查总和，绝对偏差超过 10⁻⁶ 提示复核。

## 适用范围和记录

计算时可用 --qc-out 的命令包括 mobility（不含 --table）、kmc、film-kmc、diagnose、reorg-analyze、tadf。完整参数见 [命令手册](COMMANDS_zh.md)。独立 qc 支持上述常见结果 JSON 和迁移率配置。请传入原始结果，质控报告本身不能当作输入结果重复检查。历史文件缺少的参数、图结构和采样信息无法补验。只有部分命令执行求解前检查。解析参数失败、缺失文件或求解器提前中止时可能没有报告，部分命令在质控结束前已经保存原始结果。

JSON 使用 mobilis.qc/1，包含 UTC 时间、运行环境版本、主要输入文件 SHA-256、参数、阈值、指标及逐条发现。独立复查记录的是复查环境及输入 JSON 的摘要。界面内存数据按参数快照记录。摘要未覆盖所有间接依赖文件。分享前请检查本地路径及参数。机器字段和 JSON 处置建议使用英文，中文界面和 HTML 提供中文解释，原始警告保留来源文本。

## 可复现实例

```bash
python -m mobility_tool --lang zh kmc tests/data/pentacene_RT.cif --lam .2 --temp 300 --walkers 400 --steps 500 --seed 11 --qc-out Mobilis_pentacene
python tests/test_v179.py
```

在本次 Linux 测试环境中，并五苯示例完成 200000 次跳跃，平均迁移率约 0.3206 cm²/(V·s)，报告标准误约 0.0170 cm²/(V·s)。随机数、依赖版本及平台可能引起差异。此示例仅用于软件复现。
