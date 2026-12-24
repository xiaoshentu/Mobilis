# Mobilis 2.18.0 | 三维周期输运与自适应网络维度识别

## 开始使用

将 CIF、CIF 目录、清单 CSV 或 inputs.json 拖到 Tools/Periodic_TLT.bat。默认对两种载流子运行配对计算，生成独立结果目录。目录输入会递归搜索 CIF。单项错误记在 errors.csv，部分失败会返回非零状态。输入清单格式见 AUDIT_2172_zh.md，列为 cif,md_csv,T_K。历史数据按输入温度使用，缺失的层间耦合不会自动补齐。

在图形界面“结构/晶体”载入 CIF 并计算全部二聚体 J。输运理论页选择结构页晶体作为带符号耦合来源，在 TLT 的“传输平面”中选择“自适应”“三维”或“二维对照”。L 设为 0 时程序自动选尺寸。保留原“自动”二维模式，便于复现旧结果。图形界面沿用结构页耦合与动态无序中位数选项，命令行 CIF 走 CEDS 的 EHT 路径。跨入口比较前请统一活性分子、耦合符号、截断、温度和无序参数。图形界面导出的单次结果 JSON 用于记录，批量重放请用 inputs.json。

## 命令行

在解压目录运行，输出位置请用新目录。首条仅分析网络，第二条计算萘的两种载流子。后两条展示单文件计算，需替换为本地 CIF 名。

```bat
Tools\MobilisCLI.bat periodic-tlt examples/teaching/network.json --mode classify --out ranks
Tools\MobilisCLI.bat periodic-tlt examples/teaching/network.json --mode compare --out paired
Tools\MobilisCLI.bat periodic-tlt crystal.cif --mode adaptive --carrier electron --size 5 --realizations 16 --seed 1 --out sample
Tools\MobilisCLI.bat periodic-tlt crystal.cif --mode full --temp 300 --htau 5 --sigma 0.30 --site-mev 0 --cutoff 4 --out full3d
```

transport.csv 含筛选指标与主值。transport.json 保存张量、主轴、分位点秩和输入记录编号。inputs.json 保留网络、来源指纹和统计量。transport.html 可离线筛选和切换笛卡尔截面。旧 EHT 记录缺少相位元数据时，请重新导入 CIF。

## 判据与边界

- 先按每条物理键的均方根耦合 √(J²+σ²) 构建网络，求各连通分量中闭合路径的晶格平移秩，报告最大值及逐位点值。0、1、2、3 表示有限簇、链、层和三维贯通。强键扫描分别保留峰值的 35%、50%、70% 及以上。强键秩随阈值变化，不能直接解释为输运机制。
- 沿用晶胞代表平移校正，从 ab、ac、bc 中最小化排除的均方根耦合平方和。全部有限则跳过 TLT。无权重损失时层内与全网相同。有损失且全秩低于 3、排除权重超过 1%、35% 强键仍为三维、存在有限位点或候选层降秩至所需维度以下时保留全网。倾斜层不强制展平。
- 其余候选做配对验证。至少 4 个样本，张量相对 Frobenius 差 ≤5%，且最大主值差绝对值加两倍配对差标准误 ≤ 全网最大主值的 5%，才接受层内近似。这里的阈值是本版筛查设定。比较以整体张量和最大主值为主，研究垂直方向或弱轴时请直接用 full。
- compare 对数值可计算的网络均给出两套结果。adaptive 只对待验证候选额外计算删键结果，仍计算全网基准。full 只算全网。按同一三维超胞和随机样本生成键与位点能，层内对照将跨层键置零，保留键的笛卡尔位移。该对照与旧版单层独立采样的边界条件不同。
- 使用 Gaussian 静态无序抽样及原有 TLT 内核。先平均 3×3 张量再对角化。单位为 cm² V⁻¹ s⁻¹。delta_pct = 100 × (层内 μ₁ / 全网 μ₁ − 1)。paired_se 是主值差的删一法标准误，与迁移率同单位，不能覆盖方法、有限尺寸或实验误差。CEDS_MD 使用各键均值和标准差，独立抽样忽略时间与空间相关。
- 默认目标约 512 位点，三轴各至少 3 个晶胞。稠密对角化耗时随总位点数约三次方增长，上限 1500 位点。出现周期自重合或不同键映射到相同位点对时自动增大尺寸，手动指定尺寸则报错。未实现无限尺寸外推。
