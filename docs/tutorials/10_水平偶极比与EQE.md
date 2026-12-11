# 10 水平偶极比 Θ、出光效率与 EQE

> **前置**：第 1 步无 (🟢)。第 2 步需要 `tadf --out` 写出的 `tadf.json`：真实分子来自教程 07 第 7 步，练习时可用教程 04 第 4 步
> 的演示文件 (省略 `--tadf` 时只算 η_out，η_激子 取 `--plqy`)。第 3 步需要 S1 优化的 Gaussian TD log (🔴)，蒸镀薄膜需要 Sobtop itp 与
> GROMACS (🟡)。第 5 步的 `tadf` 输入同教程 07。路径、编码与 `run_film.bat` / `.sh` 见教程 01 第 6 节。

OLED 的外量子效率可以写成 EQE = γ · η_激子 · η_out。其中电荷平衡 γ 一般接近 1；η_激子 是每个激子发出的光子数，
由 TADF 动力学决定，已经包含了辐射效率 q_eff；η_out 则主要由发光偶极的取向 Θ 决定，各向同性时约 20%，完全水平时约 34%。本教程把这几项分别算出来，再与文献的
EQE_max 比较。

## 1 器件出光：η_out 与 Θ

器件结构从衬底一侧写起，单位 nm，其中一层命名为 EML；最后一层 (金属阴极) 按半无限厚处理：

```
python -m mobility_tool outcouple --stack "glass / ITO 100 / HATCN 5 / NPB 30 / EBL 10 / EML 20 / HBL 10 / DPPyA 30 / LiF 0.5 / Al" --lam 455 --theta 0.92 --plqy 0.96 --scan-theta --plot oc.png --out oc.json
```

输出包括：Purcell 因子 F；能量分到空气、衬底模、波导模与吸收、表面等离激元四个通道的比例；η_out；EQE；以及 Θ = 0.6–1.0 时
η_out 的变化。`--spectrum` 可以换成实测或计算的 PL 光谱，程序会对光谱做加权平均。发光位置默认取 EML 中 20%、50%、80% 三处的
平均 (`--z`)。

折射率默认用内置的近似值 (玻璃、ITO、Al、Ag、LiF、Liq、HATCN，以及 n ≈ 1.75–1.8 的有机层)。有椭偏数据时，用
`--nk ITO=ito_nk.csv NPB=npb_nk.csv` 替换，文件为 λ (nm)、n、k 三列。

## 2 激子利用：η_激子

```
python -m mobility_tool outcouple --stack device.txt --spectrum PL.csv --theta 0.92 --tadf tadf_2B.json --exp-eqe 24.2
```

`--tadf` 读取 `tadf --out` 写出的 k_r、k_IC、k_ISC、k_RISC、k_nr(T1)，默认按 25% 单重态、75% 三重态计算发光光子数；
`--singlet-fraction 0.2,0.25,0.3` (v1.70) 改变或扫描单重态比例。不带 `--tadf` 而给出 `--singlet-fraction` 时按普通荧光发光体处理
(只有单重态发光，χ = 单重态比例)。`eqe-series --singlet-fraction` 可对整个系列重新计算。
其中 k_r 乘以 Purcell 因子 F，因为微腔会改变辐射速率。

## 3 预测 Θ

S1 优化的 log 里有跃迁偶极，以及它所对应的几何结构：

```
python -m mobility_tool theta --log MOL_02_S1_optfreq.out --cif MOL.cif
python -m mobility_tool theta --log MOL_02_S1_optfreq.out --film film/final_frames.gro --resname MOL --out theta.json
```

第一条命令给出各低指数晶面平行于衬底时的 Θ，只适用于结晶或有织构的薄膜。第二条命令用于蒸镀薄膜。蒸镀薄膜由下面两步得到：

```
python -m mobility_tool film-setup --guest-itp MOL.itp --guest-geom MOL_01_S0_optfreq.fchk --host-itp HOST.itp --host-geom HOST.fchk --wt 3 --n 400 --outdir film
python -m mobility_tool film-run film
```

## 3.1 Θ 的校准 (必要步骤)

> **蒸镀 MD 算出的 Θ 绝对值不能直接用。** 全原子 MD 的沉积速率比实验快约 10⁹ 倍，薄膜表面来不及弛豫，算出的 Θ 系统地偏向
> “平躺” (Scherer 等，Adv. Energy Mater. 14, 2403124 (2024))。必须用同一系列、有实验 Θ 的分子校准后再预测；**没有校准分子时，
> 计算的 Θ 只能用于同系列分子之间的排序和相对比较**，不能代入 `outcouple` 当作绝对值。

**校准的数学形式。** 把 Θ 换成跃迁偶极的取向序参数 S (`theta --S` 用的同一个定义)：

  S = 1 − 3Θ/2，Θ = (2 − 2S)/3

各向同性时 Θ = 2/3、S = 0，完全水平时 Θ = 1、S = −1/2。MD 的偏差表现为取向的各向异性被放大，因此用一个比例因子 k 缩放 S：

  S_exp ≈ k · S_calc，k = Σ S_exp S_calc / Σ S_calc² (对校准分子求和，过原点的最小二乘)

  Θ_校准 = (2 − 2k · S_calc)/3 = 2/3 + k (Θ_calc − 2/3)

也就是把计算值偏离各向同性的部分按 k 缩小 (MD 偏向平躺时 k < 1)。单参数形式只要 1 个校准分子就能定出 k，并保证各向同性的
分子校准后仍是各向同性；校准分子 ≥ 4 个且 Θ_calc 跨度足够大时，也可以拟合两参数的直线 S_exp = a + b S_calc 作比较。

**操作步骤：**

1. 选校准分子：同一类骨架、同一主体、同一掺杂浓度，实验 Θ 用同一种方法 (角分辨 PL) 测得，最好 3 个以上，并覆盖目标分子
   可能的 Θ 范围。例如本系列中 N[B-N-B]N-2B 92.0%、4B 94.0%、DPA-B3 92.7%、DPA-B4 97.6%、CNBN 99%、MCNBN 99%。
2. 校准分子与待预测分子 (例如 PTZBN1–3) 用**完全相同**的 `film-setup` 参数 (`--host-itp`、`--wt`、`--n`、`--box`、`--T-sub`、
   `--cycle-ps`、`--final-ps`) 运行 `film-run`，再分别 `theta --film … --resname … --out MOL_theta.json`。
3. 用 `theta-calib` 求 k、留一法误差与校准后的 Θ (实验值可写小数或百分数)：

```
python -m mobility_tool theta-calib --ref NBNB2B_theta.json=92.0 NBNB4B_theta.json=94.0 DPAB3_theta.json=92.7 DPAB4_theta.json=97.6 CNBN_theta.json=99 MCNBN_theta.json=99 --predict PTZBN1_theta.json PTZBN2_theta.json PTZBN3_theta.json --out theta_calib.json --write-dir theta_cal
```

   输出 k、留一法误差 (均方根、平均与最大 |ΔΘ|)、Spearman ρ，以及每个分子的 Θ_calc → Θ_校准；参照分子太少、计算值饱和或
   留一法误差相对实验值的分布不够小时会给出提示。分子较多时也可以写成表格 (`--table theta_calib.csv`，列 name、theta_calc、
   theta_exp，待预测的分子 theta_exp 留空)。校准分子 ≥ 4 个且计算值有跨度时，可加 `--model linear` (或 `auto`) 与单参数结果比较。

4. 判断能否用绝对值：留一法的平均 |ΔΘ| 明显小于校准分子实验 Θ 的分布宽度时，校准后的 Θ 可以作为预测值，并把留一法误差作为
   它的不确定度；否则 (或校准分子的 Θ_calc 几乎相同、都接近 100%) 只报告排序。
5. 应用：`outcouple --theta-json theta_cal/PTZBN1_theta_cal.json` (校准后的值；不要直接用 `theta --out` 写出的未校准 JSON)，
   同时加 `--scan-theta` 给出 η_out 对 Θ 的敏感性；论文中写明校准分子、k 与留一法误差 (都在 `theta_calib.json` 中)。

减小偏差本身的办法是更长的沉积周期 (`--cycle-ps`) 和更高的衬底温度 (`--T-sub`)；但即使这样，校准仍然需要。

## 4 与实验 EQE 对照

对每个器件分别计算 η_out(Θ)、η_激子 和 EQE，与 EQE_max 比较；EQE_max / (η_out · PLQY) 给出隐含的 γ·χ。比值明显低于 1
时，说明还有激子猝灭 (TTA / STA)、电荷不平衡，或者器件的光学参数不准。遇到这种情况时按第 6 节的顺序排查。

## 5 消融分析、滚降与汇总

哪一项物理决定了速率，以及速率与实验的吻合程度：

```
python -m mobility_tool tadf --s0 s0.fchk --s1 s1.fchk --t1 t1.fchk --soc-file soc.csv --e-t2 2.75 --ablate --exp k_RISC=1.0e5,k_r_S1=1.5e8 --out tadf_MOL.json
```

程序从完整模型出发，依次关闭 Duschinsky 混合、HT、自旋–振动耦合、T2/T3 和高精度能量校正，列出每种情况下的速率、
k_RISC 相对完整模型的倍数，以及与实验值的对数偏差。

效率滚降 (k_TT、k_ST 是参数；给出实验点时拟合 k_TT)：

```
python -m mobility_tool rolloff --tadf tadf_MOL.json --d 20 --exp 0.01:30.4,10:24.5 --plot rolloff.png
```

输出里的稳态三重态寿命 τ_T 是分子本身的指标：RISC 越快，τ_T 越短，滚降越小。模型不含电荷不平衡和极化子猝灭，
适合比较同一系列分子的趋势。

每个器件用 `outcouple --name MOL --exp-eqe 30.4 --out MOL_oc.json` 计算一次，然后汇总：

```
python -m mobility_tool eqe-series A_oc.json B_oc.json C_oc.json --out eqe_series
python -m mobility_tool shape A_02_S1_optfreq.out B_02_S1_optfreq.out --out shape.csv
```

`eqe-series` 给出每个分子的 Θ、η_out、η_激子、计算与实验 EQE，以及隐含的 γ·χ。`shape` 给出长宽比、平面度和分子平躺时的
Θ，用来寻找 Θ、FWHM 与分子形状之间的关系。

## 6 常见异常与处理

隐含的 γ·χ = EQE_max / (η_out · PLQY) 偏离 1 时，按“光学 → 激子 → 电学”的顺序排查：前两项可以用已有的数据核对，最后一项只能在
排除前两项之后推断。

| 输出特征 | 可能原因 | 下一步 |
|---|---|---|
| γ·χ < 0.8 | ① 光学参数：层厚、折射率、发光位置、Θ 不准 | 核对 `--stack` 的层厚与器件文献一致；有椭偏数据时用 `--nk`；用 `--spectrum` 换成实测 PL；看 `--scan-theta` 中 η_out 对 Θ 的变化，用第 3.1 节校准后的 Θ |
| (接上) | ② η_激子 被高估：计算的 PLQY、k_RISC 偏离实验 | 用实验的薄膜 PLQY (`--plqy`) 代替 `--tadf` 计算一次；两者差别大时回到教程 07 的检查点 (ΔE_ST、k_RISC 的不确定度区间) |
| (接上) | ③ 电荷不平衡或激子猝灭 (TTA、STA、极化子猝灭) | ①② 都排除之后才这样判断；`rolloff` 拟合 k_TT，`device-diagram` 检查注入势垒与发光体陷阱；EQE_max 出现在很低亮度时多为电荷不平衡 |
| γ·χ > 1 (不物理) | η_out 被低估：Θ 偏低、ETL 厚度或阴极距离不对；或实验 EQE 用了出光增强 (半球透镜、微结构) | 核对层厚与 Θ；确认实验 EQE 的测量条件；薄膜 PLQY 高于所用值时更新 `--plqy` |
| η_out 比同类器件低很多 (< 20%，Θ > 0.85) | 发光层离金属阴极太近，表面等离激元比例大 | 看输出的“表面等离激元/倏逝”比例；检查 ETL 厚度与 `--z` 发光位置 |
| Purcell 因子 F ≫ 1 而 η_激子 明显变化 | 微腔改变了 k_r，k_r 与 k_RISC、k_nr 竞争 | 正常的物理效应 (k_r 已乘 F)；与 F = 1 (`--plqy` 模式) 比较说明微腔的作用 |
| 计算 Θ 对所有分子都接近 100% (`theta-calib` 提示取向饱和) | 沉积太快造成的饱和，分子之间无法区分 | 增大 `--cycle-ps`、`--T-sub`；Θ 只用于排序，或换用晶面 Θ (只限结晶 / 织构薄膜) |
| `theta --cif` 与 `--film` 相差很大 | 晶面 Θ 只对结晶或有织构的薄膜成立 | 无定形蒸镀膜用 `--film` 的结果 |
| `rolloff` 拟合的 k_TT 不合理 | 模型不含电荷不平衡和极化子猝灭 | 只比较同系列分子的趋势与 τ_T，不报告 k_TT 的绝对值 |
| `eqe-series` 中计算与实验 EQE 秩相关好、绝对值系统偏高 | 系统性的 γ·χ < 1 (各器件相同的电学损失) | 可以接受；报告平均的 γ·χ 与秩相关 ρ |

## 检查点

第 1 步的器件 (`--lam 455 --theta 0.92 --plqy 0.96`) 在 Mobilis 1.68.0 上实测：

| 输出 | 实测值 |
|---|---|
| Purcell 因子 F | 1.376 |
| 能量去向 | 空气 28.8%，衬底模 33.4%，波导模与吸收 23.7%，表面等离激元/倏逝 14.0% |
| η_out、EQE (γ = 1) | 28.8%、28.0% (q_eff = 97.1%) |
| `--scan-theta` | Θ = 0.67 时 η_out = 19.9%，Θ = 1.00 时 31.9% (与开头“各向同性约 20%、完全水平约 34%”的量级一致，具体值取决于器件结构) |

第 2 步用教程 04 的演示 `tadf.json` (`--tadf tadf.json --exp-eqe 24.2`，其余同第 1 步)：η_激子 = 100%，EQE (γ = 1) = 28.8%，
对应隐含的 γ·χ = 24.2 / 28.8 ≈ 0.84。
