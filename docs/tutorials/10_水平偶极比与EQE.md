# 10 水平偶极比 Θ、出光效率与 EQE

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

`--tadf` 读取 `tadf --out` 写出的 k_r、k_IC、k_ISC、k_RISC、k_nr(T1)，按 25% 单重态、75% 三重态计算发光光子数。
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

注意：全原子 MD 的沉积速率比实验快约 10⁹ 倍，薄膜表面来不及弛豫，算出的 Θ 会偏向“平躺” (Scherer 等，Adv. Energy
Mater. 2024)。因此 Θ 的计算值适合用于同一系列分子之间的比较。做法是：先用有实验 Θ 的分子校准 (例如本系列中的
N[B-N-B]N-2B 92.0%、4B 94.0%、DPA-B3 92.7%、DPA-B4 97.6%、CNBN 99%、MCNBN 99%)，再预测没有测量值的分子 (PTZBN1–3)。

## 4 与实验 EQE 对照

对每个器件分别计算 η_out(Θ)、η_激子 和 EQE，与 EQE_max 比较；EQE_max / (η_out · PLQY) 给出隐含的 γ·χ。比值明显低于 1
时，说明还有激子猝灭 (TTA / STA)、电荷不平衡，或者器件的光学参数不准。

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
