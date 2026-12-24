# Mobilis 测试步骤

| 层 | 内容 | 命令 | 时间 (单核) |
|---|---|---|---|

Windows 下双击本文件夹中的 `测试Mobilis.bat` 依次运行三层。

## 步骤

**1. 准备环境**

**2. 解压并进入源码文件夹**

```bat
cd /d D:\Mobilis-1.32.0
Tools\MobilisCLI.bat --version     :: 应显示 Mobilis 1.32.0
```

**3. 自动测试**

**4. 通用基准算例**

最后一行报告全部结果是否与 `expected_output/` 一致 (相对容差 10⁻⁶)。

**5. 新功能检查**

| 步 | 检查内容 | 通过条件 |
|---|---|---|
| 2 | `tadf` (examples/tvcf_demo 的苯模型) | k_r = 6.64×10⁶、k_ISC = 4.43×10⁶、k_RISC = 7.83×10⁴ s⁻¹ (±1%)，总量子产率 1 |
| 3 | `dp-gen` 与 `dp` (examples/dp_demo) | 拟合还原构造值 C_a = 11 GPa、C_b = 16 GPa、E₁ = −1.1 eV |
| 4 | `project new` 与 `project check` | 全部步骤的参数有效 |
| 5 | `ceds run --source eht` (并五苯，300 K) | G1 空穴 σ_V 在 5–12 meV |
| 7 | 图形界面冒烟测试 (不弹窗口) | tests/smoke_gui.py 退出码为 0 |
| 8 | `spectrum` 与 `tadf --soc-file --e-t2` (examples/tvcf_demo) | 荧光峰 435 ± 2 nm、FWHM 25–40 meV；T2 的 RISC 份额 10–40% |

每一步的命令与完整输出在 `output/N_*.log`，结果文件 (tadf.json、dp_results.csv、ceds_mc.csv、ceds_traj.csv/.png
等) 也在 `output/` 中，可以打开查看。

## 失败时

- 先看 `output/` 中对应的 .log，或 run_all 打印的输出末尾。
- 第 5 步 σ_V 是随机采样，偶尔接近边界时重新运行一次；连续失败才是问题。
- 把失败的 .log 发给开发者即可复现。

## 用自己的外部轨迹试 `ceds traj`

```bat
Tools\MobilisCLI.bat ceds traj --cif my.cif --source eht --md-top npt.gro --traj npt_300K.xtc --temps 300 --skip-ps 100 --out my_ext.csv
```

先看输出开头的三行映射报告：第一帧核原子偏差 (应 < 1 Å)、核形变 RMSD (> 0.25 Å 会警告)、平均晶胞相对 CIF 的变化
(通常 < 3%)。MD 盒子必须是 CIF 晶胞的超胞且轴的顺序相同。
