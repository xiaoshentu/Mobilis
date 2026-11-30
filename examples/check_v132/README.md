# Mobilis 测试步骤

三层测试都不需要 Gaussian 或 ADF，可以在任何装好 Python 的电脑上运行。

| 层 | 内容 | 命令 | 时间 (单核) |
|---|---|---|---|
| 1 | 自动测试：全部模块与精确解、解析解、参考值比较 | `python tests/run_all.py --quick` | 约 12 分钟 (完整版约 30 分钟) |
| 2 | 论文结果复现：Table 2、Figure 3、Tables 4–5、Figures 4/6/7，逐个数字与 `expected_output/` 比较 | `python examples/test_run/run_test.py` | 约 1 分钟 |
| 3 | 新功能检查：用真实命令运行 TVCF/TADF、形变势、项目文件、CEDS、MD 与外部轨迹、图形界面 | `python examples/check_v132/run_check.py` | 约 10 分钟 |

Windows 下双击本文件夹中的 `测试Mobilis.bat` 依次运行三层。

## 步骤

**1. 准备环境**

```bat
python --version                      :: 需要 3.9 或更高
pip install numpy scipy matplotlib    :: 必需
pip install numba                     :: 可选，加速 MD 与 KMC
pip install MDAnalysis                :: 可选，ceds traj 读取 .xtc / .trr / .dcd
```

**2. 解压并进入源码文件夹**

```bat
cd /d D:\Mobilis-1.32.0
python -m mobility_tool --version     :: 应显示 Mobilis 1.32.0
```

**3. 自动测试**

```bat
python tests\run_all.py --quick
```

每个测试脚本一行，`ok` 为通过，`FAIL` 为失败 (下面紧接着打印最后 3000 个字符的输出)。最后一行应为 `全部通过`。
去掉 `--quick` 运行完整版 (多出 test_v18、test_v32 与界面冒烟测试)。只想测某一项时直接运行该脚本，例如
`python tests\test_v55.py` (外部 MD 轨迹)。

**4. 论文结果复现**

```bat
cd examples\test_run
python run_test.py
```

最后一行报告全部结果是否与 `expected_output/` 一致 (相对容差 10⁻⁶)。

**5. 新功能检查**

```bat
cd examples\check_v132
python run_check.py            :: 全部 8 步
python run_check.py --quick    :: 跳过第 6、7 步 (约 1 分钟)
python run_check.py --only 6   :: 只运行第 6 步
```

| 步 | 检查内容 | 通过条件 |
|---|---|---|
| 1 | Python 与库的版本、程序版本 | Python ≥ 3.9，Mobilis ≥ 1.33 |
| 2 | `tadf` (examples/tvcf_demo 的苯模型) | k_r = 6.64×10⁶、k_ISC = 4.43×10⁶、k_RISC = 7.83×10⁴ s⁻¹ (±1%)，总量子产率 1 |
| 3 | `dp-gen` 与 `dp` (examples/dp_demo) | 拟合还原构造值 C_a = 11 GPa、C_b = 16 GPa、E₁ = −1.1 eV |
| 4 | `project new` 与 `project check` | 全部步骤的参数有效 |
| 5 | `ceds run --source eht` (并五苯，300 K) | G1 空穴 σ_V 在 5–12 meV |
| 6 | 刚体 MD → 写成 GROMACS .gro → `ceds traj` 读回 | 两种分析的 σ_V 相差 < 3%，核形变 ≈ 0 |
| 7 | 图形界面冒烟测试 (不弹窗口) | tests/smoke_gui.py 退出码为 0 |
| 8 | `spectrum` 与 `tadf --soc-file --e-t2` (examples/tvcf_demo) | 荧光峰 435 ± 2 nm、FWHM 25–40 meV；T2 的 RISC 份额 10–40% |

每一步的命令与完整输出在 `output/N_*.log`，结果文件 (tadf.json、dp_results.csv、ceds_mc.csv、ceds_traj.csv/.png
等) 也在 `output/` 中，可以打开查看。

## 失败时

- 先看 `output/` 中对应的 .log，或 run_all 打印的输出末尾。
- `ModuleNotFoundError`：安装提示的库。`tkinter` 缺失只影响第 7 步与界面 (Linux：`sudo apt install python3-tk`)。
- 中文乱码：在 cmd 中先运行 `chcp 65001`，或用 `python tests\run_all.py --ioenc gbk` 检查编码问题。
- 第 5 步 σ_V 是随机采样，偶尔接近边界时重新运行一次；连续失败才是问题。
- 把失败的 .log 发给开发者即可复现。

## 用自己的外部轨迹试 `ceds traj`

```bat
python -m mobility_tool ceds traj --cif my.cif --source eht --md-top npt.gro --traj npt_300K.xtc --temps 300 --skip-ps 100 --out my_ext.csv
```

先看输出开头的三行映射报告：第一帧核原子偏差 (应 < 1 Å)、核形变 RMSD (> 0.25 Å 会警告)、平均晶胞相对 CIF 的变化
(通常 < 3%)。MD 盒子必须是 CIF 晶胞的超胞且轴的顺序相同。
