# 13　从通用案例开始

在软件主目录打开命令提示符。下面的练习都不需要 Gaussian、ADF 或 GROMACS。先看参考输出，再在独立目录复算。教学输入位于 examples/teaching。合成数值仅供练习，不能用于评价真实分子。

## 1　如何区分两种无序来源

双击 Tools/Film_Design.bat 打开[参考报告](../../examples/teaching/film_reference/report.html)。把 [manifest.csv](../../examples/teaching/synthetic/manifest.csv) 拖到同一批处理即可复算。也可运行

    ..\..\Tools\MobilisCLI.bat film-design examples/teaching/synthetic/manifest.csv --out my_film

清单中每行对应一个合成周期网络。36、64、100 个位点各有 3 组独立随机场，几何形状用同一示例分子表示。每行都在同一网络上计算四种方案。A 是原始位点能，B 加入构象偏移，C 更换静电位点能，D 同时启用两项。查看 summary.csv 的首行，A 约为 0.17463，D 约为 0.13939 cm² V⁻¹ s⁻¹。η 约为 0.568，说明该样本两项响应量级接近。逐方案的有效位点数、能量相关和迁移率张量见 results.json。

## 2　只有汇总表时能得到什么

    ..\..\Tools\MobilisCLI.bat film-design examples/teaching/contrast.csv --summary --ip-stats examples/teaching/statistics.csv --out my_contrast

Demo-1 的两项在乘法尺度上独立，交互项约为零，η 为 1/3。Demo-2 缺 C，软件保留空缺。统计表由三个假想分子组成，平均帧数校正后的气相和嵌入静态宽度分别约 18.71 与 7.07 meV。修改 statistics.csv 的副本，增大分子内标准差，观察校正静态宽度的变化。

## 3　如何判断超胞尺寸是否足够

    ..\..\Tools\MobilisCLI.bat size-scan examples/teaching/network.json --carrier hole --sizes 3,4,5,6 --realizations 1 --out my_sizes

[萘网络参考结果](../../examples/teaching/size_reference/report.html) 来自 tests/data/naphthalene_benchmark.cif 的静态 EHT 网络。L=3 和 L=6 时最大主迁移率分别约为 5.46 和 4.33。此组刻意采用少量采样，平台判据未通过，外推值为空。练习时将 --realizations 增大到 4，比较误差和趋势。详见 [三维输运](../TRANSPORT_2180_zh.md) 和 [稀疏算法](../SPARSE_2190_zh.md)。

## 4　规则比较与结构计算

第一条使用三个有效合成样本及一条排除记录，窗口规则的误差倍数为 1。第二条从晶体结构、量化输入到耦合和迁移率依次做五步回归，判断标准见 [案例说明](../../examples/test_run/README.md)。需要一次完整的薄膜流程时，参阅 [mCP 250 分子教学案例](12_mCP示例案例：非晶主体的迁移率与实验对比.md)。

## 5　把案例换成自己的数据

复制清单与输入到单独项目目录，保持相对路径，核实温度、能量单位、重组能和耦合是否已缩放。操作见 [非晶输运指南](../DESIGN_2200_zh.md) 及 [项目归档](../TEST_RESULTS_zh.md)。不要将项目结果写回教学参考目录。

## 时间关联练习 · 2.20.6

从薄膜菜单选择 film-time，载入演示数据并运行。打开 lags.csv，核对相同滞后下 uninterrupted + returned = endpoint。比较 61.54% 的相邻帧保留率与 62.82% 的整帧乱序期望。再用 film-tail 演示数据观察同一材料的空间关联。两者的统计对象见[使用说明书](../USER_MANUAL_zh.md)。

## 独立验证练习 · 2.20.7

运行 Examples/Experiment_Demo.bat。检查 9 个匹配点、3 个留出材料以及 by_protocol.csv 中分开的 TOF 和 SCLC 记录。把模板复制到临时目录，在预测表中只改一行膜厚，重新冻结、验证。预期 8 行匹配、1 行进入 excluded.csv，归档状态为 partial。参见[完整步骤](../EXPERIMENT_2207_zh.md)。
