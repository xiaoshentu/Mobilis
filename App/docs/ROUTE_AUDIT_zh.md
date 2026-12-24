# Mobilis 2.16.1 模型选择对照

在源码目录运行 `Tools\MobilisCLI.bat.route_audit examples/teaching/route.csv audit.json`。输出各模型的几何平均绝对误差倍数、三倍以内命中数、Spearman 秩相关系数和逐项预测。若秩相关系数无法定义则输出 null。指定已有输出文件将覆盖它。

CSV 每行表示一个晶体和载流子组合。name 为唯一晶体标签，carrier 为 hole 或 electron，ratio 为 2|Jmax|/λ，flag_k 为上游已记录的 0 或 1。mu_hop、mu_tlt、mu_exp 使用相同单位且均为正数。填写 exclude 表示排除该行并记录原因，未排除的缺失值报错。请使用未舍入数据，尤其是接近阈值的比值。

窗口规则在 ratio < 0.6 时采用 hopping，0.6 ≤ ratio < 1.5 时采用几何平均，ratio ≥ 1.5 时采用 TLT。覆盖规则仅在低比值且已有 K 标志时改用 TLT。该模块对照两套既有预测，不改默认求解器，也不根据实验值选择模型。

合成案例含三个有效样本、一个排除样本，窗口规则的误差倍数为 1。
