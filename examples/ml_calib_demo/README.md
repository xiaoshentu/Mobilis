# ml-calib 示例

`crystals_tlt_vs_exp.csv`：六个分子晶体的实测空穴迁移率（文献平均值 ± 离散）与瞬态局域化理论计算值（全布里渊区声子），
取自 Vong et al., J. Phys. Chem. Lett. 13, 5530 (2022), Table 1。只用于演示 `ml-calib` 的用法。

```
python -m mobility_tool ml-calib examples/ml_calib_demo/crystals_tlt_vs_exp.csv
```

只有 6 个材料时，程序只比较不校正、常数偏移和线性三种模型。结果显示不校正的模型留一误差最小，
误差主要来自 BTBT（计算值偏高约 34 倍）。这正说明需要按输运区间选择模型（见 `--baseline consensus`）。
