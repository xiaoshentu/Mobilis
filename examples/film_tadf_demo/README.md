# 薄膜中 ΔE_ST 分布上的速率 (v2.12)

不需要量化结果的快速估计：

    python -m mobility_tool tadf-ens "sigma:mean=0.15,gap=0.02,soc=0.5" --lam 0.1 --out demo

真实流程：tadf-snap 导出快照作业 → ORCA 计算 → tadf-snap --read → tadf-ens (可加 --nominal tadf.json、--gap-mean、--exp-trpl)。

实验参考集与 k_RISC 校准：

    python -m mobility_tool photo-bench --list
    python -m mobility_tool photo-bench --calibrate --predict new_emitters.csv

new_emitters.csv 示例见同目录。
