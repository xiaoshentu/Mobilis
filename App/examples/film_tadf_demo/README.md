# 薄膜中 ΔE_ST 分布上的速率 (v2.12)

不需要量化结果的快速估计：

    Tools\MobilisCLI.bat tadf-ens "sigma:mean=0.15,gap=0.02,soc=0.5" --lam 0.1 --out demo

实验参考集与 k_RISC 校准：

    Tools\MobilisCLI.bat photo-bench --list
    Tools\MobilisCLI.bat photo-bench --calibrate --predict new_emitters.csv

new_emitters.csv 示例见同目录。
