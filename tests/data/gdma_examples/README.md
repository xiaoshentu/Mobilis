# GDMA reference examples

Formatted checkpoint files, GDMA input (`*.data`) and reference punch files (`*.punch.check`) from the examples of
GDMA 2.3.3 by A. J. Stone (https://gitlab.com/anthonyjs/gdma, GPL-3.0, the licence of Mobilis). tests/test_v157.py
compares `mobility_tool dma` with these punch files.

- C2H4: 6-31G(d) (Cartesian d), Switch 4, Limit 4, Limit 1 H, Radius H 0.35 Å
- CO: 6-31G(d), Switch 4, Limit 6 (punch files stop at rank 5)
- H2O: B3LYP/aug-cc-pVTZ (spherical d and f), Switch 4, Limit 4, Limit 1 H, Radius H 0.325 Å
- formamide: B3LYP/cc-pVTZ, Switch 4 and Switch 0 (second set of sites in the punch file)
