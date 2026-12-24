#!/usr/bin/env python3
"""Stand-in for g16: reads the input from stdin, writes a short output and the .chk. A name in FAKE_G16_FAIL stops
without a normal termination."""
import os
import re
import sys

t = sys.stdin.read()
chk = re.search(r"(?im)^%chk=(\S+)", t).group(1)
old = re.search(r"(?im)^%oldchk=(\S+)", t)
stem = chk[:-4]
open("order.txt", "a").write(stem + "\n")
open(f"seen_{stem}.txt", "w").write(t)
print(" Entering Gaussian System, Link 0=g16")
if old and not os.path.exists(old.group(1)):
    print(" Error termination via Lnk1e in /g16/l101.exe")
    sys.exit(1)
xyz = re.findall(r"(?m)^\s*([A-Z][a-z]?)\s+(-?[\d.]+)\s+(-?[\d.]+)\s+(-?[\d.]+)\s*$", t)
Z = {"H": 1, "O": 8}
if xyz:
    print("                         Standard orientation:\n -----\n Center     Atomic      Atomic\n Number     Number       Type\n -----")
    for i, (s, x, y, z) in enumerate(xyz, 1):
        print(f"{i:7d}{Z[s]:11d}{0:12d}    {float(x):12.6f}{float(y):12.6f}{float(z):12.6f}")
    print(" -----")
if stem in os.environ.get("FAKE_G16_FAIL", "").split(","):
    print(" Convergence failure -- run terminated.\n Error termination via Lnk1e in /g16/l502.exe")
    sys.exit(1)
open(chk, "w").write("chk")
print(" Normal termination of Gaussian 16 at Wed Dec 23 2026.")
