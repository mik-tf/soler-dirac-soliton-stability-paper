#!/usr/bin/env python3
"""Audit of the printed bounds with exact rational arithmetic.

Usage: python3 print_audit.py <build dir>
1. Compiles soler_cert.c with a small driver, prints random doubles with its
   function dec() under upward rounding, and compares with exact fractions.
2. Checks that each interval printed in the paper contains the one in results/.
"""
import os
import random
import re
import subprocess
import sys
from fractions import Fraction as Q

here = os.path.dirname(os.path.abspath(__file__))
root, out = os.path.dirname(here), sys.argv[1]
flags = "-std=c99 -fno-fast-math -ffp-contract=off -frounding-math -mno-fma -fno-builtin".split()
driver = """#define main cert_main
#include "%s/soler_cert.c"
#undef main
#include <fenv.h>
int main(void){ double x; fesetround(FE_UPWARD); while(scanf("%%la",&x)==1)
  for(int p=1;p<=17;p++) printf("%%a %%d %%s %%s\\n",x,p,dec(x,p,0,'e'),dec(x,p,1,'e')); }
""" % here
random.seed(20261225)
xs = [random.choice((-1, 1)) * random.uniform(1, 10) * 10.0**random.randint(-15, 15) for _ in range(2000)]
xs += [9.9999999999999982, -9.9999999999999982, 0.1, 1.0, -1.0, 0.5, 1e22, 1 - 2**-53]
bad = n = 0
for level in ("-O0", "-O2"):
    exe = os.path.join(out, "print" + level)
    subprocess.run(["gcc", *flags, level, "-x", "c", "-", "-o", exe, "-lm"],
                   input=driver, text=True, check=True, env={**os.environ, "TMPDIR": out})
    r = subprocess.run([exe], input="\n".join(x.hex() for x in xs), text=True, capture_output=True, check=True).stdout
    for line in r.splitlines():
        h, p, lo, hi = line.split()
        x, lo, hi = Q(float.fromhex(h)), Q(lo), Q(hi)
        n += 1
        unit = Q(10)**(len(str(int(abs(x)))) - int(p)) if abs(x) >= 1 else None
        bad += not (lo <= x <= hi and (unit is None or hi - lo <= unit))
print(f"dec: {n} pairs of printed bounds, {bad} not outward")

paper = open(f"{root}/paper.md").read() + open(f"{root}/intro/intro.md").read()
prof = open(f"{root}/results/profile.txt").read()
for name, pat in (("eps_c", r"0\.0330\d*"), ("omega_c", r"0\.9358\d*")):
    a, b = map(Q, re.search(name + r" in \[(\S+), (\S+)\]", prof).groups())
    got = re.findall(r"(" + pat + r")(?:,|<|\\|\s)[^\n]{0,40}?(0\.\d+)", paper)
    assert got, name
    k = sum(not (Q(u) <= a and b <= Q(v)) for u, v in got)
    bad += k
    print(f"{name}: {len(got)} printed intervals {sorted(set(got))}, {k} do not contain the certified one")
top = max(Q(s) for s in re.findall(r"sup (\S+)", prof))
said = Q(re.search(r"Largest upper bound of.*?\| ([\d.]+) \(first cell\)", paper).group(1))
bad += said < top
print(f"sup: printed {float(said)}, largest transcript bound {float(top)}")
print("PRINT AUDIT OK" if not bad else "PRINT AUDIT FAILED")
sys.exit(bad != 0)
