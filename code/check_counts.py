#!/usr/bin/env python3
"""Assemble the statement of the theorem from the transcripts.

Usage: python3 check_counts.py <results dir>
Checks that the eps-cells are contiguous from 0 past 1/9, that every cell has
both contour counts, and that counts, charge signs and sign0 give one pattern.
"""
import re
import sys

d = sys.argv[1]
ev, prof, s0 = (open(f"{d}/{f}.txt").read() for f in ("evans", "profile", "sign0"))
cells = {}
for c, h, p, y, n in re.findall(r"cell eps (\S+) \+- (\S+)\s+(D[12])\((\S+)\): (\d+) zero", ev):
    cells.setdefault((float(c), float(h)), {})[p] = (float(y), int(n))
assert len(cells) == 34, "34 cells expected"
right, a, b = 0.0, [], []
for i, ((c, h), v) in enumerate(cells.items()):
    assert c - h == right, f"gap before cell {i}"  # dyadic numbers, printed exactly
    right = c + h
    (y, n), (kr, m) = v["D1"], v["D2"]
    # wide contour E >= 45/64 (needs k_R >= 11/16), narrow one E >= 1/4 (k_R >= 117/128)
    assert (y, kr >= 0.6875) == (0.703125, True) or (y, kr >= 0.9140625) == (0.25, True), f"contours of cell {i}"
    assert m in (0, 1), f"window count of cell {i}"
    a.append(n)
    b.append((y, n))
assert right > 1/9, "cells stop before 1/9"
assert a == [2]*14 + [1]*20, "counts on the first contour"
assert all(y == 0.703125 for y, _ in b[:14]) and b[14][0] == 0.25, "hand-over at cells 13/14"
signs = re.findall(r"H (<|>) 0", prof)
print(f"cells 34, contiguous, eps from 0 to {right:.10f} > 1/9")
print("first contour: 2 zeros of zeta (0 and one more) on cells 0-13, 1 (zeta=0) on cells 14-33")
print("window at the threshold: at most one zero on every cell")
assert signs.count("<") == 11 and signs.count(">") == 22, "charge signs"
assert "opposite signs" in s0, "sign0"
print("H < 0 on 11 cells, one zero in one cell, H > 0 on 22 cells")
for line in prof.splitlines():
    if "omega_c" in line or "eps_c" in line:
        print(line.strip())
print("COUNTS OK")
