#!/usr/bin/env python3
"""covering_a.py upfile rhi [n]      with n: there must be exactly n discs
The discs with the centres in upfile (fractions, basis e1, e2) and radius rhi cover T. Exact, and without types: for each
centre its Voronoi cell in T is cut out; the largest distance from the centre is reached at a corner of the cell, and the
cells cover T. Prints the largest distance found."""

import sys, json
from fractions import Fraction as Fr

C = [tuple(map(Fr, p)) for p in json.load(open(sys.argv[1]))["c"].values()]
rhi = Fr(sys.argv[2])
C = [
    tuple(Fr(round(x * 10**45), 10**45) for x in p) for p in C
]  # shorter numbers; the discs checked are those with these centres
sq = lambda a, b: (a[0] - b[0]) ** 2 + (a[0] - b[0]) * (a[1] - b[1]) + (a[1] - b[1]) ** 2
big = Fr(0)
for i, c in enumerate(C):
    P = [(Fr(0), Fr(0)), (Fr(1), Fr(0)), (Fr(0), Fr(1))]
    for j, d in enumerate(C):
        if j == i or not P:
            continue
        s = [sq(p, c) - sq(p, d) for p in P]
        Q = []  # affine in p; the cell is s <= 0
        for k, p in enumerate(P):
            m = (k + 1) % len(P)
            q = P[m]
            if s[k] <= 0:
                Q.append(p)
            if s[k] * s[m] < 0:
                t = s[k] / (s[k] - s[m])
                Q.append((p[0] + t * (q[0] - p[0]), p[1] + t * (q[1] - p[1])))
        P = Q
    big = max([big] + [sq(p, c) for p in P])
ok = big <= rhi * rhi and (len(sys.argv) < 4 or len(C) == int(sys.argv[3]))
print(
    "covering_a: %d discs, largest distance %.15f" % (len(C), float(big) ** 0.5),
    "VERIFIED: r_%d <= %s" % (len(C), rhi) if ok else "NOT PROVED",
)
sys.exit(not ok)
