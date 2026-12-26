#!/usr/bin/env python3
"""finish.py trifile optimumfile lowfile upfile [k]    from the decimals of solve_survivor.py: a rational certificate for r - 10^-k and a rational realisation for r + 10^-k (untrusted)"""

import sys, json
from fractions import Fraction as Fr
import mpmath as mp
from gen import *

tri = open(sys.argv[1]).read().split("\n")
J = json.load(open(sys.argv[2]))[0]
k = int(sys.argv[5]) if len(sys.argv) > 5 else 40
mp.mp.dps = 80
faces, W, rods = setup(rot(tri[J["type"]]), tuple(J["abc"]))
X = {tuple(a): Fr(v) for a, v in J["vars"]}
c = {i: (X["c", i, 0], X["c", i, 1]) for _, i in rods if ("c", i, 0) in X}
c.update({i: tuple(map(Fr, p)) for i, p in J["loose_discs"]})
sl = {tuple(f): p for f, p in J["slack_points"]}
w = []
for f, (b, d) in enumerate(W):
    p = [Fr(b[0]), Fr(b[1])]
    dv = [q for q in J["derived"] if tuple(q[0]) == tuple(faces[f])]
    if dv:
        p = [c[dv[0][1]][0] - c[dv[0][2]][0], c[dv[0][1]][1] - c[dv[0][2]][1]]
        X_ = set(faces[f]) & set(J["abc"])
        p = [p[0], Fr(0)] if X_ == {J["abc"][0]} else [Fr(0), p[1]]
    elif tuple(faces[f]) in sl:
        q = [Fr(round(v * 10**9), 10**9) for v in sl[tuple(faces[f])]]
        if len(d) == 1:
            q = [q[0], 0] if not d[0][1] else [0, q[1]] if not d[0][0] else [1 - q[1], q[1]]
        p = q
    else:
        for j, e in enumerate(d):
            t = X["w", f, j]
            p[0] += t * e[0]
            p[1] += t * e[1]
    w.append(p)
Y = [(0, 0)] * len(rods)
for a, v in X.items():
    if a[0] == "m":
        f, i = rods[a[1]]
        Y[a[1]] = (v * (w[f][0] - c[i][0]), v * (w[f][1] - c[i][1]))
y = rationalise(faces, W, rods, Y, 10 ** (k + 12))
r = mp.sqrt(mp.mpf(J["R"]))
R = int(mp.floor(r * mp.mpf(10) ** k))
g = math.gcd(*y)
y = [v // g for v in y]
open(sys.argv[3], "w").write(
    " ".join(
        map(
            str,
            [J["type"], *J["abc"], len(rods)]
            + [v for q, (f, i) in enumerate(rods) for v in (*faces[f], i, y[2 * q], y[2 * q + 1])],
        )
    )
    + "\n"
)
json.dump(
    dict(
        type=J["type"],
        abc=J["abc"],
        c={str(i): list(map(str, p)) for i, p in c.items()},
        w=[[list(faces[f]), list(map(str, p))] for f, p in enumerate(w)],
    ),
    open(sys.argv[4], "w"),
)
print("rlo %d/%d" % (R, 10**k))
print("rhi %d/%d" % (R + 1, 10**k))
