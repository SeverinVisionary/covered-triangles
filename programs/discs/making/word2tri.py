#!/usr/bin/env python3
"""word2tri.py typesfile line [line ...]     writes the types as cyclic neighbour lists (the format read by the exact_ programs), one per line, vertices 0 1 2 = A B C"""

import os, sys

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
from certificates_a import faces

T = [l.split()[0] for l in open(sys.argv[1])]
for i in map(int, sys.argv[2:]):
    F, N = faces(T[i])
    F = [frozenset(f) for f in F] + [frozenset((0, 1, 2))]
    rot = []
    ori = {}
    st = [(0, 1, 2)]  # orient all faces from one
    while st:
        a, b, c = st.pop()
        f = frozenset((a, b, c))
        if f in ori:
            continue
        ori[f] = (a, b, c)
        for x, y, z in ((a, b, c), (b, c, a), (c, a, b)):
            g = next(g for g in F if x in g and y in g and g != f)
            (w,) = g - {x, y}
            st.append((y, x, w))
    nx = {}
    for a, b, c in ori.values():
        for x, y, z in ((a, b, c), (b, c, a), (c, a, b)):
            assert (x, y) not in nx
            nx[x, y] = z
    for v in range(N):
        s = min(y for x, y in nx if x == v)
        l = [s]
        while nx[v, l[-1]] != s:
            l.append(nx[v, l[-1]])
        rot.append("".join(chr(97 + x) for x in l))
    print(",".join(rot) + ",")
