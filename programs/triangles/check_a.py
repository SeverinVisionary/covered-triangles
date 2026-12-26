#!/usr/bin/env python3
"""check_a.py TABLE [a/b] [n]   or   check_a.py covering [FILE]
First program (standard library, integers only): a sweep over the directions of the sides.
With a table: section 1 of the complete proof, no n open unit triangles contain all points of the table (Lemmas 2 to 5).
covering: the listed tiles cover the big triangle. Optional a/b and n replace the side and the number of tiles (tests)."""

import sys
from math import gcd
from itertools import permutations


def load(path):
    rows = [list(map(int, l.split())) for l in open(path)]
    n, F, a, b, m = rows[0]
    W = {}
    for i, j, k, w in rows[1:]:
        assert i + j + k == F and min(i, j, k) >= 0 and w > 0
        for x in set(permutations((i, j, k))):
            assert x[:2] not in W
            W[x[:2]] = w
    return n, F, a, b, m, W


def upper(n, F, a, b, m, W):
    assert F % m == 0 and a > m * b, "key points must be more than 1 apart"  # spacing a/(b m) > 1
    h = F // m
    keys = [(i * h, j * h) for i in range(m + 1) for j in range(m + 1 - i)]
    assert n >= len(keys)
    P = sorted(set(W) | set(keys))
    total = sum(W.values())
    dirs = set()  # directions of all differences, primitive, both signs
    for x in P:
        for y in P:
            p, q = x[0] - y[0], x[1] - y[1]
            if (p, q) != (0, 0):
                g = gcd(p, q)
                dirs.add((p // g, q // g))
    free = max(W.values())  # sets with one point
    per = {k: W.get(k, 0) for k in keys}
    used = 0
    for p, q in sorted(dirs):
        N = p * p + p * q + q * q
        K = 0
        while (K + 1) ** 2 * a * a < N * F * F * b * b:
            K += 1  # largest K with side K*s/(F*sqrt N) < 1
        if K < N:
            continue  # even two neighbours in this direction are 1 or more apart
        used += 1
        p2, q2 = -p - q, p  # turned by 120 degrees
        f = {x: (p * x[1] - q * x[0], p2 * x[1] - q2 * x[0]) for x in P}  # third function is -(f1+f2)
        A1s = sorted({u for u, v in f.values()})
        A2s = sorted({v for u, v in f.values()})
        for A1 in A1s:
            row = [(x, u, v) for x, (u, v) in f.items() if u >= A1 and u - A1 <= K]
            for A2 in A2s:
                top = A1 + A2 + K
                w = 0
                ks = []
                for x, u, v in row:
                    if v >= A2 and u + v <= top:
                        w += W.get(x, 0)
                        if x in per:
                            ks.append(x)
                assert len(ks) <= 1, "two key points in one open tile"
                if w > free:
                    free = w
                for x in ks:
                    if w > per[x]:
                        per[x] = w
    cap = sum(per.values()) + (n - len(keys)) * free
    print(
        f"A n={n} side {a}/{b} F={F}: {len(W)} weighted points, total {total}, {used} directions, key maxima {[per[k] for k in keys]}, any tile {free}, {n} tiles hold at most {cap} of {total}:",
        "NO COVERING" if cap < total else "proves nothing",
    )
    return cap < total


def covering(line):
    """grid step 1/q; tile x,y+ = {i>=x, j>=y, i+j<=x+y+q}; tile x,y- = {i<=x, j<=y, i+j>=x+y-q}.  Every grid cell must lie in one tile."""
    name, n, S, q, *t = line.split()
    n, S, q = int(n), int(S), int(q)
    T = []
    for z in t:
        x, y = map(int, z[:-1].split(","))
        T.append((x, y, z[-1]))
    assert len(T) == n

    def inside(i, j, z):
        x, y, d = z
        return (
            (i >= x and j >= y and i + j <= x + y + q)
            if d == "+"
            else (i <= x and j <= y and i + j >= x + y - q)
        )

    bad = 0
    cells = 0
    for i in range(S):
        for j in range(S - i):
            C = [((i, j), (i + 1, j), (i, j + 1))] + (
                [((i + 1, j), (i, j + 1), (i + 1, j + 1))] if i + j + 2 <= S else []
            )
            for c in C:
                cells += 1
                bad += not any(all(inside(*v, z) for v in c) for z in T)
    assert cells == S * S
    print(
        f"A covering {name}: side {S}/{q}, {n} unit tiles, {bad} of {cells} cells uncovered:",
        "COVERED" if bad == 0 else "NOT covered",
    )
    return bad == 0


if __name__ == "__main__":
    if sys.argv[1] == "covering":
        ok = all(
            [covering(l) for l in open(sys.argv[2] if len(sys.argv) > 2 else "coverings.txt") if l.strip()]
        )
    else:
        n, F, a, b, m, W = load(sys.argv[1])
        if len(sys.argv) > 2:
            a, b = map(int, sys.argv[2].split("/"))
        if len(sys.argv) > 3:
            n = int(sys.argv[3])
        ok = upper(n, F, a, b, m, W)
    sys.exit(0 if ok else 1)
