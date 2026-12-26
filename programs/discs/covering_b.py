#!/usr/bin/env python3
"""Upper end, strictly: the discs with the stored centres and a radius SMALLER than r+ cover T.  Exact fractions, no types.
usage: covering_b.py upfile boundsfile [n]       (nN_up.json, nN_bounds.txt in certificates/; basis e1, e2, |x|^2 = u^2 + uv + v^2)

Let m(x) be the least of the squared distances from x to the centres, and M the greatest value of m on T.  The discs
with radius sqrt(M) cover T.  M is taken at one of finitely many points.  Let x be a point where m is greatest, S the set of
nearest centres.
 - x inside T: S contains three centres that are not on a line, so x is the centre of their circle.  Otherwise, since the
   points of S lie on a circle about x, S has one or two points.  Then there is a direction v, not 0, with v.(x - c) >= 0 for
   all c in S (for two centres: a normal to their join, with the right sign), and a small step along v makes |x - c|^2 grow
   by at least |v|^2 for all c in S, against the choice of x.
 - x inside a side: S contains two centres whose distances from the points of the side line are not all equal; so x is the
   crossing of their bisector with that line.  Otherwise all of S have the same distance along the whole line, and that
   squared distance is strictly convex along the line, so a small step one way makes it grow.
 - else x is a corner of T.
So M is the greatest value of m over: corners, crossings of a bisector with a side, centres of circles through three
centres, as far as they lie in T.  Printed: M < (r+)^2, and how far below r+ the square root of M is.
Controls: with r- in place of r+ the test must fail (r_n > r- is proved by the certificates); with one centre moved too.
"""

import sys, json
from fractions import Fraction as Fr
from itertools import combinations
from math import isqrt


def sq(a, b):
    u, v = a[0] - b[0], a[1] - b[1]
    return u * u + u * v + v * v


def greatest(C):
    inT = lambda p: p[0] >= 0 and p[1] >= 0 and p[0] + p[1] <= 1
    corners = [(Fr(0), Fr(0)), (Fr(1), Fr(0)), (Fr(0), Fr(1))]
    # |x-c|^2 = |x-d|^2  <=>  a.x = b, with a = (2du + dv, du + 2dv), (du, dv) = d - c, b = |d|^2 - |c|^2
    n2 = lambda p: p[0] * p[0] + p[0] * p[1] + p[1] * p[1]
    L = {}
    for i, j in combinations(range(len(C)), 2):
        du, dv = C[j][0] - C[i][0], C[j][1] - C[i][1]
        assert du or dv, "two equal centres"
        L[i, j] = (2 * du + dv, du + 2 * dv, n2(C[j]) - n2(C[i]))
    pts = list(corners)
    for a, b, c in L.values():
        for p, q in combinations(corners, 2):
            s = a * p[0] + b * p[1] - c
            t = a * q[0] + b * q[1] - c
            if s != t:
                k = s / (s - t)
                if 0 <= k <= 1:
                    pts.append((p[0] + k * (q[0] - p[0]), p[1] + k * (q[1] - p[1])))
    for i, j, k in combinations(range(len(C)), 3):
        a, b, c = L[i, j]
        d, e, f = L[i, k]
        D = a * e - b * d
        if D:
            x = ((c * e - b * f) / D, (a * f - c * d) / D)
            if inT(x):
                pts.append(x)
    return max(min(sq(x, c) for c in C) for x in pts), len(pts)


def main():
    J = json.load(open(sys.argv[1]))
    C = [tuple(map(Fr, p)) for p in J["c"].values()]
    C = [
        tuple(Fr(round(x * 10**50), 10**50) for x in p) for p in C
    ]  # shorter numbers; the discs are those with THESE centres
    B = dict(l.split()[:2] for l in open(sys.argv[2]) if l.split())
    lo, hi = Fr(B["rlo"]), Fr(B["rhi"])
    assert hi - lo == Fr(1, 10**40)
    M, k = greatest(C)
    ok = M < hi * hi and (len(sys.argv) < 4 or len(C) == int(sys.argv[3]))
    root = isqrt(int(M * 10**120)) + 1  # upper bound of 10^60 sqrt(M)
    gap = hi * 10**60 - root
    print(
        "%d discs, %d points tested: %s"
        % (
            len(C),
            k,
            (
                "r_%d < r+ strictly: radius r+ - %.2e is enough" % (len(C), int(gap) / 10**60)
                if ok and gap > 0
                else "NOT PROVED"
            ),
        )
    )
    low = M < lo * lo
    D = list(C)
    D[0] = (D[0][0] + Fr(1, 10**20), D[0][1])
    worst = greatest(D)[0] < hi * hi
    print(
        "controls: r- in place of r+: %s; first centre moved by 10^-20: %s"
        % ("NOT CAUGHT" if low else "fails, as it must", "still covers" if worst else "fails")
    )
    sys.exit(not ok or low)


main()
