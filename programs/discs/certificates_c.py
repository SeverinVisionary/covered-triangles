#!/usr/bin/env python3
"""certificates_c.py typesfile certfile r0 [every]
Third checker of the certificates of Lemma 9, written afresh from the statement of the lemma; numbers of any length,
exact fractions. It is slower than the other two and is needed for the certificate of the last type, whose numbers are
too long for certificates_b.cpp. every: check only every k-th line. Prints which types have no line."""

import sys, gzip
from fractions import Fraction as Fr
from math import isqrt


def op(p):
    return gzip.open(p, "rt") if p.endswith(".gz") else open(p)


def faces_from_word(word):
    cnt = {}

    def use(x, y):
        k = (min(x, y), max(x, y))
        cnt[k] = cnt.get(k, 0) + 1
        assert cnt[k] <= 2

    for e in ((0, 1), (0, 2), (1, 2)):
        use(*e)
    q = [(0, 1), (0, 2), (1, 2)]
    F = []
    pos = 0
    top = 3
    h = 0
    while h < len(q):
        x, y = q[h]
        h += 1
        if cnt[(min(x, y), max(x, y))] == 2:
            continue
        z = ord(word[pos]) - 97
        pos += 1
        assert 0 <= z <= top and z not in (x, y)
        top = max(top, z + 1)
        F.append((x, y, z))
        use(x, y)
        use(x, z)
        use(y, z)
        q += [(x, z), (y, z)]
    assert pos == len(word) and all(v == 2 for v in cnt.values())
    assert len(set(map(frozenset, F))) == len(F) and frozenset((0, 1, 2)) not in set(map(frozenset, F))
    assert len(cnt) == 3 * top - 6 and len(F) == 2 * top - 5  # Euler: a sphere
    return F, top


def certificate_ok(faces, abc, entries, r0):
    """entries: (face, disc, p, q), force p*e1 + q*e2, e1 = (1,0), e2 = (1/2, sqrt3/2).
    Sides: abc[0] is the line P0P1, abc[1] the line P0P2, abc[2] the line P1P2.
    True if the forces prove val > r0 by weak duality, written out afresh:
      sum over rods y.(w_f - c_i) <= r * sum |y|;  the c_i cancel if the forces at each disc add to 0;
      a face with three discs must have total force 0; a face on one side a total force orthogonal to it;
      what is left is  sum_f Y_f . b_f  with b_f a point of the side line, or the corner."""
    A, B, C = abc
    at_disc = {}
    at_face = {}
    used = set()
    den = 0
    for f, i, p, q in entries:
        if f not in faces or i not in f or i in abc or (f, i) in used:
            return False
        used.add((f, i))
        d = at_disc.setdefault(i, [0, 0])
        d[0] += p
        d[1] += q
        d = at_face.setdefault(f, [0, 0])
        d[0] += p
        d[1] += q
        s = p * p + p * q + q * q  # |y|^2 = (p + q/2)^2 + 3 q^2 / 4
        h = isqrt(s)
        den += h if h * h == s else h + 1  # an integer >= |y|
    if any(d != [0, 0] for d in at_disc.values()):
        return False
    num = Fr(0)  # sum of Y_f . b_f
    for f, (p, q) in at_face.items():
        sides = [X for X in abc if X in f]
        # Y = (p + q/2, q*sqrt3/2).  Dot products with rational combinations of e1, e2:
        dot = lambda u, v: Fr(2 * p + q, 2) * u + Fr(p + 2 * q, 2) * v  # Y.(u e1 + v e2)
        if len(sides) == 0:
            if p or q:
                return False
        elif len(sides) == 1:
            X = sides[0]
            direction = {A: (1, 0), B: (0, 1), C: (-1, 1)}[X]
            if dot(*direction) != 0:
                return False
            point = {A: (0, 0), B: (0, 0), C: (1, 0)}[X]
            num += dot(*point)
        else:
            corner = {frozenset((A, B)): (0, 0), frozenset((A, C)): (1, 0), frozenset((B, C)): (0, 1)}[
                frozenset(sides)
            ]
            num += dot(*corner)
    return num > r0 * den


def main():
    T = [l.split()[0] for l in op(sys.argv[1])]
    r0 = Fr(sys.argv[3])
    every = int(sys.argv[4]) if len(sys.argv) > 4 else 1
    seen = set()
    checked = ok = lines = 0
    for ln, line in enumerate(op(sys.argv[2])):
        z = line.split()
        if not z:
            continue
        lines += 1
        t = int(z[0])
        assert t not in seen, "type twice"
        seen.add(t)
        if ln % every:
            continue
        checked += 1
        F, top = faces_from_word(T[t])
        y = list(map(int, z[1:]))
        ent = []
        k = 0
        rods = [(frozenset(f), i) for f in F for i in f if i >= 3]
        if len(y) != 2 * len(rods):
            continue  # wrong length: not valid
        for f, i in rods:
            ent.append((f, i, y[k], y[k + 1]))
            k += 2
        if certificate_ok(set(map(frozenset, F)), (0, 1, 2), ent, r0):
            ok += 1
    missing = [t for t in range(len(T)) if t not in seen]
    print(
        "certificates_c: %d types in the list, %d certificate lines, %d checked, %d valid for r > %.10f...; types without a line: %d %s"
        % (len(T), lines, checked, ok, float(r0), len(missing), missing[:3])
    )
    sys.exit(ok != checked or checked == 0)


main()
