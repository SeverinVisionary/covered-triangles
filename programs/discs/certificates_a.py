#!/usr/bin/env python3
"""certificates_a.py n r0 typesfile certfile [lowfile rlo]
First checker of the certificates of Lemma 9. Standard library, integers only; shares no code with make_certificates.cpp.
typesfile: "word orbit" per line, from lists_a or lists_b. Each type must have a certificate in certfile (val > r0) or in
lowfile (val > rlo), and exactly one line in the two files together.
Certificate line: line number of the type, then integer forces (basis e1, e2) for all rods: faces in the order of the
word, in a face the discs in the order x, y, z. Files may be .gz. Uses all cores."""

import sys, gzip, hashlib, time
from fractions import Fraction as Fr
from math import isqrt
from multiprocessing import Pool

op = lambda p: gzip.open(p, "rt") if p.endswith(".gz") else open(p)


def faces(word):
    """the inner faces, by replaying the walk; asserts that the result is a closed surface on the vertices 0..N-1 with one more face 012"""
    cnt = {}
    F = []
    q = [(0, 1), (0, 2), (1, 2)]
    it = iter(word)
    top = 3

    def use(x, y):
        k = (x, y) if x < y else (y, x)
        cnt[k] = cnt.get(k, 0) + 1
        assert cnt[k] <= 2

    for e in q:
        use(*e)
    for x, y in q:
        if cnt[(x, y) if x < y else (y, x)] == 2:
            continue
        z = ord(next(it)) - 97
        assert 0 <= z <= top and z != x and z != y
        top = max(top, z + 1)
        F.append((x, y, z))
        use(x, y)
        use(x, z)
        use(y, z)
        q += [(x, z), (y, z)]
    assert (
        next(it, None) is None
        and all(v == 2 for v in cnt.values())
        and len(cnt) == 3 * (top - 2)
        and len({frozenset(f) for f in F} | {frozenset((0, 1, 2))}) == len(F) + 1
    )
    return F, top


def check(word, y, n, p, q):
    """True if the forces y prove val > p/q"""
    F, top = faces(word)
    assert top == n + 3 and len(F) == 2 * n + 1
    k = 0
    den = num = 0
    da = [0] * (n + 3)
    db = [0] * (n + 3)
    for f in F:
        s = 0
        a = b = 0
        for x in f:
            if x < 3:
                s += 1 << x
                continue
            u = y[k]
            v = y[k + 1]
            k += 2
            a += u
            b += v
            da[x] += u
            db[x] += v
            t = u * u + u * v + v * v
            if t:
                den += isqrt(t - 1) + 1
        # sides 0: v=0, 1: u=0, 2: u+v=1; s = sum of 2^side; the point b_f is P0 = 0, P1 = (1,0) or P2 = (0,1)
        if s == 0:
            if a or b:
                return False
        elif s == 1:
            if 2 * a + b:
                return False
        elif s == 2:
            if a + 2 * b:
                return False
        elif s == 4:
            if a != b:
                return False
            num += 2 * a + b
        elif s == 5:
            num += 2 * a + b
        elif s == 6:
            num += a + 2 * b
        else:
            assert s == 3
    return k == len(y) and not any(da) and not any(db) and num * q > 2 * p * den


def job(a):
    n, p, q, L = a
    return [i for i, w, c in L if not check(w, [int(t) if t else 0 for t in c], n, p, q)]


def batches(T, path, n, r, seen, h):
    B = []
    for l in op(path):
        h.update(l.encode())
        z = l.rstrip("\n").split(" ")
        i = int(z[0])
        assert not seen[i], "type %d twice" % i
        seen[i] = 1
        B.append((i, T[i], z[1:]))
        if len(B) == 2000:
            yield n, r.numerator, r.denominator, B
            B = []
    if B:
        yield n, r.numerator, r.denominator, B


if __name__ == "__main__":
    t0 = time.time()
    n = int(sys.argv[1])
    r0 = Fr(sys.argv[2])
    text = op(sys.argv[3]).read()
    T = [l.split()[0] for l in text.splitlines()]
    assert all(a < b for a, b in zip(T, T[1:])), "types not sorted or twice"
    seen = bytearray(len(T))
    h = hashlib.sha256()
    bad = []
    low = 0
    with Pool() as P:
        for r in P.imap(job, batches(T, sys.argv[4], n, r0, seen, h)):
            bad += r
        hi = sum(seen)
        rlo = r0
        if len(sys.argv) > 5:
            rlo = min(r0, Fr(sys.argv[6]))
            for r in P.imap(job, batches(T, sys.argv[5], n, rlo, seen, h)):
                bad += r
            low = sum(seen) - hi
    miss = seen.count(0)
    print(
        "certificates_a n %d types %d sha256 %s | certificates for r0 %d, for rlo %d, sha256 %s | wrong %d, missing %d"
        % (
            n,
            len(T),
            hashlib.sha256(text.encode()).hexdigest()[:16],
            hi,
            low,
            h.hexdigest()[:16],
            len(bad),
            miss,
        )
    )
    ok = not bad and not miss and low <= 1
    print(
        (
            (
                "VERIFIED (certificates_a): all types for %d discs have radius > %s" % (n, r0)
                + (" except %d with radius > %s" % (low, rlo) if low else "")
            )
            if ok
            else "NOT PROVED " + str(bad[:3]) + " " + str(seen.find(0))
        ),
        "| %.0f s" % (time.time() - t0),
    )
    sys.exit(not ok)
