#!/usr/bin/env python3
"""exact_a.py typefile optimumfile [listfile listline]
The exact last step, first program (fractions only): the system of Lemma 12 for the last type has a solution near the
printed decimals.
System: |w_f - c_i|^2 = R for the rods with force; balance of m (w_f - c_i) at each disc, free point and along each side;
sum m = 1.
Contraction test: Y an approximate inverse of the Jacobian J(x0). On the box |x - x0| <= d the entries of J are affine in
x. If |Y F(x0)| + ||I - Y J(box)|| d < d there is exactly one zero in the box.
Then: all m > 0, the points without force can be placed strictly inside (or satisfy the conditions of Lemma 13), the
rods with force join every disc but the declared loose one to a corner of T, and the centres are different points.
By Lemma 12 the value of the type is exactly sqrt(R), and its optimal centres are unique (the loose one excepted).
With listfile and listline: the type must be that line of the list of types.
"""

import sys, json
from fractions import Fraction as Fr


def word_faces(w):
    """inner faces of the type written as a word (section 2.3 of the complete proof): edges wait in a queue, and each letter is
    the third vertex of the next edge that has only one face so far; the outer face 0 1 2 counts for the first three edges"""
    done, todo, out, it = {}, [(0, 1), (0, 2), (1, 2)], set(), iter(w)
    for e in todo:
        done[e] = 1
    while todo:
        u, v = todo.pop(0)
        if done[min(u, v), max(u, v)] > 1:
            continue
        x = ord(next(it)) - 97
        assert x not in (u, v)
        f = tuple(sorted((u, v, x)))
        assert f not in out
        out.add(f)
        for e in ((f[0], f[1]), (f[0], f[2]), (f[1], f[2])):
            done[e] = done.get(e, 0) + 1
            assert done[e] <= 2
        todo += [(u, x), (v, x)]
    assert next(it, None) is None and all(k == 2 for k in done.values())
    return out


def main(tf, of, listfile=None, listline=None):
    J = json.load(open(of))[0]
    tri = open(tf).read().split("\n")[J["type"]]
    nb = [[ord(c) - 97 for c in p] for p in tri.strip(",").split(",")]
    A, B, C = J["abc"]
    X = {tuple(a): Fr(v) for a, v in J["vars"]}
    inner = sorted(
        {tuple(sorted((u, l[k - 1], l[k]))) for u, l in enumerate(nb) for k in range(len(l))}
        - {tuple(sorted((A, B, C)))}
    )
    assert len(inner) == 2 * len(nb) - 5
    if listfile:
        assert {A, B, C} == {0, 1, 2}
        assert word_faces(open(listfile).read().split("\n")[int(listline)].split()[0]) == set(inner), "not the type in the list"
        print("the type is line %s of the list" % listline)
    slack = {tuple(sorted(f)): p for f, p in J["slack_points"]}
    derived = {tuple(sorted(f)): (i, j) for f, i, j in J["derived"]}
    loose = {i: [Fr(round(t * 10**9), 10**9) for t in p] for i, p in J["loose_discs"]}
    free = set(slack) | set(derived)
    base = {(A, B): (0, 0), (A, C): (1, 0), (B, C): (0, 1)}
    base = {tuple(sorted(k)): v for k, v in base.items()}
    side = {A: ((0, 0), (1, 0)), B: ((0, 0), (0, 1)), C: ((1, 0), (-1, 1))}
    T = {A, B, C}
    pts = {}
    for f in inner:
        s = tuple(x for x in f if x in T)
        pts[f] = (
            (base[s], ())
            if len(s) == 2
            else (side[s[0]][0], (side[s[0]][1],)) if len(s) == 1 else ((0, 0), ((1, 0), (0, 1)))
        )
    discs = [x for x in range(len(nb)) if x not in T and x not in loose]
    rods = [(f, i) for f in inner if f not in free for i in f if i not in T]
    # decimals of the optimum file are used only as a start: recover the points from the centres by name
    faces_in_file = J["face_order"]
    old = {tuple(sorted(f)): k for k, f in enumerate(faces_in_file)}
    rk = {}
    k = 0
    for f in faces_in_file:
        for i in f:
            if i not in T:
                rk[tuple(sorted(f)), i] = k
                k += 1
    var = (
        [("c", i, j) for i in discs for j in (0, 1)]
        + [("w", f, j) for f in inner if f not in free for j in range(len(pts[f][1]))]
        + [("m",) + r for r in rods]
        + [("R",)]
    )
    ix = {v: a for a, v in enumerate(var)}
    n = len(var)
    x0 = [
        X[v] if v[0] in "cR" else X["w", old[v[1]], v[2]] if v[0] == "w" else X["m", rk[v[1], v[2]]]
        for v in var
    ]
    ip = lambda a, b: (
        a[0] * b[0] + a[1] * b[1] + Fr(a[0] * b[1] + a[1] * b[0], 2)
        if not isinstance(a[0], Fr)
        and not isinstance(b[0], Fr)
        and not isinstance(a[1], Fr)
        and not isinstance(b[1], Fr)
        else a[0] * b[0] + a[1] * b[1] + (a[0] * b[1] + a[1] * b[0]) / 2
    )

    def system(x):
        """F(x), J(x) and D: |J(x') - J(x)| <= D * max|x' - x| entrywise (J is affine in x)"""
        G = [Fr(0)] * n
        Jm = [{} for _ in range(n)]
        D = [{} for _ in range(n)]
        row = {u: len(rods) + a for a, u in enumerate(v for v in var if v[0] in "cw")}
        last = n - 1
        add = lambda M, a, b, v: M[a].__setitem__(b, M[a].get(b, 0) + v)
        for k, (f, i) in enumerate(rods):
            b, dirs = pts[f]
            mv = {("c", i, 0): (-1, 0), ("c", i, 1): (0, -1)}
            mv.update({("w", f, j): e for j, e in enumerate(dirs)})
            v = [Fr(b[0]), Fr(b[1])]
            m = x[ix["m", f, i]]
            for u, e in mv.items():
                v[0] += x[ix[u]] * e[0]
                v[1] += x[ix[u]] * e[1]
            G[k] = ip(v, v) - x[ix["R",]]
            add(Jm, k, ix["R",], Fr(-1))
            for u, e in mv.items():
                spread = sum(abs(ip(e, e2)) for e2 in mv.values())
                ve = ip(v, e)
                add(Jm, k, ix[u], 2 * ve)
                add(D, k, ix[u], 2 * spread)
                r = row[u]
                G[r] += m * ve
                add(Jm, r, ix["m", f, i], ve)
                add(D, r, ix["m", f, i], spread)
                for u2, e2 in mv.items():
                    add(Jm, r, ix[u2], m * ip(e, e2))
                    add(D, r, ix[u2], abs(ip(e, e2)))
        G[last] = sum(x[ix["m", f, i]] for f, i in rods) - 1
        for f, i in rods:
            add(Jm, last, ix["m", f, i], Fr(1))
        return G, Jm, D

    G, Jm, D = system(x0)
    M = [
        [float(Jm[a].get(b, 0)) for b in range(n)] + [float(a == b) for b in range(n)] for a in range(n)
    ]  # float inverse, then taken as exact numbers
    for c in range(n):
        p = max(range(c, n), key=lambda r: abs(M[r][c]))
        M[c], M[p] = M[p], M[c]
        q = M[c][c]
        M[c] = [t / q for t in M[c]]
        for r in range(n):
            if r != c and M[r][c]:
                q = M[r][c]
                M[r] = [s - q * t for s, t in zip(M[r], M[c])]
    S = 2**40
    Y = [[round(M[a][n + b] * S) for b in range(n)] for a in range(n)]
    d = Fr(1, 10**30)
    worst = Fr(0)
    big = 10**70
    Ji = [{b: round(v * big) for b, v in r.items()} for r in Jm]
    err = Fr(1, 10**69)  # rounding of J to 70 decimals, error included below
    for a in range(n):
        ya = Y[a]
        row = [0] * n
        dr = Fr(0)
        for b in range(n):
            if ya[b]:
                for c, v in Ji[b].items():
                    row[c] += ya[b] * v
                dr += abs(ya[b]) * (sum(D[b].values()) * d + err * len(Jm[b]))
        norm = (Fr(sum(abs(row[c] - (S * big if c == a else 0)) for c in range(n)), big) + dr) / S
        yf = abs(sum(ya[b] * G[b] for b in range(n))) / S
        assert norm < 1 and yf + norm * d < d
        worst = max(worst, norm)
    print(
        "system of %d equations: contraction factor <= %.2e, one zero within 1e-30 of the decimals"
        % (n, float(worst))
    )
    lo = min(x0[ix["m", f, i]] for f, i in rods) - d
    assert lo > 0
    R = x0[ix["R",]]
    for f, p in slack.items():  # exact point with margin
        u, v = (Fr(round(t * 10**9), 10**9) for t in p)
        assert len(pts[f][1]) == 2 and f not in derived
        for i in f:
            ci = loose.get(i) or (x0[ix["c", i, 0]], x0[ix["c", i, 1]])
            a = (u - ci[0], v - ci[1])
            s = ip(a, a)
            assert s < 1 and R < 1 and 10 * d < Fr(1, 10**7)  # so s and R change by less than 10 d when the unknowns move by at most d
            assert s < R - Fr(1, 10**6)
    load = {}
    for f, i in rods:
        load.setdefault(i, set()).add(f)
    for f, (
        i,
        j,
    ) in (
        derived.items()
    ):  # Lemma 13: w_f = c_i - c_j is on the side of f and at distance sqrt(R) from c_i and c_j
        s = set(f) & T
        assert set(f) == {i, j} | s and len(s) == 1 and s < {A, B} and len(load[i]) == 2 == len(load[j])
        g = load[i] & load[j]
        assert len(g) == 1
        (p0,), (h,) = load[j] - g, load[i] - g
        assert set(p0) == {A, B, j} and set(h) & T == s
    seen = {f for f in inner if len(set(f) & T) == 2 and f not in free}
    for _ in range(n):
        for f, i in rods:
            if f in seen or i in seen:
                seen |= {f, i}
    assert all(i in seen for i in discs)
    centres = [(x0[ix["c", i, 0]], x0[ix["c", i, 1]]) for i in discs]
    apart = min(max(abs(p[0] - q[0]), abs(p[1] - q[1])) for k, p in enumerate(centres) for q in centres[:k])
    assert apart > Fr(1, 100)  # the centres are different points
    print(
        "least multiplier > %.6f; %d rods with force, %d points without force have room, %d are exact contacts (Lemma 13); every disc is joined to a corner, except loose discs: %s"
        % (float(lo), len(rods), len(slack), len(derived), sorted(loose))
    )
    print(
        "VERIFIED: val of the surviving type is exactly sqrt(R), R in",
        float(R),
        "+- 1e-30; the optimal centres are unique (loose discs excepted)",
    )


try:
    main(*sys.argv[1:5])
except AssertionError:
    import traceback

    traceback.print_exc()
    print("NOT PROVED")
    sys.exit(1)
