#!/usr/bin/env python3
"""exact_b.py typefile line optimumfile boundsfile [listfile listline]
The exact last step, second program; shares no code with exact_a.py. Different in three ways: Cartesian coordinates with
an interval for sqrt(3) (exact_a.py avoids the root by a skew basis), interval arithmetic (mpmath.iv, 90 digits) instead of
fractions, and the Krawczyk operator
    K(X) = x0 - Y F(x0) + (I - Y J(X)) (X - x0)
on the box X = x0 +- 1e-30:  K(X) inside the interior of X  =>  exactly one zero of F in X.
System F (written afresh from Lemma 12): for each rod with force |w_f - c_i|^2 - R; the forces m (w_f - c_i) add to 0 at
each disc, at each face of three discs, and along the side at a face on a side; sum m - 1.
Then: all m > 0 on the box; every face left out of the system has a point strictly within sqrt(R) of its discs (or
satisfies the conditions of Lemma 13); the rods with force join every disc that is not declared loose to a corner face;
these discs have different centres;
and the interval for sqrt(R) meets [rlo, rhi] of the bounds file.
With listfile and listline: the type must be that line of the list of types."""

import sys, json, gzip
from fractions import Fraction as Fr
from mpmath import iv, mp, mpf, matrix

iv.dps = 90
mp.dps = 90
S3 = iv.sqrt(3)


def lo(x):
    return mpf(x.a)


def hi(x):
    return mpf(x.b)


def mag(x):  # an upper bound of |x| on the interval
    return max(abs(lo(x)), abs(hi(x)))


def cart(u, v):  # skew basis e1 = (1,0), e2 = (1/2, sqrt3/2)  ->  Cartesian
    return (u + v / 2, v * S3 / 2)


def faces_of_word(word):
    """inner faces of the type written as a word (section 2.3 of the complete proof); the vertices 0, 1, 2 are A, B, C"""
    known = {frozenset(e): 1 for e in ((0, 1), (0, 2), (1, 2))}  # number of faces found at each edge
    queue, faces, letters, k = [(0, 1), (0, 2), (1, 2)], [], [ord(c) - 97 for c in word], 0
    for x, y in queue:
        if known[frozenset((x, y))] == 2:
            continue
        z = letters[k]
        k += 1
        faces.append((x, y, z))
        for e in ((x, y), (x, z), (y, z)):
            known[frozenset(e)] = known.get(frozenset(e), 0) + 1
        queue += [(x, z), (y, z)]
    assert k == len(letters) and set(known.values()) == {2}
    return faces


def main():
    rotfile, line, optfile, boundsfile = sys.argv[1], int(sys.argv[2]), sys.argv[3], sys.argv[4]
    rot = [
        [ord(ch) - 97 for ch in part]
        for part in open(rotfile).read().split("\n")[line].strip().strip(",").split(",")
    ]
    N = len(rot)
    J = json.load(open(optfile))[0]
    A, B, C = J["abc"]
    T = {A, B, C}
    # faces from the rotation system (read afresh), checked to be a triangulation
    succ = {}
    for u, l in enumerate(rot):
        assert len(set(l)) == len(l) and u not in l
        for k, v in enumerate(l):
            succ[(u, v)] = l[(k + 1) % len(l)]
    for (u, v), w in succ.items():
        assert succ[(v, w)] == u and succ[(w, u)] == v
    assert sum(map(len, rot)) == 6 * N - 12
    faces = {frozenset((u, v, w)) for (u, v), w in succ.items()}
    assert frozenset(T) in faces and len(faces) == 2 * N - 4
    inner = sorted(faces - {frozenset(T)}, key=sorted)
    if len(sys.argv) > 6:  # the type must be the stated line of the list of types
        word = (
            (gzip.open if sys.argv[5].endswith(".gz") else open)(sys.argv[5], "rt")
            .read()
            .split("\n")[int(sys.argv[6])]
            .split()[0]
        )
        assert set(map(frozenset, faces_of_word(word))) == set(inner), "not the type in the list"
        print("the type is line %s of the list" % sys.argv[6])
    # what the file declares (hints, all checked below)
    slack = {frozenset(f): p for f, p in J["slack_points"]}
    derived = {frozenset(f): (i, j) for f, i, j in J["derived"]}
    loose = {i: p for i, p in J["loose_discs"]}
    free = set(slack) | set(derived)
    assert free <= set(inner) and not (set(slack) & set(derived))
    discs = [x for x in range(N) if x not in T and x not in loose]
    corner_pt = {frozenset((A, B)): (0, 0), frozenset((A, C)): (1, 0), frozenset((B, C)): (0, 1)}
    side_line = {
        A: ((0, 0), (1, 0)),
        B: ((0, 0), (0, 1)),
        C: ((1, 0), (-1, 1)),
    }  # base point, direction, skew basis
    forced = [f for f in inner if f not in free]
    rods = [(f, i) for f in forced for i in sorted(f) if i not in T]
    for f, i in rods:
        assert i not in loose, "a loose disc carries a rod of the system"
    # unknowns
    idx = {}

    def new(name):
        idx[name] = len(idx)

    for i in discs:
        new(("c", i, 0))
        new(("c", i, 1))
    kind = {}
    for f in forced:
        s = [x for x in f if x in T]
        if len(s) == 0:
            kind[f] = "free2"
            new(("w", f, 0))
            new(("w", f, 1))
        elif len(s) == 1:
            kind[f] = ("side", s[0])
            new(("w", f, 0))
        else:
            kind[f] = ("corner", frozenset(s))
    for r in rods:
        new(("m", r))
    new("R")
    n = len(idx)
    # start values from the file (their names: face number in face_order, rod number over all faces of face_order)
    X0 = {(tuple(a) if len(a) > 1 else a[0]) if a[0] != "R" else "R": v for a, v in J["vars"]}
    order = [frozenset(f) for f in J["face_order"]]
    rodno = {}
    k = 0
    for f in J["face_order"]:
        for i in f:
            if i not in T:
                rodno[(frozenset(f), i)] = k
                k += 1

    def start(name):
        if name == "R":
            return X0["R"]
        if name[0] == "c":
            return X0[("c", name[1], name[2])]
        if name[0] == "w":
            return X0[("w", order.index(name[1]), name[2])]
        return X0[("m", rodno[name[1]])]

    # I work in Cartesian coordinates: convert the start values of c and of free points; side parameters stay
    x0 = [None] * n
    for i in discs:
        u, v = mpf(start(("c", i, 0))), mpf(start(("c", i, 1)))
        x0[idx[("c", i, 0)]] = u + v / 2
        x0[idx[("c", i, 1)]] = v * mp.sqrt(3) / 2
    for f in forced:
        if kind[f] == "free2":
            u, v = mpf(start(("w", f, 0))), mpf(start(("w", f, 1)))
            x0[idx[("w", f, 0)]] = u + v / 2
            x0[idx[("w", f, 1)]] = v * mp.sqrt(3) / 2
        elif kind[f][0] == "side":
            x0[idx[("w", f, 0)]] = mpf(start(("w", f, 0)))
    for r in rods:
        x0[idx[("m", r)]] = mpf(start(("m", r)))
    x0[idx["R"]] = mpf(start("R"))
    assert all(v is not None for v in x0)

    def point(f, x):
        """w_f and its derivatives: list of (unknown index, (dx, dy))"""
        kd = kind[f]
        if kd == "free2":
            return (x[idx[("w", f, 0)]], x[idx[("w", f, 1)]]), [
                (idx[("w", f, 0)], (1, 0)),
                (idx[("w", f, 1)], (0, 1)),
            ]
        if kd[0] == "side":
            b, d = side_line[kd[1]]
            bx, by = cart(iv.mpf(b[0]), iv.mpf(b[1]))
            dx, dy = cart(iv.mpf(d[0]), iv.mpf(d[1]))
            t = x[idx[("w", f, 0)]]
            return (bx + t * dx, by + t * dy), [(idx[("w", f, 0)], (dx, dy))]
        b = corner_pt[kd[1]]
        return cart(iv.mpf(b[0]), iv.mpf(b[1])), []

    def system(x):
        """F and J on the interval vector x"""
        F = [iv.mpf(0)] * n
        Jm = [dict() for _ in range(n)]

        def add(a, b, v):
            Jm[a][b] = Jm[a].get(b, iv.mpf(0)) + v

        eq = 0
        # one equation per rod
        rod_eq = {}
        for f, i in rods:
            (wx, wy), dw = point(f, x)
            vx, vy = wx - x[idx[("c", i, 0)]], wy - x[idx[("c", i, 1)]]
            F[eq] = vx * vx + vy * vy - x[idx["R"]]
            add(eq, idx["R"], iv.mpf(-1))
            add(eq, idx[("c", i, 0)], -2 * vx)
            add(eq, idx[("c", i, 1)], -2 * vy)
            for j, (dx, dy) in dw:
                add(eq, j, 2 * (vx * dx + vy * dy))
            rod_eq[(f, i)] = eq
            eq += 1
        # balance at each disc (two components)
        for i in discs:
            for comp in (0, 1):
                for f, i2 in rods:
                    if i2 != i:
                        continue
                    (wx, wy), dw = point(f, x)
                    v = (wx - x[idx[("c", i, 0)]], wy - x[idx[("c", i, 1)]])
                    m = x[idx[("m", (f, i))]]
                    F[eq] = F[eq] + m * v[comp]
                    add(eq, idx[("m", (f, i))], v[comp])
                    add(eq, idx[("c", i, comp)], -m)
                    for j, d in dw:
                        add(eq, j, m * d[comp])
                eq += 1
        # balance at each face
        for f in forced:
            kd = kind[f]
            if kd == "free2":
                comps = [(1, 0), (0, 1)]
            elif kd[0] == "side":
                d = side_line[kd[1]][1]
                comps = [cart(iv.mpf(d[0]), iv.mpf(d[1]))]
            else:
                comps = []
            for ex, ey in comps:
                (wx, wy), dw = point(f, x)
                for i in sorted(f):
                    if i in T:
                        continue
                    vx, vy = wx - x[idx[("c", i, 0)]], wy - x[idx[("c", i, 1)]]
                    m = x[idx[("m", (f, i))]]
                    F[eq] = F[eq] + m * (vx * ex + vy * ey)
                    add(eq, idx[("m", (f, i))], vx * ex + vy * ey)
                    add(eq, idx[("c", i, 0)], -m * ex)
                    add(eq, idx[("c", i, 1)], -m * ey)
                    for j, (dx, dy) in dw:
                        add(eq, j, m * (dx * ex + dy * ey))
                eq += 1
        for r in rods:
            F[eq] = F[eq] + x[idx[("m", r)]]
            add(eq, idx[("m", r)], iv.mpf(1))
        F[eq] = F[eq] - 1
        eq += 1
        assert eq == n, "system is not square: %d equations, %d unknowns" % (eq, n)
        return F, Jm

    xp = [iv.mpf(v) for v in x0]
    F0, J0 = system(xp)
    Jmid = matrix(n, n)
    for a in range(n):
        for b, v in J0[a].items():
            Jmid[a, b] = v.mid
    Y = mp.inverse(Jmid)
    d = mpf(10) ** -30
    box = [iv.mpf([v - d, v + d]) for v in x0]
    Fb, Jb = system(box)
    # K(X) - x0 = -Y F(x0) + (I - Y J(X)) (X - x0);  need |.| < d in every component
    worst = mpf(0)
    contraction = mpf(0)
    Yi = [[iv.mpf(Y[a, b]) for b in range(n)] for a in range(n)]
    cols = [dict() for _ in range(n)]
    for b in range(n):
        for c, v in Jb[b].items():
            cols[b][c] = v
    for a in range(n):
        yf = iv.mpf(0)
        for b in range(n):
            yf += Yi[a][b] * F0[b]
        rowv = [iv.mpf(0)] * n
        for b in range(n):
            y = Yi[a][b]
            for c, v in cols[b].items():
                rowv[c] = rowv[c] + y * v
        s = mpf(0)
        for c in range(n):
            e = (1 - rowv[c]) if c == a else -rowv[c]
            s += mag(e)
        s *= 1 + mpf(10) ** -60  # the sums above are rounded to nearest at 90 digits
        bound = (mag(yf) + s * d) * (1 + mpf(10) ** -60)
        worst = max(worst, bound / d)
        contraction = max(contraction, s)
    assert contraction < 1 and worst < 1, "Krawczyk test failed"
    print(
        "system: %d equations, %d rods with force; ||I - Y J(box)|| <= %s; |K(X) - x0| <= %s * 1e-30: exactly one zero within 1e-30 of the decimals"
        % (n, len(rods), mp.nstr(contraction, 3), mp.nstr(worst, 3))
    )
    # multipliers positive on the box
    mmin = min(lo(box[idx[("m", r)]]) for r in rods)
    assert mmin > 0
    Rb = box[idx["R"]]

    # faces outside the system
    def centre(i):
        if i in loose:
            return cart(
                iv.mpf(round(loose[i][0] * 10**9)) / 10**9, iv.mpf(round(loose[i][1] * 10**9)) / 10**9
            )
        return (box[idx[("c", i, 0)]], box[idx[("c", i, 1)]])

    margin = None
    for f, p in slack.items():
        assert not (f & T), "a point without force on a side is not handled here"
        px, py = cart(iv.mpf(round(p[0] * 10**9)) / 10**9, iv.mpf(round(p[1] * 10**9)) / 10**9)
        for i in f:
            cx, cy = centre(i)
            gap = Rb - ((px - cx) ** 2 + (py - cy) ** 2)
            assert lo(gap) > 0, "point without force is not strictly inside"
            margin = lo(gap) if margin is None else min(margin, lo(gap))
    load = {}
    for f, i in rods:
        load.setdefault(i, set()).add(f)
    for f, (i, j) in derived.items():  # conditions of Lemma 13, read afresh from its statement
        s = f & T
        assert len(s) == 1 and f == frozenset((i, j)) | s and next(iter(s)) in (A, B)
        assert i not in loose and j not in loose and len(load[i]) == 2 and len(load[j]) == 2
        g = load[i] & load[j]
        assert len(g) == 1
        (fj,) = load[j] - g
        (fi,) = load[i] - g
        assert fj == frozenset((A, B, j)), "disc j must have its other rod to the corner P0"
        assert (fi & T) == s, "disc i must have its other rod to a point of the same side line"
        # and numerically: c_i - c_j is on the line and at distance sqrt(R) from both, up to the box
        ci, cj = centre(i), centre(j)
        h = (ci[0] - cj[0], ci[1] - cj[1])
        for cc in (ci, cj):
            dd = (h[0] - cc[0]) ** 2 + (h[1] - cc[1]) ** 2 - Rb
            assert mag(dd) < mpf(10) ** -25
    for i in loose:
        assert all(f in free for f in inner if i in f)
    # connection to a corner
    seen = {f for f in forced if len(f & T) == 2}
    changed = True
    while changed:
        changed = False
        for f, i in rods:
            if (f in seen) != (i in seen):
                seen |= {f, i}
                changed = True
    assert all(i in seen for i in discs), "a disc is not joined to a corner by rods with force"
    for i in discs:  # two centres differ by more than 1/100 in x or in y, on the whole box
        for j in discs:
            if i < j:
                d = [p - q for p, q in zip(centre(i), centre(j))]
                assert any(lo(t) > mpf(1) / 100 or hi(t) < -mpf(1) / 100 for t in d), "two centres are not clearly different"
    r = iv.sqrt(Rb)
    rlo = rhi = None
    for l in open(boundsfile):
        z = l.split()
        if z and z[0] == "rlo":
            rlo = Fr(z[1])
        if z and z[0] == "rhi":
            rhi = Fr(z[1])
    # sqrt(R) is known only to about 1e-29 here; the stored bounds are 1e-40 apart: they must meet
    inside = lo(r) <= mpf(rhi.numerator) / rhi.denominator and mpf(rlo.numerator) / rlo.denominator <= hi(r)
    print(
        "least multiplier > %s; %d points without force, least room %s (squared distance); %d contacts by Lemma 13; loose discs %s; every other disc joined to a corner"
        % (
            mp.nstr(mmin, 6),
            len(slack),
            mp.nstr(margin, 3) if margin is not None else "-",
            len(derived),
            sorted(loose),
        )
    )
    print(
        "sqrt(R) = %s +- %s;  meets [rlo, rhi] of the bounds file: %s"
        % (mp.nstr(mpf(r.mid), 32), mp.nstr(hi(r) - lo(r), 2), bool(inside))
    )
    print("1/sqrt(R) = %s" % mp.nstr(1 / mpf(r.mid), 30))
    print(
        "SECOND PROGRAM: VERIFIED"
        if inside
        else "SECOND PROGRAM: solution verified, but sqrt(R) does not meet the stored bounds"
    )


try:
    main()
except AssertionError as e:
    import traceback

    traceback.print_exc()
    print("SECOND PROGRAM: NOT PROVED")
    sys.exit(1)
