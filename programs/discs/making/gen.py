#!/usr/bin/env python3
"""gen.py trifile jobsfile r0 certfile [start stop step]     finds certificates (floating point inside; nothing here is trusted, the programs certificates_a.py and certificates_b.cpp judge)
Each type is a linear program with cutting planes: least r with |w_f - c_i| <= r for all rods. Types with value <= r0 go to certfile.surv.
Certificate line: triangulation line, A, B, C, number of rods, then for each rod: face as three vertices, disc, y in the basis e1, e2.
"""

import sys, math, time, numpy as np, highspy

S3 = math.sqrt(3) / 2
E = np.array([[1.0, 0.0], [0.5, S3]])
SC = 2**34
DIRS = [(math.cos(2 * math.pi * k / 12), math.sin(2 * math.pi * k / 12)) for k in range(12)]


def rot(line):
    return [[ord(ch) - 97 for ch in p] for p in line.strip().strip(",").split(",")]


def setup(r, abc):
    A, B, C = abc
    faces = set()
    for u, l in enumerate(r):
        for i in range(len(l)):
            t = (u, l[i], l[(i + 1) % len(l)])
            if u < t[1] and u < t[2]:
                faces.add(t)
    faces = [f for f in sorted(faces) if set(f) != {A, B, C}]
    P = {frozenset((A, B)): (0, 0), frozenset((A, C)): (1, 0), frozenset((B, C)): (0, 1)}
    line = {A: ((0, 0), (1, 0)), B: ((0, 0), (0, 1)), C: ((1, 0), (-1, 1))}
    W = []
    rods = []  # W[f] = (base point, list of free directions) in the basis e1, e2
    for k, f in enumerate(faces):
        s = [x for x in f if x in abc]
        if len(s) == 2:
            W.append((P[frozenset(s)], []))
        elif len(s) == 1:
            W.append((line[s[0]][0], [line[s[0]][1]]))
        else:
            W.append(((0, 0), [(1, 0), (0, 1)]))
        rods += [(k, i) for i in f if i not in abc]
    return faces, W, rods


def solve(faces, W, rods, cut, tol=1e-10, maxit=80):
    discs = sorted({i for _, i in rods})
    ci = {i: 2 * k for k, i in enumerate(discs)}
    n = 2 * len(discs)
    wi = []
    for b, d in W:
        wi.append(n)
        n += len(d)
    N = n + 1
    inf = highspy.kHighsInf
    h = highspy.Highs()
    h.setOptionValue("output_flag", False)
    h.setOptionValue("threads", 1)
    h.setOptionValue("presolve", "off")
    for o in ("primal_feasibility_tolerance", "dual_feasibility_tolerance"):
        h.setOptionValue(o, 1e-10)
    D = [[np.array(x, float) @ E for x in d] for b, d in W]
    Bp = [np.array(b, float) @ E for b, d in W]
    h.addVars(N, np.r_[np.full(n, -9.0), 0.0], np.r_[np.full(n, 9.0), 9.0])
    h.changeColCost(N - 1, 1.0)
    rows = []
    new = [(k, d) for k in range(len(rods)) for d in DIRS]
    for it in range(maxit):
        idx = []
        val = []
        st = []
        rhs = []
        for k, d in new:  # d.(w_f - c_i) <= r
            f, i = rods[k]
            st.append(len(idx))
            idx += [ci[i], ci[i] + 1]
            val += [-d[0], -d[1]]
            for j, e in enumerate(D[f]):
                idx.append(wi[f] + j)
                val.append(d[0] * e[0] + d[1] * e[1])
            idx.append(N - 1)
            val.append(-1.0)
            rhs.append(-(d[0] * Bp[f][0] + d[1] * Bp[f][1]))
        h.addRows(
            len(new),
            np.full(len(new), -inf),
            np.array(rhs),
            len(idx),
            np.array(st),
            np.array(idx),
            np.array(val),
        )
        rows += new
        h.run()
        if h.getModelStatus() != highspy.HighsModelStatus.kOptimal:
            return None
        s = h.getSolution()
        z = np.array(s.col_value)
        r = z[-1]
        if cut is not None and r > cut:
            break
        new = []
        for k, (f, i) in enumerate(rods):
            w = (
                Bp[f]
                + sum((z[wi[f] + j] * e for j, e in enumerate(D[f])), np.zeros(2))
                - z[ci[i] : ci[i] + 2]
            )
            l = math.hypot(*w)
            if l > r + tol:
                new.append((k, (w[0] / l, w[1] / l)))
        if not new:
            break
    mu = -np.array(s.row_dual)
    y = np.zeros((len(rods), 2))
    for j in np.nonzero(mu > 0)[0]:
        k, d = rows[j]
        y[k] += mu[j] * np.array(d)
    c = {i: z[ci[i] : ci[i] + 2] @ np.linalg.inv(E) for i in discs}
    w = [
        Bp[f] @ np.linalg.inv(E)
        + sum((z[wi[f] + j] * np.array(e, float) for j, e in enumerate(W[f][1])), np.zeros(2))
        for f in range(len(W))
    ]
    return r, y @ np.linalg.inv(E), c, w, it + 1


def rationalise(faces, W, rods, Y, sc=SC):
    """integer forces near sc*Y with exact balance: solve the balance rows on a square subset of the unknowns with integers.
    Spanning forest of the graph discs/free faces/ground: ground = corner faces and side faces; the side condition is met by moving along the graph.
    """
    from fractions import Fraction as Fr

    m = len(rods)
    x0 = [int(round(v * sc)) for k in range(m) for v in Y[k]]
    rowsM = {}

    def add(key, k, a, b):
        rowsM.setdefault(key, {})
        rowsM[key][2 * k] = a
        rowsM[key][2 * k + 1] = b

    for k, (f, i) in enumerate(rods):
        add(("d", i, 0), k, 1, 0)
        add(("d", i, 1), k, 0, 1)
        d = W[f][1]
        if len(d) == 2:
            add(("f", f, 0), k, 1, 0)
            add(("f", f, 1), k, 0, 1)
        elif len(d) == 1:
            p, q = d[0]
            add(("s", f), k, 2 * p + q, p + 2 * q)
    M = [(dict(r), sum(v * x0[j] for j, v in r.items())) for r in rowsM.values()]
    piv = []  # exact elimination: sum r.delta = -residual
    M = [({j: Fr(v) for j, v in r.items() if v}, Fr(-t)) for r, t in M]
    size = lambda j: -abs(x0[j])
    for a in range(len(M)):
        r, t = M[a]
        for j, (pr, pt) in piv:
            if j in r:
                q = r[j]
                t -= q * pt
                for l, v in pr.items():
                    r[l] = r.get(l, 0) - q * v
                    if r[l] == 0:
                        del r[l]
        if not r:
            assert t == 0
            continue
        j = min(r, key=size)
        q = r[j]
        r = {l: v / q for l, v in r.items()}
        t /= q
        piv = [
            (
                jj,
                (
                    (
                        {
                            l: v
                            for l, v in (
                                (l, pr.get(l, 0) - pr.get(j, 0) * r.get(l, 0)) for l in set(pr) | set(r)
                            )
                            if v
                        },
                        pt - pr.get(j, 0) * t,
                    )
                    if j in pr
                    else (pr, pt)
                ),
            )
            for jj, (pr, pt) in piv
        ]
        piv.append((j, (r, t)))
    d = [Fr(0)] * (2 * m)
    for j, (r, t) in piv:
        d[j] = t
    y = [x0[j] + d[j] for j in range(2 * m)]
    q = 1
    for v in y:
        q = q * v.denominator // math.gcd(q, v.denominator)
    return [int(v * q) for v in y]


if __name__ == "__main__":
    tri = open(sys.argv[1]).read().split("\n")
    jobs = [tuple(map(int, l.split())) for l in open(sys.argv[2])]
    r0 = float(sys.argv[3])
    a, b, c = map(int, sys.argv[5:8]) if len(sys.argv) > 7 else (0, len(jobs), 1)
    t0 = time.process_time()
    out = open(sys.argv[4], "w")
    surv = []
    vals = []
    bad = 0
    for t, *abc in jobs[a:b:c]:
        faces, W, rods = setup(rot(tri[t]), tuple(abc))
        R = solve(faces, W, rods, r0 * (1 + 1e-8))
        if R is None:
            bad += 1
            print("LP failure", t, abc)
            continue
        r = R[0]
        if r > r0 * (1 + 1e-8):
            vals.append(r)
            y = rationalise(faces, W, rods, R[1])
            out.write(
                " ".join(
                    map(
                        str,
                        [t, *abc, len(rods)]
                        + [
                            v for k, (f, i) in enumerate(rods) for v in (*faces[f], i, y[2 * k], y[2 * k + 1])
                        ],
                    )
                )
                + "\n"
            )
        else:
            surv.append((r, t, *abc))
    surv.sort()
    open(sys.argv[4] + ".surv", "w").write("".join("%.15f %d %d %d %d\n" % s for s in surv))
    vals.sort()
    print(
        "jobs %d closed %d survivors %d failures %d | least lower bounds at early stop (not values) %s | cpu %.1f s"
        % (
            len(jobs[a:b:c]),
            len(vals),
            len(surv),
            bad,
            ["%.7f" % v for v in vals[:3]],
            time.process_time() - t0,
        )
    )
    for s in surv[:8]:
        print("   survivor %.12f" % s[0], s[1:])
