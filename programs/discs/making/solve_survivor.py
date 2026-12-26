#!/usr/bin/env python3
"""solve_survivor.py trifile survfile outfile [digits]    optimum of a surviving type to high precision (search side; nothing here is trusted)
Newton's method for the equilibrium equations of the rods with force: |w_f - c_i|^2 = R, balance of m(w_f - c_i) at discs, free points and along sides, sum m = 1.
Writes the numbers as decimals: type, R, centres, points, multipliers."""

import sys, json
import mpmath as mp
from gen import *

EPS = 1e-5  # faces with less force than this are taken to carry none


def barrier(faces, W, rods):
    """least R with |w_f - c_i|^2 <= R by a logarithmic barrier: returns r, forces, centres, points like solve()"""
    discs = sorted({i for _, i in rods})
    m = len(rods)
    n = 2 * len(discs)
    wi = []
    for b, d in W:
        wi.append(n)
        n += len(d)
    M = np.zeros((2 * m, n))
    b0 = np.zeros(2 * m)
    z = np.zeros(n)
    at = np.arange(0, 2 * m, 2)
    for k, (f, i) in enumerate(rods):
        j = 2 * discs.index(i)
        M[2 * k, j] -= 1
        M[2 * k + 1, j + 1] -= 1
        b0[2 * k : 2 * k + 2] = np.array(W[f][0], float) @ E
        z[j : j + 2] = np.array([1 / 3, 1 / 3]) @ E
        for a, e in enumerate(W[f][1]):
            M[2 * k : 2 * k + 2, wi[f] + a] += np.array(e, float) @ E
    R2 = 9.0
    s_ = 1.0

    def val(z, R2):
        q = R2 - ((M @ z + b0).reshape(-1, 2) ** 2).sum(1)
        return s_ * R2 - np.log(q).sum() if q.min() > 0 else 1e300

    while s_ < 1e11:
        for it in range(60):
            v = M @ z + b0
            g = 1 / (R2 - (v.reshape(-1, 2) ** 2).sum(1))
            A = np.c_[-2 * np.add.reduceat(M * v[:, None], at, 0), np.ones(m)]
            G = -A.T @ g
            G[-1] += s_
            H = (A * (g * g)[:, None]).T @ A
            H[:n, :n] += 2 * (M * np.repeat(g, 2)[:, None]).T @ M
            d = np.linalg.solve(H, -G)
            dec = -G @ d
            a = 1.0
            f0 = val(z, R2)
            while val(z + a * d[:n], R2 + a * d[-1]) > f0 - 1e-4 * a * dec + 1e-9 * abs(f0) and a > 1e-12:
                a /= 2
            z = z + a * d[:n]
            R2 += a * d[-1]
            if dec < 1e-6:
                break
        s_ *= 3
    v = (M @ z + b0).reshape(-1, 2)
    mu = 1 / (R2 - (v**2).sum(1))
    mu /= mu.sum()
    Ei = np.linalg.inv(E)
    return (
        math.sqrt(mu @ (v**2).sum(1)),
        (v * mu[:, None]) @ Ei / math.sqrt(R2),
        {i: z[2 * k : 2 * k + 2] @ Ei for k, i in enumerate(discs)},
        [
            np.array(W[f][0], float)
            + sum((z[wi[f] + j] * np.array(e, float) for j, e in enumerate(W[f][1])), np.zeros(2))
            for f in range(len(W))
        ],
    )


def newton(faces, W, rods, r, y, c, w, digits, drop=()):
    mp.mp.dps = digits + 15
    G = [[1, mp.mpf(1) / 2], [mp.mpf(1) / 2, 1]]
    fm = [max(math.hypot(*(y[k] @ E)) for k, (g, _) in enumerate(rods) if g == f) for f in range(len(faces))]
    for f in drop:
        fm[f] = 0
    act = [k for k, (f, i) in enumerate(rods) if fm[f] > EPS]
    discs = sorted({rods[k][1] for k in act})
    var = []
    for i in discs:
        var += [("c", i, 0), ("c", i, 1)]
    for f in range(len(faces)):
        if fm[f] > EPS:
            var += [("w", f, j) for j in range(len(W[f][1]))]
    var += [("m", k) for k in act] + [("R",)]
    ix = {v: a for a, v in enumerate(var)}
    n = len(var)
    x = [mp.mpf(0)] * n
    for i in discs:
        x[ix["c", i, 0]], x[ix["c", i, 1]] = map(mp.mpf, map(float, c[i]))
    for f in range(len(faces)):
        b, d = W[f]
        for j in range(len(d)):
            if ("w", f, j) in ix:
                v = w[f] - np.array(b, float)
                x[ix["w", f, j]] = mp.mpf(float(v[j] if len(d) == 2 else v[1] if d[0][1] else v[0]))
    tot = sum(math.hypot(*(y[k] @ E)) for k in act)
    for k in act:
        x[ix["m", k]] = mp.mpf(math.hypot(*(y[k] @ E)) / tot)
    x[-1] = mp.mpf(float(r)) ** 2

    def system(x, num, want=True):
        Fv = []
        J = []
        H = [[num(1), num(1) / 2], [num(1) / 2, num(1)]]
        bal = {}  # balance rows
        for k in act:
            f, i = rods[k]
            b, d = W[f]
            v = [num(b[0]) - x[ix["c", i, 0]], num(b[1]) - x[ix["c", i, 1]]]
            for j, e in enumerate(d):
                t = x[ix["w", f, j]]
                v[0] += t * e[0]
                v[1] += t * e[1]
            g = [H[0][0] * v[0] + H[0][1] * v[1], H[1][0] * v[0] + H[1][1] * v[1]]
            m = x[ix["m", k]]
            dv = {ix["c", i, 0]: (-1, 0), ix["c", i, 1]: (0, -1)}
            for j, e in enumerate(d):
                dv[ix["w", f, j]] = e
            Fv.append(v[0] * g[0] + v[1] * g[1] - x[-1])
            row = {a: 2 * (g[0] * e[0] + g[1] * e[1]) for a, e in dv.items()}
            row[n - 1] = -1
            J.append(row)
            for u, e in dv.items():  # derivative of (m/2)|v|^2 in the direction u
                s, r = bal.setdefault(u, [num(0), {}])
                ge = g[0] * e[0] + g[1] * e[1]
                bal[u][0] += m * ge
                r[ix["m", k]] = r.get(ix["m", k], 0) + ge
                for a, e2 in dv.items():
                    r[a] = r.get(a, 0) + m * sum(H[p][q] * e[p] * e2[q] for p in (0, 1) for q in (0, 1))
        for u in sorted(bal):
            Fv.append(bal[u][0])
            J.append(bal[u][1])
        Fv.append(sum(x[ix["m", k]] for k in act) - 1)
        J.append({ix["m", k]: 1 for k in act})
        assert len(Fv) == n
        return Fv, J

    for it in range(12):
        Fv, J = system(x, mp.mpf)
        A = mp.matrix(n, n)
        for a, r in enumerate(J):
            for b_, v_ in r.items():
                A[a, b_] = v_
        s = mp.lu_solve(A, mp.matrix([-t for t in Fv]))
        big = max(abs(t) for t in s)
        x = [a + b_ for a, b_ in zip(x, s)]
        if big < mp.mpf(10) ** (-digits - 5):
            break
    return var, act, x, big, it, A


if __name__ == "__main__":
    tri = open(sys.argv[1]).read().split("\n")
    digits = int(sys.argv[4]) if len(sys.argv) > 4 else 50
    out = []
    for l in open(sys.argv[2]):
        p = l.split()
        t, *abc = map(int, p[1:5])
        faces, W, rods = setup(rot(tri[t]), tuple(abc))
        r, y, c, w = barrier(faces, W, rods)
        var, act, x, big, it, A = newton(faces, W, rods, r, y, c, w, digits)
        drop = [
            f
            for f in range(len(faces))
            if any(rods[k][0] == f for k in act)
            and all(
                abs(x[var.index(("m", k))]) < mp.mpf(10) ** (-digits // 2) for k in act if rods[k][0] == f
            )
        ]
        if drop:
            var, act, x, big, it, A = newton(faces, W, rods, r, y, c, w, digits, drop)
        val = {v: a for v, a in zip(var, x)}
        load = {}
        derived = []  # unloaded side points that lie exactly on two circles: w_f = c_i - c_j, see Lemma 13
        for k in act:
            load.setdefault(rods[k][1], []).append(rods[k][0])
        for f in range(len(faces)):
            if ("w", f, 0) in var or len(W[f][1]) != 1:
                continue
            p = [i for i in faces[f] if i not in abc]
            for i, j in (p, p[::-1]):
                if (
                    len(load.get(i, [])) == 2 == len(load.get(j, []))
                    and any(W[g] == ((0, 0), []) for g in load[j])
                    and set(load[i]) & set(load[j])
                ):
                    derived.append([list(faces[f]), i, j])
                    break
        D = lambda v: mp.nstr(v, digits, strip_zeros=False)
        print(
            "type",
            t,
            abc,
            "unknowns",
            len(x),
            "steps",
            it,
            "last step",
            mp.nstr(big, 3),
            "\nr =",
            D(mp.sqrt(x[-1])),
            "\n1/r =",
            D(1 / mp.sqrt(x[-1])),
            "\nleast multiplier",
            mp.nstr(min(x[a] for a, v in enumerate(var) if v[0] == "m"), 6),
            "rods with force",
            len(act),
            "of",
            len(rods),
        )
        ms = np.linalg.svd(np.array(A.tolist(), float), compute_uv=False)
        print("singular values of the system from", ms[0], "to", ms[-1])
        out.append(
            dict(
                face_order=[list(f) for f in faces],
                slack_points=[
                    [list(faces[f]), w[f].tolist()]
                    for f in range(len(faces))
                    if ("w", f, 0) not in var
                    and len(W[f][1])
                    and list(faces[f]) not in [q[0] for q in derived]
                ],
                derived=derived,
                loose_discs=[[int(i), c[i].tolist()] for i in c if ("c", i, 0) not in var],
                type=t,
                abc=abc,
                R=D(x[-1]),
                vars=[[list(v), D(a)] for v, a in zip(var, x)],
            )
        )
    json.dump(out, open(sys.argv[3], "w"), indent=0)
