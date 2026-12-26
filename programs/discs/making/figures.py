#!/usr/bin/env python3
"""figures.py > figures.tex      TikZ pictures of the coverings and the table of centres, from coverings.txt and certificates/n*_optimum.json"""
import json, os
from fractions import Fraction as Fr

here = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
H = 3**0.5 / 2
xy = lambda u, v: "(%.4f,%.4f)" % (u + v / 2, v * H)

print("\\newcommand{\\figtri}{%")
names = {"n6": "six triangles, side $7/3$", "n7": "seven triangles, side $5/2$"}
for l in open(here + "/../triangles/coverings.txt"):
    name, n, S, q, *t = l.split()
    S, q = int(S), int(q)
    s = 4.9 / (S / q)
    print("\\begin{tikzpicture}[scale=%.4f]" % s)
    for k, z in enumerate(t):
        a, b = (int(x) / q for x in z[:-1].split(","))
        e = 1 if z[-1] == "+" else -1
        print("\\fill[black,opacity=.13] %s -- %s -- %s -- cycle;" % (xy(a, b), xy(a + e, b), xy(a, b + e)))
    for k, z in enumerate(t):
        a, b = (int(x) / q for x in z[:-1].split(","))
        e = 1 if z[-1] == "+" else -1
        print("\\draw[semithick] %s -- %s -- %s -- cycle;" % (xy(a, b), xy(a + e, b), xy(a, b + e)))
    print("\\draw[very thick] (0,0) -- %s -- %s -- cycle;" % (xy(S / q, 0), xy(0, S / q)))
    print("\\node[below] at (%.4f,-.33) {%s};" % (S / q / 2, names[name]))
    print("\\end{tikzpicture}%s" % ("\\qquad" if name == "n6" else "}"))

C = {}
for n in (11, 12, 13, 14):
    J = json.load(open(here + "/certificates/n%d_optimum.json" % n))[0]
    X = {tuple(a): float(v) for a, v in J["vars"]}
    names_ = J["abc"]
    pts = {i: (X["c", i, 0], X["c", i, 1]) for i in range(3, n + 3) if ("c", i, 0) in X}
    loose = {i: tuple(p) for i, p in J["loose_discs"]}
    C[n] = (float(J["R"]) ** 0.5, pts, loose)
print("\\newcommand{\\figdisc}{%")
for n, (r, pts, loose) in C.items():
    print("\\begin{tikzpicture}[scale=4.3]\n\\clip (-.13,-.2) rectangle (1.13,.99);")
    for i, p in pts.items():
        print("\\fill[black,opacity=.10] %s circle (%.5f);" % (xy(*p), r))
    for i, p in pts.items():
        print("\\draw %s circle (%.5f); \\fill %s circle (.007);" % (xy(*p), r, xy(*p)))
    for i, p in loose.items():
        print("\\draw[dashed,thick] %s circle (%.5f);" % (xy(*p), r))
    print("\\draw[very thick] (0,0) -- (1,0) -- %s -- cycle;" % xy(0, 1))
    print("\\node at (.5,-.165) {%d discs};" % n)
    print("\\end{tikzpicture}%s" % {11: "\\qquad", 12: "\\\\[1ex]", 13: "\\qquad", 14: "}"}[n])
print("\\newcommand{\\tabcentres}{%")
rows = {n: sorted(((u + v / 2, v * H) for u, v in p.values()), key=lambda c: (round(c[1], 6), c[0])) for n, (r, p, l) in C.items()}
for k in range(13):
    print(" & ".join("$(%.6f,\\ %.6f)$" % rows[n][k] if k < len(rows[n]) else "" for n in rows) + "\\\\")
print("}")
