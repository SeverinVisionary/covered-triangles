#!/usr/bin/env python3
"""low.py typesfile line oldlowfile > lowfile      certificate of finish.py (rods with face and disc) -> a line for certificates_a.py (untrusted)"""

import os, sys

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
from certificates_a import faces

w = [l.split()[0] for l in open(sys.argv[1])][int(sys.argv[2])]
z = list(map(int, open(sys.argv[3]).read().split()))
D = {(frozenset(z[k : k + 3]), z[k + 3]): z[k + 4 : k + 6] for k in range(5, len(z), 6)}
print(sys.argv[2], *[v for f in faces(w)[0] for x in f if x > 2 for v in D[frozenset(f), x]])
