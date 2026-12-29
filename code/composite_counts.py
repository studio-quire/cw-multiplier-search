"""Open composite-s cases with gcd(n, s) = 1: a generator g of M = intersection of <p> over primes p | s (cyclic, as a
subgroup of <p1>), M's orbit count, and the raw candidates for an M-orbit search. -> composite_counts.json"""
import json, math
import numpy as np
from composite import primes, cyc, orbit_sizes, count
d = json.load(open('cwm.json', encoding='utf-8'))
rows = []
for key, v in d.items():
    if v.get('status') != 'Open': continue
    n, s = (int(x) for x in key[3:-1].split(','))
    ps = primes(s)
    if len(ps) < 2 or math.gcd(n, s) != 1: continue
    M = None
    for p in ps:
        H = cyc(n, p); M = H if M is None else (M & H)
    if len(M) <= 1: continue
    g = next(t for t in sorted(M) if len(cyc(n, t)) == len(M))
    sz = orbit_sizes(n, M)
    c = count(sz, s * s, s)
    rows.append((c, n, s, g, len(M), len(sz)))
rows.sort()
json.dump(rows, open('composite_counts.json', 'w'))
import collections
b = collections.Counter('0' if r[0] == 0 else f"1e{int(math.log10(r[0]))}" for r in rows)
print(len(rows), sorted(b.items(), key=lambda t: (t[0] != '0', float(t[0]) if t[0] != '0' else 0)))
