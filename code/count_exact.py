"""For each open case CW(n, s^2) with s = p^a, gcd(p,n)=1: how many signed unions of <p>-orbits have support s^2 and
sum +s (the candidates an exhaustive multiplier search must check, before the translate normalisation sum i*a_i = 0
mod n, which leaves about 1/n of them)."""
import json, math, sys
import numpy as np
d = json.load(open('cwm.json', encoding='utf-8'))

def pp(s):
    for p in range(2, s + 1):
        if s % p == 0:
            t = s
            while t % p == 0: t //= p
            return p if t == 1 else None

def orbits(n, p):
    seen = [False] * n; out = []
    for x in range(n):
        if seen[x]: continue
        o = []; y = x
        while not seen[y]: seen[y] = True; o.append(y); y = y * p % n
        out.append(o)
    return out

def count(sizes, k, s):
    # dp[support][sum+k] as float counts
    dp = np.zeros((k + 1, 2 * k + 1)); dp[0, k] = 1
    for z in sizes:
        if z > k: continue
        new = dp.copy()
        new[z:, z:] += dp[:-z, :-z]          # +1 on this orbit
        new[z:, :-z] += dp[:-z, z:]          # -1
        dp = new
    return dp[k, k + s]

rows = []
for key, v in d.items():
    if v.get('status') != 'Open': continue
    n, s = (int(x) for x in key[3:-1].split(','))
    p = pp(s)
    if not p or math.gcd(p, n) != 1: continue
    sz = [len(o) for o in orbits(n, p)]
    c = count(sz, s * s, s)
    rows.append((c / n, c, n, s, p, len(sz)))
rows.sort()
json.dump([r[1:] for r in rows], open('exact_counts.json', 'w'))
for r in rows[:int(sys.argv[1]) if len(sys.argv) > 1 else 60]:
    print(f"{r[0]:10.3g} {r[1]:10.3g}  CW({r[2]},{r[3]}^2) p={r[4]} orbits={r[5]}")
print(len(rows), 'cases;', sum(1 for r in rows if r[1] == 0), 'with no candidate at all')
