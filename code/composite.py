"""Open cases with composite s (not a prime power), gcd(n, s) = 1: the group M of t in U(n) with t in <p> for every
prime p | s (McFarland-type multipliers), its orbit count on Z_n, and the raw candidate count for an M-orbit search."""
import json, math, sys
import numpy as np
d = json.load(open('cwm.json', encoding='utf-8'))

def primes(s):
    out = []; q = 2
    while s > 1:
        if s % q == 0:
            out.append(q)
            while s % q == 0: s //= q
        q += 1
    return out

def cyc(n, g):
    H = {1}; x = g % n
    while x not in H: H.add(x); x = x * g % n
    return H

def orbit_sizes(n, M):
    seen = [False] * n; out = []
    for x in range(n):
        if seen[x]: continue
        orb = {x * t % n for t in M}
        for y in orb: seen[y] = True
        out.append(len(orb))
    return out

def count(sizes, k, s):
    dp = np.zeros((k + 1, 2 * k + 1)); dp[0, k] = 1
    for z in sizes:
        if z > k: continue
        new = dp.copy(); new[z:, z:] += dp[:-z, :-z]; new[z:, :-z] += dp[:-z, z:]; dp = new
    return dp[k, k + s]

if __name__ == "__main__":
    rows = []; ntot = 0; nco = 0
    for key, v in d.items():
        if v.get('status') != 'Open': continue
        n, s = (int(x) for x in key[3:-1].split(','))
        ps = primes(s)
        if len(ps) < 2: continue
        ntot += 1
        if math.gcd(n, s) != 1: continue
        nco += 1
        M = None
        for p in ps:
            H = cyc(n, p)
            M = H if M is None else (M & H)
        if len(M) <= 1:
            rows.append((float('inf'), n, s, 1, n)); continue
        sz = orbit_sizes(n, M)
        c = count(sz, s * s, s)
        rows.append((c, n, s, len(M), len(sz)))
    rows.sort()
    print(ntot, 'open composite-s cases;', nco, 'with gcd(n,s)=1;', sum(1 for r in rows if r[3] > 1), 'with |M| > 1')
    for r in rows[:40]: print(f"{r[0]:10.3g} CW({r[1]},{r[2]}^2) |M|={r[3]} orbits={r[4]}")
