"""Every stored CW(n, s^2) in the table with gcd(n, s) = 1 and s not a prime power: translate to sigma = 0 and test
whether it is fixed by every t in M = intersection over primes p | s of <p> in U(n) (McFarland-type multipliers)."""
import json, math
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
tested = ok = 0; trivialM = 0
for key, v in d.items():
    n, s = (int(x) for x in key[3:-1].split(','))
    ps = primes(s)
    if len(ps) < 2 or math.gcd(n, s) != 1 or not v.get('sets'): continue
    M = None
    for p in ps:
        H = cyc(n, p); M = H if M is None else M & H
    for P, N in v['sets']:
        a = np.zeros(n, dtype=np.int64); a[P] = 1; a[N] = -1
        if a.sum() < 0: a = -a
        sig = int((np.arange(n) * a).sum() % n)
        a = np.roll(a, (-sig * pow(s, -1, n)) % n)
        good = True
        for t in M:
            at = np.zeros(n, dtype=np.int64); at[(np.arange(n) * t) % n] = a
            if not np.array_equal(at, a): good = False; break
        tested += 1; ok += good; trivialM += (len(M) == 1)
        print(f"{key:12s} |M|={len(M):4d} fixed by all of M: {good}")
print(f"{tested} stored CWs tested ({trivialM} with M trivial); fixed by all of M: {ok}")
