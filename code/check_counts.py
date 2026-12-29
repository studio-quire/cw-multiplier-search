"""Independent count of what exact.py must enumerate: signed unions of <p>-orbits with support k, sum +s and
sigma = 0, by dynamic programming over (support, sum, sigma), compared with its 'normalized' count per case.
(sigma of a p-fixed set lies in (n/d)Z_n, d = gcd(p-1, n), so it is tracked as one of d classes.)"""
import json, math, sys
import numpy as np
from exact import orbits, prime_power_base

def count(n, s):
    p = prime_power_base(s); k = s * s; d = math.gcd(p - 1, n); step = n // d
    dp = np.zeros((k + 1, 2 * k + 1, d), dtype=object); dp[0, k, 0] = 1
    for o in orbits(n, p):
        z = len(o)
        if z > k: continue
        sg = sum(o) % n
        assert sg % step == 0
        c = sg // step
        new = dp.copy()
        new[z:, z:, :] += np.roll(dp[:-z, :-z, :], c, axis=2)
        new[z:, :-z, :] += np.roll(dp[:-z, z:, :], -c, axis=2)
        dp = new
    return int(dp[k, k + s, 0])

files = sys.argv[1:] or ["exact_results.jsonl", "test_results.jsonl"]
for fn in files:
    for line in open(fn):
        r = json.loads(line)
        if r.get("key_fold") is not None or r.get("mult"):
            continue  # keyed and McFarland rows: review/keyed_dp.py and review/mcf_check_cases.py
        c = count(r["n"], r["s"])
        print(f"{r['case']:12s} search {r['normalized']:>12d}  dp {c:>12d}  {'ok' if c == r['normalized'] else 'MISMATCH'}")
