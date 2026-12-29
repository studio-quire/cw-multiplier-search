"""Every stored CW(n, s^2) in the table with s = p^a, gcd(p, n) = 1: translate it to sigma = 0, check that translate
is fixed by p (the multiplier theorem, empirically), encode it as a signed orbit union and run exact.py's compiled
check on it, which must call it a CW (2 improper, 3 proper)."""
import json, math
import numpy as np
from exact import orbits, prime_power_base, check_candidate, shift_reps

d = json.load(open("cwm.json", encoding="utf-8"))
tested = fixed_fail = check_fail = 0
by_s = {}
for key, v in d.items():
    n, s = (int(x) for x in key[3:-1].split(","))
    p = prime_power_base(s)
    if not p or math.gcd(p, n) != 1 or not v.get("sets"):
        continue
    k = s * s
    for P, N in v["sets"]:
        a = np.zeros(n, dtype=np.int64); a[P] = 1; a[N] = -1
        if a.sum() < 0: a = -a
        sig = int((np.arange(n) * a).sum() % n)
        h = (-sig * pow(s, -1, n)) % n
        a = np.roll(a, h)
        assert int((np.arange(n) * a).sum() % n) == 0
        ap = np.zeros(n, dtype=np.int64); ap[(np.arange(n) * p) % n] = a
        tested += 1
        by_s[s] = by_s.get(s, 0) + 1
        if not np.array_equal(ap, a):
            fixed_fail += 1
            print("not fixed by p:", key)
            continue
        orbs = [o for o in orbits(n, p) if len(o) <= k]
        # all as "prefix", empty suffix, split if over 39 orbits
        nz = [o for o in orbs if a[o[0]] != 0] + [o for o in orbs if a[o[0]] == 0]
        half = [nz[:39], nz[39:78]]
        if len(nz) > 78:
            nz2 = [o for o in orbs if a[o[0]] != 0]
            if len(nz2) > 78: print("skip", key); continue
            half = [nz2[:39], nz2[39:]]
        divs = [m for m in range(2, min(n, 64)) if n % m == 0]
        mstart = np.array(np.cumsum([0] + divs[:-1]), dtype=np.int64) if divs else np.zeros(0, np.int64)
        mlen = np.array(divs, dtype=np.int64); M = max(int(sum(divs)), 1)
        packs = []
        for hh in half:
            z = np.array([len(o) for o in hh], dtype=np.int64)
            F = np.zeros((len(hh), M), dtype=np.int64)
            for r, o in enumerate(hh):
                for j, m in enumerate(divs):
                    for e in o: F[r, mstart[j] + e % m] += 1
            oel = np.array([e for o in hh for e in o] or [0], dtype=np.int64)
            ost = np.array(np.cumsum([0] + [len(o) for o in hh]), dtype=np.int64)
            code = sum((1 if a[o[0]] == 1 else 2 if a[o[0]] == -1 else 0) * 3 ** i for i, o in enumerate(hh))
            packs.append((z, F, oel, ost, code))
        pow3 = np.array([3 ** i for i in range(40)], dtype=np.int64)
        (zP, FP, oelP, ostP, pc), (zS, FS, oelS, ostS, sc) = packs
        r = check_candidate(pc, sc, zP, zS, pow3, FP, FS, mstart, mlen, k, s, n, oelP, ostP, oelS, ostS,
                            np.zeros(64, np.int64), np.zeros((k, 2), np.int64), np.zeros(n, np.int64), shift_reps(n, p))
        if r < 2:
            check_fail += 1
            print("check rejected a stored CW:", key, r)
print(f"tested {tested} stored CWs (by s: {dict(sorted(by_s.items()))}); not p-fixed after normalising: {fixed_fail}; "
      f"rejected by the check: {check_fail}")
