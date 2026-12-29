"""Valid folds: integer vectors b on Z_m (m | n) that the fold of a sigma-normalised, p-fixed CW(n, s^2) must be:
constant on <p>-orbits of Z_m, |b_j| <= n/m, sum s, b b^(-1) = s^2 e (so sum of squares s^2), sum j*b_j = 0 mod m.
Only for m whose <p>-orbits are few (the enumeration runs over one value per orbit)."""
import math, sys
import numpy as np


def zorbits(m, p):
    seen = [False] * m
    out = []
    for x in range(m):
        if seen[x]:
            continue
        o = []
        y = x
        while not seen[y]:
            seen[y] = True
            o.append(y)
            y = y * p % m
        out.append(o)
    return out


def valid_folds(n, s, p, m, max_orbits=14, max_leaves=2_000_000):
    """list of valid folds, or None if m has too many orbits or the enumeration is too big"""
    k = s * s
    B = n // m
    orbs = zorbits(m, p)
    if len(orbs) > max_orbits:
        return None
    orbs.sort(key=lambda o: -len(o))
    L = len(orbs)
    sizes = [len(o) for o in orbs]
    rest = [sum(sizes[i:]) for i in range(L + 1)]
    out = []
    vals = [0] * L
    leaves = [0]
    idx = np.arange(m)

    def rec(i, sm, sq):
        if leaves[0] > max_leaves:
            return
        if i == L:
            leaves[0] += 1
            if sm != s or sq != k:
                return
            b = np.zeros(m, dtype=np.int64)
            for o, v in zip(orbs, vals):
                b[o] = v
            if int((idx * b).sum() % m) != 0:
                return
            for t in range(1, m // 2 + 1):
                if int((b * np.roll(b, -t)).sum()) != 0:
                    return
            out.append(b)
            return
        z = sizes[i]
        vmax = min(B, math.isqrt((k - sq) // z))
        for v in range(-vmax, vmax + 1):
            nsq = sq + z * v * v
            nsm = sm + z * v
            r = s - nsm
            # Cauchy-Schwarz over the remaining orbits: r^2 <= (sum of their sizes) * (squares left)
            if r * r > rest[i + 1] * (k - nsq):
                continue
            vals[i] = v
            rec(i + 1, nsm, nsq)
        vals[i] = 0

    rec(0, 0, 0)
    if leaves[0] > max_leaves:
        return None
    return out


def choose_fold(n, s, p, max_V=256):
    """(m, folds) for the divisor m < n whose fold says most: the most <p>-orbits on Z_m (the fold's dimension),
    then the fewest valid folds, among those whose folds can be listed and number at most max_V. An empty list
    settles the case at once. None if no m qualifies."""
    best = None
    for m in range(2, n):
        if n % m:
            continue
        V = valid_folds(n, s, p, m)
        if V is None:
            continue
        if len(V) == 0:
            return m, V
        if len(V) > max_V:
            continue
        score = (len(zorbits(m, p)), -len(V))
        if best is None or score > best[0]:
            best = (score, m, V)
    return None if best is None else best[1:]


if __name__ == "__main__":
    n, s, p = (int(x) for x in sys.argv[1:4])
    for m in range(2, n):
        if n % m:
            continue
        V = valid_folds(n, s, p, m)
        print(m, len(zorbits(m, p)), None if V is None else len(V), flush=True)
