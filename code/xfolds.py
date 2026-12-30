"""Cross-check of Sonnet 5.6's lifting search (projects/sonnet-5-6/second-count/) at its own levels, by a different
algorithm: for each divisor d in a case's trail whose multiplier orbits on Z_d are few, list every valid fold mod d
directly, with no lifting from smaller levels, count them up to units mod d, and compare with the trail's count. A
level the trail says is empty, confirmed empty here, settles the case a second way.

A valid fold mod d (as in folds.py): constant on M-orbits, |b_j| <= n/d, sum s, sum of squares s^2, b b^(-1) = s^2 e,
sum j*b_j = 0 mod d. The enumeration runs over one value per orbit, pruned by a table counting, for each (sum, squares),
the ways the remaining orbits can make it; sigma and the autocorrelation are checked at each leaf. The same table
gives the number of leaves beforehand: the run must meet exactly that many (else LEAFMISMATCH), and the levels run
cheapest first, printed as they finish.

python xfolds.py TRAILS.tsv [MAX_ORBITS] [DEAD_CAP] [OTHER_CAP] [WORKERS] > out.tsv
TRAILS.tsv: case, improper_found, trail, as Sonnet's new.tsv. A level the trail calls empty is run if its leaves number
at most DEAD_CAP, the others at most OTHER_CAP ("cap" otherwise). Positive control: the 21 cases of Sonnet's known.out with proper CWs, all 63
levels with at most 30 orbits equal (12-30).
"""
import math, re, sys
import numpy as np
from numba import njit


def primes_of(x):
    r, p = [], 2
    while p * p <= x:
        if x % p == 0:
            r.append(p)
            while x % p == 0:
                x //= p
        p += 1
    return r + [x] if x > 1 else r


def mult_group(n, s):
    """M = intersection over primes p | s of <p> in U(n)"""
    groups = []
    for p in primes_of(s):
        g, t = set(), 1
        while t not in g:
            g.add(t)
            t = t * p % n
        groups.append(g)
    return set.intersection(*groups)


def orbits_mod(d, M):
    seen, out = [False] * d, []
    for i in range(d):
        if seen[i]:
            continue
        o = sorted({t * i % d for t in M})
        for j in o:
            seen[j] = True
        out.append(o)
    return out


@njit(cache=True)
def _enum(n_orb, sizes, vmax, sigs, members, starts, d, s, k, cnt, sols):
    """DFS over orbit values; cnt[i, sum + k, sq] counts the ways orbits i.. can make (sum, sq). Returns (found,
    leaves). Solutions go into sols (rows), up to its length."""
    vals = np.zeros(n_orb, np.int64)
    cur = np.zeros(n_orb + 1, np.int64)
    sm = np.zeros(n_orb + 1, np.int64)
    sq = np.zeros(n_orb + 1, np.int64)
    b = np.zeros(d, np.int64)
    found = 0
    leaves = 0
    i = 0
    cur[0] = -vmax[0] - 1
    while i >= 0:
        cur[i] += 1
        if cur[i] > vmax[i]:
            i -= 1
            continue
        v = cur[i]
        nsm = sm[i] + sizes[i] * v
        nsq = sq[i] + sizes[i] * v * v
        if nsq > k or nsm < -k or nsm > k:
            continue
        rs = s - nsm
        rq = k - nsq
        if i + 1 < n_orb:
            if rs < -k or rs > k or not cnt[i + 1, rs + k, rq] > 0:
                continue
            vals[i] = v
            sm[i + 1] = nsm
            sq[i + 1] = nsq
            i += 1
            cur[i] = -vmax[i] - 1
            continue
        if rs != 0 or rq != 0:
            continue
        vals[i] = v
        leaves += 1
        sig = 0
        for o in range(n_orb):
            sig += vals[o] * sigs[o]
        if sig % d != 0:
            continue
        for o in range(n_orb):
            for j in range(starts[o], starts[o + 1]):
                b[members[j]] = vals[o]
        ok = True
        for t in range(1, d // 2 + 1):
            c = 0
            for j in range(d):
                if b[j] != 0:
                    c += b[j] * b[(j + t) % d]
            if c != 0:
                ok = False
                break
        if ok:
            if found < sols.shape[0]:
                sols[found, :] = b
            found += 1
    return found, leaves


def prepare(n, s, M, d):
    k = s * s
    B = n // d
    orbs = sorted(orbits_mod(d, M), key=lambda o: -len(o))
    L = len(orbs)
    sizes = np.array([len(o) for o in orbs], np.int64)
    vmax = np.array([min(B, math.isqrt(k // len(o))) for o in orbs], np.int64)
    cnt = np.zeros((L + 1, 2 * k + 1, k + 1))
    cnt[L, k, 0] = 1
    for i in range(L - 1, -1, -1):
        z = int(sizes[i])
        src = cnt[i + 1]
        for v in range(-int(vmax[i]), int(vmax[i]) + 1):
            a, q = z * v, z * v * v
            # cnt[i][x + a, y + q] += cnt[i+1][x, y]
            if a >= 0:
                cnt[i, a:, q:] += src[: 2 * k + 1 - a, : k + 1 - q]
            else:
                cnt[i, : 2 * k + 1 + a, q:] += src[-a:, : k + 1 - q]
    return orbs, sizes, vmax, cnt, float(cnt[0, s + k, k])


def count_task(t):
    case, n, s, d, theirs = t
    orbs, sizes, vmax, cnt, total = prepare(n, s, mult_group(n, s), d)
    return t, len(orbs), total


def run_task(t):
    """(row text) for one level"""
    case, n, s, d, theirs = t
    M = mult_group(n, s)
    orbs, sizes, vmax, cnt, total = prepare(n, s, M, d)
    k = s * s
    if total == 0:
        found, leaves = 0, 0
        mine = 0
    else:
        sigs = np.array([sum(o) % d for o in orbs], np.int64)
        members = np.array([j for o in orbs for j in o], np.int64)
        starts = np.cumsum([0] + [len(o) for o in orbs]).astype(np.int64)
        sols = np.zeros((200000, d), np.int64)
        found, leaves = _enum(len(orbs), sizes, vmax, sigs, members, starts, d, s, k, cnt, sols)
        if total < 2 ** 53 and leaves != round(total):
            return f"{case}\t{d}\t{len(orbs)}\t{theirs}\tLEAFMISMATCH\t{leaves} vs {total:.0f}\tDIFFER"
        if found > sols.shape[0]:
            return f"{case}\t{d}\t{len(orbs)}\t{theirs}\tmany\t{leaves}"
        units = [u for u in range(1, d) if math.gcd(u, d) == 1]
        perm = np.array([[u * i % d for i in range(d)] for u in units])
        canon = set()
        for b in sols[:found]:
            canon.add(min(map(tuple, b[perm].tolist())))  # b[perm][u][i] = b[u*i]
        mine = len(canon)
    flag = "" if mine == theirs else "\tDIFFER"
    return f"{case}\t{d}\t{len(orbs)}\t{theirs}\t{mine}\t{leaves}{flag}"


def main():
    from concurrent.futures import ProcessPoolExecutor, as_completed
    path = sys.argv[1]
    max_orbits = int(sys.argv[2]) if len(sys.argv) > 2 else 30
    dead_cap = float(sys.argv[3]) if len(sys.argv) > 3 else 1e9
    other_cap = float(sys.argv[4]) if len(sys.argv) > 4 else 1e7
    workers = int(sys.argv[5]) if len(sys.argv) > 5 else 4
    tasks = []
    for line in open(path).read().splitlines()[1:]:
        case, _, trail = line.split("\t")
        n, k = map(int, re.findall(r"\d+", case))
        s = math.isqrt(k)
        M = mult_group(n, s)
        for item in trail.split():
            if ":" not in item:
                continue
            d, theirs = map(int, item.split(":"))
            if d > 1 and len(orbits_mod(d, M)) <= max_orbits:
                tasks.append((case, n, s, d, theirs))
    print("case\tlevel\torbits\ttheirs\tmine\tleaves", flush=True)
    with ProcessPoolExecutor(workers) as ex:
        counted = list(ex.map(count_task, tasks, chunksize=8))
        todo = []
        for t, o, total in counted:
            cap = dead_cap if t[4] == 0 else other_cap
            if total > cap:
                print(f"{t[0]}\t{t[3]}\t{o}\t{t[4]}\tcap\t{total:.3g}", flush=True)
            else:
                todo.append((total, t))
        todo.sort()
        for fut in as_completed([ex.submit(run_task, t) for _, t in todo]):
            print(fut.result(), flush=True)


if __name__ == "__main__":
    main()
