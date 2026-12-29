"""Exhaustive multiplier-orbit search for CW(n, s^2), s = p^a, gcd(n, p) = 1.

Arasu, Gordon and Zhang (arXiv 1908.08447, Thm 2.2, "well known"): if k = p^(2r) and gcd(n, k) = 1, p is a multiplier
of any CW(n, k) and fixes some translate. The translate is pinned further: sigma(A) = sum of i*a_i (mod n) moves by
h*s under x^h, and gcd(s, n) = 1, so exactly one translate has sigma = 0, and since sigma(A^(p)) = p*sigma(A) that one
is the fixed one. Up to sign, then, every CW(n, k) has exactly one representative that is a signed union of
<p>-orbits with support k, sum +s and sigma = 0. This enumerates all of those.

Meet in the middle: the orbits are split in two; one half's assignments go in a table keyed by (support, sum, sigma),
the other half is walked depth first and looks up the complement. Each candidate is folded to Z_m for small m | n
(b b^(-1) = k must hold there too), then checked in full and for properness (support not in a coset of a proper
subgroup).

python exact.py N S [--mult G] [--table-limit L]

--mult G: search under the multiplier group <G> instead of <p>. For s not a prime power and gcd(n, s) = 1, every t
in M = the intersection of <p> over the primes p | s (in U(n)) is a multiplier: McFarland, as Theorem 4.1 of the same
paper. (If t is in <p>, sigma_t fixes each prime ideal over p in Q(zeta_n), so chi(A^(t)) = root of unity * chi(A) for
every character chi; A^(t) A^(-1) = k B with chi(B) roots of unity, and B is integral because n B and k B are and
gcd(n, k) = 1; so B = +-x^g.) M is cyclic, a subgroup of <p1>, so one generator G does. The sigma argument is the same.
"""
import sys, json, math, time, os, argparse
import numpy as np
import numba as nb
from numba import njit, prange
from folds import choose_fold

HERE = os.path.dirname(os.path.abspath(__file__))
MAXCODE = 39  # orbits per half: a half's assignment is a base-3 code in an int64


def prime_power_base(s):
    for p in range(2, s + 1):
        if s % p == 0:
            t = s
            while t % p == 0:
                t //= p
            return p if t == 1 else None


def orbits(n, p):
    seen = [False] * n
    out = []
    for x in range(n):
        if seen[x]:
            continue
        o = []
        y = x
        while not seen[y]:
            seen[y] = True
            o.append(y)
            y = y * p % n
        out.append(o)
    return out


def supp_poly(sizes, k):
    c = np.zeros(k + 1)
    c[0] = 1
    for z in sizes:
        c2 = c.copy()
        c2[z:] += 2 * c[:-z] if z <= k else 0
        c = c2
    return c


def choose_split(sizes, k, table_limit, ratio=30.0):
    """Indices for the walked half (prefix) and the tabled half (suffix). Greedy then single moves, on the count
    of assignments with support <= k (an over-estimate that ignores the sum)."""
    idx = sorted(range(len(sizes)), key=lambda i: -sizes[i])
    side = {}
    for j, i in enumerate(idx):
        side[i] = j % 2
    def cost(sd):
        nP = sum(1 for i in sd if sd[i] == 0)
        if nP > MAXCODE or len(sd) - nP > MAXCODE:
            return float("inf"), 0, 0
        P = supp_poly([sizes[i] for i in sd if sd[i] == 0], k).sum()
        S = supp_poly([sizes[i] for i in sd if sd[i] == 1], k).sum()
        pen = 0 if S <= table_limit else (S / table_limit) ** 2 * 1e15
        return max(P / ratio, S) + pen, P, S
    best = cost(side)
    improved = True
    while improved:
        improved = False
        for i in idx:
            side[i] ^= 1
            c = cost(side)
            if c[0] < best[0]:
                best = c
                improved = True
            else:
                side[i] ^= 1
    pre = [i for i in idx if side[i] == 0]
    suf = [i for i in idx if side[i] == 1]
    return pre, suf, best


def reach_tables(z_order, z_other, k):
    """reach[d, t, u+k]: (support t, sum u) is reachable using orbits z_order[d:] together with all of z_other."""
    base = np.zeros((k + 1, 2 * k + 1), dtype=np.bool_)
    base[0, k] = True
    def add(R, z):
        if z > k:
            return R
        R2 = R.copy()
        R2[z:, z:] |= R[:-z, :-z]
        R2[z:, :-z] |= R[:-z, z:]
        return R2
    for z in z_other:
        base = add(base, z)
    L = len(z_order)
    out = np.zeros((L + 1, k + 1, 2 * k + 1), dtype=np.bool_)
    out[L] = base
    for d in range(L - 1, -1, -1):
        out[d] = add(out[d + 1], z_order[d])
    return out


@njit(cache=True)
def enum_table(z, sg, ho, PH, k, s, n, reach, fill, keys, codes):
    L = z.shape[0]
    hh = np.zeros(L + 1, np.int64)
    choice = np.zeros(L + 1, np.int64)
    supp = np.zeros(L + 1, np.int64)
    sm = np.zeros(L + 1, np.int64)
    sig = np.zeros(L + 1, np.int64)
    code = np.zeros(L + 1, np.int64)
    pow3 = np.ones(L + 1, np.int64)
    for i in range(1, L + 1):
        pow3[i] = pow3[i - 1] * 3
    W = 2 * k + 1
    cnt = 0
    d = 0
    while d >= 0:
        if d == L:
            if fill:
                keys[cnt] = ((supp[L] * W + sm[L] + k) * n + sig[L]) * PH + hh[L]
                codes[cnt] = code[L]
            cnt += 1
            d -= 1
            continue
        c = choice[d]
        if c == 3:
            d -= 1
            continue
        choice[d] = c + 1
        v = 0
        if c == 1:
            v = 1
        elif c == 2:
            v = -1
        ns = supp[d] + (z[d] if v != 0 else 0)
        if ns > k:
            continue
        nsum = sm[d] + v * z[d]
        r = s - nsum
        if r < -k or r > k or not reach[d + 1, k - ns, r + k]:
            continue
        supp[d + 1] = ns
        sm[d + 1] = nsum
        sig[d + 1] = (sig[d] + v * sg[d]) % n
        hh[d + 1] = (hh[d] + v * ho[d]) % PH
        code[d + 1] = code[d] + c * pow3[d]
        d += 1
        choice[d] = 0
    return cnt


@njit(cache=True)
def walk_tasks(z, sg, ho, PH, k, s, n, reach, T, fill, out):
    """All feasible assignments of the first T prefix orbits: rows (supp, sum, sig, code)."""
    choice = np.zeros(T + 1, np.int64)
    supp = np.zeros(T + 1, np.int64)
    sm = np.zeros(T + 1, np.int64)
    sig = np.zeros(T + 1, np.int64)
    code = np.zeros(T + 1, np.int64)
    hh = np.zeros(T + 1, np.int64)
    pow3 = np.ones(T + 1, np.int64)
    for i in range(1, T + 1):
        pow3[i] = pow3[i - 1] * 3
    cnt = 0
    d = 0
    while d >= 0:
        if d == T:
            if fill:
                out[cnt, 0] = supp[T]
                out[cnt, 1] = sm[T]
                out[cnt, 2] = sig[T]
                out[cnt, 3] = code[T]
                out[cnt, 4] = hh[T]
            cnt += 1
            d -= 1
            continue
        c = choice[d]
        if c == 3:
            d -= 1
            continue
        choice[d] = c + 1
        v = 0
        if c == 1:
            v = 1
        elif c == 2:
            v = -1
        ns = supp[d] + (z[d] if v != 0 else 0)
        if ns > k:
            continue
        nsum = sm[d] + v * z[d]
        r = s - nsum
        if r < -k or r > k or not reach[d + 1, k - ns, r + k]:
            continue
        supp[d + 1] = ns
        sm[d + 1] = nsum
        sig[d + 1] = (sig[d] + v * sg[d]) % n
        hh[d + 1] = (hh[d] + v * ho[d]) % PH
        code[d + 1] = code[d] + c * pow3[d]
        d += 1
        choice[d] = 0
    return cnt


@njit(cache=True)
def digit_val(code, i, pow3):
    c = (code // pow3[i]) % 3
    if c == 1:
        return 1
    if c == 2:
        return -1
    return 0


@njit(cache=True)
def check_candidate(pcode, scode, zP, zS, pow3, FP, FS, mstart, mlen, k, s, n,
                    oelP, ostP, oelS, ostS, b, a, corr, reps):
    """0: fails a fold, 1: fails full, 2: improper CW, 3: proper CW. corr: length n, all zero on entry and exit."""
    LP = zP.shape[0]
    LS = zS.shape[0]
    nm = mstart.shape[0]
    for j in range(nm):
        st = mstart[j]
        m = mlen[j]
        for t in range(m):
            b[t] = 0
        for i in range(LP):
            v = digit_val(pcode, i, pow3)
            if v != 0:
                for t in range(m):
                    b[t] += v * FP[i, st + t]
        for i in range(LS):
            v = digit_val(scode, i, pow3)
            if v != 0:
                for t in range(m):
                    b[t] += v * FS[i, st + t]
        q = 0
        for t in range(m):
            q += b[t] * b[t]
        if q != k:
            return 0
        for sh in range(1, m // 2 + 1):
            c = 0
            for t in range(m):
                c += b[t] * b[(t + sh) % m]
            if c != 0:
                return 0
    # full check
    npos = 0
    for i in range(LP):
        v = digit_val(pcode, i, pow3)
        if v != 0:
            for e in range(ostP[i], ostP[i + 1]):
                a[npos, 0] = oelP[e]
                a[npos, 1] = v
                npos += 1
    for i in range(LS):
        v = digit_val(scode, i, pow3)
        if v != 0:
            for e in range(ostS[i], ostS[i + 1]):
                a[npos, 0] = oelS[e]
                a[npos, 1] = v
                npos += 1
    # The candidate is fixed by the multiplier group, so its autocorrelation c(t) is constant on the group's orbits of
    # shifts (c(gt) = c(t)) and c(-t) = c(t): reps holds one shift per orbit of <g, -1> on the nonzero residues.
    for x in range(npos):
        corr[a[x, 0]] = a[x, 1]
    bad = False
    for ri in range(reps.shape[0]):
        t = reps[ri]
        c = 0
        for x in range(npos):
            c += a[x, 1] * corr[(a[x, 0] + t) % n]
        if c != 0:
            bad = True
            break
    for x in range(npos):
        corr[a[x, 0]] = 0
    if bad:
        return 1
    g = n
    for x in range(1, npos):
        dd = (a[x, 0] - a[0, 0]) % n
        # gcd
        u = g
        w = dd
        while w:
            u, w = w, u % w
        g = u
        if g == 1:
            return 3
    return 2 if g != 1 else 3


@njit(parallel=True, cache=True)
def search(tasks, T, zP, sgP, hoP, PH, HV, reachP, keys, codes, zS, pow3, FP, FS, mstart, mlen, k, s, n,
           oelP, ostP, oelS, ostS, maxfound, stats, found, reps, Vk, FPk, FSk):
    LP = zP.shape[0]
    LS = zS.shape[0]
    W = 2 * k + 1
    nt = tasks.shape[0]
    mmax = 1
    for j in range(mlen.shape[0]):
        if mlen[j] > mmax:
            mmax = mlen[j]
    for ti in prange(nt):
        choice = np.zeros(LP + 1, np.int64)
        supp = np.zeros(LP + 1, np.int64)
        sm = np.zeros(LP + 1, np.int64)
        sig = np.zeros(LP + 1, np.int64)
        code = np.zeros(LP + 1, np.int64)
        hh = np.zeros(LP + 1, np.int64)
        b = np.zeros(mmax, np.int64)
        mk = Vk.shape[1]
        bkP = np.zeros(mk, np.int64)
        bk = np.zeros(mk, np.int64)
        collisions = 0
        a = np.zeros((k, 2), np.int64)
        corr = np.zeros(n, np.int64)
        supp[T] = tasks[ti, 0]
        sm[T] = tasks[ti, 1]
        sig[T] = tasks[ti, 2]
        code[T] = tasks[ti, 3]
        hh[T] = tasks[ti, 4]
        leaves = 0
        matches = 0
        foldpass = 0
        cws = 0
        proper = 0
        nf = 0
        d = T
        choice[T] = 0
        while d >= T:
            if d == LP:
                leaves += 1
                ns = k - supp[LP]
                nsum = s - sm[LP]
                nsig = (n - sig[LP]) % n
                base = ((ns * W + nsum + k) * n + nsig) * PH
                have_bkP = False
                for vi in range(HV.shape[0]):
                  key = base + (HV[vi] - hh[LP] + PH) % PH
                  lo = np.searchsorted(keys, key)
                  hi = lo
                  while hi < keys.shape[0] and keys[hi] == key:
                    hi += 1
                  for e in range(lo, hi):
                      # the hash only narrows the lookup: the candidate's fold has to be this valid fold exactly,
                      # else it's a collision (and can't be a CW)
                      if mk > 0:
                          if not have_bkP:
                              for t in range(mk):
                                  bkP[t] = 0
                              for i in range(LP):
                                  v = digit_val(code[LP], i, pow3)
                                  if v != 0:
                                      for t in range(mk):
                                          bkP[t] += v * FPk[i, t]
                              have_bkP = True
                          for t in range(mk):
                              bk[t] = bkP[t]
                          for i in range(LS):
                              v = digit_val(codes[e], i, pow3)
                              if v != 0:
                                  for t in range(mk):
                                      bk[t] += v * FSk[i, t]
                          same = True
                          for t in range(mk):
                              if bk[t] != Vk[vi, t]:
                                  same = False
                                  break
                          if not same:
                              collisions += 1
                              continue
                      matches += 1
                      r = check_candidate(code[LP], codes[e], zP, zS, pow3, FP, FS, mstart, mlen, k, s, n,
                                          oelP, ostP, oelS, ostS, b, a, corr, reps)
                      if r >= 1:
                          foldpass += 1
                      if r >= 2:
                          cws += 1
                          if r == 3:
                              proper += 1
                          if nf < maxfound:
                              found[ti, nf, 0] = code[LP]
                              found[ti, nf, 1] = codes[e]
                              found[ti, nf, 2] = r
                              nf += 1
                d -= 1
                continue
            c = choice[d]
            if c == 3:
                d -= 1
                continue
            choice[d] = c + 1
            v = 0
            if c == 1:
                v = 1
            elif c == 2:
                v = -1
            ns = supp[d] + (zP[d] if v != 0 else 0)
            if ns > k:
                continue
            nsum = sm[d] + v * zP[d]
            r = s - nsum
            if r < -k or r > k or not reachP[d + 1, k - ns, r + k]:
                continue
            supp[d + 1] = ns
            sm[d + 1] = nsum
            sig[d + 1] = (sig[d] + v * sgP[d]) % n
            hh[d + 1] = (hh[d] + v * hoP[d]) % PH
            code[d + 1] = code[d] + c * pow3[d]
            d += 1
            choice[d] = 0
        stats[ti, 0] = leaves
        stats[ti, 1] = matches
        stats[ti, 2] = foldpass
        stats[ti, 3] = cws
        stats[ti, 4] = proper
        stats[ti, 5] = nf
        stats[ti, 6] = collisions


import hashlib
CODE = hashlib.sha1(b"".join(open(os.path.join(HERE, f), "rb").read() for f in ("exact.py", "folds.py"))).hexdigest()[:10]
TABLE_MAX = 1.2e8  # keys + codes at 16 bytes each, plus the sort's copy: about 3 GB at most
PH = 2147483647  # fold hashes live mod this prime; a collision only costs a wasted check


def shift_reps(n, g):
    """one nonzero shift from each orbit of <g, -1> on Z_n"""
    seen = np.zeros(n, dtype=np.bool_)
    out = []
    for t in range(1, n):
        if seen[t]:
            continue
        out.append(t)
        y = t
        while True:
            seen[y] = True
            seen[(n - y) % n] = True
            y = y * g % n
            if y == t:
                break
    return np.array(out, dtype=np.int64)


def run(n, s, table_limit=4e7, maxfound=64, verbose=True, keyed=True, mult=None, table_max=None):
    t0 = time.time()
    assert math.gcd(n, s) == 1, "needs gcd(n, s) = 1"
    p = mult if mult else prime_power_base(s)
    assert p and math.gcd(p, n) == 1, "needs s a prime power, or --mult"
    k = s * s
    if mult:
        # every t in <G> has to be a multiplier: G must lie in <q> (mod n) for each prime q | s
        for q in (q for q in range(2, s + 1) if s % q == 0 and all(q % r for r in range(2, q))):
            H, x = {1}, q % n
            while x not in H:
                H.add(x)
                x = x * q % n
            if mult % n not in H:
                raise SystemExit(f"--mult {mult} is not in <{q}> mod {n}: not a McFarland multiplier")
    assert (k + 1) * (2 * k + 1) * n * PH < 2 ** 63, "table keys would overflow int64"
    orbs = [o for o in orbits(n, p) if len(o) <= k]
    sizes = [len(o) for o in orbs]

    def settled(reason, **kw):
        res = {"case": f"CW({n},{s})", "n": n, "s": s, "p": p, "mult": mult, "orbits": len(sizes), "reason": reason,
               "tasks": 0, "normalized": 0, "fold_pass": 0, "cws": 0, "proper": 0,
               "seconds": [round(time.time() - t0, 1), 0.0], "sols_kept": 0, "code": CODE, **kw}
        if verbose:
            print(json.dumps(res))
        return res, []

    # no signed union of the orbits has support k and sum s at all
    if not reach_tables(np.array(sizes, dtype=np.int64), [], k)[0][k, s + k]:
        return settled("orbit_sizes")
    fold_m, fold_V = None, []
    if keyed:
        ch = choose_fold(n, s, p)
        if ch is not None:
            fold_m, fold_V = ch
    if fold_m is not None and len(fold_V) == 0:
        return settled("no_valid_fold", key_fold=fold_m, valid_folds=0)
    pre, suf, (cst, Pest, Sest) = choose_split(sizes, k, table_limit)
    if len(pre) > 39 or len(suf) > 39:
        raise SystemExit(f"too many orbits for 64-bit codes: {len(pre)} + {len(suf)}")
    divs = [m for m in range(2, min(n, 64)) if n % m == 0]
    mstart = np.array(np.cumsum([0] + divs[:-1]), dtype=np.int64) if divs else np.zeros(0, np.int64)
    mlen = np.array(divs, dtype=np.int64)
    M = int(sum(divs))
    rng = np.random.default_rng(12345)
    R = rng.integers(1, PH, size=fold_m or 1)
    if fold_m is not None:
        # one hash per valid fold, aligned with Vk (two folds sharing a hash are both looked up; an entry can
        # equal only one of them exactly, so nothing is counted twice)
        HV = np.array([int((np.asarray(v, dtype=np.int64) * R).sum() % PH) for v in fold_V], dtype=np.int64)
        Vk = np.array([np.asarray(v, dtype=np.int64) for v in fold_V], dtype=np.int64).reshape(len(fold_V), fold_m)
    else:
        HV = np.zeros(1, np.int64)
        Vk = np.zeros((1, 0), np.int64)

    def pack(ix):
        z = np.array([sizes[i] for i in ix], dtype=np.int64)
        sg = np.array([sum(orbs[i]) % n for i in ix], dtype=np.int64)
        F = np.zeros((len(ix), max(M, 1)), dtype=np.int64)
        for r, i in enumerate(ix):
            for j, m in enumerate(divs):
                for e in orbs[i]:
                    F[r, mstart[j] + e % m] += 1
        oel = np.array([e for i in ix for e in orbs[i]], dtype=np.int64)
        ost = np.array(np.cumsum([0] + [sizes[i] for i in ix]), dtype=np.int64)
        ho = np.zeros(len(ix), dtype=np.int64)
        Fk = np.zeros((len(ix), fold_m or 0), dtype=np.int64)
        if fold_m is not None:
            for r, i in enumerate(ix):
                ho[r] = sum(int(R[e % fold_m]) for e in orbs[i]) % PH
                for e in orbs[i]:
                    Fk[r, e % fold_m] += 1
        return z, sg, F, oel, ost, ho, Fk

    zP, sgP, FP, oelP, ostP, hoP, FPk = pack(pre)
    zS, sgS, FS, oelS, ostS, hoS, FSk = pack(suf)
    pow3 = np.array([3 ** i for i in range(40)], dtype=np.int64)
    reachS = reach_tables(zS, zP, k)  # suffix walk: rest of suffix + all prefix
    reachP = reach_tables(zP, zS, k)
    nS = enum_table(zS, sgS, hoS, PH, k, s, n, reachS, False, np.zeros(1, np.int64), np.zeros(1, np.int64))
    if nS > (table_max or TABLE_MAX):
        raise SystemExit(f"table of {nS} entries is over {table_max or TABLE_MAX:.0e} (--table-max to allow it)")
    keys = np.zeros(nS, np.int64)
    codes = np.zeros(nS, np.int64)
    enum_table(zS, sgS, hoS, PH, k, s, n, reachS, True, keys, codes)
    order = np.argsort(keys, kind='stable')
    keys = keys[order]
    codes = codes[order]
    del order
    t1 = time.time()
    # tasks: deepen until there are enough
    T = 0
    while True:
        T = min(T + 1, len(pre))
        nt = walk_tasks(zP, sgP, hoP, PH, k, s, n, reachP, T, False, np.zeros((1, 5), np.int64))
        if nt >= 2000 or T == len(pre):
            break
    tasks = np.zeros((nt, 5), np.int64)
    walk_tasks(zP, sgP, hoP, PH, k, s, n, reachP, T, True, tasks)
    stats = np.zeros((nt, 7), np.int64)
    found = np.zeros((nt, maxfound, 3), np.int64)
    search(tasks, T, zP, sgP, hoP, PH, HV, reachP, keys, codes, zS, pow3, FP, FS, mstart, mlen, k, s, n,
           oelP, ostP, oelS, ostS, maxfound, stats, found, shift_reps(n, p), Vk, FPk, FSk)
    t2 = time.time()
    # A failed allocation in a prange worker skips the rest of its chunk silently (numba 0.63; found by Opus 5.6's
    # review, 12-29). Every task can reach a leaf (the reach pruning is exact), so a task with none was dropped.
    dropped = int((stats[:, 0] == 0).sum())
    if dropped:
        raise SystemExit(f"{dropped} of {nt} tasks reached no leaf: a worker failed; the result is incomplete")
    tot = stats.sum(axis=0)
    sols = []
    for ti in range(nt):
        for j in range(stats[ti, 5]):
            pc, sc, r = (int(x) for x in found[ti, j])
            P_, N_ = [], []
            for half, cd in ((pre, pc), (suf, sc)):
                for r_i, i in enumerate(half):
                    v = (cd // 3 ** r_i) % 3
                    if v == 1:
                        P_ += orbs[i]
                    elif v == 2:
                        N_ += orbs[i]
            sols.append({"pos": sorted(P_), "neg": sorted(N_), "proper": r == 3})
    res = {
        "case": f"CW({n},{s})", "n": n, "s": s, "p": p, "mult": mult, "orbits": len(sizes),
        "split": [len(pre), len(suf)], "table": int(nS), "tasks": int(nt), "task_depth": T,
        "walked": int(tot[0]), "normalized": int(tot[1]), "fold_pass": int(tot[2]),
        "cws": int(tot[3]), "proper": int(tot[4]), "collisions": int(tot[6]), "folds": divs, "key_fold": fold_m,
        "valid_folds": len(fold_V) if fold_m is not None else None,
        "seconds": [round(t1 - t0, 1), round(t2 - t1, 1)], "sols_kept": len(sols), "code": CODE,
    }
    if verbose:
        print(json.dumps(res))
    return res, sols


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("n", type=int)
    ap.add_argument("s", type=int)
    ap.add_argument("--table-limit", type=float, default=4e7)
    ap.add_argument("--out", default=os.path.join(HERE, "exact_results.jsonl"))
    ap.add_argument("--nokey", action="store_true", help="no fold in the key (the plain search, for comparison)")
    ap.add_argument("--mult", type=int, default=None, help="generator of the multiplier group to search under")
    ap.add_argument("--table-max", type=float, default=None, help=f"largest table allowed (default {TABLE_MAX:.0e})")
    a = ap.parse_args()
    res, sols = run(a.n, a.s, a.table_limit, keyed=not a.nokey, mult=a.mult, table_max=a.table_max)
    res["sols"] = sols[:16]
    with open(a.out, "a") as f:
        f.write(json.dumps(res) + "\n")
