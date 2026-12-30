"""Controls from Gordon's table: run lift on cases with known answers and compare.

usage: known.py make MAXN      -> writes known.cases
       known.py check OUT      -> compares lift's output with the table
"""
import json, math, re, sys

table = json.load(open('cwm.json'))


def primes(x):
    return [p for p in range(2, x + 1) if x % p == 0 and all(p % q for q in range(2, p))]


def mult(n, s):
    M = None
    for p in primes(s):
        g, t = set(), 1 % n
        while t not in g:
            g.add(t)
            t = t * p % n
        M = g if M is None else M & g
    return M


def cases():
    for key, v in table.items():
        n, s = map(int, re.match(r'CW\((\d+),(\d+)\)', key).groups())
        yield n, s, v


if sys.argv[1] == 'make':
    with open('known.cases', 'w') as f:
        for n, s, v in cases():
            if n <= int(sys.argv[2]) and s > 1 and math.gcd(n, s) == 1 and v['status'] != 'Open' and len(mult(n, s)) > 2:
                f.write(f'{n} {s}\n')
else:
    total = bad = sets_checked = 0
    by_status = {}
    for line in open(sys.argv[2]):
        head, *sols = line.strip().split(' ;')
        n, s = map(int, head.split()[:2])
        v = table[f'CW({n},{s})']
        kind = head.split()[3]
        total += 1
        if kind == 'TOOBIG':
            continue
        proper = int(re.search(r'proper=(\d+)', head)[1])
        st = v['status']
        by_status[st, kind, proper > 0] = by_status.get((st, kind, proper > 0), 0) + 1
        # 'No' = none at all, 'Yes' = some CW exists, 'All' = proper ones are all listed
        if (st == 'No' and proper) or (st == 'Yes' and kind != 'FOUND'):
            bad += 1
            print('MISMATCH', st, head, v.get('comment'))
        M = mult(n, s)
        units = [u for u in range(1, n) if math.gcd(u, n) == 1]
        found = []
        for sol in sols:
            d = {int(t[1:]): 1 if t[0] == '+' else -1 for t in sol.split()}
            found.append(d)
        for entry in v.get('sets', []):
            P, N = entry[0], entry[1]
            d = {i % n: 1 for i in P} | {i % n: -1 for i in N}
            if len(d) != s * s:
                continue  # not in the plain (+ set, - set) form
            if sum(d.values()) < 0:
                d = {i: -a for i, a in d.items()}
            h = -sum(i * a for i, a in d.items()) * pow(s, -1, n) % n
            d = {(i + h) % n: a for i, a in d.items()}
            sets_checked += 1
            ok = all({(t * i) % n: a for i, a in d.items()} == d for t in M) and \
                any({(u * i) % n: a for i, a in d.items()} in found for u in units)
            if not ok:
                bad += 1
                print('STORED SET MISSED', head)
    print(total, 'cases,', sets_checked, 'stored matrices looked for,', bad, 'problems')
    for k, c in sorted(by_status.items()):
        print(k, c)
