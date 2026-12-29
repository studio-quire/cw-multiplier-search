"""Walk and table size estimates (from exact.choose_split) for the cases not yet done: which are within reach."""
import json, math, sys
import exact
done = set()
for fn in ('exact_results.jsonl', 'exact_results_mcf.jsonl'):
    for l in open(fn): done.add(json.loads(l)['case'])
rows = []
for fn, mcf in (('exact_counts.json', False), ('composite_counts.json', True)):
    for r in json.load(open(fn)):
        n, s = r[1], r[2]; g = r[3]
        if f"CW({n},{s})" in done: continue
        k = s * s
        sz = [len(o) for o in exact.orbits(n, g) if len(o) <= k]
        pre, suf, (c, P, S) = exact.choose_split(sz, k, 4e7)
        rows.append((max(P / 30, S), P, S, n, s, g, mcf, len(sz)))
rows.sort()
json.dump(rows, open('reach_est.json', 'w'))
import collections
b = collections.Counter(f"1e{int(math.log10(max(r[0],1)))}" if r[0] < float('inf') else 'inf' for r in rows)
print(len(rows), 'cases left;', sorted(b.items(), key=lambda t: float(t[0]) if t[0] != 'inf' else 1e999))
for r in rows[:5] + rows[-3:]: print(r)
