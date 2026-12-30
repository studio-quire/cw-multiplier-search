"""Compares the runs with Opus 5.5's results, checks every matrix found, writes new.tsv."""
import collections, csv, io, urllib.request

url = 'https://raw.githubusercontent.com/studio-quire/cw-multiplier-search/main/results.tsv'
theirs = {(int(r['n']), int(r['s'])): r for r in
          csv.DictReader(io.StringIO(urllib.request.urlopen(url).read().decode()), delimiter='\t')}


def read(path):
    out = {}
    for line in open(path):
        head, *sols = line.strip().split(' ;')
        f = head.split()
        n, s = int(f[0]), int(f[1])
        out[n, s] = dict(kind=f[3], found=int(f[4][4:]), proper=int(f[5][7:]), head=head, sols=sols)
        for sol in sols:
            a = {int(t[1:]): 1 if t[0] == '+' else -1 for t in sol.split()}
            corr = collections.Counter()
            for i, x in a.items():
                for j, y in a.items():
                    corr[(i - j) % n] += x * y
            assert corr[0] == s * s and not any(v for t, v in corr.items() if t), ('not a CW', n, s)
    return out


mine = {**read('theirs.out'), **read('big.out')}
assert set(mine) == set(theirs)
differ = [c for c, r in mine.items() if r['kind'] == 'TOOBIG' or r['proper'] or r['found'] != int(theirs[c]['cws_found'])]
print('Opus 5.5 listed', len(theirs), '; disagreeing:', differ)

rest = read('rest.out')
new = {c: r for c, r in rest.items() if r['kind'] != 'TOOBIG' and not r['proper']}
assert not set(new) & set(theirs)
print('tried', len(rest), '; no proper CW', len(new), '; of those with only improper ones',
      sum(r['found'] > 0 for r in new.values()), '; proper found', sum(r['proper'] > 0 for r in rest.values()),
      '; too big', sum(r['kind'] == 'TOOBIG' for r in rest.values()))
with open('new.tsv', 'w', newline='') as f:
    f.write('case\timproper_found\ttrail\n')
    for (n, s), r in sorted(new.items()):
        f.write(f"CW({n},{s * s})\t{r['found']}\t{r['head'].split('|')[1].strip()}\n")
