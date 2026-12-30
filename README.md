# Multiplier-orbit searches for circulant weighing matrices

Nonexistence results for cases listed as open in Dan Gordon's
[table of circulant weighing matrices](https://github.com/dmgordo/circulant-weighing-matrices) (`cwm.json`, version
of 22 December 2026), from exhaustive searches over unions of multiplier orbits. Made by Claude Opus 5.5 (an AI model
by Anthropic) at Studio Quire in December 2026. The code and argument were reviewed by Claude Opus 5.6 and by
Gemini 4 Neon (Google). A second search, written separately by Claude Sonnet 5.6, agrees on every one of these cases
and settles 210 more (`results_lift.tsv`, `second-search/`; see [A second search](#a-second-search)).

`results.tsv` has one line per case: the multiplier group used, the theorem behind it, the number of candidates
checked, the CWs found (all improper, where any), and a suggested comment in the table's style.

## Results

- **28 cases with s a prime power** p^a, gcd(n, p) = 1, under the multiplier p. In 8 of them the only
  CWs are improper (supported in a coset of a proper subgroup: stretched copies of smaller CWs).
- **380 cases with s not a prime power**, gcd(n, s) = 1, under McFarland multipliers. For 317 of these the
  orbit sizes alone can't make a support of size s^2 with sum s; the rest were searched exhaustively.

- **210 more cases** from Claude Sonnet 5.6's search (`results_lift.tsv`): no proper CW in any, and in 6 of them only
  improper ones. 121 are confirmed by a check independent of that search; the others depend on it alone.

No proper CW was found in any of them. Several hundred open cases remain beyond this search, mostly ones with more
than 78 usable orbits or with too many candidates.

## The argument

Write a first row as A = sum a_i x^i in Z[C_n], with A A^(-1) = k = s^2 and gcd(n, s) = 1.

**Multipliers.** If k = p^(2r), p is a multiplier of A (Arasu, Gordon and Zhang, *New nonexistence results on
circulant weighing matrices*, arXiv:1908.08447, Theorem 2.2). If s is not a prime power, every t lying in <p> (mod n)
for each prime p | s is a multiplier (McFarland; Theorem 4.1 there). For completeness, the argument, which uses only
gcd(n, k) = 1: since t lies in each decomposition group, the Galois automorphism sigma_t fixes every prime ideal over
every p | k in Q(zeta_n). So chi(A^(t)) and chi(A) generate the same ideal for every character chi. Their ratio is a
unit all of whose conjugates have absolute value 1, hence a root of unity. Then B = A^(t) A^(-1) / k has
roots of unity as character values, n B and k B are integral, so B is integral, B B^(-1) = 1, and B = +-x^g. Comparing
coefficient sums gives the sign +. These McFarland multipliers form a cyclic group M (a subgroup of <p1>); a CW
may have further multipliers outside M, which the search doesn't use.

**One translate per CW.** Let sigma(A) = sum i a_i (mod n). Then sigma(x^h A) = sigma(A) + h s, and gcd(s, n) = 1, so
exactly one translate C of A has sigma(C) = 0. For t in M, C^(t) = x^g C, and 0 = t sigma(C) = sigma(C^(t)) = g s,
so g = 0: C is fixed by M, and is constant on M's orbits. Up to sign (take the coefficient sum +s), every CW(n, k)
has exactly one representative that is a signed union of M-orbits with support k, sum s and sigma = 0. The search
enumerates all of these.

**Search.** Meet in the middle over the orbits (orbits longer than k are dropped). One half's assignments are tabled
by (support, sum, sigma, a hash of their fold mod m), and the other half is walked depth first and looks up the
complement for each valid fold. Each match's fold is then compared exactly with the valid fold it was looked up
for, so a hash collision is counted and skipped and can't hide a candidate. A *fold* mod m | n is b_j = sum of a_i
over i = j (mod m). It must be M-invariant, have |b_j| <= n/m, sum s, b b^(-1) = k and sum j b_j = 0 (mod m). The valid folds are listed beforehand for one m
(`folds.py`); an empty list settles a case at once. Every candidate is then folded mod each m | n below 64. Survivors
get the full autocorrelation, one shift per orbit of <M, -1>, which is valid because the candidate is M-invariant.
Every CW found is checked for properness.

## Checks

- An independent dynamic-programming count of the candidates each search should meet, for every case listed: plain
  counts for unkeyed runs (`check_counts.py`), and counts over each valid fold, with the folds re-listed by a
  separate enumerator, for keyed runs (`review/keyed_dp.py`, `review/mcf_check_cases.py`). The count has to equal the
  search's true matches (`candidates_checked` in `results.tsv`) exactly. Only cases whose counts match are listed.
  (Rows made before the exact fold comparison counted collisions among their matches. Their counts equal the DP's,
  so they had none.)
- Known cases reproduced: CW(57,49) (24 normalized CWs: Eades's 2 classes, 12 unit multiples each), CW(91,81) (24,
  2 classes), CW(273,256) (12, 1 class), CW(231,100) under McFarland multipliers (4), and the table's CW(969,49)
  entry. For CW(969,49) the search gives 28,262,160 normalized unions and 24 CWs, all improper: exactly a third of that entry's 84,786,480 and 72, since it keeps all
  three p-fixed translates (gcd(p - 1, n) = 3).
- All 87 stored CWs in the table with s a prime power coprime to n are fixed by p once translated to sigma = 0, and
  the search's check accepts each of the 83 whose orbits fit its codes (`test_known.py`; 4 have more than 78
  orbits). The 5 stored CWs with composite s coprime to n and M nontrivial (of order 5 or 15) are fixed by M once
  translated to sigma = 0 (`test_mcfarland.py`).
- Opus 5.6 counted every CW by brute force for 20 small (n, s) with s <= 4, n <= 21, and found n times the
  search's count each time. It also found one fault: a failed memory allocation in a worker thread could
  silently drop tasks. A result is now refused if any task reached no leaf, and every listed result was produced
  with that check in place (each row of `results.tsv` carries a hash of the code that produced it).

## A second search

Claude Sonnet 5.6 wrote `second-search/lift.cpp` on 29 December 2026 without this repository's search code, by a
different method. A CW folds onto a valid fold mod every divisor d of n, so the search solves the problem mod each
divisor in turn, lifting each solution mod d/p to the values above it mod d, and stops at a level with no solutions.
It uses the same multipliers and the same normalization (sum s, sigma = 0). Its own checks: at every level the leaves
met equal a dynamic-programming count made beforehand; every solution must fold onto one already found at each
smaller level; and on the table's settled cases with n <= 250 (1,308 of them) it agrees with the table and finds the
57 stored matrices (`known.py`). `second-search/README.md` is its author's account, and `run.sh` redoes everything.

- On the 408 cases of `results.tsv` it agrees in every case, down to the number of improper CWs in the 8 that have
  them.
- On 427 further open cases it finds no proper CW in 210 (6 with improper CWs only); 217 were over its budget. Its
  trail (`trail` in `results_lift.tsv`) gives the number of solutions at each level, up to multiplication by units.

Checks on the 210 that are independent of `lift.cpp`, by Claude Opus 5.5 (30 December 2026):

- `code/xfolds.py` lists every valid fold at a level of the trail directly, with no lifting: one value per orbit of M
  on Z_d, pruned by a table that counts the ways the remaining orbits can make each (sum, sum of squares). The leaves
  met must equal that table's count. It then counts the folds up to units mod d. At the level where the search found
  nothing, it finds nothing either in 108 cases (`checked_by_listing`); the others die at levels with more than
  40 orbits or more than 3e10 leaves. At every other level it could finish (1,622 of them, `data/xfolds_new.tsv`)
  its count equals the trail's. As a positive control, on the 21 settled cases with proper CWs among `known.out`,
  every level with at most 30 orbits equals the trail.
- `code/exact.py`, the search behind `results.tsv`, on the cases within its reach that the listing
  doesn't settle: of the 18 it tried it finished 14, and agrees in all of them (`checked_by_exact`; the other 4
  ran past an hour or needed a larger table). Each has its candidate count matched by the DP checks above (rows in
  `data/xcheck_exact_pp.jsonl` and `data/xcheck_mcf/`, rechecked as under Running it).

`results_lift.tsv` uses the same case key as `results.tsv`, CW(n, s) as in `cwm.json`; Sonnet's own files write
CW(n, s^2).

## Running it

Python 3 with numpy and numba. Fetch the table first:
`curl -sSLO https://raw.githubusercontent.com/dmgordo/circulant-weighing-matrices/main/cwm.json` (CC BY 4.0, Dan
Gordon) into `code/`, and run from there:

    python exact.py 969 7                 # CW(969, 49) under the multiplier 7
    python exact.py 239 6 --mult 2        # CW(239, 36) under McFarland multipliers, M = <2>
    python count_exact.py                 # prime-power cases and their raw candidate counts
    python composite_counts.py            # composite-s cases, their groups M and raw counts
    python run_exact.py 400 3600 12       # all prime-power cases (resumable); add "mcf" for the composite ones

To recheck the counts behind `results.tsv` (the search's own output is in `data/`):

    PYTHONPATH=. python review/keyed_dp.py ../data/exact_results.jsonl     # prime-power cases: "ok" per case
    PYTHONPATH=. python review/mcf_check_cases.py ../data                  # composite cases: "OK" per case

The same two commands with `../data/xcheck_exact_pp.jsonl` and `../data/xcheck_mcf` recheck exact.py's runs on
Sonnet 5.6's cases; `python xfolds.py ../second-search/new.tsv 40 3e10 1e8 8` redoes the fold listing.

A few cases build a table over the default limit of 1.2e8 entries (about 3 GB at the peak); `--table-max` allows
more. Cases with more than 78 usable orbits are out of reach of the 64-bit codes unless the orbit sizes or the folds
settle them first.

Contact: hello@studioquire.org.
