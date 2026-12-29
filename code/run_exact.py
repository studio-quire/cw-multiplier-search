"""Run exact.py over the open prime-power cases, easiest first (exact_counts.json, from count_exact.py), each in its
own process with a time limit. Resumable: cases already in exact_results.jsonl or exact_skipped.tsv are passed over.

python run_exact.py [MAX_CASES] [TIMEOUT_S] [THREADS] [mcf|pp] [CUTOFF | LIST.json]
LIST.json: only these cases, [[n, s], ...], in the usual order.
With CUTOFF: only cases in reach_est.json (from reach_est.py) whose size estimate max(walk/30, table) is at most
CUTOFF, smallest first (cases whose halves can't fit 39 orbits each are left out).
With "mcf": the open composite-s cases of composite_counts.json, each under its McFarland multiplier group
(exact.py --mult G), into exact_results_mcf.jsonl and exact_skipped_mcf.tsv.
Run it behind tools/idle.py.
"""
import json, os, subprocess, sys, time

HERE = os.path.dirname(os.path.abspath(__file__))
MCF = len(sys.argv) > 4 and sys.argv[4] == "mcf"
RES = os.path.join(HERE, "exact_results_mcf.jsonl" if MCF else "exact_results.jsonl")
SKIP = os.path.join(HERE, "exact_skipped_mcf.tsv" if MCF else "exact_skipped.tsv")

max_cases = int(sys.argv[1]) if len(sys.argv) > 1 else 10 ** 9
timeout = float(sys.argv[2]) if len(sys.argv) > 2 else 1800
threads = sys.argv[3] if len(sys.argv) > 3 else "12"

done = set()
if os.path.exists(RES):
    for line in open(RES):
        done.add(json.loads(line)["case"])
if os.path.exists(SKIP):
    for line in open(SKIP):
        done.add(line.split("\t")[0])

if MCF:  # (count, n, s, g, |M|, orbits)
    cases = [(r[0], r[1], r[2], r[3], r[5]) for r in json.load(open(os.path.join(HERE, "composite_counts.json")))]
else:  # (count, n, s, p, orbits)
    cases = json.load(open(os.path.join(HERE, "exact_counts.json")))
cases.sort(key=lambda r: r[0] / r[1])
if len(sys.argv) > 5 and sys.argv[5].endswith(".json"):
    want = {tuple(x) for x in json.load(open(os.path.join(HERE, sys.argv[5])))}  # [[n, s], ...]
    cases = [c for c in cases if (c[1], c[2]) in want]
elif len(sys.argv) > 5:
    cutoff = float(sys.argv[5])
    est = json.load(open(os.path.join(HERE, "reach_est.json")))  # (est, walk, table, n, s, g, mcf, orbits)
    order = {(r[3], r[4]): r[0] for r in est if r[6] == MCF and 0 < r[0] <= cutoff}
    cases = sorted((c for c in cases if (c[1], c[2]) in order), key=lambda c: order[(c[1], c[2])])
env = dict(os.environ, NUMBA_NUM_THREADS=threads)
ran = 0
for count, n, s, p, norb in cases:
    key = f"CW({n},{s})"
    if key in done:
        continue
    if ran >= max_cases:
        break
    ran += 1
    t0 = time.time()
    print(f"{time.strftime('%H:%M:%S')} {key} p={p} orbits={norb} raw={count:.3g}", flush=True)
    try:
        r = subprocess.run([sys.executable, os.path.join(HERE, "exact.py"), str(n), str(s), "--out", RES]
                           + (["--mult", str(p)] if MCF else []),
                           env=env, capture_output=True, text=True, timeout=timeout)
        out = (r.stdout.strip().splitlines() or [""])[-1]
        if r.returncode != 0:
            why = (r.stderr.strip().splitlines() or r.stdout.strip().splitlines() or ["?"])[-1][:200]
            open(SKIP, "a").write(f"{key}\terror\t{why}\n")
            print("   error:", why, flush=True)
        else:
            res = json.loads(out)
            print(f"   {time.time() - t0:.0f}s normalized={res['normalized']} fold_pass={res['fold_pass']} "
                  f"cws={res['cws']} PROPER={res['proper']}", flush=True)
    except subprocess.TimeoutExpired:
        open(SKIP, "a").write(f"{key}\ttimeout\t{timeout:.0f}\n")
        print(f"   timeout after {timeout:.0f}s", flush=True)
print("done", flush=True)
