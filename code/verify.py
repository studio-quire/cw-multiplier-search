"""Independent check of a found CW: build the full circulant matrix and test W W^T = k I; check properness and
the database's status for the case. python verify.py [found.jsonl]"""
import json, math, sys
import numpy as np

db = json.load(open("cwm.json", encoding="utf-8"))
for line in open(sys.argv[1] if len(sys.argv) > 1 else "found.jsonl"):
    f = json.loads(line)
    n, s = f["c"]["n"], f["c"]["s"]
    k = s * s
    P, N = f["P"], f["N"]
    row = np.zeros(n, dtype=np.int64)
    row[P] = 1
    row[N] = -1
    W = np.array([np.roll(row, i) for i in range(n)])
    ok = np.array_equal(W @ W.T, k * np.eye(n, dtype=np.int64))
    S = sorted(P + N)
    g = n
    for x in S:
        g = math.gcd(g, x - S[0])
    status = db.get(f"CW({n},{s})", {}).get("status")
    print(f"CW({n},{k}) |P|={len(P)} |N|={len(N)} WW^T=kI: {ok}  proper: {g == 1}  database: {status}")
