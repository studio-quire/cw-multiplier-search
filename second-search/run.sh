#!/bin/sh
# Re-runs every case list. Needs Gordon's cwm.json here (not kept; CC BY 4.0):
#   curl -sSLO https://raw.githubusercontent.com/dmgordo/circulant-weighing-matrices/main/cwm.json
set -e
g++ -O3 -march=native -std=c++17 -static -pthread lift.cpp -o lift.exe
python -I known.py make 250
./lift.exe --budget 3e8 < known.cases > known.out
python -I known.py check known.out
./lift.exe --budget 5e9 < theirs.cases > theirs.out
grep TOOBIG theirs.out | awk '{print $1, $2}' > big.cases
./lift.exe --budget 3e10 < big.cases > big.out
./lift.exe --budget 3e8 < rest.cases > rest.out
python -I report.py
