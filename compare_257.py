"""Compare GRID.csv at t/h 0.125 with the #257 grid (Warmbird/pcbcraft@878bb70f GRID.csv).

Usage: python3 compare_257.py path/to/257/GRID.csv
"""
import csv, sys

ref = {tuple(float(r[k]) for k in ("S", "K", "W/h", "t/h", "c/h")): r for r in csv.DictReader(open(sys.argv[1]))}
worst = {"Z0_fem": 0.0, "Z0_fem_bare": 0.0, "Z0_A": 0.0}
count = 0
for r in csv.DictReader(open("GRID.csv")):
    key = tuple(float(r[k]) for k in ("S", "K", "W/h", "t/h", "c/h"))
    if key not in ref:
        continue
    count += 1
    for col in worst:
        worst[col] = max(worst[col], abs(float(r[col]) / float(ref[key][col]) - 1))
print(f"{count} shared points; largest relative difference: " + ", ".join(f"{k} {100 * v:.4f}%" for k, v in worst.items()))
