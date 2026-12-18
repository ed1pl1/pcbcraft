import csv, sys, time
import run_grid as R
out = csv.writer(open("conv_n8.csv", "w", newline=""))
out.writerow(["S","K","W/h","t/h","c/h","Z0_n8","Z0_bare_n8"])
for (w, c) in [(1.0, 0.25), (3.0, 0.25), (1.0, 0.05)]:
    t0 = time.time()
    for S, K, z, zb, unk in R.solve_all(w, 0.4, c, 8):
        out.writerow([S, K, w, 0.4, c, f"{z:.6f}", f"{zb:.6f}"])
    sys.stdout.flush(); print(w, c, time.time() - t0, flush=True)
