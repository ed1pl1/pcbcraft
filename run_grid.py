"""Solve the extended grid. Usage: run_grid.py n out.csv t1 [t2 ...]"""
import csv, math, sys, time
import numpy as np
import fem

ETA0 = fem.ETA0


def hj(w, t, S, cov=None):
    """Port of PCBCraft crates/engine/src/board/impedance/microstrip.rs evaluate (h = 1)."""
    u = w
    coth = 1.0 / math.tanh(math.sqrt(6.517 * u))
    du_air = t / math.pi * math.log(1.0 + 4.0 * math.e / (t * coth * coth))
    du_sub = 0.5 * (1.0 + 1.0 / math.cosh(math.sqrt(S - 1.0))) * du_air
    ur = u + du_sub
    a = 1.0 + math.log((ur**4 + (ur / 52.0) ** 2) / (ur**4 + 0.432)) / 49.0 + math.log(1.0 + (ur / 18.1) ** 3) / 18.7
    b = 0.564 * ((S - 0.9) / (S + 3.0)) ** 0.053
    q = 0.5 * (1.0 + (1.0 + 10.0 / ur) ** (-a * b))
    perm = 1.0 + (S - 1.0) * q
    if cov is not None:
        K, c = cov
        perm += (K - 1.0) * (1.0 - q) * (1.0 - math.exp(-1.55 * (t + c)))
    f = 6.0 + (2.0 * math.pi - 6.0) * math.exp(-((30.666 / ur) ** 0.7528))
    za = ETA0 / (2 * math.pi) * math.log(f / ur + math.sqrt(1.0 + 4.0 / (ur * ur)))
    return za / math.sqrt(perm)


SS = [3.5, 4.2, 4.8]
KK = [3.0, 3.5, 4.2]
WW = [1.0, 1.5, 2.0, 3.0]
CC = [0.05, 0.125, 0.25]


def solve_all(w, t, c, n):
    """One mesh per (w, t, c): air once, bare per S, coated per (S, K)."""
    m = fem.Mesh(w, t, c, n)
    ca = m.cap(lambda sub, cov: np.ones_like(sub, dtype=float))
    res = []
    for S in SS:
        cb = m.cap(lambda sub, cov: np.where(sub, S, 1.0))
        for K in KK:
            cc = m.cap(lambda sub, cov: np.where(sub, S, np.where(cov, K, 1.0)))
            res.append((S, K, ETA0 / math.sqrt(ca * cc), ETA0 / math.sqrt(ca * cb), m.unknowns))
    return res


if __name__ == "__main__":
    n = float(sys.argv[1]); out = sys.argv[2]; ts = [float(x) for x in sys.argv[3:]]
    with open(out, "w", newline="") as fh:
        wr = csv.writer(fh)
        wr.writerow(["S", "K", "W/h", "t/h", "c/h", "n", "unknowns", "Z0_fem", "Z0_A", "err_A_%", "Z0_fem_bare", "Z0_HJ_bare", "err_HJbare_%"])
        for t in ts:
            for w in WW:
                for c in CC:
                    t0 = time.time()
                    for S, K, z, zb, unk in solve_all(w, t, c, n):
                        za = hj(w, t, S, (K, c)); zh = hj(w, t, S)
                        wr.writerow([S, K, w, t, c, n, unk, f"{z:.6f}", f"{za:.6f}", f"{100*(za-z)/z:+.4f}", f"{zb:.6f}", f"{zh:.6f}", f"{100*(zh-zb)/zb:+.4f}"])
                    fh.flush()
                    print(f"t={t} w={w} c={c} {time.time()-t0:.1f}s", flush=True)
