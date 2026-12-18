"""2-D quasi-static microstrip solver: P1 triangles on a graded tensor mesh, half-section.

Lengths in units of substrate height h. Ground plane y=0, outer box at `box` (x and y) at 0 V,
symmetry plane x=0 (natural Neumann). Rectangular strip x in [0, w/2], y in [1, 1+t] at 1 V.
Planar cover: y in [1, 1+t+c] across full width, Dk K. Substrate y in [0, 1], Dk S.
Z0 = eta0 / sqrt(C_air' * C'), C' = C/eps0 = 2 * v^T K v (half-section doubled).
"""
import numpy as np
import scipy.sparse as sp
import scipy.sparse.linalg as spl

ETA0 = 376.730313412


def graded(lo, hi, keys, d0, growth, dmax):
    """Nodes on [lo, hi] including every key point, spacing d0 at keys growing linearly."""
    keys = sorted(set([lo, hi] + [k for k in keys if lo <= k <= hi]))
    size = lambda x: min(dmax, min(d0 + (growth - 1.0) * abs(x - k) for k in keys))
    out = [lo]
    for a, b in zip(keys[:-1], keys[1:]):
        xs = [a]
        x = a
        while True:
            s = size(x)
            # keep symmetric: also bounded by distance to b
            s = min(s, d0 + (growth - 1.0) * (b - x)) if b - x > 0 else s
            if x + s >= b - 0.3 * s:
                break
            x += s
            xs.append(x)
        xs.append(b)
        xs = np.array(xs)
        # rescale to land exactly on b
        xs = a + (xs - a) * (b - a) / (xs[-1] - a)
        out.extend(xs[1:].tolist())
    return np.array(out)


class Mesh:
    def __init__(self, w, t, c, n=1.0, box=128.0):
        d0 = 0.01 / n
        g = 1.0 + 0.12 / n
        dmax = 16.0 / n
        hw = w / 2.0
        xs = graded(0.0, box, [0.0, hw], d0, g, dmax)
        ys = graded(0.0, box, [0.0, 1.0, 1.0 + t, 1.0 + t + c], d0, g, dmax)
        nx, ny = len(xs), len(ys)
        X, Y = np.meshgrid(xs, ys, indexing="ij")
        idx = np.arange(nx * ny).reshape(nx, ny)
        i0 = idx[:-1, :-1].ravel(); i1 = idx[1:, :-1].ravel(); i2 = idx[1:, 1:].ravel(); i3 = idx[:-1, 1:].ravel()
        tris = np.concatenate([np.stack([i0, i1, i2], 1), np.stack([i0, i2, i3], 1)])
        px, py = X.ravel(), Y.ravel()
        tx, ty = px[tris], py[tris]
        cy = ty.mean(1)
        x1, x2, x3 = tx.T; y1, y2, y3 = ty.T
        det = (x2 - x1) * (y3 - y1) - (x3 - x1) * (y2 - y1)
        area = 0.5 * np.abs(det)
        b = np.stack([y2 - y3, y3 - y1, y1 - y2], 1) / det[:, None]
        cc = np.stack([x3 - x2, x1 - x3, x2 - x1], 1) / det[:, None]
        self.local = (b[:, :, None] * b[:, None, :] + cc[:, :, None] * cc[:, None, :]) * area[:, None, None]
        self.rows = np.repeat(tris, 3, 1).ravel(); self.cols = np.tile(tris, (1, 3)).ravel()
        strip = (px <= hw + 1e-12) & (py >= 1.0 - 1e-12) & (py <= 1.0 + t + 1e-12)
        ground = (py <= 1e-12) | (py >= box - 1e-9) | (px >= box - 1e-9)
        self.fixed = strip | ground
        self.free = ~self.fixed
        self.vfix = np.where(strip, 1.0, 0.0)
        self.N = nx * ny
        self.sub = cy < 1.0
        self.cov = cy < 1.0 + t + c
        self.unknowns = int(self.free.sum())

    def cap(self, epsfn):
        eps = epsfn(self.sub, self.cov)
        K_ = sp.coo_matrix(((self.local * eps[:, None, None]).ravel(), (self.rows, self.cols)), shape=(self.N,) * 2).tocsr()
        Kff = K_[self.free][:, self.free]
        rhs = -K_[self.free][:, self.fixed] @ self.vfix[self.fixed]
        v = self.vfix.copy()
        v[self.free] = spl.spsolve(Kff.tocsc(), rhs)
        return 2.0 * v @ (K_ @ v)


def solve(w, t, c=None, S=4.2, K=3.5, n=1.0, box=128.0, cover=True):
    """Return dict with Z0 (coated or bare depending on cover), Z0 bare, eps_eff."""
    d0 = 0.01 / n
    g = 1.0 + 0.12 / n
    dmax = 2.0 / n * 8
    hw = w / 2.0
    xkeys = [0.0, hw]
    ykeys = [0.0, 1.0, 1.0 + t]
    if c is not None:
        ykeys.append(1.0 + t + c)
    xs = graded(0.0, box, xkeys, d0, g, dmax)
    ys = graded(0.0, box, ykeys, d0, g, dmax)
    nx, ny = len(xs), len(ys)
    X, Y = np.meshgrid(xs, ys, indexing="ij")
    idx = np.arange(nx * ny).reshape(nx, ny)
    # two triangles per cell
    i0 = idx[:-1, :-1].ravel(); i1 = idx[1:, :-1].ravel(); i2 = idx[1:, 1:].ravel(); i3 = idx[:-1, 1:].ravel()
    tris = np.concatenate([np.stack([i0, i1, i2], 1), np.stack([i0, i2, i3], 1)])
    px, py = X.ravel(), Y.ravel()
    tx, ty = px[tris], py[tris]
    cx, cy = tx.mean(1), ty.mean(1)
    # gradients of P1 basis
    x1, x2, x3 = tx.T; y1, y2, y3 = ty.T
    det = (x2 - x1) * (y3 - y1) - (x3 - x1) * (y2 - y1)
    area = 0.5 * np.abs(det)
    b = np.stack([y2 - y3, y3 - y1, y1 - y2], 1) / det[:, None]
    cc = np.stack([x3 - x2, x1 - x3, x2 - x1], 1) / det[:, None]
    local = (b[:, :, None] * b[:, None, :] + cc[:, :, None] * cc[:, None, :]) * area[:, None, None]
    rows = np.repeat(tris, 3, 1).ravel(); cols = np.tile(tris, (1, 3)).ravel()

    in_strip_node = (px <= hw + 1e-12) & (py >= 1.0 - 1e-12) & (py <= 1.0 + t + 1e-12)
    ground = (py <= 1e-12) | (py >= box - 1e-9) | (px >= box - 1e-9)
    fixed = in_strip_node | ground
    vfix = np.where(in_strip_node, 1.0, 0.0)
    free = ~fixed

    def cap(eps):
        K_ = sp.coo_matrix(((local * eps[:, None, None]).ravel(), (rows, cols)), shape=(nx * ny,) * 2).tocsr()
        Kff = K_[free][:, free]
        rhs = -K_[free][:, fixed] @ vfix[fixed]
        v = vfix.copy()
        v[free] = spl.spsolve(Kff.tocsc(), rhs)
        return 2.0 * v @ (K_ @ v)

    sub = cy < 1.0
    eps_air = np.ones_like(cx)
    eps_bare = np.where(sub, S, 1.0)
    ca = cap(eps_air)
    cb = cap(eps_bare)
    out = {"Z0_bare": ETA0 / np.sqrt(ca * cb), "unknowns": int(free.sum()), "Z0_air": ETA0 / ca}
    if c is not None:
        eps_cov = np.where(sub, S, np.where(cy < 1.0 + t + c, K, 1.0))
        cc_ = cap(eps_cov)
        out["Z0"] = ETA0 / np.sqrt(ca * cc_)
    return out


if __name__ == "__main__":
    import sys, time
    n = float(sys.argv[1]) if len(sys.argv) > 1 else 1.0
    t0 = time.time()
    r = solve(1.0, 0.125, 0.25, S=4.8, K=4.2, n=n)
    print(n, r, time.time() - t0)
    print("ref Z0_fem 59.385054 (n256 59.3987), bare 64.767706")
