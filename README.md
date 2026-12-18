# Thick-copper microstrip grid: estimate vs 2-D field solution (#1657)

This branch holds data and the scripts that produced it. Nothing in it builds or runs in CI.

It extends the #257 comparison grid (Warmbird/pcbcraft@878bb70f) to thick copper on thin
dielectric, t/h 0.2 to 0.4, for tangency-labs/pcbcraft#1657. Column meanings and the error
definition follow the #257 README.

| File | What it is |
|---|---|
| `GRID.csv` | 432 points: the #257 axes at t/h 0.125 (overlap check), 0.2, 0.3 and 0.4 |
| `CONVERGENCE.csv` | 27 points at t/h 0.4 solved again on a mesh twice as fine |
| `fem.py` | the 2-D quasi-static P1 FEM solver |
| `run_grid.py` | solves the grid; contains a float port of the Rust estimator (`hj`) |
| `convergence.py` | the refinement check |
| `compare_257.py` | compares the t/h 0.125 rows with the #257 `GRID.csv` |

Run with Python 3 and NumPy/SciPy, for example
`uv run --with numpy --with scipy python run_grid.py 4 GRID.csv 0.125 0.2 0.3 0.4`.

## Grid

S ∈ {3.5, 4.2, 4.8}, K ∈ {3.0, 3.5, 4.2}, W/h ∈ {1, 1.5, 2, 3}, c/h ∈ {0.05, 0.125, 0.25} and
t/h ∈ {0.125, 0.2, 0.3, 0.4}. All lengths are in units of the substrate height h; the planar
cover top is at h + t + c.

`err_A_% = 100 × (Z0_A − Z0_fem) / Z0_fem`, and `err_HJbare_%` likewise against `Z0_fem_bare`.

## Agreement with #257

At t/h 0.125 the 108 points are shared with the #257 grid. `python3 compare_257.py
<#257 GRID.csv>` gives:

- `Z0_fem`: largest relative difference 0.0232%;
- `Z0_fem_bare`: 0.0237%;
- `Z0_A`: 0.0000% (the estimator port matches the #257 reference script to its printed digits).

The worst #257 point (4.8, 4.2, 1, 0.125, 0.25) is 59.3987 Ω here, against 59.385054 Ω at the
#257 n=128 mesh and 59.3987 Ω at its n=256 mesh.

## Results

Worst estimate error per W/h and t/h (coated; position as S, K, c/h), and the largest bare error:

| t/h | W/h 1 | W/h 1.5 | W/h 2 | W/h 3 | bare, any W/h |
|---:|---:|---:|---:|---:|---:|
| 0.125 | +1.97% (4.8, 4.2, 0.25) | +1.00% (4.8, 4.2, 0.125) | +0.56% (4.8, 3.0, 0.125) | −0.81% (3.5, 4.2, 0.25) | 0.08% |
| 0.2 | +2.13% (4.8, 4.2, 0.25) | +1.04% (4.8, 3.5, 0.25) | +0.53% (4.8, 3.0, 0.125) | −0.98% (3.5, 4.2, 0.25) | 0.05% |
| 0.3 | +2.30% (4.8, 4.2, 0.25) | +1.12% (4.8, 3.5, 0.25) | +0.55% (4.8, 3.0, 0.25) | −1.16% (3.5, 4.2, 0.25) | 0.13% |
| 0.4 | +2.45% (4.8, 4.2, 0.25) | +1.19% (4.8, 3.5, 0.25) | +0.57% (4.8, 3.0, 0.25) | −1.29% (3.5, 4.2, 0.25) | 0.22% |

The error grows smoothly with t/h; the largest is at the same W/h 1 corner as on #257.

The #1657 example (h 99.4 µm, t 35 µm, Dk 4.1, w 0.16 mm; W/h 1.61, t/h 0.352), solved alone on
the same mesh: bare FEM 52.436 Ω, estimate 52.359 Ω (−0.15%); with a 20 µm Dk 3.8 cover, FEM
48.223 Ω, estimate 48.547 Ω (+0.67%).

## FEM method

- 2-D quasi-static and lossless, on the symmetric half-section; the symmetry plane is a natural
  (Neumann) boundary.
- P1 triangles, two per cell of a graded tensor mesh. The lines x = w/2, y = h, y = h + t and
  y = h + t + c are mesh lines. Spacing is 0.01 h / n on those lines and grows linearly with
  distance at rate 0.12 / n, up to 16 h / n.
- The ground plane and the outer box at 128 h are at 0 V, as on #257. The rectangular strip is at
  1 V.
- C = 2 ε0 vᵀKv; Z0 = 1 / (c0 √(C_air · C)), with air, bare and coated solved on one mesh.
- `GRID.csv` uses n = 4: 355,000 to 415,000 unknowns.

`n` here is this solver's grading parameter, not the #257 n.

## `CONVERGENCE.csv`

27 points at t/h 0.4: W/h 1 with c/h 0.05 and 0.25, and W/h 3 with c/h 0.25, each at all nine
(S, K). They include the worst estimate error of the grid. Each was solved again at n = 8
(about 1.4 million unknowns).

- Largest coated change: +0.0106% (0.0060 Ω); largest bare change: under 0.02%.
- At the worst point (4.8, 4.2, 1, 0.4, 0.25) the estimate error goes from +2.4454% at n = 4 to
  +2.4360% at n = 8.

As on #257, this checks resolution at a fixed box size, not open-boundary error, and there is
no Richardson extrapolation. The figures are sampled observations, not a bound over the
continuous domain.
