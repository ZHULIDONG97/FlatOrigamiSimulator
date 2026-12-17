# Final-increment crease controls

From the repository root, run the two schedules together with MATLAB and
Optimization Toolbox. The scripts were tested with MATLAB R2025b.

```matlab
run(fullfile('Table1','run_terminal_controls.m'))
```

To solve either schedule independently, choose one of the two calls below.

```matlab
addpath('Table1')
reduced = verify_table1("reduced");
expanded = verify_table1("expanded");
```

For each comparison, the two solves start at identical nodal coordinates
and unwrapped crease angles. Each solve computes a new linear predictor
and corrects it with `fmincon`. Both sets prescribe the signed terminal
angles of their selected creases. The expanded set reproduces the
reference path. "Reduced" describes the smaller set at the final
increment. It can differ from the set used at the preceding increment.

## Control sets

Indices are one-based rows of `iRotation`. The counts exclude symmetry
equations. Only the last increment changes between the two solves.

| Case | Reduced | Expanded |
| --- | --- | --- |
| SV1 and SV2, both directions | 1 crease (1) | 2 creases (1, 2) |
| MiuraRegular and MiuraPerturbed | 1 crease (136) | 90 creases (91–180) |
| MarsOriginal and MarsPerturbed | 1 crease (83) | 65 creases (83 plus the 64 rim creases) |
| ST1 through ST4 | 1 crease (12) | 4 central creases (9–12) |
| K1 | 36 diagonal creases (58–93) | 69 diagonal and vertical creases (25–93) |
| K2 | 36 diagonal creases (58–93) with 22 symmetry equations | 38 creases (58–93, 1 and 2) with the same 22 symmetry equations |

For Mars, a rim crease separates a triangular panel from a non-triangular
panel. [marsTerminalControls](../Mars/marsTerminalControls.m) finds these
creases from the mesh. For the supplied models the indices are 1–16,
18–25 and 27–66. The central crease is separate.

For ST1 and ST2, the first 49 increments use all four central creases.
The comparison releases three of them only at increment 50. Crease 12
is model edge 24, the same single control used for ST3 and ST4.
For K1, the first 99 increments follow the original two-stage path.
The reduced solve releases 33 vertical controls at increment 100.
For K2, increments 1–99 control the 36 zigzag creases. Eleven equations
per horizontal row enforce equal rotations within that row. Both terminal
solves retain these 22 equations. The expanded solve adds the first crease
of each horizontal row (model edges 2 and 3). The reference path uses a
penalty of 10,000 through increment 54 and zero thereafter.

The [K2 demo](../Kresling/SymFoldVarlamda.m) builds the strip and runs all
100 increments with [the scaled path solver](solveKreslingType2.m). The
last step uses 38 direct controls and 22 symmetry equations.

The reference calculation used six MATLAB threads
for K2 and one for the other cases. Solver versions and thread counts
can affect the terminal errors near a singular state.

## Inputs and outputs

- `penultimate.mat` contains 14 starting states for 12 flat-folding
  cases, including two directions for each single vertex. It stores
  geometry, supports, MV targets, applicable symmetry equations and
  the last converged state before the final increment. Mars geometry
  is rebuilt from the JSON models in [Mars](../Mars). Closed Kresling
  has no flat-folding target and is excluded.
- `results/table1_paired.csv` gives the two control counts and maximum
  errors in degrees. For each single vertex, each column reports the
  larger error over its two directions. Values retain full precision
  before the display rounding used in Table 1.
- `results/terminal_runs.csv` gives the individual solves, with
  28 runs across 14 pairs. `EtaDeg` is the maximum of
  `abs(abs(theta) - pi)` in degrees over all internal creases.
  `WrongMV` counts terminal sign mismatches. `Flag`, `Iter`, `Opt`,
  `Viol` and `Tol` report the exit flag, iterations, first-order
  optimality, constraint violation and constraint tolerance. `Passed` also
  requires correct MV signs. If an ST1 or ST2 single-crease run fails,
  the paired CSV displays a dash and the MATLAB table uses `NaN`.
  The individual diagnostics retain the numerical result for inspection.
- Single-schedule runs write `results/terminal_reduced.csv` or
  `results/terminal_expanded.csv`. Each run recomputes only the last
  increment. Earlier path strains and planarity indices are unchanged.

For compatibility, `"retained"` selects the reduced run and Mars accepts
`"rim65"` as an alias for `"expanded"`. The Mars default now uses 65 creases.
