# Final-increment crease controls

From the repository root, run the two schedules together with MATLAB and
Optimization Toolbox. The scripts were tested with MATLAB R2025b.

```matlab
run(fullfile('Table1','run_terminal_controls.m'))
```

To solve either schedule independently, choose one of the two calls below.

```matlab
addpath('Table1')
retained = verify_table1("retained");
expanded = verify_table1("expanded");
```

For each comparison, the two solves start at identical nodal coordinates
and unwrapped crease angles. Each solve computes a new linear predictor
and corrects it with `fmincon`. A retained crease still advances to its
signed target of `+pi` or `-pi`. The expanded set prescribes additional
rotations at the same increment.

## Control sets

Counts refer to internal creases. The indices in `ControlIDs` refer to
the rows of `iRotation`. Kinematic symmetry equations are counted separately.

| Case | Retained | Expanded | Set used for the paper path |
| --- | ---: | ---: | --- |
| SV1 and SV2, both folding directions | 1 | 2 | Expanded |
| MiuraRegular and MiuraPerturbed | 1 | 90 | Expanded |
| MarsOriginal and MarsPerturbed | 1 | 168 | Expanded |
| ST1 and ST2 | 4 | 12 | Retained |
| ST3 and ST4 | 1 | 4 | Expanded |
| K1, unclosed Kresling | 69 | 93 | Retained |
| K2, unclosed Kresling | 36 | 60 | Expanded |

The paired run includes an extra `rim65` check for each Mars model.
The [selector](../Mars/marsTerminalControls.m) adds the 64 creases
between triangular and non-triangular panels to crease 83. The remaining
103 internal creases have no direct rotation target. The same three
options are available in [MarsFold.m](../Mars/MarsFold.m) for full paths.

For K2, the retained run keeps the 22 horizontal symmetry equations.
The expanded run replaces them with 24 direct horizontal crease targets.
The maximum error can increase on uncontrolled creases. The K2 input
comes from the path with a penalty of 10,000 through increment 54 and
zero thereafter. The reference calculation used six MATLAB threads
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
- `results/terminal_runs.csv` gives the individual solves, including
  the two 65-crease checks. `EtaDeg` is the maximum of
  `abs(abs(theta) - pi)` in degrees over all internal creases.
  `WrongMV` counts terminal sign mismatches. `Flag`, `Iter`, `Opt`,
  `Viol` and `Tol` report the exit flag, iterations, first-order
  optimality, constraint violation and constraint tolerance.
- Single-schedule runs write `results/terminal_retained.csv` or
  `results/terminal_expanded.csv`. Each run recomputes only the last
  increment. Earlier path strains and planarity indices are unchanged.
