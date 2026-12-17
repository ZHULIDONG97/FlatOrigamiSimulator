# Flat Origami Simulator

MATLAB code for modeling origami, simulating folding and assessing the
rigidity of the resulting paths.

The code is designed for rigidity assessment of a numerically traced
folding path under a prescribed mountain-valley (MV) assignment, control
crease schedule, rotation increments, boundary conditions, and optional
symmetry constraints. It is not a general-purpose collision-aware origami
simulator.

## Method

Non-triangular panels are represented by prestressed planar tensegrity units.
Triangular panels reduce to conventional truss units. At each folding increment,
the nodal coordinates `X` are obtained by solving

```text
minimize    U(X)
subject to  theta_c(X) - theta_c_target = 0
            A_sym * theta_s(X) = 0
```

where `U` is the total member strain energy, `theta_c` contains the controlled
crease rotations, and `A_sym * theta_s = 0` represents optional rotation
symmetry constraints.

The simulation follows six steps.

1. Build the crease pattern and its tensegrity or truss representation.
2. Assemble the tangent stiffness and analytical crease-rotation Jacobian.
3. Compute a stiffness-corrected linear predictor for the next rotation
   increment.
4. Minimize strain energy with `fmincon` while enforcing the rotation
   constraints.
5. At the first increment, use the MV assignment in the predictor and impose
   crease-rotation sign constraints to select the intended folding branch.
6. Unwrap crease angles throughout the simulation and control additional
   creases at the terminal step to improve conditioning near the flat-folded
   singularity.

For the super-stable panel model, invariance of the total strain energy
is equivalent to exact panel rigidity. A computed path is classified as
rigid when the maximum absolute member strain
over all computed configurations satisfies `epsilon_max < 0.01%`.

## Code-to-method map

| File | Role |
| --- | --- |
| `Common/Strainenergy.m` | Strain-energy objective, analytical gradient, and optional displacement regularization |
| `Common/tangentStiff.m` | Tangent stiffness used by the linear predictor |
| `Common/RotationAngle.m` | Principal crease-rotation angles |
| `Common/RotationAngle_unwrap.m` | Continuous angle history across the `+/-pi` branch cut |
| `Common/TransformationD2R.m` | Analytical crease-rotation Jacobian |
| `Common/GeoCon_FF.m` | Controlled-rotation, symmetry, and optional MV-sign constraints |
| `Common/MVSignConstraint.m` | Rotation-sign inequalities used at branch selection |
| `Common/TransformationFixed.m` | Removal of prescribed nodal degrees of freedom |
| `Common/Drawpaper.m` | Folded-paper visualization |
| `Common/plotConfigurationHistory.m` | Replay of the computed folding sequence |

## Requirements

- MATLAB
- Optimization Toolbox (`fmincon`)

The Miura-ori and Mars workflows have been tested with MATLAB R2025b. Solver
options are defined in the individual example scripts so that tolerances,
algorithms, and iteration limits remain explicit and reproducible.

## Quick start

Open MATLAB and run an example from the project root.

```matlab
projectRoot = 'C:\path\to\FlatOrigamiSimulator';
cd(projectRoot);
run(fullfile('MiuraOri', 'MiuraFold.m'));
```

Each entry point adds the shared `Common` directory to the MATLAB path.
Constrained optimization is performed at every folding increment, so the larger
examples can take several minutes. Progress and strain energy are printed in
the Command Window.

## Examples

| Family | Entry point | Description |
| --- | --- | --- |
| Regular Miura-ori | `MiuraOri/MiuraFold.m` | Rigid 10 x 10 Miura-ori path |
| Perturbed Miura-ori | `MiuraOri/MiuraFoldRandomAllNodes.m` | Randomly perturbed, Kawasaki-projected pattern with a non-rigid intermediate path |
| Miura geometry generation | `MiuraOri/MiuraFlatFoldablePerturbationDemo.m` | Reproducible in-plane perturbation and Kawasaki projection diagnostic |
| Mars | `Mars/MarsModel.m`, `Mars/MarsFold.m` | Regular and perturbed tessellations with nonconvex panels |
| Square twist | `Squaretwist/Type1.m` to `Squaretwist/Type4.m` | Four valid MV assignments; Types 1-2 are non-rigid and Types 3-4 are rigid |
| Unclosed Kresling, Type 1 | `Kresling/RigidFold.m` | Two-stage rigid folding path |
| Unclosed Kresling, Type 2 | `Kresling/SymFold.m`, `Kresling/SymFoldVarlamda.m` | Symmetric folding with constant or staged regularization |
| Closed Kresling | `Kresling/ClosedKreslingModel.m`, `Kresling/ClosedKreslingFold.m` | Non-flat-foldable comparison that reproduces a bistable constrained-path energy response |
| Paper crane | `PaperCrane/PaperCraneModel.m`, `PaperCrane/PaperCraneSimulation.m` | Multi-stage folding sequence |

### Table 1 terminal crease controls

Run the paired comparison from the project root.

```matlab
run(fullfile('Table1','run_terminal_controls.m'))
```

For a single control schedule, run either of the following calls independently.

```matlab
addpath('Table1')
retained = verify_table1("retained"); % keep the preceding crease set
expanded = verify_table1("expanded"); % prescribe additional signed targets
```

Both schedules start at the same penultimate state for each case. The solver
recomputes the final linear predictor and nonlinear corrector, then measures
the largest absolute deviation from 180 degrees over **all** internal creases.
The default paired run also tests 65 controlled creases on each Mars pattern.

The two CSV files in `Table1/results/` give the [paired errors and individual
solver diagnostics](Table1/README.md). The input file contains no terminal
solutions. To trace Mars from the unfolded state, use the example below.

### Mars

Run the folding example from the project root.

```matlab
run(fullfile('Mars','MarsFold.m'))
```

Set `pattern` at the top of the script to `"regular"` or `"perturbed"`.
The two JSON files contain planar coordinates, boundary edges, creases
and MV signs. The regular pattern is adapted from Fig. 20(a) of
[Evans et al. (2015)](https://doi.org/10.1098/rsos.150067). The perturbed
pattern has a free boundary during projection onto Kawasaki's condition.

`MarsModel` checks the super-stability of each polygonal panel. The SQP
solver controls crease 83 for the first 29 increments. Set `terminalMode`
in `MarsFold.m` to choose the controls at increment 30.

| Mode | Controlled creases |
| --- | --- |
| `"retained"` | The central crease (83) only |
| `"rim65"` | Crease 83 and the 64 creases between triangular and non-triangular panels |
| `"expanded"` | All 168 interior creases (default) |

The script reports the maximum terminal error in degrees. Triangulation
of the larger faces is only for display.

### Miura-ori perturbation

Run the function-based diagnostic from the project root.

```matlab
addpath(fullfile(projectRoot, 'MiuraOri'));
report = MiuraFlatFoldablePerturbationDemo( ...
    'seed', 20260619, ...
    'perturbationScale', 0.02);
```

The returned `report` contains the Kawasaki residual, projection iteration
count, exit flag, and displacement statistics. It does not run the nonlinear
folding simulation.

## Outputs

The interactive folding examples keep their results in the MATLAB workspace.
The Table 1 scripts also write CSV files under `Table1/results/`.
Depending on the example, the principal variables are:

- `XYZ_iter`: converged nodal coordinates at each folding increment
- `rotangle_iter`: continuous crease-rotation history
- `energy`: strain-energy history
- `exitflag_iter`: `fmincon` exit flag for each increment

Square-twist examples collect the equivalent values in `result`. The interactive examples
replay the folding sequence and plot the energy history after the numerical
solve. They do not write result files, images, or animations by default.

## Numerical implementation notes

- Objective and constraint gradients are supplied analytically to `fmincon`.
- The Miura-ori scripts use the interior-point algorithm with the L-BFGS
  Hessian approximation.
- `GeoCon_FF` requests Jacobian rows only for active controlled, symmetry, and
  MV-sign constraints.
- `TransformationD2R(..., creaseRows)` assembles those rows directly as a sparse
  matrix with 12 local derivatives per crease. The original six-argument call
  retains the full dense Jacobian required by the predictor's `pinv` and `null`
  operations.
- Mars applies MV-sign inequalities for the first three increments.
  Other examples that use these inequalities apply them at the first increment.
- Additional terminal controls can reduce fold-angle errors. The effect
  depends on the selected creases and the symmetry constraints.

## Scope and limitations

- The result describes one locally traced path under the specified MV
  assignment and controls; it does not enumerate every possible folding path.
- A non-rigid path does not prove that no other rigid path exists.
- Paper self-intersection and collision are not enforced.
- Control-crease selection is prescribed rather than automatic.
- Nonconvex panels require explicit verification of the super-stability
  conditions, as illustrated by the Mars example.
- The closed Kresling case lies outside the main flat-foldable rigidity
  assessment and is included as an energy-response comparison.
