# Flat Origami Simulator

MATLAB research code for tracing and assessing folding paths of flat-foldable
origami. The implementation accompanies the manuscript:

> Lidong Zhu and Jingyao Zhang, "An Optimization-based Path-tracing Framework
> for Rigidity Assessment of Flat-foldable Origami with Flat-state
> Singularities," revised manuscript, December 2026.

The code is designed for rigidity assessment of a numerically traced
folding path under a prescribed mountain-valley (MV) assignment, control
crease schedule, rotation increments, boundary conditions, and optional
symmetry constraints. It is not a general-purpose collision-aware origami
simulator.

## Reproduce the manuscript

Use MATLAB R2025b with Optimization Toolbox. From the repository root, run

```matlab
run(fullfile('Paper','run_paper_examples.m'))
```

The script reads the [initial models](Paper/models/) and recomputes the 13
paths in Table 1. It writes the 820 increment records to `table1_by_step.csv`
and the path metrics to `table1_summary.csv` in a new directory under
`Paper/results/Table1/`. The console prints the full path. No previous
simulation results are needed.

For Tables 2–4, start in the repository root and run

```matlab
cd Paper
comparison = run_comparison();             % Table 2
[tolerances, prestress] = run_sweeps();    % Tables 3 and 4
```

| Table | Cases and calculation | Files under `Paper/results/` |
| --- | --- | --- |
| 1 | Two degree-4 single-vertex cases, two Miura-ori patterns, two Mars patterns, four square twists and three Kresling cases | `Table1/<run>/table1_summary.csv` and `table1_by_step.csv` |
| 2 | Form finding and constrained optimization on regular Miura-ori and square twists 1, 3 and 4 | `Comparison/<run>/comparison.csv` |
| 3 | Eight pairs of optimality and constraint tolerances for each Miura-ori pattern | `Sensitivity/<run>/tolerances.csv` |
| 4 | Six prestress levels for each Miura-ori pattern at fixed axial rigidity | `Sensitivity/<run>/prestress.csv` |

The scripts restore the prior thread count and search path on return.
The timing comparison uses one MATLAB thread, discards a warm-up and
reports the median of three runs. Timings depend on the computer and its workload.
The CSV strain and planarity columns are percentages. Terminal angle errors
are in degrees. The closed Kresling has no flat-folded target.

### Numerical models

- [Scaled corrector](Paper/Table1/Common/scaledFoldCorrector.m) uses
  dimensionless variables and a shifted energy. The interior-point runs
  use an analytical Lagrangian Hessian.
- [Single vertex](Paper/Table1/run_single_vertex_table1.m) traces each
  assignment in two directions, with 50 steps per direction.
- [Miura-ori](Paper/Table1/run_table1_miura.m) loads the regular and
  perturbed meshes, supports, prestress and crease assignments.
- [Mars](Paper/Mars/BuildEvans20Model.m) uses numerical crease patterns
  adapted from Evans et al. (2015), Fig. 20(a). The perturbed model has a
  free boundary during projection. Both paths use SQP and impose MV signs
  for the first three increments.
- [Square twist](Paper/Table1/solveSquareTwistND.m) uses the same timed
  solver in Tables 1 and 2. The per-step timings exclude the Hessian check.
- [Kresling](Paper/Table1/run_table1_kresling.m) uses `K + 2*lambda*I` for
  the penalized predictor. In unclosed Type 2, `lambda = 10000` for steps
  1–54 and zero for steps 55–100. This case uses the session's initial
  thread count. With R2025b, the six-thread reference run gave a terminal
  angle error of 0.881° and the single-thread run gave 0.872°. Roundoff
  near the penalty switch can change the iteration count. Both runs
  gave a peak strain of 7.85%.

The original interactive examples remain in the top-level folders.
Use the `Paper` entry points for the revised manuscript. They select the
matching solver functions, so there is no need to add the whole repository
to the MATLAB path.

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

The numerical workflow follows six steps.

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

For the super-stable panel model used in the manuscript, invariance of the total
strain energy is equivalent to exact panel rigidity. The manuscript classifies
a computed path as rigid when the maximum absolute member strain
over all computed configurations satisfies `epsilon_max < 0.01%`.

## Interactive examples and original implementation

### Code-to-method map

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

### Requirements

- MATLAB
- Optimization Toolbox (`fmincon`)

The current Miura-ori workflow has been validated with MATLAB R2025b. Solver
options are defined in the individual example scripts so that tolerances,
algorithms, and iteration limits remain explicit and reproducible.

### Quick start

Open MATLAB and run an entry-point script from the project root:

```matlab
projectRoot = 'C:\path\to\FlatOrigamiSimulator';
cd(projectRoot);
run(fullfile('MiuraOri', 'MiuraFold.m'));
```

Each entry point adds the shared `Common` directory to the MATLAB path.
Constrained optimization is performed at every folding increment, so the larger
examples can take several minutes. Progress and strain energy are printed in
the Command Window.

### Examples

| Family | Entry point | Relation to the manuscript |
| --- | --- | --- |
| Regular Miura-ori | `MiuraOri/MiuraFold.m` | Rigid 10 x 10 Miura-ori path |
| Perturbed Miura-ori | `MiuraOri/MiuraFoldRandomAllNodes.m` | Randomly perturbed, Kawasaki-projected pattern with a non-rigid intermediate path |
| Miura geometry generation | `MiuraOri/MiuraFlatFoldablePerturbationDemo.m` | Reproducible in-plane perturbation and Kawasaki projection diagnostic |
| Square twist | `Squaretwist/Type1.m` to `Squaretwist/Type4.m` | Four valid MV assignments; Types 1-2 are non-rigid and Types 3-4 are rigid |
| Unclosed Kresling, Type 1 | `Kresling/RigidFold.m` | Two-stage rigid folding path |
| Unclosed Kresling, Type 2 | `Kresling/SymFold.m`, `Kresling/SymFoldVarlamda.m` | Earlier symmetric examples with the original predictor |
| Closed Kresling | `Kresling/ClosedKreslingModel.m`, `Kresling/ClosedKreslingFold.m` | Non-flat-foldable comparison that reproduces a bistable constrained-path energy response |
| Paper crane | `PaperCrane/PaperCraneModel.m`, `PaperCrane/PaperCraneSimulation.m` | Additional multi-stage demonstration; not one of the manuscript's validation cases |

For the function-based Miura perturbation diagnostic:

```matlab
addpath(fullfile(projectRoot, 'MiuraOri'));
report = MiuraFlatFoldablePerturbationDemo( ...
    'seed', 20260619, ...
    'perturbationScale', 0.02);
```

The returned `report` contains the Kawasaki residual, projection iteration
count, exit flag, and displacement statistics. It does not run the nonlinear
folding simulation.

### Outputs

The script-based simulations keep their results in the MATLAB workspace.
Depending on the example, the principal variables are:

- `XYZ_iter`: converged nodal coordinates at each folding increment
- `rotangle_iter`: continuous crease-rotation history
- `energy`: strain-energy history
- `exitflag_iter`: `fmincon` exit flag for each increment

Square-twist examples collect the equivalent values in `result`. The scripts
replay the folding sequence and plot the energy history after the numerical
solve. They do not write result files, images, or animations by default.

### Numerical implementation notes

- Objective and constraint gradients are supplied analytically to `fmincon`.
- The Miura-ori scripts use the interior-point algorithm with the L-BFGS
  Hessian approximation.
- `GeoCon_FF` requests Jacobian rows only for active controlled, symmetry, and
  MV-sign constraints.
- `TransformationD2R(..., creaseRows)` assembles those rows directly as a sparse
  matrix with 12 local derivatives per crease. The original six-argument call
  retains the full dense Jacobian required by the predictor's `pinv` and `null`
  operations.
- When enabled, MV-sign inequalities are applied only at the first folding
  increment.
- Terminal control of additional creases reduces the fold-angle error and
  improves conditioning near the flat-folded state.

## Scope and limitations

- The result describes one locally traced path under the specified MV
  assignment and controls; it does not enumerate every possible folding path.
- A non-rigid path does not prove that no other rigid path exists.
- Paper self-intersection and collision are not enforced.
- Control-crease selection is prescribed rather than automatic.
- The Mars implementation checks the super-stability conditions for each
  polygonal panel, including its nonconvex heptagons.
- The closed Kresling case lies outside the main flat-foldable rigidity
  assessment and is included as an energy-response comparison.
