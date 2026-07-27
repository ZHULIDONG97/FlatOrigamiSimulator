# Flat Origami Simulator

MATLAB research code for tracing and assessing folding branches of flat-foldable
origami. The implementation accompanies the manuscript:

> Lidong Zhu and Jingyao Zhang, "An Optimization-based Branch-tracing Framework
> for Rigidity Assessment of Flat-foldable Origami with Flat-state
> Singularities," manuscript, July 2026.

The code is designed for numerical rigidity assessment of a locally traced
folding branch under a prescribed mountain-valley (MV) assignment, control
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

The numerical workflow is:

1. Build the crease pattern and its tensegrity or truss representation.
2. Assemble the tangent stiffness and analytical crease-rotation Jacobian.
3. Compute a stiffness-corrected linear predictor for the next rotation
   increment.
4. Minimize strain energy with `fmincon` while enforcing the rotation
   constraints.
5. At the first increment, use the MV assignment in the predictor and impose
   crease-rotation sign constraints to select the intended local branch.
6. Unwrap crease angles throughout the simulation and control additional
   creases at the terminal step to improve conditioning near the flat-folded
   singularity.

For the super-stable panel model used in the manuscript, invariance of the total
strain energy is equivalent to exact panel rigidity. The manuscript classifies
a computed branch as numerically rigid when the maximum absolute member strain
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

The current Miura-ori workflow has been validated with MATLAB R2025b. Solver
options are defined in the individual example scripts so that tolerances,
algorithms, and iteration limits remain explicit and reproducible.

## Quick start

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

## Examples

| Family | Entry point | Relation to the manuscript |
| --- | --- | --- |
| Regular Miura-ori | `MiuraOri/MiuraFold.m` | Numerically rigid 10 x 10 Miura-ori branch |
| Perturbed Miura-ori | `MiuraOri/MiuraFoldRandomAllNodes.m` | Randomly perturbed, Kawasaki-projected pattern with a numerically non-rigid intermediate branch |
| Miura geometry generation | `MiuraOri/MiuraFlatFoldablePerturbationDemo.m` | Reproducible in-plane perturbation and Kawasaki projection diagnostic |
| Square twist | `Squaretwist/Type1.m` to `Squaretwist/Type4.m` | Four valid MV assignments; Types 1-2 are numerically non-rigid and Types 3-4 are numerically rigid |
| Unclosed Kresling, Type 1 | `Kresling/RigidFold.m` | Two-stage numerically rigid folding branch |
| Unclosed Kresling, Type 2 | `Kresling/SymFold.m`, `Kresling/SymFoldVarlamda.m` | Symmetric branch; the staged penalty version follows the manuscript's two-stage regularization strategy |
| Closed Kresling | `Kresling/ClosedKreslingModel.m`, `Kresling/ClosedKreslingFold.m` | Non-flat-foldable comparison that reproduces a bistable constrained-path energy response |
| Paper crane | `PaperCrane/PaperCraneModel.m`, `PaperCrane/PaperCraneSimulation.m` | Additional multi-stage demonstration; not one of the manuscript's validation cases |

The manuscript also validates the branch-selection and terminal-constraint
treatments on a degree-4 single-vertex example; that example is not included in
this repository.

The reported manuscript classifications are specific to the supplied control
strategies. In particular, the perturbed Miura-ori reaches compatible
flat-unfolded and flat-folded states, but its intermediate locally traced branch
is numerically non-rigid. This illustrates why terminal flat-foldability alone
does not establish rigidity throughout a folding path.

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

## Outputs

The script-based simulations keep their results in the MATLAB workspace.
Depending on the example, the principal variables are:

- `XYZ_iter`: converged nodal coordinates at each folding increment
- `rotangle_iter`: continuous crease-rotation history
- `energy`: strain-energy history
- `exitflag_iter`: `fmincon` exit flag for each increment

Square-twist examples collect the equivalent values in `result`. The scripts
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
- When enabled, MV-sign inequalities are applied only at the first folding
  increment.
- Terminal control of additional creases reduces the fold-angle error and
  improves conditioning near the flat-folded state.

## Scope and limitations

- The result describes one locally traced branch under the specified MV
  assignment and controls; it does not enumerate every possible folding branch.
- Numerical rigidity does not prove that no other rigid branch exists.
- Paper self-intersection and collision are not enforced.
- Control-crease selection is prescribed rather than automatic.
- The primary flat-foldable examples use convex panels. More general panel
  geometries require explicit verification of the super-stability conditions.
- The closed Kresling case lies outside the main flat-foldable rigidity
  assessment and is included as an energy-response comparison.
