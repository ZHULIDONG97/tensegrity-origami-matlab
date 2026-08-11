# Tensegrity Origami

A MATLAB project for simulating the folding and snap-through behavior of
origami patterns represented by prestressed tensegrity systems. The examples
cover Miura-ori, Resch patterns, and square-twist patterns.

Each simulation builds the geometry and connectivity, assembles the tangent
stiffness matrix, follows a prescribed folding or displacement path, restores
equilibrium through form finding, and visualizes the resulting configurations
and strain energy.

## Requirements

- MATLAB R2022b or later is recommended.
- No third-party toolboxes are required.

## Quick start

Open MATLAB, set this repository as the current folder, and run:

```matlab
rigidFoldingMiura
```

Each entry script resolves its own location and adds the repository folder to
the MATLAB path, so no separate setup command is required.

## Examples

| Script | Model | Simulation |
| --- | --- | --- |
| `rigidFoldingMiura.m` | Miura-ori | Rigid-folding path controlled by crease rotations |
| `miuraSnapThrough.m` | Miura-ori | Displacement-controlled snap-through response |
| `miuraSnapThroughSparse.m` | Miura-ori | Sparse displacement-controlled snap-through response |
| `hexagonalResch.m` | Resch pattern | Folding of a hexagonal-cell pattern |
| `quadrilateralResch.m` | Resch pattern | Folding of a quadrilateral-cell pattern |
| `squareTwistType1.m` | Square twist | Two-stage displacement-controlled response |
| `squareTwistType3.m` | Square twist | Type 3 folding path |
| `squareTwistType4.m` | Square twist | Type 4 folding path |

The snap-through example uses `nodalcoordinate_FoldingMiura.mat` as its folded
initial configuration. Keep this data file in the repository folder.

## Sparse Miura snap-through

Run the sparse version directly from the repository folder:

```matlab
miuraSnapThroughSparse
```

This entry script retains the physical and convergence settings of
`miuraSnapThrough.m`: a `10 x 10` Miura-ori, prestress level `1.3e5`,
`maxstep = 0.1`, and 100 displacement increments of `0.012`. Only the
snap-through implementation is sparse; the other examples and shared solver
files are unchanged.

The assembled connectivity and transformation matrices are converted once to
sparse storage. The tangent stiffness matrix and its `K21` and `K22` blocks
then remain sparse, and MATLAB's sparse direct backslash solver (`\`) is used
for both the linear prediction and form-finding corrections. This case does
not use a pseudoinverse.

`solverCoreTime` is the accumulated wall-clock time from the start of each
linear prediction through completion of form finding. It includes the sparse
coefficient-matrix operations, coordinate update, equilibrium checks, and all
equilibrium corrections. Geometry construction, initial stiffness assembly,
sparse conversion, progress output after each solve, result storage, and
plotting are outside this timing interval.

For the validated 100-step run, the solver performed 311 counted solve stages:
100 prescribed-displacement linear predictions and 211 form-finding correction
updates. Final residual evaluations that require no displacement correction
are not counted as solve stages. The sparse and dense runs used the same
iteration count and agreed to relative differences of `1.6e-16` in nodal
coordinates, `8.3e-16` in energy, and `2.3e-14` in reaction force. The sparse
run ended at a center displacement of `-1.2` with a free-force residual of
`1.7e-7`. Wall-clock performance depends on the MATLAB version, hardware, and
current system load.

## Common settings

Simulation parameters are defined near the beginning of each entry script.
The most useful settings are:

- `plotIterations`: draw the complete configuration history after the solver
  finishes.
- `stepratio` and `numSteps`: control the path increment and number of steps.
- `lambda`: weight the crease-angle constraints during constrained form
  finding.

Set `plotIterations = false` when only the numerical results are needed. The
configuration history is still stored in the workspace during the simulation.

## Results

The scripts produce figures for the initial model, equilibrated configurations,
and strain-energy history. Depending on the example, additional figures show
crease rotations, geometric measures, or reaction forces. The initial energy
is included as generation 0 in every energy curve.

Equilibrated nodal coordinates are stored in `XYZ_iter`. Other histories, such
as `energy`, `Rotangle_iter`, and `ft_generation`, remain available in the
MATLAB workspace for further analysis.

## Main files

| File | Purpose |
| --- | --- |
| `tangentStiffness.m` | Assemble tangent stiffness and internal nodal forces |
| `formFinding.m` | Restore equilibrium after prescribed nodal displacement |
| `formFindingConstrained.m` | Restore equilibrium while preserving controlled crease angles |
| `Transformation.m` | Build transformations for fixed and controlled degrees of freedom |
| `TransformationFixed.m` | Build transformations for fixed supports |
| `TransformationD2R.m` | Map nodal motion to crease-angle changes |
| `RotationAngle.m` | Evaluate crease rotation angles |
| `drawPaper.m` | Draw the origami surface |
| `drawTensegrity3D.m` | Draw the tensegrity representation |
| `plotConfigurationHistory.m` | Render stored configurations after solving |

Full simulations may take some time. Progress is printed in the MATLAB Command
Window. The sparse snap-through timing follows the solver-core scope defined
above; timing variables in the other examples retain their original scopes.
