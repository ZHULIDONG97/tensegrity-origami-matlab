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
setupTensegrityOrigami
rigidFoldingMiura
```

The setup script adds the repository folder to the MATLAB path. Each example
also adds the folder automatically, so an entry script can be run directly.

## Examples

| Script | Model | Simulation |
| --- | --- | --- |
| `rigidFoldingMiura.m` | Miura-ori | Rigid-folding path controlled by crease rotations |
| `miuraSnapThrough.m` | Miura-ori | Displacement-controlled snap-through response |
| `hexagonalResch.m` | Resch pattern | Folding of a hexagonal-cell pattern |
| `quadrilateralResch.m` | Resch pattern | Folding of a quadrilateral-cell pattern |
| `squareTwistType1.m` | Square twist | Two-stage displacement-controlled response |
| `squareTwistType3.m` | Square twist | Type 3 folding path |
| `squareTwistType4.m` | Square twist | Type 4 folding path |

The snap-through example uses `nodalcoordinate_FoldingMiura.mat` as its folded
initial configuration. Keep this data file in the repository folder.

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
Window, and the reported solver time excludes configuration-history plotting.
