# Phase 3 - Isothermal Porous-Bed CFD

## Objective

Development and numerical verification of an axisymmetric
OpenFOAM model of a hydrogen Power-to-X packed-bed reactor.

This stage focuses on non-reacting, steady-state,
isothermal flow through a homogeneous porous catalyst bed.

## Software

- OpenFOAM v2312
- Ubuntu 24.04 through WSL2
- ParaView 6.1.1
- Python, NumPy and Matplotlib

## Computational domain

- Reactor length: 0.9 m
- Reactor diameter: 0.04 m
- Wedge angle: 5 degrees
- Baseline radial cells: 20
- Baseline axial cells: 450
- Baseline total cells: 9000
- Packed-bed porosity: 0.4
- Catalyst particle diameter: 0.0026 m

The packed-bed region covers the complete computational domain.

## Physical model

The simpleFoam solver is used for steady, incompressible,
laminar flow with constant gas properties.

Porous resistance is represented using the
Darcy-Forchheimer momentum source through fvOptions.

The resistance coefficients are calculated from the
Ergun equation.

A slip reactor-wall boundary condition is used to
isolate the homogeneous porous-bed pressure loss.

## Boundary conditions

- Inlet: prescribed superficial velocity
- Outlet: zero gauge kinematic pressure
- Reactor wall: slip velocity
- Wedge boundaries: axisymmetric wedge
- Reactor axis: empty collapsed-axis patch

## Operating conditions

| Reference flow rate | Superficial velocity |
|---|---:|
| 150 L/h | 0.05035 m/s |
| 300 L/h | 0.10070 m/s |

Constant gas properties:

- Temperature: 445.15 K
- Density: 0.08850659 kg/m3
- Assumed dynamic viscosity: 1.1e-5 Pa s

## Pressure-drop verification

| Flow rate | Ergun (Pa) | CFD (Pa) | Relative error |
|---|---:|---:|---:|
| 150 L/h | 63.4902 | 63.4560 | 0.0539% |
| 300 L/h | 129.5289 | 129.4588 | 0.0541% |

Both baseline simulations satisfied the prescribed
SIMPLE residual convergence criteria.

## Axial pressure profiles

Axial pressure profiles were extracted using ParaView
along an axial sampling line at half the reactor radius.

CFD pressure profiles are compared against the
analytical pressure distribution from the Ergun equation.

## Mesh sensitivity study

Independent radial and axial refinement was performed
using six mesh configurations.

| Radial cells | Axial cells | Total cells |
|---:|---:|---:|
| 10 | 450 | 4500 |
| 20 | 450 | 9000 |
| 40 | 450 | 18000 |
| 20 | 225 | 4500 |
| 20 | 900 | 18000 |
| 40 | 900 | 36000 |

Detailed results are provided in:

../results/phase3/mesh_study/openfoam_mesh_sensitivity.csv

## Reproducibility

Each isothermal OpenFOAM case can be regenerated using:

    blockMesh
    topoSet
    checkMesh -allGeometry -allTopology
    simpleFoam

After solving the 300 L/h baseline case, the automated
mesh study can be executed from the phase3 directory:

    bash 04_mesh_study/run_mesh_study.sh

Generated meshes and complete solution directories
are excluded from the repository.

## Limitations

This stage verifies the numerical implementation
of porous-bed momentum resistance.

It does not yet include:

- Chemical reaction kinetics
- Species transport
- Reaction heat generation
- Wall cooling
- Variable gas properties

Agreement with the Ergun equation represents numerical
verification rather than independent experimental
validation of the reactive reactor.

Separate mesh sensitivity studies will be required for
temperature fields and species conversion.

## Next stage

Implementation of non-isothermal heat transport,
followed by reactive species transport and
CO2 methanation kinetics.