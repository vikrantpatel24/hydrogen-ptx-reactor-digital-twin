# Porous flow and thermal verification

## Phase 3: Isothermal porous-bed CFD

A 5° axisymmetric wedge represents the homogeneous catalyst bed. Steady incompressible flow is solved using `simpleFoam` with a Darcy-Forchheimer momentum source derived from the Ergun equation.

The baseline mesh contains 20 radial × 450 axial × 1 circumferential cells (9,000 cells). Mesh topology and geometry checks pass; the maximum non-orthogonality is 0° and maximum skewness is approximately 0.331.

### Pressure-drop verification

| Reference flow rate | Superficial velocity | Ergun | CFD | Relative error |
|---|---:|---:|---:|---:|
| 150 L/h | 0.05035 m/s | 63.4902 Pa | 63.4560 Pa | 0.0539% |
| 300 L/h | 0.10070 m/s | 129.5289 Pa | 129.4588 Pa | 0.0541% |

Six mesh configurations were investigated, from 4,500 to 36,000 cells. For the 300 L/h case, the baseline pressure drop differs from the finest tested mesh by 0.02718%.

The comparison checks the porous-resistance implementation against the Ergun equation.

- [CFD methodology](phase3_isothermal_methodology.md)
- [Pressure distribution - 300 L/h](../results/phase3/paraview/300Lh_pressure_distribution.png)
- [Mesh sensitivity dataset](../results/phase3/mesh_study/openfoam_mesh_sensitivity.csv)

## Phase 4: Non-reacting thermal transport

The porous-flow solution is extended to thermal convection and conduction using `scalarTransportFoam`, constant properties and a mixed (Robin) wall-cooling boundary condition. The converged velocity and pressure-corrected volumetric face flux are transferred from Phase 3.

Transferring the pressure-corrected face flux removed the initial temperature overshoot and undershoot. The temperature remained within the expected bounds on all six meshes, within numerical tolerance.

An independently assembled sparse Python finite-volume solver uses the same CFD mesh geometry, conservative face fluxes and isotropic thermal diffusion for like-for-like verification.

### Key numerical results

| Verification metric | Result |
|---|---:|
| Mean bed temperature (OpenFOAM) | 445.636492 K |
| Mean outlet temperature (OpenFOAM) | 445.150000 K |
| Baseline steady energy imbalance | 2.50 × 10⁻⁶ % |
| Baseline wall heat transfer deviation from finest tested mesh | 0.64626% |
| Baseline mean bed-temperature excess deviation from finest tested mesh | 0.86722% |
| Python-OpenFOAM volume-weighted temperature RMSE | 6.38 × 10⁻⁸ K |
| Maximum absolute Python-OpenFOAM cell-temperature difference | 5.42 × 10⁻⁷ K |
| Relative Python-OpenFOAM wall heat transfer error | 0.00000202% |

![OpenFOAM and independently assembled Python thermal solutions, including the radial-only comparison](../results/phase4/thermal_reference_comparison.png)

*OpenFOAM and the isotropic Python solution overlap. The radial-only solution omits axial diffusion.*

For this synthetic benchmark, axial conduction supplies approximately 24.08% of the total inlet heat input. Including axial diffusion increases wall heat removal by approximately 31.72% relative to the radial-only case. Reported heat rates refer to the 5° wedge.

- [Thermal methodology](phase4_thermal_methodology.md)
- [Thermal mesh sensitivity dataset](../results/phase4/thermal_mesh_study_summary.csv)
- [Python-OpenFOAM comparison data](../results/phase4/thermal_reference_summary.csv)
- [Axial temperature profiles](../results/phase4/thermal_axial_comparison.csv)

