# Hydrogen Power-to-X Reactor Digital Twin

**Catalytic CO₂ methanation | Packed-bed reactor modelling | Python and OpenFOAM**

A research-oriented computational engineering project developing a multi-fidelity model of a wall-cooled catalytic fixed-bed reactor for hydrogen-based Power-to-X.

The project progresses from reduced-order reactive models to porous-media CFD, using published experimental data, conservation checks, mesh refinement and cross-code verification. Aspen Plus process integration and digital twin functionality are planned future stages.

**Current status:** Phases 1–6 completed for the simplified reactor benchmark. Numerical verification and experimental discrepancy assessment are complete; the remaining model-form errors are documented. Phase 7 (Aspen Plus process simulation and energy integration) is next. The reactor is not yet a fully experimentally validated digital twin.

## Project at a glance

| Parameter | Value |
|---|---:|
| Reaction | CO₂ + 4H₂ ⇌ CH₄ + 2H₂O |
| Reactor | Wall-cooled catalytic fixed bed |
| Model bed length | 0.900 m |
| Internal diameter | 0.040 m |
| Catalyst particle diameter | 2.6 mm |
| Assumed bed porosity | 0.40 |
| Catalyst bulk density | 650 kg/m³ |
| Benchmark inlet and coolant temperature | 172 °C |
| Benchmark pressure | 1 bar |
| Feed composition (mole basis) | 3% CO₂, 97% H₂ |
| Reference volumetric flow rates | 150 and 300 L/h |

The benchmark is based on the laboratory reactor and operating conditions described by Martinez Molina, Kern and Jess (2016). Phase 4 uses a separate synthetic, non-reacting cooling benchmark with a 465.15 K inlet and 445.15 K coolant.

![Predicted axisymmetric reactive temperature fields from the Phase 2 Python model](results/phase2/temperature_contours_2d.png)

*Phase 2: predicted temperature fields at 300 and 150 L/h. The axisymmetric half-domain is mirrored for visualization; the axes are not to geometric scale.*

## Development roadmap

| Phase | Scope | Status |
|---|---|---|
| 1 | One-dimensional Python reactor: kinetics, species and energy balances | Completed — numerical verification |
| 2 | Two-dimensional axial–radial Python reactor and preliminary experimental comparison | Completed — numerical verification |
| 3 | OpenFOAM isothermal porous flow and Ergun pressure-drop verification | Completed |
| 4 | OpenFOAM non-reacting thermal transport and Python cross-verification | Completed |
| 5 | Reactive, non-isothermal OpenFOAM species and heat transport | Completed — numerical verification |
| 6 | Reactive verification, operating-flow sensitivity and experimental discrepancy assessment | Completed — numerical and diagnostic studies |
| 7 | Aspen Plus process simulation and energy integration | Planned |
| 8 | Integrated digital twin prototype and operating-condition predictions | Planned |

## Phase 1 — One-dimensional reactor modelling

A steady-state Python model implements reversible Arrhenius kinetics, coupled molar species and energy balances, wall heat transfer, and Ergun pressure-drop estimates. Numerical tests cover atomic, mass and energy conservation and refinement.

- [Methodology](documentation/phase1_methodology.md)
- [300 L/h reactor profiles](results/phase1/300Lh_wall_cooled.png)
- [150 L/h reactor profiles](results/phase1/150Lh_wall_cooled.png)
- [Conversion comparison](results/phase1/experimental_conversion_comparison.png)
- [Temperature comparison](results/phase1/centerline_temperature_comparison.png)

## Phase 2 — Two-dimensional axisymmetric reactor modelling

The reduced-order model divides the cross-section into concentric annular control volumes with effective radial heat transfer and adaptive implicit axial integration. It incorporates reversible methanation kinetics and predicts axial and radial temperature and concentration profiles.

### Preliminary experimental comparison

| Result | 300 L/h | 150 L/h |
|---|---:|---:|
| Experimental CO₂ conversion | 90.00% | 100.00% |
| Published 2D model conversion | 94.00% | 100.00% |
| Python 1D conversion | 100.00% | 100.00% |
| Python 2D conversion | 99.66% | 100.00% |
| Python 2D centerline temperature RMSE | 6.621 K | 5.698 K |
| Python 2D predicted peak centerline temperature | 183.384 °C | 183.384 °C |
| Python 2D predicted hotspot position | 0.124 m | 0.062 m |

At 300 L/h, the 1D and 2D models overpredict conversion by 10.00 and 9.66 percentage points, respectively. The 2D model also underpredicts experimental centerline temperatures. Experimental temperatures were estimated from published figures, and the 1D bed-mean temperature is not directly equivalent to a centerline measurement.

The selected 20-cell radial grid differs from the finest tested 80-cell reference by approximately 0.01125 K in the centerline temperature profile at 300 L/h. Axial integration and physical parameter sensitivities are also analysed.

![Preliminary experimental centerline temperature comparison](results/phase2/centerline_validation_2d.png)

- [Methodology and numerical sensitivity studies](documentation/phase2_methodology.md)
- [CO₂ concentration contours](results/phase2/CO2_concentration_contours_2d.png)
- [Conversion comparison](results/phase2/conversion_validation_2d.png)
- [Parameter sensitivity](results/phase2/parameter_sensitivity_2d.png)

## Phase 3 — Isothermal porous-bed CFD in OpenFOAM

A 5° axisymmetric wedge represents the homogeneous catalyst bed. Steady incompressible flow is solved using `simpleFoam` with a Darcy–Forchheimer momentum source derived from the Ergun equation.

The baseline mesh contains 20 radial × 450 axial × 1 circumferential cells (9,000 cells). Mesh topology and geometry checks pass; the maximum non-orthogonality is 0° and maximum skewness is approximately 0.331.

### Pressure-drop verification

| Reference flow rate | Superficial velocity | Ergun | CFD | Relative error |
|---|---:|---:|---:|---:|
| 150 L/h | 0.05035 m/s | 63.4902 Pa | 63.4560 Pa | 0.0539% |
| 300 L/h | 0.10070 m/s | 129.5289 Pa | 129.4588 Pa | 0.0541% |

Six mesh configurations were investigated, from 4,500 to 36,000 cells. For the 300 L/h case, the baseline pressure drop differs from the finest tested mesh by 0.02718%.

**This is numerical verification of the porous-resistance implementation against Ergun, not independent experimental validation of reactive flow.**

- [CFD methodology](documentation/phase3_isothermal_methodology.md)
- [Pressure distribution — 300 L/h](results/phase3/paraview/300Lh_pressure_distribution.png)
- [Mesh sensitivity dataset](results/phase3/mesh_study/openfoam_mesh_sensitivity.csv)

## Phase 4 — Non-reacting thermal transport in OpenFOAM

The porous-flow solution is extended to thermal convection and conduction using `scalarTransportFoam`, constant properties and a mixed (Robin) wall-cooling boundary condition. The converged velocity and pressure-corrected volumetric face flux are transferred from Phase 3.

An initial temperature overshoot and undershoot were eliminated by transferring the original pressure-corrected face flux. All six thermal mesh configurations subsequently satisfied temperature boundedness within numerical tolerance.

An independently assembled sparse Python finite-volume solver uses the same CFD mesh geometry, conservative face fluxes and isotropic thermal diffusion for like-for-like verification.

### Key numerical results

| Verification metric | Result |
|---|---:|
| Mean bed temperature (OpenFOAM) | 445.636492 K |
| Mean outlet temperature (OpenFOAM) | 445.150000 K |
| Baseline steady energy imbalance | 2.50 × 10⁻⁶ % |
| Baseline wall heat transfer deviation from finest tested mesh | 0.64626% |
| Baseline mean bed-temperature excess deviation from finest tested mesh | 0.86722% |
| Python–OpenFOAM volume-weighted temperature RMSE | 6.38 × 10⁻⁸ K |
| Maximum absolute Python–OpenFOAM cell-temperature difference | 5.42 × 10⁻⁷ K |
| Relative Python–OpenFOAM wall heat transfer error | 0.00000202% |

![OpenFOAM and independently assembled Python thermal solutions, including the radial-only comparison](results/phase4/thermal_reference_comparison.png)

*The OpenFOAM and isotropic Python profiles overlap. The radial-only case neglects axial diffusion and is shown to quantify a modelling assumption, not as the like-for-like reference.*

For this synthetic benchmark, axial conduction supplies approximately 24.08% of the total inlet heat input. Including axial diffusion increases wall heat removal by approximately 31.72% relative to the radial-only case. Reported heat rates refer to the 5° wedge.

- [Thermal methodology](documentation/phase4_thermal_methodology.md)
- [Thermal mesh sensitivity dataset](results/phase4/thermal_mesh_study_summary.csv)
- [Python–OpenFOAM comparison data](results/phase4/thermal_reference_summary.csv)
- [Axial temperature profiles](results/phase4/thermal_axial_comparison.csv)

## Phase 5 — Coupled, wall-cooled reactive CFD in OpenFOAM

Two custom OpenFOAM solvers implement the isothermal reactive CO₂ benchmark and coupled non-isothermal methanation. The workflow adds passive species transport, reversible reaction kinetics, an exothermic source, thermal feedback and conservation checks in stages.

The 300 L/h calculations use the verified 9,000-cell wedge, frozen pressure-corrected face fluxes and constant transport properties. CO₂ and temperature are solved; H₂, CH₄ and H₂O are reconstructed from a single-reaction stoichiometric closure with common diffusivity.

### Coupled reactive numerical results

| Metric | No species diffusion | D = 5 × 10⁻⁵ m²/s |
|---|---:|---:|
| Predicted CO₂ conversion | 99.63515% | ≈100% |
| Maximum cell temperature | 456.28970 K | 456.33701 K |
| Axial hotspot location | 0.133 m | 0.135 m |
| Volume-averaged bed temperature | 448.82745 K | 448.99109 K |
| Reaction heat (5° wedge) | 0.2339014 W | 0.2350322 W |
| Wall heat removal (5° wedge) | 0.2324103 W | 0.2337872 W |
| CO₂ balance error | 9.31 × 10⁻⁷ % | 8.44 × 10⁻⁷ % |
| Energy balance error | 5.01 × 10⁻⁷ % | 5.03 × 10⁻⁷ % |
| Independent Python FV temperature RMSE | 9.64 × 10⁻⁸ K | 1.45 × 10⁻⁷ K |

The cumulative conservation audit also passes mass, carbon, hydrogen and oxygen balance checks. Reconstructed species are a consequence of the common-diffusivity stoichiometric closure; the audit does not independently verify four species transport equations.

![OpenFOAM coupled reactive temperature and conversion profiles](results/phase5/reactive_postprocessing/temperature_conversion.png)

![Comparison of reactive temperature fields at 300 L/h](results/phase5/reactive_postprocessing/temperature_fields.png)

*The cell fields use a shared color scale and an exaggerated radial aspect ratio. Hotspots are hottest cell centers, not interpolated centerline maxima.*

The approximately 100% prediction is rounded and sensitive to kinetic regularization near CO₂ depletion. The earlier experimental benchmark at 300 L/h reports approximately 90% conversion, so this is not physical validation or a demonstrated real-reactor efficiency.

- [Reactive methodology and detailed verification](documentation/phase5_reactive_methodology.md)
- [Coupled numerical summary](results/phase5/reactive_postprocessing/coupled_summary.csv)
- [Species and elemental conservation data](results/phase5/reactive_postprocessing/conservation_summary.csv)
- [Species profiles](results/phase5/reactive_postprocessing/species_profiles.png)
- [Heat-generation fields](results/phase5/reactive_postprocessing/heat_release_fields.png)
- [Thermal energy balance](results/phase5/reactive_postprocessing/heat_balance.png)

## Phase 6 — Reactive refinement and experimental discrepancy assessment

The reactive benchmark was extended with mesh and pseudo-time-step sensitivity, physical parameter sensitivity, a five-point operating-flow screening, and a cross-code check based on a separately converged 150 L/h porous-flow solution. All reactive calculations retain a frozen flow field; the 225, 375 and 450 L/h screening points use scaled fluxes rather than independently solved momentum fields.

| Result | 300 L/h | 150 L/h |
|---|---:|---:|
| Reported experimental CO₂ conversion (rounded) | 90% | ≈100% |
| OpenFOAM, no species diffusion | 99.64% | ≈100% |
| OpenFOAM near-axis temperature RMSE (no diffusion) | 6.82 K | 5.78 K |
| Refined Python enthalpy/flow-transfer model conversion | 99.67% | ≈100% |
| Refined Python near-axis temperature RMSE | 6.19 K | 5.07 K |

At 150 L/h, Python and OpenFOAM peak cell temperatures agree within 5 × 10⁻⁸ K for the tested frozen-flux configurations. This demonstrates cross-code numerical consistency, not experimental accuracy. The higher-fidelity enthalpy calculation improves temperature agreement but does not explain the roughly ten-percentage-point conversion discrepancy at 300 L/h. The experimental temperatures are visually estimated from Figure 4, and the innermost cell values are only near-axis approximations.

![OpenFOAM/Python operating-flow comparison](results/phase6/operating_flow_openfoam_150Lh/operating_flow_verified_point.png)

![Preliminary experimental temperature comparison](results/phase6/experimental_validation/experimental_temperature_comparison.png)

- [Phase 6 methodology and limitations](documentation/phase6_methodology.md)
- [Reactive mesh study](results/phase6/reactive_mesh_study/)
- [Pseudo-time study](results/phase6/reactive_pseudotime_study/)
- [Operating-flow verification](results/phase6/operating_flow_openfoam_150Lh/)
- [Model-form diagnostics](results/phase6/model_form_diagnostics/)
- [Physical-closure diagnostics](results/phase6/physical_closure_diagnostics/)

## Software and numerical methods

- **Python:** NumPy, SciPy, Matplotlib, sparse linear algebra, implicit ODE integration and finite-volume discretization.
- **OpenFOAM v2312 / WSL2:** axisymmetric wedge meshing, porous momentum sources, pressure–velocity coupling, scalar transport and custom C++ reactive solvers.
- **ParaView:** CFD visualization and axial profile extraction.
- **Git:** version-controlled case dictionaries, verification scripts, documentation and results.
- **Aspen Plus:** planned for process-level modelling and heat integration; not yet implemented.

## Repository structure

```text
documentation/            Phase-specific methodology and limitations
src/reactor_model/        Python reactor models and verification scripts
data/experimental/       Approximate literature benchmark measurements
openfoam/phase3/          Isothermal porous-flow case configurations
openfoam/phase4/          Non-reacting thermal case configurations and scripts
openfoam/phase5/          Custom reactive solvers, verification and preserved case data
results/phase1/           One-dimensional model results
results/phase2/           Two-dimensional results and sensitivity analysis
results/phase3/           Porous-flow verification and ParaView outputs
results/phase4/           Thermal verification, datasets and plots
results/phase5/           Reactive verification, conservation and field plots
results/phase6/           Reactive sensitivity, operating-flow and experimental assessment
```

## Reproducing the results

From the repository root, activate a compatible Python environment and install the project dependencies:

```bash
python -m pip install -r requirements.txt
python src/reactor_model/test_model.py
python src/reactor_model/main.py
```

Follow the [Phase 2 methodology](documentation/phase2_methodology.md) for the radial and axial sensitivity studies and experimental comparison.

To reproduce the isothermal CFD flow, run the following from the relevant OpenFOAM Phase 3 case directory with OpenFOAM v2312 initialized:

```bash
blockMesh
topoSet
checkMesh -allGeometry -allTopology
simpleFoam
```

The [Phase 4 methodology](documentation/phase4_thermal_methodology.md) describes the thermal case setup and required transfer of the corresponding mesh, converged velocity and conservative face flux from Phase 3. The Phase 3–4 archives omit generated CFD meshes and complete solution folders; selected Phase 5 mesh and solution fields are preserved for verification.

The independent thermal Python verification can be reproduced without running OpenFOAM because its cell and face input datasets are included in the repository:

```bash
python src/reactor_model/openfoam_thermal_verification.py
```

For Phase 5, use the [reactive methodology](documentation/phase5_reactive_methodology.md) and the detailed run instructions in the archived coupled case. To regenerate the final figures from the saved CSV data:

```bash
python src/reactor_model/run_phase5_6.py --plot-only results/phase5/reactive_postprocessing
```

## Limitations and next steps

The completed work establishes numerical consistency under the selected modelling assumptions. The homogeneous porous representation, constant gas properties, simplified wall heat transfer, approximate experimental temperature data and limited operating range still restrict predictive accuracy.

Reactive mesh and pseudo-time-step sensitivity, frozen-flow cross-code verification, and physical-closure diagnostics have been investigated in Phase 6. The variable-property enthalpy treatment does not resolve the 300 L/h conversion discrepancy. Fully coupled variable-density momentum, species-specific diffusion, independent catalyst kinetics, and higher-quality experimental data remain limitations and future work. Pseudo-time convergence is not validation of physical reactor dynamics.

Aspen Plus integration and online or dynamic digital twin functionality are planned; they are not yet present.

## Benchmark reference

Martinez Molina, M., Kern, C., and Jess, A. (2016). Laboratory investigation of catalytic CO₂ methanation in wall-cooled fixed-bed reactors. The exact benchmark conditions, assumptions and source details are discussed in the [Phase 2 methodology](documentation/phase2_methodology.md).
