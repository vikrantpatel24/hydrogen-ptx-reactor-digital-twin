# CO₂ Methanation Reactor Model

Python and OpenFOAM models of catalytic CO₂ methanation in a wall-cooled fixed bed, compared with the laboratory measurements of Martínez Molina, Kern and Jess (2016).

- At 300 L/h, the measured conversion is 90%, the published 2D model gives 94%, and my 2D Python and OpenFOAM models give 99.66% and 99.64%, respectively.
- At 150 L/h, all models and the measured result are close to 100% conversion (reported precision).
- Conservation tests and cross-code comparisons support numerical consistency.

![Conversion comparison at 150 and 300 L/h](results/phase2/conversion_validation_2d.png)

## Reactor and operating conditions

| Parameter | Value |
|---|---:|
| Reaction | CO₂ + 4H₂ ⇌ CH₄ + 2H₂O |
| Model bed length | 0.900 m |
| Internal diameter | 0.040 m |
| Catalyst particle diameter | 2.6 mm |
| Assumed bed porosity | 0.40 |
| Catalyst bulk density | 650 kg/m³ |
| Inlet and coolant temperature | 172 °C |
| Pressure | 1 bar |
| Feed composition (mole basis) | 3% CO₂, 97% H₂ |
| Flow rates at 20 °C and 1 bar | 150 and 300 L/h |

## Why does the published model give 94%?

The published model differs from the measurement by 4 percentage points at 300 L/h. The present Python 2D model differs from the published calculation by 5.66 percentage points and from the measurement by 9.66 percentage points. Figure 4 and Table 1 of the reference provide the following comparison.

| Item | Published model | Present Python/OpenFOAM baseline |
|---|---|---|
| Reaction kinetics | Intrinsic Ni catalyst rate, CO₂ order 0.3, H₂ order 0.2; k₀ = 6.76 × 10⁵ in concentration-based rate units; Eₐ = 83.9 kJ/mol (Eqs. 14–19) | Same rate constants, reaction orders and equilibrium correlation; concentration floor near depletion |
| Catalyst effectiveness | Pore diffusion was found negligible in the intrinsic kinetic experiments. No separate pellet effectiveness correction appears in the published reactor equations | No independent film or pellet correction; effective factor of one |
| Radial heat transfer | λᵣ = 0.27 W/(m K) and internal/external wall coefficients 170/2503 W/(m² K) at the reference conditions; correlations and gas properties adjusted for simulations | Same nominal values, kept constant in the baseline |
| Feed and flow | Figure 4: 3% CO₂ in H₂, 172 °C, 1 bar, 150/300 L/h referenced to 20 °C and 1 bar | Same Figure 4 inputs, ideal gas; fixed flow/transport properties in baseline OpenFOAM |
| Transport formulation | Plug flow for species, radial heat transfer, no axial heat dispersion in the published formulation | Reduced-order radial model and frozen-flow CFD with optional axial heat conduction/species diffusion |

The nominal kinetic and heat-transfer inputs therefore agree, but this is not yet a full reconstruction of the paper's model. Section 2.2 refers to 3.5% CO₂ for the 40 mm reactor in general, while Figure 4 explicitly specifies 3%; the benchmark here follows Figure 4. The 300 L/h axial plot ends at about 0.5 m, whereas Table 1 lists 0.9 m; this is not evidence that the actual catalyst bed was shorter. In the saved Phase 2 field data, radial area-weighted conversion is 75.53% at z = 0.5 m, 93.04% at 0.7 m and 99.66% at 0.9 m. This illustrates the sensitivity to axial residence length; it does not establish where the published outlet conversion was evaluated.

The original reaction-order experiments used 15–30% CO₂ and 20–50% H₂, and the Arrhenius parameters were fitted between 150 and 250 °C. Both the paper's reactor model and this project apply the rate to a much more H₂-rich feed. The discrepancy cannot yet be attributed to one parameter. In my Phase 2 sensitivity test, reducing the kinetic prefactor by 20% changes the predicted conversion from 99.66% to 92.01%, but increases the temperature RMSE from 6.621 to 8.68 K. This is a sensitivity test, not a calibrated correction or evidence of diffusion resistance.

The next step is to reproduce the published plug-flow and radial-energy formulation, check its rate and concentration basis against the implementation, then estimate film and pore diffusion using catalyst properties rather than fitting an arbitrary effectiveness factor. [Detailed methodology](documentation/phase2_methodology.md) and [Phase 6 diagnostics](documentation/phase6_methodology.md).

## Numerical development

| Phase | Work and evidence |
|---|---|
| 1 | [1D species and energy balances](documentation/phase1_methodology.md); [reactor profiles](results/phase1/300Lh_wall_cooled.png) |
| 2 | [Axisymmetric radial heat transfer](documentation/phase2_methodology.md); [temperature comparison](results/phase2/centerline_validation_2d.png) |
| 3 | [Porous-flow verification](documentation/phase3_isothermal_methodology.md); pressure drop agrees with Ergun to about 0.054% |
| 4 | [Thermal transport verification](documentation/phase4_thermal_methodology.md); conservative face flux transfer and independent Python solution |
| 5 | [Coupled reactive OpenFOAM](documentation/phase5_reactive_methodology.md); stoichiometric species closure, heat release and conservation |
| 6 | [Mesh, operating-flow and model-form diagnostics](documentation/phase6_methodology.md) |

[Phase 3 and 4 verification tables](documentation/phase3_phase4_verification.md)

![Calculated reactive temperature and conversion profiles](results/phase5/reactive_postprocessing/temperature_conversion.png)

The reactive 9,000-cell wedge uses conservative frozen flow fields at 300 L/h. With no species diffusion, its maximum cell temperature is 456.29 K and conversion is 99.635%. Species and energy balance errors are below 0.1%. Temperature errors against estimated experimental centerline points are 6.82 K at 300 L/h and 5.78 K at 150 L/h.

## Reproducing the calculations

Python dependencies are listed in `requirements.txt`:

```bash
python -m pip install -r requirements.txt
python src/reactor_model/test_model.py
python src/reactor_model/main.py
```

OpenFOAM v2312 case locations:

| Calculation | Case location |
|---|---|
| 300 L/h porous flow | `openfoam/phase3/02_isothermal_porous_300Lh/` |
| 150 L/h porous flow | `openfoam/phase3/03_isothermal_porous_150Lh/` |
| Non-reacting energy transport | `openfoam/phase4/01_wall_cooled_nonreacting_300Lh_fluxCheck/` |
| 300 L/h coupled reactive | `openfoam/phase5/04_coupled_reactive_300Lh/run_001/{no_diffusion,diffusion_5e-5}/` |

Run `blockMesh`, `topoSet`, `checkMesh -allGeometry -allTopology` and `simpleFoam` in a Phase 3 case. Phase 4 uses the corresponding converged U and phi as described in its methodology.

For a complete baseline 300 L/h coupled calculation, initialize OpenFOAM v2312 with its development tools and run:

```bash
bash openfoam/phase5/04_coupled_reactive_300Lh/run_001/Allrun
```

The helper copies the committed mesh, initial conditions, dictionaries and solver source into a fresh directory, compiles the solver and runs the no-diffusion case. It does not modify the archived solution. See the [archived case README](openfoam/phase5/04_coupled_reactive_300Lh/run_001/README.md) for physics, output interpretation and verification details.

For Phase 6, the CSV files, verification records and figures are in `results/phase6/`; its methodology describes the operating-flow and physical-closure tests.

## Limitations

- The 300 L/h conversion discrepancy remains unresolved. Experimental temperature points were estimated from published figures, and bed-average or near-axis values do not exactly match experimental centerline measurements. Radial temperature profiles still need quantitative comparison; the feed specification and kinetic validity range also require checking.
- The 1D model omits radial gradients; the reduced-order 2D model uses constant gas properties, simplified wall and radial heat-transfer coefficients, assumed porosity, negligible pressure drop, no radial species exchange and no axial thermal dispersion. Catalyst-pellet diffusion and film resistance are not independently modelled. Local packing around the thermocouple is idealized.
- The reactive CFD baseline uses a homogeneous porous bed, frozen hydrodynamics and gas properties, constant reaction enthalpy, one reversible reaction with concentration regularization, and common/no species diffusivity. Reconstructed species do not resolve independent transport. Phase 6 property and heat-transfer perturbations are diagnostics, not quantified uncertainty intervals.
- The Ergun, non-reacting thermal and cross-code benchmarks verify the discretized equations, not experimental predictive accuracy or fully mesh-independent reactive hotspots. Phase 3 is isothermal and Phase 4 is non-reacting; local pseudo-time is not physical startup.
- The baseline Allrun workflow has not yet been rerun from a clean checkout; full Phase 6 regeneration is not packaged. Aspen Plus integration and online or dynamic digital-twin functionality have not been implemented.

## Reference

Martínez Molina, M., Kern, C., and Jess, A. (2016). *Catalytic Hydrogenation of Carbon Dioxide to Methane in Wall-Cooled Fixed-Bed Reactors*. Chemical Engineering & Technology, 39(12), 2404–2415. https://doi.org/10.1002/ceat.201500614

## Contribution

I worked on the reactor setup, operating conditions, numerical calculations and interpretation of the verification and comparison results. Assistance was used for parts of the code implementation and documentation. The model equations, source code and case settings are available for review.
