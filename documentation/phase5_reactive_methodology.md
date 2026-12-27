# Phase 5 - Reactive, non-isothermal OpenFOAM verification

**Status:** completed numerical verification for the 300 L/h benchmark (26 December 2026). Experimental accuracy and reactive mesh independence have not been established.

## 1. Scope and verification strategy

The project extends the frozen, pressure-corrected porous-flow solution from Phase 3 and the wall-cooled heat-transport implementation from Phase 4. Each added physical term is verified separately before coupling:

1. Passive species convection and diffusion (uniform and radial inlet profiles).
2. Isothermal reactive CO₂ transport, including an independently assembled finite-volume reference.
3. Isothermal reaction heat source and its integral consistency with CO₂ consumption.
4. Temperature-dependent reaction rate coupled to wall-cooled heat transport.
5. Axial species, elemental and energy budgets.
6. Reproducible extraction of cell fields and visualization.

The two coupled cases use the same flow, geometry, kinetic model and thermal parameters, differing only in the common species diffusivity. This is a diffusivity sensitivity test, not a determination of the physical effective diffusivity.

## 2. Geometry and inputs

| Quantity | Value |
|---|---:|
| Reactor length and nominal radius | 0.9 m; 0.02 m |
| Wedge angle | 5° |
| Mesh | 20 radial × 450 axial × 1 circumferential; 9,000 cells |
| Reference volumetric flow rate | 300 L/h |
| Feed molar fractions CO₂ / H₂ | 0.03 / 0.97 |
| Absolute pressure used for kinetics | 100,000 Pa |
| Inlet and coolant temperature (coupled cases) | 445.15 K |
| Frozen transport density | 0.08850659 kg/m³ |
| Frozen specific heat | 8,380 J/(kg K) |
| Effective isotropic bed conductivity | 0.27 W/(m K) |
| Catalyst bulk loading | 650 kg catalyst/m³ bed |
| Species diffusivity | 0 and 5 × 10⁻⁵ m²/s |
| Constant reaction enthalpy | −165,000 J/mol |
| Effective wall coefficient | (1/170 + 1/2503)⁻¹ W/(m² K) |

The geometry is nominal; the mesh is a straight faceted wedge. Flow and conservative face flux are transferred from the previously verified flow case. Density, velocity and pressure are not updated by reaction or temperature. Reported mass fluxes and heat powers are for the actual **5° computational wedge**, not the whole cylindrical reactor.

## 3. Equations and implementation

The single reversible reaction is:

`CO₂ + 4H₂ ⇌ CH₄ + 2H₂O`

Only CO₂ mass fraction and temperature are solved by the coupled custom solver. With the specified product-free feed and common diffusivity, the other three species are reconstructed from the single reaction extent:

```text
e = (Y_CO2,in − Y_CO2) / M_CO2  [mol/kg mixture]
Y_H2  = Y_H2,in − 4 M_H2 e
Y_CH4 = M_CH4 e
Y_H2O = 2 M_H2O e
```

With fixed density ρ and effective species diffusivity D, the species equation is implemented as:

```text
∂Y_CO2/∂τ + ∇·(U Y_CO2) − ∇·(D ∇Y_CO2) = −a Y_CO2 + b
```

Here τ is pseudo-time and a and b are local, nonlinear forward-loss and reverse-production coefficients. The same partially implicit net CO₂ sink is used to calculate the volumetric reaction heat:

```text
Qdot = (ρ |ΔH| / M_CO2) (a Y_CO2 − b)
∂T/∂τ + ∇·(U T) − ∇·(α_eff ∇T) = Qdot/(ρ cp)
α_eff = k_eff/(ρ cp)
```

The kinetic functions use the inherited benchmark Arrhenius and reversible equilibrium model, local temperature and reconstructed molar composition at fixed pressure. See `methanation.H` for the precise equations, fitted units and lower concentration floor. The regularization affects predictions very close to CO₂ exhaustion; a conversion rounded to 100% is not evidence of exact disappearance. The catalyst bulk loading already includes the bed void fraction.

Temperature and CO₂ inlet conditions are prescribed; the outlet uses zero-gradient scalar conditions. Species have no wall flux. The temperature wall condition is mixed (Robin), with conductive resistance in the gas/bed cell and the effective external heat-transfer coefficient. Its value fraction is recomputed if the radial mesh changes. Wedge and axis conditions match the original mesh.

The solver uses conservative volumetric face fluxes, implicit finite-volume scalar transport, upwind convection and diffusion. Each pseudo-time iteration updates kinetics at the current state, solves CO₂, computes heat from the same CO₂ loss, and solves temperature. State bounds and the final-field residual checks are applied; pseudo-time is a numerical steady-state approach, not a physical ignition or startup simulation.

## 4. Numerical verification results

### 4.1 Passive species transport

Uniform feed preservation and radial homogenization were checked separately, using a passive scalar represented as the OpenFOAM field T. This was not a thermal simulation.

| Result | Uniform | Radial profile |
|---|---:|---:|
| Inlet mass fraction mean | 0.403055711706 | 0.403055711707 |
| Outlet mass fraction mean | 0.403055711462 | 0.403055900114 |
| Inlet radial spread | 0 | 0.190000000014 |
| Outlet radial spread | 2.15 × 10⁻¹⁰ | 2.21 × 10⁻⁸ |
| Mass balance error (%) | 1.90 × 10⁻¹⁰ | 1.92 × 10⁻⁸ |

The radial-profile mixing metric is 99.99998836% for the chosen passive benchmark. The later reactive calculation uses its own explicitly evaluated feed fraction with the molecular weights in the custom solver.

### 4.2 Isothermal reactive transport

At 445.15 K the independent plug-flow reference predicts 94.99509337% CO₂ conversion. The same-mesh comparison is the stronger implementation test because it uses the same discrete transport problem.

| Metric | D = 0 | D = 5 × 10⁻⁵ m²/s |
|---|---:|---:|
| OpenFOAM CO₂ conversion (%) | 94.94389770 | 94.87784234 |
| Independent finite-volume conversion (%) | 94.94389773 | 94.87784239 |
| Conversion difference (percentage points) | −3.19 × 10⁻⁸ | −4.53 × 10⁻⁸ |
| CO₂ mass balance error (%) | 3.42 × 10⁻⁸ | 4.37 × 10⁻⁸ |

### 4.3 Isothermal heat-source verification

Reaction heat was computed from the isothermal species solution, before enabling thermal feedback.

| Metric | D = 0 | D = 5 × 10⁻⁵ m²/s |
|---|---:|---:|
| Integrated reaction heat (W, wedge) | 0.222888308 | 0.222989206 |
| Heat derived from species flux balance (W, wedge) | 0.222888308 | 0.222989206 |
| End mismatch (%) | 3.60 × 10⁻⁸ | 4.61 × 10⁻⁸ |

### 4.4 Coupled heat and species

The following values come from the completed OpenFOAM run at pseudo-time 25.

| Metric | D = 0 | D = 5 × 10⁻⁵ m²/s |
|---|---:|---:|
| CO₂ conversion (%) | 99.63515216 | ≈100 |
| Outlet flux-weighted CO₂ mass fraction | 0.001470477815 | 1.422746382 × 10⁻¹³ |
| Maximum cell temperature (K) | 456.2897015 | 456.3370140 |
| Maximum cell temperature (°C) | 183.1397015 | 183.1870140 |
| Axial location of hottest cell (m) | 0.133 | 0.135 |
| Volume-weighted bed temperature (K) | 448.8274454 | 448.9910878 |
| Flux-weighted outlet temperature (K) | 445.4166795 | 445.2275457 |
| Generated reaction heat (W, wedge) | 0.2339014009 | 0.2350322010 |
| Wall heat loss (W, wedge) | 0.2324103313 | 0.2337872070 |
| Inlet conduction loss (W, wedge) | 0.0011438827 | 0.0011440390 |
| Outlet sensible heat (W, wedge) | 0.0003471881 | 0.0001009562 |
| CO₂ balance error (%) | 9.31 × 10⁻⁷ | 8.44 × 10⁻⁷ |
| Energy balance error (%) | 5.01 × 10⁻⁷ | 5.03 × 10⁻⁷ |
| Temperature RMSE vs independent FV (K) | 9.64 × 10⁻⁸ | 1.45 × 10⁻⁷ |
| CO₂ mass fraction RMSE vs independent FV | 4.43 × 10⁻¹⁰ | 3.76 × 10⁻¹⁰ |

The independent Python finite-volume reference assembles separate sparse advection and diffusion matrices from the saved Phase 4 geometry/face-flux CSV files, solves the coupled steady nonlinear system, and evaluates the unlagged residual. It shares the physical assumptions and mesh but not the OpenFOAM solver implementation. Agreement verifies numerical implementation; it does not validate the physical model.

### 4.5 Mass, atomic and cumulative energy budgets

The separate conservation audit integrates convection plus diffusion at every axial plane. Species balance residuals account for the integrated stoichiometric source; species without inlet flux are normalized by reaction throughput. Carbon, hydrogen and oxygen atom fluxes are obtained from the mass fractions and molar masses. Heat balance uses sensible heat relative to the feed temperature plus conductive flux and cumulative wall heat removal.

| Maximum error across both cases | Value |
|---|---:|
| Absolute mass-fraction sum error | 2.22 × 10⁻¹⁶ |
| Total mass flux error (%) | 1.80 × 10⁻⁷ |
| Carbon atom flux error (%) | 1.80 × 10⁻⁷ |
| Hydrogen atom flux error (%) | 1.80 × 10⁻⁷ |
| Oxygen atom flux error (%) | 1.80 × 10⁻⁷ |
| CO₂ balance error (%) | 9.31 × 10⁻⁷ |
| Cumulative energy balance error (%) | 5.04 × 10⁻⁷ |

Both cases passed the specified 0.1% conservation review threshold. Reconstructed-species balances primarily test the stoichiometric closure and discretized flux accounting, not four independently solved PDEs. The mass-fraction sum is enforced algebraically by that closure.

### 4.6 Post-processing

Each axial layer is volume averaged using cell volumes. Layer maximum temperatures are distinct from layer mean temperatures. The reported hotspot is the hottest **cell center**, not an interpolated continuous maximum or an exact centerline measurement. Net conversion uses combined convective and diffusive axial CO₂ flux. Field maps are unsmoothed cell data displayed with an exaggerated radial aspect ratio and common color scales across the two cases.

- [Axial temperature and conversion](../results/phase5/reactive_postprocessing/temperature_conversion.png)
- [Species mass fractions](../results/phase5/reactive_postprocessing/species_profiles.png)
- [Temperature fields](../results/phase5/reactive_postprocessing/temperature_fields.png)
- [Reaction heat fields](../results/phase5/reactive_postprocessing/heat_release_fields.png)
- [Integrated energy budget](../results/phase5/reactive_postprocessing/heat_balance.png)
- [Coupled verification data](../results/phase5/reactive_postprocessing/coupled_summary.csv)
- [Conservation audit](../results/phase5/reactive_postprocessing/conservation_summary.csv)

## 5. Reproduction and archive layout

The `openfoam/phase5/` directory preserves the original Phase 5 run layout, custom solver source, case inputs, selected solution fields and verification scripts. Excluded compiled files and intermediate solution times can be regenerated. Use OpenFOAM v2312 in a Linux/WSL environment; build the custom solvers with `wmake`. For the verification drivers, use the actual archive as the explicit `--phase5` path rather than relying on the original workstation's home-directory default. Work on a local copy, not the tracked reference data.

- `solver/packedBedSpeciesFoam/` - isothermal solver source and Make configuration.
- `04_coupled_reactive_300Lh/run_001/packedBedThermalFoam/` - coupled solver source and Make configuration.
- `04_coupled_reactive_300Lh/run_001/README.md` - detailed run, solver build and reference instructions.
- `04_coupled_reactive_300Lh/run_001/reference_fv.py` - independently assembled reference calculation using the Phase 4 CSV inputs.

To recheck the archived coupled fields from an OpenFOAM/WSL shell at the repository root:

```bash
python3 openfoam/phase5/04_coupled_reactive_300Lh/run_001/run.py \
  --check-only openfoam/phase5/04_coupled_reactive_300Lh/run_001
```

This rewrites the verification CSV outputs, not the original fields. To reproduce the five published figures independently of OpenFOAM, using the exported CSV data, activate the Python environment with Matplotlib and NumPy:

```bash
python src/reactor_model/run_phase5_6.py --plot-only results/phase5/reactive_postprocessing
```

Actual field and script presence should be checked when archiving; Git ignore rules must not silently omit the mesh or initial/final fields needed by the verification driver.

## 6. Limitations and Phase 6

- At the same reference 300 L/h operating point, the model predicts conversion higher than the approximately 90% experimental conversion reported in the earlier benchmark. Near-complete predicted conversion is not an experimental achievement.
- Frozen hydrodynamics and gas properties omit density variation, changes to axial velocity, pressure coupling and composition-dependent transport.
- H₂, CH₄ and H₂O are reconstructed, so independent diffusion or species-specific transport cannot be assessed.
- The effective isotropic conductivity, wall model, constant reaction enthalpy and simplified kinetic regularization require physical sensitivity analysis.
- Convergence and cross-code agreement on 9,000 cells do not establish reactive hotspot mesh independence.
- A steady pseudo-time calculation is not a dynamic or real-time digital twin.

Phase 6 will prioritize reactive mesh refinement, investigation of the conversion discrepancy, improved physical closures and comparison against experimental conversion and temperature profiles. Process-level Aspen integration and a digital twin prototype remain later stages.
