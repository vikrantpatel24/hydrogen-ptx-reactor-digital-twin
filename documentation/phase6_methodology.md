# Phase 6 - Reactive refinement and experimental discrepancy assessment

## 1. Objective and benchmark

Phase 6 extends the verified frozen-flow species/energy solver of Phase 5. Its objective is to separate discretization and algorithmic error from errors due to physical assumptions before proceeding to process-level modelling.

The reference is the 40 mm internal-diameter, 0.9 m packed-bed reactor from Martinez Molina, Kern and Jess (2016), Table 1 and Figure 4. Inlet and coolant temperatures are 172 °C, the pressure is 1 bar, and the reference flow rates are 150 and 300 L/h at 20 °C and 1 bar. The numerical mesh is a 5° wedge with 20 radial × 450 axial cells (9,000 cells) at the baseline resolution. The feed is 3 mol% CO₂ in H₂, as in Figure 4. Section 2.2 reports 3.5%, which is separately tested as an ambiguity, not substituted for the benchmark.

The baseline solves CO₂ mass fraction and temperature using a conservative, pressure-corrected volumetric flux from isothermal porous flow. Momentum is not solved simultaneously with the reacting species and energy equations. H₂, CH₄ and H₂O are reconstructed from single-reaction stoichiometry. Common species diffusivities of zero and 5 × 10⁻⁵ m²/s are compared.

## 2. Reactive mesh and pseudo-time sensitivity (Phases 6.1-6.2)

The mesh investigation varies radial and axial resolution separately and jointly, using the established 9,000-cell baseline, the same reaction model, and the same two species diffusivity configurations. The mesh studies quantify discretization sensitivity; the finest tested resolution is not an analytical solution.

The pseudo-time investigation uses step sizes 0.2, 0.1, 0.05 and 0.025 s with an end pseudo-time of 25 s. Comparisons are against the finest step for each diffusivity. The pseudo-time algorithm seeks steady solutions and does not model physical start-up dynamics.

The exported summaries are in [reactive_mesh_study](../results/phase6/reactive_mesh_study/) and [reactive_pseudotime_study](../results/phase6/reactive_pseudotime_study/). Study-specific statuses and thresholds are retained in the original CSVs; no claim of exact mesh independence is made.

- Reactive mesh: [mesh_inputs.csv](../results/phase6/reactive_mesh_study/mesh_inputs.csv), [mesh_study_raw.csv](../results/phase6/reactive_mesh_study/mesh_study_raw.csv), [reactive_mesh_study_summary.csv](../results/phase6/reactive_mesh_study/reactive_mesh_study_summary.csv).
  - reactive_mesh_study_summary.csv, status (12 rows): 12 × PASS.
- Pseudo-time: [pseudo_time_study_raw.csv](../results/phase6/reactive_pseudotime_study/pseudo_time_study_raw.csv), [pseudo_time_study_summary.csv](../results/phase6/reactive_pseudotime_study/pseudo_time_study_summary.csv).
  - pseudo_time_study_summary.csv, status (8 rows): 8 × PASS.
  - pseudo_time_study_summary.csv, sensitivity_status (8 rows): 8 × PASS.
  - Maximum absolute conversion delta pp: 6.76549e-07 pp.
  - Maximum absolute peak delta K: 1.00044e-11 K.
  - Maximum absolute hotspot delta m: 0 m.
  - Maximum absolute wall heat delta pct: 4.13283e-07 %.

## 3. Physical parameter sensitivity (Phase 6.3)

The independent Python finite-volume model tests one-at-a-time ±20% perturbations of kinetic rate, effective thermal conductivity and wall heat-transfer coefficient at 300 L/h, and also investigates species diffusivity and the concentration floor. These are exploratory perturbations, not measured uncertainty distributions or calibrated coefficients.

Representative results with no species diffusion:

| Case | CO₂ conversion (%) | Peak cell temperature (K) |
|---|---:|---:|
| Baseline | 99.6352 | 456.2897 |
| Kinetic rate −20% | 91.8834 | 453.3508 |
| Kinetic rate +20% | ≈100 | 459.9103 |
| Thermal conductivity −20% | 99.7145 | 460.2707 |
| Thermal conductivity +20% | 99.5559 | 454.1153 |

Reducing the rate brings conversion closer to 90%, but decreases temperature further. Reducing conductivity increases the calculated temperature while leaving the conversion overprediction largely unchanged. These opposing effects do not justify selecting fitted coefficients solely to match one observed quantity.

[Parameter sensitivity results](../results/phase6/parameter_sensitivity/)

## 4. Operating-flow screening and independent flux verification (Phase 6.4)

### 4.1 Scaled-flux screening

The 300 L/h conservative face-flux field is multiplied by the nominal flow-rate ratio to obtain five operating conditions. All other baseline physics are held fixed. This is a reduced-cost screening approximation; it does not solve a new momentum problem or a variable-density flow.

| Reference flow (L/h) | Conversion, D = 0 (%) | Conversion, D = 5 × 10⁻⁵ m²/s (%) |
|---:|---:|---:|
| 150 | ≈100 | ≈100 |
| 225 | ≈100 | ≈100 |
| 300 | 99.6352 | ≈100 |
| 375 | 94.1013 | 95.1660 |
| 450 | 85.2743 | 85.9014 |

All ten Python screening cases passed the implemented numerical checks. Values reported as approximately 100% reflect near-depletion and rounding, not experimentally demonstrated full conversion.

[Screening summary](../results/phase6/operating_flow/operating_flow_summary.csv)

![Operating-flow screening](../results/phase6/operating_flow/operating_flow_summary.png)

### 4.2 Independent OpenFOAM check at 150 L/h

The separately solved Phase 3 porous-flow case converged after 135 SIMPLE iterations. Its mesh is identical to both reactive meshes. The original flux and velocity fields are transferred without scaling and the reactive solver reads the volumetric face flux directly. The two reactive runs finish at pseudo-time 25 s; temperature and CO₂ fields at 20 and 25 s are identical at saved precision.

| Metric at 150 L/h | D = 0 | D = 5 × 10⁻⁵ m²/s |
|---|---:|---:|
| Conversion (%) | ≈100 | ≈100 |
| Peak cell temperature (K) | 455.96035477 | 456.02329051 |
| Axial hotspot position (m) | 0.075 | 0.077 |
| Wall heat loss (W, 5° wedge) | 0.115701015 | 0.116200808 |
| CO₂ conservation error (%) | 6.169 × 10⁻⁶ | 6.499 × 10⁻⁶ |
| Energy conservation error (%) | 3.333 × 10⁻⁷ | 3.328 × 10⁻⁷ |
| Peak temperature difference, OpenFOAM minus Python (K) | −4.48 × 10⁻⁸ | −4.11 × 10⁻⁸ |
| Numerical status | PASS | PASS |
| Cross-code agreement status | PASS | PASS |

For this benchmark, the independently converged 150 L/h flow and scaled-flux screening produce almost identical reactive predictions. This does not establish agreement at other screened flow rates or validate the frozen-flow approximation experimentally. Integrated heat rates refer to the 5° wedge, not the entire tube.

[OpenFOAM verification data](../results/phase6/operating_flow_openfoam_150Lh/openfoam_verification.csv) · [Cross-code comparison](../results/phase6/operating_flow_openfoam_150Lh/python_openfoam_comparison.csv)

![Independent flux verification](../results/phase6/operating_flow_openfoam_150Lh/axial_profile_comparison.png)

## 5. Experimental discrepancy assessment (Phase 6.5a)

The original publication reports approximately 90% measured conversion at 300 L/h and near-complete conversion at 150 L/h (Figure 4a,c). Its published 2D model reports 94% and approximately 100%, respectively. Eight existing visually estimated centerline temperature points per flow are compared to OpenFOAM innermost cell temperatures, interpolated axially. Those cell values are near-axis proxies rather than exact centerline reconstructions.

| Flow (L/h) | Species diffusivity (m²/s) | MAE (K) | RMSE (K) | Bias (K) |
|---:|---:|---:|---:|---:|
| 300 | 0 | 6.2084 | 6.8206 | −6.2084 |
| 300 | 5 × 10⁻⁵ | 6.0688 | 6.7032 | −6.0688 |
| 150 | 0 | 4.9506 | 5.7810 | −4.9506 |
| 150 | 5 × 10⁻⁵ | 4.7611 | 5.5798 | −4.7611 |

Bias is computed as CFD temperature minus the approximate experimental temperature. All selected points are underpredicted by the baseline in these four comparisons. The substantially smaller cross-code differences show that the observed discrepancy cannot be attributed primarily to disagreement between the two numerical implementations.

![Preliminary temperature comparison](../results/phase6/experimental_validation/experimental_temperature_comparison.png)

[Experimental temperature summary](../results/phase6/experimental_validation/temperature_validation_summary.csv)

## 6. Model-form and feed ambiguity sensitivity (Phase 6.5b)

The paper neglects axial heat dispersion and mass dispersion. A diagnostic factorial study compares isotropic and radial-only thermal conductivity and 3.0 and 3.5 mol% CO₂ feeds at both flow rates, with D = 0. The balance of the gas is H₂. The inlet density scales with the inlet molecular mass while heat capacity and kinetic coefficients remain fixed. The 150 L/h flux is scaled from the 300 L/h reference, as in Phase 6.4a.

Representative results at 300 L/h:

| Model | CO₂ conversion (%) | Peak cell temperature (K) | Near-axis temperature RMSE (K) |
|---|---:|---:|---:|
| 3.0%, isotropic | 99.6352 | 456.28970 | 6.8206 |
| 3.0%, radial-only | 99.6393 | 456.42638 | 6.6860 |
| 3.5%, isotropic | 97.9651 | 457.20019 | 6.1150 |
| 3.5%, radial-only | 97.9816 | 457.33391 | 5.9641 |

All eight numerical cases passed. Removing axial conduction alone has a limited effect at this operating point. The 3.5% alternative increases the calculated temperature and decreases conversion; its feed is not confirmed as the Figure 4 condition, and the temperature RMSE is used only as a diagnostic comparison. Neither modification eliminates the experimental discrepancy.

[Model-form summary](../results/phase6/model_form_diagnostics/model_form_summary.csv)

## 7. Physical closure diagnostics (Phase 6.5c)

The radial-only 3% feed model is extended in stages. The mass flux is held fixed and the gas sensible enthalpy is transported conservatively. Composition-dependent ideal-gas heat capacities are calculated from the low-temperature NASA7 polynomials in the GRI-Mech 3.0 thermodynamic dataset. This changes neither the kinetic law nor the frozen-flow assumption.

For each species, the sensible enthalpy is the integral of its mass-specific heat capacity from inlet temperature to local temperature. The mixture value is the mass-fraction-weighted sum of these species enthalpies. The energy equation transports that quantity with a conservative mass flux.

The enthalpy-reference-consistent cases apply Kirchhoff's relation using molar heat capacities and reaction stoichiometry. The reaction heat magnitude changes from 165 kJ/mol at 298.15 K to 172.28052 kJ/mol at the 445.15 K inlet. The variable-Cp-only case intentionally retains 165 kJ/mol at the inlet to isolate the influence of Cp; it is a diagnostic rather than a thermodynamically reference-consistent variant.

The last case additionally approximates the low-Reynolds-number heat-transfer contribution reported in Section 4.4. The dynamic portion is assumed to be 10% at 300 L/h and varies linearly with flow, with the remaining 90% held constant. It is not a complete reconstruction of the paper's transport correlations.

| Variant | 300 L/h conversion (%) | 300 L/h RMSE (K) | 150 L/h RMSE (K) |
|---|---:|---:|---:|
| Radial-only, constant Cp | 99.6393 | 6.6860 | 5.7377 |
| Variable Cp, fixed heat | 99.6392 | 6.7404 | 5.7141 |
| Consistent sensible enthalpy | 99.6743 | 6.1949 | 5.4219 |
| Enthalpy + flow-dependent transfer | 99.6743 | 6.1949 | 5.0702 |

All eight simulations passed the numerical conservation and convergence checks. At 150 L/h the last two closures improve the approximate near-axis temperature comparison, although conversion remains close to 100%. At 300 L/h the residual conversion overprediction is approximately 9.67 percentage points. The flow correction is normalized to the 300 L/h reference; hence the final two 300 L/h cases are identical by construction.

![Variable-property closure study](../results/phase6/physical_closure_diagnostics/physical_closure_comparison.png)

[Physical-closure summary](../results/phase6/physical_closure_diagnostics/physical_closure_summary.csv)

## 8. Reproducibility

Use the repository Python environment with NumPy, SciPy and Matplotlib installed. The Phase 6 analysis scripts are in [src/reactor_model](../src/reactor_model/).

Run the scripts from the repository root in order:

- run_phase6_3.py
- run_phase6_4.py
- Optional local plotting of the saved OpenFOAM comparison data (published figures are provided).
- run_phase6_5a.py
- run_phase6_5b.py
- run_phase6_5c.py

Most numerical scripts create fresh output directories and refuse to overwrite existing results; use their --out option for controlled reproductions (see --help). Phase 6.5c reads the Phase 6.5b baseline summary.

The 150 L/h audit run_phase6_4b.py is intended for the OpenFOAM WSL project layout, and requires the original Phase 3 solution at iteration 135, Phase 5.4 geometry/kinetics helpers and the Phase 6 150 L/h reactive fields at pseudo-times 20 and 25. The published CSVs and figures can be inspected without running OpenFOAM. A full rerun also requires the restored OpenFOAM case archives and solver sources, not just exported result tables.

## 9. Conclusions and limitations

Phase 6 provides strong evidence of numerical consistency for the selected simplified benchmark: same-physics Python and OpenFOAM results agree closely, conservation checks pass, and the independently solved low-flow flux case confirms the scaled-flux approximation at one operating point.

The temperature discrepancies are reduced by some of the physical-closure modifications, but the measured conversion at 300 L/h is not reproduced. The original model and its diagnostic variants are preserved rather than tuned to force experimental agreement.

Remaining limitations include the approximate experimental data, ambiguous feed specification, homogeneous porous bed, idealized thermocouple geometry, frozen mass flux, single-reaction kinetics with a concentration floor, common/no species diffusivity, and approximate effective heat-transfer closures. The parameter perturbations are not quantified experimental uncertainty intervals. No physical transient validation or full digital twin integration has been demonstrated.

The verified reactor calculations can be used as inputs to a process-level Aspen Plus study, with the experimental discrepancies and uncertainty retained rather than hidden.

## References

1. Martinez Molina, M., Kern, C., and Jess, A. (2016). *Catalytic Hydrogenation of Carbon Dioxide to Methane in Wall-Cooled Fixed-Bed Reactors*. Chemical Engineering & Technology, 39(12), 2404-2415. [DOI](https://doi.org/10.1002/ceat.201500614).
2. GRI-Mech 3.0 thermodynamic data, NASA7 polynomials for CO₂, H₂, CH₄ and H₂O. [Cantera data listing](https://www.cantera.org/dev/examples/input/gri30.html).
