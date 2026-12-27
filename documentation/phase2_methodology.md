# Phase 2 — Axisymmetric Fixed-Bed Reactor Model

## 1. Objective

Extend the steady-state one-dimensional CO₂ methanation model to a two-dimensional axisymmetric (axial–radial) model.

The objectives are:

- Investigation of radial temperature gradients
- Prediction of CO₂ conversion
- Identification of reactor hotspots
- Numerical verification and grid sensitivity analysis
- Comparison with published experimental measurements
- Investigation of physical parameter sensitivity

The benchmark is the wall-cooled laboratory reactor described by Martinez Molina, Kern and Jess (2016), Table 1 and Figure 4.

---

## 2. Reactor and Model Parameters

| Parameter | Value |
|---|---:|
| Model bed length | 0.900 m |
| Internal diameter | 0.040 m |
| Equivalent catalyst particle diameter | 0.0026 m |
| Bed porosity (assumed) | 0.40 |
| Catalyst bulk density | 650 kg/m³ |
| Pressure | 1 bar |
| Inlet temperature | 172 °C |
| Coolant temperature | 172 °C |
| CO₂ inlet mole fraction | 0.03 |
| H₂ inlet mole fraction | 0.97 |
| Reference volumetric flow rates | 150 and 300 L/h |
| Flow reference temperature | 20 °C |
| Flow reference pressure | 1 bar |
| Reaction enthalpy | −165 kJ/mol CO₂ |
| Gas specific heat | 8380 J/(kg·K) |
| Effective radial thermal conductivity | 0.27 W/(m·K) |
| Internal wall heat-transfer coefficient | 170 W/(m²·K) |
| External wall heat-transfer coefficient | 2503 W/(m²·K) |

The bed geometry and inlet conditions follow Table 1 and Figure 4 of the reference publication.

Section 2.2 mentions a 3.5% CO₂ feed for the 40 mm reactor, whereas Figure 4 and Table 1 specify 3%. The latter is used for this benchmark.

The catalyst bulk density is interpreted as catalyst mass per unit packed-bed volume, consistent with the reaction source term.

---

## 3. Mathematical Model

### 3.1 Reaction Stoichiometry

The Sabatier reaction is represented by:

```math
\mathrm{CO_2 + 4H_2 \rightleftharpoons CH_4 + 2H_2O}
```

The reversible kinetic expression uses the published Arrhenius parameters, reaction orders and equilibrium correlation (Equations 14–19).

A concentration floor is implemented to regularize the fractional-power rate expression near CO₂ depletion.

### 3.2 Species Balance

The reactor cross-section is divided into concentric annular control volumes.

The steady-state species balance for annulus $i$ is:

```math
\frac{dF_{j,i}}{dz}
=
\nu_j \rho_b A_i r_i
```

where:

- $F_{j,i}$: Molar flow rate of component $j$
- $\nu_j$: Stoichiometric coefficient
- $\rho_b$: Catalyst bulk density
- $A_i$: Annular cross-sectional area
- $r_i$: Net reaction rate per unit catalyst mass

The stoichiometric coefficients are:

```math
\boldsymbol{\nu}=(-1,-4,1,2)
```

### 3.3 Energy Balance

The energy balance for each annular control volume is:

```math
\dot{m}_i c_p \frac{dT_i}{dz}
=
(-\Delta H_R)\rho_b A_i r_i
+
q_{i-1/2}
-
q_{i+1/2}
```

where:

- $\dot{m}_i$: Mass flow rate
- $c_p$: Gas specific heat capacity
- $T_i$: Local temperature
- $\Delta H_R$: Reaction enthalpy
- $q$: Radial heat flow per unit axial length

Adjacent annular cells exchange heat through effective radial thermal conduction.

### 3.4 Boundary Conditions

- Uniform inlet temperature and composition
- Zero radial heat flux at the reactor centerline
- Constant coolant temperature
- Internal and external wall heat-transfer resistances
- Constant reactor pressure

Each annulus conserves its own mass and atoms, with no radial species exchange.

Gas composition and concentrations are evaluated locally using the ideal-gas law.

Axial heat dispersion and the wall metal conduction resistance are neglected.

---

## 4. Numerical Method

| Numerical parameter | Selected configuration |
|---|---:|
| Radial discretization | Finite Volume Method |
| Radial cells | 20 |
| Radial cell width | 1 mm |
| Axial integration method | Radau |
| Axial output locations | 451 |
| Axial output spacing | 2 mm |
| Maximum integration step | 5 mm |
| Relative tolerance | 10⁻⁸ |

Additional numerical features include:

- Cell-centered radial discretization
- Adaptive implicit axial integration
- Sparse Jacobian structure
- Local atom conservation checks
- Local mass conservation checks
- Integrated reactor energy balance

Centerline temperature is reconstructed using radial symmetry and the innermost two cell-center temperatures:

```math
T(0,z)\approx\frac{9T_0-T_1}{8}
```

The conservation checks establish internal numerical consistency but do not independently establish experimental accuracy.

---

## 5. Numerical Sensitivity Analysis

### 5.1 Radial Grid Sensitivity

Four radial grid resolutions were investigated.

| Radial cells | CO₂ conversion at 300 L/h (%) | Peak centerline temperature (°C) | Maximum temperature profile deviation (K) |
|---:|---:|---:|---:|
| 10 | 99.6850 | 183.4188 | 0.047310 |
| 20 | 99.6559 | 183.3844 | 0.011250 |
| 40 | 99.6512 | 183.3758 | 0.002249 |
| 80 | 99.6495 | 183.3737 | Reference |

![Radial Grid Sensitivity](../results/phase2/radial_grid_convergence.png)

The 80-cell solution is used as the finest tested reference, not as an exact analytical solution.

The selected 20-cell grid provides a suitable compromise between numerical accuracy and computational cost.

At 300 L/h, the 20-cell grid differs from the reference by approximately:

- 0.00633 percentage points in outlet conversion
- 0.01125 K in the centerline temperature profile

### 5.2 Axial Integration Sensitivity

| Case | Maximum axial step | Relative tolerance |
|---|---:|---:|
| Baseline | 5.00 mm | 10⁻⁸ |
| Half step | 2.50 mm | 10⁻⁸ |
| Quarter step | 1.25 mm | 10⁻⁸ |
| Reference | 1.25 mm | 10⁻⁹ |

The reference calculation also uses absolute tolerances tightened by a factor of ten.

The radial grid and axial output locations remain unchanged.

Maximum temperature profile deviations from the reference were approximately 1.05 × 10⁻⁶ K for the baseline configuration.

Maximum conversion profile deviations were below 7 × 10⁻⁸ percentage points.

The numerical sensitivity is substantially smaller than the experimental deviations.

SciPy issued numerical Jacobian estimation warnings during the tighter integration study. The simulations nevertheless completed and passed the implemented conservation checks. These warnings remain a numerical limitation to monitor.

---

## 6. Temperature and Concentration Distribution

### 6.1 Two-Dimensional Temperature Field

![Temperature Contours](../results/phase2/temperature_contours_2d.png)

The axisymmetric temperature field illustrates radial heat removal through the reactor wall and hotspot formation within the catalyst bed.

### 6.2 CO₂ Concentration Field

![CO2 Concentration Contours](../results/phase2/CO2_concentration_contours_2d.png)

The CO₂ concentration decreases along the axial direction due to the methanation reaction.

The higher-flow-rate operating condition requires a greater axial distance to achieve near-complete conversion.

The axisymmetric half-domain is mirrored for visualization. The exported fields must not be interpreted as particle-resolved CFD results.

---

## 7. Preliminary Experimental Validation

Experimental temperature points were visually estimated from Figure 4a and Figure 4c of the reference publication.

Eight selected temperature points were used for each operating condition.

The calculated centerline temperatures were interpolated to the corresponding experimental axial positions.

The highest selected measurement is not necessarily the exact experimental hotspot.

### 7.1 Temperature Validation

![Experimental Temperature Comparison](../results/phase2/centerline_validation_2d.png)

| Parameter | 300 L/h | 150 L/h |
|---|---:|---:|
| Temperature MAE (K) | 6.006 | 4.730 |
| Temperature RMSE (K) | 6.621 | 5.698 |
| Mean temperature bias (K) | −6.006 | −4.730 |
| Maximum absolute error (K) | 10.524 | 10.639 |
| Calculated peak temperature (°C) | 183.384 | 183.384 |
| Highest selected experimental temperature (°C, approx.) | 193.9 | 192.3 |
| Calculated hotspot position (m) | 0.124 | 0.062 |

The model systematically underpredicts experimental centerline temperatures.

The 1D model represents a cross-section-averaged bed temperature and is shown for context. It is not directly scored against centerline temperature measurements.

### 7.2 CO₂ Conversion Validation

![CO2 Conversion Comparison](../results/phase2/conversion_validation_2d.png)

| Model | 300 L/h | 150 L/h |
|---|---:|---:|
| Experimental conversion | 90.00% | 100.00% |
| Published 2D model | 94.00% | 100.00% |
| Python 1D model | 100.00% | 100.00% |
| Python 2D model | 99.66% | 100.00% |
| Python 2D conversion error | +9.66 pp | ≈ 0 pp |

The two-dimensional Python model overpredicts CO₂ conversion at 300 L/h.

At 150 L/h, the experimentally reported near-complete conversion is reproduced by the numerical model.

However, agreement at near-complete conversion alone is insufficient to establish predictive accuracy.

---

## 8. Physical Parameter Sensitivity

A one-at-a-time parameter sensitivity study was performed by independently varying selected model parameters by ±20%.

| Parameter | −20% | Baseline | +20% |
|---|---:|---:|---:|
| Radial thermal conductivity (W/m·K) | 0.216 | 0.270 | 0.324 |
| Internal wall coefficient (W/m²·K) | 136 | 170 | 204 |
| Gas specific heat (J/kg·K) | 6704 | 8380 | 10056 |
| Kinetic prefactor multiplier | 0.8 | 1.0 | 1.2 |

A total of 18 simulations were considered across both operating conditions.

The selected perturbations represent a diagnostic sensitivity study, not measured parameter uncertainty intervals or experimental calibration.

![Physical Parameter Sensitivity](../results/phase2/parameter_sensitivity_2d.png)

### 8.1 Representative Results at 300 L/h

| Parameter modification | CO₂ conversion (%) | Peak temperature (°C) | Temperature RMSE (K) |
|---|---:|---:|---:|
| Baseline | 99.66 | 183.38 | 6.62 |
| Radial conductivity −20% | 99.73 | 187.48 | 4.09 |
| Radial conductivity +20% | 99.58 | 181.16 | 8.18 |
| Kinetic prefactor −20% | 92.01 | 180.34 | 8.68 |
| Kinetic prefactor +20% | 100.00 | 187.20 | 4.65 |

### 8.2 Discussion

Reducing the effective radial thermal conductivity increases the calculated centerline temperature and improves temperature agreement with the experimental measurements.

However, it does not resolve the conversion overprediction.

Reducing the kinetic prefactor improves conversion agreement but increases the temperature prediction error.

These competing effects demonstrate the coupled nature of radial heat transfer and chemical reaction kinetics.

The original model parameters are retained rather than arbitrarily adjusted to reproduce the experimental results.

---

## 9. Model Reproducibility

Activate the project Python environment and execute the following commands from the repository root:

```powershell
$env:PTX_RADIAL_CELLS = "20"

python src/reactor_model/main.py

python src/reactor_model/visualization_2d.py

python src/reactor_model/grid_study_2d.py

python src/reactor_model/grid_visualization_2d.py

python src/reactor_model/axial_study_2d.py

python src/reactor_model/validation_2d.py

python src/reactor_model/parameter_sensitivity_2d.py
```

### Output Directory

All Phase 2 results are stored inside:

```text
results/phase2/
```

The experimental temperature points are stored in:

```text
data/experimental/figure4_axial_temperature_approx.csv
```

The outputs include:

- Two-dimensional temperature and concentration fields
- Radial grid sensitivity results
- Axial integration sensitivity results
- Experimental comparison metrics
- Physical parameter sensitivity results
- Scientific plots

---

## 10. Model Limitations

The current two-dimensional reactor model contains the following simplifying assumptions:

- Constant gas thermophysical properties
- Constant effective radial thermal conductivity
- Constant wall heat-transfer coefficients
- Negligible pressure drop
- No radial species exchange
- Neglected axial thermal dispersion
- Simplified catalyst-bed representation
- No detailed intraparticle heat and mass transfer
- Assumed bed porosity
- Limited operating conditions
- Approximate experimental temperature data extracted from published figures

The model also neglects the local catalyst-bed packing irregularity around the thermocouple support described in the reference publication.

Quantitative validation against the published radial temperature profiles in Figure 4b and Figure 4d remains future work.

Numerical verification and conservation checks have been completed. However, the experimental temperature and conversion discrepancies demonstrate that further physical model development is required.

---

## 11. Conclusion

A two-dimensional axisymmetric fixed-bed reactor model for catalytic CO₂ methanation has been developed using Python.

The model incorporates coupled species balances, energy balances, reversible reaction kinetics and effective radial heat transfer.

Radial grid refinement and axial integration sensitivity studies support the numerical consistency of the selected configuration.

The experimental comparison identifies systematic temperature underprediction and conversion overprediction at the higher flow rate.

Physical parameter sensitivity analysis provides further insight into the interaction between reaction kinetics and reactor heat transfer.

The developed model serves as a reduced-order computational reference for the subsequent reactive porous-media CFD implementation in OpenFOAM.

It is not yet a fully experimentally validated industrial digital twin.

---

## 12. Future Work

- Reactive porous-media CFD modeling using OpenFOAM
- CFD mesh sensitivity analysis
- Flow-dependent heat transfer and thermophysical properties
- Improved experimental validation
- Comparison of Python and OpenFOAM reactor models
- Aspen Plus process simulation
- Dynamic reactor modeling and optimization
- Digital twin integration

---

## Reference

Martinez Molina, M., Kern, C., and Jess, A. (2016).

*Catalytic Hydrogenation of Carbon Dioxide to Methane in Wall-Cooled Fixed-Bed Reactors.*

Chemical Engineering & Technology, 39(12), 2404–2415.

DOI: https://doi.org/10.1002/ceat.201500614

Benchmark: Table 1, Figure 4, Sections 3 and 4.1–4.4.