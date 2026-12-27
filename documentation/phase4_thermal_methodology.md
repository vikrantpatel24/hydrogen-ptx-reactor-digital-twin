# Phase 4 — Non-Reacting Thermal Transport Verification

## 1. Objective

This phase extends the isothermal porous flow model developed
in Phase 3 to include thermal convection and conduction in
the packed-bed reactor.

Chemical reactions are excluded to verify the thermal
transport implementation independently before introducing
methanation kinetics and reaction heat generation.

## 2. Computational Setup

| Parameter | Value |
|---|---:|
| Solver | scalarTransportFoam |
| OpenFOAM version | v2312 |
| Reactor length | 0.9 m |
| Reactor radius | 0.02 m |
| Wedge angle | 5 degrees |
| Baseline mesh | 20 x 450 cells |
| Total cells | 9,000 |
| Reference flow rate | 300 L/h |
| Superficial velocity | 0.1007 m/s |
| Gas density | 0.08850659 kg/m3 |
| Gas heat capacity | 8380 J/(kg K) |
| Effective thermal conductivity | 0.27 W/(m K) |
| Thermal diffusivity | 3.64035835e-4 m2/s |
| Internal heat transfer coefficient | 170 W/(m2 K) |
| External heat transfer coefficient | 2503 W/(m2 K) |
| Coolant temperature | 445.15 K |
| Inlet temperature | 465.15 K |

The inlet temperature was deliberately increased by 20 K
relative to the coolant temperature to establish a synthetic
non-reacting cooling benchmark.

## 3. Governing Equation

Thermal transport was represented by the passive scalar
convection-diffusion equation:

```math
\frac{\partial T}{\partial t}
+\nabla\cdot(\mathbf{U}T)
=
\nabla\cdot(\alpha_{\mathrm{eff}}\nabla T)
```

The converged velocity and pressure-corrected volumetric
face flux from Phase 3 were used as frozen flow fields.

Thermal diffusivity was calculated from:

```math
\alpha_{\mathrm{eff}}
=
\frac{k_{\mathrm{eff}}}{\rho c_p}
```

The OpenFOAM thermal conductivity was isotropic. The
time-dependent calculation was used to obtain a steady
solution rather than represent physical reactor startup.

## 4. Boundary Conditions

| Boundary | Temperature condition |
|---|---|
| Inlet | fixedValue, 465.15 K |
| Outlet | zeroGradient |
| Reactor wall | mixed Robin boundary condition |
| Wedge boundaries | wedge |
| Reactor axis | empty |

The effective wall heat transfer coefficient was calculated
using the internal and external thermal resistances:

```math
h_{\mathrm{wall}}
=
\left(
\frac{1}{h_i}+\frac{1}{h_o}
\right)^{-1}
```

The resulting coefficient was approximately
159.19 W/(m2 K).

The mixed boundary value fraction was recalculated for
each radial mesh resolution.

## 5. Numerical Boundedness and Flux Correction

The initial thermal simulation used the velocity field
from the converged porous flow simulation without its
pressure-corrected face flux.

Although the residuals converged, temperature overshoot
and undershoot were observed.

| Quantity | Initial result | Corrected result |
|---|---:|---:|
| Minimum temperature (K) | 444.5372295 | 445.1499998 |
| Maximum temperature (K) | 468.2333815 | 465.15 |

Transferring the original pressure-corrected phi field
resolved the numerical boundedness problem.

The corrected temperature solution remained within the
prescribed physical limits, apart from negligible
floating-point deviations.

## 6. Energy Conservation

The steady-state thermal energy balance was evaluated
using the actual computational mesh, boundary temperatures
and face fluxes.

All reported heat transfer rates refer to the 5-degree
computational wedge.

| Energy contribution | Heat transfer (W) |
|---|---:|
| Inlet convection | 0.0260378487 |
| Inlet conduction | 0.0082588890 |
| Total heat input | 0.0342967376 |
| Wall heat removal | 0.0342967365 |
| Outlet heat flow | Approximately zero |
| Relative energy imbalance | 0.00000250% |

Axial conduction contributed approximately 24.08% of the
total heat input for this benchmark.

## 7. Thermal Mesh Sensitivity

Six mesh configurations were investigated.

| Mesh | Cells | Wall heat (W) | Wall heat deviation (%) |
|---|---:|---:|---:|
| Radial coarse | 4,500 | 0.03396602 | 1.60431 |
| Baseline | 9,000 | 0.03429674 | 0.64626 |
| Radial fine | 18,000 | 0.03439806 | 0.35275 |
| Axial coarse | 4,500 | 0.03381690 | 2.03630 |
| Axial fine | 18,000 | 0.03435648 | 0.47320 |
| Combined fine | 36,000 | 0.03451982 | Reference |

The baseline mesh showed a wall heat transfer deviation
of 0.64626% and a mean bed temperature excess deviation
of 0.8672% relative to the finest investigated mesh.

The 9,000-cell mesh was retained for initial reactive
model development.

This assessment concerns integral thermal quantities.
Additional mesh verification will be required for local
temperature gradients and reactive hot spots.

## 8. Independent Python Cross-Verification

An independent sparse finite-volume solver was developed
in Python using the exported OpenFOAM cell geometry,
face connectivity and conservative face fluxes.

First-order upwind convection and central diffusion were
implemented independently.

Three models were compared:

1. OpenFOAM with isotropic thermal conduction.
2. Python with isotropic thermal conduction.
3. Python with radial-only thermal conduction.

| Quantity | OpenFOAM | Python isotropic | Python radial only |
|---|---:|---:|---:|
| Mean bed temperature (K) | 445.63649243 | 445.63649244 | 445.56131740 |
| Outlet temperature (K) | 445.15000025 | 445.15000000 | 445.15000000 |
| Wall heat transfer (W) | 0.0342967372 | 0.0342967379 | 0.0260378487 |

The like-for-like OpenFOAM and Python comparison produced:

- Temperature RMSE: 6.38e-8 K
- Maximum absolute temperature error: 5.42e-7 K
- Relative wall heat transfer error: 0.00000202%

The axial conduction model increased wall heat removal
by approximately 31.72% relative to the radial-only model
for this synthetic cooling case.

## 9. Results

![Thermal cross-verification](../results/phase4/thermal_reference_comparison.png)

Additional numerical results are available in:

- `results/phase4/thermal_mesh_study_summary.csv`
- `results/phase4/thermal_reference_summary.csv`
- `results/phase4/thermal_axial_comparison.csv`

## 10. Reproducibility

The case dictionaries and verification scripts are stored
under `openfoam/phase4/`.

The thermal CFD cases require the corresponding mesh,
converged U and pressure-corrected phi fields from Phase 3.

The Python reference calculation can be reproduced using
the exported cell and face datasets:

```bash
python src/reactor_model/openfoam_thermal_verification.py
```

## 11. Limitations and Next Steps

Phase 4 establishes numerical consistency, temperature
boundedness and energy conservation for a non-reacting,
constant-property thermal transport model.

It does not constitute experimental thermal validation
or verification of reactive temperature hot spots.

The next phase introduces chemical species transport,
methanation kinetics and exothermic reaction heat sources.