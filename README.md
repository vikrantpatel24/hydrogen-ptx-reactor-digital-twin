
## Phase 1 – One-Dimensional Reactor Modelling

**Status:** Implemented and numerically verified.

The Python model simulates catalytic CO2 methanation
in a wall-cooled fixed-bed reactor using published
reaction kinetics and experimental operating conditions.

### Implemented Features

- Reactor geometry and catalyst-bed properties
- Reversible Arrhenius reaction kinetics
- Coupled species and energy balances
- Wall heat transfer
- Ergun pressure-drop sensitivity
- Isothermal and non-isothermal simulations
- Numerical conservation and convergence tests
- Preliminary experimental comparison

### Numerical Results

| Parameter | 300 L/h | 150 L/h |
|---|---:|---:|
| Predicted CO2 conversion | 100% | 100% |
| Experimental conversion | 90% | 100% |
| Published 2D conversion | 94% | 100% |
| Maximum bed-mean temperature | 177.85 °C | 177.85 °C |
| Hotspot position | 0.102 m | 0.050 m |
| Estimated pressure drop | 125.77 Pa | 60.66 Pa |

### Reactor Profiles

![300 L/h Reactor Results](results/phase1/300Lh_wall_cooled.png)

![150 L/h Reactor Results](results/phase1/150Lh_wall_cooled.png)

### Experimental Comparison

![Conversion Comparison](results/phase1/experimental_conversion_comparison.png)

![Temperature Comparison](results/phase1/centerline_temperature_comparison.png)

### Verification and Limitations

All model tests passed, including atomic conservation,
mass conservation, energy conservation and numerical
refinement.

The 1D model overpredicts CO2 conversion by 10 percentage
points at 300 L/h. Experimental temperature points are
approximate, and the predicted bed-average temperatures
are not directly equivalent to centerline measurements.

Full experimental validation remains incomplete.

Detailed methodology:
[Phase 1 Methodology](documentation/phase1_methodology.md)

### Reproducing the Results

Install dependencies:

    python -m pip install -r requirements.txt

Execute the model tests:

    python src/reactor_model/test_model.py

Run the complete simulation:

    python src/reactor_model/main.py

### Next Phase

Two-dimensional axial-radial reactor modelling in Python.
