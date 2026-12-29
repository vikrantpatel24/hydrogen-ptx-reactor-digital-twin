
# Phase 1 - One-Dimensional Reactor Model

## 1. Objective

Development of a steady-state, non-isothermal, fixed-bed
CO2 methanation reactor model in Python.

## 2. Scientific Reference

Martinez Molina, Kern and Jess (2016).
Catalytic Hydrogenation of Carbon Dioxide to Methane
in Wall-Cooled Fixed-Bed Reactors.

DOI: 10.1002/ceat.201500614

## 3. Modelling Methodology

- One-dimensional plug-flow reactor model
- Ideal gas behaviour
- Published reversible reaction kinetics
- Arrhenius temperature dependence
- Coupled species and energy balances
- Constant coolant temperature
- Optional Ergun pressure-drop calculation
- Numerical integration using the SciPy Radau solver

## 4. Numerical Verification

- Atomic conservation: Passed
- Mass conservation: Passed
- Energy conservation: Passed
- Numerical refinement: Passed

## 5. Experimental Comparison

| Flow rate | 1D Model | Experiment | Published 2D Model |
|---|---:|---:|---:|
| 300 L/h | 100% | 90% | 94% |
| 150 L/h | 100% | 100% | 100% |

Conversion values are rounded.

See the [project limitations](../README.md#limitations) for the modelling assumptions and validation scope.


## 7. Conclusion

The one-dimensional reactor model is numerically verified.


The next development stage will introduce two-dimensional
axial-radial transport to investigate temperature gradients
and improve experimental agreement.

