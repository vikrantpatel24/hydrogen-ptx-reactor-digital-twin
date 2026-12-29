# Phase 5.4 | 300 L/h wall-cooled methanation

## Running in the v2312 shell

Use Python 3.8+ in the same WSL shell used to build packedBedSpeciesFoam.
Run the ZIP directly with Python, or extract it and run `python3 run.py`.
The driver requires the Python standard library and an OpenFOAM development
installation with wmake. Its reference data are included.

    python3 /mnt/c/Users/vikra/Downloads/Phase5_4.zip

Default inputs under ~/OpenFOAM/hydrogen-ptx-reactor/phase5

    02_isothermal_reactive_300Lh/run_001/{no_diffusion,diffusion_5e-5}
        0/U, 0/phi, 0/YCO2 and constant/polyMesh/

Use --phase5 PATH or --source-run run_002 if necessary. Use --setup-only
to write inputs and source without compiling or solving. A normal invocation
creates a fresh 04_coupled_reactive_300Lh/run_NNN directory. All sources,
reference fields, build log, binary, case inputs, solver logs and outputs stay
in this directory. The wmake child process receives a run-local FOAM_USER_APPBIN.
Earlier cases and the Phase 5.2 executable are untouched. On build failure see
log.wmake. On solver failure see the case log.packedBedThermalFoam. After
fixing an input, launch a new run to avoid mixing old and new results.

To repeat checks on existing fields, pass --check-only with a Phase 5.4
run directory. This regenerates verification.csv, axial_profile.csv and
coupled_summary.csv. It leaves OpenFOAM fields alone.

## Physics and scope

The driver copies the verified conservative U and phi at 300 reference L/h
and initializes both cases with the Phase 5.2 feed. It starts T at 445.15 K
throughout, with feed and coolant at 445.15 K. The initial Qdot is a zero
placeholder, overwritten on the first step. View the final time 25.

* Single reversible CO2 + 4 H2 <=> CH4 + 2 H2O reaction and the existing
  temperature-dependent benchmark kinetics in methanation.H. The fitted
  equilibrium expression uses degrees Celsius inside its logarithm.
* CO2 mass fraction determines H2, CH4 and H2O by stoichiometry for the
  specified feed and a common diffusivity. Only YCO2 and T are transported.
  The two species diffusivities are 0 and 5e-5 m2/s. The latter is a
  sensitivity assumption. Isotropic heat conduction is active in both.
* The kinetic evaluation uses 100000 Pa and local temperature. Gas density
  0.08850659 kg/m3, cp 8380 J/(kg K) and the pressure-corrected flow stay
  fixed in transport. Momentum, density and pressure are not updated by
  heating or reaction. No catalyst heat capacity or physical startup is modeled.
* Bed reaction heat = 165000 J/mol times the net reaction rate per bed volume.
  Bulk loading 650 kg_cat/m3_bed already includes the bed void fraction.
  Each step uses the same linearized CO2 loss in the species and heat
  equations. The next step updates kinetic coefficients with the new YCO2
  and T. Phase 5.3's frozen source is not imposed.
* Thermal diffusivity is 0.27/(rho cp) m2/s. The mixed reactorWall condition
  uses h = 1/(1/170 + 1/2503) W/(m2 K), a 0.00049525467 m normal distance
  for this mesh, and valueFraction = h*d/(0.27+h*d). Recompute for another mesh.
* The 9000 cells are the original 5-degree wedge. Power in W is for that
  wedge. No full-cylinder conversion factor is applied. Qdot is W/m3 of bed.
  Time is a pseudo-time used to approach a steady state. No temporal
  interpretation of ignition or startup should be inferred.

## What to inspect

Open coupled_300Lh.foam in either case in ParaView. Use time 25, internalMesh,
and cell data for T, YCO2 and Qdot. A peak location is the hottest cell center.
The inner radial cell center is about 0.666 mm off axis. No interpolation to
the axis or a continuous peak is implied. Axial resolution is 2 mm. The CSV
profile contains within-layer volume averages, while conversion uses fluxes.

* A fresh run includes coupled_summary.csv plus each case's verification.csv
  and axial_profile.csv. Outlet temperature is weighted by outward phi.
* Signed species inlet flux includes diffusion at the prescribed inlet.
  The energy check uses the inlet temperature as reference and tests heat
  generation against wall loss, conduction back through the inlet, and
  sensible heat carried out. The outlet is zero-gradient for both scalars.
* Proposed numerical review criteria: CO2 and energy balance errors below
  0.1%, kinetic Qdot L1 discrepancy below 0.1%, flow imbalance below 0.0001%,
  last-five-pseudo-second field changes below 1e-6 in YCO2 and 1e-4 K in T.
  The solver checks the kinetic temperature range and mass-fraction bounds.
* Same-mesh differences: below 0.02 percentage points in conversion, 0.02 K
  peak error, one axial cell in peak location, 0.01 K volume-weighted RMSE in T
  and 1e-4 in YCO2. These are engineering checks for implementation agreement.
  See the [project limitations](../../../../README.md#limitations) for the scope of these checks.
  Near-depletion conversion depends on the kinetic regularization. The entry
  CO2_out_flux_weighted is a mass fraction. Inspect it instead of treating a
  rounded 100% as exact.

## Reproducing the separate Python calculation

The reference folder contains Python predictions for the project's saved
Phase 4 cells.csv and faces.csv. They are separate from OpenFOAM results.
reference_fv.py assembles independent upwind and diffusion matrices, evaluates
stoichiometry from a 1 mol feed, solves with SciPy sparse linear algebra,
and checks the unlagged steady residuals. Temperature is represented as an
excess over the feed in the reference calculation. Absolute T is used in
OpenFOAM. A tiny difference is possible from finite precision in the supplied phi.
No reference field initializes the CFD cases. The file order matches the
original mesh cell IDs and z coordinates.

To regenerate the reference, use a Python environment with NumPy and SciPy.

    python3 reference_fv.py /path/to/results/phase4/reference_input --out comparison

For implementation details, see the OpenFOAM v2312 mixed boundary
documentation and the project's Phase 4 methodology.

https://doc.openfoam.com/2312/tools/processing/boundary-conditions/rtm/derived/general/mixed/
https://github.com/vikrantpatel24/hydrogen-ptx-reactor-digital-twin/blob/main/documentation/phase4_thermal_methodology.md
