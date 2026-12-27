Phase 6.5c: ideal-gas Cp and conservative sensible-enthalpy flux; no calibration.
3% CO2 feed, D=0, radial-only heat conduction. Fixed mass flux from Phase 6.4 scaled momentum flux, not variable-density CFD.
The first case reproduces Phase 6.5b radial-only constant-Cp results. The second isolates mixture Cp while intentionally holding the heat source at 165 kJ/mol referenced to inlet; it is a diagnostic only. The third applies Kirchhoff correction from 298.15 K to inlet to avoid inconsistent sensible-enthalpy reference.
NASA7 Cp from GRI-Mech 3.0 via Cantera, https://www.cantera.org/dev/examples/input/gri30.html; valid 200–1000 K. Existing kinetic law unchanged.
Fourth case uses approximate flow-dependent transfer: 90% static + 10% dynamic at 300 L/h, linear scaling of dynamic part. Based on Section 4.4 discussion, Martinez Molina et al. (2016), DOI 10.1002/ceat.201500614; not an exact reconstruction of full transport correlations.
Temperature RMSE compares near-axis cell values with eight approximate visually extracted centerline points per flow. No fitting. PASS means numerical conservation, convergence and bounds only. All integrated powers are 5-degree wedge values.
