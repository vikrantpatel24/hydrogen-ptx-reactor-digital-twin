"""
Hydrogen Powr-to-X Reactor Digital Twin
Phase 1: Reactor Geometry

Reference:
Martinez Mollina, Kern & Jess (2016)
DOI: 10.1002/ceat.201500624
"""


import numpy as np

# Laboratory reactor geometry
# Initial reference case: 2 cm diameter, 0.8 m bed length

reactor_diameter = 0.04  # m
reactor_length = 0.8     # m

# Cross-sectional area
reactor_area = np.pi * reactor_diameter**2 / 4

# Bed volume
reactor_volume = reactor_area * reactor_length

print("HYDROGEN POWER-TO-X REACTOR")
print("---------------------------")
print(f"Lenght:    {reactor_length:.3f} m")
print(f"Diameter:  {reactor_diameter:.3f} m")
print(f"Area:      {reactor_area:.6f} m\u00B2")
print(f"Bed volume:{reactor_volume:.6f} m\u00B3")

# Catalyst-bed properties
bed_porosity = 0.4            # dimensionless
particle_diameter = 0.002     # m

# Gas-filled volume wiz´thin the packed bed
gas_volume = reactor_volume * bed_porosity

# Volume occupied by solid particles
solid_volume = (1- bed_porosity) * reactor_volume

print("\nCATALYST-BED PROPERTIES")
print(f" Bed porosity:      {bed_porosity:.2f}")
print(f"Particle diameter:  {particle_diameter:.4f} m")
print(f"Gas volume:         {gas_volume:.8f} m\u00B3")
print(f"Solid volume:       {solid_volume:.8f} m\u00B3")

# Experimental validation case from the paper
# Figure 4a

# Operating conditions
pressure_bar = 1
inlet_Temperature_C = 172 

# Unit conversion SI
pressure_Pa = pressure_bar * 1e5
inlet_Temperature_K = inlet_Temperature_C + 273.15

# Feed composition
y_C02 = 0.03
y_H2 = 0.97

# Volumetric flow rate
flow_L_h = 300

# Convert L_h to m3_s
flow_m3_s = flow_L_h * 1e-3 / 3600

y_total = y_C02 + y_H2

assert abs(y_total - 1.0) < 1e-10

print("\nEXPERIMENTAL OPERATING CONDITIONS")
print(f"Pressure: {pressure_Pa: .0f} Pa")
print(f"Inlet Temperature: {inlet_Temperature_K: .2f} K")
print(f"CO2 Feed Composition: {y_C02: .2f} ")
print(f"H2 feed Compostion: {y_H2: .2f}")
print(f"Voluetric Flow Rate: {flow_m3_s: .8f} m\u00B3")
print(f"Total Feed compostion: {y_total: .2f}")

R = 8.31446      # J/(mol* K) 
reference_temperature_K = 293.15  # K
reference_pressure_Pa = 100000    # Pa

# Total Molar Rate
n_dot_total = (reference_pressure_Pa * flow_m3_s)/(R * reference_temperature_K)

# Species Molar Flow Rate
n_dot_CO2 = y_C02 * n_dot_total
n_dot_H2  = y_H2 * n_dot_total

print("\nINLET MOLAR FLOW RATES")
print(f"CO2 Molar Flow Rate: {n_dot_CO2: .7f} mol/s")
print(f"H2 Molar Flow Rate: {n_dot_H2: .7f} mol/s")
print(f"Total Molar Flow Rate: {n_dot_total: .7f} mol/s")

# Actual Inlet Volumetric Flow Rate
inlet_flow_m3_s = (n_dot_total * R * inlet_Temperature_K)/(pressure_Pa)

print(f"Actual inlet Volumetric Flow: {inlet_flow_m3_s: .7f} m\u00B3/s")

# Superficial velocity
superficial_velocity = inlet_flow_m3_s/reactor_area

# Interstitial Velocity
interstitial_velocity = superficial_velocity/bed_porosity

print(f"Superficial Velocity: {superficial_velocity: .5f} m/s")
print(f"Interstitial Velocity: {interstitial_velocity: .5f} m/s")

# Gas residence time
residence_time = gas_volume/inlet_flow_m3_s

print(f"Gas Residence Time: {residence_time: .5f} s")

# Gas mixture properties
M_CO2 = 0.04401    #kg/mol
M_H2 = 0.002016    #kg/mol
M_mix = M_CO2 * y_C02 + M_H2 * y_H2

print(f"Mean Molar Mass: {M_mix: .8f} kg/mol")

# Inlet gas mixture density
rho_mix = (pressure_Pa * M_mix)/ (R * inlet_Temperature_K)
print(f"Inlet Gas mixture density: {rho_mix: .8f} kg/m\u00B3")






