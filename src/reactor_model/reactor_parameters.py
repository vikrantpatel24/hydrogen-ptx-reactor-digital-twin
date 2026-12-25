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
reactor_length = 0.9     # m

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
particle_diameter = 0.0026    # m

# Gas-filled volume wiz´thin the packed bed
gas_volume = reactor_volume * bed_porosity

# Volume occupied by solid particles
solid_volume = (1- bed_porosity) * reactor_volume

# Catalyst bulk density
catalyst_bulk_density = 650   # kg/m³

# Total catalyst mass
catalyst_mass = catalyst_bulk_density * reactor_volume

print("\nCATALYST-BED PROPERTIES")
print(f" Bed porosity:      {bed_porosity:.2f}")
print(f"Particle diameter:  {particle_diameter:.4f} m")
print(f"Gas volume:         {gas_volume:.8f} m\u00B3")
print(f"Solid volume:       {solid_volume:.8f} m\u00B3")
print(f"Catalyst bulk density: {catalyst_bulk_density:.2f} kg/m\u00B3")
print(f"Catalyst mass: {catalyst_mass:.5f} kg")

# Experimental validation case from the paper
# Figure 4a

# Operating conditions
pressure_bar = 1
inlet_Temperature_C = 172 
coolant_Temperature_C = 172

# Unit conversion SI
pressure_Pa = pressure_bar * 1e5
inlet_Temperature_K = inlet_Temperature_C + 273.15
coolant_Temperature_K = coolant_Temperature_C + 273.15

# Feed composition
y_CO2 = 0.03
y_H2 = 0.97

# Volumetric flow rate
flow_L_h = 300

# Convert L_h to m3_s
flow_m3_s = flow_L_h * 1e-3 / 3600

y_total = y_CO2 + y_H2

assert abs(y_total - 1.0) < 1e-10

print("\nEXPERIMENTAL OPERATING CONDITIONS")
print(f"Pressure: {pressure_Pa: .0f} Pa")
print(f"Inlet Temperature: {inlet_Temperature_K: .2f} K")
print(f"CO2 Feed Composition: {y_CO2: .2f} ")
print(f"H2 feed Compostion: {y_H2: .2f}")
print(f"Voluetric Flow Rate: {flow_m3_s: .8f} m\u00B3")
print(f"Total Feed compostion: {y_total: .2f}")
print(f"Coolant Temperature: {coolant_Temperature_K:.2f} K")

R = 8.31446      # J/(mol* K) 
reference_temperature_K = 293.15  # K
reference_pressure_Pa = 100000    # Pa

# Total Molar Rate
n_dot_total = (reference_pressure_Pa * flow_m3_s)/(R * reference_temperature_K)

# Species Molar Flow Rate
n_dot_CO2 = y_CO2 * n_dot_total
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
M_CO2 = 0.044009    #kg/mol
M_H2 = 0.002016    #kg/mol
M_mix = M_CO2 * y_CO2 + M_H2 * y_H2

print(f"Mean Molar Mass: {M_mix: .8f} kg/mol")

# Inlet gas mixture density
rho_mix = (pressure_Pa * M_mix)/ (R * inlet_Temperature_K)
print(f"Inlet Gas mixture density: {rho_mix: .8f} kg/m\u00B3")

# Inlet mass flow rate
m_dot_CO2 = n_dot_CO2 * M_CO2
m_dot_H2 = n_dot_H2 * M_H2
m_dot_total = m_dot_CO2 + m_dot_H2

print(f"CO2 Mass Flow Rate: {m_dot_CO2: .8f} kg/s")
print(f"H2 Mass Flow Rate: {m_dot_H2: .8f} kg/s")
print(f"Total Mass Flow Rate: {m_dot_total: .8f} kg/s")

# Inlet mass fractions
w_CO2 = m_dot_CO2/m_dot_total
w_H2 = m_dot_H2/m_dot_total

print(f"CO2 Mass Fraction: {w_CO2: .5f}")
print(f"H2 Mass Fraction: {w_H2: .5f}") 

# Inlet gas concentrations
C_total = pressure_Pa/(R * inlet_Temperature_K)

C_CO2 = y_CO2 * C_total
C_H2 = y_H2 * C_total
C_CH4 = 0.0
C_H2O = 0.0

print(f"Total Gas Concentration: {C_total: .5f} mol/m\u00B3")
print(f"CO2 Concentration: {C_CO2: .5f} mol/m\u00B3")
print(f"H2 Concentration: {C_H2: .5f} mol/m\u00B3")

# Inlet partial pressures
p_CO2 = y_CO2 * pressure_Pa
p_H2 = y_H2 * pressure_Pa
p_CH4 = 0.0
p_H2O = 0.0

print(f"CO2 Partial Pressure: {p_CO2: .5f} Pa")
print(f"H2 Partial Pressure: {p_H2: .5f} Pa")

# Stoichiometric feed ratio
stoichiometric_ratio = 4.0

actual_ratio = n_dot_H2/n_dot_CO2

hydrogen_excess_ratio = actual_ratio/stoichiometric_ratio

hydrogen_excess_percent = (hydrogen_excess_ratio - 1) * 100

print(f"Stoichiometric H2/CO2 Ratio: {stoichiometric_ratio: .5f}")
print(f"Actual H2/CO2 Ratio: {actual_ratio: .5f}")
print(f"Hydrogen Excess Ratio: {hydrogen_excess_ratio: .5f}")
print(f"Hydrogen Excess: {hydrogen_excess_percent: .5f} %")


# Theoretical maximum methane production
M_CH4 = 0.016043      # kg/mol
M_H2O = 0.018015      # kg/mol

maximum_reaction_extent = min(n_dot_CO2, n_dot_H2/4)

n_dot_CH4_max = maximum_reaction_extent
n_dot_H2O_max = 2 * maximum_reaction_extent

m_dot_CH4_max = n_dot_CH4_max * M_CH4
m_dot_H2O_max = n_dot_H2O_max * M_H2O

print(f"Maximum CH4 Molar Flow: {n_dot_CH4_max: .8f} mol/s")
print(f"Maximum H2O Molar Flow: {n_dot_H2O_max: .8f} mol/s")

print(f"Maximum CH4 Mass Flow: {m_dot_CH4_max: .8f} kg/s")
print(f"Maximum H2O Mass Flow: {m_dot_H2O_max: .8f} kg/s")

# Physical consistency checks
print("\nPhysical Consistency Checks")

mole_fraction_sum = y_CO2 + y_H2
mass_fraction_sum = w_CO2 + w_H2

m_dot_check = rho_mix * inlet_flow_m3_s

mass_flow_error = abs(m_dot_check - m_dot_total)

print(f"Sum of Mole Fractions: {mole_fraction_sum: .8f}")
print(f"Sum of Mass Fractions: {mass_fraction_sum: .8f}")
print(f"Mass Flow Consistency Error: {mass_flow_error: .10e} kg/s")

assert abs(mole_fraction_sum - 1) < 1e-6
assert abs(mass_fraction_sum - 1) < 1e-6
assert mass_flow_error < 1e-9

print("Physical Consistency Checks Passed")

# Reactor circumference
reactor_perimeter = np.pi * reactor_diameter

# Species molar masses
molar_masses = np.array([M_CO2, M_H2, M_CH4, M_H2O])

# Thermodynamic properties
reaction_enthalpy = -165000.0    # J/mol
cp_gas = 8380.0                  # J/(kg*K)

# Heat transfer properties
lambda_rad = 0.27                # W/(m*K)
alpha_wall_internal = 170.0      # W/(m²*K)
alpha_wall_external = 2503.0     # W/(m²*K)

# Dynamic viscosity of gas mixture (assumed)
dynamic_viscosity = 1.1e-5       # Pa*s

# Inlet molar flow rates for different operating conditions
def inlet_molar_flows(flow_L_h):

    flow_m3_s = flow_L_h * 1e-3 / 3600

    n_dot_total = (reference_pressure_Pa * flow_m3_s) / (
        R * reference_temperature_K
    )

    n_dot_CO2 = y_CO2 * n_dot_total
    n_dot_H2 = y_H2 * n_dot_total
    n_dot_CH4 = 0.0
    n_dot_H2O = 0.0

    return np.array([n_dot_CO2, n_dot_H2, n_dot_CH4, n_dot_H2O])






