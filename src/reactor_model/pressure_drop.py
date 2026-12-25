"""
Optional Ergun pressure-drop sensitivity, not part of paper's base model.
"""

from reactor_parameters import bed_porosity, particle_diameter, dynamic_viscosity


def pressure_gradient(density, superficial_velocity):
    # Ergun equation (Pa/m); superficial velocity, not interstitial velocity
    viscous_term = (150 * dynamic_viscosity * (1 - bed_porosity)**2
                    * superficial_velocity / (bed_porosity**3 * particle_diameter**2))

    inertial_term = (1.75 * density * (1 - bed_porosity)
                     * superficial_velocity**2 / (bed_porosity**3 * particle_diameter))

    return -(viscous_term + inertial_term)
