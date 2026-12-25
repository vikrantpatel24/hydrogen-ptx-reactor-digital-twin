"""
Hydrogen Power-to-X Reactor Digital Twin
Phase 2: Two-Dimensional Computational Grid
"""

import numpy as np
import os

from reactor_parameters import (
    reactor_diameter,
    reactor_length,
    reactor_area
)

# Reactor radius
reactor_radius = reactor_diameter / 2

# Numerical resolution
# Configurable radial grid resolution
n_radial_cells = int(
    os.environ.get("PTX_RADIAL_CELLS", "20")
)

assert n_radial_cells >= 2
n_axial_points = 451

# Radial cell boundaries
r_faces = np.linspace(
    0, reactor_radius, n_radial_cells + 1
)

# Radial cell centres
r_centres = (r_faces[:-1] + r_faces[1:]) / 2

# Axial output positions
z = np.linspace(0, reactor_length, n_axial_points)

# Spatial resolution
dr = reactor_radius / n_radial_cells
dz = reactor_length / (n_axial_points - 1)

# Cross-sectional area of each annular cell
annular_areas = np.pi * (
    r_faces[1:]**2 - r_faces[:-1]**2
)

# Radial face circumference
radial_face_perimeters = 2 * np.pi * r_faces

# Total cross-sectional area
total_area = np.sum(annular_areas)

# Geometrical consistency check
area_error = abs(total_area - reactor_area)

assert area_error < 1e-12

print("\n2D REACTOR COMPUTATIONAL GRID")
print("--------------------------------")

print(f"Reactor radius: {reactor_radius:.4f} m")
print(f"Radial cells: {n_radial_cells}")
print(f"Axial output points: {n_axial_points}")

print(f"Radial cell width: {dr:.6f} m")
print(f"Axial output spacing: {dz:.6f} m")

print(f"Total annular area: {total_area:.8f} m²")
print(f"Area consistency error: {area_error:.3e} m²")

print("Grid consistency check PASSED")