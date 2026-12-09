import numpy as np
import matplotlib.pyplot as plt
import pandas as pd
from matplotlib.colors import LinearSegmentedColormap
from scipy.interpolate import griddata
from scipy.interpolate import RegularGridInterpolator
from scipy.integrate import cumulative_trapezoid

""" ---------------------MODE 1------------------------"""

''' BEST EFFICIENT ICE OPERATING POINT SELECTION'''

# Extracting all operating points (rpm,torque) inside sweet spot (bsfc <= 260)
mask = bsfc <= 260
rpm_extracted = rpm_grid_ice[mask]
T_extracted = T_grid_ice[mask]
bsfc_extracted = bsfc[mask]

# Final matrix will be such that each row correponds to a point (rpm, torque, efficiency, P_el)
matrix_data = np.column_stack((rpm_extracted, T_extracted))

# From ICE to generator
rpm_1d_gen = np.linspace(0, 12000, 6000)
T_1d_gen = np.linspace(0, 80, 6000)

eta_gen_interpolator = RegularGridInterpolator(
    (T_1d_gen, rpm_1d_gen), eta_gen, bounds_error=False, fill_value=None
) #interpolation to have values for every point

rpm_gen_vals = rpm_extracted * i_gen
omega_gen_vals = rpm_gen_vals * (2 * np.pi / 60)
T_gen_vals = T_extracted * eta_ice_to_gen / i_gen

points_gen = np.column_stack((T_gen_vals, rpm_gen_vals)) #instead of a loop that runs each point
eta_gen_vals = eta_gen_interpolator(points_gen)

# Final matrix update
matrix_data = np.column_stack((matrix_data, eta_gen_vals))

# Electrical power
P_mech_gen_vals = T_gen_vals * omega_gen_vals
P_el_vals = P_mech_gen_vals * eta_gen_vals

# Final matrix final update
matrix_data = np.column_stack((matrix_data, P_el_vals))

# Since criterion is to maximize driving range, the operating should be such that
# the amount of fuel consumed to produce 1 kWh of electrical energy is minimum.
# Introduction of electrical equivalent bsfc considering efficiencies 
bsfc_el_vals = bsfc_extracted / (eta_ice_to_gen * eta_gen_vals)

best_idx = np.argmin(bsfc_el_vals)
best_row = matrix_data[best_idx]

# Affichage des résultats pour le meilleur point
print("--- Best operating point to maximize driving range ---")
#print(f"Line index : {best_idx}")
print(f"ICE Rotation speed : {best_row[0]:.2f} RPM")
print(f"ICE Torque : {best_row[1]:.2f} Nm")
print(f"Generator Efficiency : {best_row[2]*100:.2f} %")
print(f"Electrical Power (P_el) : {best_row[3]:.2f} W")
print(f"Electrical Equivalent BSFC : {bsfc_el_vals[best_idx]:.2f} g/kWh")


""" Mode 1 activation """

stateOfCharge = np.linspace(0, 100, 100)
mode1Activation = np.zeros_like(stateOfCharge)
P_elec_mode1 = np.zeros_like(stateOfCharge)

for z in range(len(stateOfCharge)):
    if stateOfCharge[z] >= 40 and stateOfCharge[z] <= 60:
        mode1Activation[z] = best_row[0]
        P_elec_mode1[z] = best_row[3]
    else:
        mode1Activation[z] = 0
        P_elec_mode1[z] = 0