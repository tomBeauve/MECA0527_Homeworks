import numpy as np
import matplotlib.pyplot as plt
import pandas as pd
from matplotlib.colors import LinearSegmentedColormap
from scipy.interpolate import griddata
from scipy.interpolate import RegularGridInterpolator
from scipy.integrate import cumulative_trapezoid

""" --------------------ICE POWER CURVE-------------------------- """

rpm_ice = np.linspace(500, 5000, 10000)
omega_ice = rpm_ice*(2*np.pi/60)

''' POWER LAW APPROXIMATION '''

P1 = P1_ice
P2 = C2_ice * omega2_ice
b = ( (omega1_ice/omega2_ice) - 1 ) / ( (P1/P2) - 1 )
a = (P1 - P2) / (np.abs(omega1_ice - omega2_ice)**b)
P_law = P1 - a*np.abs(omega_ice-omega1_ice)**b
C_law = P_law/omega_ice

''' POLYNOMIAL FIT OF ORDER 3 '''

n2 = omega2_ice/omega1_ice
A_3 = np.array([
    [1,1,1],
    [n2,n2**2,n2**3],
    [0,1,2*n2]
])
B_3 = np.array([
    1,
    P2/P1,
    0
])
X = np.linalg.solve(A_3,B_3)
a0 = 0
a1,a2,a3 = X
P_poly3 = P1* (a0 + a1*(omega_ice/omega1_ice) + a2*(omega_ice/omega1_ice)**2 + a3*(omega_ice/omega1_ice)**3)
C_poly3 = P_poly3/omega_ice

''' POLYNOMIAL FIT OF ORDER 4 '''
A_4 = np.array([
    [1,1,1,1],
    [1,2,3,4],
    [n2,n2**2,n2**3,n2**4],
    [0,1,2*n2,3*n2**2]
])
B_4 = np.array([
    1,
    0,
    P2/P1,
    0
])
Y = np.linalg.solve(A_4,B_4)
a11,a22,a33,a44 = Y
P_poly4 = P1* (a0 + a11*(omega_ice/omega1_ice) + a22*(omega_ice/omega1_ice)**2 + a33*(omega_ice/omega1_ice)**3 + a44*(omega_ice/omega1_ice)**4)
C_poly4 = P_poly4/omega_ice

''' FINAL TUNED CURVES BASED ON POLYNOMIAL FIT OF ORDER 4 '''

idx2500rpm = np.argmin(np.abs(rpm_ice - 2500))
P_below2500 = P_poly4[idx2500rpm]
C_below2500 = C_poly4[idx2500rpm]

P_final = np.zeros(len(rpm_ice))
C_final = np.zeros(len(rpm_ice))

for i in range(len(rpm_ice)):
    if rpm_ice[i] >= 2500:
        P_final[i] = P_poly4[i]
        C_final[i] = C_poly4[i]
    else :
        P_final[i] = C_below2500 * omega_ice[i]
        C_final[i] = C_below2500


""" --------------------BSFC-----------------------------"""

c0 = 4.726e2
c1 = -5.426e-2
c2 = -7.736
c3 = 9.845e-6
c4 = 1.308e-4
c5 = 9.346e-2

rpm_grid_ice = np.linspace(500, 5000, 6000)
T_grid_ice = np.linspace(0, 56, 6000)
rpm_grid_ice, T_grid_ice = np.meshgrid(rpm_grid_ice, T_grid_ice)

bsfc = c0 + c1*rpm_grid_ice + c2*T_grid_ice + c3*rpm_grid_ice**2 + c4*rpm_grid_ice*T_grid_ice + c5*T_grid_ice**2

""" --------------------EFFICIENCY-----------------------------"""

rpm_gen = np.linspace(1, 12000, 6000)
omega_gen = rpm_gen*(2*np.pi/60)

''' GENERATOR TORQUE AND POWER CURVES '''

C_gen = np.zeros_like(omega_gen)
P_gen = np.zeros_like(omega_gen)
for i in range(len(omega_gen)):
    if omega_gen[i] <= omega_b_gen:
        C_gen[i] = C_max_gen
        P_gen[i] = C_max_gen * omega_gen[i]
    else:
        P_gen[i] = P_max_gen
        C_gen[i] = P_max_gen / omega_gen[i]


''' EFFICIENCY MAP '''

d0 = 9.071e-1
d1 = 1.358e-5
d2 = 1.149e-3
d3 = -3.662e-9
d4 = 6.036e-7
d5 = -6.612e-5
d6 = 1.734e-13
d7 = -1.434e-11
d8 = -3.817e-9
d9 = 5.683e-7

rpm_grid_gen = np.linspace(0, 12000, 6000)
T_grid_gen = np.linspace(0, 80, 6000)
rpm_grid_gen, T_grid_gen = np.meshgrid(rpm_grid_gen, T_grid_gen)

eta_gen = d0 + d1*rpm_grid_gen + d2*T_grid_gen + d3*rpm_grid_gen**2 + d4*rpm_grid_gen*T_grid_gen + d5*T_grid_gen**2 + d6*rpm_grid_gen**3 + d7*rpm_grid_gen**2 * T_grid_gen + d8*rpm_grid_gen*T_grid_gen**2 + d9*T_grid_gen**3


""" ---------------------ELECTRICAL POWER----------------------"""

''' ELECTRICAL POWER OUT OF GENERATOR'''

P_elec = np.zeros(len(omega_ice)) # variation of electrical power wrt to ICE working point
P_elec_gen = np.zeros(len(omega_ice))

rpm_el = rpm_grid_gen[0, :]  
T_el = T_grid_gen[:, 0]

# ICE side
for i in range(len(omega_ice)):
  # Impact of reduction ratio from ICE to generator
  omega_ice_to_gen = omega_ice[i] * i_gen
  torque_ice_to_gen = C_final[i] / i_gen

  # Indices in generator map
  idx_omega = np.argmin(np.abs(rpm_el - omega_ice_to_gen))
  idx_torque = np.argmin(np.abs(T_el - torque_ice_to_gen))

  # Efficiency value
  efficiency = eta_gen[idx_omega, idx_torque]  
  
  P_elec[i] = omega_ice[i] * C_final[i] * eta_ice_to_gen * efficiency
  
# Generator side
for i in range(len(omega_ice)):
  # Impact of reduction ratio from ICE to generator
  omega_to_gen = omega_ice[i] * i_gen
  torque_to_gen = C_final[i] / i_gen

  # Indices in generator map
  idx_omega_gen = np.argmin(np.abs(rpm_el - omega_to_gen))
  idx_torque_gen = np.argmin(np.abs(T_el - torque_to_gen))
  
  # Efficiency value
  efficiency = eta_gen[idx_omega_gen, idx_torque_gen]  
  
  P_elec_gen[i] = omega_ice[i] * C_final[i] * eta_ice_to_gen * efficiency
