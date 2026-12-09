import numpy as np
import matplotlib.pyplot as plt
import pandas as pd
from matplotlib.colors import LinearSegmentedColormap
from scipy.interpolate import griddata
from scipy.interpolate import RegularGridInterpolator
from scipy.integrate import cumulative_trapezoid

""" ---------------------TRACTIVE FORCES (FULL BATTERY)---------------------"""

theta0 = np.arctan(0)

v_kmh = np.linspace(0,150,11400) #km/h; 150 is max speed given in litterature
v_ms = v_kmh/3.6

F_grading0 = m*g*np.sin(theta0)
P_grading0 = F_grading0 * v_ms
F_AERO = 0.5*rho*S*C_x*(v_ms**2)
P_AERO = F_AERO * v_ms
F_RR0  = m*g*(f0 + f2*(v_kmh**2))*np.cos(theta0)
P_RR0  = F_RR0 * v_ms
F_RES0 = F_grading0 + F_AERO + F_RR0
P_RES0 = P_grading0 + P_AERO + P_RR0

omega = np.linspace(1*(2*np.pi)/60, 11400*(2*np.pi)/60, 11400)
rpm = omega*60/(2*np.pi)

P_nom = np.zeros_like(omega)
C_nom = np.zeros_like(omega)

# The base speed should be kept beween nominal & peak regimes, so a new torque
# value should be determined by knowing omega_b
C_max_nom = P_1n/omega_b
for j in range(len(omega)):
  if omega[j] <= (P_1n/C_max_nom):
    P_nom[j] = C_max_nom*omega[j]
  else:
    P_nom[j] = P_1n
C_nom = P_nom/omega

v_ms_t = (omega*R_e)/i_gear
v_kmh_t = v_ms_t*3.6

# Traction force and power
F_t = (eta_t * C_nom * i_gear)/R_e
P_t = F_t * v_ms

F_net = F_t - F_RES0
P_net = P_t - P_RES0

m_e = (m-m_driver)*(1.04 + (J_mot/((m_curb+m_ice)*R_e**2))*i_gear**2) #effective mass
accel_capa = m_e/F_net


""" --------------------PERFORMANCE (FULL BATTERY)--------------------------"""

""" --------------------Greatest therotecial maximum speed-------------------------- """
max_iter = 1000
tol = 1e-4
v_0 = 1 # arbitrary choice
A_v = (m*g*np.sin(theta0)) + (m*g*f0*np.cos(theta0))
B_v = (0.5 * rho * S * C_x) + (m*g*(f2/12.96)*np.cos(theta0))

# Computation of v_max_max and ideal gear ratio
i=0
for i in range(max_iter):
  if i==0:
    v_next = ( ((eta_t * P_1n) - (A_v * v_0)) / B_v )**(1/3)
    v_act = v_next

  else :
    v_next = ( ((eta_t * P_1n) - (A_v * v_act)) / B_v )**(1/3)

    if (np.abs(v_next - v_act) < tol ) :
      break
    else:
      v_act = v_next

v_max_max = v_next
print("Theorical greatest maximum speed: ", v_max_max * 3.6, "km/h")
omega_max = 11400 * (2*np.pi/60)
ideal_i = ((omega_max) * R_e) / v_max_max
print("Ideal gear ratio to reach v_max_max: ", ideal_i)


""" ----------------Real greatest maximum speed---------------------- """
v_act_bis = 150/3.6
for k in range(max_iter):
    omega_max = 11399*(2*np.pi)/60
    omega_k = min(v_act_bis*i_gear/R_e,omega_max)
    P_k = eta_t *C_nom[int(omega_k * 60 / (2*np.pi))] *omega_k

    v_new = ((P_k - (A_v * v_act_bis)) / B_v) ** (1/3)

    if abs(v_new - v_act_bis) < tol:
        break
    v_act_bis = v_new
v_power = v_new
v_rpm = ((11400 * (2*np.pi) / 60) * R_e) / i_gear
v_max = min(v_rpm, v_power)
#print(f"{v_power*3.6:.2f}")
print(f"Real greatest maximum speed: {v_max*3.6:.2f} km/h")

""" ---------------------Greatest slope from rest------------------------ """
mu = 0.8

max_slope1 = 100 * ( ((mu * b_cg / L) - f0) / ( 1 - (mu * h_cg / L) ) )
print("Maximum slope in 1st gear : ",max_slope1, "%")

""" ---------------------Greatest slope from 80kph----------------------- """
F_t_80 = np.interp(80, v_kmh_t, F_t) #need to obtain the value for the exact 80kph speed
F_aero80 = 0.5*rho*S*C_x*(80/3.6)**2
d_80 = (F_t_80 - F_aero80) / (m*g)
max_slope80 = 100 * np.tan( np.arcsin( (d_80 - (f0 * np.sqrt(1 + f0**2 - d_80**2))) / (1 + f0**2) ) )
print("Maximum slope at 80 km/h ",max_slope80, "%")

# VERIFICATION OF TRACTION-LIMITED SLOPE
a = (m*g*(f0+(f2*80**2))) - (mu * m * g * c_cg/L)
b = (m*g) + (mu * m * g * h_cg/L)
max_slope80_adhesion = 100 * np.tan(np.arcsin(-F_aero80/(np.sqrt(a**2 + b**2))) - np.arcsin(a/(np.sqrt(a**2 + b**2))))
print("Verification que la limite de traction est plus grande que la puissance : ", max_slope80_adhesion, ">? 21%")

""" -----------------------50 to 90kph------------------------- """
v_50_90 = np.linspace(50/3.6, 90/3.6, 100)
F_net_50_90 = np.interp(v_50_90*3.6, v_kmh_t, F_net)
integral_50_90 = np.trapezoid(1/F_net_50_90,v_50_90)
time_50_90 = m_e * integral_50_90
print("Acceleration time to go from 50 km/h to 90 km/h :", time_50_90, "s")

""" --------------------------0 to 100kph------------------------- """
v_0_100 = np.linspace(1/3.6, 100/3.6, 100)
F_net_0_100 = np.interp(v_0_100*3.6, v_kmh_t, F_net)
integral_0_100 = np.trapezoid(1/F_net_0_100,v_0_100)
time_0_100 = m_e * integral_0_100
print("Acceleration time to go from 0 km/h to 100 km/h :", time_0_100, "s")

""" ---------------------------0 to 400m-------------------------- """
#aucune idee de v_finale => d'abord calculer temps et distance pour 0-150. Si en dessous de 400m =>
#imposer vitesse constante 150km/h pour derniers metres. Sinon, interpoler avant 150km/h
v_0_150 = np.linspace(1/3.6, 150/3.6, 1000)
F_net_0_150 = np.interp(v_0_150 * 3.6, v_kmh_t, F_net)
time_cumul = m_e * cumulative_trapezoid(1 / F_net_0_150, v_0_150, initial=0)
dist_cumul = m_e * cumulative_trapezoid(v_0_150 / F_net_0_150, v_0_150, initial=0)# pour stocker les valeurs dans un vecteur, utile
# pour interpoler après s'il faut
dist_150 = dist_cumul[-1]
time_150 = time_cumul[-1]

if dist_150 >= 400:
    time_400m = np.interp(400, dist_cumul, time_cumul)
    v_400m_kmh = np.interp(400, dist_cumul, v_0_150 * 3.6)
else:
    dist_restante = 400 - dist_150
    time_400m = time_150 + (dist_restante / (150/3.6))
    v_400m_kmh = 150

print("Acceleration time for 0 to 400m :", time_400m, "s")
print("Speed at 400m :", v_400m_kmh, "km/h")
print("Distance at which 150 km/h is reached :", dist_150, "m")

""" ---------------------------MOTOR CURVES (NO BATTERY)--------------------------"""

""" Efficiency of electric motor function (from HW1) """
P_max = 75e3
omega_base = 4800 * 2*np.pi/60 # rad/s
T_max = P_max / omega_base  # Nm
RPM_max = 11400
omega_max = RPM_max * 2*np.pi/60
P_max_regen = 50e3  # W, max regen power
T_max_regen = T_max * P_max_regen/P_max



a1 = 8.079e-1  # [-]
a2 = 1.827e-5 * (60/(2*np.pi))  # [1/(rad/s)]
a3 = 6.760e-4  # [1/Nm]
a4 = -1.087e-9 * (60/(2*np.pi))**2  # [1/(rad/s)^2]
a5 = 2.434e-9 * (60/(2*np.pi))  # [1/Nm /(rad/s)]
a6 = -1.864e-6  # [1/nm^2]


# I normalize the coefficients by the max omega & torque
# so that i can scale for regen efficiency
a1_norm = a1
a2_norm = a2 * omega_max
a3_norm = a3 * T_max
a4_norm = a4 * omega_max**2
a5_norm = a5 * omega_max * T_max
a6_norm = a6 * T_max**2

def efficiency_motor(omega, T):
    """The efficiency of the electric motor using the Golverk formula

    Parameters:
    - omega : angular velocity of motor [rad/s] (scalar or numpy array)
    - T : torque of motor [Nm] (scalar or numpy array)

    Returns:
    - eta: efficiency of the motor
    """
    # Check if inputs are arrays or sequences
    is_array = isinstance(omega, np.ndarray) or isinstance(T, np.ndarray)

    omega_norm, T_norm = omega / omega_max, T / T_max

    if not is_array:
        # Scalar logic (original behavior)
        if (omega <= omega_base and T > T_max) or (T * omega > P_max):
            return 0.01
        eta = a1_norm + a2_norm * omega_norm +\
            a3_norm * T_norm + a4_norm * (omega_norm ** 2) +\
            a5_norm * T_norm * omega_norm + a6_norm * (T_norm ** 2)
        return eta  # * eta_t
    else:
        # Vectorized array logic
        omega = np.asarray(omega)
        T = np.asarray(T)

        eta = a1_norm + a2_norm * omega_norm +\
            a3_norm * T_norm + a4_norm * (omega_norm ** 2) +\
            a5_norm * T_norm * omega_norm + a6_norm * (T_norm ** 2)
        eta = eta  # * eta_t

        # Use element-wise logical operators (& and |) and np.where
        invalid = ((omega <= omega_base) & (T > T_max)) | ((T * omega) > P_max)
        return np.where(invalid, 0.01, eta)

def efficiency_regen(omega, T):

    is_array = isinstance(omega, np.ndarray) or isinstance(T, np.ndarray)

    omega_norm, T_norm = omega / omega_max, T / T_max_regen

    if not is_array:
        # Scalar logic (original behavior)
        if (omega <= omega_base and T > T_max_regen) or (T * omega > P_max_regen):
            return 0.01
        eta = a1_norm + a2_norm * omega_norm +\
            a3_norm * T_norm + a4_norm * (omega_norm ** 2) +\
            a5_norm * T_norm * omega_norm + a6_norm * (T_norm ** 2)
        return eta  # * eta_t
    else:
        # Vectorized array logic
        omega = np.asarray(omega)
        T = np.asarray(T)

        eta = a1_norm + a2_norm * omega_norm +\
            a3_norm * T_norm + a4_norm * (omega_norm ** 2) +\
            a5_norm * T_norm * omega_norm + a6_norm * (T_norm ** 2)
        eta = eta  # * eta_t

        # Use element-wise logical operators (& and |) and np.where
        invalid = ((omega <= omega_base) & (T > T_max_regen)) | (
            (T * omega) > P_max_regen)
        return np.where(invalid, 0.01, eta)


rpm_mot = np.linspace(1, 12000, 10000)
omega_mot = rpm_mot * (2*np.pi/60)
C_el = np.zeros_like(omega_mot)
P_el = np.zeros_like(omega_mot)
P_max_el = np.max(P_elec)

for i in range(len(omega_mot)):
    if omega_mot[i] <= omega_base:
        C_el[i] = P_max_el / omega_base
        P_el[i] = C_el[i] * omega_mot[i]
    else :
        P_el[i] = P_max_el
        C_el[i] = P_el[i] / omega_mot[i]
eta_mot = efficiency_motor(omega_mot, C_el)

C_el = eta_mot * C_el
P_el = eta_mot * P_el


fig, ax1 = plt.subplots(figsize=(10, 6))

# Left axis : Torques
line1 = ax1.plot(rpm_mot, C_el, label='Torque', color='blue')
ax1.set_xlabel('Motor rotation speed [RPM]')
ax1.set_ylabel('Motor Torque [Nm]')
ax1.tick_params(axis='y')

# Right axis : Powers
ax2 = ax1.twinx()
line2 = ax2.plot(rpm_mot, P_el*10**-3, linestyle='--', label='Power', color='blue')
ax2.set_ylabel('Motor Power [kW]')
ax2.tick_params(axis='y')
ax2.grid(False) # Either 2 grids mixed, awful

# Scaling
ax1.set_ylim(0, np.max(C_el) * 1.15)
ax2.set_ylim(0, np.max(P_el)* 10**-3 * 1.08)

# Legend
lines = line1 + line2 
labels = [l.get_label() for l in lines]
ax1.legend(lines, labels)
plt.tight_layout()
plt.grid(True)
plt.savefig("figures/motorCurves.pdf", dpi=300)
plt.close()
plt.show()


v_ms_t_mot = (omega_mot*R_e)/i_gear
v_kmh_t_mot = v_ms_t_mot*3.6


F_grading0_mot = m*g*np.sin(theta0)
P_grading0_mot = F_grading0_mot * v_ms_t_mot
F_AERO_mot = 0.5*rho*S*C_x*(v_ms_t_mot**2)
P_AERO_mot = F_AERO_mot * v_ms_t_mot
F_RR0_mot  = m*g*(f0 + f2*(v_kmh_t_mot**2))*np.cos(theta0)
P_RR0_mot  = F_RR0_mot * v_ms_t_mot
F_RES0_mot = F_grading0_mot + F_AERO_mot + F_RR0_mot
P_RES0_mot = P_grading0_mot + P_AERO_mot + P_RR0_mot


# Traction force and power
F_t_mot = (eta_t * C_el * i_gear)/R_e
P_t_mot = F_t_mot * v_ms_t_mot

F_net_mot = F_t_mot - F_RES0_mot
P_net_mot = P_t_mot - P_RES0_mot

accel_capa_mot = m_e/F_net_mot

""" --------------------------------PERFORMANCE (NO BATTERY)--------------------------"""

""" --------------------Greatest therotecial maximum speed-------------------------- """
max_iter = 1000
tol = 1e-4
v_0 = 25 # arbitrary choice
A_v = (m*g*np.sin(theta0)) + (m*g*f0*np.cos(theta0))
B_v = (0.5 * rho * S * C_x) + (m*g*(f2/12.96)*np.cos(theta0))

# Computation of v_max_max and ideal gear ratio
i=0
for i in range(max_iter):
  if i==0:
    v_next = ( ((eta_t * np.max(P_el)) - (A_v * v_0)) / B_v )**(1/3)
    v_act = v_next

  else :
    v_next = ( ((eta_t * np.max(P_el)) - (A_v * v_act)) / B_v )**(1/3)

    if (np.abs(v_next - v_act) < tol ) :
      break
    else:
      v_act = v_next

v_max_max = v_next
print("Theorical greatest maximum speed: ", v_max_max * 3.6, "km/h")
omega_max = 10000 * (2*np.pi/60)
ideal_i = ((omega_max) * R_e) / v_max_max
print("Ideal gear ratio to reach v_max_max: ", ideal_i)


""" ----------------Real greatest maximum speed---------------------- """
v_act_bis = 30/3.6
for k in range(max_iter):
    omega_k = v_act_bis * i_gear / R_e
    rpm_k = omega_k * 60 / (2 * np.pi)
    rpm_k = min(10000, rpm_k)
    omega_k = min(omega_max, omega_k)
    torque_k = np.interp(rpm_k, rpm_mot, C_el)
    P_k = eta_t * torque_k * omega_k

    v_new = ((P_k - (A_v * v_act_bis)) / B_v) ** (1/3)

    if abs(v_new - v_act_bis) < tol:
        break
    v_act_bis = v_new
v_power = v_new
v_rpm = ((10000 * (2*np.pi) / 60) * R_e) / i_gear
v_max = min(v_rpm, v_power)
print(f"{v_power*3.6:.2f}")
print(f"Real greatest maximum speed: {v_max*3.6:.2f} km/h")

""" ---------------------Greatest slope from rest------------------------ """
mu = 0.8

max_slope1 = 100 * ( ((mu * b_cg / L) - f0) / ( 1 - (mu * h_cg / L) ) )
print("Maximum slope in 1st gear (tyre limitation): ",max_slope1, "%")

F_t_1_mot = np.interp(1, v_kmh_t_mot, F_t_mot) #need to obtain the value for the exact 80kph speed
F_aero1_mot = 0.5*rho*S*C_x*(1/3.6)**2
d_1_mot = (F_t_1_mot - F_aero1_mot) / (m*g)
max_slope1_mot = 100 * np.tan( np.arcsin( (d_1_mot - (f0 * np.sqrt(1 + f0**2 - d_1_mot**2))) / (1 + f0**2) ) )
print("Maximum slope from rest (engine limitation) ",max_slope1_mot, "%")

""" ---------------------Greatest slope from 80kph----------------------- """
F_t_80_mot = np.interp(80, v_kmh_t_mot, F_t_mot) #need to obtain the value for the exact 80kph speed
F_aero80_mot = 0.5*rho*S*C_x*(80/3.6)**2
d_80_mot = (F_t_80_mot - F_aero80_mot) / (m*g)
max_slope80_mot = 100 * np.tan( np.arcsin( (d_80_mot - (f0 * np.sqrt(1 + f0**2 - d_80_mot**2))) / (1 + f0**2) ) )
print("Maximum slope at 80 km/h ",max_slope80_mot, "%")

# VERIFICATION OF TRACTION-LIMITED SLOPE
a_mot = (m*g*(f0+(f2*80**2))) - (mu * m * g * c_cg/L)
b_mot = (m*g) + (mu * m * g * h_cg/L)
max_slope80_adhesion_mot = 100 * np.tan(np.arcsin(-F_aero80_mot/(np.sqrt(a_mot**2 + b_mot**2))) - np.arcsin(a_mot/(np.sqrt(a_mot**2 + b_mot**2))))
print("Verification que la limite de traction est plus grande que la puissance : ", max_slope80_adhesion_mot, f">? {max_slope80_mot}%")

""" -----------------------50 to 90kph------------------------- """
v_50_90_mot = np.linspace(50/3.6, 90/3.6, 100)
F_net_50_90_mot = np.interp(v_50_90_mot*3.6, v_kmh_t_mot, F_net_mot)
integral_50_90_mot = np.trapezoid(1/F_net_50_90_mot,v_50_90_mot)
time_50_90_mot = m_e * integral_50_90_mot
print("Acceleration time to go from 50 km/h to 90 km/h :", time_50_90_mot, "s")

""" --------------------------0 to 100kph------------------------- """
v_0_100_mot = np.linspace(1/3.6, 100/3.6, 100)
F_net_0_100_mot = np.interp(v_0_100_mot*3.6, v_kmh_t_mot, F_net_mot)
integral_0_100_mot = np.trapezoid(1/F_net_0_100_mot,v_0_100_mot)
time_0_100_mot = m_e * integral_0_100_mot
print("Acceleration time to go from 0 km/h to 100 km/h :", time_0_100_mot, "s")

""" ---------------------------0 to 400m-------------------------- """
#aucune idee de v_finale => d'abord calculer temps et distance pour 0-150. Si en dessous de 400m =>
#imposer vitesse constante 150km/h pour derniers metres. Sinon, interpoler avant 150km/h
v_0_120_mot = np.linspace(1/3.6, 120/3.6, 1000)
F_net_0_120_mot = np.interp(v_0_120_mot * 3.6, v_kmh_t_mot, F_net_mot)
time_cumul_mot = m_e * cumulative_trapezoid(1 / F_net_0_120_mot, v_0_120_mot, initial=0)
dist_cumul_mot = m_e * cumulative_trapezoid(v_0_120_mot / F_net_0_120_mot, v_0_120_mot, initial=0)# pour stocker les valeurs dans un vecteur, utile
# pour interpoler après s'il faut
dist_120_mot = dist_cumul_mot[-1]
time_120_mot = time_cumul_mot[-1]

if dist_120_mot >= 400:
    time_400m_mot = np.interp(400, dist_cumul_mot, time_cumul_mot)
    v_400m_kmh_mot = np.interp(400, dist_cumul_mot, v_0_120_mot * 3.6)
else:
    dist_restante_mot = 400 - dist_120_mot
    time_400m_mot = time_120_mot + (dist_restante_mot / (120/3.6))
    v_400m_kmh_mot = 120

print("Acceleration time for 0 to 400m :", time_400m_mot, "s")
print("Speed at 400m :", v_400m_kmh_mot, "km/h")
print("Distance at which 120 km/h is reached :", dist_120_mot, "m")
