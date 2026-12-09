import numpy as np
import matplotlib.pyplot as plt
import pandas as pd
from matplotlib.colors import LinearSegmentedColormap
from scipy.interpolate import griddata
from scipy.interpolate import RegularGridInterpolator
from scipy.integrate import cumulative_trapezoid

""" ---------------------CONSTANT SPEEDS-----------------------"""

eta_bat = 0.95

def F_res(v, theta):
    F_rr = (f0 + (f2/12.96) * v**2) * m * g * np.cos(theta)
    F_aero = 0.5 * rho * S * C_x * v**2
    F_slope = m * g * np.sin(theta)
    return F_rr + F_aero + F_slope

def F_acc(m_e, dv_dt):
    return m_e * dv_dt

def get_bsfc(rpm, T):
    c0 = 4.726e2
    c1 = -5.426e-2
    c2 = -7.736
    c3 = 9.845e-6
    c4 = 1.308e-4
    c5 = 9.346e-2
    return c0 + c1*rpm + c2*T + c3*(rpm**2) + c4*rpm*T + c5*(T**2)


def get_eta_gen(rpm_ice_val, T_ice_val):
    rpm_g = rpm_ice_val * i_gen
    T_g = (T_ice_val * eta_ice_to_gen) / i_gen
    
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
    
    eta = (d0
           + d1 * rpm_g + d2 * T_g
           + d3 * (rpm_g**2) + d4 * rpm_g * T_g + d5 * (T_g**2)
           + d6 * (rpm_g**3) + d7 * (rpm_g**2) * T_g + d8 * rpm_g * (T_g**2) + d9 * (T_g**3))
    return np.clip(eta, 0.1, 1.0)

rho_fuel = 740.0

idx_2431 = np.argmin(np.abs(rpm_ice - 2431.57))
T_2431 = C_final[idx_2431]
P_ice_2431 = P_final[idx_2431]                                            
eta_gen_2431 = get_eta_gen(2431.57, T_2431)                               
P_gen_2431 = P_ice_2431 * eta_ice_to_gen * eta_gen_2431                   
bsfc_2431 = get_bsfc(2431.57, T_2431)                                     
flow_L_h_m1 = (bsfc_2431 * (P_ice_2431 / 1000.0)) / rho_fuel              


idx_max = np.argmax(P_final)
P_ice_max = P_final[idx_max]
eta_gen_max = get_eta_gen(rpm_ice[idx_max], C_final[idx_max])
P_gen_max = P_ice_max * eta_ice_to_gen * eta_gen_max


def compute_modes(v_ms):
    v_kmh = v_ms * 3.6
    omega = (v_ms / R_e) * i_gear
    torque = (F_res(v_ms, 0) * R_e) / (i_gear * eta_t)

    # Electric motor energy consumption
    F_mot = F_res(v_ms, 0) / (eta_t * efficiency_motor(omega, torque))
    energy_kwh_100km = F_mot * 1000.0 / 36000.0
    P_car_elec = F_mot * v_ms  

    # MODE 1
    fuel_m1 = (flow_L_h_m1 / v_kmh) * 100.0                              
    E_recharged_m1 = (P_gen_2431 / 1000.0) * (100.0 / v_kmh)              
    P_bus_m1 = P_gen_2431 - P_car_elec  # Net power at DC bus [W]

    if P_bus_m1 >= 0:
        P_bat_m1_internal = P_bus_m1 * eta_bat       # Charging loss
    else:
        P_bat_m1_internal = P_bus_m1 / eta_bat       # Discharging loss

    delta_bat_m1 = (P_bat_m1_internal / 1000.0) * (100.0 / v_kmh)  # [kWh/100km]                     

    # MODE 2
    if P_car_elec >= P_gen_max:
        rpm_opt = rpm_ice[idx_max]
        T_opt = C_final[idx_max]
        P_ice_m2 = P_ice_max
        eta_gen_m2 = eta_gen_max
        bsfc_opt = get_bsfc(rpm_opt, T_opt)
    else:
        T_req = P_car_elec / (omega_ice * eta_ice_to_gen * 0.90) # 0.90 = first iteration guess
        for _ in range(2):
            eta_g_curve = get_eta_gen(rpm_ice, np.clip(T_req, 0, C_final))
            T_req = P_car_elec / (omega_ice * eta_ice_to_gen * eta_g_curve)

        valid = T_req <= C_final
        rpm_valid = rpm_ice[valid]
        T_valid = T_req[valid]
        eta_g_valid = get_eta_gen(rpm_valid, T_valid)
        bsfc_valid = get_bsfc(rpm_valid, T_valid)
        bsfc_el_valid = bsfc_valid / (eta_ice_to_gen * eta_g_valid)
        
        best_i = np.argmin(bsfc_el_valid)
        rpm_opt = rpm_valid[best_i]
        T_opt = T_valid[best_i]
        eta_gen_m2 = eta_g_valid[best_i]
        bsfc_opt = bsfc_valid[best_i]
        P_ice_m2 = T_opt * (rpm_opt * 2 * np.pi / 60.0)

    P_gen_m2 = P_ice_m2 * eta_ice_to_gen * eta_gen_m2
    flow_L_h_m2 = (bsfc_opt * (P_ice_m2 / 1000.0)) / rho_fuel
    fuel_m2 = (flow_L_h_m2 / v_kmh) * 100.0                               
    E_recharged_m2 = (P_gen_m2 / 1000.0) * (100.0 / v_kmh)                
    delta_bat_m2 = E_recharged_m2 - energy_kwh_100km                      

    return (energy_kwh_100km, P_car_elec / 1000.0,
            fuel_m1, E_recharged_m1, delta_bat_m1,
            fuel_m2, E_recharged_m2, delta_bat_m2, rpm_opt, T_opt)

# =======================================
# 6A : Constant speeds values
# =======================================
v_test = np.array([30, 50, 100, 120]) / 3.6

for v_i in v_test:
    (e_car, p_car, f_m1, er_m1, db_m1, f_m2, er_m2, db_m2, rpm_opt, T_opt) = compute_modes(v_i)
    print(f"=== Vehicle Speed : {v_i * 3.6:.0f} km/h | Electric Energy Consumption : {e_car:.2f} kWh/100km (P = {p_car:.2f} kW) ===")
    print(f"  [Mode 1 (fixed 2431 RPM)] Fuel Consumption: {f_m1:.2f} L/100km | Recharged Electric Energy: {er_m1:.2f} kWh/100km | Net Battery Energy: {db_m1:+.2f} kWh/100km")
    print(f"  [Mode 2 (Load following)]  Fuel Consumption: {f_m2:.2f} L/100km | ICE Operating Point: {rpm_opt:.0f} RPM, {T_opt:.1f} Nm | Net Battery Energy: {db_m2:+.2f} kWh/100km\n")

# =======================================
# 6B : Constant speeds curves 
# =======================================
v_curve = np.linspace(10, 150, 300) / 3.6  

res = np.array([compute_modes(vi) for vi in v_curve])
v_kmh_curve = v_curve * 3.6

e_car_c = res[:, 0]                     
p_car_kw_c = res[:, 1]                  
f_m1_c, er_m1_c, db_m1_c = res[:, 2], res[:, 3], res[:, 4]
f_m2_c, er_m2_c, db_m2_c = res[:, 5], res[:, 6], res[:, 7]

mask_m2 = (p_car_kw_c * 1000.0) <= P_gen_max
v_max_m2 = v_kmh_curve[mask_m2][-1]
print(f"Maximal speed in Mode 2 (battery depleted) : {v_max_m2:.1f} km/h")

flow_m2_L_h = f_m2_c[mask_m2] * (v_kmh_curve[mask_m2] / 100.0)
duration_m2_h = fuel_tank / flow_m2_L_h
duration_m1_h = fuel_tank / flow_L_h_m1


""" -----------------------WLTP--------------------------"""

alpha_regen = 1.0
battery_capacity = 18.8

df = pd.read_excel("WLTP.xlsx", skiprows=0, decimal=",")

phase = df['Phase'].to_numpy()[1:]  # string says which phase we are in
total_time = df['Total elapsed time'].to_numpy()[1:]  # [s]
phase_time = df['Phase elapsed time'].to_numpy()[1:]  # [s]
speed = df['WLTC class 3, version 5, vehicle speed'].to_numpy()[1:]  # [km/h]
speed = speed / 3.6  # [m/s]
dv_dt = np.gradient(speed, total_time)
delta_t = 1  # [s]
delta_x = speed * delta_t
E_tot = 0  # J, cumulative



def Power_regen(v, dv_dt):
    """The absolute value of regen power, following chap 5 slide 14 convention
    The way the max regen power is handled is : 
    compute the mechanical power, multiplied by motor efficiency => gives the electrical power delivered to the battery
    then cap this power to the battery at 50kW
    By capping after having computed the efficiency we could apply the efficiency in an extrapolated region (beyond T_max & P_max)
    but if we applied capping onto mechanical power we would never reach the 50kW power delivered to battery
    """

    # net force available for regen (deleration is due partly to f_res)
    F_mot = (F_acc(m_e, dv_dt) + F_res(v, 0))

    omega = (v / R_e) * i_gear
    torque = abs((F_mot * R_e) / (i_gear * eta_t))
    eta = efficiency_regen(omega, torque) * eta_t

    P_mot = F_mot * v

    if P_mot >= 0:
        return 0.0
    else:
        P_bat = np.abs(P_mot) * eta * alpha_regen
        return min(50000, P_bat)


def Power_consumption(v, dv_dt):
    # tractive force by motor = force to accelerate + to fight road resistance
    F_mot = (F_acc(m_e, dv_dt) + F_res(v, 0))

    omega = (v / R_e) * i_gear
    torque = abs((F_mot * R_e) / (i_gear * eta_t))
    eta = efficiency_motor(omega, torque) * eta_t

    P_mot = F_mot * v

    if P_mot < 0:
        return 0.0
    else:
        P_bat = np.abs(P_mot) / eta
        return P_bat


p_cons_array = np.zeros(len(total_time))  # array for debug
p_regen_array = np.zeros(len(total_time))  # array for debug
total_distance = np.sum(speed * delta_t)
T_WLTP = np.zeros(len(total_time))
omega_WLTP = np.zeros(len(total_time))

for i in range(len(speed)):
    p_cons_array[i] = Power_consumption(float(speed[i]), float(dv_dt[i]))
    p_regen_array[i] = -Power_regen(float(speed[i]), float(dv_dt[i]))
    E_tot += Power_consumption(speed[i], dv_dt[i]) * delta_t
    E_tot -= Power_regen(speed[i], dv_dt[i]) * delta_t
    omega_WLTP[i] = speed[i] * i_gear/R_e

    F_mot = (F_acc(m_e, dv_dt[i]) + F_res(speed[i], 0))
    T_WLTP[i] = F_mot * R_e/i_gear


E_tot_kWh = E_tot / 3_600_000.0
total_distance_km = total_distance / 1000.0
WLTP_consumption = (E_tot_kWh / total_distance_km) * 100.0

def get_bsfc(rpm, T):
    c0, c1, c2 = 4.726e2, -5.426e-2, -7.736
    c3, c4, c5 = 9.845e-6, 1.308e-4, 9.346e-2
    return c0 + c1*rpm + c2*T + c3*(rpm**2) + c4*rpm*T + c5*(T**2)

def get_eta_gen(rpm_ice_val, T_ice_val):
    rpm_g = rpm_ice_val * i_gen
    T_g = (T_ice_val * eta_ice_to_gen) / i_gen
    eta = (d0
           + d1 * rpm_g + d2 * T_g
           + d3 * (rpm_g**2) + d4 * rpm_g * T_g + d5 * (T_g**2)
           + d6 * (rpm_g**3) + d7 * (rpm_g**2) * T_g + d8 * rpm_g * (T_g**2) + d9 * (T_g**3))
    return np.clip(eta, 0.1, 1.0)


P_net_car = p_cons_array + p_regen_array


idx_max = np.argmax(P_final)
P_ice_max = P_final[idx_max]
eta_gen_max = get_eta_gen(rpm_ice[idx_max], C_final[idx_max])
P_gen_max = P_ice_max * eta_ice_to_gen * eta_gen_max

# ==============================================================================
# PRE CALCULATION FOR OPTIMAL CONTROL
# ==============================================================================
P_gen_lut = np.linspace(100, P_gen_max, 300)
flow_lut_L_h = np.zeros_like(P_gen_lut)

for k, p_el in enumerate(P_gen_lut):
    
    T_req = p_el / (omega_ice * eta_ice_to_gen * 0.90)
    for _ in range(2):
        eta_g_curve = get_eta_gen(rpm_ice, np.clip(T_req, 0, C_final))
        T_req = p_el / (omega_ice * eta_ice_to_gen * eta_g_curve)

    valid = T_req <= C_final
    rpm_v, T_v = rpm_ice[valid], T_req[valid]
    eta_g_v = get_eta_gen(rpm_v, T_v)
    bsfc_v = get_bsfc(rpm_v, T_v)
    bsfc_el_v = bsfc_v / (eta_ice_to_gen * eta_g_v)

    best_i = np.argmin(bsfc_el_v)
    P_ice_opt = T_v[best_i] * (rpm_v[best_i] * 2 * np.pi / 60.0)
    flow_lut_L_h[k] = (bsfc_v[best_i] * (P_ice_opt / 1000.0)) / rho_fuel

# ==============================================================================
# MODE 1 : 2431.57 RPM CONSTANT
# ==============================================================================
idx_2431 = np.argmin(np.abs(rpm_ice - 2431.57))
T_2431 = C_final[idx_2431]
P_ice_2431 = P_final[idx_2431]
eta_gen_2431 = get_eta_gen(2431.57, T_2431)
P_gen_2431 = P_ice_2431 * eta_ice_to_gen * eta_gen_2431
flow_L_h_m1 = (get_bsfc(2431.57, T_2431) * (P_ice_2431 / 1000.0)) / rho_fuel

P_rex_m1 = np.full_like(total_time, P_gen_2431, dtype=float)
P_bus_m1 = P_rex_m1 - P_net_car  # [W]
P_bat_m1 = np.where(P_bus_m1 >= 0, P_bus_m1 * eta_bat, P_bus_m1 / eta_bat)
E_bat_cum_m1 = np.cumsum(P_bat_m1 * delta_t) / 3_600_000.0
fuel_cum_m1 = np.cumsum(np.full_like(total_time, flow_L_h_m1 * delta_t / 3600.0, dtype=float))

# ==============================================================================
# MODE 2 : OPTIMAL CONTROL
# ==============================================================================
P_rex_m2 = np.zeros_like(total_time, dtype=float)
flow_m2_s = np.zeros_like(total_time, dtype=float)

for i in range(len(total_time)):
    if P_net_car[i] <= 0:
        P_rex_m2[i] = 0.0
        flow_m2_s[i] = 0.0
    else:
        p_gen_out = min(P_net_car[i], P_gen_max)
        P_rex_m2[i] = p_gen_out
        flow_m2_s[i] = np.interp(p_gen_out, P_gen_lut, flow_lut_L_h) / 3600.0

P_bat_m2 = P_rex_m2 - P_net_car
E_bat_cum_m2 = np.cumsum(P_bat_m2 * delta_t) / 3_600_000.0
fuel_cum_m2 = np.cumsum(flow_m2_s * delta_t) 

# ==============================================================================
# TOTAL DRIVING RANGES (WLTP - SCALARS)
# ==============================================================================
E_rex_cycle_m1 = np.sum(P_rex_m1 * delta_t) / 3_600_000.0  # [kWh]
E_rex_cycle_m2 = np.sum(P_rex_m2 * delta_t) / 3_600_000.0  # [kWh]

# Mode 1 (with eta_bat): separate direct-to-motor energy vs surplus stored in battery
P_direct_wltp = np.minimum(P_rex_m1, np.maximum(P_net_car, 0.0))
P_surplus_wltp = np.maximum(P_rex_m1 - np.maximum(P_net_car, 0.0), 0.0)
E_rex_eff_cycle_m1 = np.sum((P_direct_wltp + P_surplus_wltp * (eta_bat**2)) * delta_t) / 3_600_000.0

E_tank_elec_m1 = fuel_tank * (E_rex_eff_cycle_m1 / fuel_cum_m1[-1])
E_tank_elec_m2 = fuel_tank * (E_rex_cycle_m2 / fuel_cum_m2[-1])

E_bat_usable = battery_capacity * eta_bat

autonomy_ev = (battery_capacity / WLTP_consumption) * 100.0
autonomy_m1 = ((E_bat_usable + E_tank_elec_m1) / WLTP_consumption) * 100.0
autonomy_m2 = ((battery_capacity + E_tank_elec_m2) / WLTP_consumption) * 100.0

# ==============================================================================
# TOTAL DRIVING RANGES (CONSTANT SPEEDS - ARRAYS FOR PLOT)
# ==============================================================================
t_tank_h = fuel_tank / flow_L_h_m1
P_direct_kW = np.minimum(P_gen_2431 / 1000.0, p_car_kw_c)
P_surplus_kW = np.maximum((P_gen_2431 / 1000.0) - p_car_kw_c, 0.0)

E_tank_m1_c = (P_direct_kW + P_surplus_kW * (eta_bat**2)) * t_tank_h
E_tank_m2_c = fuel_tank * (er_m2_c[mask_m2] / f_m2_c[mask_m2])

auto_ev_c = (battery_capacity / e_car_c) * 100.0
auto_m1_c = ((E_bat_usable + E_tank_m1_c) / e_car_c) * 100.0
auto_m2_c = ((battery_capacity + E_tank_m2_c) / e_car_c[mask_m2]) * 100.0

                
print("================ WLTP : MODE 1 (FIXED 2431 RPM) ================")
print(f"Fuel Consummed In Cycle : {fuel_cum_m1[-1]:.3f} L")
print(f"Fuel Consumption L/100km        : {(fuel_cum_m1[-1] / total_distance_km) * 100:.2f} L/100km")
print(f"Energy Produced by REX      : {np.sum(P_rex_m1 * delta_t)/3_600_000:.2f} kWh")
print(f"Net Battery Energy  : {E_bat_cum_m1[-1]:+.2f} kWh \n")

pct_off = np.mean(P_rex_m2 == 0) * 100
print("================ WLTP : MODE 2 (Load following) ================")
print(f"Fuel Consummed In Cycle : {fuel_cum_m2[-1]:.3f} L")
print(f"Fuel Consumption L/100km        : {(fuel_cum_m2[-1] / total_distance_km) * 100:.2f} L/100km")
print(f"Energy Produced by REX     : {np.sum(P_rex_m2 * delta_t)/3_600_000:.2f} kWh")
print(f"Net Battery Energy  : {E_bat_cum_m2[-1]:+.2f} kWh")
print(f"Total Time ICE Off    : {pct_off:.1f} % of cycle\n")

print(f"=== Total Driving Range (Electric Consumption = {WLTP_consumption:.2f} kWh/100km) ===")
print(f"100% Electric : {autonomy_ev:.1f} km")
print(f"Mode 1 : {autonomy_m1:.1f} km  (+{autonomy_m1 - autonomy_ev:.1f} km with ReX, {E_tank_elec_m1:.1f} kWh)")
print(f"Mode 2 : {autonomy_m2:.1f} km  (+{autonomy_m2 - autonomy_ev:.1f} km with ReX, {E_tank_elec_m2:.1f} kWh)")


""" SOC """

SOC_init = 40.0  

E_bat_cum_ev = np.cumsum(-P_net_car * delta_t) / 3_600_000.0  # Full electric, no REX

SOC_ev = np.clip(SOC_init + (E_bat_cum_ev / battery_capacity) * 100.0, 0, 100)
SOC_m1 = np.clip(SOC_init + (E_bat_cum_m1 / battery_capacity) * 100.0, 0, 100)
SOC_m2 = np.clip(SOC_init + (E_bat_cum_m2 / battery_capacity) * 100.0, 0, 100)

print(f"Initial SOC : {SOC_init:.1f} %")
print(f"Final SOC (100% Electric) : {SOC_ev[-1]:.2f} %")
print(f"Final SOC (Mode 1): {SOC_m1[-1]:.2f} %")
print(f"Final SOC (Mode 2)   : {SOC_m2[-1]:.2f} %")


""" -----------------------CHARGING MODE 1--------------------------"""

SOC_start = 40.0
SOC_target = 60.0
delta_E_target = ((SOC_target - SOC_start) / 100.0) * battery_capacity 

t_tank_max_h = fuel_tank / flow_L_h_m1

speeds_kmh = np.linspace(0, 130, 261) 
t_to_80_h = np.full_like(speeds_kmh, np.nan)
SOC_after_tank = np.zeros_like(speeds_kmh)

for i, v_kmh in enumerate(speeds_kmh):
    v_ms = v_kmh / 3.6
    if v_ms == 0:
        P_car_elec = 0.0
    else:
        omega = (v_ms / R_e) * i_gear
        torque = (F_res(v_ms, 0) * R_e) / (i_gear * eta_t)
        F_mot = F_res(v_ms, 0) / (eta_t * efficiency_motor(omega, torque))
        P_car_elec = F_mot * v_ms  

    
    P_net_charge_kW = ((P_gen_2431 - P_car_elec)*eta_bat) / 1000.0

    
    if P_net_charge_kW > 0.05:
        t_to_80_h[i] = delta_E_target / P_net_charge_kW

    
    delta_E_tank = P_net_charge_kW * t_tank_max_h  
    SOC_after_tank[i] = np.clip(SOC_start + (delta_E_tank / battery_capacity) * 100.0, 0, 100)


print(f"Driving Range for 9L in Mode 1 : {t_tank_max_h:.2f} h ({t_tank_max_h*60:.0f} min)")
print(f"Energy to charge (40% -> 60%)       : {delta_E_target:.2f} kWh\n")

for v_check in [0, 30, 50, 70, 80, 90]:
    idx = np.argmin(np.abs(speeds_kmh - v_check))
    t_val = t_to_80_h[idx]
    soc_end = SOC_after_tank[idx]
    if np.isnan(t_val):
        print(f"At {v_check:3d} km/h : Impossible Charging (discharge) | SOC after 9 L : {soc_end:.1f} %")
    else:
        fuel_needed = t_val * flow_L_h_m1
        status = "OK" if fuel_needed <= fuel_tank else f"Impossible on 1 full tank ({fuel_needed:.1f} L required)"
        print(f"At {v_check:3d} km/h : 40%->60% in {t_val:.2f} h ({v_check*t_val:.0f} km) | {status} | SOC after 9 L : {soc_end:.1f} %")