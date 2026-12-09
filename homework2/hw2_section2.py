''' GEOMETRY & MASS '''
m_curb = 1195 #kg
m_driver = 75 #kg
m_ice = 120
m = m_curb + m_driver + m_ice #kg
length = 3.999 #m
width = 1.775 #m
height = 1.597 #m
L = 2.570 #m
b_cg = 0.56*L #m
c_cg = 0.44*L #m
h_cg = 0.49 #m

'''TRANSMISSION & TIRE '''
# 19 inches rim; /39.37 converts inches in meters; 0.7*155 is thickness of tire
D_wheel = (( 19 / 39.37 ) + ( 155 * 0.7 * 2)*10**-3)
eta_t = 0.95 #-
i_gear = 9.665 #-
f0 = 0.008
f2 = 0.4e-7
R_e = 0.339 #m

''' ENGINE '''
P_1p = 125e3 #W
P_1n = 75e3 #W
C_max = 250 #Nm
omega_b = 4800 * (2*np.pi / 60) #rad/s
E_bat = 22.6e3 #Wh
J_mot = 0.025 #kg m^2

'''RANGE EXTENDER'''
P1_ice = 28e3 #W
omega1_ice = 5000 * (2*np.pi/60) #RPM
C2_ice = 56 #Nm
omega2_ice = 4500 * (2*np.pi/60) #RPM
n_cyl = 2
V_d = 647e-6 #m**3
stroke = 66 #mm
bore = 79 #mm
P_max_gen = 26.6e3 #W
fuel_tank = 9 #L
i_gen = 2
eta_ice_to_gen = 0.975


''' OTHER '''
g = 9.81 #m/s**2
rho = 1.23 #kg/m**3
S = 2.38 #m**2
C_x = 0.3 #-

''' GENERATOR '''
C_max_gen = 80 #Nm (based on figure in statement, approximation)
omega_b_gen = 5000 * (2*np.pi/60) #rad/s (based on figure in statement, approximation)
rpm_b_gen = 5000 # RPM
P_max_gen = C_max_gen * omega_b_gen #W