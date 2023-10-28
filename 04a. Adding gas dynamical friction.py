from internal_structure import *
from utils import *

# -----------------------------------------------------------------------------------------
# Some hard coded utility functions.
# -----------------------------------------------------------------------------------------

# GDF.

def F(r, phi, vr, vphi, GB=False):
    v = np.sqrt((vr**2) + (r**2)*(vphi**2))
    Mach = v/cs(r)
    if GB == False:
        # rcoll = R2
        bmin = max(G*(m(r) + m2)/(v**2), R2)
    else:
        rcoll = he_core_radius + R2
        bmin = max(G*(m(r) + m2)/(v**2), rcoll)
    bmax = 2*r
    Lambda = bmax/bmin
    
    a = 2*np.pi*(G**2)*m2*rho(r) / (v**3)
    
    if (Mach<1):
        return a*np.log((1+Mach)/(1-Mach)*np.exp(-2*Mach))
    else:
        return a*np.log(Lambda**2 - ((Lambda**2)/(Mach**2)))

# Defining f_i for the RKF method.

def f1(t, r, phi, vr, vphi):
    # \dot{r}
    return vr

def f2(t, r, phi, vr, vphi):
    # \dot{\phi}
    return vphi

def f3(t, r, phi, vr, vphi, GB=False):
    # \dot{v}_{r}
    if r <= R1:
        return r*(vphi**2) - G*(m(r) + m2)/(r**2) - F(r, phi, vr, vphi, GB=False)*vr
    else:
        return r*(vphi**2) - G*M/(r**2) 

def f4(t, r, phi, vr, vphi, GB=False):
    # \dot{v}_{\phi}
    if r <= R1:
        return -2*(vr/r)*vphi - F(r, phi, vr, vphi, GB=False)*vphi
    else:
        return -2*(vr/r)*vphi

# A readjusted definition of F that takes in and returns arrays. This will be needed for plotting later on.
def F_plot(r, phi, vr, vphi):
    v = np.sqrt((vr**2) + (r**2)*(vphi**2))
    Mach = v / cs(r)
    # rcoll = R2
    bmin = np.maximum(G * (m(r) + m2) / (v**2), R2)
    bmax = 2 * r
    Lambda = bmax / bmin
    
    a = 2 * np.pi * (G**2) * m2 * rho(r) / (v**3)
    
    # Create boolean masks for the two cases.
    mach_less_than_1 = Mach < 1
    
    result = np.empty_like(Mach)
    
    # Calculate values based on conditions.
    if np.any(mach_less_than_1):
        result[mach_less_than_1] = a[mach_less_than_1] * np.log((1 + Mach[mach_less_than_1]) / (1 - Mach[mach_less_than_1]) * np.exp(-2 * Mach[mach_less_than_1]))

    if np.any(~mach_less_than_1):
        result[~mach_less_than_1] = a[~mach_less_than_1] * np.log(Lambda[~mach_less_than_1]**2 - (Lambda[~mach_less_than_1]**2) / (Mach[~mach_less_than_1]**2))
    
    return result

# Another definition of F_GDF, calculates based on circular motions.
def F_GDF(r):
    v = np.sqrt(G * (m(r) + m2) / r)
    Mach = v / cs(r)
    bmin = np.maximum(G * (m(r) + m2) / (v**2), R2)
    bmax = 2 * r
    Lambda = bmax / bmin
    a = 2 * np.pi * (G**2) * m2 * rho(r) / (v**2)

    result = np.empty_like(r)

    # Create boolean masks for the two cases.
    mach_less_than_1 = Mach < 1

    # Calculate values based on conditions.
    if np.any(mach_less_than_1):
        result[mach_less_than_1] = a[mach_less_than_1] * np.log((1 + Mach[mach_less_than_1]) / (1 - Mach[mach_less_than_1]) * np.exp(-2 * Mach[mach_less_than_1]))

    if np.any(~mach_less_than_1):
        result[~mach_less_than_1] = a[~mach_less_than_1] * np.log(Lambda[~mach_less_than_1]**2 - (Lambda[~mach_less_than_1]**2) / (Mach[~mach_less_than_1]**2))

    return result

gamma = 5/3

def cs(r):
    return np.sqrt(gamma*k_B*T(r)/m_p)

# Folder to save orbit coordinates.
folder_name = "04a - Results"

# -----------------------------------------------------------------------------------------
# Solution 01a: Initial conditions for circular Keplerian orbit - M_{MS}=1.0.
# -----------------------------------------------------------------------------------------

index = 299
filename1 = "one_solar_mass/trimmed_history.data"
filename2 = "one_solar_mass/profile9.data"

star_age, m1, R1, he_core_mass, he_core_radius, m, rho, T, P = internal_structure(filename1=filename1,
                                                                                  filename2=filename2,
                                                                                  index=index)

plot_GDF(m=m, T=T, radius=R1)

m2 = 0.5 ; M = m1 + m2 ; mu = (m1*m2)/M # m1 -> Mms, m2 -> Mwd

R2 = R_WD(m2)

print(f"Main Sequence Star Radius: {R1:.3f} [Rsun], White Dwarf Radius: {R2:.3f} [Rsun], Main Sequence Star Surface Temperature: {T(R1):.3f} [K].")

r0 = R1 - R2 ; phi0 = 0
vr0 = 0 ; vphi0 = np.sqrt((G*M/(r0**3)))
Timescale = np.sqrt((4*(np.pi**2)*(r0**3))/(G*M))
print(f"Gravitational Timescale: {Timescale:.5f} days")

plot_F(R1, R2, F_GDF, type="GDF")
plt.savefig("04a - Force - 01.pdf", dpi=600) 
plt.savefig("04a - Force - 01.png", dpi=600) 

max_t = 10000
t0 = 0 ; tf = max_t*Timescale ; h = 1e-3

t_RKF, r_RKF, phi_RKF, vr_RKF, vphi_RKF = RKF_system_4(R1, 4*R2,
                                                       f1, f2, f3, f4, h, t0, tf, r0, phi0, vr0, vphi0)
print(f"Orbital evolution lasted for t = {t_RKF[-1]:.5F} days.")

data_dict = {
    "t_RKF": t_RKF,
    "r_RKF": r_RKF,
    "phi_RKF": phi_RKF,
    "vr_RKF": vr_RKF,
    "vphi_RKF": vphi_RKF
}
file_name = "04a - 01.pkl"
save_data_to_file(data_dict, folder_name, file_name)

t_DP, r_DP, phi_DP, vr_DP, vphi_DP = Dormand_Prince_system_4(R1, 4*R2,
                                                         f1, f2, f3, f4, h, t0, tf, r0, phi0, vr0, vphi0)
print(f"Orbital evolution lasted for t = {t_DP[-1]:.5F} days.")

data_dict = {
    "t_DP": t_DP,
    "r_DP": r_DP,
    "phi_DP": phi_DP,
    "vr_DP": vr_DP,
    "vphi_DP": vphi_DP
}
file_name = "04a - 02.pkl"
save_data_to_file(data_dict, folder_name, file_name)

x_RKF, y_RKF, x_DP, y_DP, x1_RKF, x2_RKF, y1_RKF, y2_RKF, x1_DP, x2_DP, y1_DP, y2_DP = \
get_x_y_coordinates(r_1=r_RKF, phi_1=phi_RKF, vr_1=vr_RKF, vphi_1=vphi_RKF,
                      r_2=r_DP, phi_2=phi_DP, vr_2=vr_DP, vphi_2=vphi_DP,
                      m1=m1, m2=m2, M=M)

v_RKF, v_DP = velocity(r_1=r_RKF, phi_1=phi_RKF, vr_1=vr_RKF, vphi_1=vphi_RKF,
                       r_2=r_DP, phi_2=phi_DP, vr_2=vr_DP, vphi_2=vphi_DP)

plot_orbital_separation(x_1=x_RKF, y_1=y_RKF,
                        x_2=x_DP, y_2=y_DP)
plt.savefig("04a - 01.pdf", dpi=600) 
plt.savefig("04a - 01.png", dpi=600) 

plot_two_bodies(x1_1=x1_RKF, y1_1=y1_RKF, x2_1=x2_RKF, y2_1=y2_RKF,
                x1_2=x1_DP, y1_2=y1_DP, x2_2=x2_DP, y2_2=y2_DP)
plt.savefig("04a - 02.pdf", dpi=600) 
plt.savefig("04a - 02.png", dpi=600) 

E_RKF, E_DP = energy(r_1=r_RKF, phi_1=phi_RKF, vr_1=vr_RKF, vphi_1=vphi_RKF,
                     r_2=r_DP, phi_2=phi_DP, vr_2=vr_DP, vphi_2=vphi_DP,
                     G=G, mu=mu, M=M)

t_e1, t_e2, t_phi_max_RKF, t_phi_min_RKF, t_phi_max_DP, t_phi_min_DP, phi_max_DP, phi_min_DP, phi_max_RKF, phi_min_RKF, e_DP, e_RKF = \
eccentricity(r_1=r_RKF, phi_1=phi_RKF, vr_1=vr_RKF, vphi_1=vphi_RKF,
             r_2=r_DP, phi_2=phi_DP, vr_2=vr_DP, vphi_2=vphi_DP,
             max_t1=t_RKF[-1], max_t2=t_DP[-1])

time_plots(t_e1=t_e1, t_e2=t_e2,
           t_1=t_RKF, r_1=r_RKF, phi_1=phi_RKF, vr_1=vr_RKF, vphi_1=vphi_RKF, E_1=E_RKF, e_1=e_RKF,
           t_2=t_DP, r_2=r_DP, phi_2=phi_DP, vr_2=vr_DP, vphi_2=vphi_DP, E_2=E_DP, e_2=e_DP)
plt.savefig("04a - 03.pdf", dpi=600) 
plt.savefig("04a - 03.png", dpi=600) 
plt.show()

time_velocity_plots(t_1=t_RKF, r_1=r_RKF, phi_1=phi_RKF, vr_1=vr_RKF, vphi_1=vphi_RKF, E_1=E_RKF, e_1=e_RKF, v_1=v_RKF,
                    t_2=t_DP, r_2=r_DP, phi_2=phi_DP, vr_2=vr_DP, vphi_2=vphi_DP, E_2=E_DP, e_2=e_DP, v_2=v_DP)
plt.savefig("04a - 04.pdf", dpi=600) 
plt.savefig("04a - 04.png", dpi=600) 

angle_plots(t_phi_min_1=t_phi_min_RKF, t_phi_max_1=t_phi_max_RKF,
            t_phi_min_2=t_phi_min_DP, t_phi_max_2=t_phi_max_DP,
            phi_max_1=phi_max_RKF, phi_min_1=phi_min_RKF,
            phi_max_2=phi_max_DP, phi_min_2=phi_min_DP)
plt.savefig("04a - 05.pdf", dpi=600) 
plt.savefig("04a - 05.png", dpi=600) 

E_dot_DP, E_dot_RKF, E_dot_GW_DP, E_dot_GW_RKF = dEdt(t1=t_DP, r1=r_DP, E1=E_DP, t2=t_RKF, r2=r_RKF, E2=E_RKF, m=m, Mwd=m2)

plot_energy_loss(r1=r_DP, r2=r_RKF, dEdt1=E_dot_DP, dEdt2=E_dot_RKF, dEdt3=E_dot_GW_DP, dEdt4=E_dot_GW_RKF)
plt.savefig("04a - 06.pdf", dpi=600) 
plt.savefig("04a - 06.png", dpi=600) 

# -----------------------------------------------------------------------------------------
# Solution 01b: e_i=0.2 - M_{MS}=1.0.
# -----------------------------------------------------------------------------------------

e0 = 0.2
rp = R1 - R2
r0 = ((1+e0)/(1-e0))*rp ; phi0 = 0
vr0 = 0 ; vphi0 = np.sqrt((G*M/(r0**3))*(1-e0))
Timescale = np.sqrt((4*(np.pi**2)*(r0**3))/(G*M))
print(f"Gravitational Timescale: {Timescale:.5f} days")

max_t = 10000
t0 = 0 ; tf = max_t*Timescale ; h = 1e-3

t_RKF, r_RKF, phi_RKF, vr_RKF, vphi_RKF = RKF_system_4(R1, 4*R2,
                                                       f1, f2, f3, f4, h, t0, tf, r0, phi0, vr0, vphi0)
print(f"Orbital evolution lasted for t = {t_RKF[-1]:.5F} days.")

data_dict = {
    "t_RKF": t_RKF,
    "r_RKF": r_RKF,
    "phi_RKF": phi_RKF,
    "vr_RKF": vr_RKF,
    "vphi_RKF": vphi_RKF
}
file_name = "04a - 03.pkl"
save_data_to_file(data_dict, folder_name, file_name)

t_DP, r_DP, phi_DP, vr_DP, vphi_DP = Dormand_Prince_system_4(R1, 4*R2,
                                                         f1, f2, f3, f4, h, t0, tf, r0, phi0, vr0, vphi0)
print(f"Orbital evolution lasted for t = {t_DP[-1]:.5F} days.")

data_dict = {
    "t_DP": t_DP,
    "r_DP": r_DP,
    "phi_DP": phi_DP,
    "vr_DP": vr_DP,
    "vphi_DP": vphi_DP
}
file_name = "04a - 04.pkl"
save_data_to_file(data_dict, folder_name, file_name)

x_RKF, y_RKF, x_DP, y_DP, x1_RKF, x2_RKF, y1_RKF, y2_RKF, x1_DP, x2_DP, y1_DP, y2_DP = \
get_x_y_coordinates(r_1=r_RKF, phi_1=phi_RKF, vr_1=vr_RKF, vphi_1=vphi_RKF,
                    r_2=r_DP, phi_2=phi_DP, vr_2=vr_DP, vphi_2=vphi_DP,
                    m1=m1, m2=m2, M=M)

v_RKF, v_DP = velocity(r_1=r_RKF, phi_1=phi_RKF, vr_1=vr_RKF, vphi_1=vphi_RKF,
                       r_2=r_DP, phi_2=phi_DP, vr_2=vr_DP, vphi_2=vphi_DP)

plot_orbital_separation(x_1=x_RKF, y_1=y_RKF,
                        x_2=x_DP, y_2=y_DP)
plt.savefig("04a - 07.pdf", dpi=600) 
plt.savefig("04a - 07.png", dpi=600) 

plot_two_bodies(x1_1=x1_RKF, y1_1=y1_RKF, x2_1=x2_RKF, y2_1=y2_RKF,
                x1_2=x1_DP, y1_2=y1_DP, x2_2=x2_DP, y2_2=y2_DP)
plt.savefig("04a - 08.pdf", dpi=600) 
plt.savefig("04a - 08.png", dpi=600) 

E_RKF, E_DP = energy(r_1=r_RKF, phi_1=phi_RKF, vr_1=vr_RKF, vphi_1=vphi_RKF,
                     r_2=r_DP, phi_2=phi_DP, vr_2=vr_DP, vphi_2=vphi_DP,
                     G=G, mu=mu, M=M)

t_e1, t_e2, t_phi_max_RKF, t_phi_min_RKF, t_phi_max_DP, t_phi_min_DP, phi_max_DP, phi_min_DP, phi_max_RKF, phi_min_RKF, e_DP, e_RKF = \
eccentricity(r_1=r_RKF, phi_1=phi_RKF, vr_1=vr_RKF, vphi_1=vphi_RKF,
             r_2=r_DP, phi_2=phi_DP, vr_2=vr_DP, vphi_2=vphi_DP,
             max_t1=t_RKF[-1], max_t2=t_DP[-1])

time_plots(t_e1=t_e1, t_e2=t_e2,
           t_1=t_RKF, r_1=r_RKF, phi_1=phi_RKF, vr_1=vr_RKF, vphi_1=vphi_RKF, E_1=E_RKF, e_1=e_RKF,
           t_2=t_DP, r_2=r_DP, phi_2=phi_DP, vr_2=vr_DP, vphi_2=vphi_DP, E_2=E_DP, e_2=e_DP)
plt.savefig("04a - 09.pdf", dpi=600) 
plt.savefig("04a - 09.png", dpi=600) 

time_velocity_plots(t_1=t_RKF, r_1=r_RKF, phi_1=phi_RKF, vr_1=vr_RKF, vphi_1=vphi_RKF, E_1=E_RKF, e_1=e_RKF, v_1=v_RKF,
                    t_2=t_DP, r_2=r_DP, phi_2=phi_DP, vr_2=vr_DP, vphi_2=vphi_DP, E_2=E_DP, e_2=e_DP, v_2=v_DP)
plt.savefig("04a - 10.pdf", dpi=600) 
plt.savefig("04a - 10.png", dpi=600) 

angle_plots(t_phi_min_1=t_phi_min_RKF, t_phi_max_1=t_phi_max_RKF,
            t_phi_min_2=t_phi_min_DP, t_phi_max_2=t_phi_max_DP,
            phi_max_1=phi_max_RKF, phi_min_1=phi_min_RKF,
            phi_max_2=phi_max_DP, phi_min_2=phi_min_DP)
plt.savefig("04a - 11.pdf", dpi=600) 
plt.savefig("04a - 11.png", dpi=600) 

E_dot_DP, E_dot_RKF, E_dot_GW_DP, E_dot_GW_RKF = dEdt(t1=t_DP, r1=r_DP, E1=E_DP, t2=t_RKF, r2=r_RKF, E2=E_RKF, m=m, Mwd=m2)

plot_energy_loss(r1=r_DP, r2=r_RKF, dEdt1=E_dot_DP, dEdt2=E_dot_RKF, dEdt3=E_dot_GW_DP, dEdt4=E_dot_GW_RKF)
plt.savefig("04a - 12.pdf", dpi=600) 
plt.savefig("04a - 12.png", dpi=600) 

# -----------------------------------------------------------------------------------------
# Solution 02a: Initial conditions for circular Keplerian orbit - M_{MS}=3.0.
# -----------------------------------------------------------------------------------------

index = 249
filename1 = "three_solar_mass/trimmed_history.data"
filename2 = "three_solar_mass/profile6.data"

star_age, m1, R1, he_core_mass, he_core_radius, m, rho, T, P = internal_structure(filename1=filename1,
                                                                                  filename2=filename2,
                                                                                  index=index)

plot_GDF(m=m, T=T, radius=R1)

m2 = 0.5 ; M = m1 + m2 ; mu = (m1*m2)/M # m1 -> Mms, m2 -> Mwd

R2 = R_WD(m2)

print(f"Main Sequence Star Radius: {R1:.3f} [Rsun], White Dwarf Radius: {R2:.3f} [Rsun], Main Sequence Star Surface Temperature: {T(R1):.3f} [K].")

r0 = R1 - R2 ; phi0 = 0
vr0 = 0 ; vphi0 = np.sqrt((G*M/(r0**3)))
Timescale = np.sqrt((4*(np.pi**2)*(r0**3))/(G*M))
print(f"Gravitational Timescale: {Timescale:.5f} days")

plot_F(R1, R2, F_GDF, type="GDF")
plt.savefig("04a - Force - 02.pdf", dpi=600) 
plt.savefig("04a - Force - 02.png", dpi=600) 

max_t = 10000
t0 = 0 ; tf = max_t*Timescale ; h = 1e-3

t_RKF, r_RKF, phi_RKF, vr_RKF, vphi_RKF = RKF_system_4(R1, 4*R2,
                                                       f1, f2, f3, f4, h, t0, tf, r0, phi0, vr0, vphi0)
print(f"Orbital evolution lasted for t = {t_RKF[-1]:.5F} days.")

data_dict = {
    "t_RKF": t_RKF,
    "r_RKF": r_RKF,
    "phi_RKF": phi_RKF,
    "vr_RKF": vr_RKF,
    "vphi_RKF": vphi_RKF
}
file_name = "04a - 05.pkl"
save_data_to_file(data_dict, folder_name, file_name)

t_DP, r_DP, phi_DP, vr_DP, vphi_DP = Dormand_Prince_system_4(R1, 4*R2,
                                                         f1, f2, f3, f4, h, t0, tf, r0, phi0, vr0, vphi0)
print(f"Orbital evolution lasted for t = {t_DP[-1]:.5F} days.")

data_dict = {
    "t_DP": t_DP,
    "r_DP": r_DP,
    "phi_DP": phi_DP,
    "vr_DP": vr_DP,
    "vphi_DP": vphi_DP
}
file_name = "04a - 06.pkl"
save_data_to_file(data_dict, folder_name, file_name)

x_RKF, y_RKF, x_DP, y_DP, x1_RKF, x2_RKF, y1_RKF, y2_RKF, x1_DP, x2_DP, y1_DP, y2_DP = \
get_x_y_coordinates(r_1=r_RKF, phi_1=phi_RKF, vr_1=vr_RKF, vphi_1=vphi_RKF,
                    r_2=r_DP, phi_2=phi_DP, vr_2=vr_DP, vphi_2=vphi_DP,
                    m1=m1, m2=m2, M=M)

v_RKF, v_DP = velocity(r_1=r_RKF, phi_1=phi_RKF, vr_1=vr_RKF, vphi_1=vphi_RKF,
                       r_2=r_DP, phi_2=phi_DP, vr_2=vr_DP, vphi_2=vphi_DP)

plot_orbital_separation(x_1=x_RKF, y_1=y_RKF,
                        x_2=x_DP, y_2=y_DP)
plt.savefig("04a - 13.pdf", dpi=600) 
plt.savefig("04a - 13.png", dpi=600) 

plot_two_bodies(x1_1=x1_RKF, y1_1=y1_RKF, x2_1=x2_RKF, y2_1=y2_RKF,
                x1_2=x1_DP, y1_2=y1_DP, x2_2=x2_DP, y2_2=y2_DP)
plt.savefig("04a - 14.pdf", dpi=600) 
plt.savefig("04a - 14.png", dpi=600) 

E_RKF, E_DP = energy(r_1=r_RKF, phi_1=phi_RKF, vr_1=vr_RKF, vphi_1=vphi_RKF,
                    r_2=r_DP, phi_2=phi_DP, vr_2=vr_DP, vphi_2=vphi_DP,
                    G=G, mu=mu, M=M)

t_e1, t_e2, t_phi_max_RKF, t_phi_min_RKF, t_phi_max_DP, t_phi_min_DP, phi_max_DP, phi_min_DP, phi_max_RKF, phi_min_RKF, e_DP, e_RKF = \
eccentricity(r_1=r_RKF, phi_1=phi_RKF, vr_1=vr_RKF, vphi_1=vphi_RKF,
             r_2=r_DP, phi_2=phi_DP, vr_2=vr_DP, vphi_2=vphi_DP,
             max_t1=t_RKF[-1], max_t2=t_DP[-1])

time_plots(t_e1=t_e1, t_e2=t_e2,
           t_1=t_RKF, r_1=r_RKF, phi_1=phi_RKF, vr_1=vr_RKF, vphi_1=vphi_RKF, E_1=E_RKF, e_1=e_RKF,
           t_2=t_DP, r_2=r_DP, phi_2=phi_DP, vr_2=vr_DP, vphi_2=vphi_DP, E_2=E_DP, e_2=e_DP)
plt.savefig("04a - 15.pdf", dpi=600) 
plt.savefig("04a - 15.png", dpi=600)

time_velocity_plots(t_1=t_RKF, r_1=r_RKF, phi_1=phi_RKF, vr_1=vr_RKF, vphi_1=vphi_RKF, E_1=E_RKF, e_1=e_RKF, v_1=v_RKF,
                    t_2=t_DP, r_2=r_DP, phi_2=phi_DP, vr_2=vr_DP, vphi_2=vphi_DP, E_2=E_DP, e_2=e_DP, v_2=v_DP)
plt.savefig("04a - 16.pdf", dpi=600) 
plt.savefig("04a - 16.png", dpi=600)

angle_plots(t_phi_min_1=t_phi_min_RKF, t_phi_max_1=t_phi_max_RKF,
            t_phi_min_2=t_phi_min_DP, t_phi_max_2=t_phi_max_DP,
            phi_max_1=phi_max_RKF, phi_min_1=phi_min_RKF,
            phi_max_2=phi_max_DP, phi_min_2=phi_min_DP)
plt.savefig("04a - 17.pdf", dpi=600) 
plt.savefig("04a - 17.png", dpi=600) 

E_dot_DP, E_dot_RKF, E_dot_GW_DP, E_dot_GW_RKF = dEdt(t1=t_DP, r1=r_DP, E1=E_DP, t2=t_RKF, r2=r_RKF, E2=E_RKF, m=m, Mwd=m2)

plot_energy_loss(r1=r_DP, r2=r_RKF, dEdt1=E_dot_DP, dEdt2=E_dot_RKF, dEdt3=E_dot_GW_DP, dEdt4=E_dot_GW_RKF)
plt.savefig("04a - 18.pdf", dpi=600) 
plt.savefig("04a - 18.png", dpi=600)

# -----------------------------------------------------------------------------------------
# Solution 02b: e_i=0.2 - M_{MS}=3.0.
# -----------------------------------------------------------------------------------------

e0 = 0.2
rp = R1 - R2
r0 = ((1+e0)/(1-e0))*rp ; phi0 = 0
vr0 = 0 ; vphi0 = np.sqrt((G*M/(r0**3))*(1-e0))
Timescale = np.sqrt((4*(np.pi**2)*(r0**3))/(G*M))
print(f"Gravitational Timescale: {Timescale:.5f} days")

max_t = 10000
t0 = 0 ; tf = max_t*Timescale ; h = 1e-3

t_RKF, r_RKF, phi_RKF, vr_RKF, vphi_RKF = RKF_system_4(R1, 4*R2,
                                                       f1, f2, f3, f4, h, t0, tf, r0, phi0, vr0, vphi0)
print(f"Orbital evolution lasted for t = {t_RKF[-1]:.5F} days.")

data_dict = {
    "t_RKF": t_RKF,
    "r_RKF": r_RKF,
    "phi_RKF": phi_RKF,
    "vr_RKF": vr_RKF,
    "vphi_RKF": vphi_RKF
}
file_name = "04a - 07.pkl"
save_data_to_file(data_dict, folder_name, file_name)

t_DP, r_DP, phi_DP, vr_DP, vphi_DP = Dormand_Prince_system_4(R1, 4*R2,
                                                         f1, f2, f3, f4, h, t0, tf, r0, phi0, vr0, vphi0)
print(f"Orbital evolution lasted for t = {t_DP[-1]:.5F} days.")

data_dict = {
    "t_DP": t_DP,
    "r_DP": r_DP,
    "phi_DP": phi_DP,
    "vr_DP": vr_DP,
    "vphi_DP": vphi_DP
}
file_name = "04a - 08.pkl"
save_data_to_file(data_dict, folder_name, file_name)

x_RKF, y_RKF, x_DP, y_DP, x1_RKF, x2_RKF, y1_RKF, y2_RKF, x1_DP, x2_DP, y1_DP, y2_DP = \
get_x_y_coordinates(r_1=r_RKF, phi_1=phi_RKF, vr_1=vr_RKF, vphi_1=vphi_RKF,
                      r_2=r_DP, phi_2=phi_DP, vr_2=vr_DP, vphi_2=vphi_DP,
                      m1=m1, m2=m2, M=M)

v_RKF, v_DP = velocity(r_1=r_RKF, phi_1=phi_RKF, vr_1=vr_RKF, vphi_1=vphi_RKF,
                       r_2=r_DP, phi_2=phi_DP, vr_2=vr_DP, vphi_2=vphi_DP)

plot_orbital_separation(x_1=x_RKF, y_1=y_RKF,
                        x_2=x_DP, y_2=y_DP)
plt.savefig("04a - 19.pdf", dpi=600) 
plt.savefig("04a - 19.png", dpi=600) 

plot_two_bodies(x1_1=x1_RKF, y1_1=y1_RKF, x2_1=x2_RKF, y2_1=y2_RKF,
                x1_2=x1_DP, y1_2=y1_DP, x2_2=x2_DP, y2_2=y2_DP)
plt.savefig("04a - 20.pdf", dpi=600) 
plt.savefig("04a - 20.png", dpi=600) 

E_RKF, E_DP = energy(r_1=r_RKF, phi_1=phi_RKF, vr_1=vr_RKF, vphi_1=vphi_RKF,
                    r_2=r_DP, phi_2=phi_DP, vr_2=vr_DP, vphi_2=vphi_DP,
                    G=G, mu=mu, M=M)

t_e1, t_e2, t_phi_max_RKF, t_phi_min_RKF, t_phi_max_DP, t_phi_min_DP, phi_max_DP, phi_min_DP, phi_max_RKF, phi_min_RKF, e_DP, e_RKF = \
eccentricity(r_1=r_RKF, phi_1=phi_RKF, vr_1=vr_RKF, vphi_1=vphi_RKF,
             r_2=r_DP, phi_2=phi_DP, vr_2=vr_DP, vphi_2=vphi_DP,
             max_t1=t_RKF[-1], max_t2=t_DP[-1])

time_plots(t_e1=t_e1, t_e2=t_e2,
           t_1=t_RKF, r_1=r_RKF, phi_1=phi_RKF, vr_1=vr_RKF, vphi_1=vphi_RKF, E_1=E_RKF, e_1=e_RKF,
           t_2=t_DP, r_2=r_DP, phi_2=phi_DP, vr_2=vr_DP, vphi_2=vphi_DP, E_2=E_DP, e_2=e_DP)
plt.savefig("04a - 21.pdf", dpi=600) 
plt.savefig("04a - 21.png", dpi=600) 

time_velocity_plots(t_1=t_RKF, r_1=r_RKF, phi_1=phi_RKF, vr_1=vr_RKF, vphi_1=vphi_RKF, E_1=E_RKF, e_1=e_RKF, v_1=v_RKF,
                    t_2=t_DP, r_2=r_DP, phi_2=phi_DP, vr_2=vr_DP, vphi_2=vphi_DP, E_2=E_RKF, e_2=e_DP, v_2=v_DP)
plt.savefig("04a - 22.pdf", dpi=600) 
plt.savefig("04a - 22.png", dpi=600) 

angle_plots(t_phi_min_1=t_phi_min_RKF, t_phi_max_1=t_phi_max_RKF,
            t_phi_min_2=t_phi_min_DP, t_phi_max_2=t_phi_max_DP,
            phi_max_1=phi_max_RKF, phi_min_1=phi_min_RKF,
            phi_max_2=phi_max_DP, phi_min_2=phi_min_DP)
plt.savefig("04a - 23.pdf", dpi=600) 
plt.savefig("04a - 23.png", dpi=600) 

E_dot_DP, E_dot_RKF, E_dot_GW_DP, E_dot_GW_RKF = dEdt(t1=t_DP, r1=r_DP, E1=E_DP, t2=t_RKF, r2=r_RKF, E2=E_RKF, m=m, Mwd=m2)

plot_energy_loss(r1=r_DP, r2=r_RKF, dEdt1=E_dot_DP, dEdt2=E_dot_RKF, dEdt3=E_dot_GW_DP, dEdt4=E_dot_GW_RKF)
plt.savefig("04a - 24.pdf", dpi=600) 
plt.savefig("04a - 24.png", dpi=600) 

# -----------------------------------------------------------------------------------------
# Solution 03a: Initial conditions for circular Keplerian orbit - M_{MS}=5.0.
# -----------------------------------------------------------------------------------------

index = 249
filename1 = "five_solar_mass/trimmed_history.data"
filename2 = "five_solar_mass/profile6.data"

star_age, m1, R1, he_core_mass, he_core_radius, m, rho, T, P = internal_structure(filename1=filename1,
                                                                                  filename2=filename2,
                                                                                  index=index)

plot_GDF(m=m, T=T, radius=R1)

m2 = 0.5 ; M = m1 + m2 ; mu = (m1*m2)/M # m1 -> Mms, m2 -> Mwd

R2 = R_WD(m2)

print(f"Main Sequence Star Radius: {R1:.3f} [Rsun], White Dwarf Radius: {R2:.3f} [Rsun], Main Sequence Star Surface Temperature: {T(R1):.3f} [K].")

r0 = R1 - R2 ; phi0 = 0
vr0 = 0 ; vphi0 = np.sqrt((G*M/(r0**3)))
Timescale = np.sqrt((4*(np.pi**2)*(r0**3))/(G*M))
print(f"Gravitational Timescale: {Timescale:.5f} days")

plot_F(R1, R2, F_GDF, type="GDF")
plt.savefig("04a - Force - 03.pdf", dpi=600) 
plt.savefig("04a - Force - 03.png", dpi=600) 

max_t = 10000
t0 = 0 ; tf = max_t*Timescale ; h = 1e-3

t_RKF, r_RKF, phi_RKF, vr_RKF, vphi_RKF = RKF_system_4(R1, 4*R2,
                                                       f1, f2, f3, f4, h, t0, tf, r0, phi0, vr0, vphi0)
print(f"Orbital evolution lasted for t = {t_RKF[-1]:.5F} days.")

data_dict = {
    "t_RKF": t_RKF,
    "r_RKF": r_RKF,
    "phi_RKF": phi_RKF,
    "vr_RKF": vr_RKF,
    "vphi_RKF": vphi_RKF
}
file_name = "04a - 09.pkl"
save_data_to_file(data_dict, folder_name, file_name)

t_DP, r_DP, phi_DP, vr_DP, vphi_DP = Dormand_Prince_system_4(R1, 4*R2,
                                                             f1, f2, f3, f4, h, t0, tf, r0, phi0, vr0, vphi0)
print(f"Orbital evolution lasted for t = {t_DP[-1]:.5F} days.")

data_dict = {
    "t_DP": t_DP,
    "r_DP": r_DP,
    "phi_DP": phi_DP,
    "vr_DP": vr_DP,
    "vphi_DP": vphi_DP
}
file_name = "04a - 10.pkl"
save_data_to_file(data_dict, folder_name, file_name)

x_RKF, y_RKF, x_DP, y_DP, x1_RKF, x2_RKF, y1_RKF, y2_RKF, x1_DP, x2_DP, y1_DP, y2_DP = \
get_x_y_coordinates(r_1=r_RKF, phi_1=phi_RKF, vr_1=vr_RKF, vphi_1=vphi_RKF,
                    r_2=r_DP, phi_2=phi_DP, vr_2=vr_DP, vphi_2=vphi_DP,
                    m1=m1, m2=m2, M=M)

v_RKF, v_DP = velocity(r_1=r_RKF, phi_1=phi_RKF, vr_1=vr_RKF, vphi_1=vphi_RKF,
                       r_2=r_DP, phi_2=phi_DP, vr_2=vr_DP, vphi_2=vphi_DP)

plot_orbital_separation(x_1=x_RKF, y_1=y_RKF,
                        x_2=x_DP, y_2=y_DP)
plt.savefig("04a - 25.pdf", dpi=600) 
plt.savefig("04a - 25.png", dpi=600) 

plot_two_bodies(x1_1=x1_RKF, y1_1=y1_RKF, x2_1=x2_RKF, y2_1=y2_RKF,
                x1_2=x1_DP, y1_2=y1_DP, x2_2=x2_DP, y2_2=y2_DP)
plt.savefig("04a - 26.pdf", dpi=600) 
plt.savefig("04a - 26.png", dpi=600) 

E_RKF, E_DP = energy(r_1=r_RKF, phi_1=phi_RKF, vr_1=vr_RKF, vphi_1=vphi_RKF,
                    r_2=r_DP, phi_2=phi_DP, vr_2=vr_DP, vphi_2=vphi_DP,
                    G=G, mu=mu, M=M)

t_e1, t_e2, t_phi_max_RKF, t_phi_min_RKF, t_phi_max_DP, t_phi_min_DP, phi_max_DP, phi_min_DP, phi_max_RKF, phi_min_RKF, e_DP, e_RKF = \
eccentricity(r_1=r_RKF, phi_1=phi_RKF, vr_1=vr_RKF, vphi_1=vphi_RKF,
             r_2=r_DP, phi_2=phi_DP, vr_2=vr_DP, vphi_2=vphi_DP,
             max_t1=t_RKF[-1], max_t2=t_DP[-1])

time_plots(t_e1=t_e1, t_e2=t_e2,
           t_1=t_RKF, r_1=r_RKF, phi_1=phi_RKF, vr_1=vr_RKF, vphi_1=vphi_RKF, E_1=E_RKF, e_1=e_RKF,
           t_2=t_DP, r_2=r_DP, phi_2=phi_DP, vr_2=vr_DP, vphi_2=vphi_DP, E_2=E_DP, e_2=e_DP)
plt.savefig("04a - 27.pdf", dpi=600) 
plt.savefig("04a - 27.png", dpi=600) 

time_velocity_plots(t_1=t_RKF, r_1=r_RKF, phi_1=phi_RKF, vr_1=vr_RKF, vphi_1=vphi_RKF, E_1=E_RKF, e_1=e_RKF, v_1=v_RKF,
                    t_2=t_DP, r_2=r_DP, phi_2=phi_DP, vr_2=vr_DP, vphi_2=vphi_DP, E_2=E_DP, e_2=e_DP, v_2=v_DP)
plt.savefig("04a - 28.pdf", dpi=600) 
plt.savefig("04a - 28.png", dpi=600) 

angle_plots(t_phi_min_1=t_phi_min_RKF, t_phi_max_1=t_phi_max_RKF,
            t_phi_min_2=t_phi_min_DP, t_phi_max_2=t_phi_max_DP,
            phi_max_1=phi_max_RKF, phi_min_1=phi_min_RKF,
            phi_max_2=phi_max_DP, phi_min_2=phi_min_DP)
plt.savefig("04a - 29.pdf", dpi=600) 
plt.savefig("04a - 29.png", dpi=600) 

E_dot_DP, E_dot_RKF, E_dot_GW_DP, E_dot_GW_RKF = dEdt(t1=t_DP, r1=r_DP, E1=E_DP, t2=t_RKF, r2=r_RKF, E2=E_RKF, m=m, Mwd=m2)

plot_energy_loss(r1=r_DP, r2=r_RKF, dEdt1=E_dot_DP, dEdt2=E_dot_RKF, dEdt3=E_dot_GW_DP, dEdt4=E_dot_GW_RKF)
plt.savefig("04a - 30.pdf", dpi=600) 
plt.savefig("04a - 30.png", dpi=600) 

# -----------------------------------------------------------------------------------------
# Solution 03b: e_i=0.2 - M_{MS}=5.0.
# -----------------------------------------------------------------------------------------

e0 = 0.2
rp = R1 - R2
r0 = ((1+e0)/(1-e0))*rp ; phi0 = 0
vr0 = 0 ; vphi0 = np.sqrt((G*M/(r0**3))*(1-e0))
Timescale = np.sqrt((4*(np.pi**2)*(r0**3))/(G*M))
print(f"Gravitational Timescale: {Timescale:.5f} days")

max_t = 10000
t0 = 0 ; tf = max_t*Timescale ; h = 1e-3

t_RKF, r_RKF, phi_RKF, vr_RKF, vphi_RKF = RKF_system_4(R1, 4*R2,
                                                       f1, f2, f3, f4, h, t0, tf, r0, phi0, vr0, vphi0)
print(f"Orbital evolution lasted for t = {t_RKF[-1]:.5F} days.")

data_dict = {
    "t_RKF": t_RKF,
    "r_RKF": r_RKF,
    "phi_RKF": phi_RKF,
    "vr_RKF": vr_RKF,
    "vphi_RKF": vphi_RKF
}
file_name = "04a - 11.pkl"
save_data_to_file(data_dict, folder_name, file_name)

t_DP, r_DP, phi_DP, vr_DP, vphi_DP = Dormand_Prince_system_4(R1, 4*R2,
                                                         f1, f2, f3, f4, h, t0, tf, r0, phi0, vr0, vphi0)
print(f"Orbital evolution lasted for t = {t_DP[-1]:.5F} days.")

data_dict = {
    "t_DP": t_DP,
    "r_DP": r_DP,
    "phi_DP": phi_DP,
    "vr_DP": vr_DP,
    "vphi_DP": vphi_DP
}
file_name = "04a - 12.pkl"
save_data_to_file(data_dict, folder_name, file_name)

x_RKF, y_RKF, x_DP, y_DP, x1_RKF, x2_RKF, y1_RKF, y2_RKF, x1_DP, x2_DP, y1_DP, y2_DP = \
get_x_y_coordinates(r_1=r_RKF, phi_1=phi_RKF, vr_1=vr_RKF, vphi_1=vphi_RKF,
                    r_2=r_DP, phi_2=phi_DP, vr_2=vr_DP, vphi_2=vphi_DP,
                    m1=m1, m2=m2, M=M)

v_RKF, v_DP = velocity(r_1=r_RKF, phi_1=phi_RKF, vr_1=vr_RKF, vphi_1=vphi_RKF,
                       r_2=r_DP, phi_2=phi_DP, vr_2=vr_DP, vphi_2=vphi_DP)

plot_orbital_separation(x_1=x_RKF, y_1=y_RKF,
                        x_2=x_DP, y_2=y_DP)
plt.savefig("04a - 31.pdf", dpi=600) 
plt.savefig("04a - 31.png", dpi=600) 

plot_two_bodies(x1_1=x1_RKF, y1_1=y1_RKF, x2_1=x2_RKF, y2_1=y2_RKF,
                x1_2=x1_DP, y1_2=y1_DP, x2_2=x2_DP, y2_2=y2_DP)
plt.savefig("04a - 32.pdf", dpi=600) 
plt.savefig("04a - 32.png", dpi=600) 

E_RKF, E_DP = energy(r_1=r_RKF, phi_1=phi_RKF, vr_1=vr_RKF, vphi_1=vphi_RKF,
                     r_2=r_DP, phi_2=phi_DP, vr_2=vr_DP, vphi_2=vphi_DP,
                     G=G, mu=mu, M=M)

t_e1, t_e2, t_phi_max_RKF, t_phi_min_RKF, t_phi_max_DP, t_phi_min_DP, phi_max_DP, phi_min_DP, phi_max_RKF, phi_min_RKF, e_DP, e_RKF = \
eccentricity(r_1=r_RKF, phi_1=phi_RKF, vr_1=vr_RKF, vphi_1=vphi_RKF,
             r_2=r_DP, phi_2=phi_DP, vr_2=vr_DP, vphi_2=vphi_DP,
             max_t1=t_RKF[-1], max_t2=t_DP[-1])

time_plots(t_e1=t_e1, t_e2=t_e2,
           t_1=t_RKF, r_1=r_RKF, phi_1=phi_RKF, vr_1=vr_RKF, vphi_1=vphi_RKF, E_1=E_RKF, e_1=e_RKF,
           t_2=t_DP, r_2=r_DP, phi_2=phi_DP, vr_2=vr_DP, vphi_2=vphi_DP, E_2=E_DP, e_2=e_DP)
plt.savefig("04a - 33.pdf", dpi=600) 
plt.savefig("04a - 33.png", dpi=600) 

time_velocity_plots(t_1=t_RKF, r_1=r_RKF, phi_1=phi_RKF, vr_1=vr_RKF, vphi_1=vphi_RKF, E_1=E_RKF, e_1=e_RKF, v_1=v_RKF,
                    t_2=t_DP, r_2=r_DP, phi_2=phi_DP, vr_2=vr_DP, vphi_2=vphi_DP, E_2=E_DP, e_2=e_DP, v_2=v_DP)
plt.savefig("04a - 34.pdf", dpi=600) 
plt.savefig("04a - 34.png", dpi=600) 

angle_plots(t_phi_min_1=t_phi_min_RKF, t_phi_max_1=t_phi_max_RKF,
            t_phi_min_2=t_phi_min_DP, t_phi_max_2=t_phi_max_DP,
            phi_max_1=phi_max_RKF, phi_min_1=phi_min_RKF,
            phi_max_2=phi_max_DP, phi_min_2=phi_min_DP)
plt.savefig("04a - 35.pdf", dpi=600) 
plt.savefig("04a - 35.png", dpi=600) 

E_dot_DP, E_dot_RKF, E_dot_GW_DP, E_dot_GW_RKF = dEdt(t1=t_DP, r1=r_DP, E1=E_DP, t2=t_RKF, r2=r_RKF, E2=E_RKF, m=m, Mwd=m2)

plot_energy_loss(r1=r_DP, r2=r_RKF, dEdt1=E_dot_DP, dEdt2=E_dot_RKF, dEdt3=E_dot_GW_DP, dEdt4=E_dot_GW_RKF)
plt.savefig("04a - 36.pdf", dpi=600) 
plt.savefig("04a - 36.png", dpi=600) 

# -----------------------------------------------------------------------------------------
# Solution 04a: Initial conditions for circular Keplerian orbit - M_{MS}=10.0.
# -----------------------------------------------------------------------------------------

index = 274
filename1 = "ten_solar_mass/trimmed_history.data"
filename2 = "ten_solar_mass/profile13.data"

star_age, m1, R1, he_core_mass, he_core_radius, m, rho, T, P = internal_structure(filename1=filename1,
                                                                                  filename2=filename2,
                                                                                  index=index)

plot_GDF(m=m, T=T, radius=R1)

m2 = 0.5 ; M = m1 + m2 ; mu = (m1*m2)/M # m1 -> Mms, m2 -> Mwd

R2 = R_WD(m2)

print(f"Main Sequence Star Radius: {R1:.3f} [Rsun], White Dwarf Radius: {R2:.3f} [Rsun], Main Sequence Star Surface Temperature: {T(R1):.3f} [K].")

r0 = R1 - 2*R2 ; phi0 = 0
vr0 = 0 ; vphi0 = np.sqrt((G*M/(r0**3)))
Timescale = np.sqrt((4*(np.pi**2)*(r0**3))/(G*M))
print(f"Gravitational Timescale: {Timescale:.5f} days")

plot_F(R1, R2, F_GDF, type="GDF")
plt.savefig("04a - Force - 04.pdf", dpi=600) 
plt.savefig("04a - Force - 04.png", dpi=600) 

max_t = 5000
t0 = 0 ; tf = max_t*Timescale ; h = 1e-3

t_RKF, r_RKF, phi_RKF, vr_RKF, vphi_RKF = RKF_system_4(R1, 4*R2,
                                                       f1, f2, f3, f4, h, t0, tf, r0, phi0, vr0, vphi0)
print(f"Orbital evolution lasted for t = {t_RKF[-1]:.5F} days.")

data_dict = {
    "t_RKF": t_RKF,
    "r_RKF": r_RKF,
    "phi_RKF": phi_RKF,
    "vr_RKF": vr_RKF,
    "vphi_RKF": vphi_RKF
}
file_name = "04a - 13.pkl"
save_data_to_file(data_dict, folder_name, file_name)

t_DP, r_DP, phi_DP, vr_DP, vphi_DP = Dormand_Prince_system_4(R1, 4*R2,
                                                         f1, f2, f3, f4, h, t0, tf, r0, phi0, vr0, vphi0)
print(f"Orbital evolution lasted for t = {t_DP[-1]:.5F} days.")

data_dict = {
    "t_DP": t_DP,
    "r_DP": r_DP,
    "phi_DP": phi_DP,
    "vr_DP": vr_DP,
    "vphi_DP": vphi_DP
}
file_name = "04a - 14.pkl"
save_data_to_file(data_dict, folder_name, file_name)

x_RKF, y_RKF, x_DP, y_DP, x1_RKF, x2_RKF, y1_RKF, y2_RKF, x1_DP, x2_DP, y1_DP, y2_DP = \
get_x_y_coordinates(r_1=r_RKF, phi_1=phi_RKF, vr_1=vr_RKF, vphi_1=vphi_RKF,
                    r_2=r_DP, phi_2=phi_DP, vr_2=vr_DP, vphi_2=vphi_DP,
                    m1=m1, m2=m2, M=M)

v_RKF, v_DP = velocity(r_1=r_RKF, phi_1=phi_RKF, vr_1=vr_RKF, vphi_1=vphi_RKF,
                       r_2=r_DP, phi_2=phi_DP, vr_2=vr_DP, vphi_2=vphi_DP)

plot_forces(t1=t_DP, r1=r_DP, phi1=phi_DP, vr1=vr_DP, vphi1=vphi_DP,
            t2=t_RKF, r2=r_RKF, phi2=phi_RKF, vr2=vr_RKF, vphi2=vphi_RKF,
            F=F_plot, m=m, Mwd=m2)
plt.savefig("04a - 37.pdf", dpi=600) 
plt.savefig("04a - 37.png", dpi=600) 

plot_orbital_separation(x_1=x_RKF, y_1=y_RKF,
                        x_2=x_DP, y_2=y_DP)
plt.savefig("04a - 38.pdf", dpi=600) 
plt.savefig("04a - 38.png", dpi=600) 

plot_two_bodies(x1_1=x1_RKF, y1_1=y1_RKF, x2_1=x2_RKF, y2_1=y2_RKF,
                x1_2=x1_DP, y1_2=y1_DP, x2_2=x2_DP, y2_2=y2_DP)
plt.savefig("04a - 39.pdf", dpi=600) 
plt.savefig("04a - 39.png", dpi=600) 

E_RKF, E_DP = energy(r_1=r_RKF, phi_1=phi_RKF, vr_1=vr_RKF, vphi_1=vphi_RKF,
                     r_2=r_DP, phi_2=phi_DP, vr_2=vr_DP, vphi_2=vphi_DP,
                     G=G, mu=mu, M=M)

t_e1, t_e2, t_phi_max_RKF, t_phi_min_RKF, t_phi_max_DP, t_phi_min_DP, phi_max_DP, phi_min_DP, phi_max_RKF, phi_min_RKF, e_DP, e_RKF = \
eccentricity(r_1=r_RKF, phi_1=phi_RKF, vr_1=vr_RKF, vphi_1=vphi_RKF,
             r_2=r_DP, phi_2=phi_DP, vr_2=vr_DP, vphi_2=vphi_DP,
             max_t1=t_RKF[-1], max_t2=t_DP[-1])

time_plots(t_e1=t_e1, t_e2=t_e2,
           t_1=t_RKF, r_1=r_RKF, phi_1=phi_RKF, vr_1=vr_RKF, vphi_1=vphi_RKF, E_1=E_RKF, e_1=e_RKF,
           t_2=t_DP, r_2=r_DP, phi_2=phi_DP, vr_2=vr_DP, vphi_2=vphi_DP, E_2=E_DP, e_2=e_DP)
plt.savefig("04a - 40.pdf", dpi=600) 
plt.savefig("04a - 40.png", dpi=600) 

time_velocity_plots(t_1=t_RKF, r_1=r_RKF, phi_1=phi_RKF, vr_1=vr_RKF, vphi_1=vphi_RKF, E_1=E_RKF, e_1=e_RKF, v_1=v_RKF,
                    t_2=t_DP, r_2=r_DP, phi_2=phi_DP, vr_2=vr_DP, vphi_2=vphi_DP, E_2=E_DP, e_2=e_DP, v_2=v_DP)
plt.savefig("04a - 41.pdf", dpi=600) 
plt.savefig("04a - 41.png", dpi=600) 

angle_plots(t_phi_min_1=t_phi_min_RKF, t_phi_max_1=t_phi_max_RKF,
            t_phi_min_2=t_phi_min_DP, t_phi_max_2=t_phi_max_DP,
            phi_max_1=phi_max_RKF, phi_min_1=phi_min_RKF,
            phi_max_2=phi_max_DP, phi_min_2=phi_min_DP)
plt.savefig("04a - 42.pdf", dpi=600) 
plt.savefig("04a - 42.png", dpi=600) 

E_dot_DP, E_dot_RKF, E_dot_GW_DP, E_dot_GW_RKF = dEdt(t1=t_DP, r1=r_DP, E1=E_DP, t2=t_RKF, r2=r_RKF, E2=E_RKF, m=m, Mwd=m2)

plot_energy_loss(r1=r_DP, r2=r_RKF, dEdt1=E_dot_DP, dEdt2=E_dot_RKF, dEdt3=E_dot_GW_DP, dEdt4=E_dot_GW_RKF)
plt.savefig("04a - 43.pdf", dpi=600) 
plt.savefig("04a - 43.png", dpi=600) 

# -----------------------------------------------------------------------------------------
# Solution 04b: Initial conditions for circular Keplerian orbit - M_{MS}=10.0 - M_{WD}=1.0.
# -----------------------------------------------------------------------------------------

m2 = 1.0 ; M = m1 + m2 ; mu = (m1*m2)/M # m1 -> Mms, m2 -> Mwd

R2 = R_WD(m2)

print(f"Main Sequence Star Radius: {R1:.3f} [Rsun], White Dwarf Radius: {R2:.3f} [Rsun], Main Sequence Star Surface Temperature: {T(R1):.3f} [K].")

r0 = R1 - R2 ; phi0 = 0
vr0 = 0 ; vphi0 = np.sqrt((G*M/(r0**3)))
Timescale = np.sqrt((4*(np.pi**2)*(r0**3))/(G*M))
print(f"Gravitational Timescale: {Timescale:.5f} days")

max_t = 10000
t0 = 0 ; tf = max_t*Timescale ; h = 1e-3

t_RKF, r_RKF, phi_RKF, vr_RKF, vphi_RKF = RKF_system_4(R1, 4*R2,
                                                       f1, f2, f3, f4, h, t0, tf, r0, phi0, vr0, vphi0)
print(f"Orbital evolution lasted for t = {t_RKF[-1]:.5F} days.")

data_dict = {
    "t_RKF": t_RKF,
    "r_RKF": r_RKF,
    "phi_RKF": phi_RKF,
    "vr_RKF": vr_RKF,
    "vphi_RKF": vphi_RKF
}
file_name = "04a - 15.pkl"
save_data_to_file(data_dict, folder_name, file_name)

t_DP, r_DP, phi_DP, vr_DP, vphi_DP = Dormand_Prince_system_4(R1, 4*R2,
                                                         f1, f2, f3, f4, h, t0, tf, r0, phi0, vr0, vphi0)
print(f"Orbital evolution lasted for t = {t_DP[-1]:.5F} days.")

data_dict = {
    "t_DP": t_DP,
    "r_DP": r_DP,
    "phi_DP": phi_DP,
    "vr_DP": vr_DP,
    "vphi_DP": vphi_DP
}
file_name = "04a - 16.pkl"
save_data_to_file(data_dict, folder_name, file_name)

x_RKF, y_RKF, x_EH, y_EH, x1_RKF, x2_RKF, y1_RKF, y2_RKF, x1_DP, x2_DP, y1_DP, y2_DP = \
get_x_y_coordinates(r_1=r_RKF, phi_1=phi_RKF, vr_1=vr_RKF, vphi_1=vphi_RKF,
                      r_2=r_DP, phi_2=phi_DP, vr_2=vr_DP, vphi_2=vphi_DP,
                      m1=m1, m2=m2, M=M)

v_RKF, v_DP = velocity(r_1=r_RKF, phi_1=phi_RKF, vr_1=vr_RKF, vphi_1=vphi_RKF,
                       r_2=r_DP, phi_2=phi_DP, vr_2=vr_DP, vphi_2=vphi_DP)

plot_orbital_separation(x_1=x_RKF, y_1=y_RKF,
                        x_2=x_DP, y_2=y_DP)
plt.savefig("04a - 44.pdf", dpi=600) 
plt.savefig("04a - 44.png", dpi=600) 

plot_two_bodies(x1_1=x1_RKF, y1_1=y1_RKF, x2_1=x2_RKF, y2_1=y2_RKF,
                x1_2=x1_DP, y1_2=y1_DP, x2_2=x2_DP, y2_2=y2_DP)
plt.savefig("04a - 45.pdf", dpi=600) 
plt.savefig("04a - 45.png", dpi=600) 

E_RKF, E_DP = energy(r_1=r_RKF, phi_1=phi_RKF, vr_1=vr_RKF, vphi_1=vphi_RKF,
                    r_2=r_DP, phi_2=phi_DP, vr_2=vr_DP, vphi_2=vphi_DP,
                    G=G, mu=mu, M=M)

t_e1, t_e2, t_phi_max_RKF, t_phi_min_RKF, t_phi_max_DP, t_phi_min_DP, phi_max_DP, phi_min_DP, phi_max_RKF, phi_min_RKF, e_DP, e_RKF = \
eccentricity(r_1=r_RKF, phi_1=phi_RKF, vr_1=vr_RKF, vphi_1=vphi_RKF,
             r_2=r_DP, phi_2=phi_DP, vr_2=vr_DP, vphi_2=vphi_DP,
             max_t1=t_RKF[-1], max_t2=t_DP[-1])

time_plots(t_e1=t_e1, t_e2=t_e2,
           t_1=t_RKF, r_1=r_RKF, phi_1=phi_RKF, vr_1=vr_RKF, vphi_1=vphi_RKF, E_1=E_RKF, e_1=e_RKF,
           t_2=t_DP, r_2=r_DP, phi_2=phi_DP, vr_2=vr_DP, vphi_2=vphi_DP, E_2=E_DP, e_2=e_DP)
plt.savefig("04a - 46.pdf", dpi=600) 
plt.savefig("04a - 46.png", dpi=600) 

time_velocity_plots(t_1=t_RKF, r_1=r_RKF, phi_1=phi_RKF, vr_1=vr_RKF, vphi_1=vphi_RKF, E_1=E_RKF, e_1=e_RKF, v_1=v_RKF,
                    t_2=t_DP, r_2=r_DP, phi_2=phi_DP, vr_2=vr_DP, vphi_2=vphi_DP, E_2=E_RKF, e_2=e_DP, v_2=v_DP)
plt.savefig("04a - 47.pdf", dpi=600) 
plt.savefig("04a - 47.png", dpi=600) 

angle_plots(t_phi_min_1=t_phi_min_RKF, t_phi_max_1=t_phi_max_RKF,
            t_phi_min_2=t_phi_min_DP, t_phi_max_2=t_phi_max_DP,
            phi_max_1=phi_max_RKF, phi_min_1=phi_min_RKF,
            phi_max_2=phi_max_DP, phi_min_2=phi_min_DP)
plt.savefig("04a - 48.pdf", dpi=600) 
plt.savefig("04a - 48.png", dpi=600) 

E_dot_DP, E_dot_RKF, E_dot_GW_DP, E_dot_GW_RKF = dEdt(t1=t_DP, r1=r_DP, E1=E_DP, t2=t_RKF, r2=r_RKF, E2=E_RKF, m=m, Mwd=m2)

plot_energy_loss(r1=r_DP, r2=r_RKF, dEdt1=E_dot_DP, dEdt2=E_dot_RKF, dEdt3=E_dot_GW_DP, dEdt4=E_dot_GW_RKF)
plt.savefig("04a - 49.pdf", dpi=600) 
plt.savefig("04a - 49.png", dpi=600) 

# -----------------------------------------------------------------------------------------
# Solution 04c: e_i=0.2 - M_{MS}=10.0.
# -----------------------------------------------------------------------------------------

m2 = 0.5 ; M = m1 + m2 ; mu = (m1*m2)/M # m1 -> Mms, m2 -> Mwd

R2 = R_WD(m2)

print(f"Main Sequence Star Radius: {R1:.3f} [Rsun], White Dwarf Radius: {R2:.3f} [Rsun], Main Sequence Star Surface Temperature: {T(R1):.3f} [K].")

e0 = 0.2
rp = R1 - R2
r0 = ((1+e0)/(1-e0))*rp ; phi0 = 0
vr0 = 0 ; vphi0 = np.sqrt((G*M/(r0**3))*(1-e0))
Timescale = np.sqrt((4*(np.pi**2)*(r0**3))/(G*M))
print(f"Gravitational Timescale: {Timescale:.5f} days")

max_t = 5000
t0 = 0 ; tf = max_t*Timescale ; h = 1e-3

t_RKF, r_RKF, phi_RKF, vr_RKF, vphi_RKF = RKF_system_4(R1, 4*R2,
                                                       f1, f2, f3, f4, h, t0, tf, r0, phi0, vr0, vphi0)
print(f"Orbital evolution lasted for t = {t_RKF[-1]:.5F} days.")

data_dict = {
    "t_RKF": t_RKF,
    "r_RKF": r_RKF,
    "phi_RKF": phi_RKF,
    "vr_RKF": vr_RKF,
    "vphi_RKF": vphi_RKF
}
file_name = "04a - 17.pkl"
save_data_to_file(data_dict, folder_name, file_name)

t_DP, r_DP, phi_DP, vr_DP, vphi_DP = Dormand_Prince_system_4(R1, 4*R2,
                                                         f1, f2, f3, f4, h, t0, tf, r0, phi0, vr0, vphi0)
print(f"Orbital evolution lasted for t = {t_DP[-1]:.5F} days.")

data_dict = {
    "t_DP": t_DP,
    "r_DP": r_DP,
    "phi_DP": phi_DP,
    "vr_DP": vr_DP,
    "vphi_DP": vphi_DP
}
file_name = "04a - 18.pkl"
save_data_to_file(data_dict, folder_name, file_name)

x_RKF, y_RKF, x_DP, y_DP, x1_RKF, x2_RKF, y1_RKF, y2_RKF, x1_DP, x2_DP, y1_DP, y2_DP = \
get_x_y_coordinates(r_1=r_RKF, phi_1=phi_RKF, vr_1=vr_RKF, vphi_1=vphi_RKF,
                      r_2=r_DP, phi_2=phi_DP, vr_2=vr_DP, vphi_2=vphi_DP,
                      m1=m1, m2=m2, M=M)

v_RKF, v_DP = velocity(r_1=r_RKF, phi_1=phi_RKF, vr_1=vr_RKF, vphi_1=vphi_RKF,
                       r_2=r_DP, phi_2=phi_DP, vr_2=vr_DP, vphi_2=vphi_DP)

plot_forces(t1=t_DP, r1=r_DP, phi1=phi_DP, vr1=vr_DP, vphi1=vphi_DP,
            t2=t_RKF, r2=r_RKF, phi2=phi_RKF, vr2=vr_RKF, vphi2=vphi_RKF,
            F=F_plot, m=m, Mwd=m2)
plt.savefig("04a - 50.pdf", dpi=600) 
plt.savefig("04a - 50.png", dpi=600) 

plot_orbital_separation(x_1=x_RKF, y_1=y_RKF,
                        x_2=x_DP, y_2=y_DP)
plt.savefig("04a - 51.pdf", dpi=600) 
plt.savefig("04a - 51.png", dpi=600) 

plot_two_bodies(x1_1=x1_RKF, y1_1=y1_RKF, x2_1=x2_RKF, y2_1=y2_RKF,
                x1_2=x1_DP, y1_2=y1_DP, x2_2=x2_DP, y2_2=y2_DP)
plt.savefig("04a - 52.pdf", dpi=600) 
plt.savefig("04a - 52.png", dpi=600) 

E_RKF, E_DP = energy(r_1=r_RKF, phi_1=phi_RKF, vr_1=vr_RKF, vphi_1=vphi_RKF,
                     r_2=r_DP, phi_2=phi_DP, vr_2=vr_DP, vphi_2=vphi_DP,
                     G=G, mu=mu, M=M)

t_e1, t_e2, t_phi_max_RKF, t_phi_min_RKF, t_phi_max_DP, t_phi_min_DP, phi_max_DP, phi_min_DP, phi_max_RKF, phi_min_RKF, e_DP, e_RKF = \
eccentricity(r_1=r_RKF, phi_1=phi_RKF, vr_1=vr_RKF, vphi_1=vphi_RKF,
             r_2=r_DP, phi_2=phi_DP, vr_2=vr_DP, vphi_2=vphi_DP,
             max_t1=t_RKF[-1], max_t2=t_DP[-1])

time_plots(t_e1=t_e1, t_e2=t_e2,
           t_1=t_RKF, r_1=r_RKF, phi_1=phi_RKF, vr_1=vr_RKF, vphi_1=vphi_RKF, E_1=E_RKF, e_1=e_RKF,
           t_2=t_DP, r_2=r_DP, phi_2=phi_DP, vr_2=vr_DP, vphi_2=vphi_DP, E_2=E_DP, e_2=e_DP)
plt.savefig("04a - 53.pdf", dpi=600) 
plt.savefig("04a - 53.png", dpi=600) 

time_velocity_plots(t_1=t_RKF, r_1=r_RKF, phi_1=phi_RKF, vr_1=vr_RKF, vphi_1=vphi_RKF, E_1=E_RKF, e_1=e_RKF, v_1=v_RKF,
                    t_2=t_DP, r_2=r_DP, phi_2=phi_DP, vr_2=vr_DP, vphi_2=vphi_DP, E_2=E_DP, e_2=e_DP, v_2=v_DP)
plt.savefig("04a - 54.pdf", dpi=600) 
plt.savefig("04a - 54.png", dpi=600) 

angle_plots(t_phi_min_1=t_phi_min_RKF, t_phi_max_1=t_phi_max_RKF,
            t_phi_min_2=t_phi_min_DP, t_phi_max_2=t_phi_max_DP,
            phi_max_1=phi_max_RKF, phi_min_1=phi_min_RKF,
            phi_max_2=phi_max_DP, phi_min_2=phi_min_DP)
plt.savefig("04a - 55.pdf", dpi=600) 
plt.savefig("04a - 55.png", dpi=600)

E_dot_DP, E_dot_RKF, E_dot_GW_DP, E_dot_GW_RKF = dEdt(t1=t_DP, r1=r_DP, E1=E_DP, t2=t_RKF, r2=r_RKF, E2=E_RKF, m=m, Mwd=m2)

plot_energy_loss(r1=r_DP, r2=r_RKF, dEdt1=E_dot_DP, dEdt2=E_dot_RKF, dEdt3=E_dot_GW_DP, dEdt4=E_dot_GW_RKF)
plt.savefig("04a - 56.pdf", dpi=600) 
plt.savefig("04a - 56.png", dpi=600) 

# -----------------------------------------------------------------------------------------
# Solution 04d: e_i=0.2 - M_{MS}=10.0 - M_{WD}=1.0.
# -----------------------------------------------------------------------------------------

m2 = 1.0 ; M = m1 + m2 ; mu = (m1*m2)/M # m1 -> Mms, m2 -> Mwd

R2 = R_WD(m2)

print(f"Main Sequence Star Radius: {R1:.3f} [Rsun], White Dwarf Radius: {R2:.3f} [Rsun], Main Sequence Star Surface Temperature: {T(R1):.3f} [K].")

e0 = 0.2
rp = R1 - R2
r0 = ((1+e0)/(1-e0))*rp ; phi0 = 0
vr0 = 0 ; vphi0 = np.sqrt((G*M/(r0**3))*(1-e0))
Timescale = np.sqrt((4*(np.pi**2)*(r0**3))/(G*M))
print(f"Gravitational Timescale: {Timescale:.5f} days")

max_t = 10000
t0 = 0 ; tf = max_t*Timescale ; h = 1e-3

t_RKF, r_RKF, phi_RKF, vr_RKF, vphi_RKF = RKF_system_4(R1, 4*R2,
                                                       f1, f2, f3, f4, h, t0, tf, r0, phi0, vr0, vphi0)
print(f"Orbital evolution lasted for t = {t_RKF[-1]:.5F} days.")

data_dict = {
    "t_RKF": t_RKF,
    "r_RKF": r_RKF,
    "phi_RKF": phi_RKF,
    "vr_RKF": vr_RKF,
    "vphi_RKF": vphi_RKF
}
file_name = "04a - 19.pkl"
save_data_to_file(data_dict, folder_name, file_name)

t_DP, r_DP, phi_DP, vr_DP, vphi_DP = Dormand_Prince_system_4(R1, 4*R2,
                                                         f1, f2, f3, f4, h, t0, tf, r0, phi0, vr0, vphi0)
print(f"Orbital evolution lasted for t = {t_DP[-1]:.5F} days.")

data_dict = {
    "t_DP": t_DP,
    "r_DP": r_DP,
    "phi_DP": phi_DP,
    "vr_DP": vr_DP,
    "vphi_DP": vphi_DP
}
file_name = "04a - 20.pkl"
save_data_to_file(data_dict, folder_name, file_name)

x_RKF, y_RKF, x_DP, y_DP, x1_RKF, x2_RKF, y1_RKF, y2_RKF, x1_DP, x2_DP, y1_DP, y2_DP = \
get_x_y_coordinates(r_1=r_RKF, phi_1=phi_RKF, vr_1=vr_RKF, vphi_1=vphi_RKF,
                      r_2=r_DP, phi_2=phi_DP, vr_2=vr_DP, vphi_2=vphi_DP,
                      m1=m1, m2=m2, M=M)

v_RKF, v_DP = velocity(r_1=r_RKF, phi_1=phi_RKF, vr_1=vr_RKF, vphi_1=vphi_RKF,
                       r_2=r_DP, phi_2=phi_DP, vr_2=vr_DP, vphi_2=vphi_DP)

plot_orbital_separation(x_1=x_RKF, y_1=y_RKF,
                        x_2=x_DP, y_2=y_DP)
plt.savefig("04a - 57.pdf", dpi=600) 
plt.savefig("04a - 57.png", dpi=600)

plot_two_bodies(x1_1=x1_RKF, y1_1=y1_RKF, x2_1=x2_RKF, y2_1=y2_RKF,
                x1_2=x1_DP, y1_2=y1_DP, x2_2=x2_DP, y2_2=y2_DP)
plt.savefig("04a - 58.pdf", dpi=600) 
plt.savefig("04a - 58.png", dpi=600)

E_RKF, E_DP = energy(r_1=r_RKF, phi_1=phi_RKF, vr_1=vr_RKF, vphi_1=vphi_RKF,
                    r_2=r_DP, phi_2=phi_DP, vr_2=vr_DP, vphi_2=vphi_DP,
                    G=G, mu=mu, M=M)

t_e1, t_e2, t_phi_max_RKF, t_phi_min_RKF, t_phi_max_DP, t_phi_min_DP, phi_max_DP, phi_min_DP, phi_max_RKF, phi_min_RKF, e_DP, e_RKF = \
eccentricity(r_1=r_RKF, phi_1=phi_RKF, vr_1=vr_RKF, vphi_1=vphi_RKF,
             r_2=r_DP, phi_2=phi_DP, vr_2=vr_DP, vphi_2=vphi_DP,
             max_t1=t_RKF[-1], max_t2=t_DP[-1])

time_plots(t_e1=t_e1, t_e2=t_e2,
           t_1=t_RKF, r_1=r_RKF, phi_1=phi_RKF, vr_1=vr_RKF, vphi_1=vphi_RKF, E_1=E_RKF, e_1=e_RKF,
           t_2=t_DP, r_2=r_DP, phi_2=phi_DP, vr_2=vr_DP, vphi_2=vphi_DP, E_2=E_DP, e_2=e_DP)
plt.savefig("04a - 59.pdf", dpi=600) 
plt.savefig("04a - 59.png", dpi=600)

time_velocity_plots(t_1=t_RKF, r_1=r_RKF, phi_1=phi_RKF, vr_1=vr_RKF, vphi_1=vphi_RKF, E_1=E_RKF, e_1=e_RKF, v_1=v_RKF,
                    t_2=t_DP, r_2=r_DP, phi_2=phi_DP, vr_2=vr_DP, vphi_2=vphi_DP, E_2=E_DP, e_2=e_DP, v_2=v_DP)
plt.savefig("04a - 60.pdf", dpi=600) 
plt.savefig("04a - 60.png", dpi=600)

angle_plots(t_phi_min_1=t_phi_min_RKF, t_phi_max_1=t_phi_max_RKF,
            t_phi_min_2=t_phi_min_DP, t_phi_max_2=t_phi_max_DP,
            phi_max_1=phi_max_RKF, phi_min_1=phi_min_RKF,
            phi_max_2=phi_max_DP, phi_min_2=phi_min_DP)
plt.savefig("04a - 61.pdf", dpi=600) 
plt.savefig("04a - 61.png", dpi=600)

E_dot_DP, E_dot_RKF, E_dot_GW_DP, E_dot_GW_RKF = dEdt(t1=t_DP, r1=r_DP, E1=E_DP, t2=t_RKF, r2=r_RKF, E2=E_RKF, m=m, Mwd=m2)

plot_energy_loss(r1=r_DP, r2=r_RKF, dEdt1=E_dot_DP, dEdt2=E_dot_RKF, dEdt3=E_dot_GW_DP, dEdt4=E_dot_GW_RKF)
plt.savefig("04a - 62.pdf", dpi=600) 
plt.savefig("04a - 62.png", dpi=600)


# -----------------------------------------------------------------------------------------
# End of code.
# -----------------------------------------------------------------------------------------