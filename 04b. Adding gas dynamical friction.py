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
        bmin = G*(m(r) + m2)/(v**2)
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

def f3(t, r, phi, vr, vphi, GB=True):
    # \dot{v}_{r}
    if r <= R1:
        return r*(vphi**2) - G*(m(r) + m2)/(r**2) - F(r, phi, vr, vphi, GB=False)*vr
    else:
        return r*(vphi**2) - G*M/(r**2) 

def f4(t, r, phi, vr, vphi, GB=True):
    # \dot{v}_{\phi}
    if r <= R1:
        return -2*(vr/r)*vphi - F(r, phi, vr, vphi, GB=False)*vphi
    else:
        return -2*(vr/r)*vphi
    
gamma = 5/3

def cs(r):
    return np.sqrt(gamma*k_B*T(r)/m_p)

# A readjusted definition of F that takes in and returns arrays. This will be needed for plotting later on.
def F_plot(r, phi, vr, vphi):
    r_less_than_R1 = r < R1

    if np.any(r_less_than_R1):
        r_masked = r[r_less_than_R1]
        v = np.sqrt((vr**2) + (r**2)*(vphi**2))
        v_masked = v[r_less_than_R1]
        cs_masked = cs(r_masked)
        Mach = v_masked / cs_masked
        Mach_less_than_1 = Mach < 1

        bmin = np.maximum(G * (m(r_masked) + m2) / (v_masked**2), he_core_radius + R2)
        bmax = 2 * r_masked

        a = 2 * np.pi * (G**2) * m2 * rho(r_masked) / (v_masked**2)

        # Calculate values based on conditions.
        if np.any(Mach_less_than_1):
            result_for_mach_less_than_1 = np.where(Mach < 1, a * np.log((1 + Mach) / (1 - Mach) * np.exp(-2 * Mach)), 0)
        else:
            result_for_mach_less_than_1 = 0
        if np.any(~Mach_less_than_1):
            result_for_mach_greater_than_1 = np.where(~Mach_less_than_1, a * np.log((bmax**2) - (bmin**2) / (Mach**2)), 0)
        else:
            result_for_mach_greater_than_1 = 0

        result = np.zeros_like(r)
        result[r_less_than_R1] = result_for_mach_less_than_1 + result_for_mach_greater_than_1

        return result
    else:
        return np.zeros_like(r)

# Norm of F_GDF based on circular motion conditions, for qualitative purposes.
def F_GDF(r):
    v = np.sqrt(G * (m(r) + m2) / r)
    Mach = v / cs(r)
    rcoll = he_core_radius + R2
    bmin = np.maximum(G*(m(r) + m2)/(v**2), rcoll)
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

# Folder to save orbit coordinates.
folder_name = "04b - Results"

# -----------------------------------------------------------------------------------------
# Solution 01a: Initial conditions for circular Keplerian orbit - M_{GB}=1.0.
# -----------------------------------------------------------------------------------------

index = 799
filename1 = "one_solar_mass/trimmed_history.data"
filename2 = "one_solar_mass/profile20.data"

star_age, m1, R1, he_core_mass, he_core_radius, m, rho, T, P = internal_structure(filename1=filename1,
                                                                                  filename2=filename2,
                                                                                  index=index,
                                                                                  GB=True)
plt.close()

plot_GDF(m=m, T=T, radius=R1)
plt.close()

m2 = 1 ; M = m1 + m2 ; mu = (m1*m2)/M # m1 -> Mms, m2 -> Mwd

R2 = R_WD(m2)

print(f"Giant Star Radius: {R1:.3f} [Rsun], White Dwarf Radius: {R2:.3f} [Rsun], Giant Star Surface Temperature: {T(R1):.3f} [K].")

r0 = R1-R2 ; phi0 = 0
vr0 = 0 ; vphi0 = np.sqrt((G*M/(r0**3)))
Timescale = np.sqrt((4*(np.pi**2)*(r0**3))/(G*M))
print(f"Gravitational Timescale: {Timescale:.5f} days")

plot_F(R1, R2, F_GDF, type="GDF")
plt.savefig("04b - Force - 01.pdf", dpi=600) 
plt.savefig("04b - Force - 01.png", dpi=600) 
plt.close()

max_t = 1000000
t0 = 0 ; tf = max_t*Timescale ; h1 = 1e-2 ; h2 = 1e-4 ; sensitivity1 = 6 ; sensitivity2 = 0

t_RKF, r_RKF, phi_RKF, vr_RKF, vphi_RKF = RKF_system_4(he_core_radius, 6*R2,
                                                       f1, f2, f3, f4, h1, h2, t0, tf, r0, phi0, vr0, vphi0, sensitivity1, sensitivity2,
                                                       GB=True)
print(f"Orbital evolution lasted for t = {t_RKF[-1]:.5F} days.")

data_dict = {
    "t_RKF": t_RKF,
    "r_RKF": r_RKF,
    "phi_RKF": phi_RKF,
    "vr_RKF": vr_RKF,
    "vphi_RKF": vphi_RKF
}
file_name = "04b - 01.pkl"
save_data_to_file(data_dict, folder_name, file_name)

t_DP, r_DP, phi_DP, vr_DP, vphi_DP = Dormand_Prince_system_4(he_core_radius, 6*R2,
                                                         f1, f2, f3, f4, h1, h2, t0, tf, r0, phi0, vr0, vphi0, sensitivity1, sensitivity2,
                                                         GB=True)
print(f"Orbital evolution lasted for t = {t_DP[-1]:.5F} days.")

data_dict = {
    "t_DP": t_DP,
    "r_DP": r_DP,
    "phi_DP": phi_DP,
    "vr_DP": vr_DP,
    "vphi_DP": vphi_DP
}
file_name = "04b - 02.pkl"
save_data_to_file(data_dict, folder_name, file_name)

x_RKF, y_RKF, x_DP, y_DP, x1_RKF, x2_RKF, y1_RKF, y2_RKF, x1_DP, x2_DP, y1_DP, y2_DP = \
get_x_y_coordinates(r_1=r_RKF, phi_1=phi_RKF, vr_1=vr_RKF, vphi_1=vphi_RKF,
                      r_2=r_DP, phi_2=phi_DP, vr_2=vr_DP, vphi_2=vphi_DP,
                      m1=m1, m2=m2, M=M)

v_RKF, v_DP = velocity(r_1=r_RKF, phi_1=phi_RKF, vr_1=vr_RKF, vphi_1=vphi_RKF,
                       r_2=r_DP, phi_2=phi_DP, vr_2=vr_DP, vphi_2=vphi_DP)

plot_orbital_separation(x_1=x_RKF, y_1=y_RKF,
                        x_2=x_DP, y_2=y_DP)
plt.savefig("04b - 01.pdf", dpi=600) 
plt.savefig("04b - 01.png", dpi=600)
plt.close()

plot_two_bodies(x1_1=x1_RKF, y1_1=y1_RKF, x2_1=x2_RKF, y2_1=y2_RKF,
                x1_2=x1_DP, y1_2=y1_DP, x2_2=x2_DP, y2_2=y2_DP)
plt.savefig("04b - 02.pdf", dpi=600) 
plt.savefig("04b - 02.png", dpi=600)
plt.close()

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
plt.savefig("04b - 03.pdf", dpi=600) 
plt.savefig("04b - 03.png", dpi=600)
plt.close()

time_velocity_plots(t_1=t_RKF, r_1=r_RKF, phi_1=phi_RKF, vr_1=vr_RKF, vphi_1=vphi_RKF, E_1=E_RKF, e_1=e_RKF, v_1=v_RKF,
                    t_2=t_DP, r_2=r_DP, phi_2=phi_DP, vr_2=vr_DP, vphi_2=vphi_DP, E_2=E_DP, e_2=e_DP, v_2=v_DP)
plt.savefig("04b - 04.pdf", dpi=600) 
plt.savefig("04b - 04.png", dpi=600)
plt.close()

angle_plots(t_phi_min_1=t_phi_min_RKF, t_phi_max_1=t_phi_max_RKF,
            t_phi_min_2=t_phi_min_DP, t_phi_max_2=t_phi_max_DP,
            phi_max_1=phi_max_RKF, phi_min_1=phi_min_RKF,
            phi_max_2=phi_max_DP, phi_min_2=phi_min_DP)
plt.savefig("04b - 05.pdf", dpi=600) 
plt.savefig("04b - 05.png", dpi=600)
plt.close()

E_dot_DP, E_dot_RKF, E_dot_GW_DP, E_dot_GW_RKF = dEdt(t1=t_DP, r1=r_DP, E1=E_DP, t2=t_RKF, r2=r_RKF, E2=E_RKF, m=m, Mwd=m2, MMS=m1, RMS=R1)

plot_energy_loss(r1=r_DP, r2=r_RKF, dEdt1=E_dot_DP, dEdt2=E_dot_RKF, dEdt3=E_dot_GW_DP, dEdt4=E_dot_GW_RKF)
plt.savefig("04b - 06.pdf", dpi=600) 
plt.savefig("04b - 06.png", dpi=600)
plt.close()

# -----------------------------------------------------------------------------------------
# Solution 01b: e_i=0.2 - M_{GB}=1.0.
# -----------------------------------------------------------------------------------------

# e0 = 0.2
# rp = R1-R2
# r0 = ((1+e0)/(1-e0))*rp ; phi0 = 0
# vr0 = 0 ; vphi0 = np.sqrt((G*M/(r0**3))*(1-e0))
# Timescale = np.sqrt((4*(np.pi**2)*(r0**3))/(G*M))
# print(f"Gravitational Timescale: {Timescale:.5f} days")

# max_t = 1000000
# t0 = 0 ; tf = max_t*Timescale ; h1 = 1e-3 ; h2 = 1e-4 ; sensitivity1 = 6 ; sensitivity2 = 5

# t_RKF, r_RKF, phi_RKF, vr_RKF, vphi_RKF = RKF_system_4(he_core_radius, 6*R2,
#                                                        f1, f2, f3, f4, h1, h2, t0, tf, r0, phi0, vr0, vphi0, sensitivity1, sensitivity2,
#                                                        GB=True)
# print(f"Orbital evolution lasted for t = {t_RKF[-1]:.5F} days.")

# data_dict = {
#     "t_RKF": t_RKF,
#     "r_RKF": r_RKF,
#     "phi_RKF": phi_RKF,
#     "vr_RKF": vr_RKF,
#     "vphi_RKF": vphi_RKF
# }
# file_name = "04b - 03.pkl"
# save_data_to_file(data_dict, folder_name, file_name)

# t_DP, r_DP, phi_DP, vr_DP, vphi_DP = Dormand_Prince_system_4(he_core_radius, 6*R2,
#                                                          f1, f2, f3, f4, h1, h2, t0, tf, r0, phi0, vr0, vphi0, sensitivity1, sensitivity2,
#                                                          GB=True)
# print(f"Orbital evolution lasted for t = {t_DP[-1]:.5F} days.")

# data_dict = {
#     "t_DP": t_DP,
#     "r_DP": r_DP,
#     "phi_DP": phi_DP,
#     "vr_DP": vr_DP,
#     "vphi_DP": vphi_DP
# }
# file_name = "04b - 04.pkl"
# save_data_to_file(data_dict, folder_name, file_name)

# x_RKF, y_RKF, x_DP, y_DP, x1_RKF, x2_RKF, y1_RKF, y2_RKF, x1_DP, x2_DP, y1_DP, y2_DP = \
# get_x_y_coordinates(r_1=r_RKF, phi_1=phi_RKF, vr_1=vr_RKF, vphi_1=vphi_RKF,
#                       r_2=r_DP, phi_2=phi_DP, vr_2=vr_DP, vphi_2=vphi_DP,
#                       m1=m1, m2=m2, M=M)

# v_RKF, v_DP = velocity(r_1=r_RKF, phi_1=phi_RKF, vr_1=vr_RKF, vphi_1=vphi_RKF,
#                        r_2=r_DP, phi_2=phi_DP, vr_2=vr_DP, vphi_2=vphi_DP)

# plot_orbital_separation(x_1=x_RKF, y_1=y_RKF,
#                         x_2=x_DP, y_2=y_DP)
# plt.savefig("04b - 07.pdf", dpi=600) 
# plt.savefig("04b - 07.png", dpi=600)
# plt.close()

# plot_two_bodies(x1_1=x1_RKF, y1_1=y1_RKF, x2_1=x2_RKF, y2_1=y2_RKF,
#                 x1_2=x1_DP, y1_2=y1_DP, x2_2=x2_DP, y2_2=y2_DP)
# plt.savefig("04b - 08.pdf", dpi=600) 
# plt.savefig("04b - 08.png", dpi=600)
# plt.close()

# E_RKF, E_DP = energy(r_1=r_RKF, phi_1=phi_RKF, vr_1=vr_RKF, vphi_1=vphi_RKF,
#                     r_2=r_DP, phi_2=phi_DP, vr_2=vr_DP, vphi_2=vphi_DP,
#                     G=G, mu=mu, M=M)

# t_e1, t_e2, t_phi_max_RKF, t_phi_min_RKF, t_phi_max_DP, t_phi_min_DP, phi_max_DP, phi_min_DP, phi_max_RKF, phi_min_RKF, e_DP, e_RKF = \
# eccentricity(r_1=r_RKF, phi_1=phi_RKF, vr_1=vr_RKF, vphi_1=vphi_RKF,
#              r_2=r_DP, phi_2=phi_DP, vr_2=vr_DP, vphi_2=vphi_DP,
#              max_t1=t_RKF[-1], max_t2=t_DP[-1])

# time_plots(t_e1=t_e1, t_e2=t_e2,
#            t_1=t_RKF, r_1=r_RKF, phi_1=phi_RKF, vr_1=vr_RKF, vphi_1=vphi_RKF, E_1=E_RKF, e_1=e_RKF,
#            t_2=t_DP, r_2=r_DP, phi_2=phi_DP, vr_2=vr_DP, vphi_2=vphi_DP, E_2=E_DP, e_2=e_DP)
# plt.savefig("04b - 09.pdf", dpi=600) 
# plt.savefig("04b - 09.png", dpi=600)
# plt.close()

# time_velocity_plots(t_1=t_RKF, r_1=r_RKF, phi_1=phi_RKF, vr_1=vr_RKF, vphi_1=vphi_RKF, E_1=E_RKF, e_1=e_RKF, v_1=v_RKF,
#                     t_2=t_DP, r_2=r_DP, phi_2=phi_DP, vr_2=vr_DP, vphi_2=vphi_DP, E_2=E_DP, e_2=e_DP, v_2=v_DP)
# plt.savefig("04b - 10.pdf", dpi=600) 
# plt.savefig("04b - 10.png", dpi=600)
# plt.close()

# angle_plots(t_phi_min_1=t_phi_min_RKF, t_phi_max_1=t_phi_max_RKF,
#             t_phi_min_2=t_phi_min_DP, t_phi_max_2=t_phi_max_DP,
#             phi_max_1=phi_max_RKF, phi_min_1=phi_min_RKF,
#             phi_max_2=phi_max_DP, phi_min_2=phi_min_DP)
# plt.savefig("04b - 11.pdf", dpi=600) 
# plt.savefig("04b - 11.png", dpi=600)
# plt.close()

# E_dot_DP, E_dot_RKF, E_dot_GW_DP, E_dot_GW_RKF = dEdt(t1=t_DP, r1=r_DP, E1=E_DP, t2=t_RKF, r2=r_RKF, E2=E_RKF, m=m, Mwd=m2, MMS=m1, RMS=R1)

# plot_energy_loss(r1=r_DP, r2=r_RKF, dEdt1=E_dot_DP, dEdt2=E_dot_RKF, dEdt3=E_dot_GW_DP, dEdt4=E_dot_GW_RKF)
# plt.savefig("04b - 12.pdf", dpi=600) 
# plt.savefig("04b - 12.png", dpi=600)
# plt.close()

# -----------------------------------------------------------------------------------------
# Solution 02a: Initial conditions for circular Keplerian orbit - M_{GB}=3.0.
# -----------------------------------------------------------------------------------------

index = 7764
filename1 = "three_solar_mass/trimmed_history.data"
filename2 = "three_solar_mass/profile160.data"

star_age, m1, R1, he_core_mass, he_core_radius, m, rho, T, P = internal_structure(filename1=filename1,
                                                                                  filename2=filename2,
                                                                                  index=index,
                                                                                  GB=True)
plt.close()

plot_GDF(m=m, T=T, radius=R1)
plt.close()

m2 = 1 ; M = m1 + m2 ; mu = (m1*m2)/M # m1 -> Mms, m2 -> Mwd

R2 = R_WD(m2)

print(f"Giant Star Radius: {R1:.3f} [Rsun], White Dwarf Radius: {R2:.3f} [Rsun], Giant Star Surface Temperature: {T(R1):.3f} [K].")

r0 = R1-R2 ; phi0 = 0
vr0 = 0 ; vphi0 = np.sqrt((G*M/(r0**3)))
Timescale = np.sqrt((4*(np.pi**2)*(r0**3))/(G*M))
print(f"Gravitational Timescale: {Timescale:.5f} days")

plot_F(R1, R2, F_GDF, type="GDF")
plt.savefig("04b - Force - 02.pdf", dpi=600) 
plt.savefig("04b - Force - 02.png", dpi=600) 
plt.close()

max_t = 1000000
t0 = 0 ; tf = max_t*Timescale ; h1 = 1e-2 ; h2 = 1e-4 ; sensitivity1 = 9.8 ; sensitivity2 = 0

t_RKF, r_RKF, phi_RKF, vr_RKF, vphi_RKF = RKF_system_4(he_core_radius, 6*R2,
                                                       f1, f2, f3, f4, h1, h2, t0, tf, r0, phi0, vr0, vphi0, sensitivity1, sensitivity2,
                                                       GB=True)
print(f"Orbital evolution lasted for t = {t_RKF[-1]:.5F} days.")

data_dict = {
    "t_RKF": t_RKF,
    "r_RKF": r_RKF,
    "phi_RKF": phi_RKF,
    "vr_RKF": vr_RKF,
    "vphi_RKF": vphi_RKF
}
file_name = "04b - 05.pkl"
save_data_to_file(data_dict, folder_name, file_name)

t_DP, r_DP, phi_DP, vr_DP, vphi_DP = Dormand_Prince_system_4(he_core_radius, 6*R2,
                                                         f1, f2, f3, f4, h1, h2, t0, tf, r0, phi0, vr0, vphi0, sensitivity1, sensitivity2,
                                                         GB=True)
print(f"Orbital evolution lasted for t = {t_DP[-1]:.5F} days.")

data_dict = {
    "t_DP": t_DP,
    "r_DP": r_DP,
    "phi_DP": phi_DP,
    "vr_DP": vr_DP,
    "vphi_DP": vphi_DP
}
file_name = "04b - 06.pkl"
save_data_to_file(data_dict, folder_name, file_name)

x_RKF, y_RKF, x_DP, y_DP, x1_RKF, x2_RKF, y1_RKF, y2_RKF, x1_DP, x2_DP, y1_DP, y2_DP = \
get_x_y_coordinates(r_1=r_RKF, phi_1=phi_RKF, vr_1=vr_RKF, vphi_1=vphi_RKF,
                      r_2=r_DP, phi_2=phi_DP, vr_2=vr_DP, vphi_2=vphi_DP,
                      m1=m1, m2=m2, M=M)

v_RKF, v_DP = velocity(r_1=r_RKF, phi_1=phi_RKF, vr_1=vr_RKF, vphi_1=vphi_RKF,
                       r_2=r_DP, phi_2=phi_DP, vr_2=vr_DP, vphi_2=vphi_DP)

plot_orbital_separation(x_1=x_RKF, y_1=y_RKF,
                        x_2=x_DP, y_2=y_DP)
plt.savefig("04b - 13.pdf", dpi=600) 
plt.savefig("04b - 13.png", dpi=600)
plt.close()

plot_two_bodies(x1_1=x1_RKF, y1_1=y1_RKF, x2_1=x2_RKF, y2_1=y2_RKF,
                x1_2=x1_DP, y1_2=y1_DP, x2_2=x2_DP, y2_2=y2_DP)
plt.savefig("04b - 14.pdf", dpi=600) 
plt.savefig("04b - 14.png", dpi=600)
plt.close()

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
plt.savefig("04b - 15.pdf", dpi=600) 
plt.savefig("04b - 15.png", dpi=600)
plt.close()

time_velocity_plots(t_1=t_RKF, r_1=r_RKF, phi_1=phi_RKF, vr_1=vr_RKF, vphi_1=vphi_RKF, E_1=E_RKF, e_1=e_RKF, v_1=v_RKF,
                    t_2=t_DP, r_2=r_DP, phi_2=phi_DP, vr_2=vr_DP, vphi_2=vphi_DP, E_2=E_DP, e_2=e_DP, v_2=v_DP)
plt.savefig("04b - 16.pdf", dpi=600) 
plt.savefig("04b - 16.png", dpi=600)
plt.close()

angle_plots(t_phi_min_1=t_phi_min_RKF, t_phi_max_1=t_phi_max_RKF,
            t_phi_min_2=t_phi_min_DP, t_phi_max_2=t_phi_max_DP,
            phi_max_1=phi_max_RKF, phi_min_1=phi_min_RKF,
            phi_max_2=phi_max_DP, phi_min_2=phi_min_DP)
plt.savefig("04b - 17.pdf", dpi=600) 
plt.savefig("04b - 17.png", dpi=600)
plt.close()

E_dot_DP, E_dot_RKF, E_dot_GW_DP, E_dot_GW_RKF = dEdt(t1=t_DP, r1=r_DP, E1=E_DP, t2=t_RKF, r2=r_RKF, E2=E_RKF, m=m, Mwd=m2, MMS=m1, RMS=R1)

plot_energy_loss(r1=r_DP, r2=r_RKF, dEdt1=E_dot_DP, dEdt2=E_dot_RKF, dEdt3=E_dot_GW_DP, dEdt4=E_dot_GW_RKF)
plt.savefig("04b - 18.pdf", dpi=600) 
plt.savefig("04b - 18.png", dpi=600)
plt.close()

# -----------------------------------------------------------------------------------------
# Solution 02b: e_i=0.2 - M_{GB}=3.0.
# -----------------------------------------------------------------------------------------

# e0 = 0.2
# rp = R1-R2
# r0 = ((1+e0)/(1-e0))*rp ; phi0 = 0
# vr0 = 0 ; vphi0 = np.sqrt((G*M/(r0**3))*(1-e0))
# Timescale = np.sqrt((4*(np.pi**2)*(r0**3))/(G*M))
# print(f"Gravitational Timescale: {Timescale:.5f} days")

# max_t = 1000000
# t0 = 0 ; tf = max_t*Timescale ; h1 = 1e-3 ; h2 = 1e-4 ; sensitivity1 = 9.8 ; sensitivity2 = 8.5

# t_RKF, r_RKF, phi_RKF, vr_RKF, vphi_RKF = RKF_system_4(he_core_radius, 6*R2,
#                                                        f1, f2, f3, f4, h1, h2, t0, tf, r0, phi0, vr0, vphi0, sensitivity1, sensitivity2,
#                                                        GB=True)
# print(f"Orbital evolution lasted for t = {t_RKF[-1]:.5F} days.")

# data_dict = {
#     "t_RKF": t_RKF,
#     "r_RKF": r_RKF,
#     "phi_RKF": phi_RKF,
#     "vr_RKF": vr_RKF,
#     "vphi_RKF": vphi_RKF
# }
# file_name = "04b - 07.pkl"
# save_data_to_file(data_dict, folder_name, file_name)

# t_DP, r_DP, phi_DP, vr_DP, vphi_DP = Dormand_Prince_system_4(he_core_radius, 6*R2,
#                                                          f1, f2, f3, f4, h1, h2, t0, tf, r0, phi0, vr0, vphi0, sensitivity1, sensitivity2,
#                                                          GB=True)
# print(f"Orbital evolution lasted for t = {t_DP[-1]:.5F} days.")

# data_dict = {
#     "t_DP": t_DP,
#     "r_DP": r_DP,
#     "phi_DP": phi_DP,
#     "vr_DP": vr_DP,
#     "vphi_DP": vphi_DP
# }
# file_name = "04b - 08.pkl"
# save_data_to_file(data_dict, folder_name, file_name)

# x_RKF, y_RKF, x_DP, y_DP, x1_RKF, x2_RKF, y1_RKF, y2_RKF, x1_DP, x2_DP, y1_DP, y2_DP = \
# get_x_y_coordinates(r_1=r_RKF, phi_1=phi_RKF, vr_1=vr_RKF, vphi_1=vphi_RKF,
#                       r_2=r_DP, phi_2=phi_DP, vr_2=vr_DP, vphi_2=vphi_DP,
#                       m1=m1, m2=m2, M=M)

# v_RKF, v_DP = velocity(r_1=r_RKF, phi_1=phi_RKF, vr_1=vr_RKF, vphi_1=vphi_RKF,
#                        r_2=r_DP, phi_2=phi_DP, vr_2=vr_DP, vphi_2=vphi_DP)

# plot_orbital_separation(x_1=x_RKF, y_1=y_RKF,
#                         x_2=x_DP, y_2=y_DP)
# plt.savefig("04b - 19.pdf", dpi=600) 
# plt.savefig("04b - 19.png", dpi=600)
# plt.close()

# plot_two_bodies(x1_1=x1_RKF, y1_1=y1_RKF, x2_1=x2_RKF, y2_1=y2_RKF,
#                 x1_2=x1_DP, y1_2=y1_DP, x2_2=x2_DP, y2_2=y2_DP)
# plt.savefig("04b - 20.pdf", dpi=600) 
# plt.savefig("04b - 20.png", dpi=600)
# plt.close()

# E_RKF, E_DP = energy(r_1=r_RKF, phi_1=phi_RKF, vr_1=vr_RKF, vphi_1=vphi_RKF,
#                     r_2=r_DP, phi_2=phi_DP, vr_2=vr_DP, vphi_2=vphi_DP,
#                     G=G, mu=mu, M=M)

# t_e1, t_e2, t_phi_max_RKF, t_phi_min_RKF, t_phi_max_DP, t_phi_min_DP, phi_max_DP, phi_min_DP, phi_max_RKF, phi_min_RKF, e_DP, e_RKF = \
# eccentricity(r_1=r_RKF, phi_1=phi_RKF, vr_1=vr_RKF, vphi_1=vphi_RKF,
#              r_2=r_DP, phi_2=phi_DP, vr_2=vr_DP, vphi_2=vphi_DP,
#              max_t1=t_RKF[-1], max_t2=t_DP[-1])

# time_plots(t_e1=t_e1, t_e2=t_e2,
#            t_1=t_RKF, r_1=r_RKF, phi_1=phi_RKF, vr_1=vr_RKF, vphi_1=vphi_RKF, E_1=E_RKF, e_1=e_RKF,
#            t_2=t_DP, r_2=r_DP, phi_2=phi_DP, vr_2=vr_DP, vphi_2=vphi_DP, E_2=E_DP, e_2=e_DP)
# plt.savefig("04b - 21.pdf", dpi=600) 
# plt.savefig("04b - 21.png", dpi=600)
# plt.close()

# time_velocity_plots(t_1=t_RKF, r_1=r_RKF, phi_1=phi_RKF, vr_1=vr_RKF, vphi_1=vphi_RKF, E_1=E_RKF, e_1=e_RKF, v_1=v_RKF,
#                     t_2=t_DP, r_2=r_DP, phi_2=phi_DP, vr_2=vr_DP, vphi_2=vphi_DP, E_2=E_DP, e_2=e_DP, v_2=v_DP)
# plt.savefig("04b - 22.pdf", dpi=600) 
# plt.savefig("04b - 22.png", dpi=600)
# plt.close()

# angle_plots(t_phi_min_1=t_phi_min_RKF, t_phi_max_1=t_phi_max_RKF,
#             t_phi_min_2=t_phi_min_DP, t_phi_max_2=t_phi_max_DP,
#             phi_max_1=phi_max_RKF, phi_min_1=phi_min_RKF,
#             phi_max_2=phi_max_DP, phi_min_2=phi_min_DP)
# plt.savefig("04b - 23.pdf", dpi=600) 
# plt.savefig("04b - 23.png", dpi=600)
# plt.close()

# E_dot_DP, E_dot_RKF, E_dot_GW_DP, E_dot_GW_RKF = dEdt(t1=t_DP, r1=r_DP, E1=E_DP, t2=t_RKF, r2=r_RKF, E2=E_RKF, m=m, Mwd=m2, MMS=m1, RMS=R1)

# plot_energy_loss(r1=r_DP, r2=r_RKF, dEdt1=E_dot_DP, dEdt2=E_dot_RKF, dEdt3=E_dot_GW_DP, dEdt4=E_dot_GW_RKF)
# plt.savefig("04b - 24.pdf", dpi=600) 
# plt.savefig("04b - 24.png", dpi=600)
# plt.close()

# -----------------------------------------------------------------------------------------
# Solution 03a: Initial conditions for circular Keplerian orbit - M_{GB}=5.0.
# -----------------------------------------------------------------------------------------

index = 3565
filename1 = "five_solar_mass/trimmed_history.data"
filename2 = "five_solar_mass/profile75.data"

star_age, m1, R1, he_core_mass, he_core_radius, m, rho, T, P = internal_structure(filename1=filename1,
                                                                                  filename2=filename2,
                                                                                  index=index,
                                                                                  GB=True)
plt.close()

plot_GDF(m=m, T=T, radius=R1)
plt.close()

m2 = 1 ; M = m1 + m2 ; mu = (m1*m2)/M # m1 -> Mms, m2 -> Mwd

R2 = R_WD(m2)

print(f"Giant Star Radius: {R1:.3f} [Rsun], White Dwarf Radius: {R2:.3f} [Rsun], Giant Star Surface Temperature: {T(R1):.3f} [K].")

r0 = R1-R2 ; phi0 = 0
vr0 = 0 ; vphi0 = np.sqrt((G*M/(r0**3)))
Timescale = np.sqrt((4*(np.pi**2)*(r0**3))/(G*M))
print(f"Gravitational Timescale: {Timescale:.5f} days")

plot_F(R1, R2, F_GDF, type="GDF")
plt.savefig("04b - Force - 03.pdf", dpi=600) 
plt.savefig("04b - Force - 03.png", dpi=600)
plt.close() 

max_t = 1000000
t0 = 0 ; tf = max_t*Timescale ; h1 = 1e-2 ; h2 = 1e-4 ; sensitivity1 = 38 ; sensitivity2 = 0

t_RKF, r_RKF, phi_RKF, vr_RKF, vphi_RKF = RKF_system_4(he_core_radius, 6*R2,
                                                       f1, f2, f3, f4, h1, h2, t0, tf, r0, phi0, vr0, vphi0, sensitivity1, sensitivity2,
                                                       GB=True)
print(f"Orbital evolution lasted for t = {t_RKF[-1]:.5F} days.")

data_dict = {
    "t_RKF": t_RKF,
    "r_RKF": r_RKF,
    "phi_RKF": phi_RKF,
    "vr_RKF": vr_RKF,
    "vphi_RKF": vphi_RKF
}
file_name = "04b - 09.pkl"
save_data_to_file(data_dict, folder_name, file_name)

t_DP, r_DP, phi_DP, vr_DP, vphi_DP = Dormand_Prince_system_4(he_core_radius, 6*R2,
                                                         f1, f2, f3, f4, h1, h2, t0, tf, r0, phi0, vr0, vphi0, sensitivity1, sensitivity2,
                                                         GB=True)
print(f"Orbital evolution lasted for t = {t_DP[-1]:.5F} days.")

data_dict = {
    "t_DP": t_DP,
    "r_DP": r_DP,
    "phi_DP": phi_DP,
    "vr_DP": vr_DP,
    "vphi_DP": vphi_DP
}
file_name = "04b - 10.pkl"
save_data_to_file(data_dict, folder_name, file_name)

x_RKF, y_RKF, x_DP, y_DP, x1_RKF, x2_RKF, y1_RKF, y2_RKF, x1_DP, x2_DP, y1_DP, y2_DP = \
get_x_y_coordinates(r_1=r_RKF, phi_1=phi_RKF, vr_1=vr_RKF, vphi_1=vphi_RKF,
                      r_2=r_DP, phi_2=phi_DP, vr_2=vr_DP, vphi_2=vphi_DP,
                      m1=m1, m2=m2, M=M)

v_RKF, v_DP = velocity(r_1=r_RKF, phi_1=phi_RKF, vr_1=vr_RKF, vphi_1=vphi_RKF,
                       r_2=r_DP, phi_2=phi_DP, vr_2=vr_DP, vphi_2=vphi_DP)

plot_orbital_separation(x_1=x_RKF, y_1=y_RKF,
                        x_2=x_DP, y_2=y_DP)
plt.savefig("04b - 25.pdf", dpi=600) 
plt.savefig("04b - 25.png", dpi=600)
plt.close()

plot_two_bodies(x1_1=x1_RKF, y1_1=y1_RKF, x2_1=x2_RKF, y2_1=y2_RKF,
                x1_2=x1_DP, y1_2=y1_DP, x2_2=x2_DP, y2_2=y2_DP)
plt.savefig("04b - 26.pdf", dpi=600) 
plt.savefig("04b - 26.png", dpi=600)
plt.close()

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
plt.savefig("04b - 27.pdf", dpi=600) 
plt.savefig("04b - 27.png", dpi=600)
plt.close()

time_velocity_plots(t_1=t_RKF, r_1=r_RKF, phi_1=phi_RKF, vr_1=vr_RKF, vphi_1=vphi_RKF, E_1=E_RKF, e_1=e_RKF, v_1=v_RKF,
                    t_2=t_DP, r_2=r_DP, phi_2=phi_DP, vr_2=vr_DP, vphi_2=vphi_DP, E_2=E_DP, e_2=e_DP, v_2=v_DP)
plt.savefig("04b - 28.pdf", dpi=600) 
plt.savefig("04b - 28.png", dpi=600)
plt.close()

angle_plots(t_phi_min_1=t_phi_min_RKF, t_phi_max_1=t_phi_max_RKF,
            t_phi_min_2=t_phi_min_DP, t_phi_max_2=t_phi_max_DP,
            phi_max_1=phi_max_RKF, phi_min_1=phi_min_RKF,
            phi_max_2=phi_max_DP, phi_min_2=phi_min_DP)
plt.savefig("04b - 29.pdf", dpi=600) 
plt.savefig("04b - 29.png", dpi=600)
plt.close()

E_dot_DP, E_dot_RKF, E_dot_GW_DP, E_dot_GW_RKF = dEdt(t1=t_DP, r1=r_DP, E1=E_DP, t2=t_RKF, r2=r_RKF, E2=E_RKF, m=m, Mwd=m2, MMS=m1, RMS=R1)

plot_energy_loss(r1=r_DP, r2=r_RKF, dEdt1=E_dot_DP, dEdt2=E_dot_RKF, dEdt3=E_dot_GW_DP, dEdt4=E_dot_GW_RKF)
plt.savefig("04b - 30.pdf", dpi=600) 
plt.savefig("04b - 30.png", dpi=600)
plt.close()

# -----------------------------------------------------------------------------------------
# Solution 03b: e_i=0.2 - M_{GB}=5.0.
# -----------------------------------------------------------------------------------------

# e0 = 0.2
# rp = R1-R2
# r0 = ((1+e0)/(1-e0))*rp ; phi0 = 0
# vr0 = 0 ; vphi0 = np.sqrt((G*M/(r0**3))*(1-e0))
# Timescale = np.sqrt((4*(np.pi**2)*(r0**3))/(G*M))
# print(f"Gravitational Timescale: {Timescale:.5f} days")

# max_t = 1000000
# t0 = 0 ; tf = max_t*Timescale ; h1 = 1e-3 ; h2 = 1e-4 ; sensitivity1 = 38 ; sensitivity2 = 20

# t_RKF, r_RKF, phi_RKF, vr_RKF, vphi_RKF = RKF_system_4(he_core_radius, 6*R2,
#                                                        f1, f2, f3, f4, h1, h2, t0, tf, r0, phi0, vr0, vphi0, sensitivity1, sensitivity2,
#                                                        GB=True)
# print(f"Orbital evolution lasted for t = {t_RKF[-1]:.5F} days.")

# data_dict = {
#     "t_RKF": t_RKF,
#     "r_RKF": r_RKF,
#     "phi_RKF": phi_RKF,
#     "vr_RKF": vr_RKF,
#     "vphi_RKF": vphi_RKF
# }
# file_name = "04b - 11.pkl"
# save_data_to_file(data_dict, folder_name, file_name)

# t_DP, r_DP, phi_DP, vr_DP, vphi_DP = Dormand_Prince_system_4(he_core_radius, 6*R2,
#                                                          f1, f2, f3, f4, h1, h2, t0, tf, r0, phi0, vr0, vphi0, sensitivity1, sensitivity2,
#                                                          GB=True)
# print(f"Orbital evolution lasted for t = {t_DP[-1]:.5F} days.")

# data_dict = {
#     "t_DP": t_DP,
#     "r_DP": r_DP,
#     "phi_DP": phi_DP,
#     "vr_DP": vr_DP,
#     "vphi_DP": vphi_DP
# }
# file_name = "04b - 12.pkl"
# save_data_to_file(data_dict, folder_name, file_name)

# x_RKF, y_RKF, x_DP, y_DP, x1_RKF, x2_RKF, y1_RKF, y2_RKF, x1_DP, x2_DP, y1_DP, y2_DP = \
# get_x_y_coordinates(r_1=r_RKF, phi_1=phi_RKF, vr_1=vr_RKF, vphi_1=vphi_RKF,
#                       r_2=r_DP, phi_2=phi_DP, vr_2=vr_DP, vphi_2=vphi_DP,
#                       m1=m1, m2=m2, M=M)

# v_RKF, v_DP = velocity(r_1=r_RKF, phi_1=phi_RKF, vr_1=vr_RKF, vphi_1=vphi_RKF,
#                        r_2=r_DP, phi_2=phi_DP, vr_2=vr_DP, vphi_2=vphi_DP)

# plot_orbital_separation(x_1=x_RKF, y_1=y_RKF,
#                         x_2=x_DP, y_2=y_DP)
# plt.savefig("04b - 31.pdf", dpi=600) 
# plt.savefig("04b - 31.png", dpi=600)
# plt.close()

# plot_two_bodies(x1_1=x1_RKF, y1_1=y1_RKF, x2_1=x2_RKF, y2_1=y2_RKF,
#                 x1_2=x1_DP, y1_2=y1_DP, x2_2=x2_DP, y2_2=y2_DP)
# plt.savefig("04b - 32.pdf", dpi=600) 
# plt.savefig("04b - 32.png", dpi=600)
# plt.close()

# E_RKF, E_DP = energy(r_1=r_RKF, phi_1=phi_RKF, vr_1=vr_RKF, vphi_1=vphi_RKF,
#                     r_2=r_DP, phi_2=phi_DP, vr_2=vr_DP, vphi_2=vphi_DP,
#                     G=G, mu=mu, M=M)

# t_e1, t_e2, t_phi_max_RKF, t_phi_min_RKF, t_phi_max_DP, t_phi_min_DP, phi_max_DP, phi_min_DP, phi_max_RKF, phi_min_RKF, e_DP, e_RKF = \
# eccentricity(r_1=r_RKF, phi_1=phi_RKF, vr_1=vr_RKF, vphi_1=vphi_RKF,
#              r_2=r_DP, phi_2=phi_DP, vr_2=vr_DP, vphi_2=vphi_DP,
#              max_t1=t_RKF[-1], max_t2=t_DP[-1])

# time_plots(t_e1=t_e1, t_e2=t_e2,
#            t_1=t_RKF, r_1=r_RKF, phi_1=phi_RKF, vr_1=vr_RKF, vphi_1=vphi_RKF, E_1=E_RKF, e_1=e_RKF,
#            t_2=t_DP, r_2=r_DP, phi_2=phi_DP, vr_2=vr_DP, vphi_2=vphi_DP, E_2=E_DP, e_2=e_DP)
# plt.savefig("04b - 33.pdf", dpi=600) 
# plt.savefig("04b - 33.png", dpi=600)
# plt.close()

# time_velocity_plots(t_1=t_RKF, r_1=r_RKF, phi_1=phi_RKF, vr_1=vr_RKF, vphi_1=vphi_RKF, E_1=E_RKF, e_1=e_RKF, v_1=v_RKF,
#                     t_2=t_DP, r_2=r_DP, phi_2=phi_DP, vr_2=vr_DP, vphi_2=vphi_DP, E_2=E_RKF, e_2=e_DP, v_2=v_DP)
# plt.savefig("04b - 34.pdf", dpi=600) 
# plt.savefig("04b - 34.png", dpi=600)
# plt.close()

# angle_plots(t_phi_min_1=t_phi_min_RKF, t_phi_max_1=t_phi_max_RKF,
#             t_phi_min_2=t_phi_min_DP, t_phi_max_2=t_phi_max_DP,
#             phi_max_1=phi_max_RKF, phi_min_1=phi_min_RKF,
#             phi_max_2=phi_max_DP, phi_min_2=phi_min_DP)
# plt.savefig("04b - 35.pdf", dpi=600) 
# plt.savefig("04b - 35.png", dpi=600)
# plt.close()

# E_dot_DP, E_dot_RKF, E_dot_GW_DP, E_dot_GW_RKF = dEdt(t1=t_DP, r1=r_DP, E1=E_DP, t2=t_RKF, r2=r_RKF, E2=E_RKF, m=m, Mwd=m2, MMS=m1, RMS=R1)

# plot_energy_loss(r1=r_DP, r2=r_RKF, dEdt1=E_dot_DP, dEdt2=E_dot_RKF, dEdt3=E_dot_GW_DP, dEdt4=E_dot_GW_RKF)
# plt.savefig("04b - 36.pdf", dpi=600) 
# plt.savefig("04b - 36.png", dpi=600)
# plt.close()

# -----------------------------------------------------------------------------------------
# Solution 04a: Initial conditions for circular Keplerian orbit - M_{GB}=10.0.
# -----------------------------------------------------------------------------------------

#index = 1395
#filename1 = "ten_solar_mass/trimmed_history.data"
#filename2 = "ten_solar_mass/profile61.data"

#star_age, m1, R1, he_core_mass, he_core_radius, m, rho, T, P = internal_structure(filename1=filename1,
#                                                                                  filename2=filename2,
#                                                                                  index=index,
#                                                                                  GB=True)
#plt.close()

#plot_GDF(m=m, T=T, radius=R1)
#plt.close()

#m2 = 1 ; M = m1 + m2 ; mu = (m1*m2)/M # m1 -> Mms, m2 -> Mwd
#
#R2 = R_WD(m2)
#
#print(f"Giant Star Radius: {R1:.3f} [Rsun], White Dwarf Radius: {R2:.3f} [Rsun], Giant Star Surface Temperature: {T(R1):.3f} [K].")

#r0 = R1-R2 ; phi0 = 0
#vr0 = 0 ; vphi0 = np.sqrt((G*M/(r0**3)))
#Timescale = np.sqrt((4*(np.pi**2)*(r0**3))/(G*M))
#print(f"Gravitational Timescale: {Timescale:.5f} days")

#plot_F(R1, R2, F_GDF, type="GDF")
#plt.savefig("04b - 37.pdf", dpi=600) 
#plt.savefig("04b - 37.png", dpi=600) 
#plt.close()

#max_t = 1000000
#t0 = 0 ; tf = max_t*Timescale ; h1 = 1e-2 ; h2 = 1e-4 ; sensitivity1 = 75 ; sensitivity2 = 0

#t_RKF, r_RKF, phi_RKF, vr_RKF, vphi_RKF = RKF_system_4(he_core_radius, 6*R2,
#                                                       f1, f2, f3, f4, h1, h2, t0, tf, r0, phi0, vr0, vphi0, sensitivity1, sensitivity2,
#                                                       GB=True)
#print(f"Orbital evolution lasted for t = {t_RKF[-1]:.5F} days.")

#data_dict = {
#    "t_RKF": t_RKF,
#    "r_RKF": r_RKF,
#    "phi_RKF": phi_RKF,
#    "vr_RKF": vr_RKF,
#    "vphi_RKF": vphi_RKF
#}
#file_name = "04b - 13.pkl"
#save_data_to_file(data_dict, folder_name, file_name)

#t_DP, r_DP, phi_DP, vr_DP, vphi_DP = Dormand_Prince_system_4(he_core_radius, 6*R2,
#                                                         f1, f2, f3, f4, h1, h2, t0, tf, r0, phi0, vr0, vphi0, sensitivity1, sensitivity2,
#                                                         GB=True)
#print(f"Orbital evolution lasted for t = {t_DP[-1]:.5F} days.")

#data_dict = {
#    "t_DP": t_DP,
#    "r_DP": r_DP,
#    "phi_DP": phi_DP,
#    "vr_DP": vr_DP,
#    "vphi_DP": vphi_DP
#}
#file_name = "04b - 14.pkl"
#save_data_to_file(data_dict, folder_name, file_name)

#x_RKF, y_RKF, x_DP, y_DP, x1_RKF, x2_RKF, y1_RKF, y2_RKF, x1_DP, x2_DP, y1_DP, y2_DP = \
#get_x_y_coordinates(r_1=r_RKF, phi_1=phi_RKF, vr_1=vr_RKF, vphi_1=vphi_RKF,
#                      r_2=r_DP, phi_2=phi_DP, vr_2=vr_DP, vphi_2=vphi_DP,
#                      m1=m1, m2=m2, M=M)

#v_RKF, v_DP = velocity(r_1=r_RKF, phi_1=phi_RKF, vr_1=vr_RKF, vphi_1=vphi_RKF,
#                       r_2=r_DP, phi_2=phi_DP, vr_2=vr_DP, vphi_2=vphi_DP)

#plot_orbital_separation(x_1=x_RKF, y_1=y_RKF,
#                        x_2=x_DP, y_2=y_DP)
#plt.savefig("04b - 38.pdf", dpi=600) 
#plt.savefig("04b - 38.png", dpi=600)
#plt.close() 

#plot_two_bodies(x1_1=x1_RKF, y1_1=y1_RKF, x2_1=x2_RKF, y2_1=y2_RKF,
#                x1_2=x1_DP, y1_2=y1_DP, x2_2=x2_DP, y2_2=y2_DP)
#plt.savefig("04b - 39.pdf", dpi=600) 
#plt.savefig("04b - 39.png", dpi=600) 
#plt.close()

#E_RKF, E_DP = energy(r_1=r_RKF, phi_1=phi_RKF, vr_1=vr_RKF, vphi_1=vphi_RKF,
#                    r_2=r_DP, phi_2=phi_DP, vr_2=vr_DP, vphi_2=vphi_DP,
#                    G=G, mu=mu, M=M)

#t_e1, t_e2, t_phi_max_RKF, t_phi_min_RKF, t_phi_max_DP, t_phi_min_DP, phi_max_DP, phi_min_DP, phi_max_RKF, phi_min_RKF, e_DP, e_RKF = \
#eccentricity(r_1=r_RKF, phi_1=phi_RKF, vr_1=vr_RKF, vphi_1=vphi_RKF,
#             r_2=r_DP, phi_2=phi_DP, vr_2=vr_DP, vphi_2=vphi_DP,
#             max_t1=t_RKF[-1], max_t2=t_DP[-1])

#time_plots(t_e1=t_e1, t_e2=t_e2,
#           t_1=t_RKF, r_1=r_RKF, phi_1=phi_RKF, vr_1=vr_RKF, vphi_1=vphi_RKF, E_1=E_RKF, e_1=e_RKF,
#           t_2=t_DP, r_2=r_DP, phi_2=phi_DP, vr_2=vr_DP, vphi_2=vphi_DP, E_2=E_DP, e_2=e_DP)
#plt.savefig("04b - 40.pdf", dpi=600) 
#plt.savefig("04b - 40.png", dpi=600) 
#plt.close()

#time_velocity_plots(t_1=t_RKF, r_1=r_RKF, phi_1=phi_RKF, vr_1=vr_RKF, vphi_1=vphi_RKF, E_1=E_RKF, e_1=e_RKF, v_1=v_RKF,
#                    t_2=t_DP, r_2=r_DP, phi_2=phi_DP, vr_2=vr_DP, vphi_2=vphi_DP, E_2=E_DP, e_2=e_DP, v_2=v_DP)
#plt.savefig("04b - 41.pdf", dpi=600) 
#plt.savefig("04b - 41.png", dpi=600)
#plt.close() 

#angle_plots(t_phi_min_1=t_phi_min_RKF, t_phi_max_1=t_phi_max_RKF,
#            t_phi_min_2=t_phi_min_DP, t_phi_max_2=t_phi_max_DP,
#            phi_max_1=phi_max_RKF, phi_min_1=phi_min_RKF,
#            phi_max_2=phi_max_DP, phi_min_2=phi_min_DP)
#plt.savefig("04b - 42.pdf", dpi=600) 
#plt.savefig("04b - 42.png", dpi=600) 
#plt.close()

#E_dot_DP, E_dot_RKF, E_dot_GW_DP, E_dot_GW_RKF = dEdt(t1=t_DP, r1=r_DP, E1=E_DP, t2=t_RKF, r2=r_RKF, E2=E_RKF, m=m, Mwd=m2, MMS=m1, RMS=R1)

#plot_energy_loss(r1=r_DP, r2=r_RKF, dEdt1=E_dot_DP, dEdt2=E_dot_RKF, dEdt3=E_dot_GW_DP, dEdt4=E_dot_GW_RKF)
#plt.savefig("04b - 43.pdf", dpi=600) 
#plt.savefig("04b - 43.png", dpi=600) 
#plt.close()

# -----------------------------------------------------------------------------------------
# Solution 04b: e_i=0.2 - M_{GB}=10.0.
# -----------------------------------------------------------------------------------------

#e0 = 0.2
#rp = R1-R2
#r0 = ((1+e0)/(1-e0))*rp ; phi0 = 0
#vr0 = 0 ; vphi0 = np.sqrt((G*M/(r0**3))*(1-e0))
#Timescale = np.sqrt((4*(np.pi**2)*(r0**3))/(G*M))
#print(f"Gravitational Timescale: {Timescale:.5f} days")

#max_t = 1000000
#t0 = 0 ; tf = max_t*Timescale ; h1 = 1e-3 ; h2 = 1e-4 ; sensitivity1 = 75 ; sensitivity2 = 60

#t_RKF, r_RKF, phi_RKF, vr_RKF, vphi_RKF = RKF_system_4(he_core_radius, 6*R2,
#                                                       f1, f2, f3, f4, h1, h2, t0, tf, r0, phi0, vr0, vphi0, sensitivity1, sensitivity2,
#                                                       GB=True)
#print(f"Orbital evolution lasted for t = {t_RKF[-1]:.5F} days.")

#data_dict = {
#    "t_RKF": t_RKF,
#    "r_RKF": r_RKF,
#    "phi_RKF": phi_RKF,
#    "vr_RKF": vr_RKF,
#    "vphi_RKF": vphi_RKF
#}
#file_name = "04b - 15.pkl"
#save_data_to_file(data_dict, folder_name, file_name)

#t_DP, r_DP, phi_DP, vr_DP, vphi_DP = Dormand_Prince_system_4(he_core_radius, 6*R2,
#                                                         f1, f2, f3, f4, h1, h2, t0, tf, r0, phi0, vr0, vphi0, sensitivity1, sensitivity2,
#                                                         GB=True)
#print(f"Orbital evolution lasted for t = {t_DP[-1]:.5F} days.")

#data_dict = {
#    "t_DP": t_DP,
#    "r_DP": r_DP,
#    "phi_DP": phi_DP,
#    "vr_DP": vr_DP,
#    "vphi_DP": vphi_DP
#}
#file_name = "04b - 16.pkl"
#save_data_to_file(data_dict, folder_name, file_name)

#x_RKF, y_RKF, x_DP, y_DP, x1_RKF, x2_RKF, y1_RKF, y2_RKF, x1_DP, x2_DP, y1_DP, y2_DP = \
#get_x_y_coordinates(r_1=r_RKF, phi_1=phi_RKF, vr_1=vr_RKF, vphi_1=vphi_RKF,
#                      r_2=r_DP, phi_2=phi_DP, vr_2=vr_DP, vphi_2=vphi_DP,
#                      m1=m1, m2=m2, M=M)

#v_RKF, v_DP = velocity(r_1=r_RKF, phi_1=phi_RKF, vr_1=vr_RKF, vphi_1=vphi_RKF,
#                       r_2=r_DP, phi_2=phi_DP, vr_2=vr_DP, vphi_2=vphi_DP)

#plot_orbital_separation(x_1=x_RKF, y_1=y_RKF,
#                        x_2=x_DP, y_2=y_DP)
#plt.savefig("04b - 44.pdf", dpi=600) 
#plt.savefig("04b - 44.png", dpi=600) 
#plt.close()

#plot_two_bodies(x1_1=x1_RKF, y1_1=y1_RKF, x2_1=x2_RKF, y2_1=y2_RKF,
#                x1_2=x1_DP, y1_2=y1_DP, x2_2=x2_DP, y2_2=y2_DP)
#plt.savefig("04b - 45.pdf", dpi=600) 
#plt.savefig("04b - 45.png", dpi=600) 
#plt.close()

#E_RKF, E_DP = energy(r_1=r_RKF, phi_1=phi_RKF, vr_1=vr_RKF, vphi_1=vphi_RKF,
#                    r_2=r_DP, phi_2=phi_DP, vr_2=vr_DP, vphi_2=vphi_DP,
#                    G=G, mu=mu, M=M)

#t_e1, t_e2, t_phi_max_RKF, t_phi_min_RKF, t_phi_max_DP, t_phi_min_DP, phi_max_DP, phi_min_DP, phi_max_RKF, phi_min_RKF, e_DP, e_RKF = \
#eccentricity(r_1=r_RKF, phi_1=phi_RKF, vr_1=vr_RKF, vphi_1=vphi_RKF,
#             r_2=r_DP, phi_2=phi_DP, vr_2=vr_DP, vphi_2=vphi_DP,
#             max_t1=t_RKF[-1], max_t2=t_DP[-1])

#time_plots(t_e1=t_e1, t_e2=t_e2,
#           t_1=t_RKF, r_1=r_RKF, phi_1=phi_RKF, vr_1=vr_RKF, vphi_1=vphi_RKF, E_1=E_RKF, e_1=e_RKF,
#           t_2=t_DP, r_2=r_DP, phi_2=phi_DP, vr_2=vr_DP, vphi_2=vphi_DP, E_2=E_DP, e_2=e_DP)
#plt.savefig("04b - 46.pdf", dpi=600) 
#plt.savefig("04b - 46.png", dpi=600) 
#plt.close()

#time_velocity_plots(t_1=t_RKF, r_1=r_RKF, phi_1=phi_RKF, vr_1=vr_RKF, vphi_1=vphi_RKF, E_1=E_RKF, e_1=e_RKF, v_1=v_RKF,
#                    t_2=t_DP, r_2=r_DP, phi_2=phi_DP, vr_2=vr_DP, vphi_2=vphi_DP, E_2=E_DP, e_2=e_DP, v_2=v_DP)
#plt.savefig("04b - 47.pdf", dpi=600) 
#plt.savefig("04b - 47.png", dpi=600) 
#plt.close()

#angle_plots(t_phi_min_1=t_phi_min_RKF, t_phi_max_1=t_phi_max_RKF,
#            t_phi_min_2=t_phi_min_DP, t_phi_max_2=t_phi_max_DP,
#            phi_max_1=phi_max_RKF, phi_min_1=phi_min_RKF,
#            phi_max_2=phi_max_DP, phi_min_2=phi_min_DP)
#plt.savefig("04b - 48.pdf", dpi=600) 
#plt.savefig("04b - 48.png", dpi=600)
#plt.close() 

#E_dot_DP, E_dot_RKF, E_dot_GW_DP, E_dot_GW_RKF = dEdt(t1=t_DP, r1=r_DP, E1=E_DP, t2=t_RKF, r2=r_RKF, E2=E_RKF, m=m, Mwd=m2, MMS=m1, RMS=R1)

#plot_energy_loss(r1=r_DP, r2=r_RKF, dEdt1=E_dot_DP, dEdt2=E_dot_RKF, dEdt3=E_dot_GW_DP, dEdt4=E_dot_GW_RKF)
#plt.savefig("04b - 49.pdf", dpi=600) 
#plt.savefig("04b - 49.png", dpi=600) 
#plt.close()

# -----------------------------------------------------------------------------------------
# End of code.
# -----------------------------------------------------------------------------------------