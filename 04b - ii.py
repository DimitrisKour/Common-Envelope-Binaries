# -----------------------------------------------------------------------------------------
# Continuation of 04b_i for elliptic orbits.
# -----------------------------------------------------------------------------------------

from internal_structure import *
from utils import *
from eccentric_orbits import *

# Necessary initializations to save figures automatically.
saver = FigureSaver()
fig_folder = "04b_ii" # Name of folder where figures are stored.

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
folder_name = "04b_ii - Results"

# -----------------------------------------------------------------------------------------
# Solution 01b: e_i=0.2 - M_{GB}=1.0.
# -----------------------------------------------------------------------------------------

index = 799
filename1 = "one_solar_mass/trimmed_history.data"
filename2 = "one_solar_mass/profile20.data"

star_age, m1, R1, he_core_mass, he_core_radius, m, dmdr, rho, T, P = internal_structure(filename1=filename1,
                                                                                  filename2=filename2,
                                                                                  index=index,
                                                                                  GB=True)
plt.close()

plot_GDF(m=m, T=T, radius=R1)
plt.close()

m2 = 1 ; M = m1 + m2 ; mu = (m1*m2)/M # m1 -> Mms, m2 -> Mwd

R2 = R_WD(m2)

print(f"Giant Star Radius: {R1:.3f} [Rsun], White Dwarf Radius: {R2:.3f} [Rsun], Giant Star Surface Temperature: {T(R1):.3f} [K].")

# 1st run.

e0 = 0.2
rp = R1 - R2
r0 = ((1+e0)/(1-e0))*rp ; phi0 = 0
vr0 = 0 ; vphi0 = np.sqrt((G*M/(r0**3))*(1-e0))
alpha = (rp + r0) / 2
Timescale = 2*np.pi*np.sqrt((alpha**3)/mu)

max_t = 100
t0 = 0 ; tf = max_t*Timescale ; h1 = 1e-3 ; h2 = 1e-3 ; sensitivity1 = 6 ; sensitivity2 = 0
print(f"Orbit starts at t = {t0} days and ends at t = {tf} days.")

t_RKF_1, r_RKF_1, phi_RKF_1, vr_RKF_1, vphi_RKF_1 = RKF_system_4(he_core_radius, 6*R2,
                                                       f1, f2, f3, f4, h1, h2, t0, tf, r0, phi0, vr0, vphi0, sensitivity1, sensitivity2,
                                                       GB=True)

data_dict = {
    "t_RKF": t_RKF_1,
    "r_RKF": r_RKF_1,
    "phi_RKF": phi_RKF_1,
    "vr_RKF": vr_RKF_1,
    "vphi_RKF": vphi_RKF_1
}
file_name = "04a - 01.pkl"
save_data_to_file(data_dict, folder_name, file_name)

t_DP_1, r_DP_1, phi_DP_1, vr_DP_1, vphi_DP_1 = Dormand_Prince_system_4(he_core_radius, 6*R2,
                                                         f1, f2, f3, f4, h1, h2, t0, tf, r0, phi0, vr0, vphi0, sensitivity1, sensitivity2,
                                                         GB=True)
print(f"Orbital evolution lasted for t = {t_DP_1[-1]:.5F} days.")

data_dict = {
    "t_DP": t_DP_1,
    "r_DP": r_DP_1,
    "phi_DP": phi_DP_1,
    "vr_DP": vr_DP_1,
    "vphi_DP": vphi_DP_1
}
file_name = "04a - 02.pkl"
save_data_to_file(data_dict, folder_name, file_name)

x_RKF_1, y_RKF_1, x_DP_1, y_DP_1, x1_RKF_1, x2_RKF_1, y1_RKF_1, y2_RKF_1, x1_DP_1, x2_DP_1, y1_DP_1, y2_DP_1 = \
get_x_y_coordinates(r_1=r_RKF_1, phi_1=phi_RKF_1, vr_1=vr_RKF_1, vphi_1=vphi_RKF_1,
                    r_2=r_DP_1, phi_2=phi_DP_1, vr_2=vr_DP_1, vphi_2=vphi_DP_1,
                    m1=m1, m2=m2)

v_RKF_1, v_DP_1 = velocity(r_1=r_RKF_1, phi_1=phi_RKF_1, vr_1=vr_RKF_1, vphi_1=vphi_RKF_1,
                       r_2=r_DP_1, phi_2=phi_DP_1, vr_2=vr_DP_1, vphi_2=vphi_DP_1)

E_RKF_1, E_DP_1 = energy(r_1=r_RKF_1, phi_1=phi_RKF_1, vr_1=vr_RKF_1, vphi_1=vphi_RKF_1,
                     r_2=r_DP_1, phi_2=phi_DP_1, vr_2=vr_DP_1, vphi_2=vphi_DP_1,
                     G=G, m1=m1, m2=m2)

t_e1_1, t_e2_1, t_phi_max_RKF_1, t_phi_min_RKF_1, t_phi_max_DP_1, t_phi_min_DP_1, phi_max_DP_1, phi_min_DP_1, phi_max_RKF_1, phi_min_RKF_1, e_DP_1, e_RKF_1, \
trp_RKF_1, te_RKF_1, rp_RKF_1, e_dot_RKF_1, rp_dot_RKF_1, mean_e_RKF_1, mean_rp_RKF_1, trp_DP_1, te_DP_1, rp_DP_1, e_dot_DP_1, rp_dot_DP_1, mean_e_DP_1, mean_rp_DP_1 = \
eccentricity(t_1=t_RKF_1, r_1=r_RKF_1, phi_1=phi_RKF_1, vr_1=vr_RKF_1, vphi_1=vphi_RKF_1,
             t_2=t_DP_1, r_2=r_DP_1, phi_2=phi_DP_1, vr_2=vr_DP_1, vphi_2=vphi_DP_1,
             max_t1=t_RKF_1[-1], max_t2=t_DP_1[-1])

E_dot_DP_1, E_dot_RKF_1, E_dot_GW_DP_1, E_dot_GW_RKF_1 = dEdt(t1=t_DP_1, r1=r_DP_1, E1=E_DP_1, t2=t_RKF_1, r2=r_RKF_1, E2=E_RKF_1, m=m, Mwd=m2, MMS=m1, RMS=R1)

# 2nd run.

e0 = 0.1
dt = (e0 - e_DP_1[-1]) / mean_e_DP_1
print(f"Evaluating the orbit after t = {dt} days...")
rp = rp_DP_1[-1] + mean_rp_DP_1 * dt
r0 = ((1+e0)/(1-e0))*rp ; phi0 = 0
vr0 = 0 ; vphi0 = np.sqrt((G*M/(r0**3))*(1-e0))
alpha = (rp + r0) / 2
Timescale = 2*np.pi*np.sqrt((alpha**3)/mu)
print(f"Gravitational Timescale: {Timescale:.5f} days")

max_t = 100
t0 = t_DP_1[-1] + dt ; tf = t0 + max_t*Timescale ; h1 = 1e-3 ; h2 = 1e-3 ; sensitivity1 = 6 ; sensitivity2 = 0
print(f"Orbit starts at t = {t0} days and ends at t = {tf} days.")

t_RKF_2, r_RKF_2, phi_RKF_2, vr_RKF_2, vphi_RKF_2 = RKF_system_4(he_core_radius, 6*R2,
                                                       f1, f2, f3, f4, h1, h2, t0, tf, r0, phi0, vr0, vphi0, sensitivity1, sensitivity2,
                                                       GB=True)

data_dict = {
    "t_RKF": t_RKF_2,
    "r_RKF": r_RKF_2,
    "phi_RKF": phi_RKF_2,
    "vr_RKF": vr_RKF_2,
    "vphi_RKF": vphi_RKF_2
}
file_name = "04a - 03.pkl"
save_data_to_file(data_dict, folder_name, file_name)

t_DP_2, r_DP_2, phi_DP_2, vr_DP_2, vphi_DP_2 = Dormand_Prince_system_4(he_core_radius, 6*R2,
                                                         f1, f2, f3, f4, h1, h2, t0, tf, r0, phi0, vr0, vphi0, sensitivity1, sensitivity2,
                                                         GB=True)

data_dict = {
    "t_DP": t_DP_2,
    "r_DP": r_DP_2,
    "phi_DP": phi_DP_2,
    "vr_DP": vr_DP_2,
    "vphi_DP": vphi_DP_2
}
file_name = "04a - 04.pkl"
save_data_to_file(data_dict, folder_name, file_name)

x_RKF_2, y_RKF_2, x_DP_2, y_DP_2, x1_RKF_2, x2_RKF_2, y1_RKF_2, y2_RKF_2, x1_DP_2, x2_DP_2, y1_DP_2, y2_DP_2 = \
get_x_y_coordinates(r_1=r_RKF_2, phi_1=phi_RKF_2, vr_1=vr_RKF_2, vphi_1=vphi_RKF_2,
                    r_2=r_DP_2, phi_2=phi_DP_2, vr_2=vr_DP_2, vphi_2=vphi_DP_2,
                    m1=m1, m2=m2)

v_RKF_2, v_DP_2 = velocity(r_1=r_RKF_2, phi_1=phi_RKF_2, vr_1=vr_RKF_2, vphi_1=vphi_RKF_2,
                       r_2=r_DP_2, phi_2=phi_DP_2, vr_2=vr_DP_2, vphi_2=vphi_DP_2)

E_RKF_2, E_DP_2 = energy(r_1=r_RKF_2, phi_1=phi_RKF_2, vr_1=vr_RKF_2, vphi_1=vphi_RKF_2,
                     r_2=r_DP_2, phi_2=phi_DP_2, vr_2=vr_DP_2, vphi_2=vphi_DP_2,
                     G=G, m1=m1, m2=m2)

t_e1_2, t_e2_2, t_phi_max_RKF_2, t_phi_min_RKF_2, t_phi_max_DP_2, t_phi_min_DP_2, phi_max_DP_2, phi_min_DP_2, phi_max_RKF_2, phi_min_RKF_2, e_DP_2, e_RKF_2, \
trp_RKF_2, te_RKF_2, rp_RKF_2, e_dot_RKF_2, rp_dot_RKF_2, mean_e_RKF_2, mean_rp_RKF_2, trp_DP_2, te_DP_2, rp_DP_2, e_dot_DP_2, rp_dot_DP_2, mean_e_DP_2, mean_rp_DP_2 = \
eccentricity(t_1=t_RKF_2, r_1=r_RKF_2, phi_1=phi_RKF_2, vr_1=vr_RKF_2, vphi_1=vphi_RKF_2,
             t_2=t_DP_2, r_2=r_DP_2, phi_2=phi_DP_2, vr_2=vr_DP_2, vphi_2=vphi_DP_2,
             max_t1=t_RKF_2[-1], max_t2=t_DP_2[-1])

E_dot_DP_2, E_dot_RKF_2, E_dot_GW_DP_2, E_dot_GW_RKF_2 = dEdt(t1=t_DP_2, r1=r_DP_2, E1=E_DP_2, t2=t_RKF_2, r2=r_RKF_2, E2=E_RKF_2, m=m, Mwd=m2, MMS=m1, RMS=R1)

# 3rd run.

e0 = 0.05
dt = (e0 - e_DP_2[-1]) / mean_e_DP_2
print(f"Evaluating the orbit after t = {dt} days...")
rp = rp_DP_2[-1] + mean_rp_DP_2 * dt
r0 = ((1+e0)/(1-e0))*rp ; phi0 = 0
vr0 = 0 ; vphi0 = np.sqrt((G*M/(r0**3))*(1-e0))
alpha = (rp + r0) / 2
Timescale = 2*np.pi*np.sqrt((alpha**3)/mu)
print(f"Gravitational Timescale: {Timescale:.5f} days")

max_t = 100000
t0 = t_DP_2[-1] + dt ; tf = t0 + max_t*Timescale ; h1 = 1e-2 ; h2 = 1e-4 ; sensitivity1 = 6 ; sensitivity2 = 0.6
print(f"Orbit starts at t = {t0} days and ends at t = {tf} days.")

t_RKF_3, r_RKF_3, phi_RKF_3, vr_RKF_3, vphi_RKF_3 = RKF_system_4(he_core_radius, 6*R2,
                                                       f1, f2, f3, f4, h1, h2, t0, tf, r0, phi0, vr0, vphi0, sensitivity1, sensitivity2,
                                                       GB=True)
print(f"Orbital evolution lasted for t = {(t_RKF_3[-1] - t0):.5F} days.")
print(f"Full orbital evolution should approximately last for t = {t_RKF_3[-1]:.5F} days.")

data_dict = {
    "t_RKF": t_RKF_3,
    "r_RKF": r_RKF_3,
    "phi_RKF": phi_RKF_3,
    "vr_RKF": vr_RKF_3,
    "vphi_RKF": vphi_RKF_3
}
file_name = "04a - 05.pkl"
save_data_to_file(data_dict, folder_name, file_name)

t_DP_3, r_DP_3, phi_DP_3, vr_DP_3, vphi_DP_3 = Dormand_Prince_system_4(he_core_radius, 6*R2,
                                                         f1, f2, f3, f4, h1, h2, t0, tf, r0, phi0, vr0, vphi0, sensitivity1, sensitivity2,
                                                         GB=True)
print(f"Orbital evolution lasted for t = {(t_DP_3[-1] - t0):.5F} days.")
print(f"Full orbital evolution should approximately last for t = {t_DP_3[-1]:.5F} days.")

data_dict = {
    "t_DP": t_DP_3,
    "r_DP": r_DP_3,
    "phi_DP": phi_DP_3,
    "vr_DP": vr_DP_3,
    "vphi_DP": vphi_DP_3
}
file_name = "04a - 06.pkl"
save_data_to_file(data_dict, folder_name, file_name)

x_RKF_3, y_RKF_3, x_DP_3, y_DP_3, x1_RKF_3, x2_RKF_3, y1_RKF_3, y2_RKF_3, x1_DP_3, x2_DP_3, y1_DP_3, y2_DP_3 = \
get_x_y_coordinates(r_1=r_RKF_3, phi_1=phi_RKF_3, vr_1=vr_RKF_3, vphi_1=vphi_RKF_3,
                    r_2=r_DP_3, phi_2=phi_DP_3, vr_2=vr_DP_3, vphi_2=vphi_DP_3,
                    m1=m1, m2=m2)

v_RKF_3, v_DP_3 = velocity(r_1=r_RKF_3, phi_1=phi_RKF_3, vr_1=vr_RKF_3, vphi_1=vphi_RKF_3,
                       r_2=r_DP_3, phi_2=phi_DP_3, vr_2=vr_DP_3, vphi_2=vphi_DP_3)

E_RKF_3, E_DP_3 = energy(r_1=r_RKF_3, phi_1=phi_RKF_3, vr_1=vr_RKF_3, vphi_1=vphi_RKF_3,
                     r_2=r_DP_3, phi_2=phi_DP_3, vr_2=vr_DP_3, vphi_2=vphi_DP_3,
                     G=G, m1=m1, m2=m2)

t_e1_3, t_e2_3, t_phi_max_RKF_3, t_phi_min_RKF_3, t_phi_max_DP_3, t_phi_min_DP_3, phi_max_DP_3, phi_min_DP_3, phi_max_RKF_3, phi_min_RKF_3, e_DP_3, e_RKF_3, \
trp_RKF_3, te_RKF_3, rp_RKF_3, e_dot_RKF_3, rp_dot_RKF_3, mean_e_RKF_3, mean_rp_RKF_3, trp_DP_3, te_DP_3, rp_DP_3, e_dot_DP_3, rp_dot_DP_3, mean_e_DP_3, mean_rp_DP_3 = \
eccentricity(t_1=t_RKF_3, r_1=r_RKF_3, phi_1=phi_RKF_3, vr_1=vr_RKF_3, vphi_1=vphi_RKF_3,
             t_2=t_DP_3, r_2=r_DP_3, phi_2=phi_DP_3, vr_2=vr_DP_3, vphi_2=vphi_DP_3,
             max_t1=t_RKF_3[-1], max_t2=t_DP_3[-1])

E_dot_DP_3, E_dot_RKF_3, E_dot_GW_DP_3, E_dot_GW_RKF_3 = dEdt(t1=t_DP_3, r1=r_DP_3, E1=E_DP_3, t2=t_RKF_3, r2=r_RKF_3, E2=E_RKF_3, m=m, Mwd=m2, MMS=m1, RMS=R1)

# Combined plots.

plot_orbital_separation_e(x_RKF_1, y_RKF_1,
                          x_RKF_2, y_RKF_2,
                          x_RKF_3, y_RKF_3,
                          x_DP_1, y_DP_1,
                          x_DP_2, y_DP_2,
                          x_DP_3, y_DP_3,
)
saver.save_last_figure(fig_folder) 
plt.close()

plot_two_bodies_e(x1_RKF_1, y1_RKF_1, x2_RKF_1, y2_RKF_1,
                  x1_RKF_2, y1_RKF_2, x2_RKF_2, y2_RKF_2,
                  x1_RKF_3, y1_RKF_3, x2_RKF_3, y2_RKF_3,
                  x1_DP_1, y1_DP_1, x2_DP_1, y2_DP_1,
                  x1_DP_2, y1_DP_2, x2_DP_2, y2_DP_2,
                  x1_DP_3, y1_DP_3, x2_DP_3, y2_DP_3,
)
saver.save_last_figure(fig_folder) 
plt.close()

plot_precessions_e(te_RKF_1, te_DP_1, trp_RKF_1, trp_DP_1,
                   te_RKF_2, te_DP_2, trp_RKF_2, trp_DP_2,
                   te_RKF_3, te_DP_3, trp_RKF_3, trp_DP_3,
                   e_dot_RKF_1, e_dot_DP_1, rp_dot_RKF_1, rp_dot_DP_1,
                   e_dot_RKF_2, e_dot_DP_2, rp_dot_RKF_2, rp_dot_DP_2,
                   e_dot_RKF_3, e_dot_DP_3, rp_dot_RKF_3, rp_dot_DP_3,
)
saver.save_last_figure(fig_folder) 
plt.close()

time_plots_e(t_e1_1, t_e2_1,
             t_e1_2, t_e2_2,
             t_e1_3, t_e2_3,
             t_RKF_1, r_RKF_1, phi_RKF_1, vr_RKF_1, vphi_RKF_1, E_RKF_1, e_RKF_1,
             t_RKF_2, r_RKF_2, phi_RKF_2, vr_RKF_2, vphi_RKF_2, E_RKF_2, e_RKF_2,
             t_RKF_3, r_RKF_3, phi_RKF_3, vr_RKF_3, vphi_RKF_3, E_RKF_3, e_RKF_3,
             t_DP_1, r_DP_1, phi_DP_1, vr_DP_1, vphi_DP_1, E_DP_1, e_DP_1,
             t_DP_2, r_DP_2, phi_DP_2, vr_DP_2, vphi_DP_2, E_DP_2, e_DP_2,
             t_DP_3, r_DP_3, phi_DP_3, vr_DP_3, vphi_DP_3, E_DP_3, e_DP_3,
)
saver.save_last_figure(fig_folder) 
plt.close()

time_velocity_plots_e(t_RKF_1, r_RKF_1, phi_RKF_1, vr_RKF_1, vphi_RKF_1, E_RKF_1, e_RKF_1, v_RKF_1,
                      t_RKF_2, r_RKF_2, phi_RKF_2, vr_RKF_2, vphi_RKF_2, E_RKF_2, e_RKF_2, v_RKF_2,
                      t_RKF_3, r_RKF_3, phi_RKF_3, vr_RKF_3, vphi_RKF_3, E_RKF_3, e_RKF_3, v_RKF_3,
                      t_DP_1, r_DP_1, phi_DP_1, vr_DP_1, vphi_DP_1, E_DP_1, e_DP_1, v_DP_1,
                      t_DP_2, r_DP_2, phi_DP_2, vr_DP_2, vphi_DP_2, E_DP_2, e_DP_2, v_DP_2,
                      t_DP_3, r_DP_3, phi_DP_3, vr_DP_3, vphi_DP_3, E_DP_3, e_DP_3, v_DP_3,
)
saver.save_last_figure(fig_folder) 
plt.close()

angle_plots_e(t_phi_min_RKF_1, t_phi_max_RKF_1,
              t_phi_min_RKF_2, t_phi_max_RKF_2,
              t_phi_min_RKF_3, t_phi_max_RKF_3,
              t_phi_min_DP_1, t_phi_max_DP_1,
              t_phi_min_DP_2, t_phi_max_DP_2,
              t_phi_min_DP_3, t_phi_max_DP_3,
              phi_max_RKF_1, phi_min_RKF_1,
              phi_max_RKF_2, phi_min_RKF_2,
              phi_max_RKF_3, phi_min_RKF_3,
              phi_max_DP_1, phi_min_DP_1,
              phi_max_DP_2, phi_min_DP_2,
              phi_max_DP_3, phi_min_DP_3,
              lim1=5e-1, lim2=5e-1, lim3=5e-1, lim4=5e-1
)
saver.save_last_figure(fig_folder) 
plt.close()

plot_energy_loss_e(r_DP_1, r_RKF_1, E_dot_DP_1, E_dot_RKF_1,E_dot_GW_DP_1, E_dot_GW_RKF_1,
                   r_DP_2, r_RKF_2, E_dot_DP_2, E_dot_RKF_2,E_dot_GW_DP_2, E_dot_GW_RKF_2,
                   r_DP_3, r_RKF_3, E_dot_DP_3, E_dot_RKF_3,E_dot_GW_DP_3, E_dot_GW_RKF_3,
)
saver.save_last_figure(fig_folder) 
plt.close()

# -----------------------------------------------------------------------------------------
# Solution 02b: e_i=0.2 - M_{GB}=3.0.
# -----------------------------------------------------------------------------------------

index = 7764
filename1 = "three_solar_mass/trimmed_history.data"
filename2 = "three_solar_mass/profile160.data"

star_age, m1, R1, he_core_mass, he_core_radius, m, dmdr, rho, T, P = internal_structure(filename1=filename1,
                                                                                  filename2=filename2,
                                                                                  index=index,
                                                                                  GB=True)
plt.close()

plot_GDF(m=m, T=T, radius=R1)
plt.close()

m2 = 1 ; M = m1 + m2 ; mu = (m1*m2)/M # m1 -> Mms, m2 -> Mwd

R2 = R_WD(m2)

print(f"Giant Star Radius: {R1:.3f} [Rsun], White Dwarf Radius: {R2:.3f} [Rsun], Giant Star Surface Temperature: {T(R1):.3f} [K].")

# 1st run.

e0 = 0.2
rp = R1 - R2
r0 = ((1+e0)/(1-e0))*rp ; phi0 = 0
vr0 = 0 ; vphi0 = np.sqrt((G*M/(r0**3))*(1-e0))
alpha = (rp + r0) / 2
Timescale = 2*np.pi*np.sqrt((alpha**3)/mu)

max_t = 100
t0 = 0 ; tf = max_t*Timescale ; h1 = 1e-3 ; h2 = 1e-3 ; sensitivity1 = 9.8 ; sensitivity2 = 0
print(f"Orbit starts at t = {t0} days and ends at t = {tf} days.")

t_RKF_1, r_RKF_1, phi_RKF_1, vr_RKF_1, vphi_RKF_1 = RKF_system_4(he_core_radius, 6*R2,
                                                       f1, f2, f3, f4, h1, h2, t0, tf, r0, phi0, vr0, vphi0, sensitivity1, sensitivity2,
                                                       GB=True)

data_dict = {
    "t_RKF": t_RKF_1,
    "r_RKF": r_RKF_1,
    "phi_RKF": phi_RKF_1,
    "vr_RKF": vr_RKF_1,
    "vphi_RKF": vphi_RKF_1
}
file_name = "04a - 07.pkl"
save_data_to_file(data_dict, folder_name, file_name)

t_DP_1, r_DP_1, phi_DP_1, vr_DP_1, vphi_DP_1 = Dormand_Prince_system_4(he_core_radius, 6*R2,
                                                         f1, f2, f3, f4, h1, h2, t0, tf, r0, phi0, vr0, vphi0, sensitivity1, sensitivity2,
                                                         GB=True)
print(f"Orbital evolution lasted for t = {t_DP_1[-1]:.5F} days.")

data_dict = {
    "t_DP": t_DP_1,
    "r_DP": r_DP_1,
    "phi_DP": phi_DP_1,
    "vr_DP": vr_DP_1,
    "vphi_DP": vphi_DP_1
}
file_name = "04a - 08.pkl"
save_data_to_file(data_dict, folder_name, file_name)

x_RKF_1, y_RKF_1, x_DP_1, y_DP_1, x1_RKF_1, x2_RKF_1, y1_RKF_1, y2_RKF_1, x1_DP_1, x2_DP_1, y1_DP_1, y2_DP_1 = \
get_x_y_coordinates(r_1=r_RKF_1, phi_1=phi_RKF_1, vr_1=vr_RKF_1, vphi_1=vphi_RKF_1,
                    r_2=r_DP_1, phi_2=phi_DP_1, vr_2=vr_DP_1, vphi_2=vphi_DP_1,
                    m1=m1, m2=m2)

v_RKF_1, v_DP_1 = velocity(r_1=r_RKF_1, phi_1=phi_RKF_1, vr_1=vr_RKF_1, vphi_1=vphi_RKF_1,
                       r_2=r_DP_1, phi_2=phi_DP_1, vr_2=vr_DP_1, vphi_2=vphi_DP_1)

E_RKF_1, E_DP_1 = energy(r_1=r_RKF_1, phi_1=phi_RKF_1, vr_1=vr_RKF_1, vphi_1=vphi_RKF_1,
                     r_2=r_DP_1, phi_2=phi_DP_1, vr_2=vr_DP_1, vphi_2=vphi_DP_1,
                     G=G, m1=m1, m2=m2)

t_e1_1, t_e2_1, t_phi_max_RKF_1, t_phi_min_RKF_1, t_phi_max_DP_1, t_phi_min_DP_1, phi_max_DP_1, phi_min_DP_1, phi_max_RKF_1, phi_min_RKF_1, e_DP_1, e_RKF_1, \
trp_RKF_1, te_RKF_1, rp_RKF_1, e_dot_RKF_1, rp_dot_RKF_1, mean_e_RKF_1, mean_rp_RKF_1, trp_DP_1, te_DP_1, rp_DP_1, e_dot_DP_1, rp_dot_DP_1, mean_e_DP_1, mean_rp_DP_1 = \
eccentricity(t_1=t_RKF_1, r_1=r_RKF_1, phi_1=phi_RKF_1, vr_1=vr_RKF_1, vphi_1=vphi_RKF_1,
             t_2=t_DP_1, r_2=r_DP_1, phi_2=phi_DP_1, vr_2=vr_DP_1, vphi_2=vphi_DP_1,
             max_t1=t_RKF_1[-1], max_t2=t_DP_1[-1])

E_dot_DP_1, E_dot_RKF_1, E_dot_GW_DP_1, E_dot_GW_RKF_1 = dEdt(t1=t_DP_1, r1=r_DP_1, E1=E_DP_1, t2=t_RKF_1, r2=r_RKF_1, E2=E_RKF_1, m=m, Mwd=m2, MMS=m1, RMS=R1)

# 2nd run.

e0 = 0.1
dt = (e0 - e_DP_1[-1]) / mean_e_DP_1
print(f"Evaluating the orbit after t = {dt} days...")
rp = rp_DP_1[-1] + mean_rp_DP_1 * dt
r0 = ((1+e0)/(1-e0))*rp ; phi0 = 0
vr0 = 0 ; vphi0 = np.sqrt((G*M/(r0**3))*(1-e0))
alpha = (rp + r0) / 2
Timescale = 2*np.pi*np.sqrt((alpha**3)/mu)
print(f"Gravitational Timescale: {Timescale:.5f} days")

max_t = 100
t0 = t_DP_1[-1] + dt ; tf = t0 + max_t*Timescale ; h1 = 1e-3 ; h2 = 1e-3 ; sensitivity1 = 9.8 ; sensitivity2 = 0
print(f"Orbit starts at t = {t0} days and ends at t = {tf} days.")

t_RKF_2, r_RKF_2, phi_RKF_2, vr_RKF_2, vphi_RKF_2 = RKF_system_4(he_core_radius, 6*R2,
                                                       f1, f2, f3, f4, h1, h2, t0, tf, r0, phi0, vr0, vphi0, sensitivity1, sensitivity2,
                                                       GB=True)

data_dict = {
    "t_RKF": t_RKF_2,
    "r_RKF": r_RKF_2,
    "phi_RKF": phi_RKF_2,
    "vr_RKF": vr_RKF_2,
    "vphi_RKF": vphi_RKF_2
}
file_name = "04a - 09.pkl"
save_data_to_file(data_dict, folder_name, file_name)

t_DP_2, r_DP_2, phi_DP_2, vr_DP_2, vphi_DP_2 = Dormand_Prince_system_4(he_core_radius, 6*R2,
                                                         f1, f2, f3, f4, h1, h2, t0, tf, r0, phi0, vr0, vphi0, sensitivity1, sensitivity2,
                                                         GB=True)

data_dict = {
    "t_DP": t_DP_2,
    "r_DP": r_DP_2,
    "phi_DP": phi_DP_2,
    "vr_DP": vr_DP_2,
    "vphi_DP": vphi_DP_2
}
file_name = "04a - 10.pkl"
save_data_to_file(data_dict, folder_name, file_name)

x_RKF_2, y_RKF_2, x_DP_2, y_DP_2, x1_RKF_2, x2_RKF_2, y1_RKF_2, y2_RKF_2, x1_DP_2, x2_DP_2, y1_DP_2, y2_DP_2 = \
get_x_y_coordinates(r_1=r_RKF_2, phi_1=phi_RKF_2, vr_1=vr_RKF_2, vphi_1=vphi_RKF_2,
                    r_2=r_DP_2, phi_2=phi_DP_2, vr_2=vr_DP_2, vphi_2=vphi_DP_2,
                    m1=m1, m2=m2)

v_RKF_2, v_DP_2 = velocity(r_1=r_RKF_2, phi_1=phi_RKF_2, vr_1=vr_RKF_2, vphi_1=vphi_RKF_2,
                       r_2=r_DP_2, phi_2=phi_DP_2, vr_2=vr_DP_2, vphi_2=vphi_DP_2)

E_RKF_2, E_DP_2 = energy(r_1=r_RKF_2, phi_1=phi_RKF_2, vr_1=vr_RKF_2, vphi_1=vphi_RKF_2,
                     r_2=r_DP_2, phi_2=phi_DP_2, vr_2=vr_DP_2, vphi_2=vphi_DP_2,
                     G=G, m1=m1, m2=m2)

t_e1_2, t_e2_2, t_phi_max_RKF_2, t_phi_min_RKF_2, t_phi_max_DP_2, t_phi_min_DP_2, phi_max_DP_2, phi_min_DP_2, phi_max_RKF_2, phi_min_RKF_2, e_DP_2, e_RKF_2, \
trp_RKF_2, te_RKF_2, rp_RKF_2, e_dot_RKF_2, rp_dot_RKF_2, mean_e_RKF_2, mean_rp_RKF_2, trp_DP_2, te_DP_2, rp_DP_2, e_dot_DP_2, rp_dot_DP_2, mean_e_DP_2, mean_rp_DP_2 = \
eccentricity(t_1=t_RKF_2, r_1=r_RKF_2, phi_1=phi_RKF_2, vr_1=vr_RKF_2, vphi_1=vphi_RKF_2,
             t_2=t_DP_2, r_2=r_DP_2, phi_2=phi_DP_2, vr_2=vr_DP_2, vphi_2=vphi_DP_2,
             max_t1=t_RKF_2[-1], max_t2=t_DP_2[-1])

E_dot_DP_2, E_dot_RKF_2, E_dot_GW_DP_2, E_dot_GW_RKF_2 = dEdt(t1=t_DP_2, r1=r_DP_2, E1=E_DP_2, t2=t_RKF_2, r2=r_RKF_2, E2=E_RKF_2, m=m, Mwd=m2, MMS=m1, RMS=R1)

# 3rd run.

e0 = 0.05
dt = (e0 - e_DP_2[-1]) / mean_e_DP_2
print(f"Evaluating the orbit after t = {dt} days...")
rp = rp_DP_2[-1] + mean_rp_DP_2 * dt
r0 = ((1+e0)/(1-e0))*rp ; phi0 = 0
vr0 = 0 ; vphi0 = np.sqrt((G*M/(r0**3))*(1-e0))
alpha = (rp + r0) / 2
Timescale = 2*np.pi*np.sqrt((alpha**3)/mu)
print(f"Gravitational Timescale: {Timescale:.5f} days")

max_t = 100000
t0 = t_DP_2[-1] + dt ; tf = t0 + max_t*Timescale ; h1 = 1e-2 ; h2 = 1e-4 ; sensitivity1 = 9.8 ; sensitivity2 = 0.6
print(f"Orbit starts at t = {t0} days and ends at t = {tf} days.")

t_RKF_3, r_RKF_3, phi_RKF_3, vr_RKF_3, vphi_RKF_3 = RKF_system_4(he_core_radius, 6*R2,
                                                       f1, f2, f3, f4, h1, h2, t0, tf, r0, phi0, vr0, vphi0, sensitivity1, sensitivity2,
                                                       GB=True)
print(f"Orbital evolution lasted for t = {(t_RKF_3[-1] - t0):.5F} days.")
print(f"Full orbital evolution should approximately last for t = {t_RKF_3[-1]:.5F} days.")

data_dict = {
    "t_RKF": t_RKF_3,
    "r_RKF": r_RKF_3,
    "phi_RKF": phi_RKF_3,
    "vr_RKF": vr_RKF_3,
    "vphi_RKF": vphi_RKF_3
}
file_name = "04a - 11.pkl"
save_data_to_file(data_dict, folder_name, file_name)

t_DP_3, r_DP_3, phi_DP_3, vr_DP_3, vphi_DP_3 = Dormand_Prince_system_4(he_core_radius, 6*R2,
                                                         f1, f2, f3, f4, h1, h2, t0, tf, r0, phi0, vr0, vphi0, sensitivity1, sensitivity2,
                                                         GB=True)
print(f"Orbital evolution lasted for t = {(t_DP_3[-1] - t0):.5F} days.")
print(f"Full orbital evolution should approximately last for t = {t_DP_3[-1]:.5F} days.")

data_dict = {
    "t_DP": t_DP_3,
    "r_DP": r_DP_3,
    "phi_DP": phi_DP_3,
    "vr_DP": vr_DP_3,
    "vphi_DP": vphi_DP_3
}
file_name = "04a - 12.pkl"
save_data_to_file(data_dict, folder_name, file_name)

x_RKF_3, y_RKF_3, x_DP_3, y_DP_3, x1_RKF_3, x2_RKF_3, y1_RKF_3, y2_RKF_3, x1_DP_3, x2_DP_3, y1_DP_3, y2_DP_3 = \
get_x_y_coordinates(r_1=r_RKF_3, phi_1=phi_RKF_3, vr_1=vr_RKF_3, vphi_1=vphi_RKF_3,
                    r_2=r_DP_3, phi_2=phi_DP_3, vr_2=vr_DP_3, vphi_2=vphi_DP_3,
                    m1=m1, m2=m2)

v_RKF_3, v_DP_3 = velocity(r_1=r_RKF_3, phi_1=phi_RKF_3, vr_1=vr_RKF_3, vphi_1=vphi_RKF_3,
                       r_2=r_DP_3, phi_2=phi_DP_3, vr_2=vr_DP_3, vphi_2=vphi_DP_3)

E_RKF_3, E_DP_3 = energy(r_1=r_RKF_3, phi_1=phi_RKF_3, vr_1=vr_RKF_3, vphi_1=vphi_RKF_3,
                     r_2=r_DP_3, phi_2=phi_DP_3, vr_2=vr_DP_3, vphi_2=vphi_DP_3,
                     G=G, m1=m1, m2=m2)

t_e1_3, t_e2_3, t_phi_max_RKF_3, t_phi_min_RKF_3, t_phi_max_DP_3, t_phi_min_DP_3, phi_max_DP_3, phi_min_DP_3, phi_max_RKF_3, phi_min_RKF_3, e_DP_3, e_RKF_3, \
trp_RKF_3, te_RKF_3, rp_RKF_3, e_dot_RKF_3, rp_dot_RKF_3, mean_e_RKF_3, mean_rp_RKF_3, trp_DP_3, te_DP_3, rp_DP_3, e_dot_DP_3, rp_dot_DP_3, mean_e_DP_3, mean_rp_DP_3 = \
eccentricity(t_1=t_RKF_3, r_1=r_RKF_3, phi_1=phi_RKF_3, vr_1=vr_RKF_3, vphi_1=vphi_RKF_3,
             t_2=t_DP_3, r_2=r_DP_3, phi_2=phi_DP_3, vr_2=vr_DP_3, vphi_2=vphi_DP_3,
             max_t1=t_RKF_3[-1], max_t2=t_DP_3[-1])

E_dot_DP_3, E_dot_RKF_3, E_dot_GW_DP_3, E_dot_GW_RKF_3 = dEdt(t1=t_DP_3, r1=r_DP_3, E1=E_DP_3, t2=t_RKF_3, r2=r_RKF_3, E2=E_RKF_3, m=m, Mwd=m2, MMS=m1, RMS=R1)

# Combined plots.

plot_orbital_separation_e(x_RKF_1, y_RKF_1,
                          x_RKF_2, y_RKF_2,
                          x_RKF_3, y_RKF_3,
                          x_DP_1, y_DP_1,
                          x_DP_2, y_DP_2,
                          x_DP_3, y_DP_3,
)
saver.save_last_figure(fig_folder) 
plt.close()

plot_two_bodies_e(x1_RKF_1, y1_RKF_1, x2_RKF_1, y2_RKF_1,
                  x1_RKF_2, y1_RKF_2, x2_RKF_2, y2_RKF_2,
                  x1_RKF_3, y1_RKF_3, x2_RKF_3, y2_RKF_3,
                  x1_DP_1, y1_DP_1, x2_DP_1, y2_DP_1,
                  x1_DP_2, y1_DP_2, x2_DP_2, y2_DP_2,
                  x1_DP_3, y1_DP_3, x2_DP_3, y2_DP_3,
)
saver.save_last_figure(fig_folder) 
plt.close()

plot_precessions_e(te_RKF_1, te_DP_1, trp_RKF_1, trp_DP_1,
                   te_RKF_2, te_DP_2, trp_RKF_2, trp_DP_2,
                   te_RKF_3, te_DP_3, trp_RKF_3, trp_DP_3,
                   e_dot_RKF_1, e_dot_DP_1, rp_dot_RKF_1, rp_dot_DP_1,
                   e_dot_RKF_2, e_dot_DP_2, rp_dot_RKF_2, rp_dot_DP_2,
                   e_dot_RKF_3, e_dot_DP_3, rp_dot_RKF_3, rp_dot_DP_3,
)
saver.save_last_figure(fig_folder) 
plt.close()

time_plots_e(t_e1_1, t_e2_1,
             t_e1_2, t_e2_2,
             t_e1_3, t_e2_3,
             t_RKF_1, r_RKF_1, phi_RKF_1, vr_RKF_1, vphi_RKF_1, E_RKF_1, e_RKF_1,
             t_RKF_2, r_RKF_2, phi_RKF_2, vr_RKF_2, vphi_RKF_2, E_RKF_2, e_RKF_2,
             t_RKF_3, r_RKF_3, phi_RKF_3, vr_RKF_3, vphi_RKF_3, E_RKF_3, e_RKF_3,
             t_DP_1, r_DP_1, phi_DP_1, vr_DP_1, vphi_DP_1, E_DP_1, e_DP_1,
             t_DP_2, r_DP_2, phi_DP_2, vr_DP_2, vphi_DP_2, E_DP_2, e_DP_2,
             t_DP_3, r_DP_3, phi_DP_3, vr_DP_3, vphi_DP_3, E_DP_3, e_DP_3,
)
saver.save_last_figure(fig_folder) 
plt.close()

time_velocity_plots_e(t_RKF_1, r_RKF_1, phi_RKF_1, vr_RKF_1, vphi_RKF_1, E_RKF_1, e_RKF_1, v_RKF_1,
                      t_RKF_2, r_RKF_2, phi_RKF_2, vr_RKF_2, vphi_RKF_2, E_RKF_2, e_RKF_2, v_RKF_2,
                      t_RKF_3, r_RKF_3, phi_RKF_3, vr_RKF_3, vphi_RKF_3, E_RKF_3, e_RKF_3, v_RKF_3,
                      t_DP_1, r_DP_1, phi_DP_1, vr_DP_1, vphi_DP_1, E_DP_1, e_DP_1, v_DP_1,
                      t_DP_2, r_DP_2, phi_DP_2, vr_DP_2, vphi_DP_2, E_DP_2, e_DP_2, v_DP_2,
                      t_DP_3, r_DP_3, phi_DP_3, vr_DP_3, vphi_DP_3, E_DP_3, e_DP_3, v_DP_3,
)
saver.save_last_figure(fig_folder) 
plt.close()

angle_plots_e(t_phi_min_RKF_1, t_phi_max_RKF_1,
              t_phi_min_RKF_2, t_phi_max_RKF_2,
              t_phi_min_RKF_3, t_phi_max_RKF_3,
              t_phi_min_DP_1, t_phi_max_DP_1,
              t_phi_min_DP_2, t_phi_max_DP_2,
              t_phi_min_DP_3, t_phi_max_DP_3,
              phi_max_RKF_1, phi_min_RKF_1,
              phi_max_RKF_2, phi_min_RKF_2,
              phi_max_RKF_3, phi_min_RKF_3,
              phi_max_DP_1, phi_min_DP_1,
              phi_max_DP_2, phi_min_DP_2,
              phi_max_DP_3, phi_min_DP_3,
              lim1=5e-1, lim2=5e-1, lim3=5e-1, lim4=5e-1
)
saver.save_last_figure(fig_folder) 
plt.close()

plot_energy_loss_e(r_DP_1, r_RKF_1, E_dot_DP_1, E_dot_RKF_1,E_dot_GW_DP_1, E_dot_GW_RKF_1,
                   r_DP_2, r_RKF_2, E_dot_DP_2, E_dot_RKF_2,E_dot_GW_DP_2, E_dot_GW_RKF_2,
                   r_DP_3, r_RKF_3, E_dot_DP_3, E_dot_RKF_3,E_dot_GW_DP_3, E_dot_GW_RKF_3,
)
saver.save_last_figure(fig_folder) 
plt.close()


# -----------------------------------------------------------------------------------------
# Solution 03b: e_i=0.2 - M_{GB}=5.0.
# -----------------------------------------------------------------------------------------

index = 3565
filename1 = "five_solar_mass/trimmed_history.data"
filename2 = "five_solar_mass/profile75.data"

star_age, m1, R1, he_core_mass, he_core_radius, m, dmdr, rho, T, P = internal_structure(filename1=filename1,
                                                                                  filename2=filename2,
                                                                                  index=index,
                                                                                  GB=True)
plt.close()

plot_GDF(m=m, T=T, radius=R1)
plt.close()

m2 = 1 ; M = m1 + m2 ; mu = (m1*m2)/M # m1 -> Mms, m2 -> Mwd

R2 = R_WD(m2)

print(f"Giant Star Radius: {R1:.3f} [Rsun], White Dwarf Radius: {R2:.3f} [Rsun], Giant Star Surface Temperature: {T(R1):.3f} [K].")

# 1st run.

e0 = 0.2
rp = R1 - R2
r0 = ((1+e0)/(1-e0))*rp ; phi0 = 0
vr0 = 0 ; vphi0 = np.sqrt((G*M/(r0**3))*(1-e0))
alpha = (rp + r0) / 2
Timescale = 2*np.pi*np.sqrt((alpha**3)/mu)

max_t = 100
t0 = 0 ; tf = max_t*Timescale ; h1 = 1e-3 ; h2 = 1e-3 ; sensitivity1 = 38 ; sensitivity2 = 0
print(f"Orbit starts at t = {t0} days and ends at t = {tf} days.")

t_RKF_1, r_RKF_1, phi_RKF_1, vr_RKF_1, vphi_RKF_1 = RKF_system_4(he_core_radius, 6*R2,
                                                       f1, f2, f3, f4, h1, h2, t0, tf, r0, phi0, vr0, vphi0, sensitivity1, sensitivity2,
                                                       GB=True)

data_dict = {
    "t_RKF": t_RKF_1,
    "r_RKF": r_RKF_1,
    "phi_RKF": phi_RKF_1,
    "vr_RKF": vr_RKF_1,
    "vphi_RKF": vphi_RKF_1
}
file_name = "04a - 13.pkl"
save_data_to_file(data_dict, folder_name, file_name)

t_DP_1, r_DP_1, phi_DP_1, vr_DP_1, vphi_DP_1 = Dormand_Prince_system_4(he_core_radius, 6*R2,
                                                         f1, f2, f3, f4, h1, h2, t0, tf, r0, phi0, vr0, vphi0, sensitivity1, sensitivity2,
                                                         GB=True)
print(f"Orbital evolution lasted for t = {t_DP_1[-1]:.5F} days.")

data_dict = {
    "t_DP": t_DP_1,
    "r_DP": r_DP_1,
    "phi_DP": phi_DP_1,
    "vr_DP": vr_DP_1,
    "vphi_DP": vphi_DP_1
}
file_name = "04a - 14.pkl"
save_data_to_file(data_dict, folder_name, file_name)

x_RKF_1, y_RKF_1, x_DP_1, y_DP_1, x1_RKF_1, x2_RKF_1, y1_RKF_1, y2_RKF_1, x1_DP_1, x2_DP_1, y1_DP_1, y2_DP_1 = \
get_x_y_coordinates(r_1=r_RKF_1, phi_1=phi_RKF_1, vr_1=vr_RKF_1, vphi_1=vphi_RKF_1,
                    r_2=r_DP_1, phi_2=phi_DP_1, vr_2=vr_DP_1, vphi_2=vphi_DP_1,
                    m1=m1, m2=m2)

v_RKF_1, v_DP_1 = velocity(r_1=r_RKF_1, phi_1=phi_RKF_1, vr_1=vr_RKF_1, vphi_1=vphi_RKF_1,
                       r_2=r_DP_1, phi_2=phi_DP_1, vr_2=vr_DP_1, vphi_2=vphi_DP_1)

E_RKF_1, E_DP_1 = energy(r_1=r_RKF_1, phi_1=phi_RKF_1, vr_1=vr_RKF_1, vphi_1=vphi_RKF_1,
                     r_2=r_DP_1, phi_2=phi_DP_1, vr_2=vr_DP_1, vphi_2=vphi_DP_1,
                     G=G, m1=m1, m2=m2)

t_e1_1, t_e2_1, t_phi_max_RKF_1, t_phi_min_RKF_1, t_phi_max_DP_1, t_phi_min_DP_1, phi_max_DP_1, phi_min_DP_1, phi_max_RKF_1, phi_min_RKF_1, e_DP_1, e_RKF_1, \
trp_RKF_1, te_RKF_1, rp_RKF_1, e_dot_RKF_1, rp_dot_RKF_1, mean_e_RKF_1, mean_rp_RKF_1, trp_DP_1, te_DP_1, rp_DP_1, e_dot_DP_1, rp_dot_DP_1, mean_e_DP_1, mean_rp_DP_1 = \
eccentricity(t_1=t_RKF_1, r_1=r_RKF_1, phi_1=phi_RKF_1, vr_1=vr_RKF_1, vphi_1=vphi_RKF_1,
             t_2=t_DP_1, r_2=r_DP_1, phi_2=phi_DP_1, vr_2=vr_DP_1, vphi_2=vphi_DP_1,
             max_t1=t_RKF_1[-1], max_t2=t_DP_1[-1])

E_dot_DP_1, E_dot_RKF_1, E_dot_GW_DP_1, E_dot_GW_RKF_1 = dEdt(t1=t_DP_1, r1=r_DP_1, E1=E_DP_1, t2=t_RKF_1, r2=r_RKF_1, E2=E_RKF_1, m=m, Mwd=m2, MMS=m1, RMS=R1)

# 2nd run.

e0 = 0.1
dt = (e0 - e_DP_1[-1]) / mean_e_DP_1
print(f"Evaluating the orbit after t = {dt} days...")
rp = rp_DP_1[-1] + mean_rp_DP_1 * dt
r0 = ((1+e0)/(1-e0))*rp ; phi0 = 0
vr0 = 0 ; vphi0 = np.sqrt((G*M/(r0**3))*(1-e0))
alpha = (rp + r0) / 2
Timescale = 2*np.pi*np.sqrt((alpha**3)/mu)
print(f"Gravitational Timescale: {Timescale:.5f} days")

max_t = 100
t0 = t_DP_1[-1] + dt ; tf = t0 + max_t*Timescale ; h1 = 1e-3 ; h2 = 1e-3 ; sensitivity1 = 38 ; sensitivity2 = 0
print(f"Orbit starts at t = {t0} days and ends at t = {tf} days.")

t_RKF_2, r_RKF_2, phi_RKF_2, vr_RKF_2, vphi_RKF_2 = RKF_system_4(he_core_radius, 6*R2,
                                                       f1, f2, f3, f4, h1, h2, t0, tf, r0, phi0, vr0, vphi0, sensitivity1, sensitivity2,
                                                       GB=True)

data_dict = {
    "t_RKF": t_RKF_2,
    "r_RKF": r_RKF_2,
    "phi_RKF": phi_RKF_2,
    "vr_RKF": vr_RKF_2,
    "vphi_RKF": vphi_RKF_2
}
file_name = "04a - 15.pkl"
save_data_to_file(data_dict, folder_name, file_name)

t_DP_2, r_DP_2, phi_DP_2, vr_DP_2, vphi_DP_2 = Dormand_Prince_system_4(he_core_radius, 6*R2,
                                                         f1, f2, f3, f4, h1, h2, t0, tf, r0, phi0, vr0, vphi0, sensitivity1, sensitivity2,
                                                         GB=True)

data_dict = {
    "t_DP": t_DP_2,
    "r_DP": r_DP_2,
    "phi_DP": phi_DP_2,
    "vr_DP": vr_DP_2,
    "vphi_DP": vphi_DP_2
}
file_name = "04a - 16.pkl"
save_data_to_file(data_dict, folder_name, file_name)

x_RKF_2, y_RKF_2, x_DP_2, y_DP_2, x1_RKF_2, x2_RKF_2, y1_RKF_2, y2_RKF_2, x1_DP_2, x2_DP_2, y1_DP_2, y2_DP_2 = \
get_x_y_coordinates(r_1=r_RKF_2, phi_1=phi_RKF_2, vr_1=vr_RKF_2, vphi_1=vphi_RKF_2,
                    r_2=r_DP_2, phi_2=phi_DP_2, vr_2=vr_DP_2, vphi_2=vphi_DP_2,
                    m1=m1, m2=m2)

v_RKF_2, v_DP_2 = velocity(r_1=r_RKF_2, phi_1=phi_RKF_2, vr_1=vr_RKF_2, vphi_1=vphi_RKF_2,
                       r_2=r_DP_2, phi_2=phi_DP_2, vr_2=vr_DP_2, vphi_2=vphi_DP_2)

E_RKF_2, E_DP_2 = energy(r_1=r_RKF_2, phi_1=phi_RKF_2, vr_1=vr_RKF_2, vphi_1=vphi_RKF_2,
                     r_2=r_DP_2, phi_2=phi_DP_2, vr_2=vr_DP_2, vphi_2=vphi_DP_2,
                     G=G, m1=m1, m2=m2)

t_e1_2, t_e2_2, t_phi_max_RKF_2, t_phi_min_RKF_2, t_phi_max_DP_2, t_phi_min_DP_2, phi_max_DP_2, phi_min_DP_2, phi_max_RKF_2, phi_min_RKF_2, e_DP_2, e_RKF_2, \
trp_RKF_2, te_RKF_2, rp_RKF_2, e_dot_RKF_2, rp_dot_RKF_2, mean_e_RKF_2, mean_rp_RKF_2, trp_DP_2, te_DP_2, rp_DP_2, e_dot_DP_2, rp_dot_DP_2, mean_e_DP_2, mean_rp_DP_2 = \
eccentricity(t_1=t_RKF_2, r_1=r_RKF_2, phi_1=phi_RKF_2, vr_1=vr_RKF_2, vphi_1=vphi_RKF_2,
             t_2=t_DP_2, r_2=r_DP_2, phi_2=phi_DP_2, vr_2=vr_DP_2, vphi_2=vphi_DP_2,
             max_t1=t_RKF_2[-1], max_t2=t_DP_2[-1])

E_dot_DP_2, E_dot_RKF_2, E_dot_GW_DP_2, E_dot_GW_RKF_2 = dEdt(t1=t_DP_2, r1=r_DP_2, E1=E_DP_2, t2=t_RKF_2, r2=r_RKF_2, E2=E_RKF_2, m=m, Mwd=m2, MMS=m1, RMS=R1)

# 3rd run.

e0 = 0.05
dt = (e0 - e_DP_2[-1]) / mean_e_DP_2
print(f"Evaluating the orbit after t = {dt} days...")
rp = rp_DP_2[-1] + mean_rp_DP_2 * dt
r0 = ((1+e0)/(1-e0))*rp ; phi0 = 0
vr0 = 0 ; vphi0 = np.sqrt((G*M/(r0**3))*(1-e0))
alpha = (rp + r0) / 2
Timescale = 2*np.pi*np.sqrt((alpha**3)/mu)
print(f"Gravitational Timescale: {Timescale:.5f} days")

max_t = 100000
t0 = t_DP_2[-1] + dt ; tf = t0 + max_t*Timescale ; h1 = 1e-2 ; h2 = 1e-4 ; sensitivity1 = 38 ; sensitivity2 = 0.6
print(f"Orbit starts at t = {t0} days and ends at t = {tf} days.")

t_RKF_3, r_RKF_3, phi_RKF_3, vr_RKF_3, vphi_RKF_3 = RKF_system_4(he_core_radius, 6*R2,
                                                       f1, f2, f3, f4, h1, h2, t0, tf, r0, phi0, vr0, vphi0, sensitivity1, sensitivity2,
                                                       GB=True)
print(f"Orbital evolution lasted for t = {(t_RKF_3[-1] - t0):.5F} days.")
print(f"Full orbital evolution should approximately last for t = {t_RKF_3[-1]:.5F} days.")

data_dict = {
    "t_RKF": t_RKF_3,
    "r_RKF": r_RKF_3,
    "phi_RKF": phi_RKF_3,
    "vr_RKF": vr_RKF_3,
    "vphi_RKF": vphi_RKF_3
}
file_name = "04a - 17.pkl"
save_data_to_file(data_dict, folder_name, file_name)

t_DP_3, r_DP_3, phi_DP_3, vr_DP_3, vphi_DP_3 = Dormand_Prince_system_4(he_core_radius, 6*R2,
                                                         f1, f2, f3, f4, h1, h2, t0, tf, r0, phi0, vr0, vphi0, sensitivity1, sensitivity2,
                                                         GB=True)
print(f"Orbital evolution lasted for t = {(t_DP_3[-1] - t0):.5F} days.")
print(f"Full orbital evolution should approximately last for t = {t_DP_3[-1]:.5F} days.")

data_dict = {
    "t_DP": t_DP_3,
    "r_DP": r_DP_3,
    "phi_DP": phi_DP_3,
    "vr_DP": vr_DP_3,
    "vphi_DP": vphi_DP_3
}
file_name = "04a - 18.pkl"
save_data_to_file(data_dict, folder_name, file_name)

x_RKF_3, y_RKF_3, x_DP_3, y_DP_3, x1_RKF_3, x2_RKF_3, y1_RKF_3, y2_RKF_3, x1_DP_3, x2_DP_3, y1_DP_3, y2_DP_3 = \
get_x_y_coordinates(r_1=r_RKF_3, phi_1=phi_RKF_3, vr_1=vr_RKF_3, vphi_1=vphi_RKF_3,
                    r_2=r_DP_3, phi_2=phi_DP_3, vr_2=vr_DP_3, vphi_2=vphi_DP_3,
                    m1=m1, m2=m2)

v_RKF_3, v_DP_3 = velocity(r_1=r_RKF_3, phi_1=phi_RKF_3, vr_1=vr_RKF_3, vphi_1=vphi_RKF_3,
                       r_2=r_DP_3, phi_2=phi_DP_3, vr_2=vr_DP_3, vphi_2=vphi_DP_3)

E_RKF_3, E_DP_3 = energy(r_1=r_RKF_3, phi_1=phi_RKF_3, vr_1=vr_RKF_3, vphi_1=vphi_RKF_3,
                     r_2=r_DP_3, phi_2=phi_DP_3, vr_2=vr_DP_3, vphi_2=vphi_DP_3,
                     G=G, m1=m1, m2=m2)

t_e1_3, t_e2_3, t_phi_max_RKF_3, t_phi_min_RKF_3, t_phi_max_DP_3, t_phi_min_DP_3, phi_max_DP_3, phi_min_DP_3, phi_max_RKF_3, phi_min_RKF_3, e_DP_3, e_RKF_3, \
trp_RKF_3, te_RKF_3, rp_RKF_3, e_dot_RKF_3, rp_dot_RKF_3, mean_e_RKF_3, mean_rp_RKF_3, trp_DP_3, te_DP_3, rp_DP_3, e_dot_DP_3, rp_dot_DP_3, mean_e_DP_3, mean_rp_DP_3 = \
eccentricity(t_1=t_RKF_3, r_1=r_RKF_3, phi_1=phi_RKF_3, vr_1=vr_RKF_3, vphi_1=vphi_RKF_3,
             t_2=t_DP_3, r_2=r_DP_3, phi_2=phi_DP_3, vr_2=vr_DP_3, vphi_2=vphi_DP_3,
             max_t1=t_RKF_3[-1], max_t2=t_DP_3[-1])

E_dot_DP_3, E_dot_RKF_3, E_dot_GW_DP_3, E_dot_GW_RKF_3 = dEdt(t1=t_DP_3, r1=r_DP_3, E1=E_DP_3, t2=t_RKF_3, r2=r_RKF_3, E2=E_RKF_3, m=m, Mwd=m2, MMS=m1, RMS=R1)

# Combined plots.

plot_orbital_separation_e(x_RKF_1, y_RKF_1,
                          x_RKF_2, y_RKF_2,
                          x_RKF_3, y_RKF_3,
                          x_DP_1, y_DP_1,
                          x_DP_2, y_DP_2,
                          x_DP_3, y_DP_3,
)
saver.save_last_figure(fig_folder) 
plt.close()

plot_two_bodies_e(x1_RKF_1, y1_RKF_1, x2_RKF_1, y2_RKF_1,
                  x1_RKF_2, y1_RKF_2, x2_RKF_2, y2_RKF_2,
                  x1_RKF_3, y1_RKF_3, x2_RKF_3, y2_RKF_3,
                  x1_DP_1, y1_DP_1, x2_DP_1, y2_DP_1,
                  x1_DP_2, y1_DP_2, x2_DP_2, y2_DP_2,
                  x1_DP_3, y1_DP_3, x2_DP_3, y2_DP_3,
)
saver.save_last_figure(fig_folder) 
plt.close()

plot_precessions_e(te_RKF_1, te_DP_1, trp_RKF_1, trp_DP_1,
                   te_RKF_2, te_DP_2, trp_RKF_2, trp_DP_2,
                   te_RKF_3, te_DP_3, trp_RKF_3, trp_DP_3,
                   e_dot_RKF_1, e_dot_DP_1, rp_dot_RKF_1, rp_dot_DP_1,
                   e_dot_RKF_2, e_dot_DP_2, rp_dot_RKF_2, rp_dot_DP_2,
                   e_dot_RKF_3, e_dot_DP_3, rp_dot_RKF_3, rp_dot_DP_3,
)
saver.save_last_figure(fig_folder) 
plt.close()

time_plots_e(t_e1_1, t_e2_1,
             t_e1_2, t_e2_2,
             t_e1_3, t_e2_3,
             t_RKF_1, r_RKF_1, phi_RKF_1, vr_RKF_1, vphi_RKF_1, E_RKF_1, e_RKF_1,
             t_RKF_2, r_RKF_2, phi_RKF_2, vr_RKF_2, vphi_RKF_2, E_RKF_2, e_RKF_2,
             t_RKF_3, r_RKF_3, phi_RKF_3, vr_RKF_3, vphi_RKF_3, E_RKF_3, e_RKF_3,
             t_DP_1, r_DP_1, phi_DP_1, vr_DP_1, vphi_DP_1, E_DP_1, e_DP_1,
             t_DP_2, r_DP_2, phi_DP_2, vr_DP_2, vphi_DP_2, E_DP_2, e_DP_2,
             t_DP_3, r_DP_3, phi_DP_3, vr_DP_3, vphi_DP_3, E_DP_3, e_DP_3,
)
saver.save_last_figure(fig_folder) 
plt.close()

time_velocity_plots_e(t_RKF_1, r_RKF_1, phi_RKF_1, vr_RKF_1, vphi_RKF_1, E_RKF_1, e_RKF_1, v_RKF_1,
                      t_RKF_2, r_RKF_2, phi_RKF_2, vr_RKF_2, vphi_RKF_2, E_RKF_2, e_RKF_2, v_RKF_2,
                      t_RKF_3, r_RKF_3, phi_RKF_3, vr_RKF_3, vphi_RKF_3, E_RKF_3, e_RKF_3, v_RKF_3,
                      t_DP_1, r_DP_1, phi_DP_1, vr_DP_1, vphi_DP_1, E_DP_1, e_DP_1, v_DP_1,
                      t_DP_2, r_DP_2, phi_DP_2, vr_DP_2, vphi_DP_2, E_DP_2, e_DP_2, v_DP_2,
                      t_DP_3, r_DP_3, phi_DP_3, vr_DP_3, vphi_DP_3, E_DP_3, e_DP_3, v_DP_3,
)
saver.save_last_figure(fig_folder) 
plt.close()

angle_plots_e(t_phi_min_RKF_1, t_phi_max_RKF_1,
              t_phi_min_RKF_2, t_phi_max_RKF_2,
              t_phi_min_RKF_3, t_phi_max_RKF_3,
              t_phi_min_DP_1, t_phi_max_DP_1,
              t_phi_min_DP_2, t_phi_max_DP_2,
              t_phi_min_DP_3, t_phi_max_DP_3,
              phi_max_RKF_1, phi_min_RKF_1,
              phi_max_RKF_2, phi_min_RKF_2,
              phi_max_RKF_3, phi_min_RKF_3,
              phi_max_DP_1, phi_min_DP_1,
              phi_max_DP_2, phi_min_DP_2,
              phi_max_DP_3, phi_min_DP_3,
              lim1=5e-1, lim2=5e-1, lim3=5e-1, lim4=5e-1
)
saver.save_last_figure(fig_folder) 
plt.close()

plot_energy_loss_e(r_DP_1, r_RKF_1, E_dot_DP_1, E_dot_RKF_1,E_dot_GW_DP_1, E_dot_GW_RKF_1,
                   r_DP_2, r_RKF_2, E_dot_DP_2, E_dot_RKF_2,E_dot_GW_DP_2, E_dot_GW_RKF_2,
                   r_DP_3, r_RKF_3, E_dot_DP_3, E_dot_RKF_3,E_dot_GW_DP_3, E_dot_GW_RKF_3,
)
saver.save_last_figure(fig_folder) 
plt.close()

# -----------------------------------------------------------------------------------------
# Solution 04b: e_i=0.2 - M_{GB}=10.0.
# -----------------------------------------------------------------------------------------

# index = 1395
# filename1 = "ten_solar_mass/trimmed_history.data"
# filename2 = "ten_solar_mass/profile61.data"

# star_age, m1, R1, he_core_mass, he_core_radius, m, dmdr, rho, T, P = internal_structure(filename1=filename1,
#                                                                                  filename2=filename2,
#                                                                                  index=index,
#                                                                                   GB=True)
# plt.close()

# plot_GDF(m=m, T=T, radius=R1)
# plt.close()

# m2 = 1 ; M = m1 + m2 ; mu = (m1*m2)/M # m1 -> Mms, m2 -> Mwd

# R2 = R_WD(m2)

# print(f"Giant Star Radius: {R1:.3f} [Rsun], White Dwarf Radius: {R2:.3f} [Rsun], Giant Star Surface Temperature: {T(R1):.3f} [K].")

# 1st run.

# e0 = 0.2
# rp = R1 - R2
# r0 = ((1+e0)/(1-e0))*rp ; phi0 = 0
# vr0 = 0 ; vphi0 = np.sqrt((G*M/(r0**3))*(1-e0))
# alpha = (rp + r0) / 2
# Timescale = 2*np.pi*np.sqrt((alpha**3)/mu)

# max_t = 100
# t0 = 0 ; tf = max_t*Timescale ; h1 = 1e-3 ; h2 = 1e-3 ; sensitivity1 = 2.4 ; sensitivity2 = 0
# print(f"Orbit starts at t = {t0} days and ends at t = {tf} days.")

# t_RKF_1, r_RKF_1, phi_RKF_1, vr_RKF_1, vphi_RKF_1 = RKF_system_4(he_core_radius, 6*R2,
#                                                        f1, f2, f3, f4, h1, h2, t0, tf, r0, phi0, vr0, vphi0, sensitivity1, sensitivity2,
#                                                        GB=True)

# data_dict = {
#     "t_RKF": t_RKF_1,
#     "r_RKF": r_RKF_1,
#     "phi_RKF": phi_RKF_1,
#     "vr_RKF": vr_RKF_1,
#     "vphi_RKF": vphi_RKF_1
# }
# file_name = "04a - 19.pkl"
# save_data_to_file(data_dict, folder_name, file_name)

# t_DP_1, r_DP_1, phi_DP_1, vr_DP_1, vphi_DP_1 = Dormand_Prince_system_4(he_core_radius, 6*R2,
#                                                          f1, f2, f3, f4, h1, h2, t0, tf, r0, phi0, vr0, vphi0, sensitivity1, sensitivity2,
#                                                          GB=True)
# print(f"Orbital evolution lasted for t = {t_DP_1[-1]:.5F} days.")

# data_dict = {
#     "t_DP": t_DP_1,
#     "r_DP": r_DP_1,
#     "phi_DP": phi_DP_1,
#     "vr_DP": vr_DP_1,
#     "vphi_DP": vphi_DP_1
# }
# file_name = "04a - 20.pkl"
# save_data_to_file(data_dict, folder_name, file_name)

# x_RKF_1, y_RKF_1, x_DP_1, y_DP_1, x1_RKF_1, x2_RKF_1, y1_RKF_1, y2_RKF_1, x1_DP_1, x2_DP_1, y1_DP_1, y2_DP_1 = \
# get_x_y_coordinates(r_1=r_RKF_1, phi_1=phi_RKF_1, vr_1=vr_RKF_1, vphi_1=vphi_RKF_1,
#                     r_2=r_DP_1, phi_2=phi_DP_1, vr_2=vr_DP_1, vphi_2=vphi_DP_1,
#                     m1=m1, m2=m2)

# v_RKF_1, v_DP_1 = velocity(r_1=r_RKF_1, phi_1=phi_RKF_1, vr_1=vr_RKF_1, vphi_1=vphi_RKF_1,
#                        r_2=r_DP_1, phi_2=phi_DP_1, vr_2=vr_DP_1, vphi_2=vphi_DP_1)

# E_RKF_1, E_DP_1 = energy(r_1=r_RKF_1, phi_1=phi_RKF_1, vr_1=vr_RKF_1, vphi_1=vphi_RKF_1,
#                      r_2=r_DP_1, phi_2=phi_DP_1, vr_2=vr_DP_1, vphi_2=vphi_DP_1,
#                      G=G, m1=m1, m2=m2)

# t_e1_1, t_e2_1, t_phi_max_RKF_1, t_phi_min_RKF_1, t_phi_max_DP_1, t_phi_min_DP_1, phi_max_DP_1, phi_min_DP_1, phi_max_RKF_1, phi_min_RKF_1, e_DP_1, e_RKF_1, \
# trp_RKF_1, te_RKF_1, rp_RKF_1, e_dot_RKF_1, rp_dot_RKF_1, mean_e_RKF_1, mean_rp_RKF_1, trp_DP_1, te_DP_1, rp_DP_1, e_dot_DP_1, rp_dot_DP_1, mean_e_DP_1, mean_rp_DP_1 = \
# eccentricity(t_1=t_RKF_1, r_1=r_RKF_1, phi_1=phi_RKF_1, vr_1=vr_RKF_1, vphi_1=vphi_RKF_1,
#              t_2=t_DP_1, r_2=r_DP_1, phi_2=phi_DP_1, vr_2=vr_DP_1, vphi_2=vphi_DP_1,
#              max_t1=t_RKF_1[-1], max_t2=t_DP_1[-1])

# E_dot_DP_1, E_dot_RKF_1, E_dot_GW_DP_1, E_dot_GW_RKF_1 = dEdt(t1=t_DP_1, r1=r_DP_1, E1=E_DP_1, t2=t_RKF_1, r2=r_RKF_1, E2=E_RKF_1, m=m, Mwd=m2, MMS=m1, RMS=R1)

# 2nd run.

# e0 = 0.1
# dt = (e0 - e_DP_1[-1]) / mean_e_DP_1
# print(f"Evaluating the orbit after t = {dt} days...")
# rp = rp_DP_1[-1] + mean_rp_DP_1 * dt
# r0 = ((1+e0)/(1-e0))*rp ; phi0 = 0
# vr0 = 0 ; vphi0 = np.sqrt((G*M/(r0**3))*(1-e0))
# alpha = (rp + r0) / 2
# Timescale = 2*np.pi*np.sqrt((alpha**3)/mu)
# print(f"Gravitational Timescale: {Timescale:.5f} days")

# max_t = 100
# t0 = t_DP_1[-1] + dt ; tf = t0 + max_t*Timescale ; h1 = 1e-3 ; h2 = 1e-3 ; sensitivity1 = 2.4 ; sensitivity2 = 0
# print(f"Orbit starts at t = {t0} days and ends at t = {tf} days.")

# t_RKF_2, r_RKF_2, phi_RKF_2, vr_RKF_2, vphi_RKF_2 = RKF_system_4(he_core_radius, 6*R2,
#                                                        f1, f2, f3, f4, h1, h2, t0, tf, r0, phi0, vr0, vphi0, sensitivity1, sensitivity2,
#                                                        GB=True)

# data_dict = {
#     "t_RKF": t_RKF_2,
#     "r_RKF": r_RKF_2,
#     "phi_RKF": phi_RKF_2,
#     "vr_RKF": vr_RKF_2,
#     "vphi_RKF": vphi_RKF_2
# }
# file_name = "04a - 21.pkl"
# save_data_to_file(data_dict, folder_name, file_name)

# t_DP_2, r_DP_2, phi_DP_2, vr_DP_2, vphi_DP_2 = Dormand_Prince_system_4(he_core_radius, 6*R2,
#                                                          f1, f2, f3, f4, h1, h2, t0, tf, r0, phi0, vr0, vphi0, sensitivity1, sensitivity2,
#                                                          BG=True)

# data_dict = {
#     "t_DP": t_DP_2,
#     "r_DP": r_DP_2,
#     "phi_DP": phi_DP_2,
#     "vr_DP": vr_DP_2,
#     "vphi_DP": vphi_DP_2
# }
# file_name = "04a - 22.pkl"
# save_data_to_file(data_dict, folder_name, file_name)

# x_RKF_2, y_RKF_2, x_DP_2, y_DP_2, x1_RKF_2, x2_RKF_2, y1_RKF_2, y2_RKF_2, x1_DP_2, x2_DP_2, y1_DP_2, y2_DP_2 = \
# get_x_y_coordinates(r_1=r_RKF_2, phi_1=phi_RKF_2, vr_1=vr_RKF_2, vphi_1=vphi_RKF_2,
#                     r_2=r_DP_2, phi_2=phi_DP_2, vr_2=vr_DP_2, vphi_2=vphi_DP_2,
#                     m1=m1, m2=m2)

# v_RKF_2, v_DP_2 = velocity(r_1=r_RKF_2, phi_1=phi_RKF_2, vr_1=vr_RKF_2, vphi_1=vphi_RKF_2,
#                        r_2=r_DP_2, phi_2=phi_DP_2, vr_2=vr_DP_2, vphi_2=vphi_DP_2)

# E_RKF_2, E_DP_2 = energy(r_1=r_RKF_2, phi_1=phi_RKF_2, vr_1=vr_RKF_2, vphi_1=vphi_RKF_2,
#                      r_2=r_DP_2, phi_2=phi_DP_2, vr_2=vr_DP_2, vphi_2=vphi_DP_2,
#                      G=G, m1=m1, m2=m2)

# t_e1_2, t_e2_2, t_phi_max_RKF_2, t_phi_min_RKF_2, t_phi_max_DP_2, t_phi_min_DP_2, phi_max_DP_2, phi_min_DP_2, phi_max_RKF_2, phi_min_RKF_2, e_DP_2, e_RKF_2, \
# trp_RKF_2, te_RKF_2, rp_RKF_2, e_dot_RKF_2, rp_dot_RKF_2, mean_e_RKF_2, mean_rp_RKF_2, trp_DP_2, te_DP_2, rp_DP_2, e_dot_DP_2, rp_dot_DP_2, mean_e_DP_2, mean_rp_DP_2 = \
# eccentricity(t_1=t_RKF_2, r_1=r_RKF_2, phi_1=phi_RKF_2, vr_1=vr_RKF_2, vphi_1=vphi_RKF_2,
#              t_2=t_DP_2, r_2=r_DP_2, phi_2=phi_DP_2, vr_2=vr_DP_2, vphi_2=vphi_DP_2,
#              max_t1=t_RKF_2[-1], max_t2=t_DP_2[-1])

# E_dot_DP_2, E_dot_RKF_2, E_dot_GW_DP_2, E_dot_GW_RKF_2 = dEdt(t1=t_DP_2, r1=r_DP_2, E1=E_DP_2, t2=t_RKF_2, r2=r_RKF_2, E2=E_RKF_2, m=m, Mwd=m2, MMS=m1, RMS=R1)

# 3rd run.

# e0 = 0.05
# dt = (e0 - e_DP_2[-1]) / mean_e_DP_2
# print(f"Evaluating the orbit after t = {dt} days...")
# rp = rp_DP_2[-1] + mean_rp_DP_2 * dt
# r0 = ((1+e0)/(1-e0))*rp ; phi0 = 0
# vr0 = 0 ; vphi0 = np.sqrt((G*M/(r0**3))*(1-e0))
# alpha = (rp + r0) / 2
# Timescale = 2*np.pi*np.sqrt((alpha**3)/mu)
# print(f"Gravitational Timescale: {Timescale:.5f} days")

# max_t = 100000
# t0 = t_DP_2[-1] + dt ; tf = t0 + max_t*Timescale ; h1 = 1e-2 ; h2 = 1e-4 ; sensitivity1 = 2.4 ; sensitivity2 = 0.5
# print(f"Orbit starts at t = {t0} days and ends at t = {tf} days.")

# t_RKF_3, r_RKF_3, phi_RKF_3, vr_RKF_3, vphi_RKF_3 = RKF_system_4(he_core_radius, 6*R2,
#                                                        f1, f2, f3, f4, h1, h2, t0, tf, r0, phi0, vr0, vphi0, sensitivity1, sensitivity2,
#                                                        GB=True)
# print(f"Orbital evolution lasted for t = {(t_RKF_3[-1] - t0):.5F} days.")
# print(f"Full orbital evolution should approximately last for t = {t_RKF_3[-1]:.5F} days.")

# data_dict = {
#     "t_RKF": t_RKF_3,
#     "r_RKF": r_RKF_3,
#     "phi_RKF": phi_RKF_3,
#     "vr_RKF": vr_RKF_3,
#     "vphi_RKF": vphi_RKF_3
# }
# file_name = "04a - 23.pkl"
# save_data_to_file(data_dict, folder_name, file_name)

# t_DP_3, r_DP_3, phi_DP_3, vr_DP_3, vphi_DP_3 = Dormand_Prince_system_4(he_core_radius, 6*R2,
#                                                          f1, f2, f3, f4, h1, h2, t0, tf, r0, phi0, vr0, vphi0, sensitivity1, sensitivity2,
#                                                          GB=True)
# print(f"Orbital evolution lasted for t = {(t_DP_3[-1] - t0):.5F} days.")
# print(f"Full orbital evolution should approximately last for t = {t_DP_3[-1]:.5F} days.")

# data_dict = {
#     "t_DP": t_DP_3,
#     "r_DP": r_DP_3,
#     "phi_DP": phi_DP_3,
#     "vr_DP": vr_DP_3,
#     "vphi_DP": vphi_DP_3
# }
# file_name = "04a - 24.pkl"
# save_data_to_file(data_dict, folder_name, file_name)

# x_RKF_3, y_RKF_3, x_DP_3, y_DP_3, x1_RKF_3, x2_RKF_3, y1_RKF_3, y2_RKF_3, x1_DP_3, x2_DP_3, y1_DP_3, y2_DP_3 = \
# get_x_y_coordinates(r_1=r_RKF_3, phi_1=phi_RKF_3, vr_1=vr_RKF_3, vphi_1=vphi_RKF_3,
#                     r_2=r_DP_3, phi_2=phi_DP_3, vr_2=vr_DP_3, vphi_2=vphi_DP_3,
#                     m1=m1, m2=m2)

# v_RKF_3, v_DP_3 = velocity(r_1=r_RKF_3, phi_1=phi_RKF_3, vr_1=vr_RKF_3, vphi_1=vphi_RKF_3,
#                        r_2=r_DP_3, phi_2=phi_DP_3, vr_2=vr_DP_3, vphi_2=vphi_DP_3)

# E_RKF_3, E_DP_3 = energy(r_1=r_RKF_3, phi_1=phi_RKF_3, vr_1=vr_RKF_3, vphi_1=vphi_RKF_3,
#                      r_2=r_DP_3, phi_2=phi_DP_3, vr_2=vr_DP_3, vphi_2=vphi_DP_3,
#                      G=G, m1=m1, m2=m2)

# t_e1_3, t_e2_3, t_phi_max_RKF_3, t_phi_min_RKF_3, t_phi_max_DP_3, t_phi_min_DP_3, phi_max_DP_3, phi_min_DP_3, phi_max_RKF_3, phi_min_RKF_3, e_DP_3, e_RKF_3, \
# trp_RKF_3, te_RKF_3, rp_RKF_3, e_dot_RKF_3, rp_dot_RKF_3, mean_e_RKF_3, mean_rp_RKF_3, trp_DP_3, te_DP_3, rp_DP_3, e_dot_DP_3, rp_dot_DP_3, mean_e_DP_3, mean_rp_DP_3 = \
# eccentricity(t_1=t_RKF_3, r_1=r_RKF_3, phi_1=phi_RKF_3, vr_1=vr_RKF_3, vphi_1=vphi_RKF_3,
#              t_2=t_DP_3, r_2=r_DP_3, phi_2=phi_DP_3, vr_2=vr_DP_3, vphi_2=vphi_DP_3,
#              max_t1=t_RKF_3[-1], max_t2=t_DP_3[-1])

# E_dot_DP_3, E_dot_RKF_3, E_dot_GW_DP_3, E_dot_GW_RKF_3 = dEdt(t1=t_DP_3, r1=r_DP_3, E1=E_DP_3, t2=t_RKF_3, r2=r_RKF_3, E2=E_RKF_3, m=m, Mwd=m2, MMS=m1, RMS=R1)

# # Combined plots.

# plot_orbital_separation_e(x_RKF_1, y_RKF_1,
#                           x_RKF_2, y_RKF_2,
#                           x_RKF_3, y_RKF_3,
#                           x_DP_1, y_DP_1,
#                           x_DP_2, y_DP_2,
#                           x_DP_3, y_DP_3,
# )
# saver.save_last_figure(fig_folder) 
# plt.close()

# plot_two_bodies_e(x1_RKF_1, y1_RKF_1, x2_RKF_1, y2_RKF_1,
#                   x1_RKF_2, y1_RKF_2, x2_RKF_2, y2_RKF_2,
#                   x1_RKF_3, y1_RKF_3, x2_RKF_3, y2_RKF_3,
#                   x1_DP_1, y1_DP_1, x2_DP_1, y2_DP_1,
#                   x1_DP_2, y1_DP_2, x2_DP_2, y2_DP_2,
#                   x1_DP_3, y1_DP_3, x2_DP_3, y2_DP_3,
# )
# saver.save_last_figure(fig_folder) 
# plt.close()

# plot_precessions_e(te_RKF_1, te_DP_1, trp_RKF_1, trp_DP_1,
#                    te_RKF_2, te_DP_2, trp_RKF_2, trp_DP_2,
#                    te_RKF_3, te_DP_3, trp_RKF_3, trp_DP_3,
#                    e_dot_RKF_1, e_dot_DP_1, rp_dot_RKF_1, rp_dot_DP_1,
#                    e_dot_RKF_2, e_dot_DP_2, rp_dot_RKF_2, rp_dot_DP_2,
#                    e_dot_RKF_3, e_dot_DP_3, rp_dot_RKF_3, rp_dot_DP_3,
# )
# saver.save_last_figure(fig_folder) 
# plt.close()

# time_plots_e(t_e1_1, t_e2_1,
#              t_e1_2, t_e2_2,
#              t_e1_3, t_e2_3,
#              t_RKF_1, r_RKF_1, phi_RKF_1, vr_RKF_1, vphi_RKF_1, E_RKF_1, e_RKF_1,
#              t_RKF_2, r_RKF_2, phi_RKF_2, vr_RKF_2, vphi_RKF_2, E_RKF_2, e_RKF_2,
#              t_RKF_3, r_RKF_3, phi_RKF_3, vr_RKF_3, vphi_RKF_3, E_RKF_3, e_RKF_3,
#              t_DP_1, r_DP_1, phi_DP_1, vr_DP_1, vphi_DP_1, E_DP_1, e_DP_1,
#              t_DP_2, r_DP_2, phi_DP_2, vr_DP_2, vphi_DP_2, E_DP_2, e_DP_2,
#              t_DP_3, r_DP_3, phi_DP_3, vr_DP_3, vphi_DP_3, E_DP_3, e_DP_3,
# )
# saver.save_last_figure(fig_folder) 
# plt.close()

# time_velocity_plots_e(t_RKF_1, r_RKF_1, phi_RKF_1, vr_RKF_1, vphi_RKF_1, E_RKF_1, e_RKF_1, v_RKF_1,
#                       t_RKF_2, r_RKF_2, phi_RKF_2, vr_RKF_2, vphi_RKF_2, E_RKF_2, e_RKF_2, v_RKF_2,
#                       t_RKF_3, r_RKF_3, phi_RKF_3, vr_RKF_3, vphi_RKF_3, E_RKF_3, e_RKF_3, v_RKF_3,
#                       t_DP_1, r_DP_1, phi_DP_1, vr_DP_1, vphi_DP_1, E_DP_1, e_DP_1, v_DP_1,
#                       t_DP_2, r_DP_2, phi_DP_2, vr_DP_2, vphi_DP_2, E_DP_2, e_DP_2, v_DP_2,
#                       t_DP_3, r_DP_3, phi_DP_3, vr_DP_3, vphi_DP_3, E_DP_3, e_DP_3, v_DP_3,
# )
# saver.save_last_figure(fig_folder) 
# plt.close()

# angle_plots_e(t_phi_min_RKF_1, t_phi_max_RKF_1,
#               t_phi_min_RKF_2, t_phi_max_RKF_2,
#               t_phi_min_RKF_3, t_phi_max_RKF_3,
#               t_phi_min_DP_1, t_phi_max_DP_1,
#               t_phi_min_DP_2, t_phi_max_DP_2,
#               t_phi_min_DP_3, t_phi_max_DP_3,
#               phi_max_RKF_1, phi_min_RKF_1,
#               phi_max_RKF_2, phi_min_RKF_2,
#               phi_max_RKF_3, phi_min_RKF_3,
#               phi_max_DP_1, phi_min_DP_1,
#               phi_max_DP_2, phi_min_DP_2,
#               phi_max_DP_3, phi_min_DP_3,
#               lim1=5e-1, lim2=5e-1, lim3=5e-1, lim4=5e-1
# )
# saver.save_last_figure(fig_folder) 
# plt.close()

# plot_energy_loss_e(r_DP_1, r_RKF_1, E_dot_DP_1, E_dot_RKF_1,E_dot_GW_DP_1, E_dot_GW_RKF_1,
#                    r_DP_2, r_RKF_2, E_dot_DP_2, E_dot_RKF_2,E_dot_GW_DP_2, E_dot_GW_RKF_2,
#                    r_DP_3, r_RKF_3, E_dot_DP_3, E_dot_RKF_3,E_dot_GW_DP_3, E_dot_GW_RKF_3,
# )
# saver.save_last_figure(fig_folder) 
# plt.close()

save_terminal_output_to_file(folder_path=folder_name)

# -----------------------------------------------------------------------------------------
# End of code.
# -----------------------------------------------------------------------------------------