from internal_structure import *
from utils import *
from tidal import *
from ode_integrators import *
import time

start_time = time.time()

# Necessary initializations to save figures automatically.
saver = FigureSaver()
fig_folder = "06b-Results"
# Folder to save orbits.
folder_name = "06b-Results"

# -----------------------------------------------------------------------------------------
# Some hard coded utility functions.
# -----------------------------------------------------------------------------------------

# Setting up ODEs.
n = 1.5
k2_ = k2(n)
lambda1 = 2*k2_

# GDF.

def F(r, phi, vr, vphi, GB=False):
    v = np.sqrt((vr**2) + (r**2)*(vphi**2))
    Mach = v/cs(r)
    if GB == False:
        # rcoll = R2
        bmin = max((G * m2)/(v**2), R2)
    else:
        rcoll = he_core_radius + R2
        bmin = max((G * m2)/(v**2), rcoll)
    bmax = 2*r
    Lambda = bmax/bmin
    
    a = 2*np.pi*(G**2)*m2*rho(r) / (v**3)
    
    if (Mach<1):
        return a*np.log((1+Mach)/(1-Mach)*np.exp(-2*Mach))
    elif (Mach>1):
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
    if r < R1:
        return r*(vphi**2) - G*(m(r) + m2)/(r**2) - lambda1*G*m2/(r**(2)) - F(r, phi, vr, vphi, GB=False)*vr
    else:
        return r*(vphi**2) - G*M/(r**2) - 6*lambda1*G*m2*(R1**5)*(r**(-7))

def f4(t, r, phi, vr, vphi, GB=False):
    # \dot{v}_{\phi}
    if r < R1:
        return -2*(vr/r)*vphi - F(r, phi, vr, vphi, GB=False)*vphi   
    else:
        return -2*(vr/r)*vphi

print(f"Tidal number k_2 for n = 1.5: {k2_}")
print(f"Tidal number λ_1 for n = 1.5: {lambda1}")

gamma = 5/3

def cs(r):
    return np.sqrt(gamma*k_B*T(r)/m_p)

# -----------------------------------------------------------------------------------------
# Solution 01a: Initial conditions for circular Keplerian orbit - M_{GB}=1.0.
# -----------------------------------------------------------------------------------------

index = 799
filename1 = "one_solar_mass/trimmed_history.data"
filename2 = "one_solar_mass/profile20.data"

star_age, m1, R1, he_core_mass, he_core_radius, m, dmdr, rho, T, P = internal_structure(filename1=filename1,
                                                                                  filename2=filename2,
                                                                                  index=index,
                                                                                  GB=True)
plt.close()

cs = lambda r, T=T: compute_cs(r, T=T)

m2 = 1 ; M = m1 + m2 ; mu = (m1*m2)/M # m1 -> Mms, m2 -> Mwd

R2 = R_WD(m2)

print(f"Main Sequence Star Radius: {R1:.3f} [Rsun], White Dwarf Radius: {R2:.3f} [Rsun], Main Sequence Star Surface Temperature: {T(R1):.3f} [K].")

r0 = R1 - R2 ; phi0 = 0
vr0 = 0 ; vphi0 = np.sqrt((G * (M + lambda1*m2) / (r0**3)))
Timescale = np.sqrt((4*(np.pi**2)*(r0**3))/(G*M))
print(f"Gravitational Timescale: {Timescale:.5f} days")

max_t = 10000
t0 = 0 ; tf = max_t*Timescale ; h1 = 1e-2 ; h2 = 1e-3 ; sensitivity1 = R1 - 0.2 ; sensitivity2 = 1

t_RKF, r_RKF, phi_RKF, vr_RKF, vphi_RKF = RKF_system_4_cython(he_core_radius, 6*R2,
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
file_name = "06b - 01.pkl"
save_data_to_file(data_dict, folder_name, file_name)

t_DP, r_DP, phi_DP, vr_DP, vphi_DP = Dormand_Prince_system_4_cython(he_core_radius, 6*R2,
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
file_name = "06b - 02.pkl"
save_data_to_file(data_dict, folder_name, file_name)

x_RKF, y_RKF, x_DP, y_DP, x1_RKF, x2_RKF, y1_RKF, y2_RKF, x1_DP, x2_DP, y1_DP, y2_DP = \
get_x_y_coordinates(r_1=r_RKF, phi_1=phi_RKF, vr_1=vr_RKF, vphi_1=vphi_RKF,
                    r_2=r_DP, phi_2=phi_DP, vr_2=vr_DP, vphi_2=vphi_DP,
                    m1=m1, m2=m2)

v_RKF, v_DP = velocity(r_1=r_RKF, phi_1=phi_RKF, vr_1=vr_RKF, vphi_1=vphi_RKF,
                       r_2=r_DP, phi_2=phi_DP, vr_2=vr_DP, vphi_2=vphi_DP)

plot_orbital_separation(x_1=x_RKF, y_1=y_RKF,
                        x_2=x_DP, y_2=y_DP)
saver.save_last_figure(fig_folder) 
plt.close()

plot_two_bodies(x1_1=x1_RKF, y1_1=y1_RKF, x2_1=x2_RKF, y2_1=y2_RKF,
                x1_2=x1_DP, y1_2=y1_DP, x2_2=x2_DP, y2_2=y2_DP)
saver.save_last_figure(fig_folder)
plt.close()

E_RKF, E_DP = energy_tidal(r_1=r_RKF, phi_1=phi_RKF, vr_1=vr_RKF, vphi_1=vphi_RKF,
                           r_2=r_DP, phi_2=phi_DP, vr_2=vr_DP, vphi_2=vphi_DP,
                           G=G, m1=m1, m2=m2, lambda1=lambda1)

t_e1, t_e2, t_phi_max_RKF, t_phi_min_RKF, t_phi_max_DP, t_phi_min_DP, phi_max_DP, phi_min_DP, phi_max_RKF, phi_min_RKF, e_DP, e_RKF, \
trp_RKF, te_RKF, rp_RKF, e_dot_RKF, rp_dot_RKF, mean_e_RKF, mean_rp_RKF, trp_DP, te_DP, rp_DP, e_dot_DP, rp_dot_DP, mean_e_DP, mean_rp_DP = \
eccentricity(t_1=t_RKF, r_1=r_RKF, phi_1=phi_RKF, vr_1=vr_RKF, vphi_1=vphi_RKF,
             t_2=t_DP, r_2=r_DP, phi_2=phi_DP, vr_2=vr_DP, vphi_2=vphi_DP,
             max_t1=t_RKF[-1], max_t2=t_DP[-1])

plot_precessions(te_1=te_RKF, te_2=te_DP, trp_1=trp_RKF, trp_2=trp_DP,
                     e_dot_1=e_dot_RKF, e_dot_2=e_dot_DP, rp_dot_1=rp_dot_RKF, rp_dot_2=rp_dot_DP)
saver.save_last_figure(fig_folder) 
plt.close()

time_plots(t_e1=t_e1, t_e2=t_e2,
           t_1=t_RKF, r_1=r_RKF, phi_1=phi_RKF, vr_1=vr_RKF, vphi_1=vphi_RKF, E_1=E_RKF, e_1=e_RKF,
           t_2=t_DP, r_2=r_DP, phi_2=phi_DP, vr_2=vr_DP, vphi_2=vphi_DP, E_2=E_DP, e_2=e_DP)
saver.save_last_figure(fig_folder)
plt.close()

time_velocity_plots(t_1=t_RKF, r_1=r_RKF, phi_1=phi_RKF, vr_1=vr_RKF, vphi_1=vphi_RKF, E_1=E_RKF, e_1=e_RKF, v_1=v_RKF,
                    t_2=t_DP, r_2=r_DP, phi_2=phi_DP, vr_2=vr_DP, vphi_2=vphi_DP, E_2=E_DP, e_2=e_DP, v_2=v_DP)
saver.save_last_figure(fig_folder)
plt.close()

angle_plots(t_phi_min_1=t_phi_min_RKF, t_phi_max_1=t_phi_max_RKF,
            t_phi_min_2=t_phi_min_DP, t_phi_max_2=t_phi_max_DP,
            phi_max_1=phi_max_RKF, phi_min_1=phi_min_RKF,
            phi_max_2=phi_max_DP, phi_min_2=phi_min_DP)
saver.save_last_figure(fig_folder)
plt.close()

E_dot_DP, E_dot_RKF = dEdt_tidal(t1=t_DP, r1=r_DP, E1=E_DP, t2=t_RKF, r2=r_RKF, E2=E_RKF)

plot_E_dot_num(r1=r_DP, r2=r_RKF, dEdt1=E_dot_DP, dEdt2=E_dot_RKF, sensitivity=1e-2, min_r=1.5)
saver.save_last_figure(fig_folder)
plt.close()

plot_F_tidal(t1=t_DP, r1=r_DP, phi1=phi_DP, vr1=vr_DP, vphi1=vphi_DP,
             t2=t_RKF, r2=r_RKF, phi2=phi_RKF, vr2=vr_RKF, vphi2=vphi_RKF,
             F_tidal=F_tidal, m=m, Mwd=m2, MMS=m1, RMS=R1, n=1.5)
saver.save_last_figure(fig_folder)
plt.close()

# -----------------------------------------------------------------------------------------
# Solution 02a: Initial conditions for circular Keplerian orbit - M_{GB}=3.0.
# -----------------------------------------------------------------------------------------

index = 7764
filename1 = "three_solar_mass/trimmed_history.data"
filename2 = "three_solar_mass/profile160.data"

star_age, m1, R1, he_core_mass, he_core_radius, m, dmdr, rho, T, P = internal_structure(filename1=filename1,
                                                                                  filename2=filename2,
                                                                                  index=index,
                                                                                  GB=True)
plt.close()

cs = lambda r, T=T: compute_cs(r, T=T)

m2 = 1 ; M = m1 + m2 ; mu = (m1*m2)/M # m1 -> Mms, m2 -> Mwd

R2 = R_WD(m2)

print(f"Main Sequence Star Radius: {R1:.3f} [Rsun], White Dwarf Radius: {R2:.3f} [Rsun], Main Sequence Star Surface Temperature: {T(R1):.3f} [K].")

r0 = R1 - R2 ; phi0 = 0
vr0 = 0 ; vphi0 = np.sqrt((G * (M + lambda1*m2) / (r0**3)))
Timescale = np.sqrt((4*(np.pi**2)*(r0**3))/(G*M))
print(f"Gravitational Timescale: {Timescale:.5f} days")

max_t = 10000
t0 = 0 ; tf = max_t*Timescale ; h1 = 1e-2 ; h2 = 1e-3 ; sensitivity1 = R1 ; sensitivity2 = 1

t_RKF, r_RKF, phi_RKF, vr_RKF, vphi_RKF = RKF_system_4_cython(he_core_radius, 6*R2,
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
file_name = "06b - 03.pkl"
save_data_to_file(data_dict, folder_name, file_name)

t_DP, r_DP, phi_DP, vr_DP, vphi_DP = Dormand_Prince_system_4_cython(he_core_radius, 6*R2,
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
file_name = "06b - 04.pkl"
save_data_to_file(data_dict, folder_name, file_name)

x_RKF, y_RKF, x_DP, y_DP, x1_RKF, x2_RKF, y1_RKF, y2_RKF, x1_DP, x2_DP, y1_DP, y2_DP = \
get_x_y_coordinates(r_1=r_RKF, phi_1=phi_RKF, vr_1=vr_RKF, vphi_1=vphi_RKF,
                    r_2=r_DP, phi_2=phi_DP, vr_2=vr_DP, vphi_2=vphi_DP,
                    m1=m1, m2=m2)

v_RKF, v_DP = velocity(r_1=r_RKF, phi_1=phi_RKF, vr_1=vr_RKF, vphi_1=vphi_RKF,
                       r_2=r_DP, phi_2=phi_DP, vr_2=vr_DP, vphi_2=vphi_DP)

plot_orbital_separation(x_1=x_RKF, y_1=y_RKF,
                        x_2=x_DP, y_2=y_DP)
saver.save_last_figure(fig_folder) 
plt.close()

plot_two_bodies(x1_1=x1_RKF, y1_1=y1_RKF, x2_1=x2_RKF, y2_1=y2_RKF,
                x1_2=x1_DP, y1_2=y1_DP, x2_2=x2_DP, y2_2=y2_DP)
saver.save_last_figure(fig_folder)
plt.close()

E_RKF, E_DP = energy_tidal(r_1=r_RKF, phi_1=phi_RKF, vr_1=vr_RKF, vphi_1=vphi_RKF,
                           r_2=r_DP, phi_2=phi_DP, vr_2=vr_DP, vphi_2=vphi_DP,
                           G=G, m1=m1, m2=m2, lambda1=lambda1)

t_e1, t_e2, t_phi_max_RKF, t_phi_min_RKF, t_phi_max_DP, t_phi_min_DP, phi_max_DP, phi_min_DP, phi_max_RKF, phi_min_RKF, e_DP, e_RKF, \
trp_RKF, te_RKF, rp_RKF, e_dot_RKF, rp_dot_RKF, mean_e_RKF, mean_rp_RKF, trp_DP, te_DP, rp_DP, e_dot_DP, rp_dot_DP, mean_e_DP, mean_rp_DP = \
eccentricity(t_1=t_RKF, r_1=r_RKF, phi_1=phi_RKF, vr_1=vr_RKF, vphi_1=vphi_RKF,
             t_2=t_DP, r_2=r_DP, phi_2=phi_DP, vr_2=vr_DP, vphi_2=vphi_DP,
             max_t1=t_RKF[-1], max_t2=t_DP[-1])

plot_precessions(te_1=te_RKF, te_2=te_DP, trp_1=trp_RKF, trp_2=trp_DP,
                     e_dot_1=e_dot_RKF, e_dot_2=e_dot_DP, rp_dot_1=rp_dot_RKF, rp_dot_2=rp_dot_DP)
saver.save_last_figure(fig_folder) 
plt.close()

time_plots(t_e1=t_e1, t_e2=t_e2,
           t_1=t_RKF, r_1=r_RKF, phi_1=phi_RKF, vr_1=vr_RKF, vphi_1=vphi_RKF, E_1=E_RKF, e_1=e_RKF,
           t_2=t_DP, r_2=r_DP, phi_2=phi_DP, vr_2=vr_DP, vphi_2=vphi_DP, E_2=E_DP, e_2=e_DP)
saver.save_last_figure(fig_folder)
plt.close()

time_velocity_plots(t_1=t_RKF, r_1=r_RKF, phi_1=phi_RKF, vr_1=vr_RKF, vphi_1=vphi_RKF, E_1=E_RKF, e_1=e_RKF, v_1=v_RKF,
                    t_2=t_DP, r_2=r_DP, phi_2=phi_DP, vr_2=vr_DP, vphi_2=vphi_DP, E_2=E_DP, e_2=e_DP, v_2=v_DP)
saver.save_last_figure(fig_folder)
plt.close()

angle_plots(t_phi_min_1=t_phi_min_RKF, t_phi_max_1=t_phi_max_RKF,
            t_phi_min_2=t_phi_min_DP, t_phi_max_2=t_phi_max_DP,
            phi_max_1=phi_max_RKF, phi_min_1=phi_min_RKF,
            phi_max_2=phi_max_DP, phi_min_2=phi_min_DP)
saver.save_last_figure(fig_folder)
plt.close()

E_dot_DP, E_dot_RKF = dEdt_tidal(t1=t_DP, r1=r_DP, E1=E_DP, t2=t_RKF, r2=r_RKF, E2=E_RKF)

plot_E_dot_num(r1=r_DP, r2=r_RKF, dEdt1=E_dot_DP, dEdt2=E_dot_RKF, sensitivity=1e-2, min_r=1.5)
saver.save_last_figure(fig_folder)
plt.close()

plot_F_tidal(t1=t_DP, r1=r_DP, phi1=phi_DP, vr1=vr_DP, vphi1=vphi_DP,
             t2=t_RKF, r2=r_RKF, phi2=phi_RKF, vr2=vr_RKF, vphi2=vphi_RKF,
             F_tidal=F_tidal, m=m, Mwd=m2, MMS=m1, RMS=R1, n=1.5)
saver.save_last_figure(fig_folder)
plt.close()

# -----------------------------------------------------------------------------------------
# Solution 03a: Initial conditions for circular Keplerian orbit - M_{GB}=5.0.
# -----------------------------------------------------------------------------------------

index = 3565
filename1 = "five_solar_mass/trimmed_history.data"
filename2 = "five_solar_mass/profile75.data"

star_age, m1, R1, he_core_mass, he_core_radius, m, dmdr, rho, T, P = internal_structure(filename1=filename1,
                                                                                  filename2=filename2,
                                                                                  index=index,
                                                                                  GB=True)
plt.close()

cs = lambda r, T=T: compute_cs(r, T=T)

m2 = 1 ; M = m1 + m2 ; mu = (m1*m2)/M # m1 -> Mms, m2 -> Mwd

R2 = R_WD(m2)

print(f"Main Sequence Star Radius: {R1:.3f} [Rsun], White Dwarf Radius: {R2:.3f} [Rsun], Main Sequence Star Surface Temperature: {T(R1):.3f} [K].")

r0 = R1 - R2 ; phi0 = 0
vr0 = 0 ; vphi0 = np.sqrt((G * (M + lambda1*m2) / (r0**3)))
Timescale = np.sqrt((4*(np.pi**2)*(r0**3))/(G*M))
print(f"Gravitational Timescale: {Timescale:.5f} days")

max_t = 10000
t0 = 0 ; tf = max_t*Timescale ; h1 = 1e-2 ; h2 = 1e-3 ; sensitivity1 = 49.5 ; sensitivity2 = 5

t_RKF, r_RKF, phi_RKF, vr_RKF, vphi_RKF = RKF_system_4_cython(he_core_radius, 6*R2,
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
file_name = "06b - 05.pkl"
save_data_to_file(data_dict, folder_name, file_name)

t_DP, r_DP, phi_DP, vr_DP, vphi_DP = Dormand_Prince_system_4_cython(he_core_radius, 6*R2,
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
file_name = "06b - 06.pkl"
save_data_to_file(data_dict, folder_name, file_name)

x_RKF, y_RKF, x_DP, y_DP, x1_RKF, x2_RKF, y1_RKF, y2_RKF, x1_DP, x2_DP, y1_DP, y2_DP = \
get_x_y_coordinates(r_1=r_RKF, phi_1=phi_RKF, vr_1=vr_RKF, vphi_1=vphi_RKF,
                    r_2=r_DP, phi_2=phi_DP, vr_2=vr_DP, vphi_2=vphi_DP,
                    m1=m1, m2=m2)

v_RKF, v_DP = velocity(r_1=r_RKF, phi_1=phi_RKF, vr_1=vr_RKF, vphi_1=vphi_RKF,
                       r_2=r_DP, phi_2=phi_DP, vr_2=vr_DP, vphi_2=vphi_DP)

plot_orbital_separation(x_1=x_RKF, y_1=y_RKF,
                        x_2=x_DP, y_2=y_DP)
saver.save_last_figure(fig_folder) 
plt.close()

plot_two_bodies(x1_1=x1_RKF, y1_1=y1_RKF, x2_1=x2_RKF, y2_1=y2_RKF,
                x1_2=x1_DP, y1_2=y1_DP, x2_2=x2_DP, y2_2=y2_DP)
saver.save_last_figure(fig_folder)
plt.close()

E_RKF, E_DP = energy_tidal(r_1=r_RKF, phi_1=phi_RKF, vr_1=vr_RKF, vphi_1=vphi_RKF,
                           r_2=r_DP, phi_2=phi_DP, vr_2=vr_DP, vphi_2=vphi_DP,
                           G=G, m1=m1, m2=m2, lambda1=lambda1)

t_e1, t_e2, t_phi_max_RKF, t_phi_min_RKF, t_phi_max_DP, t_phi_min_DP, phi_max_DP, phi_min_DP, phi_max_RKF, phi_min_RKF, e_DP, e_RKF, \
trp_RKF, te_RKF, rp_RKF, e_dot_RKF, rp_dot_RKF, mean_e_RKF, mean_rp_RKF, trp_DP, te_DP, rp_DP, e_dot_DP, rp_dot_DP, mean_e_DP, mean_rp_DP = \
eccentricity(t_1=t_RKF, r_1=r_RKF, phi_1=phi_RKF, vr_1=vr_RKF, vphi_1=vphi_RKF,
             t_2=t_DP, r_2=r_DP, phi_2=phi_DP, vr_2=vr_DP, vphi_2=vphi_DP,
             max_t1=t_RKF[-1], max_t2=t_DP[-1])

plot_precessions(te_1=te_RKF, te_2=te_DP, trp_1=trp_RKF, trp_2=trp_DP,
                     e_dot_1=e_dot_RKF, e_dot_2=e_dot_DP, rp_dot_1=rp_dot_RKF, rp_dot_2=rp_dot_DP)
saver.save_last_figure(fig_folder) 
plt.close()

time_plots(t_e1=t_e1, t_e2=t_e2,
           t_1=t_RKF, r_1=r_RKF, phi_1=phi_RKF, vr_1=vr_RKF, vphi_1=vphi_RKF, E_1=E_RKF, e_1=e_RKF,
           t_2=t_DP, r_2=r_DP, phi_2=phi_DP, vr_2=vr_DP, vphi_2=vphi_DP, E_2=E_DP, e_2=e_DP)
saver.save_last_figure(fig_folder)
plt.close()

time_velocity_plots(t_1=t_RKF, r_1=r_RKF, phi_1=phi_RKF, vr_1=vr_RKF, vphi_1=vphi_RKF, E_1=E_RKF, e_1=e_RKF, v_1=v_RKF,
                    t_2=t_DP, r_2=r_DP, phi_2=phi_DP, vr_2=vr_DP, vphi_2=vphi_DP, E_2=E_DP, e_2=e_DP, v_2=v_DP)
saver.save_last_figure(fig_folder)
plt.close()

angle_plots(t_phi_min_1=t_phi_min_RKF, t_phi_max_1=t_phi_max_RKF,
            t_phi_min_2=t_phi_min_DP, t_phi_max_2=t_phi_max_DP,
            phi_max_1=phi_max_RKF, phi_min_1=phi_min_RKF,
            phi_max_2=phi_max_DP, phi_min_2=phi_min_DP)
saver.save_last_figure(fig_folder)
plt.close()

E_dot_DP, E_dot_RKF = dEdt_tidal(t1=t_DP, r1=r_DP, E1=E_DP, t2=t_RKF, r2=r_RKF, E2=E_RKF)

plot_E_dot_num(r1=r_DP, r2=r_RKF, dEdt1=E_dot_DP, dEdt2=E_dot_RKF, sensitivity=1e-2, min_r=8)
saver.save_last_figure(fig_folder)
plt.close()

plot_F_tidal(t1=t_DP, r1=r_DP, phi1=phi_DP, vr1=vr_DP, vphi1=vphi_DP,
             t2=t_RKF, r2=r_RKF, phi2=phi_RKF, vr2=vr_RKF, vphi2=vphi_RKF,
             F_tidal=F_tidal, m=m, Mwd=m2, MMS=m1, RMS=R1, n=1.5)
saver.save_last_figure(fig_folder)
plt.close()

# -----------------------------------------------------------------------------------------
# Solution 04a: Initial conditions for circular Keplerian orbit - M_{GB}=10.0.
# -----------------------------------------------------------------------------------------

index = 1395
filename1 = "ten_solar_mass/trimmed_history.data"
filename2 = "ten_solar_mass/profile61.data"

star_age, m1, R1, he_core_mass, he_core_radius, m, dmdr, rho, T, P = internal_structure(filename1=filename1,
                                                                                 filename2=filename2,
                                                                                 index=index,
                                                                                 GB=True)
plt.close()

cs = lambda r, T=T: compute_cs(r, T=T)

m2 = 1 ; M = m1 + m2 ; mu = (m1*m2)/M # m1 -> Mms, m2 -> Mwd

R2 = R_WD(m2)

print(f"Main Sequence Star Radius: {R1:.3f} [Rsun], White Dwarf Radius: {R2:.3f} [Rsun], Main Sequence Star Surface Temperature: {T(R1):.3f} [K].")

r0 = R1 - R2 ; phi0 = 0
vr0 = 0 ; vphi0 = np.sqrt((G * (M + lambda1*m2) / (r0**3)))
Timescale = np.sqrt((4*(np.pi**2)*(r0**3))/(G*M))
print(f"Gravitational Timescale: {Timescale:.5f} days")

max_t = 10000
t0 = 0 ; tf = max_t*Timescale ; h1 = 1e-2 ; h2 = 1e-3 ; sensitivity1 = 145 ; sensitivity2 = 10

t_RKF, r_RKF, phi_RKF, vr_RKF, vphi_RKF = RKF_system_4_cython(he_core_radius, 6*R2,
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
file_name = "06b - 07.pkl"
save_data_to_file(data_dict, folder_name, file_name)

t_DP, r_DP, phi_DP, vr_DP, vphi_DP = Dormand_Prince_system_4_cython(he_core_radius, 6*R2,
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
file_name = "06b - 08.pkl"
save_data_to_file(data_dict, folder_name, file_name)

x_RKF, y_RKF, x_DP, y_DP, x1_RKF, x2_RKF, y1_RKF, y2_RKF, x1_DP, x2_DP, y1_DP, y2_DP = \
get_x_y_coordinates(r_1=r_RKF, phi_1=phi_RKF, vr_1=vr_RKF, vphi_1=vphi_RKF,
                    r_2=r_DP, phi_2=phi_DP, vr_2=vr_DP, vphi_2=vphi_DP,
                    m1=m1, m2=m2)

v_RKF, v_DP = velocity(r_1=r_RKF, phi_1=phi_RKF, vr_1=vr_RKF, vphi_1=vphi_RKF,
                       r_2=r_DP, phi_2=phi_DP, vr_2=vr_DP, vphi_2=vphi_DP)

plot_orbital_separation(x_1=x_RKF, y_1=y_RKF,
                        x_2=x_DP, y_2=y_DP)
saver.save_last_figure(fig_folder) 
plt.close()

plot_two_bodies(x1_1=x1_RKF, y1_1=y1_RKF, x2_1=x2_RKF, y2_1=y2_RKF,
                x1_2=x1_DP, y1_2=y1_DP, x2_2=x2_DP, y2_2=y2_DP)
saver.save_last_figure(fig_folder)
plt.close()

E_RKF, E_DP = energy_tidal(r_1=r_RKF, phi_1=phi_RKF, vr_1=vr_RKF, vphi_1=vphi_RKF,
                           r_2=r_DP, phi_2=phi_DP, vr_2=vr_DP, vphi_2=vphi_DP,
                           G=G, m1=m1, m2=m2, lambda1=lambda1)

t_e1, t_e2, t_phi_max_RKF, t_phi_min_RKF, t_phi_max_DP, t_phi_min_DP, phi_max_DP, phi_min_DP, phi_max_RKF, phi_min_RKF, e_DP, e_RKF, \
trp_RKF, te_RKF, rp_RKF, e_dot_RKF, rp_dot_RKF, mean_e_RKF, mean_rp_RKF, trp_DP, te_DP, rp_DP, e_dot_DP, rp_dot_DP, mean_e_DP, mean_rp_DP = \
eccentricity(t_1=t_RKF, r_1=r_RKF, phi_1=phi_RKF, vr_1=vr_RKF, vphi_1=vphi_RKF,
             t_2=t_DP, r_2=r_DP, phi_2=phi_DP, vr_2=vr_DP, vphi_2=vphi_DP,
             max_t1=t_RKF[-1], max_t2=t_DP[-1])

plot_precessions(te_1=te_RKF, te_2=te_DP, trp_1=trp_RKF, trp_2=trp_DP,
                     e_dot_1=e_dot_RKF, e_dot_2=e_dot_DP, rp_dot_1=rp_dot_RKF, rp_dot_2=rp_dot_DP)
saver.save_last_figure(fig_folder) 
plt.close()

time_plots(t_e1=t_e1, t_e2=t_e2,
           t_1=t_RKF, r_1=r_RKF, phi_1=phi_RKF, vr_1=vr_RKF, vphi_1=vphi_RKF, E_1=E_RKF, e_1=e_RKF,
           t_2=t_DP, r_2=r_DP, phi_2=phi_DP, vr_2=vr_DP, vphi_2=vphi_DP, E_2=E_DP, e_2=e_DP)
saver.save_last_figure(fig_folder)
plt.close()

time_velocity_plots(t_1=t_RKF, r_1=r_RKF, phi_1=phi_RKF, vr_1=vr_RKF, vphi_1=vphi_RKF, E_1=E_RKF, e_1=e_RKF, v_1=v_RKF,
                    t_2=t_DP, r_2=r_DP, phi_2=phi_DP, vr_2=vr_DP, vphi_2=vphi_DP, E_2=E_DP, e_2=e_DP, v_2=v_DP)
saver.save_last_figure(fig_folder)
plt.close()

angle_plots(t_phi_min_1=t_phi_min_RKF, t_phi_max_1=t_phi_max_RKF,
            t_phi_min_2=t_phi_min_DP, t_phi_max_2=t_phi_max_DP,
            phi_max_1=phi_max_RKF, phi_min_1=phi_min_RKF,
            phi_max_2=phi_max_DP, phi_min_2=phi_min_DP)
saver.save_last_figure(fig_folder)
plt.close()

E_dot_DP, E_dot_RKF = dEdt_tidal(t1=t_DP, r1=r_DP, E1=E_DP, t2=t_RKF, r2=r_RKF, E2=E_RKF)

plot_E_dot_num(r1=r_DP, r2=r_RKF, dEdt1=E_dot_DP, dEdt2=E_dot_RKF, sensitivity=1e-1, min_r=10)
saver.save_last_figure(fig_folder)
plt.close()

plot_F_tidal(t1=t_DP, r1=r_DP, phi1=phi_DP, vr1=vr_DP, vphi1=vphi_DP,
             t2=t_RKF, r2=r_RKF, phi2=phi_RKF, vr2=vr_RKF, vphi2=vphi_RKF,
             F_tidal=F_tidal, m=m, Mwd=m2, MMS=m1, RMS=R1, n=1.5)
saver.save_last_figure(fig_folder)
plt.close()

# ------------------------------------------------------------------------------------------
# Solution 05a: Initial conditions for circular Keplerian orbit - M_{GB}=5.0 - M_{WD} = 0.6.
# ------------------------------------------------------------------------------------------

index = 3908
filename1 = "five_solar_mass/trimmed_history.data"
filename2 = "five_solar_mass/profile85.data"

star_age, m1, R1, he_core_mass, he_core_radius, m, dmdr, rho, T, P = internal_structure(filename1=filename1,
                                                                                  filename2=filename2,
                                                                                  index=index,
                                                                                  GB=True)
plt.close()

cs = lambda r, T=T: compute_cs(r, T=T)

m2 = 1 ; M = m1 + m2 ; mu = (m1*m2)/M # m1 -> Mms, m2 -> Mwd

R2 = R_WD(m2)

print(f"Main Sequence Star Radius: {R1:.3f} [Rsun], White Dwarf Radius: {R2:.3f} [Rsun], Main Sequence Star Surface Temperature: {T(R1):.3f} [K].")

r0 = R1 - R2 ; phi0 = 0
vr0 = 0 ; vphi0 = np.sqrt((G * (M + lambda1*m2) / (r0**3)))
Timescale = np.sqrt((4*(np.pi**2)*(r0**3))/(G*M))
print(f"Gravitational Timescale: {Timescale:.5f} days")

max_t = 10000
t0 = 0 ; tf = max_t*Timescale ; h1 = 1e-2 ; h2 = 1e-3 ; sensitivity1 = 140 ; sensitivity2 = 4

t_RKF, r_RKF, phi_RKF, vr_RKF, vphi_RKF = RKF_system_4_cython(he_core_radius, 6*R2,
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
file_name = "06b - 09.pkl"
save_data_to_file(data_dict, folder_name, file_name)

t_DP, r_DP, phi_DP, vr_DP, vphi_DP = Dormand_Prince_system_4_cython(he_core_radius, 6*R2,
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
file_name = "06b - 10.pkl"
save_data_to_file(data_dict, folder_name, file_name)

x_RKF, y_RKF, x_DP, y_DP, x1_RKF, x2_RKF, y1_RKF, y2_RKF, x1_DP, x2_DP, y1_DP, y2_DP = \
get_x_y_coordinates(r_1=r_RKF, phi_1=phi_RKF, vr_1=vr_RKF, vphi_1=vphi_RKF,
                    r_2=r_DP, phi_2=phi_DP, vr_2=vr_DP, vphi_2=vphi_DP,
                    m1=m1, m2=m2)

v_RKF, v_DP = velocity(r_1=r_RKF, phi_1=phi_RKF, vr_1=vr_RKF, vphi_1=vphi_RKF,
                       r_2=r_DP, phi_2=phi_DP, vr_2=vr_DP, vphi_2=vphi_DP)

plot_orbital_separation(x_1=x_RKF, y_1=y_RKF,
                        x_2=x_DP, y_2=y_DP)
saver.save_last_figure(fig_folder) 
plt.close()

plot_two_bodies(x1_1=x1_RKF, y1_1=y1_RKF, x2_1=x2_RKF, y2_1=y2_RKF,
                x1_2=x1_DP, y1_2=y1_DP, x2_2=x2_DP, y2_2=y2_DP)
saver.save_last_figure(fig_folder)
plt.close()

E_RKF, E_DP = energy_tidal(r_1=r_RKF, phi_1=phi_RKF, vr_1=vr_RKF, vphi_1=vphi_RKF,
                           r_2=r_DP, phi_2=phi_DP, vr_2=vr_DP, vphi_2=vphi_DP,
                           G=G, m1=m1, m2=m2, lambda1=lambda1)

t_e1, t_e2, t_phi_max_RKF, t_phi_min_RKF, t_phi_max_DP, t_phi_min_DP, phi_max_DP, phi_min_DP, phi_max_RKF, phi_min_RKF, e_DP, e_RKF, \
trp_RKF, te_RKF, rp_RKF, e_dot_RKF, rp_dot_RKF, mean_e_RKF, mean_rp_RKF, trp_DP, te_DP, rp_DP, e_dot_DP, rp_dot_DP, mean_e_DP, mean_rp_DP = \
eccentricity(t_1=t_RKF, r_1=r_RKF, phi_1=phi_RKF, vr_1=vr_RKF, vphi_1=vphi_RKF,
             t_2=t_DP, r_2=r_DP, phi_2=phi_DP, vr_2=vr_DP, vphi_2=vphi_DP,
             max_t1=t_RKF[-1], max_t2=t_DP[-1])

plot_precessions(te_1=te_RKF, te_2=te_DP, trp_1=trp_RKF, trp_2=trp_DP,
                     e_dot_1=e_dot_RKF, e_dot_2=e_dot_DP, rp_dot_1=rp_dot_RKF, rp_dot_2=rp_dot_DP)
saver.save_last_figure(fig_folder) 
plt.close()

time_plots(t_e1=t_e1, t_e2=t_e2,
           t_1=t_RKF, r_1=r_RKF, phi_1=phi_RKF, vr_1=vr_RKF, vphi_1=vphi_RKF, E_1=E_RKF, e_1=e_RKF,
           t_2=t_DP, r_2=r_DP, phi_2=phi_DP, vr_2=vr_DP, vphi_2=vphi_DP, E_2=E_DP, e_2=e_DP)
saver.save_last_figure(fig_folder)
plt.close()

time_velocity_plots(t_1=t_RKF, r_1=r_RKF, phi_1=phi_RKF, vr_1=vr_RKF, vphi_1=vphi_RKF, E_1=E_RKF, e_1=e_RKF, v_1=v_RKF,
                    t_2=t_DP, r_2=r_DP, phi_2=phi_DP, vr_2=vr_DP, vphi_2=vphi_DP, E_2=E_DP, e_2=e_DP, v_2=v_DP)
saver.save_last_figure(fig_folder)
plt.close()

angle_plots(t_phi_min_1=t_phi_min_RKF, t_phi_max_1=t_phi_max_RKF,
            t_phi_min_2=t_phi_min_DP, t_phi_max_2=t_phi_max_DP,
            phi_max_1=phi_max_RKF, phi_min_1=phi_min_RKF,
            phi_max_2=phi_max_DP, phi_min_2=phi_min_DP)
saver.save_last_figure(fig_folder)
plt.close()

E_dot_DP, E_dot_RKF = dEdt_tidal(t1=t_DP, r1=r_DP, E1=E_DP, t2=t_RKF, r2=r_RKF, E2=E_RKF)

plot_E_dot_num(r1=r_DP, r2=r_RKF, dEdt1=E_dot_DP, dEdt2=E_dot_RKF, sensitivity=1e-1, min_r=25)
saver.save_last_figure(fig_folder)
plt.close()

plot_F_tidal(t1=t_DP, r1=r_DP, phi1=phi_DP, vr1=vr_DP, vphi1=vphi_DP,
             t2=t_RKF, r2=r_RKF, phi2=phi_RKF, vr2=vr_RKF, vphi2=vphi_RKF,
             F_tidal=F_tidal, m=m, Mwd=m2, MMS=m1, RMS=R1, n=1.5)
saver.save_last_figure(fig_folder)
plt.close()

end_time = time.time()

print(f"Total runtime: {end_time - start_time:.4f} seconds")

# -----------------------------------------------------------------------------------------
# End of code.
# -----------------------------------------------------------------------------------------