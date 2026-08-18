from internal_structure import *
from utils import *
from tidal import *
from light import *

start_time = time.time()

# Necessary initializations to save figures automatically.
saver = FigureSaver()
fig_folder = "Light_d-Results"
# Folder to save orbits.
folder_name = "Light_d-Results"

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
        return r*(vphi**2) - G*(m(r) + m2)/(r**2) - lambda1*G*m2/(r**(2)) - F(r, phi, vr, vphi, GB=GB)*vr
    else:
        return r*(vphi**2) - G*M/(r**2) - 6*lambda1*G*m2*(R1**5)*(r**(-7))

def f4(t, r, phi, vr, vphi, GB=False):
    # \dot{v}_{\phi}
    if r < R1:
        return -2*(vr/r)*vphi - F(r, phi, vr, vphi, GB=GB)*vphi   
    else:
        return -2*(vr/r)*vphi

print(f"Tidal number k_2 for n = 1.5: {k2_}")
print(f"Tidal number λ_1 for n = 1.5: {lambda1}")

gamma = 5/3

def cs(r):
    return np.sqrt(gamma*k_B*T(r)/m_p)

# -----------------------------------------------------------------------------------------
# Solution 01: Initial conditions for circular Keplerian orbit - M_{GB}=0.5.
# -----------------------------------------------------------------------------------------

index = 1599
filename1 = "half_solar_mass/trimmed_history.data"
filename2 = "half_solar_mass/profile35.data"

star_age, m1, R1, he_core_mass, he_core_radius, m, dmdr, rho, T, P = internal_structure(filename1=filename1,
                                                                                  filename2=filename2,
                                                                                  index=index,
                                                                                  GB=True)
plt.close()

cs = lambda r, T=T: compute_cs(r, T=T)

m2 = 0.5 ; M = m1 + m2 ; mu = (m1*m2)/M # m1 -> Mms, m2 -> Mwd

R2 = R_WD(m2)

print(f"Main Sequence Star Radius: {R1:.3f} [Rsun], White Dwarf Radius: {R2:.3f} [Rsun], Main Sequence Star Surface Temperature: {T(R1):.3f} [K].")

r0 = R1 - R2 ; phi0 = 0
vr0 = 0 ; vphi0 = np.sqrt((G * (M + lambda1*m2) / (r0**3)))
Timescale = np.sqrt((4*(np.pi**2)*(r0**3))/(G*M))
print(f"Gravitational Timescale: {Timescale:.5f} days")

max_t = 10000
t0 = 0 ; tf = max_t*Timescale ; h1 = 1e-2 ; h2 = 1e-3 ; sensitivity1 = R1 - 0.2 ; sensitivity2 = 1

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
file_name = "light_d - 01.pkl"
save_data_to_file(data_dict, folder_name, file_name)

x_DP, y_DP = get_x_y_coordinates_simple(r_DP, phi_DP)

plot_orbital_separation_simple(x_DP, y_DP)
saver.save_last_figure(fig_folder)
plt.close()

# -----------------------------------------------------------------------------------------
# Solution 02: Initial conditions for circular Keplerian orbit - M_{GB}=1.0.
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

m2 = 0.5 ; M = m1 + m2 ; mu = (m1*m2)/M # m1 -> Mms, m2 -> Mwd

R2 = R_WD(m2)

print(f"Main Sequence Star Radius: {R1:.3f} [Rsun], White Dwarf Radius: {R2:.3f} [Rsun], Main Sequence Star Surface Temperature: {T(R1):.3f} [K].")

r0 = R1 - R2 ; phi0 = 0
vr0 = 0 ; vphi0 = np.sqrt((G * (M + lambda1*m2) / (r0**3)))
Timescale = np.sqrt((4*(np.pi**2)*(r0**3))/(G*M))
print(f"Gravitational Timescale: {Timescale:.5f} days")

max_t = 10000
t0 = 0 ; tf = max_t*Timescale ; h1 = 1e-2 ; h2 = 1e-3 ; sensitivity1 = R1 - 0.2 ; sensitivity2 = 1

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
file_name = "light_d - 02.pkl"
save_data_to_file(data_dict, folder_name, file_name)

x_DP, y_DP = get_x_y_coordinates_simple(r_DP, phi_DP)

plot_orbital_separation_simple(x_DP, y_DP)
saver.save_last_figure(fig_folder)
plt.close()

# -----------------------------------------------------------------------------------------
# Solution 03: Initial conditions for circular Keplerian orbit - M_{GB}=3.0.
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

m2 = 0.5 ; M = m1 + m2 ; mu = (m1*m2)/M # m1 -> Mms, m2 -> Mwd

R2 = R_WD(m2)

print(f"Main Sequence Star Radius: {R1:.3f} [Rsun], White Dwarf Radius: {R2:.3f} [Rsun], Main Sequence Star Surface Temperature: {T(R1):.3f} [K].")

r0 = R1 - R2 ; phi0 = 0
vr0 = 0 ; vphi0 = np.sqrt((G * (M + lambda1*m2) / (r0**3)))
Timescale = np.sqrt((4*(np.pi**2)*(r0**3))/(G*M))
print(f"Gravitational Timescale: {Timescale:.5f} days")

max_t = 10000
t0 = 0 ; tf = max_t*Timescale ; h1 = 1e-2 ; h2 = 1e-3 ; sensitivity1 = R1 ; sensitivity2 = 1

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
file_name = "light_d - 03.pkl"
save_data_to_file(data_dict, folder_name, file_name)

x_DP, y_DP = get_x_y_coordinates_simple(r_DP, phi_DP)

plot_orbital_separation_simple(x_DP, y_DP)
saver.save_last_figure(fig_folder)
plt.close()

# -----------------------------------------------------------------------------------------
# Solution 04: Initial conditions for circular Keplerian orbit - M_{GB}=5.0.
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

m2 = 0.5 ; M = m1 + m2 ; mu = (m1*m2)/M # m1 -> Mms, m2 -> Mwd

R2 = R_WD(m2)

print(f"Main Sequence Star Radius: {R1:.3f} [Rsun], White Dwarf Radius: {R2:.3f} [Rsun], Main Sequence Star Surface Temperature: {T(R1):.3f} [K].")

r0 = R1 - R2 ; phi0 = 0
vr0 = 0 ; vphi0 = np.sqrt((G * (M + lambda1*m2) / (r0**3)))
Timescale = np.sqrt((4*(np.pi**2)*(r0**3))/(G*M))
print(f"Gravitational Timescale: {Timescale:.5f} days")

max_t = 10000
t0 = 0 ; tf = max_t*Timescale ; h1 = 1e-2 ; h2 = 1e-3 ; sensitivity1 = 49.5 ; sensitivity2 = 5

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
file_name = "light_d - 04.pkl"
save_data_to_file(data_dict, folder_name, file_name)

x_DP, y_DP = get_x_y_coordinates_simple(r_DP, phi_DP)

plot_orbital_separation_simple(x_DP, y_DP)
saver.save_last_figure(fig_folder)
plt.close()

# -----------------------------------------------------------------------------------------
# Solution 05: Initial conditions for circular Keplerian orbit - M_{GB}=10.0.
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

m2 = 0.5 ; M = m1 + m2 ; mu = (m1*m2)/M # m1 -> Mms, m2 -> Mwd

R2 = R_WD(m2)

print(f"Main Sequence Star Radius: {R1:.3f} [Rsun], White Dwarf Radius: {R2:.3f} [Rsun], Main Sequence Star Surface Temperature: {T(R1):.3f} [K].")

r0 = R1 - R2 ; phi0 = 0
vr0 = 0 ; vphi0 = np.sqrt((G * (M + lambda1*m2) / (r0**3)))
Timescale = np.sqrt((4*(np.pi**2)*(r0**3))/(G*M))
print(f"Gravitational Timescale: {Timescale:.5f} days")

max_t = 10000
t0 = 0 ; tf = max_t*Timescale ; h1 = 1e-2 ; h2 = 1e-3 ; sensitivity1 = 145 ; sensitivity2 = 10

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
file_name = "light_d - 05.pkl"
save_data_to_file(data_dict, folder_name, file_name)

x_DP, y_DP = get_x_y_coordinates_simple(r_DP, phi_DP)

plot_orbital_separation_simple(x_DP, y_DP)
saver.save_last_figure(fig_folder)
plt.close()

end_time = time.time()

print(f"Total runtime: {end_time - start_time:.4f} seconds")

# -----------------------------------------------------------------------------------------
# End of code.
# -----------------------------------------------------------------------------------------