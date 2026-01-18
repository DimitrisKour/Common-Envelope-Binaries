from waveforms import *
from internal_structure import *
from utils import *
from light import *

d = 7

# -----------------------------------------------------------------------------------------
# MS - WD binaries.
# -----------------------------------------------------------------------------------------

saver = FigureSaver()
folder_name = "Light_b-Results" # Orbits are saved here.
fig_folder = "Light_b-Waveforms" # Figures will be saved here.

M_chirp = []

# -----------------------------------------------------------------------------------------
# Solution 01: Initial conditions for circular Keplerian orbit - M_{MS}=0.5.
# -----------------------------------------------------------------------------------------

index = 299
filename1 = "half_solar_mass/trimmed_history.data"
filename2 = "half_solar_mass/profile9.data"

star_age, m1, R1, he_core_mass, he_core_radius, m, dmdr, rho, T, P = internal_structure(filename1=filename1,
                                                                                  filename2=filename2,
                                                                                  index=index)
plt.close()

m2 = 0.5 ; M = m1 + m2 ; mu = (m1*m2)/M # m1 -> Mms, m2 -> Mwd

R2 = R_WD(m2)

file_name = "light_b - 01.pkl"
t_DP, r_DP, phi_DP, vr_DP, vphi_DP = load_data_from_file(folder_name, file_name)
t_1, hpt_1, hxt_1, f_1, hpf_1, hxf_1 = h(t_DP, r_DP, phi_DP, vr_DP, vphi_DP, m1, m2, d=d, phi_n=0, theta_n=np.pi/2)

plot_ht(t_1, hpt_1, hxt_1, mu=mu, M=M, log=False)
saver.save_last_figure(fig_folder) 
plt.close()

snr1 = SNR(f_1, hpf_1, hxf_1, d=d)
M_chirp.append((mu**(3/5)) * (M**(2/5)))

# -----------------------------------------------------------------------------------------
# Solution 02: Initial conditions for circular Keplerian orbit - M_{MS}=1.0.
# -----------------------------------------------------------------------------------------

index = 299
filename1 = "one_solar_mass/trimmed_history.data"
filename2 = "one_solar_mass/profile9.data"

star_age, m1, R1, he_core_mass, he_core_radius, m, dmdr, rho, T, P = internal_structure(filename1=filename1,
                                                                               filename2=filename2,
                                                                               index=index)
plt.close()

m2 = 0.5 ; M = m1 + m2 ; mu = (m1*m2)/M # m1 -> Mms, m2 -> Mwd

R2 = R_WD(m2)

file_name = "light_b - 02.pkl"
t_DP, r_DP, phi_DP, vr_DP, vphi_DP = load_data_from_file(folder_name, file_name)
t_2, hpt_2, hxt_2, f_2, hpf_2, hxf_2 = h(t_DP, r_DP, phi_DP, vr_DP, vphi_DP, m1, m2, d=d, phi_n=0, theta_n=np.pi/2)

plot_ht(t_2, hpt_2, hxt_2, mu=mu, M=M, log=False)
saver.save_last_figure(fig_folder) 
plt.close()

snr2 = SNR(f_2, hpf_2, hxf_2, d=d)

M_chirp.append((mu**(3/5)) * (M**(2/5)))

# -----------------------------------------------------------------------------------------
# Solution 03: Initial conditions for circular Keplerian orbit - M_{MS}=3.0.
# -----------------------------------------------------------------------------------------

index = 249
filename1 = "three_solar_mass/trimmed_history.data"
filename2 = "three_solar_mass/profile6.data"

star_age, m1, R1, he_core_mass, he_core_radius, m, dmdr, rho, T, P = internal_structure(filename1=filename1,
                                                                               filename2=filename2,
                                                                               index=index)
plt.close()

m2 = 0.5 ; M = m1 + m2 ; mu = (m1*m2)/M # m1 -> Mms, m2 -> Mwd

R2 = R_WD(m2)

file_name = "light_b - 03.pkl"
t_DP, r_DP, phi_DP, vr_DP, vphi_DP = load_data_from_file(folder_name, file_name)

t_3, hpt_3, hxt_3, f_3, hpf_3, hxf_3 = h(t_DP, r_DP, phi_DP, vr_DP, vphi_DP, m1, m2, d=d, phi_n=0, theta_n=np.pi/2)

plot_ht(t_3, hpt_3, hxt_3, mu=mu, M=M, log=False)
saver.save_last_figure(fig_folder) 
plt.close()

snr3 = SNR(f_3, hpf_3, hxf_3, d=d)


M_chirp.append((mu**(3/5)) * (M**(2/5)))

# -----------------------------------------------------------------------------------------
# Solution 04: Initial conditions for circular Keplerian orbit - M_{MS}=5.0.
# -----------------------------------------------------------------------------------------

index = 249
filename1 = "five_solar_mass/trimmed_history.data"
filename2 = "five_solar_mass/profile6.data"

star_age, m1, R1, he_core_mass, he_core_radius, m, dmdr, rho, T, P = internal_structure(filename1=filename1,
                                                                               filename2=filename2,
                                                                               index=index)
plt.close()

m2 = 0.5 ; M = m1 + m2 ; mu = (m1*m2)/M # m1 -> Mms, m2 -> Mwd

R2 = R_WD(m2)

file_name = "light_b - 04.pkl"
t_DP, r_DP, phi_DP, vr_DP, vphi_DP = load_data_from_file(folder_name, file_name)

t_4, hpt_4, hxt_4, f_4, hpf_4, hxf_4 = h(t_DP, r_DP, phi_DP, vr_DP, vphi_DP, m1, m2, d=d, phi_n=0, theta_n=np.pi/2)

plot_ht(t_4, hpt_4, hxt_4, mu=mu, M=M, log=False)
saver.save_last_figure(fig_folder) 
plt.close()

snr4 = SNR(f_4, hpf_4, hxf_4, d=d)

M_chirp.append((mu**(3/5)) * (M**(2/5)))

# -----------------------------------------------------------------------------------------
# Solution 05: Initial conditions for circular Keplerian orbit - M_{MS}=10.0.
# -----------------------------------------------------------------------------------------

index = 274
filename1 = "ten_solar_mass/trimmed_history.data"
filename2 = "ten_solar_mass/profile13.data"

star_age, m1, R1, he_core_mass, he_core_radius, m, dmdr, rho, T, P = internal_structure(filename1=filename1,
                                                                               filename2=filename2,
                                                                               index=index)
plt.close()

m2 = 0.5 ; M = m1 + m2 ; mu = (m1*m2)/M # m1 -> Mms, m2 -> Mwd

R2 = R_WD(m2)

file_name = "light_b - 05.pkl"
t_DP, r_DP, phi_DP, vr_DP, vphi_DP = load_data_from_file(folder_name, file_name)

t_5, hpt_5, hxt_5, f_5, hpf_5, hxf_5 = h(t_DP, r_DP, phi_DP, vr_DP, vphi_DP, m1, m2, d=d, phi_n=0, theta_n=np.pi/2)

plot_ht(t_5, hpt_5, hxt_5, mu=mu, M=M, log=False)
saver.save_last_figure(fig_folder) 
plt.close()

snr5 = SNR(f_5, hpf_5, hxf_5, d=d)
M_chirp.append((mu**(3/5)) * (M**(2/5)))

Sensitivity_Curves_5(f_1, hpf_1, hxf_1,
                       f_2, hpf_2, hxf_2,
                       f_3, hpf_3, hxf_3,
                       f_4, hpf_4, hxf_4,
                       f_5, hpf_5, hxf_5,
                       M_chirp,
                       lim1=1e-5, lim2=1e-1, lim3=1e-26, lim4=1e-15)
saver.save_last_figure(fig_folder)
plt.close() 

# -----------------------------------------------------------------------------------------
# RGB - WD Binaries.
# -----------------------------------------------------------------------------------------

saver = FigureSaverSensitivity()
folder_name = "Light_d-Results"
fig_folder = "Light_d-Waveforms"

M_chirp = []

# -----------------------------------------------------------------------------------------
# Solution 01: Initial conditions for circular Keplerian orbit - M_{GB}=0.5.
# -----------------------------------------------------------------------------------------

index = 1599
filename1 = "half_solar_mass/trimmed_history.data"
filename2 = "half_solar_mass/profile35.data"

star_age, m1, R1, he_core_mass, he_core_radius, m, dmdr, rho, T, P = internal_structure(filename1=filename1,
                                                                                  filename2=filename2,
                                                                                  index=index)
plt.show()

m2 = 0.5 ; M = m1 + m2 ; mu = (m1*m2)/M # m1 -> Mms, m2 -> Mwd

R2 = R_WD(m2)

file_name = "light_d - 01.pkl"
t_DP, r_DP, phi_DP, vr_DP, vphi_DP = load_data_from_file(folder_name, file_name)

t_1, hpt_1, hxt_1, f_1, hpf_1, hxf_1 = h(t_DP, r_DP, phi_DP, vr_DP, vphi_DP, m1, m2, d=d, phi_n=0, theta_n=np.pi/2)

plot_ht(t_1, hpt_1, hxt_1, mu=mu, M=M, log=False)
saver.save_last_figure(fig_folder) 
plt.close()

snr1 = SNR(f_1, hpf_1, hxf_1, d=d)
M_chirp.append((mu**(3/5)) * (M**(2/5)))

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

m2 = 0.5 ; M = m1 + m2 ; mu = (m1*m2)/M # m1 -> Mms, m2 -> Mwd

R2 = R_WD(m2)

file_name = "light_d - 02.pkl"
t_DP, r_DP, phi_DP, vr_DP, vphi_DP = load_data_from_file(folder_name, file_name)

t_2, hpt_2, hxt_2, f_2, hpf_2, hxf_2 = h(t_DP, r_DP, phi_DP, vr_DP, vphi_DP, m1, m2, d=d, phi_n=0, theta_n=np.pi/2)

plot_ht(t_2, hpt_2, hxt_2, mu=mu, M=M, log=False)
saver.save_last_figure(fig_folder) 
plt.close()

snr2 = SNR(f_2, hpf_2, hxf_2, d=d)
M_chirp.append((mu**(3/5)) * (M**(2/5)))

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

m2 = 0.5 ; M = m1 + m2 ; mu = (m1*m2)/M # m1 -> Mms, m2 -> Mwd

R2 = R_WD(m2)

file_name = "light_d - 03.pkl"
t_DP, r_DP, phi_DP, vr_DP, vphi_DP = load_data_from_file(folder_name, file_name)

t_3, hpt_3, hxt_3, f_3, hpf_3, hxf_3 = h(t_DP, r_DP, phi_DP, vr_DP, vphi_DP, m1, m2, d=d, phi_n=0, theta_n=np.pi/2)

plot_ht(t_3, hpt_3, hxt_3, mu=mu, M=M, log=False)
saver.save_last_figure(fig_folder) 
plt.close()

snr3 = SNR(f_3, hpf_3, hxf_3, d=d)
M_chirp.append((mu**(3/5)) * (M**(2/5)))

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

m2 = 0.5 ; M = m1 + m2 ; mu = (m1*m2)/M # m1 -> Mms, m2 -> Mwd

R2 = R_WD(m2)

file_name = "light_d - 04.pkl"
t_DP, r_DP, phi_DP, vr_DP, vphi_DP = load_data_from_file(folder_name, file_name)

t_4, hpt_4, hxt_4, f_4, hpf_4, hxf_4 = h(t_DP, r_DP, phi_DP, vr_DP, vphi_DP, m1, m2, d=d, phi_n=0, theta_n=np.pi/2)

plot_ht(t_4, hpt_4, hxt_4, mu=mu, M=M, log=False)
saver.save_last_figure(fig_folder) 
plt.close()

snr4 = SNR(f_4, hpf_4, hxf_4, d=d)
M_chirp.append((mu**(3/5)) * (M**(2/5)))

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

m2 = 0.5 ; M = m1 + m2 ; mu = (m1*m2)/M # m1 -> Mms, m2 -> Mwd

R2 = R_WD(m2)

file_name = "light_d - 05.pkl"
t_DP, r_DP, phi_DP, vr_DP, vphi_DP = load_data_from_file(folder_name, file_name)

t_5, hpt_5, hxt_5, f_5, hpf_5, hxf_5 = h(t_DP, r_DP, phi_DP, vr_DP, vphi_DP, m1, m2, d=d, phi_n=0, theta_n=np.pi/2)

plot_ht(t_5, hpt_5, hxt_5, mu=mu, M=M, log=False)
saver.save_last_figure(fig_folder) 
plt.close()

snr5 = SNR(f_5, hpf_5, hxf_5, d=d)
M_chirp.append((mu**(3/5)) * (M**(2/5)))

# Sensitivity Curves

Sensitivity_Curves_5(f_1, hpf_1, hxf_1,
                       f_2, hpf_2, hxf_2,
                       f_3, hpf_3, hxf_3,
                       f_4, hpf_4, hxf_4,
                       f_5, hpf_5, hxf_5,
                       M_chirp,
                       lim1=1e-5, lim2=1e-1, lim3=1e-26, lim4=1e-15)
saver.save_last_figure(fig_folder)
plt.close()