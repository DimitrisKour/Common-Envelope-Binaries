from waveforms import *
from internal_structure import *
from utils import *

# Saves figures for MS - WD binaries.
saver = FigureSaver()
folder_name = "04a-Results" # Orbits are saved here.
fig_folder = "04a-Waveforms" # Figures will be saved here.

# -----------------------------------------------------------------------------------------
# Solution 01a: Initial conditions for circular Keplerian orbit - M_{MS}=1.0.
# -----------------------------------------------------------------------------------------

index = 299
filename1 = "one_solar_mass/trimmed_history.data"
filename2 = "one_solar_mass/profile9.data"

star_age, m1, R1, he_core_mass, he_core_radius, m, dmdr, rho, T, P = internal_structure(filename1=filename1,
                                                                               filename2=filename2,
                                                                               index=index)
plt.close()

m2 = 1.0 ; M = m1 + m2 ; mu = (m1*m2)/M # m1 -> Mms, m2 -> Mwd

R2 = R_WD(m2)

file_name = "04a - 01.pkl"
t_RKF, r_RKF, phi_RKF, vr_RKF, vphi_RKF = load_data_from_file(folder_name, file_name)

file_name = "04a - 02.pkl"
t_DP, r_DP, phi_DP, vr_DP, vphi_DP = load_data_from_file(folder_name, file_name)

t_RKF, hpt_RKF, hxt_RKF, f_RKF, hpf_RKF, hxf_RKF = h(t_RKF, r_RKF, phi_RKF, vr_RKF, vphi_RKF, m1, m2, d=10, phi_n=0, theta_n=np.pi/2)
t_DP, hpt_DP, hxt_DP, f_DP, hpf_DP, hxf_DP = h(t_DP, r_DP, phi_DP, vr_DP, vphi_DP, m1, m2, d=10, phi_n=0, theta_n=np.pi/2)

plot_ht(t_RKF, hpt_RKF, hxt_RKF, method="RKF", log=False)
saver.save_last_figure(fig_folder) 
plt.close()

plot_ht(t_DP, hpt_DP, hxt_DP, method="DP", log=False)
saver.save_last_figure(fig_folder) 
plt.close()

plot_hf_loglog(f_RKF, hpf_RKF, hxf_RKF, method="RKF")
saver.save_last_figure(fig_folder) 
plt.close()

plot_hf_loglog(f_DP, hpf_DP, hxf_DP, method="DP")
saver.save_last_figure(fig_folder) 
plt.close()

# -----------------------------------------------------------------------------------------
# Solution 01a: Initial eccentricity e = 0.2 - M_{MS}=1.0.
# -----------------------------------------------------------------------------------------

file_name = "04a - 03.pkl"
t_RKF, r_RKF, phi_RKF, vr_RKF, vphi_RKF = load_data_from_file(folder_name, file_name)

file_name = "04a - 04.pkl"
t_DP, r_DP, phi_DP, vr_DP, vphi_DP = load_data_from_file(folder_name, file_name)

t_RKF, hpt_RKF, hxt_RKF, f_RKF, hpf_RKF, hxf_RKF = h(t_RKF, r_RKF, phi_RKF, vr_RKF, vphi_RKF, m1, m2, d=10, phi_n=0, theta_n=np.pi/2)
t_DP, hpt_DP, hxt_DP, f_DP, hpf_DP, hxf_DP = h(t_DP, r_DP, phi_DP, vr_DP, vphi_DP, m1, m2, d=10, phi_n=0, theta_n=np.pi/2)

plot_ht(t_RKF, hpt_RKF, hxt_RKF, method="RKF")
saver.save_last_figure(fig_folder) 
plt.close()

plot_ht(t_DP, hpt_DP, hxt_DP, method="DP")
saver.save_last_figure(fig_folder) 
plt.close()

plot_hf_loglog(f_RKF, hpf_RKF, hxf_RKF, method="RKF")
saver.save_last_figure(fig_folder) 
plt.close()

plot_hf_loglog(f_DP, hpf_DP, hxf_DP, method="DP")
saver.save_last_figure(fig_folder) 
plt.close()

# -----------------------------------------------------------------------------------------
# Solution 02a: Initial conditions for circular Keplerian orbit - M_{MS}=3.0.
# -----------------------------------------------------------------------------------------

index = 249
filename1 = "three_solar_mass/trimmed_history.data"
filename2 = "three_solar_mass/profile6.data"

star_age, m1, R1, he_core_mass, he_core_radius, m, dmdr, rho, T, P = internal_structure(filename1=filename1,
                                                                               filename2=filename2,
                                                                               index=index)
plt.close()

m2 = 1.0 ; M = m1 + m2 ; mu = (m1*m2)/M # m1 -> Mms, m2 -> Mwd

R2 = R_WD(m2)

file_name = "04a - 05.pkl"
t_RKF, r_RKF, phi_RKF, vr_RKF, vphi_RKF = load_data_from_file(folder_name, file_name)

file_name = "04a - 06.pkl"
t_DP, r_DP, phi_DP, vr_DP, vphi_DP = load_data_from_file(folder_name, file_name)

t_RKF, hpt_RKF, hxt_RKF, f_RKF, hpf_RKF, hxf_RKF = h(t_RKF, r_RKF, phi_RKF, vr_RKF, vphi_RKF, m1, m2, d=10, phi_n=0, theta_n=np.pi/2)
t_DP, hpt_DP, hxt_DP, f_DP, hpf_DP, hxf_DP = h(t_DP, r_DP, phi_DP, vr_DP, vphi_DP, m1, m2, d=10, phi_n=0, theta_n=np.pi/2)

plot_ht(t_RKF, hpt_RKF, hxt_RKF, method="RKF")
saver.save_last_figure(fig_folder) 
plt.close()

plot_ht(t_DP, hpt_DP, hxt_DP, method="DP")
saver.save_last_figure(fig_folder) 
plt.close()

plot_hf_loglog(f_RKF, hpf_RKF, hxf_RKF, method="RKF")
saver.save_last_figure(fig_folder) 
plt.close()

plot_hf_loglog(f_DP, hpf_DP, hxf_DP, method="DP")
saver.save_last_figure(fig_folder) 
plt.close()

# -----------------------------------------------------------------------------------------
# Solution 03a: Initial conditions for circular Keplerian orbit - M_{MS}=5.0.
# -----------------------------------------------------------------------------------------

index = 249
filename1 = "five_solar_mass/trimmed_history.data"
filename2 = "five_solar_mass/profile6.data"

star_age, m1, R1, he_core_mass, he_core_radius, m, dmdr, rho, T, P = internal_structure(filename1=filename1,
                                                                               filename2=filename2,
                                                                               index=index)
plt.close()

m2 = 1.0 ; M = m1 + m2 ; mu = (m1*m2)/M # m1 -> Mms, m2 -> Mwd

R2 = R_WD(m2)

file_name = "04a - 07.pkl"
t_RKF, r_RKF, phi_RKF, vr_RKF, vphi_RKF = load_data_from_file(folder_name, file_name)

file_name = "04a - 08.pkl"
t_DP, r_DP, phi_DP, vr_DP, vphi_DP = load_data_from_file(folder_name, file_name)

t_RKF, hpt_RKF, hxt_RKF, f_RKF, hpf_RKF, hxf_RKF = h(t_RKF, r_RKF, phi_RKF, vr_RKF, vphi_RKF, m1, m2, d=10, phi_n=0, theta_n=np.pi/2)
t_DP, hpt_DP, hxt_DP, f_DP, hpf_DP, hxf_DP = h(t_DP, r_DP, phi_DP, vr_DP, vphi_DP, m1, m2, d=10, phi_n=0, theta_n=np.pi/2)

plot_ht(t_RKF, hpt_RKF, hxt_RKF, method="RKF")
saver.save_last_figure(fig_folder) 
plt.close()

plot_ht(t_DP, hpt_DP, hxt_DP, method="DP")
saver.save_last_figure(fig_folder) 
plt.close()

plot_hf_loglog(f_RKF, hpf_RKF, hxf_RKF, method="RKF")
saver.save_last_figure(fig_folder) 
plt.close()

plot_hf_loglog(f_DP, hpf_DP, hxf_DP, method="DP")
saver.save_last_figure(fig_folder) 
plt.close()

# -----------------------------------------------------------------------------------------
# Solution 04a: Initial conditions for circular Keplerian orbit - M_{MS}=10.0.
# -----------------------------------------------------------------------------------------

index = 274
filename1 = "ten_solar_mass/trimmed_history.data"
filename2 = "ten_solar_mass/profile13.data"

star_age, m1, R1, he_core_mass, he_core_radius, m, dmdr, rho, T, P = internal_structure(filename1=filename1,
                                                                               filename2=filename2,
                                                                               index=index)
plt.close()

m2 = 1.0 ; M = m1 + m2 ; mu = (m1*m2)/M # m1 -> Mms, m2 -> Mwd

R2 = R_WD(m2)

file_name = "04a - 09.pkl"
t_RKF, r_RKF, phi_RKF, vr_RKF, vphi_RKF = load_data_from_file(folder_name, file_name)

file_name = "04a - 10.pkl"
t_DP, r_DP, phi_DP, vr_DP, vphi_DP = load_data_from_file(folder_name, file_name)

t_RKF, hpt_RKF, hxt_RKF, f_RKF, hpf_RKF, hxf_RKF = h(t_RKF, r_RKF, phi_RKF, vr_RKF, vphi_RKF, m1, m2, d=10, phi_n=0, theta_n=np.pi/2)
t_DP, hpt_DP, hxt_DP, f_DP, hpf_DP, hxf_DP = h(t_DP, r_DP, phi_DP, vr_DP, vphi_DP, m1, m2, d=10, phi_n=0, theta_n=np.pi/2)

plot_ht(t_RKF, hpt_RKF, hxt_RKF, method="RKF")
saver.save_last_figure(fig_folder) 
plt.close()

plot_ht(t_DP, hpt_DP, hxt_DP, method="DP")
saver.save_last_figure(fig_folder) 
plt.close()

plot_hf_loglog(f_RKF, hpf_RKF, hxf_RKF, method="RKF")
saver.save_last_figure(fig_folder) 
plt.close()

plot_hf_loglog(f_DP, hpf_DP, hxf_DP, method="DP")
saver.save_last_figure(fig_folder) 
plt.close()

# Saves figures for RG - WD binaries.
saver = FigureSaver()
folder_name = "04b-Results" # Orbits are saved here.
fig_folder = "04b-Waveforms" # Figures will be saved here.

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

m2 = 1.0 ; M = m1 + m2 ; mu = (m1*m2)/M # m1 -> Mms, m2 -> Mwd

R2 = R_WD(m2)

file_name = "04b - 01.pkl"
t_RKF, r_RKF, phi_RKF, vr_RKF, vphi_RKF = load_data_from_file(folder_name, file_name)

file_name = "04b - 02.pkl"
t_DP, r_DP, phi_DP, vr_DP, vphi_DP = load_data_from_file(folder_name, file_name)

t_RKF, hpt_RKF, hxt_RKF, f_RKF, hpf_RKF, hxf_RKF = h(t_RKF, r_RKF, phi_RKF, vr_RKF, vphi_RKF, m1, m2, d=10, phi_n=0, theta_n=np.pi/2)
t_DP, hpt_DP, hxt_DP, f_DP, hpf_DP, hxf_DP = h(t_DP, r_DP, phi_DP, vr_DP, vphi_DP, m1, m2, d=10, phi_n=0, theta_n=np.pi/2)

plot_ht(t_RKF, hpt_RKF, hxt_RKF, method="RKF")
saver.save_last_figure(fig_folder) 
plt.close()

plot_ht(t_DP, hpt_DP, hxt_DP, method="DP")
saver.save_last_figure(fig_folder) 
plt.close()

plot_hf_loglog(f_RKF, hpf_RKF, hxf_RKF, method="RKF")
saver.save_last_figure(fig_folder) 
plt.close()

plot_hf_loglog(f_DP, hpf_DP, hxf_DP, method="DP")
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

m2 = 1.0 ; M = m1 + m2 ; mu = (m1*m2)/M # m1 -> Mms, m2 -> Mwd

R2 = R_WD(m2)

file_name = "04b - 03.pkl"
t_RKF, r_RKF, phi_RKF, vr_RKF, vphi_RKF = load_data_from_file(folder_name, file_name)

file_name = "04b - 04.pkl"
t_DP, r_DP, phi_DP, vr_DP, vphi_DP = load_data_from_file(folder_name, file_name)

t_RKF, hpt_RKF, hxt_RKF, f_RKF, hpf_RKF, hxf_RKF = h(t_RKF, r_RKF, phi_RKF, vr_RKF, vphi_RKF, m1, m2, d=10, phi_n=0, theta_n=np.pi/2)
t_DP, hpt_DP, hxt_DP, f_DP, hpf_DP, hxf_DP = h(t_DP, r_DP, phi_DP, vr_DP, vphi_DP, m1, m2, d=10, phi_n=0, theta_n=np.pi/2)

plot_ht(t_RKF, hpt_RKF, hxt_RKF, method="RKF")
saver.save_last_figure(fig_folder) 
plt.close()

plot_ht(t_DP, hpt_DP, hxt_DP, method="DP")
saver.save_last_figure(fig_folder) 
plt.close()

plot_hf_loglog(f_RKF, hpf_RKF, hxf_RKF, method="RKF")
saver.save_last_figure(fig_folder) 
plt.close()

plot_hf_loglog(f_DP, hpf_DP, hxf_DP, method="DP")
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

m2 = 1.0 ; M = m1 + m2 ; mu = (m1*m2)/M # m1 -> Mms, m2 -> Mwd

R2 = R_WD(m2)

file_name = "04b - 05.pkl"
t_RKF, r_RKF, phi_RKF, vr_RKF, vphi_RKF = load_data_from_file(folder_name, file_name)

file_name = "04b - 06.pkl"
t_DP, r_DP, phi_DP, vr_DP, vphi_DP = load_data_from_file(folder_name, file_name)

t_RKF, hpt_RKF, hxt_RKF, f_RKF, hpf_RKF, hxf_RKF = h(t_RKF, r_RKF, phi_RKF, vr_RKF, vphi_RKF, m1, m2, d=10, phi_n=0, theta_n=np.pi/2)
t_DP, hpt_DP, hxt_DP, f_DP, hpf_DP, hxf_DP = h(t_DP, r_DP, phi_DP, vr_DP, vphi_DP, m1, m2, d=10, phi_n=0, theta_n=np.pi/2)

plot_ht(t_RKF, hpt_RKF, hxt_RKF, method="RKF")
saver.save_last_figure(fig_folder) 
plt.close()

plot_ht(t_DP, hpt_DP, hxt_DP, method="DP")
saver.save_last_figure(fig_folder) 
plt.close()

plot_hf_loglog(f_RKF, hpf_RKF, hxf_RKF, method="RKF")
saver.save_last_figure(fig_folder) 
plt.close()

plot_hf_loglog(f_DP, hpf_DP, hxf_DP, method="DP")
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

m2 = 1 ; M = m1 + m2 ; mu = (m1*m2)/M # m1 -> Mms, m2 -> Mwd

R2 = R_WD(m2)

file_name = "04b - 07.pkl"
t_RKF, r_RKF, phi_RKF, vr_RKF, vphi_RKF = load_data_from_file(folder_name, file_name)

file_name = "04b - 08.pkl"
t_DP, r_DP, phi_DP, vr_DP, vphi_DP = load_data_from_file(folder_name, file_name)

t_RKF, hpt_RKF, hxt_RKF, f_RKF, hpf_RKF, hxf_RKF = h(t_RKF, r_RKF, phi_RKF, vr_RKF, vphi_RKF, m1, m2, d=10, phi_n=0, theta_n=np.pi/2)
t_DP, hpt_DP, hxt_DP, f_DP, hpf_DP, hxf_DP = h(t_DP, r_DP, phi_DP, vr_DP, vphi_DP, m1, m2, d=10, phi_n=0, theta_n=np.pi/2)

plot_ht(t_RKF, hpt_RKF, hxt_RKF, method="RKF")
saver.save_last_figure(fig_folder) 
plt.close()

plot_ht(t_DP, hpt_DP, hxt_DP, method="DP")
saver.save_last_figure(fig_folder) 
plt.close()

plot_hf_loglog(f_RKF, hpf_RKF, hxf_RKF, method="RKF")
saver.save_last_figure(fig_folder) 
plt.close()

plot_hf_loglog(f_DP, hpf_DP, hxf_DP, method="DP")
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

m2 = 0.6 ; M = m1 + m2 ; mu = (m1*m2)/M # m1 -> Mms, m2 -> Mwd

R2 = R_WD(m2)

file_name = "04b - 09.pkl"
t_RKF, r_RKF, phi_RKF, vr_RKF, vphi_RKF = load_data_from_file(folder_name, file_name)

file_name = "04b - 10.pkl"
t_DP, r_DP, phi_DP, vr_DP, vphi_DP = load_data_from_file(folder_name, file_name)

t_RKF, hpt_RKF, hxt_RKF, f_RKF, hpf_RKF, hxf_RKF = h(t_RKF, r_RKF, phi_RKF, vr_RKF, vphi_RKF, m1, m2, d=10, phi_n=0, theta_n=np.pi/2)
t_DP, hpt_DP, hxt_DP, f_DP, hpf_DP, hxf_DP = h(t_DP, r_DP, phi_DP, vr_DP, vphi_DP, m1, m2, d=10, phi_n=0, theta_n=np.pi/2)

plot_ht(t_RKF, hpt_RKF, hxt_RKF, method="RKF")
saver.save_last_figure(fig_folder) 
plt.close()

plot_ht(t_DP, hpt_DP, hxt_DP, method="DP")
saver.save_last_figure(fig_folder) 
plt.close()

plot_hf_loglog(f_RKF, hpf_RKF, hxf_RKF, method="RKF")
saver.save_last_figure(fig_folder) 
plt.close()

plot_hf_loglog(f_DP, hpf_DP, hxf_DP, method="DP")
saver.save_last_figure(fig_folder) 
plt.close()

# -----------------------------------------------------------------------------------------
# End of code.
# -----------------------------------------------------------------------------------------