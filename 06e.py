from waveforms import *
from internal_structure import *
from utils import *
from tidal import *

# Waveform comparisons between non-tidal and tidal interactions.

# time-step in seconds.
dt = 10

# store figures.

saver = FigureSaver()
fig_folder = "06c-Comparisons" 

# -----------------------------------------------------------------------------------------
# MS - WD binaries.
# -----------------------------------------------------------------------------------------

# -----------------------------------------------------------------------------------------
# Solution 01a: Initial conditions for circular Keplerian orbit - M_{MS}=1.0.
# -----------------------------------------------------------------------------------------s
folder_name = "04a-Results"

index = 299
filename1 = "one_solar_mass/trimmed_history.data"
filename2 = "one_solar_mass/profile9.data"

star_age, m1, R1, he_core_mass, he_core_radius, m, dmdr, rho, T, P = internal_structure(filename1=filename1,
                                                                               filename2=filename2,
                                                                               index=index)
plt.close()

m2 = 1.0 ; M = m1 + m2 ; mu = (m1*m2)/M # m1 -> Mms, m2 -> Mwd

R2 = R_WD(m2)

file_name = "04a - 02.pkl"
t_DP, r_DP, phi_DP, vr_DP, vphi_DP = load_data_from_file(folder_name, file_name)

t_DP_1, hpt_DP_1, hxt_DP_1, f_DP_1, hpf_DP_1, hxf_DP_1 = h(t_DP, r_DP, phi_DP, vr_DP, vphi_DP, m1, m2, d=10, phi_n=0, theta_n=np.pi/2, dt=dt)

# -----------------------------------------------------------------------------------------
# Including tides.
# -----------------------------------------------------------------------------------------
folder_name = "06a-Results" 

index = 299
filename1 = "one_solar_mass/trimmed_history.data"
filename2 = "one_solar_mass/profile9.data"

star_age, m1, R1, he_core_mass, he_core_radius, m, dmdr, rho, T, P = internal_structure(filename1=filename1,
                                                                               filename2=filename2,
                                                                               index=index)
plt.close()

m2 = 1.0 ; M = m1 + m2 ; mu = (m1*m2)/M # m1 -> Mms, m2 -> Mwd

R2 = R_WD(m2)

file_name = "06a - 02.pkl"
t_DP, r_DP, phi_DP, vr_DP, vphi_DP = load_data_from_file(folder_name, file_name)

t_DP_2, hpt_DP_2, hxt_DP_2, f_DP_2, hpf_DP_2, hxf_DP_2 = h(t_DP, r_DP, phi_DP, vr_DP, vphi_DP, m1, m2, d=10, phi_n=0, theta_n=np.pi/2, dt=dt)

plot_hf_loglog_comparison(f_DP_1, hpf_DP_1, hxf_DP_1,
                          f_DP_2, hpf_DP_2, hxf_DP_2,
                          mu, M, MS=True)
saver.save_last_figure(fig_folder) 
plt.close()

# -----------------------------------------------------------------------------------------
# Solution 02a: Initial conditions for circular Keplerian orbit - M_{MS}=3.0.
# -----------------------------------------------------------------------------------------
folder_name = "04a-Results"

index = 249
filename1 = "three_solar_mass/trimmed_history.data"
filename2 = "three_solar_mass/profile6.data"

star_age, m1, R1, he_core_mass, he_core_radius, m, dmdr, rho, T, P = internal_structure(filename1=filename1,
                                                                               filename2=filename2,
                                                                               index=index)
plt.close()

m2 = 1.0 ; M = m1 + m2 ; mu = (m1*m2)/M # m1 -> Mms, m2 -> Mwd

R2 = R_WD(m2)

file_name = "04a - 06.pkl"
t_DP, r_DP, phi_DP, vr_DP, vphi_DP = load_data_from_file(folder_name, file_name)

t_DP_1, hpt_DP_1, hxt_DP_1, f_DP_1, hpf_DP_1, hxf_DP_1 = h(t_DP, r_DP, phi_DP, vr_DP, vphi_DP, m1, m2, d=10, phi_n=0, theta_n=np.pi/2)

# -----------------------------------------------------------------------------------------
# Including tides.
# -----------------------------------------------------------------------------------------
folder_name = "06a-Results"

index = 249
filename1 = "three_solar_mass/trimmed_history.data"
filename2 = "three_solar_mass/profile6.data"

star_age, m1, R1, he_core_mass, he_core_radius, m, dmdr, rho, T, P = internal_structure(filename1=filename1,
                                                                               filename2=filename2,
                                                                               index=index)
plt.close()

m2 = 1.0 ; M = m1 + m2 ; mu = (m1*m2)/M # m1 -> Mms, m2 -> Mwd

R2 = R_WD(m2)

file_name = "06a - 04.pkl"
t_DP, r_DP, phi_DP, vr_DP, vphi_DP = load_data_from_file(folder_name, file_name)

t_DP_2, hpt_DP_2, hxt_DP_2, f_DP_2, hpf_DP_2, hxf_DP_2 = h(t_DP, r_DP, phi_DP, vr_DP, vphi_DP, m1, m2, d=10, phi_n=0, theta_n=np.pi/2, dt=dt)

plot_hf_loglog_comparison(f_DP_1, hpf_DP_1, hxf_DP_1,
                          f_DP_2, hpf_DP_2, hxf_DP_2,
                          mu, M, MS=True)
saver.save_last_figure(fig_folder) 
plt.close()

# -----------------------------------------------------------------------------------------
# Solution 03a: Initial conditions for circular Keplerian orbit - M_{MS}=5.0.
# -----------------------------------------------------------------------------------------
folder_name = "04a-Results"

index = 249
filename1 = "five_solar_mass/trimmed_history.data"
filename2 = "five_solar_mass/profile6.data"

star_age, m1, R1, he_core_mass, he_core_radius, m, dmdr, rho, T, P = internal_structure(filename1=filename1,
                                                                               filename2=filename2,
                                                                               index=index)
plt.close()

m2 = 1.0 ; M = m1 + m2 ; mu = (m1*m2)/M # m1 -> Mms, m2 -> Mwd

R2 = R_WD(m2)

file_name = "04a - 08.pkl"
t_DP, r_DP, phi_DP, vr_DP, vphi_DP = load_data_from_file(folder_name, file_name)

t_DP_1, hpt_DP_1, hxt_DP_1, f_DP_1, hpf_DP_1, hxf_DP_1 = h(t_DP, r_DP, phi_DP, vr_DP, vphi_DP, m1, m2, d=10, phi_n=0, theta_n=np.pi/2)

# -----------------------------------------------------------------------------------------
# Including tides.
# -----------------------------------------------------------------------------------------
folder_name = "06a-Results"

index = 249
filename1 = "five_solar_mass/trimmed_history.data"
filename2 = "five_solar_mass/profile6.data"

star_age, m1, R1, he_core_mass, he_core_radius, m, dmdr, rho, T, P = internal_structure(filename1=filename1,
                                                                               filename2=filename2,
                                                                               index=index)
plt.close()

m2 = 1.0 ; M = m1 + m2 ; mu = (m1*m2)/M # m1 -> Mms, m2 -> Mwd

R2 = R_WD(m2)

file_name = "06a - 06.pkl"
t_DP, r_DP, phi_DP, vr_DP, vphi_DP = load_data_from_file(folder_name, file_name)

t_DP_2, hpt_DP_2, hxt_DP_2, f_DP_2, hpf_DP_2, hxf_DP_2 = h(t_DP, r_DP, phi_DP, vr_DP, vphi_DP, m1, m2, d=10, phi_n=0, theta_n=np.pi/2, dt=dt)

plot_hf_loglog_comparison(f_DP_1, hpf_DP_1, hxf_DP_1,
                          f_DP_2, hpf_DP_2, hxf_DP_2,
                          mu, M, MS=True)
saver.save_last_figure(fig_folder) 
plt.close()

# -----------------------------------------------------------------------------------------
# Solution 04a: Initial conditions for circular Keplerian orbit - M_{MS}=10.0.
# -----------------------------------------------------------------------------------------
folder_name = "04a-Results"

index = 274
filename1 = "ten_solar_mass/trimmed_history.data"
filename2 = "ten_solar_mass/profile13.data"

star_age, m1, R1, he_core_mass, he_core_radius, m, dmdr, rho, T, P = internal_structure(filename1=filename1,
                                                                               filename2=filename2,
                                                                               index=index)
plt.close()

m2 = 1.0 ; M = m1 + m2 ; mu = (m1*m2)/M # m1 -> Mms, m2 -> Mwd

R2 = R_WD(m2)

file_name = "04a - 10.pkl"
t_DP, r_DP, phi_DP, vr_DP, vphi_DP = load_data_from_file(folder_name, file_name)

t_DP_1, hpt_DP_1, hxt_DP_1, f_DP_1, hpf_DP_1, hxf_DP_1 = h(t_DP, r_DP, phi_DP, vr_DP, vphi_DP, m1, m2, d=10, phi_n=0, theta_n=np.pi/2)

# -----------------------------------------------------------------------------------------
# Including tides.
# -----------------------------------------------------------------------------------------
folder_name = "06a-Results"

index = 274
filename1 = "ten_solar_mass/trimmed_history.data"
filename2 = "ten_solar_mass/profile13.data"

star_age, m1, R1, he_core_mass, he_core_radius, m, dmdr, rho, T, P = internal_structure(filename1=filename1,
                                                                               filename2=filename2,
                                                                               index=index)
plt.close()

m2 = 1.0 ; M = m1 + m2 ; mu = (m1*m2)/M # m1 -> Mms, m2 -> Mwd

R2 = R_WD(m2)

file_name = "06a - 08.pkl"
t_DP, r_DP, phi_DP, vr_DP, vphi_DP = load_data_from_file(folder_name, file_name)

t_DP_2, hpt_DP_2, hxt_DP_2, f_DP_2, hpf_DP_2, hxf_DP_2 = h(t_DP, r_DP, phi_DP, vr_DP, vphi_DP, m1, m2, d=10, phi_n=0, theta_n=np.pi/2, dt=dt)

plot_hf_loglog_comparison(f_DP_1, hpf_DP_1, hxf_DP_1,
                          f_DP_2, hpf_DP_2, hxf_DP_2,
                          mu, M, MS=True)
saver.save_last_figure(fig_folder) 
plt.close()

# -----------------------------------------------------------------------------------------
# RG - WD binaries.
# -----------------------------------------------------------------------------------------

# -----------------------------------------------------------------------------------------
# Solution 01a: Initial conditions for circular Keplerian orbit - M_{GB}=1.0.
# -----------------------------------------------------------------------------------------
folder_name = "04b-Results"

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

file_name = "04b - 02.pkl"
t_DP, r_DP, phi_DP, vr_DP, vphi_DP = load_data_from_file(folder_name, file_name)

t_DP_1, hpt_DP_1, hxt_DP_1, f_DP_1, hpf_DP_1, hxf_DP_1 = h(t_DP, r_DP, phi_DP, vr_DP, vphi_DP, m1, m2, d=10, phi_n=0, theta_n=np.pi/2)

# -----------------------------------------------------------------------------------------
# Including tides.
# -----------------------------------------------------------------------------------------
folder_name = "06b-Results"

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

file_name = "06b - 02.pkl"
t_DP, r_DP, phi_DP, vr_DP, vphi_DP = load_data_from_file(folder_name, file_name)

t_DP_2, hpt_DP_2, hxt_DP_2, f_DP_2, hpf_DP_2, hxf_DP_2 = h(t_DP, r_DP, phi_DP, vr_DP, vphi_DP, m1, m2, d=10, phi_n=0, theta_n=np.pi/2, dt=dt)

plot_hf_loglog_comparison(f_DP_1, hpf_DP_1, hxf_DP_1,
                          f_DP_2, hpf_DP_2, hxf_DP_2,
                          mu, M, MS=False)
saver.save_last_figure(fig_folder) 
plt.close()

# -----------------------------------------------------------------------------------------
# Solution 02a: Initial conditions for circular Keplerian orbit - M_{GB}=3.0.
# -----------------------------------------------------------------------------------------
folder_name = "04b-Results"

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

file_name = "04b - 04.pkl"
t_DP, r_DP, phi_DP, vr_DP, vphi_DP = load_data_from_file(folder_name, file_name)

t_DP_1, hpt_DP_1, hxt_DP_1, f_DP_1, hpf_DP_1, hxf_DP_1 = h(t_DP, r_DP, phi_DP, vr_DP, vphi_DP, m1, m2, d=10, phi_n=0, theta_n=np.pi/2)

# -----------------------------------------------------------------------------------------
# Including tides.
# -----------------------------------------------------------------------------------------
folder_name = "06b-Results"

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

file_name = "06b - 04.pkl"
t_DP, r_DP, phi_DP, vr_DP, vphi_DP = load_data_from_file(folder_name, file_name)

t_DP_2, hpt_DP_2, hxt_DP_2, f_DP_2, hpf_DP_2, hxf_DP_2 = h(t_DP, r_DP, phi_DP, vr_DP, vphi_DP, m1, m2, d=10, phi_n=0, theta_n=np.pi/2, dt=dt)

plot_hf_loglog_comparison(f_DP_1, hpf_DP_1, hxf_DP_1,
                          f_DP_2, hpf_DP_2, hxf_DP_2,
                          mu, M, MS=False)
saver.save_last_figure(fig_folder) 
plt.close()

# -----------------------------------------------------------------------------------------
# Solution 03a: Initial conditions for circular Keplerian orbit - M_{GB}=5.0.
# -----------------------------------------------------------------------------------------
folder_name = "04b-Results"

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

file_name = "04b - 06.pkl"
t_DP, r_DP, phi_DP, vr_DP, vphi_DP = load_data_from_file(folder_name, file_name)

t_DP_1, hpt_DP_1, hxt_DP_1, f_DP_1, hpf_DP_1, hxf_DP_1 = h(t_DP, r_DP, phi_DP, vr_DP, vphi_DP, m1, m2, d=10, phi_n=0, theta_n=np.pi/2)

# -----------------------------------------------------------------------------------------
# Including tides.
# -----------------------------------------------------------------------------------------
folder_name = "06b-Results"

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

file_name = "06b - 06.pkl"
t_DP, r_DP, phi_DP, vr_DP, vphi_DP = load_data_from_file(folder_name, file_name)

t_DP_2, hpt_DP_2, hxt_DP_2, f_DP_2, hpf_DP_2, hxf_DP_2 = h(t_DP, r_DP, phi_DP, vr_DP, vphi_DP, m1, m2, d=10, phi_n=0, theta_n=np.pi/2, dt=dt)

plot_hf_loglog_comparison(f_DP_1, hpf_DP_1, hxf_DP_1,
                          f_DP_2, hpf_DP_2, hxf_DP_2,
                          mu, M, MS=False)
saver.save_last_figure(fig_folder) 
plt.close()

# -----------------------------------------------------------------------------------------
# Solution 04a: Initial conditions for circular Keplerian orbit - M_{GB}=10.0.
# -----------------------------------------------------------------------------------------
folder_name = "04b-Results"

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

file_name = "04b - 08.pkl"
t_DP, r_DP, phi_DP, vr_DP, vphi_DP = load_data_from_file(folder_name, file_name)

t_DP_1, hpt_DP_1, hxt_DP_1, f_DP_1, hpf_DP_1, hxf_DP_1 = h(t_DP, r_DP, phi_DP, vr_DP, vphi_DP, m1, m2, d=10, phi_n=0, theta_n=np.pi/2)

# -----------------------------------------------------------------------------------------
# Including tides.
# -----------------------------------------------------------------------------------------
folder_name = "06b-Results"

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

file_name = "06b - 08.pkl"
t_DP, r_DP, phi_DP, vr_DP, vphi_DP = load_data_from_file(folder_name, file_name)

t_DP_2, hpt_DP_2, hxt_DP_2, f_DP_2, hpf_DP_2, hxf_DP_2 = h(t_DP, r_DP, phi_DP, vr_DP, vphi_DP, m1, m2, d=10, phi_n=0, theta_n=np.pi/2, dt=dt)

plot_hf_loglog_comparison(f_DP_1, hpf_DP_1, hxf_DP_1,
                          f_DP_2, hpf_DP_2, hxf_DP_2,
                          mu, M, MS=False)
saver.save_last_figure(fig_folder) 
plt.close()

# ------------------------------------------------------------------------------------------
# Solution 05a: Initial conditions for circular Keplerian orbit - M_{GB}=5.0 - M_{WD} = 0.6.
# ------------------------------------------------------------------------------------------
folder_name = "04b-Results"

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

file_name = "04b - 10.pkl"
t_DP, r_DP, phi_DP, vr_DP, vphi_DP = load_data_from_file(folder_name, file_name)

t_DP_1, hpt_DP_1, hxt_DP_1, f_DP_1, hpf_DP_1, hxf_DP_1 = h(t_DP, r_DP, phi_DP, vr_DP, vphi_DP, m1, m2, d=10, phi_n=0, theta_n=np.pi/2)

# ------------------------------------------------------------------------------------------
# Including tides.
# ------------------------------------------------------------------------------------------
folder_name = "06b-Results"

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

file_name = "06b - 10.pkl"
t_DP, r_DP, phi_DP, vr_DP, vphi_DP = load_data_from_file(folder_name, file_name)

t_DP_2, hpt_DP_2, hxt_DP_2, f_DP_2, hpf_DP_2, hxf_DP_2 = h(t_DP, r_DP, phi_DP, vr_DP, vphi_DP, m1, m2, d=10, phi_n=0, theta_n=np.pi/2, dt=dt)

plot_hf_loglog_comparison(f_DP_1, hpf_DP_1, hxf_DP_1,
                          f_DP_2, hpf_DP_2, hxf_DP_2,
                          mu, M, MS=False)
saver.save_last_figure(fig_folder) 
plt.close()

# -----------------------------------------------------------------------------------------
# End of code.
# -----------------------------------------------------------------------------------------