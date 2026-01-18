from waveforms import *
from internal_structure import *
from utils import *

d = 7
m2 = 1.0 

# ---------------------- M_{MS} - SNR GRIDS (NO TIDES) ----------------------

saver = FigureSaver()
folder_name = "04a-Results"
fig_folder = "snr_grids/MS-no_tides"

M_chirp = []

# M_{MS} = 1.0 - M_{WD} = 1.0

index = 299
filename1 = "one_solar_mass/trimmed_history.data"
filename2 = "one_solar_mass/profile9.data"

star_age, m1, R1, he_core_mass, he_core_radius, m, dmdr, rho, T, P = internal_structure(filename1=filename1,
                                                                                  filename2=filename2,
                                                                                  index=index)
plt.close()

M = m1 + m2 ; mu = (m1*m2)/M 
M_chirp.append((mu**(3/5)) * (M**(2/5)))

file_name = "04a - 02.pkl"
t_DP, r_DP, phi_DP, vr_DP, vphi_DP = load_data_from_file(folder_name, file_name)
t_1, hpt_1, hxt_1, f_1, hpf_1, hxf_1 = h(t_DP, r_DP, phi_DP, vr_DP, vphi_DP, m1, m2, d=d, phi_n=0, theta_n=np.pi/2)
snr1 = SNR(f_1, hpf_1, hxf_1,
           d=d)

# M_{MS} = 3.0 - M_{WD} = 1.0

index = 249
filename1 = "three_solar_mass/trimmed_history.data"
filename2 = "three_solar_mass/profile6.data"

star_age, m1, R1, he_core_mass, he_core_radius, m, dmdr, rho, T, P = internal_structure(filename1=filename1,
                                                                                  filename2=filename2,
                                                                                  index=index)
plt.close()

M = m1 + m2 ; mu = (m1*m2)/M 
M_chirp.append((mu**(3/5)) * (M**(2/5)))

file_name = "04a - 06.pkl"
t_DP, r_DP, phi_DP, vr_DP, vphi_DP = load_data_from_file(folder_name, file_name)
t_2, hpt_2, hxt_2, f_2, hpf_2, hxf_2 = h(t_DP, r_DP, phi_DP, vr_DP, vphi_DP, m1, m2, d=d, phi_n=0, theta_n=np.pi/2)
snr2 = SNR(f_2, hpf_2, hxf_2,
           d=d)

# M_{MS} = 5.0 - M_{WD} = 1.0

index = 249
filename1 = "five_solar_mass/trimmed_history.data"
filename2 = "five_solar_mass/profile6.data"

star_age, m1, R1, he_core_mass, he_core_radius, m, dmdr, rho, T, P = internal_structure(filename1=filename1,
                                                                                  filename2=filename2,
                                                                                  index=index)
plt.close()

M = m1 + m2 ; mu = (m1*m2)/M 
M_chirp.append((mu**(3/5)) * (M**(2/5)))

file_name = "04a - 08.pkl"
t_DP, r_DP, phi_DP, vr_DP, vphi_DP = load_data_from_file(folder_name, file_name)
t_3, hpt_3, hxt_3, f_3, hpf_3, hxf_3 = h(t_DP, r_DP, phi_DP, vr_DP, vphi_DP, m1, m2, d=d, phi_n=0, theta_n=np.pi/2)
snr3 = SNR(f_3, hpf_3, hxf_3,
           d=d)

# M_{MS} = 10.0 - M_{WD} = 1.0

index = 274
filename1 = "ten_solar_mass/trimmed_history.data"
filename2 = "ten_solar_mass/profile13.data"

star_age, m1, R1, he_core_mass, he_core_radius, m, dmdr, rho, T, P = internal_structure(filename1=filename1,
                                                                                  filename2=filename2,
                                                                                  index=index)
plt.close()

M = m1 + m2 ; mu = (m1*m2)/M 
M_chirp.append((mu**(3/5)) * (M**(2/5)))

file_name = "04a - 10.pkl"
t_DP, r_DP, phi_DP, vr_DP, vphi_DP = load_data_from_file(folder_name, file_name)
t_4, hpt_4, hxt_4, f_4, hpf_4, hxf_4 = h(t_DP, r_DP, phi_DP, vr_DP, vphi_DP, m1, m2, d=d, phi_n=0, theta_n=np.pi/2)
snr4 = SNR(f_4, hpf_4, hxf_4,
           d=d)

snr = [snr1, snr2, snr3, snr4]

fig, ax = snr_grids(M_chirp, snr, d_min=5, d_max=15)
saver.save_last_figure(fig_folder) 
plt.close(fig)

# ---------------------- M_{GB} - SNR GRIDS (NO TIDES) ----------------------

saver = FigureSaver()
folder_name = "04b-Results"
fig_folder = "snr_grids/RG-no_tides"

M_chirp = []

# M_{GB} = 1.0 - M_{WD} = 1.0

index = 799
filename1 = "one_solar_mass/trimmed_history.data"
filename2 = "one_solar_mass/profile20.data"

star_age, m1, R1, he_core_mass, he_core_radius, m, dmdr, rho, T, P = internal_structure(filename1=filename1,
                                                                               filename2=filename2,
                                                                               index=index,
                                                                               GB=True)
plt.close()

M = m1 + m2 ; mu = (m1*m2)/M 
M_chirp.append((mu**(3/5)) * (M**(2/5)))

file_name = "04b - 02.pkl"
t_DP, r_DP, phi_DP, vr_DP, vphi_DP = load_data_from_file(folder_name, file_name)
t_1, hpt_1, hxt_1, f_1, hpf_1, hxf_1 = h(t_DP, r_DP, phi_DP, vr_DP, vphi_DP, m1, m2, d=d, phi_n=0, theta_n=np.pi/2)
snr1 = SNR(f_1, hpf_1, hxf_1,
           d=d)

# M_{GB} = 3.0 - M_{WD} = 1.0

index = 7764
filename1 = "three_solar_mass/trimmed_history.data"
filename2 = "three_solar_mass/profile160.data"

star_age, m1, R1, he_core_mass, he_core_radius, m, dmdr, rho, T, P = internal_structure(filename1=filename1,
                                                                                  filename2=filename2,
                                                                                  index=index,
                                                                                  GB=True)
plt.close()

M = m1 + m2 ; mu = (m1*m2)/M 
M_chirp.append((mu**(3/5)) * (M**(2/5)))

file_name = "04b - 04.pkl"
t_DP, r_DP, phi_DP, vr_DP, vphi_DP = load_data_from_file(folder_name, file_name)
t_2, hpt_2, hxt_2, f_2, hpf_2, hxf_2 = h(t_DP, r_DP, phi_DP, vr_DP, vphi_DP, m1, m2, d=d, phi_n=0, theta_n=np.pi/2)
snr2 = SNR(f_2, hpf_2, hxf_2,
           d=d)

# M_{GB} = 5.0 - M_{WD} = 1.0

index = 3565
filename1 = "five_solar_mass/trimmed_history.data"
filename2 = "five_solar_mass/profile75.data"

star_age, m1, R1, he_core_mass, he_core_radius, m, dmdr, rho, T, P = internal_structure(filename1=filename1,
                                                                                  filename2=filename2,
                                                                                  index=index,
                                                                                  GB=True)
plt.close()

M = m1 + m2 ; mu = (m1*m2)/M 
M_chirp.append((mu**(3/5)) * (M**(2/5)))

file_name = "04b - 06.pkl"
t_DP, r_DP, phi_DP, vr_DP, vphi_DP = load_data_from_file(folder_name, file_name)
t_3, hpt_3, hxt_3, f_3, hpf_3, hxf_3 = h(t_DP, r_DP, phi_DP, vr_DP, vphi_DP, m1, m2, d=d, phi_n=0, theta_n=np.pi/2)
snr3 = SNR(f_3, hpf_3, hxf_3,
           d=d)

# M_{GB} = 10.0 - M_{WD} = 1.0

index = 1395
filename1 = "ten_solar_mass/trimmed_history.data"
filename2 = "ten_solar_mass/profile61.data"

star_age, m1, R1, he_core_mass, he_core_radius, m, dmdr, rho, T, P = internal_structure(filename1=filename1,
                                                                                 filename2=filename2,
                                                                                 index=index,
                                                                                 GB=True)
plt.close()

M = m1 + m2 ; mu = (m1*m2)/M 
M_chirp.append((mu**(3/5)) * (M**(2/5)))

file_name = "04b - 08.pkl"
t_DP, r_DP, phi_DP, vr_DP, vphi_DP = load_data_from_file(folder_name, file_name)
t_4, hpt_4, hxt_4, f_4, hpf_4, hxf_4 = h(t_DP, r_DP, phi_DP, vr_DP, vphi_DP, m1, m2, d=d, phi_n=0, theta_n=np.pi/2)
snr4 = SNR(f_4, hpf_4, hxf_4,
           d=d)

snr = [snr1, snr2, snr3, snr4]

fig, ax = snr_grids(M_chirp, snr, d_min=5, d_max=15)
saver.save_last_figure(fig_folder) 
plt.close(fig)

# ---------------------- M_{MS} - SNR GRIDS (TIDES) ----------------------

dt = 5

saver = FigureSaver()
folder_name = "06a-Results"
fig_folder = "snr_grids/MS-tides"

M_chirp = []

# M_{MS} = 1.0 - M_{WD} = 1.0

index = 299
filename1 = "one_solar_mass/trimmed_history.data"
filename2 = "one_solar_mass/profile9.data"

star_age, m1, R1, he_core_mass, he_core_radius, m, dmdr, rho, T, P = internal_structure(filename1=filename1,
                                                                                  filename2=filename2,
                                                                                  index=index)
plt.close()

M = m1 + m2 ; mu = (m1*m2)/M 
M_chirp.append((mu**(3/5)) * (M**(2/5)))

file_name = "06a - 02.pkl"
t_DP, r_DP, phi_DP, vr_DP, vphi_DP = load_data_from_file(folder_name, file_name)
t_1, hpt_1, hxt_1, f_1, hpf_1, hxf_1 = h(t_DP, r_DP, phi_DP, vr_DP, vphi_DP, m1, m2, d=d, phi_n=0, theta_n=np.pi/2, dt=dt)
snr1 = SNR(f_1, hpf_1, hxf_1,
           d=d)

# M_{MS} = 3.0 - M_{WD} = 1.0

index = 249
filename1 = "three_solar_mass/trimmed_history.data"
filename2 = "three_solar_mass/profile6.data"

star_age, m1, R1, he_core_mass, he_core_radius, m, dmdr, rho, T, P = internal_structure(filename1=filename1,
                                                                                  filename2=filename2,
                                                                                  index=index)
plt.close()

M = m1 + m2 ; mu = (m1*m2)/M 
M_chirp.append((mu**(3/5)) * (M**(2/5)))

file_name = "06a - 04.pkl"
t_DP, r_DP, phi_DP, vr_DP, vphi_DP = load_data_from_file(folder_name, file_name)
t_2, hpt_2, hxt_2, f_2, hpf_2, hxf_2 = h(t_DP, r_DP, phi_DP, vr_DP, vphi_DP, m1, m2, d=d, phi_n=0, theta_n=np.pi/2, dt=dt)
snr2 = SNR(f_2, hpf_2, hxf_2,
           d=d)

# M_{MS} = 5.0 - M_{WD} = 1.0

index = 249
filename1 = "five_solar_mass/trimmed_history.data"
filename2 = "five_solar_mass/profile6.data"

star_age, m1, R1, he_core_mass, he_core_radius, m, dmdr, rho, T, P = internal_structure(filename1=filename1,
                                                                                  filename2=filename2,
                                                                                  index=index)
plt.close()

M = m1 + m2 ; mu = (m1*m2)/M 
M_chirp.append((mu**(3/5)) * (M**(2/5)))

file_name = "06a - 06.pkl"
t_DP, r_DP, phi_DP, vr_DP, vphi_DP = load_data_from_file(folder_name, file_name)
t_3, hpt_3, hxt_3, f_3, hpf_3, hxf_3 = h(t_DP, r_DP, phi_DP, vr_DP, vphi_DP, m1, m2, d=d, phi_n=0, theta_n=np.pi/2, dt=dt)
snr3 = SNR(f_3, hpf_3, hxf_3,
           d=d)

# M_{MS} = 10.0 - M_{WD} = 1.0

index = 274
filename1 = "ten_solar_mass/trimmed_history.data"
filename2 = "ten_solar_mass/profile13.data"

star_age, m1, R1, he_core_mass, he_core_radius, m, dmdr, rho, T, P = internal_structure(filename1=filename1,
                                                                                  filename2=filename2,
                                                                                  index=index)
plt.close()

M = m1 + m2 ; mu = (m1*m2)/M 
M_chirp.append((mu**(3/5)) * (M**(2/5)))

file_name = "06a - 08.pkl"
t_DP, r_DP, phi_DP, vr_DP, vphi_DP = load_data_from_file(folder_name, file_name)
t_4, hpt_4, hxt_4, f_4, hpf_4, hxf_4 = h(t_DP, r_DP, phi_DP, vr_DP, vphi_DP, m1, m2, d=d, phi_n=0, theta_n=np.pi/2, dt=dt)
snr4 = SNR(f_4, hpf_4, hxf_4,
           d=d)

snr = [snr1, snr2, snr3, snr4]

fig, ax = snr_grids(M_chirp, snr, d_min=5, d_max=15)
saver.save_last_figure(fig_folder) 
plt.close(fig)

# ---------------------- M_{GB} - SNR GRIDS (TIDES) ----------------------

saver = FigureSaver()
folder_name = "06b-Results"
fig_folder = "snr_grids/RG-tides"

M_chirp = []

# M_{GB} = 1.0 - M_{WD} = 1.0

index = 799
filename1 = "one_solar_mass/trimmed_history.data"
filename2 = "one_solar_mass/profile20.data"

star_age, m1, R1, he_core_mass, he_core_radius, m, dmdr, rho, T, P = internal_structure(filename1=filename1,
                                                                               filename2=filename2,
                                                                               index=index,
                                                                               GB=True)
plt.close()

M = m1 + m2 ; mu = (m1*m2)/M 
M_chirp.append((mu**(3/5)) * (M**(2/5)))

file_name = "06b - 02.pkl"
t_DP, r_DP, phi_DP, vr_DP, vphi_DP = load_data_from_file(folder_name, file_name)
t_1, hpt_1, hxt_1, f_1, hpf_1, hxf_1 = h(t_DP, r_DP, phi_DP, vr_DP, vphi_DP, m1, m2, d=d, phi_n=0, theta_n=np.pi/2, dt=dt)
snr1 = SNR(f_1, hpf_1, hxf_1,
           d=d)

# M_{GB} = 3.0 - M_{WD} = 1.0

index = 7764
filename1 = "three_solar_mass/trimmed_history.data"
filename2 = "three_solar_mass/profile160.data"

star_age, m1, R1, he_core_mass, he_core_radius, m, dmdr, rho, T, P = internal_structure(filename1=filename1,
                                                                                  filename2=filename2,
                                                                                  index=index,
                                                                                  GB=True)
plt.close()

M = m1 + m2 ; mu = (m1*m2)/M 
M_chirp.append((mu**(3/5)) * (M**(2/5)))

file_name = "06b - 04.pkl"
t_DP, r_DP, phi_DP, vr_DP, vphi_DP = load_data_from_file(folder_name, file_name)
t_2, hpt_2, hxt_2, f_2, hpf_2, hxf_2 = h(t_DP, r_DP, phi_DP, vr_DP, vphi_DP, m1, m2, d=d, phi_n=0, theta_n=np.pi/2, dt=dt)
snr2 = SNR(f_2, hpf_2, hxf_2,
           d=d)

# M_{GB} = 5.0 - M_{WD} = 1.0

index = 3565
filename1 = "five_solar_mass/trimmed_history.data"
filename2 = "five_solar_mass/profile75.data"

star_age, m1, R1, he_core_mass, he_core_radius, m, dmdr, rho, T, P = internal_structure(filename1=filename1,
                                                                                  filename2=filename2,
                                                                                  index=index,
                                                                                  GB=True)
plt.close()

M = m1 + m2 ; mu = (m1*m2)/M 
M_chirp.append((mu**(3/5)) * (M**(2/5)))

file_name = "06b - 06.pkl"
t_DP, r_DP, phi_DP, vr_DP, vphi_DP = load_data_from_file(folder_name, file_name)
t_3, hpt_3, hxt_3, f_3, hpf_3, hxf_3 = h(t_DP, r_DP, phi_DP, vr_DP, vphi_DP, m1, m2, d=d, phi_n=0, theta_n=np.pi/2, dt=dt)
snr3 = SNR(f_3, hpf_3, hxf_3,
           d=d)

# M_{GB} = 10.0 - M_{WD} = 1.0

index = 1395
filename1 = "ten_solar_mass/trimmed_history.data"
filename2 = "ten_solar_mass/profile61.data"

star_age, m1, R1, he_core_mass, he_core_radius, m, dmdr, rho, T, P = internal_structure(filename1=filename1,
                                                                                 filename2=filename2,
                                                                                 index=index,
                                                                                 GB=True)
plt.close()

M = m1 + m2 ; mu = (m1*m2)/M 
M_chirp.append((mu**(3/5)) * (M**(2/5)))

file_name = "06b - 08.pkl"
t_DP, r_DP, phi_DP, vr_DP, vphi_DP = load_data_from_file(folder_name, file_name)
t_4, hpt_4, hxt_4, f_4, hpf_4, hxf_4 = h(t_DP, r_DP, phi_DP, vr_DP, vphi_DP, m1, m2, d=d, phi_n=0, theta_n=np.pi/2, dt=dt)
snr4 = SNR(f_4, hpf_4, hxf_4,
           d=d)

snr = [snr1, snr2, snr3, snr4]

fig, ax = snr_grids(M_chirp, snr, d_min=5, d_max=15)
saver.save_last_figure(fig_folder) 
plt.close(fig)