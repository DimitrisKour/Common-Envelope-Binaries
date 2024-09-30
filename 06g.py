from waveforms import *
from internal_structure import *
from utils import *
from tidal import *

# Folder to save characteristic strains.
folder_name_s = "Conclusions/strains"
os.makedirs(folder_name_s, exist_ok=True)

# time-step in seconds:
dt = 5
# Downsampling factor:
factor = 3 

# plotting limits
lim1=1e-5 ; lim2=1e-1 ; lim3=1e-26 ; lim4=1e-15

# Figure saving.
saver = FigureSaverSensitivity()
fig_folder = "Conclusions/Sensitivities"

# MS, no tides

folder_name = "04a-Results"

# M_{MS} = 1.0 - M_{WD} = 1.0

index = 299
filename1 = "one_solar_mass/trimmed_history.data"
filename2 = "one_solar_mass/profile9.data"

star_age, m1, R1, he_core_mass, he_core_radius, m, dmdr, rho, T, P = internal_structure(filename1=filename1,
                                                                                  filename2=filename2,
                                                                                  index=index)
plt.close()

m2 = 1.0 ; M = m1 + m2 ; mu = (m1*m2)/M # m1 -> M_{GB}, m2 -> M_{WD}

file_name = "04a - 02.pkl"
t_DP, r_DP, phi_DP, vr_DP, vphi_DP = load_data_from_file(folder_name, file_name)
_, _, _, f_1_1, hpf_1_1, hxf_1_1 = h(t_DP, r_DP, phi_DP, vr_DP, vphi_DP, m1, m2, d=7, phi_n=0, theta_n=np.pi/2)

# Downsample:
f_1_1 = downsample(f_1_1, factor=factor)
hpf_1_1 = downsample(hpf_1_1, factor=factor)
hxf_1_1 = downsample(hxf_1_1, factor=factor)

hf_1_1 = np.sqrt(R(f_1_1) * (hpf_1_1**2 + hxf_1_1**2))
hc_1_1 = 2 * f_1_1 * hf_1_1

# M_{MS} = 3.0 - M_{WD} = 1.0

index = 249
filename1 = "three_solar_mass/trimmed_history.data"
filename2 = "three_solar_mass/profile6.data"

star_age, m1, R1, he_core_mass, he_core_radius, m, dmdr, rho, T, P = internal_structure(filename1=filename1,
                                                                                  filename2=filename2,
                                                                                  index=index)
plt.close()

m2 = 1.0 ; M = m1 + m2 ; mu = (m1*m2)/M # m1 -> M_{GB}, m2 -> M_{WD}

file_name = "04a - 06.pkl"
t_DP, r_DP, phi_DP, vr_DP, vphi_DP = load_data_from_file(folder_name, file_name)
_, _, _, f_2_1, hpf_2_1, hxf_2_1 = h(t_DP, r_DP, phi_DP, vr_DP, vphi_DP, m1, m2, d=7, phi_n=0, theta_n=np.pi/2)

# Downsample:
f_2_1 = downsample(f_2_1, factor=factor)
hpf_2_1 = downsample(hpf_2_1, factor=factor)
hxf_2_1 = downsample(hxf_2_1, factor=factor)

hf_2_1 = np.sqrt(R(f_2_1) * (hpf_2_1**2 + hxf_2_1**2))
hc_2_1 = 2 * f_2_1 * hf_2_1

# M_{MS} = 5.0 - M_{WD} = 1.0

index = 249
filename1 = "five_solar_mass/trimmed_history.data"
filename2 = "five_solar_mass/profile6.data"

star_age, m1, R1, he_core_mass, he_core_radius, m, dmdr, rho, T, P = internal_structure(filename1=filename1,
                                                                                  filename2=filename2,
                                                                                  index=index)
plt.close()

m2 = 1.0 ; M = m1 + m2 ; mu = (m1*m2)/M # m1 -> M_{GB}, m2 -> M_{WD}

file_name = "04a - 08.pkl"
t_DP, r_DP, phi_DP, vr_DP, vphi_DP = load_data_from_file(folder_name, file_name)
_, _, _, f_3_1, hpf_3_1, hxf_3_1 = h(t_DP, r_DP, phi_DP, vr_DP, vphi_DP, m1, m2, d=7, phi_n=0, theta_n=np.pi/2)

# Downsample:
f_3_1 = downsample(f_3_1, factor=factor)
hpf_3_1 = downsample(hpf_3_1, factor=factor)
hxf_3_1 = downsample(hxf_3_1, factor=factor)

hf_3_1 = np.sqrt(R(f_3_1) * (hpf_3_1**2 + hxf_3_1**2))
hc_3_1 = 2 * f_3_1 * hf_3_1

# M_{MS} = 10.0 - M_{WD} = 1.0

index = 274
filename1 = "ten_solar_mass/trimmed_history.data"
filename2 = "ten_solar_mass/profile13.data"

star_age, m1, R1, he_core_mass, he_core_radius, m, dmdr, rho, T, P = internal_structure(filename1=filename1,
                                                                                  filename2=filename2,
                                                                                  index=index)
plt.close()

m2 = 1.0 ; M = m1 + m2 ; mu = (m1*m2)/M # m1 -> M_{GB}, m2 -> M_{WD}

file_name = "04a - 10.pkl"
t_DP, r_DP, phi_DP, vr_DP, vphi_DP = load_data_from_file(folder_name, file_name)
_, _, _, f_4_1, hpf_4_1, hxf_4_1 = h(t_DP, r_DP, phi_DP, vr_DP, vphi_DP, m1, m2, d=7, phi_n=0, theta_n=np.pi/2)

# Downsample:
f_4_1 = downsample(f_4_1, factor=factor)
hpf_4_1 = downsample(hpf_4_1, factor=factor)
hxf_4_1 = downsample(hxf_4_1, factor=factor)

hf_4_1 = np.sqrt(R(f_4_1) * (hpf_4_1**2 + hxf_4_1**2))
hc_4_1 = 2 * f_4_1 * hf_4_1

save_strains([f_1_1, f_2_1, f_3_1, f_4_1], [hc_1_1, hc_2_1, hc_3_1, hc_4_1], block_index=1, folder_name=folder_name_s)
del (f_1_1, f_2_1, f_3_1, f_4_1, 
     hc_1_1, hc_2_1, hc_3_1, hc_4_1, 
     hpf_1_1, hpf_2_1, hpf_3_1, hpf_4_1, 
     hxf_1_1, hxf_2_1, hxf_3_1, hxf_4_1)

# MS, with tides

folder_name = "06a-Results"

# M_{MS} = 1.0 - M_{WD} = 1.0

index = 299
filename1 = "one_solar_mass/trimmed_history.data"
filename2 = "one_solar_mass/profile9.data"

star_age, m1, R1, he_core_mass, he_core_radius, m, dmdr, rho, T, P = internal_structure(filename1=filename1,
                                                                                  filename2=filename2,
                                                                                  index=index)
plt.close()

m2 = 1.0 ; M = m1 + m2 ; mu = (m1*m2)/M # m1 -> M_{GB}, m2 -> M_{WD}

file_name = "06a - 02.pkl"
t_DP, r_DP, phi_DP, vr_DP, vphi_DP = load_data_from_file(folder_name, file_name)
_, _, _, f_1_2, hpf_1_2, hxf_1_2 = h(t_DP, r_DP, phi_DP, vr_DP, vphi_DP, m1, m2, d=7, phi_n=0, theta_n=np.pi/2, dt=dt)

# Downsample:
f_1_2 = downsample(f_1_2, factor=factor)
hpf_1_2 = downsample(hpf_1_2, factor=factor)
hxf_1_2 = downsample(hxf_1_2, factor=factor)

hf_1_2 = np.sqrt(R(f_1_2) * (hpf_1_2**2 + hxf_1_2**2))
hc_1_2 = 2 * f_1_2 * hf_1_2

# M_{MS} = 3.0 - M_{WD} = 1.0

index = 249
filename1 = "three_solar_mass/trimmed_history.data"
filename2 = "three_solar_mass/profile6.data"

star_age, m1, R1, he_core_mass, he_core_radius, m, dmdr, rho, T, P = internal_structure(filename1=filename1,
                                                                                  filename2=filename2,
                                                                                  index=index)
plt.close()

m2 = 1.0 ; M = m1 + m2 ; mu = (m1*m2)/M # m1 -> M_{GB}, m2 -> M_{WD}

file_name = "06a - 04.pkl"
t_DP, r_DP, phi_DP, vr_DP, vphi_DP = load_data_from_file(folder_name, file_name)
_, _, _, f_2_2, hpf_2_2, hxf_2_2 = h(t_DP, r_DP, phi_DP, vr_DP, vphi_DP, m1, m2, d=7, phi_n=0, theta_n=np.pi/2, dt=dt)

# Downsample:
f_2_2 = downsample(f_2_2, factor=factor)
hpf_2_2 = downsample(hpf_2_2, factor=factor)
hxf_2_2 = downsample(hxf_2_2, factor=factor)

hf_2_2 = np.sqrt(R(f_2_2) * (hpf_2_2**2 + hxf_2_2**2))
hc_2_2 = 2 * f_2_2 * hf_2_2

# M_{MS} = 5.0 - M_{WD} = 1.0

index = 249
filename1 = "five_solar_mass/trimmed_history.data"
filename2 = "five_solar_mass/profile6.data"

star_age, m1, R1, he_core_mass, he_core_radius, m, dmdr, rho, T, P = internal_structure(filename1=filename1,
                                                                                  filename2=filename2,
                                                                                  index=index)
plt.close()

m2 = 1.0 ; M = m1 + m2 ; mu = (m1*m2)/M # m1 -> M_{GB}, m2 -> M_{WD}

file_name = "06a - 06.pkl"
t_DP, r_DP, phi_DP, vr_DP, vphi_DP = load_data_from_file(folder_name, file_name)
_, _, _, f_3_2, hpf_3_2, hxf_3_2 = h(t_DP, r_DP, phi_DP, vr_DP, vphi_DP, m1, m2, d=7, phi_n=0, theta_n=np.pi/2, dt=dt)

# Downsample:
f_3_2 = downsample(f_3_2, factor=factor)
hpf_3_2 = downsample(hpf_3_2, factor=factor)
hxf_3_2 = downsample(hxf_3_2, factor=factor)

hf_3_2 = np.sqrt(R(f_3_2) * (hpf_3_2**2 + hxf_3_2**2))
hc_3_2 = 2 * f_3_2 * hf_3_2

# M_{MS} = 10.0 - M_{WD} = 1.0

index = 274
filename1 = "ten_solar_mass/trimmed_history.data"
filename2 = "ten_solar_mass/profile13.data"

star_age, m1, R1, he_core_mass, he_core_radius, m, dmdr, rho, T, P = internal_structure(filename1=filename1,
                                                                                  filename2=filename2,
                                                                                  index=index)
plt.close()

m2 = 1.0 ; M = m1 + m2 ; mu = (m1*m2)/M # m1 -> M_{GB}, m2 -> M_{WD}

file_name = "06a - 08.pkl"
t_DP, r_DP, phi_DP, vr_DP, vphi_DP = load_data_from_file(folder_name, file_name)
_, _, _, f_4_2, hpf_4_2, hxf_4_2 = h(t_DP, r_DP, phi_DP, vr_DP, vphi_DP, m1, m2, d=7, phi_n=0, theta_n=np.pi/2, dt=dt)

# Downsample:
f_4_2 = downsample(f_4_2, factor=factor)
hpf_4_2 = downsample(hpf_4_2, factor=factor)
hxf_4_2 = downsample(hxf_4_2, factor=factor)

hf_4_2 = np.sqrt(R(f_4_2) * (hpf_4_2**2 + hxf_4_2**2))
hc_4_2 = 2 * f_4_2 * hf_4_2

save_strains([f_1_2, f_2_2, f_3_2, f_4_2], [hc_1_2, hc_2_2, hc_3_2, hc_4_2], block_index=2, folder_name=folder_name_s)
del (f_1_2, f_2_2, f_3_2, f_4_2, 
     hc_1_2, hc_2_2, hc_3_2, hc_4_2, 
     hpf_1_2, hpf_2_2, hpf_3_2, hpf_4_2, 
     hxf_1_2, hxf_2_2, hxf_3_2, hxf_4_2)

# RG, no tides

folder_name = "04b-Results"

# M_{GB} = 1.0 - M_{WD} = 1.0

index = 799
filename1 = "one_solar_mass/trimmed_history.data"
filename2 = "one_solar_mass/profile20.data"

star_age, m1, R1, he_core_mass, he_core_radius, m, dmdr, rho, T, P = internal_structure(filename1=filename1,
                                                                               filename2=filename2,
                                                                               index=index,
                                                                               GB=True)
plt.close()

m2 = 1.0 ; M = m1 + m2 ; mu = (m1*m2)/M # m1 -> M_{GB}, m2 -> M_{WD}

file_name = "04b - 02.pkl"
t_DP, r_DP, phi_DP, vr_DP, vphi_DP = load_data_from_file(folder_name, file_name)
_, _, _, f_1_3, hpf_1_3, hxf_1_3 = h(t_DP, r_DP, phi_DP, vr_DP, vphi_DP, m1, m2, d=7, phi_n=0, theta_n=np.pi/2)

# Downsample:
f_1_3 = downsample(f_1_3, factor=factor)
hpf_1_3 = downsample(hpf_1_3, factor=factor)
hxf_1_3 = downsample(hxf_1_3, factor=factor)

hf_1_3 = np.sqrt(R(f_1_3) * (hpf_1_3**2 + hxf_1_3**2))
hc_1_3 = 2 * f_1_3 * hf_1_3

# M_{GB} = 3.0 - M_{WD} = 1.0

index = 7764
filename1 = "three_solar_mass/trimmed_history.data"
filename2 = "three_solar_mass/profile160.data"

star_age, m1, R1, he_core_mass, he_core_radius, m, dmdr, rho, T, P = internal_structure(filename1=filename1,
                                                                                  filename2=filename2,
                                                                                  index=index,
                                                                                  GB=True)
plt.close()

m2 = 1.0 ; M = m1 + m2 ; mu = (m1*m2)/M # m1 -> M_{GB}, m2 -> M_{WD}

file_name = "04b - 04.pkl"
t_DP, r_DP, phi_DP, vr_DP, vphi_DP = load_data_from_file(folder_name, file_name)
_, _, _, f_2_3, hpf_2_3, hxf_2_3 = h(t_DP, r_DP, phi_DP, vr_DP, vphi_DP, m1, m2, d=7, phi_n=0, theta_n=np.pi/2)

# Downsample:
f_2_3 = downsample(f_2_3, factor=factor)
hpf_2_3 = downsample(hpf_2_3, factor=factor)
hxf_2_3 = downsample(hxf_2_3, factor=factor)

hf_2_3 = np.sqrt(R(f_2_3) * (hpf_2_3**2 + hxf_2_3**2))
hc_2_3 = 2 * f_2_3 * hf_2_3

# M_{GB} = 5.0 - M_{WD} = 1.0

index = 3565
filename1 = "five_solar_mass/trimmed_history.data"
filename2 = "five_solar_mass/profile75.data"

star_age, m1, R1, he_core_mass, he_core_radius, m, dmdr, rho, T, P = internal_structure(filename1=filename1,
                                                                                  filename2=filename2,
                                                                                  index=index,
                                                                                  GB=True)
plt.close()

m2 = 1.0 ; M = m1 + m2 ; mu = (m1*m2)/M # m1 -> M_{GB}, m2 -> M_{WD}

file_name = "04b - 06.pkl"
t_DP, r_DP, phi_DP, vr_DP, vphi_DP = load_data_from_file(folder_name, file_name)
_, _, _, f_3_3, hpf_3_3, hxf_3_3 = h(t_DP, r_DP, phi_DP, vr_DP, vphi_DP, m1, m2, d=7, phi_n=0, theta_n=np.pi/2)

# Downsample:
f_3_3 = downsample(f_3_3, factor=factor)
hpf_3_3 = downsample(hpf_3_3, factor=factor)
hxf_3_3 = downsample(hxf_3_3, factor=factor)

hf_3_3 = np.sqrt(R(f_3_3) * (hpf_3_3**2 + hxf_3_3**2))
hc_3_3 = 2 * f_3_3 * hf_3_3

# M_{GB} = 10.0 - M_{WD} = 1.0

index = 1395
filename1 = "ten_solar_mass/trimmed_history.data"
filename2 = "ten_solar_mass/profile61.data"

star_age, m1, R1, he_core_mass, he_core_radius, m, dmdr, rho, T, P = internal_structure(filename1=filename1,
                                                                                 filename2=filename2,
                                                                                 index=index,
                                                                                 GB=True)
plt.close()

m2 = 1.0 ; M = m1 + m2 ; mu = (m1*m2)/M # m1 -> M_{GB}, m2 -> M_{WD}

file_name = "04b - 08.pkl"
t_DP, r_DP, phi_DP, vr_DP, vphi_DP = load_data_from_file(folder_name, file_name)
_, _, _, f_4_3, hpf_4_3, hxf_4_3 = h(t_DP, r_DP, phi_DP, vr_DP, vphi_DP, m1, m2, d=7, phi_n=0, theta_n=np.pi/2)

# Downsample:
f_4_3 = downsample(f_4_3, factor=factor)
hpf_4_3 = downsample(hpf_4_3, factor=factor)
hxf_4_3 = downsample(hxf_4_3, factor=factor)

hf_4_3 = np.sqrt(R(f_4_3) * (hpf_4_3**2 + hxf_4_3**2))
hc_4_3 = 2 * f_4_3 * hf_4_3

save_strains([f_1_3, f_2_3, f_3_3, f_4_3], [hc_1_3, hc_2_3, hc_3_3, hc_4_3], block_index=3, folder_name=folder_name_s)
del (f_1_3, f_2_3, f_3_3, f_4_3, 
     hc_1_3, hc_2_3, hc_3_3, hc_4_3, 
     hpf_1_3, hpf_2_3, hpf_3_3, hpf_4_3, 
     hxf_1_3, hxf_2_3, hxf_3_3, hxf_4_3)

# RG, with tides

folder_name = "06b-Results"

# M_{GB} = 1.0 - M_{WD} = 1.0

index = 799
filename1 = "one_solar_mass/trimmed_history.data"
filename2 = "one_solar_mass/profile20.data"

star_age, m1, R1, he_core_mass, he_core_radius, m, dmdr, rho, T, P = internal_structure(filename1=filename1,
                                                                               filename2=filename2,
                                                                               index=index,
                                                                               GB=True)
plt.close()

m2 = 1.0 ; M = m1 + m2 ; mu = (m1*m2)/M # m1 -> M_{GB}, m2 -> M_{WD}

file_name = "06b - 02.pkl"
t_DP, r_DP, phi_DP, vr_DP, vphi_DP = load_data_from_file(folder_name, file_name)
_, _, _, f_1_4, hpf_1_4, hxf_1_4 = h(t_DP, r_DP, phi_DP, vr_DP, vphi_DP, m1, m2, d=7, phi_n=0, theta_n=np.pi/2, dt=dt)

# Downsample:
f_1_4 = downsample(f_1_4, factor=factor)
hpf_1_4 = downsample(hpf_1_4, factor=factor)
hxf_1_4 = downsample(hxf_1_4, factor=factor)

hf_1_4 = np.sqrt(R(f_1_4) * (hpf_1_4**2 + hxf_1_4**2))
hc_1_4 = 2 * f_1_4 * hf_1_4

# M_{GB} = 3.0 - M_{WD} = 1.0

index = 7764
filename1 = "three_solar_mass/trimmed_history.data"
filename2 = "three_solar_mass/profile160.data"

star_age, m1, R1, he_core_mass, he_core_radius, m, dmdr, rho, T, P = internal_structure(filename1=filename1,
                                                                                  filename2=filename2,
                                                                                  index=index,
                                                                                  GB=True)
plt.close()

m2 = 1.0 ; M = m1 + m2 ; mu = (m1*m2)/M # m1 -> M_{GB}, m2 -> M_{WD}

file_name = "06b - 04.pkl"
t_DP, r_DP, phi_DP, vr_DP, vphi_DP = load_data_from_file(folder_name, file_name)
_, _, _, f_2_4, hpf_2_4, hxf_2_4 = h(t_DP, r_DP, phi_DP, vr_DP, vphi_DP, m1, m2, d=7, phi_n=0, theta_n=np.pi/2, dt=dt)

# Downsample:
f_2_4 = downsample(f_2_4, factor=factor)
hpf_2_4 = downsample(hpf_2_4, factor=factor)
hxf_2_4 = downsample(hxf_2_4, factor=factor)

hf_2_4 = np.sqrt(R(f_2_4) * (hpf_2_4**2 + hxf_2_4**2))
hc_2_4 = 2 * f_2_4 * hf_2_4

# M_{GB} = 5.0 - M_{WD} = 1.0

index = 3565
filename1 = "five_solar_mass/trimmed_history.data"
filename2 = "five_solar_mass/profile75.data"

star_age, m1, R1, he_core_mass, he_core_radius, m, dmdr, rho, T, P = internal_structure(filename1=filename1,
                                                                                  filename2=filename2,
                                                                                  index=index,
                                                                                  GB=True)
plt.close()

m2 = 1.0 ; M = m1 + m2 ; mu = (m1*m2)/M # m1 -> M_{GB}, m2 -> M_{WD}

file_name = "06b - 06.pkl"
t_DP, r_DP, phi_DP, vr_DP, vphi_DP = load_data_from_file(folder_name, file_name)
_, _, _, f_3_4, hpf_3_4, hxf_3_4 = h(t_DP, r_DP, phi_DP, vr_DP, vphi_DP, m1, m2, d=7, phi_n=0, theta_n=np.pi/2, dt=dt)

# Downsample:
f_3_4 = downsample(f_3_4, factor=factor)
hpf_3_4 = downsample(hpf_3_4, factor=factor)
hxf_3_4 = downsample(hxf_3_4, factor=factor)

hf_3_4 = np.sqrt(R(f_3_4) * (hpf_3_4**2 + hxf_3_4**2))
hc_3_4 = 2 * f_3_4 * hf_3_4

# M_{GB} = 10.0 - M_{WD} = 1.0

index = 1395
filename1 = "ten_solar_mass/trimmed_history.data"
filename2 = "ten_solar_mass/profile61.data"

star_age, m1, R1, he_core_mass, he_core_radius, m, dmdr, rho, T, P = internal_structure(filename1=filename1,
                                                                                 filename2=filename2,
                                                                                 index=index,
                                                                                 GB=True)
plt.close()

m2 = 1.0 ; M = m1 + m2 ; mu = (m1*m2)/M # m1 -> M_{GB}, m2 -> M_{WD}

file_name = "06b - 08.pkl"
t_DP, r_DP, phi_DP, vr_DP, vphi_DP = load_data_from_file(folder_name, file_name)
_, _, _, f_4_4, hpf_4_4, hxf_4_4 = h(t_DP, r_DP, phi_DP, vr_DP, vphi_DP, m1, m2, d=7, phi_n=0, theta_n=np.pi/2, dt=dt)

# Downsample:
f_4_4 = downsample(f_4_4, factor=factor)
hpf_4_4 = downsample(hpf_4_4, factor=factor)
hxf_4_4 = downsample(hxf_4_4, factor=factor)

hf_4_4 = np.sqrt(R(f_4_4) * (hpf_4_4**2 + hxf_4_4**2))
hc_4_4 = 2 * f_4_4 * hf_4_4

save_strains([f_1_4, f_2_4, f_3_4, f_4_4], [hc_1_4, hc_2_4, hc_3_4, hc_4_4], block_index=4, folder_name=folder_name_s)
del (f_1_4, f_2_4, f_3_4, f_4_4, 
     hc_1_4, hc_2_4, hc_3_4, hc_4_4, 
     hpf_1_4, hpf_2_4, hpf_3_4, hpf_4_4, 
     hxf_1_4, hxf_2_4, hxf_3_4, hxf_4_4)

# Compiled sensitivy curve plot.

fig, axs = plt.subplots(2, 2, figsize=(12, 11), tight_layout=True)

# Read data from lisasens.txt.
data = np.loadtxt("lisasens.txt")
frequencies, Sn = data[:, 0], data[:, 1]
hn = np.sqrt(frequencies * Sn / 2)

ax = axs[0][0]

file_name = "01.pkl"  

([f_1_1, f_2_1, f_3_1, f_4_1], [hc_1_1, hc_2_1, hc_3_1, hc_4_1]) = load_strains(folder_name_s, file_name)

ax.plot(f_1_1, hc_1_1, linewidth=1.4, color="dodgerblue")
ax.plot(f_2_1, hc_2_1, linewidth=1.4, color="crimson")
ax.plot(f_3_1, hc_3_1, linewidth=1.4, color="darkorange")
ax.plot(f_4_1, hc_4_1, linewidth=1.4, color="mediumpurple")
ax.plot(frequencies, hn, "k--", label=r"LISA sensitivity", linewidth=1.4)

ax.set_xlim(lim1, lim2) ; ax.set_ylim(lim3, lim4)
ax.set_xscale("log") ; ax.set_yscale("log")
ax.set_xlabel("Frequency [$\mathrm{Hz}$]") ; ax.set_ylabel("Characteristic Strain")
ax.grid(False) 
ax.set_title(r"MS, no tides")

ax = axs[0][1]

file_name = "02.pkl"  

([f_1_2, f_2_2, f_3_2, f_4_2], [hc_1_2, hc_2_2, hc_3_2, hc_4_2]) = load_strains(folder_name_s, file_name)

ax.plot(f_1_2, hc_1_2, linewidth=1.4, color="dodgerblue")
ax.plot(f_2_2, hc_2_2, linewidth=1.4, color="crimson")
ax.plot(f_3_2, hc_3_2, linewidth=1.4, color="darkorange")
ax.plot(f_4_2, hc_4_2, linewidth=1.4, color="mediumpurple")
ax.plot(frequencies, hn, "k--", label=r"LISA sensitivity", linewidth=1.4)

ax.set_xlim(lim1, lim2) ; ax.set_ylim(lim3, lim4)
ax.set_xscale("log") ; ax.set_yscale("log")
ax.set_xlabel("Frequency [$\mathrm{Hz}$]") ; ax.set_ylabel("Characteristic Strain")
ax.grid(False) 
ax.set_title(r"MS, with tides")

ax = axs[1][0]

file_name = "03.pkl"  

([f_1_3, f_2_3, f_3_3, f_4_3], [hc_1_3, hc_2_3, hc_3_3, hc_4_3]) = load_strains(folder_name_s, file_name)

ax.plot(f_1_3, hc_1_3, linewidth=1.4, color="dodgerblue")
ax.plot(f_2_3, hc_2_3, linewidth=1.4, color="crimson")
ax.plot(f_3_3, hc_3_3, linewidth=1.4, color="darkorange")
ax.plot(f_4_3, hc_4_3, linewidth=1.4, color="mediumpurple")
ax.plot(frequencies, hn, "k--", label=r"LISA sensitivity", linewidth=1.4)

ax.set_xlim(lim1, lim2) ; ax.set_ylim(lim3, lim4)
ax.set_xscale("log") ; ax.set_yscale("log")
ax.set_xlabel("Frequency [$\mathrm{Hz}$]") ; ax.set_ylabel("Characteristic Strain")
ax.grid(False) 
ax.set_title(r"RG, no tides")

ax = axs[1][1]

file_name = "04.pkl" 

([f_1_4, f_2_4, f_3_4, f_4_4], [hc_1_4, hc_2_4, hc_3_4, hc_4_4]) = load_strains(folder_name_s, file_name)

ax.plot(f_1_4, hc_1_4, linewidth=1.4, color="dodgerblue")
ax.plot(f_2_4, hc_2_4, linewidth=1.4, color="crimson")
ax.plot(f_3_4, hc_3_4, linewidth=1.4, color="darkorange")
ax.plot(f_4_4, hc_4_4, linewidth=1.4, color="mediumpurple")
ax.plot(frequencies, hn, "k--", label=r"LISA sensitivity", linewidth=1.4)

ax.set_xlim(lim1, lim2) ; ax.set_ylim(lim3, lim4)
ax.set_xscale("log") ; ax.set_yscale("log")
ax.set_xlabel("Frequency [$\mathrm{Hz}$]") ; ax.set_ylabel("Characteristic Strain")
ax.grid(False) 
ax.set_title(r"RG, with tides")

saver.save_last_figure(fig_folder) 
plt.close()