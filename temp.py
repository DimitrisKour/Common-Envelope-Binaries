from waveforms import *
from internal_structure import *
from utils import *

saver = FigureSaverSensitivity()
fig_folder = "Strong-Results"

M_chirp = []

# -----------------------------------------------------------------------------------------
# RMS - WD Binaries.
# -----------------------------------------------------------------------------------------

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

M_chirp.append((mu**(3/5)) * (M**(2/5)))

file_name = "04a - 02.pkl"
t_DP, r_DP, phi_DP, vr_DP, vphi_DP = load_data_from_file(folder_name, file_name)
t_1, hpt_1, hxt_1, f_1, hpf_1, hxf_1 = h(t_DP, r_DP, phi_DP, vr_DP, vphi_DP, m1, m2, d=15, phi_n=0, theta_n=np.pi/2)

# -----------------------------------------------------------------------------------------
# RGB - WD Binaries.
# -----------------------------------------------------------------------------------------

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

M_chirp.append((mu**(3/5)) * (M**(2/5)))

file_name = "04b - 02.pkl"
t_DP, r_DP, phi_DP, vr_DP, vphi_DP = load_data_from_file(folder_name, file_name)
t_2, hpt_2, hxt_2, f_2, hpf_2, hxf_2 = h(t_DP, r_DP, phi_DP, vr_DP, vphi_DP, m1, m2, d=15, phi_n=0, theta_n=np.pi/2)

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

M_chirp.append((mu**(3/5)) * (M**(2/5)))

file_name = "04b - 04.pkl"
t_DP, r_DP, phi_DP, vr_DP, vphi_DP = load_data_from_file(folder_name, file_name)
t_3, hpt_3, hxt_3, f_3, hpf_3, hxf_3 = h(t_DP, r_DP, phi_DP, vr_DP, vphi_DP, m1, m2, d=15, phi_n=0, theta_n=np.pi/2)

# Sensitivity Curves

Sensitivity_Curves_strong(t_1, f_1, hpf_1, hxf_1,
                          t_2, f_2, hpf_2, hxf_2,
                          t_3, f_3, hpf_3, hxf_3,
                          M_chirp,
                          lim1=1e-5, lim2=1e-1, lim3=10**(-22.5), lim4=1e-15)
saver.save_last_figure(fig_folder)
plt.show()