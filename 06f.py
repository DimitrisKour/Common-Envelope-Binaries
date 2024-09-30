from internal_structure import *
from utils import *
from tidal import *

# Necessary initializations to save figures automatically.
saver = FigureSaver()
fig_folder = "Conclusions/Orbits"

# M = 1.0 

# MS

index = 299
filename1 = "one_solar_mass/trimmed_history.data"
filename2 = "one_solar_mass/profile9.data"

star_age, m1, R1, he_core_mass, he_core_radius, m, dmdr, rho, T, P = internal_structure(filename1=filename1,
                                                                                  filename2=filename2,
                                                                                  index=index)
plt.close()

cs = lambda r, T=T: compute_cs(r, T=T)

plot_GDF(m=m, T=T, rho=rho, P=P, R=R1)
plt.close()

m2 = 1 ; M = m1 + m2 ; mu = (m1*m2)/M # m1 -> Mms, m2 -> Mwd

R2 = R_WD(m2)

# MS - no tides

folder_name = "04a-Results"

file_name = "04a - 01.pkl"
t_RKF, r_RKF, phi_RKF, vr_RKF, vphi_RKF = load_data_from_file(folder_name, file_name)
file_name = "04a - 02.pkl"
t_DP, r_DP, phi_DP, vr_DP, vphi_DP = load_data_from_file(folder_name, file_name)

_, _, x_1, y_1, _, _, _, _, _, _, _, _ = \
get_x_y_coordinates(r_1=r_RKF, phi_1=phi_RKF, vr_1=vr_RKF, vphi_1=vphi_RKF,
                    r_2=r_DP, phi_2=phi_DP, vr_2=vr_DP, vphi_2=vphi_DP,
                    m1=m1, m2=m2)

# MS - with tides

folder_name = "06a-Results"

file_name = "06a - 01.pkl"
t_RKF, r_RKF, phi_RKF, vr_RKF, vphi_RKF = load_data_from_file(folder_name, file_name)
file_name = "06a - 02.pkl"
t_DP, r_DP, phi_DP, vr_DP, vphi_DP = load_data_from_file(folder_name, file_name)

_, _, x_2, y_2, _, _, _, _, _, _, _, _ = \
get_x_y_coordinates(r_1=r_RKF, phi_1=phi_RKF, vr_1=vr_RKF, vphi_1=vphi_RKF,
                    r_2=r_DP, phi_2=phi_DP, vr_2=vr_DP, vphi_2=vphi_DP,
                    m1=m1, m2=m2)

# RG 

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

# RG - no tides

folder_name = "04b-Results"

file_name = "04b - 01.pkl"
t_RKF, r_RKF, phi_RKF, vr_RKF, vphi_RKF = load_data_from_file(folder_name, file_name)
file_name = "04b - 02.pkl"
t_DP, r_DP, phi_DP, vr_DP, vphi_DP = load_data_from_file(folder_name, file_name)

_, _, x_3, y_3, _, _, _, _, _, _, _, _ = \
get_x_y_coordinates(r_1=r_RKF, phi_1=phi_RKF, vr_1=vr_RKF, vphi_1=vphi_RKF,
                    r_2=r_DP, phi_2=phi_DP, vr_2=vr_DP, vphi_2=vphi_DP,
                    m1=m1, m2=m2)

# RG - with tides

folder_name = "06b-Results"

file_name = "06b - 01.pkl"
t_RKF, r_RKF, phi_RKF, vr_RKF, vphi_RKF = load_data_from_file(folder_name, file_name)
file_name = "06b - 02.pkl"
t_DP, r_DP, phi_DP, vr_DP, vphi_DP = load_data_from_file(folder_name, file_name)

_, _, x_4, y_4, _, _, _, _, _, _, _, _ = \
get_x_y_coordinates(r_1=r_RKF, phi_1=phi_RKF, vr_1=vr_RKF, vphi_1=vphi_RKF,
                    r_2=r_DP, phi_2=phi_DP, vr_2=vr_DP, vphi_2=vphi_DP,
                    m1=m1, m2=m2)

plot_compiled_orbits(x_1, y_1,
                         x_2, y_2,
                         x_3, y_3,
                         x_4, y_4,
                         M=1)
saver.save_last_figure(fig_folder) 
plt.close()

# M = 3.0 

# MS

index = 249
filename1 = "three_solar_mass/trimmed_history.data"
filename2 = "three_solar_mass/profile6.data"

star_age, m1, R1, he_core_mass, he_core_radius, m, dmdr, rho, T, P = internal_structure(filename1=filename1,
                                                                                  filename2=filename2,
                                                                                  index=index)
plt.close()

cs = lambda r, T=T: compute_cs(r, T=T)

plot_GDF(m=m, T=T, rho=rho, P=P, R=R1)
plt.close()

m2 = 1 ; M = m1 + m2 ; mu = (m1*m2)/M # m1 -> Mms, m2 -> Mwd

R2 = R_WD(m2)

# MS - no tides

folder_name = "04a-Results"

file_name = "04a - 05.pkl"
t_RKF, r_RKF, phi_RKF, vr_RKF, vphi_RKF = load_data_from_file(folder_name, file_name)
file_name = "04a - 06.pkl"
t_DP, r_DP, phi_DP, vr_DP, vphi_DP = load_data_from_file(folder_name, file_name)

_, _, x_1, y_1, _, _, _, _, _, _, _, _ = \
get_x_y_coordinates(r_1=r_RKF, phi_1=phi_RKF, vr_1=vr_RKF, vphi_1=vphi_RKF,
                    r_2=r_DP, phi_2=phi_DP, vr_2=vr_DP, vphi_2=vphi_DP,
                    m1=m1, m2=m2)

# MS - with tides

folder_name = "06a-Results"

file_name = "06a - 03.pkl"
t_RKF, r_RKF, phi_RKF, vr_RKF, vphi_RKF = load_data_from_file(folder_name, file_name)
file_name = "06a - 04.pkl"
t_DP, r_DP, phi_DP, vr_DP, vphi_DP = load_data_from_file(folder_name, file_name)

_, _, x_2, y_2, _, _, _, _, _, _, _, _ = \
get_x_y_coordinates(r_1=r_RKF, phi_1=phi_RKF, vr_1=vr_RKF, vphi_1=vphi_RKF,
                    r_2=r_DP, phi_2=phi_DP, vr_2=vr_DP, vphi_2=vphi_DP,
                    m1=m1, m2=m2)

# RG 

index = 7764
filename1 = "three_solar_mass/trimmed_history.data"
filename2 = "three_solar_mass/profile160.data"

star_age, m1, R1, he_core_mass, he_core_radius, m, dmdr, rho, T, P = internal_structure(filename1=filename1,
                                                                                  filename2=filename2,
                                                                                  index=index,
                                                                                  GB=True)
plt.close()

plot_GDF(m=m, T=T, rho=rho, P=P, R=R1)
plt.close()

m2 = 1 ; M = m1 + m2 ; mu = (m1*m2)/M # m1 -> Mms, m2 -> Mwd

R2 = R_WD(m2)

# RG - no tides

folder_name = "04b-Results"

file_name = "04b - 03.pkl"
t_RKF, r_RKF, phi_RKF, vr_RKF, vphi_RKF = load_data_from_file(folder_name, file_name)
file_name = "04b - 04.pkl"
t_DP, r_DP, phi_DP, vr_DP, vphi_DP = load_data_from_file(folder_name, file_name)

_, _, x_3, y_3, _, _, _, _, _, _, _, _ = \
get_x_y_coordinates(r_1=r_RKF, phi_1=phi_RKF, vr_1=vr_RKF, vphi_1=vphi_RKF,
                    r_2=r_DP, phi_2=phi_DP, vr_2=vr_DP, vphi_2=vphi_DP,
                    m1=m1, m2=m2)

# RG - with tides

folder_name = "06b-Results"

file_name = "06b - 03.pkl"
t_RKF, r_RKF, phi_RKF, vr_RKF, vphi_RKF = load_data_from_file(folder_name, file_name)
file_name = "06b - 04.pkl"
t_DP, r_DP, phi_DP, vr_DP, vphi_DP = load_data_from_file(folder_name, file_name)

_, _, x_4, y_4, _, _, _, _, _, _, _, _ = \
get_x_y_coordinates(r_1=r_RKF, phi_1=phi_RKF, vr_1=vr_RKF, vphi_1=vphi_RKF,
                    r_2=r_DP, phi_2=phi_DP, vr_2=vr_DP, vphi_2=vphi_DP,
                    m1=m1, m2=m2)

plot_compiled_orbits(x_1, y_1,
                         x_2, y_2,
                         x_3, y_3,
                         x_4, y_4,
                         M=3)
saver.save_last_figure(fig_folder)
plt.savefig("c.png", dpi=400) 
plt.close()

# M = 5.0 

# MS

index = 249
filename1 = "five_solar_mass/trimmed_history.data"
filename2 = "five_solar_mass/profile6.data"

star_age, m1, R1, he_core_mass, he_core_radius, m, dmdr, rho, T, P = internal_structure(filename1=filename1,
                                                                                  filename2=filename2,
                                                                                  index=index)
plt.close()

cs = lambda r, T=T: compute_cs(r, T=T)

plot_GDF(m=m, T=T, rho=rho, P=P, R=R1)
plt.close()

m2 = 1 ; M = m1 + m2 ; mu = (m1*m2)/M # m1 -> Mms, m2 -> Mwd

R2 = R_WD(m2)

# MS - no tides

folder_name = "04a-Results"

file_name = "04a - 07.pkl"
t_RKF, r_RKF, phi_RKF, vr_RKF, vphi_RKF = load_data_from_file(folder_name, file_name)
file_name = "04a - 08.pkl"
t_DP, r_DP, phi_DP, vr_DP, vphi_DP = load_data_from_file(folder_name, file_name)

_, _, x_1, y_1, _, _, _, _, _, _, _, _ = \
get_x_y_coordinates(r_1=r_RKF, phi_1=phi_RKF, vr_1=vr_RKF, vphi_1=vphi_RKF,
                    r_2=r_DP, phi_2=phi_DP, vr_2=vr_DP, vphi_2=vphi_DP,
                    m1=m1, m2=m2)

# MS - with tides

folder_name = "06a-Results"

file_name = "06a - 05.pkl"
t_RKF, r_RKF, phi_RKF, vr_RKF, vphi_RKF = load_data_from_file(folder_name, file_name)
file_name = "06a - 06.pkl"
t_DP, r_DP, phi_DP, vr_DP, vphi_DP = load_data_from_file(folder_name, file_name)

_, _, x_2, y_2, _, _, _, _, _, _, _, _ = \
get_x_y_coordinates(r_1=r_RKF, phi_1=phi_RKF, vr_1=vr_RKF, vphi_1=vphi_RKF,
                    r_2=r_DP, phi_2=phi_DP, vr_2=vr_DP, vphi_2=vphi_DP,
                    m1=m1, m2=m2)

# RG 

index = 3565
filename1 = "five_solar_mass/trimmed_history.data"
filename2 = "five_solar_mass/profile75.data"

star_age, m1, R1, he_core_mass, he_core_radius, m, dmdr, rho, T, P = internal_structure(filename1=filename1,
                                                                                  filename2=filename2,
                                                                                  index=index,
                                                                                  GB=True)
plt.close()

plot_GDF(m=m, T=T, rho=rho, P=P, R=R1)
plt.close()

m2 = 1 ; M = m1 + m2 ; mu = (m1*m2)/M # m1 -> Mms, m2 -> Mwd

R2 = R_WD(m2)

# RG - no tides

folder_name = "04b-Results"

file_name = "04b - 05.pkl"
t_RKF, r_RKF, phi_RKF, vr_RKF, vphi_RKF = load_data_from_file(folder_name, file_name)
file_name = "04b - 06.pkl"
t_DP, r_DP, phi_DP, vr_DP, vphi_DP = load_data_from_file(folder_name, file_name)

_, _, x_3, y_3, _, _, _, _, _, _, _, _ = \
get_x_y_coordinates(r_1=r_RKF, phi_1=phi_RKF, vr_1=vr_RKF, vphi_1=vphi_RKF,
                    r_2=r_DP, phi_2=phi_DP, vr_2=vr_DP, vphi_2=vphi_DP,
                    m1=m1, m2=m2)

# RG - with tides

folder_name = "06b-Results"

file_name = "06b - 05.pkl"
t_RKF, r_RKF, phi_RKF, vr_RKF, vphi_RKF = load_data_from_file(folder_name, file_name)
file_name = "06b - 06.pkl"
t_DP, r_DP, phi_DP, vr_DP, vphi_DP = load_data_from_file(folder_name, file_name)

_, _, x_4, y_4, _, _, _, _, _, _, _, _ = \
get_x_y_coordinates(r_1=r_RKF, phi_1=phi_RKF, vr_1=vr_RKF, vphi_1=vphi_RKF,
                    r_2=r_DP, phi_2=phi_DP, vr_2=vr_DP, vphi_2=vphi_DP,
                    m1=m1, m2=m2)

plot_compiled_orbits(x_1, y_1,
                         x_2, y_2,
                         x_3, y_3,
                         x_4, y_4,
                         M=5)
saver.save_last_figure(fig_folder) 
plt.close()

# M = 10.0 

# MS

index = 274
filename1 = "ten_solar_mass/trimmed_history.data"
filename2 = "ten_solar_mass/profile13.data"

star_age, m1, R1, he_core_mass, he_core_radius, m, dmdr, rho, T, P = internal_structure(filename1=filename1,
                                                                                  filename2=filename2,
                                                                                  index=index)
plt.close()

cs = lambda r, T=T: compute_cs(r, T=T)

plot_GDF(m=m, T=T, rho=rho, P=P, R=R1)
plt.close()

m2 = 1 ; M = m1 + m2 ; mu = (m1*m2)/M # m1 -> Mms, m2 -> Mwd

R2 = R_WD(m2)

# MS - no tides

folder_name = "04a-Results"

file_name = "04a - 09.pkl"
t_RKF, r_RKF, phi_RKF, vr_RKF, vphi_RKF = load_data_from_file(folder_name, file_name)
file_name = "04a - 10.pkl"
t_DP, r_DP, phi_DP, vr_DP, vphi_DP = load_data_from_file(folder_name, file_name)

_, _, x_1, y_1, _, _, _, _, _, _, _, _ = \
get_x_y_coordinates(r_1=r_RKF, phi_1=phi_RKF, vr_1=vr_RKF, vphi_1=vphi_RKF,
                    r_2=r_DP, phi_2=phi_DP, vr_2=vr_DP, vphi_2=vphi_DP,
                    m1=m1, m2=m2)

# MS - with tides

folder_name = "06a-Results"

file_name = "06a - 07.pkl"
t_RKF, r_RKF, phi_RKF, vr_RKF, vphi_RKF = load_data_from_file(folder_name, file_name)
file_name = "06a - 08.pkl"
t_DP, r_DP, phi_DP, vr_DP, vphi_DP = load_data_from_file(folder_name, file_name)

_, _, x_2, y_2, _, _, _, _, _, _, _, _ = \
get_x_y_coordinates(r_1=r_RKF, phi_1=phi_RKF, vr_1=vr_RKF, vphi_1=vphi_RKF,
                    r_2=r_DP, phi_2=phi_DP, vr_2=vr_DP, vphi_2=vphi_DP,
                    m1=m1, m2=m2)

# RG 

index = 1395
filename1 = "ten_solar_mass/trimmed_history.data"
filename2 = "ten_solar_mass/profile61.data"

star_age, m1, R1, he_core_mass, he_core_radius, m, dmdr, rho, T, P = internal_structure(filename1=filename1,
                                                                                 filename2=filename2,
                                                                                 index=index,
                                                                                 GB=True)
plt.close()

plot_GDF(m=m, T=T, rho=rho, P=P, R=R1)
plt.close()

m2 = 1 ; M = m1 + m2 ; mu = (m1*m2)/M # m1 -> Mms, m2 -> Mwd

R2 = R_WD(m2)

# RG - no tides

folder_name = "04b-Results"

file_name = "04b - 07.pkl"
t_RKF, r_RKF, phi_RKF, vr_RKF, vphi_RKF = load_data_from_file(folder_name, file_name)
file_name = "04b - 08.pkl"
t_DP, r_DP, phi_DP, vr_DP, vphi_DP = load_data_from_file(folder_name, file_name)

_, _, x_3, y_3, _, _, _, _, _, _, _, _ = \
get_x_y_coordinates(r_1=r_RKF, phi_1=phi_RKF, vr_1=vr_RKF, vphi_1=vphi_RKF,
                    r_2=r_DP, phi_2=phi_DP, vr_2=vr_DP, vphi_2=vphi_DP,
                    m1=m1, m2=m2)

# RG - with tides

folder_name = "06b-Results"

file_name = "06b - 07.pkl"
t_RKF, r_RKF, phi_RKF, vr_RKF, vphi_RKF = load_data_from_file(folder_name, file_name)
file_name = "06b - 08.pkl"
t_DP, r_DP, phi_DP, vr_DP, vphi_DP = load_data_from_file(folder_name, file_name)

_, _, x_4, y_4, _, _, _, _, _, _, _, _ = \
get_x_y_coordinates(r_1=r_RKF, phi_1=phi_RKF, vr_1=vr_RKF, vphi_1=vphi_RKF,
                    r_2=r_DP, phi_2=phi_DP, vr_2=vr_DP, vphi_2=vphi_DP,
                    m1=m1, m2=m2)

plot_compiled_orbits(x_1, y_1,
                         x_2, y_2,
                         x_3, y_3,
                         x_4, y_4,
                         M=10)
saver.save_last_figure(fig_folder) 
plt.close()