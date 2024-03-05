from internal_structure import *
from utils import *

saver = FigureSaver()
fig_folder = "04c-Comparisons"

# Utilities for plotting.

def F_GDF(m1, m2, R1, R2, rho, cs):

    r = np.linspace(R2, R1, 10000)

    v = np.sqrt(G * (m1 + m2) / r)
    Mach = v / cs(r)
    bmin = np.maximum((G * m2) / (v**2), R2)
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

    return r, result

# -----------------------------------------------------------------------------------------
# Solution 01a: Initial conditions for circular Keplerian orbit - M=1.0.
# -----------------------------------------------------------------------------------------

# MS.

index = 299
filename1 = "one_solar_mass/trimmed_history.data"
filename2 = "one_solar_mass/profile9.data"

star_age, m1_1, R1_1, he_core_mass, he_core_radius, m_1, dmdr, rho_1, T, P = internal_structure(filename1=filename1,
                                                                                  filename2=filename2,
                                                                                  index=index)
plt.close()

cs_1 = lambda r, T=T: compute_cs(r, T=T)

m2 = 1 ; M = m1_1 + m2 ; mu = (m1_1*m2)/M # m1 -> Mms, m2 -> Mwd

R2 = R_WD(m2)

# RG.

index = 799
filename1 = "one_solar_mass/trimmed_history.data"
filename2 = "one_solar_mass/profile20.data"

star_age, m1_2, R1_2, he_core_mass, he_core_radius, m_2, dmdr, rho_2, T, P = internal_structure(filename1=filename1,
                                                                                  filename2=filename2,
                                                                                  index=index,
                                                                                  GB=True)
plt.close()

cs_2 = lambda r, T=T: compute_cs(r, T=T)

m2 = 1 ; M = m1_2 + m2 ; mu = (m1_2*m2)/M # m1 -> Mms, m2 -> Mwd

R2 = R_WD(m2)

plot_F_comparison(m1_1, R1_1, m_1, rho_1, cs_1,
                  m1_2, R1_2, m_2, rho_2, cs_2,
                  m2, R2,
                  F=F_GDF, type="GDF", mass_string=1)
saver.save_last_figure(fig_folder) 
plt.close()

# -----------------------------------------------------------------------------------------
# Solution 02a: Initial conditions for circular Keplerian orbit - M=3.0.
# -----------------------------------------------------------------------------------------

# MS.

index = 249
filename1 = "three_solar_mass/trimmed_history.data"
filename2 = "three_solar_mass/profile6.data"

star_age, m1_1, R1_1, he_core_mass, he_core_radius, m_1, dmdr, rho_1, T, P = internal_structure(filename1=filename1,
                                                                                  filename2=filename2,
                                                                                  index=index)
plt.close()

cs_1 = lambda r, T=T: compute_cs(r, T=T)

m2 = 1 ; M = m1_1 + m2 ; mu = (m1_1*m2)/M # m1 -> Mms, m2 -> Mwd

R2 = R_WD(m2)

# RG.

index = 7764
filename1 = "three_solar_mass/trimmed_history.data"
filename2 = "three_solar_mass/profile160.data"

star_age, m1_2, R1_2, he_core_mass, he_core_radius, m_2, dmdr, rho_2, T, P = internal_structure(filename1=filename1,
                                                                                  filename2=filename2,
                                                                                  index=index,
                                                                                  GB=True)
plt.close()

cs_2 = lambda r, T=T: compute_cs(r, T=T)

m2 = 1 ; M = m1_2 + m2 ; mu = (m1_2*m2)/M # m1 -> Mms, m2 -> Mwd

R2 = R_WD(m2)

plot_F_comparison(m1_1, R1_1, m_1, rho_1, cs_1,
                  m1_2, R1_2, m_2, rho_2, cs_2,
                  m2, R2,
                  F=F_GDF, type="GDF", mass_string=3)
saver.save_last_figure(fig_folder) 
plt.close()

# -----------------------------------------------------------------------------------------
# Solution 03a: Initial conditions for circular Keplerian orbit - M=5.0.
# -----------------------------------------------------------------------------------------

# MS.

index = 249
filename1 = "five_solar_mass/trimmed_history.data"
filename2 = "five_solar_mass/profile6.data"

star_age, m1_1, R1_1, he_core_mass, he_core_radius, m_1, dmdr, rho_1, T, P = internal_structure(filename1=filename1,
                                                                                  filename2=filename2,
                                                                                  index=index)
plt.close()

cs_1 = lambda r, T=T: compute_cs(r, T=T)

m2 = 1 ; M = m1_1 + m2 ; mu = (m1_1*m2)/M # m1 -> Mms, m2 -> Mwd

R2 = R_WD(m2)

# RG.

index = 3565
filename1 = "five_solar_mass/trimmed_history.data"
filename2 = "five_solar_mass/profile75.data"

star_age, m1_2, R1_2, he_core_mass, he_core_radius, m_2, dmdr, rho_2, T, P = internal_structure(filename1=filename1,
                                                                                  filename2=filename2,
                                                                                  index=index,
                                                                                  GB=True)
plt.close()

cs_2 = lambda r, T=T: compute_cs(r, T=T)

m2 = 1 ; M = m1_2 + m2 ; mu = (m1_2*m2)/M # m1 -> Mms, m2 -> Mwd

R2 = R_WD(m2)

plot_F_comparison(m1_1, R1_1, m_1, rho_1, cs_1,
                  m1_2, R1_2, m_2, rho_2, cs_2,
                  m2, R2,
                  F=F_GDF, type="GDF", mass_string=5)
saver.save_last_figure(fig_folder) 
plt.close()

# -----------------------------------------------------------------------------------------
# Solution 04a: Initial conditions for circular Keplerian orbit - M=10.0.
# -----------------------------------------------------------------------------------------

# MS.

index = 274
filename1 = "ten_solar_mass/trimmed_history.data"
filename2 = "ten_solar_mass/profile13.data"

star_age, m1_1, R1_1, he_core_mass, he_core_radius, m_1, dmdr, rho_1, T, P = internal_structure(filename1=filename1,
                                                                                  filename2=filename2,
                                                                                  index=index)
plt.close()

cs_1 = lambda r, T=T: compute_cs(r, T=T)

m2 = 1 ; M = m1_1 + m2 ; mu = (m1_1*m2)/M # m1 -> Mms, m2 -> Mwd

R2 = R_WD(m2)

# RG.

index = 1395
filename1 = "ten_solar_mass/trimmed_history.data"
filename2 = "ten_solar_mass/profile61.data"

star_age, m1_2, R1_2, he_core_mass, he_core_radius, m_2, dmdr, rho_2, T, P = internal_structure(filename1=filename1,
                                                                                 filename2=filename2,
                                                                                 index=index,
                                                                                 GB=True)
plt.close()

cs_2 = lambda r, T=T: compute_cs(r, T=T)

m2 = 1 ; M = m1_2 + m2 ; mu = (m1_2*m2)/M # m1 -> Mms, m2 -> Mwd

R2 = R_WD(m2)

plot_F_comparison(m1_1, R1_1, m_1, rho_1, cs_1,
                  m1_2, R1_2, m_2, rho_2, cs_2,
                  m2, R2,
                  F=F_GDF, type="GDF", mass_string=10)
saver.save_last_figure(fig_folder) 
plt.close()

# -----------------------------------------------------------------------------------------
# End of code.
# -----------------------------------------------------------------------------------------