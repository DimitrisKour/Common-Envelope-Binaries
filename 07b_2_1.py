from internal_structure import *
from utils import *
from ode_integrators import *

# Necessary initializations to save figures automatically.
saver = FigureSaver()
fig_folder = "07b-Results/02" 
# Folder to save orbit coordinates.
folder_name = "07b-Results"

# -----------------------------------------------------------------------------------------
# Some hard coded utility functions.
# -----------------------------------------------------------------------------------------

# GDF.

def F(r, phi, vr, vphi, GB=False):
    v = np.sqrt((vr**2) + (r**2)*(vphi**2))
    Mach = v/cs(r)
    if GB == False:
        bmin = (G * m2)/(v**2)
    else:
        rcoll = he_core_radius + R2
        bmin = max((G * m2)/(v**2), rcoll)
    bmax = 2*r
    Lambda = bmax/bmin
    
    a = 2*np.pi*(G**2)*m2*rho(r) / (v**3)
    
    if (Mach<1):
        return a*np.log(((1+Mach)/(1-Mach))*np.exp(-2*Mach))
    else:
        return a*np.log(Lambda**2 - ((Lambda**2)/(Mach**2)))

# Defining f_i for the RKF method.

def f1(t, r, phi, vr, vphi):
    # \dot{r}
    return vr

def f2(t, r, phi, vr, vphi):
    # \dot{\phi}
    return vphi

def f3(t, r, phi, vr, vphi, GB=True):
    # \dot{v}_{r}
    if r <= R1:
        return r*(vphi**2) - G*(m(r) + m2)/(r**2) - F(r, phi, vr, vphi, GB=False)*vr
    else:
        return r*(vphi**2) - G*M/(r**2) 

def f4(t, r, phi, vr, vphi, GB=True):
    # \dot{v}_{\phi}
    if r <= R1:
        return -2*(vr/r)*vphi - F(r, phi, vr, vphi, GB=False)*vphi
    else:
        return -2*(vr/r)*vphi
    
gamma = 5/3

def cs(r):
    return np.sqrt(gamma*k_B*T(r)/m_p)

# A readjusted definition of F that takes in and returns arrays. This will be needed for plotting later on.
def F_plot(r, phi, vr, vphi):
    r_less_than_R1 = r < R1

    if np.any(r_less_than_R1):
        r_masked = r[r_less_than_R1]
        v = np.sqrt((vr**2) + (r**2)*(vphi**2))
        v_masked = v[r_less_than_R1]
        cs_masked = cs(r_masked)
        Mach = v_masked / cs_masked
        Mach_less_than_1 = Mach < 1

        bmin = np.maximum((G * m2) / (v_masked**2), he_core_radius + R2)
        bmax = 2 * r_masked

        a = 2 * np.pi * (G**2) * m2 * rho(r_masked) / (v_masked**2)

        # Calculate values based on conditions.
        if np.any(Mach_less_than_1):
            result_for_mach_less_than_1 = np.where(Mach < 1, a * np.log((1 + Mach) / (1 - Mach) * np.exp(-2 * Mach)), 0)
        else:
            result_for_mach_less_than_1 = 0
        if np.any(~Mach_less_than_1):
            result_for_mach_greater_than_1 = np.where(~Mach_less_than_1, a * np.log((bmax**2) - (bmin**2) / (Mach**2)), 0)
        else:
            result_for_mach_greater_than_1 = 0

        result = np.zeros_like(r)
        result[r_less_than_R1] = result_for_mach_less_than_1 + result_for_mach_greater_than_1

        return result
    else:
        return np.zeros_like(r)

# Norm of F_GDF based on circular motion conditions, for qualitative purposes.
def F_GDF(r):
    v = np.sqrt(G * (m(r) + m2) / r)
    Mach = v / cs(r)
    rcoll = he_core_radius + R2
    bmin = np.maximum((G * m2)/(v**2), rcoll)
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

    return result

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

plot_GDF(m=m, T=T, rho=rho, P=P, R=R1)
plt.close()

m2 = 1 ; M = m1 + m2 ; mu = (m1*m2)/M # m1 -> Mms, m2 -> Mwd

R2 = R_WD(m2)

# rt = tidal_disruption_radius(M_WD=m2, R_WD=R2, M_core=he_core_mass, R_core=he_core_radius)

# print(f"Tidal Disruption Radius: {rt:.3f} [Rsun].")

print(f"Giant Star Radius: {R1:.3f} [Rsun], White Dwarf Radius: {R2:.3f} [Rsun], Giant Star Surface Temperature: {T(R1):.3f} [K].")

r0 = R1-R2 ; phi0 = 0
vr0 = 0 ; vphi0 = 1.01 * np.sqrt((G*M/(r0**3)))
Timescale = np.sqrt((4*(np.pi**2)*(r0**3))/(G*M))
print(f"Gravitational Timescale: {Timescale:.5f} days")

max_t = 100000000
t0 = 0 ; tf = max_t*Timescale ; h1 = 1e-4 ; h2 = 1e-4 ; sensitivity1 = R1 ; sensitivity2 = 1.2

t_RKF, r_RKF, phi_RKF, vr_RKF, vphi_RKF = RKF_system_4(he_core_radius, 6*R2,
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
file_name = "07b - 03.pkl"
save_data_to_file(data_dict, folder_name, file_name)