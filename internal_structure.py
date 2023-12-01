"""
Retrieves all necessary calculations attained via the MESA codes.
Eventually plots the mass, density and temperature profiles of the evolved star, when it has reached the main sequence stage.
Returns the following:
star_age, star_mass, radius, he_core_mass, he_core_radius, m, rho, T
"""
from utils import *
from mesa_web import *

# ----------------------------------------------------------------------------
# Define some constants.
# ----------------------------------------------------------------------------

# Defining c in R_sun * days^{-1}.

c = 3 * 1e8 * (1.43678e-9) * (1.1574e-5)**(-1)

# Defining G in Rsun^3 * Msun^(-1) * days^(-2).

G = 6.67e-11 * (1.43678e-9)**3 * (5e-31)**(-1) * (1.1574e-5)**(-2)

# Defining k_B in Rsun^2 * Msun * days^(-2) * K^(-1)

k_B = 1.380649 * 10**(-23) * (1.43678e-9)**(2) * (5e-31) * (1.1574e-5)**(-2)

# Defining the proton mass in Msun.

m_p = 1.67262192 * (10**(-27)) * (5e-31)

# Defining the radius of H+ in Rsun.

rHp = 10 * 10**(-12) * 1.4367816091954e-9

# ----------------------------------------------------------------------------
# Define utility functions for extracting data from the MESA codes.
# ----------------------------------------------------------------------------

def hist_data(filename, index):
    hist = read_history(filename)

    # Analyzing the history dictionary.

    model_number = hist["model_number"][index]
    star_age = hist["star_age"][index]
    star_mass = hist["star_mass"][index]
    radius = 10**hist["log_R"][index]
    he_core_mass = hist["he_core_mass"][index]
    he_core_radius = hist["he_core_radius"][index]

    data_hist = {"model number" : model_number,
            "star age" : star_age,
            "star mass" : star_mass,
            "radius" : radius,
            "Helium Core Mass" : he_core_mass,
            "Helium Core Radius" : he_core_radius}
    
    print("Data from trimmed_hist:\n")
    for key, value in data_hist.items():
        print(key, ":", value) 
        
    return star_age, star_mass, radius, he_core_mass, he_core_radius

def data_profiles(filename):
    profiles = read_profile(filename)

    # rho in units [Msun * Rsun^(-3)]
    rho_to_stellar = 5.0e-34 * (1.436781609e-11)**(-3)
    P_to_stellar = 1e-1 * (5e-31) * (1.4367816091954e-9)**(-1) * (1.15740741*1e-5)**(-2)

    # Creating a dictionary with the necessary profiles

    model_number = profiles["model_number"]
    star_age = profiles["star_age"]
    mass = profiles["mass"]
    radius = profiles["radius"]
    density = (10**profiles["logRho"]) * rho_to_stellar
    temperature = 10**profiles["logT"]
    pressure = profiles["pressure"] * P_to_stellar
    
    print("\nData from profiles:\n")
    print(f"Model number: {model_number}\nStar age: {star_age} [years].")

    data_from_profiles = {"radius" : radius,
                          "mass" : mass,
                          "density" : density,
                          "temperature" : temperature,
                          "pressure": pressure}
    
    return data_from_profiles

def interpolations(data_from_profiles):
    """
    Interpolate data_from_profiles to create the profile functions m(r), dmdr(r), rho(r), T(r), and P(r).

    Returns:
    m (callable): Function representing mass as a function of radius.
    dmdr (callable): Function representing the derivative of mass with respect to radius.
    rho (callable): Function representing density as a function of radius.
    T (callable): Function representing temperature as a function of radius.
    P (callable): Function representing pressure as a function of radius.
    """

    def m(r):
        temp = PchipInterpolator(data_from_profiles["radius"], data_from_profiles["mass"])
        return temp(r)

    def dmdr(r):
        temp = PchipInterpolator(data_from_profiles["radius"], data_from_profiles["mass"])
        return temp.derivative()(r)

    def rho(r):
        temp = PchipInterpolator(data_from_profiles["radius"], data_from_profiles["density"])
        return temp(r)

    def T(r):
        temp = PchipInterpolator(data_from_profiles["radius"], data_from_profiles["temperature"])
        return temp(r)
    
    def P(r):
        temp = PchipInterpolator(data_from_profiles["radius"], data_from_profiles["pressure"])
        return temp(r)
    
    return m, dmdr, rho, T, P

# def compute_cs(R, rho, P):
#     """
#     Compute the sound speed as a function of radius.

#     Parameters:
#     - R: Maximum radius for computation
#     - rho: Interpolating function for density as a function of radius
#     - P: Interpolating function for pressure as a function of radius

#     Returns:
#     - cs_interpolator: Interpolating function for the sound speed as a function of radius
#     """

#     r = np.linspace(1e-5, R, int(1e4))

#     # Compute the gradients of P and rho with respect to r
#     dP_dr = np.gradient(P(r), r)
#     drho_dr = np.gradient(rho(r), r)

#     # Compute the sound speed squared
#     cs_squared = np.abs(dP_dr / drho_dr)

#     # Take the square root to get the sound speed
#     cs = np.sqrt(cs_squared)

#     # Create an interpolating function for cs
#     cs_interpolator = PchipInterpolator(r, cs)

#     return cs_interpolator

def compute_cs(r, T, gamma=5/3):

    return np.sqrt(gamma*k_B*T(r)/m_p)

# ----------------------------------------------------------------------------
# Define some plotting functions related to stellar structure.
# ----------------------------------------------------------------------------

def plot_internal_structure(m, rho, T, P, data_from_profiles, GB=False):
    mpl.rcParams.update(rcparams)
    # Plot the profiles m(r), rho(r), T(r).
    r = np.linspace(1e-5, data_from_profiles["radius"][-1], 1000)

    fig, axs = plt.subplots(1, 4, figsize=(20, 5), tight_layout = True)

    ax = axs[0]
    ax.plot(r, m(r), color = "black")
    ax.set_xlabel(r"$r\quad [R_{\odot}]$") ; ax.set_ylabel(r"$m\quad [M_{\odot}]$")

    ax = axs[1]
    ax.plot(r, rho(r), color = "black")
    ax.set_xlabel(r"$r\quad [R_{\odot}]$") ; ax.set_ylabel(r"$\varrho\quad [M_{\odot}\cdot R_{\odot}^{-3}]$")
    ax.set_yscale("log")

    ax = axs[2]
    ax.plot(r, T(r), color = "black")
    ax.set_xlabel(r"$r\quad [R_{\odot}]$") ; ax.set_ylabel(r"$T\quad [K]$")
    ax.set_yscale("log")
    
    ax = axs[3]
    ax.plot(r, P(r), color = "black")
    ax.set_xlabel(r"$r\quad [R_{\odot}]$") ; ax.set_ylabel(r"$P\quad [M_{\odot}\cdot R_{\odot}\cdot days^{-2}]$")
    ax.set_yscale("log")

def plot_drag(rho, T, P, radius):
    mpl.rcParams.update(rcparams)
    
    def eta(r):
        sigma = np.pi*((2*rHp)**2)
        const = 2*np.sqrt(2)/(3*(np.pi**(3/2)))
        return const * (rho(r)*(k_B**(3/2))*(T(r)**(3/2))) / (np.sqrt(m_p)*sigma*P(r))
    
    r = np.linspace(1e-5, radius, 1000)
    
    fig, ax = plt.subplots(1, 1, figsize=(5, 5), tight_layout=True)
    
    ax.plot(r, eta(r), color="black")
    ax.set_xlabel(r"$r\quad [R_{\odot}]$") ; ax.set_ylabel(r"$\eta\quad [M_{\odot}\cdot R_{\odot}^{-1}\cdot days^{-1}]$")
    
def plot_GDF(m, T, rho, P, R):
    mpl.rcParams.update(rcparams)
    
    cs = lambda r, T=T: compute_cs(r, T=T)

    def Mach_number(r):
        return np.sqrt(G*m(r)/r) / cs(r)
    
    r = np.linspace(1e-5, R, 1000)
    
    fig, axs = plt.subplots(1, 2, figsize=(10, 5), tight_layout = True)
    
    ax = axs[0]
    ax.plot(r, cs(r), color="black")
    ax.set_xlabel(r"$r\quad [R_{\odot}]$") ; ax.set_ylabel(r"$c_{s}\quad [R_{\odot}\cdot days^{-1}]$")
    
    ax = axs[1]
    ax.plot(r, Mach_number(r), color="black")
    ax.set_xlabel(r"$r\quad [R_{\odot}]$") ; ax.set_ylabel(r"$v/c_{s}$")
    
def internal_structure(filename1, filename2, index, GB=False):
    star_age, star_mass, radius, he_core_mass, he_core_radius = hist_data(filename1, index)
    
    data_from_profiles = data_profiles(filename2)
    m, dmdr, rho, T, P = interpolations(data_from_profiles=data_from_profiles)
    plot_internal_structure(m=m, rho=rho, T=T, P=P, data_from_profiles=data_from_profiles, GB=GB)
    
    return star_age, star_mass, radius, he_core_mass, he_core_radius, m, dmdr, rho, T, P  
