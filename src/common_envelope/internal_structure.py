"""
Retrieves all necessary calculations attained via the MESA codes.
Eventually plots the mass, density and temperature profiles of the evolved star, when it has reached the main sequence stage.
Returns the following:
star_age, star_mass, radius, he_core_mass, he_core_radius, m, rho, T
"""
from dataclasses import dataclass
from pathlib import Path

import matplotlib as mpl
import matplotlib.pyplot as plt
import numpy as np
from scipy.interpolate import PchipInterpolator

from .constants import G, k_B, m_p, rHp
from .mesa_web import read_history, read_profile
from .plotting import rcparams

def _history_values(hist, index):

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

def hist_data(filename, index):
    return _history_values(read_history(filename), index)


def data_profiles(filename):
    return _zone_data(read_profile(filename))


def _zone_data(profiles):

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
                          "pressure": pressure,
                          "sound_speed": np.sqrt(profiles["gamma1"] * pressure / density)}
    
    if len(radius) != profiles["num_zones"] or np.any(np.diff(radius) <= 0):
        raise ValueError(f"Invalid radial mesh for model {model_number}")
    if np.any(np.diff(mass) < 0):
        raise ValueError(f"Enclosed mass decreases outward in model {model_number}")
    for name, values in data_from_profiles.items():
        if np.any(~np.isfinite(values)) or np.any(values <= 0):
            raise ValueError(f"Invalid {name} in model {model_number}")
    return data_from_profiles

def _cell_curve(radius, values, grid):
    if grid == "thesis":
        return PchipInterpolator(radius, values, extrapolate=True)
    if grid != "mesa":
        raise ValueError(f"Unknown thermodynamic grid {grid}")
    # Bundled full-star profiles list outer faces, ordered from the center out.
    # Place cell averages at radial midpoints. Hold the end cells to their faces.
    inner = np.r_[0., radius[:-1]]
    centers = (inner + radius) / 2
    return PchipInterpolator(np.r_[0., centers, radius[-1]],
                             np.r_[values[0], values, values[-1]], extrapolate=False)


def interpolations(data_from_profiles, grid="mesa"):
    """
    Interpolate data_from_profiles to create the profile functions m(r), dmdr(r), rho(r), T(r), and P(r).

    Returns:
    m (callable): Function representing mass as a function of radius.
    dmdr (callable): Function representing the derivative of mass with respect to radius.
    rho (callable): Function representing density as a function of radius.
    T (callable): Function representing temperature as a function of radius.
    P (callable): Function representing pressure as a function of radius.
    """

    radius = data_from_profiles["radius"]
    mass = PchipInterpolator(radius, data_from_profiles["mass"], extrapolate=(grid == "thesis"))
    density = _cell_curve(radius, data_from_profiles["density"], grid)
    temperature = _cell_curve(radius, data_from_profiles["temperature"], grid)
    pressure = _cell_curve(radius, data_from_profiles["pressure"], grid)
    return mass, mass.derivative(), density, temperature, pressure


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
    r = np.linspace(m.x[0], m.x[-1], 1000)

    fig, axs = plt.subplots(1, 4, figsize=(20, 5), tight_layout = True)

    ax = axs[0]
    ax.plot(r, m(r), color = "black")
    ax.set_xlabel(r"$r$ [$R_{\odot}$]") ; ax.set_ylabel(r"$m$ [$M_{\odot}$]")

    ax = axs[1]
    ax.plot(r, rho(r), color = "black")
    ax.set_xlabel(r"$r$ [$R_{\odot}$]") ; ax.set_ylabel(r"$\varrho$ [$M_{\odot}\cdot R_{\odot}^{-3}$]")
    ax.set_yscale("log")

    ax = axs[2]
    ax.plot(r, T(r), color = "black")
    ax.set_xlabel(r"$r$ [$R_{\odot}$]") ; ax.set_ylabel(r"$T$ [$K$]")
    ax.set_yscale("log")
    
    ax = axs[3]
    ax.plot(r, P(r), color = "black")
    ax.set_xlabel(r"$r$ [$R_{\odot}$]") ; ax.set_ylabel(r"$P$ [$M_{\odot}\cdot R_{\odot}\cdot days^{-2}$]")
    ax.set_yscale("log")

def plot_drag(rho, T, P, radius):
    mpl.rcParams.update(rcparams)
    
    def eta(r):
        sigma = np.pi*((2*rHp)**2)
        const = 2*np.sqrt(2)/(3*(np.pi**(3/2)))
        return const * (rho(r)*(k_B**(3/2))*(T(r)**(3/2))) / (np.sqrt(m_p)*sigma*P(r))
    
    r = np.linspace(T.x[0], min(radius, T.x[-1]), 1000)
    
    fig, ax = plt.subplots(1, 1, figsize=(5, 5), tight_layout=True)
    
    ax.plot(r, eta(r), color="black")
    ax.set_xlabel(r"$r$ [$R_{\odot}$]") ; ax.set_ylabel(r"$\eta$ [$M_{\odot}\cdot R_{\odot}^{-1}\cdot days^{-1}$]")
    
def plot_GDF(m, T, rho, P, R):
    mpl.rcParams.update(rcparams)
    
    cs = lambda r, T=T: compute_cs(r, T=T)

    def Mach_number(r):
        return np.sqrt(G*m(r)/r) / cs(r)
    
    r = np.linspace(m.x[0], min(R, m.x[-1]), 1000)
    
    fig, axs = plt.subplots(1, 2, figsize=(10, 5), tight_layout = True)
    
    ax = axs[0]
    ax.plot(r, cs(r), color="black")
    ax.set_xlabel(r"$r$ [$R_{\odot}$]") ; ax.set_ylabel(r"$c_{s}$ [$R_{\odot}\cdot days^{-1}$]")
    
    ax = axs[1]
    ax.plot(r, Mach_number(r), color="black")
    ax.set_xlabel(r"$r$ [$R_{\odot}$]") ; ax.set_ylabel(r"$v/c_{s}$")
    
@dataclass
class StellarProfile:
    values: tuple
    sound_speed: PchipInterpolator
    metadata: dict


def load_profile_files(history_file, profile_file, *, expected_model=None, grid="mesa"):
    """Match the radial mesh to its MESA snapshot, including restarted histories."""
    profile = read_profile(profile_file)
    model = int(profile["model_number"])
    if expected_model is not None and model != expected_model:
        raise ValueError(f"{profile_file}: expected model {expected_model}, found {model}")
    hist = read_history(history_file)
    matches = np.flatnonzero(hist["model_number"] == model)
    if not len(matches):
        raise ValueError(f"{history_file}: missing model {model}")
    row = int(matches[-1])  # MESA appends replacement models after a restart.
    for field in ("star_age", "star_mass", "he_core_mass"):
        if not np.isclose(hist[field][row], profile[field], rtol=1e-9, atol=1e-14):
            raise ValueError(f"{profile_file}: {field} disagrees with history for model {model}")
    age, mass, radius, core_mass, core_radius = _history_values(hist, row)
    data = _zone_data(profile)
    if not (np.isclose(radius, data["radius"][-1], rtol=1e-8, atol=0)
            and np.isclose(mass, data["mass"][-1], rtol=1e-8, atol=0)):
        raise ValueError(f"{profile_file}: outer radius or enclosed mass disagrees with history")
    if not (0 <= core_mass <= mass and 0 <= core_radius <= radius):
        raise ValueError(f"{profile_file}: invalid helium core")
    mesh_radius = radius if grid == "thesis" else data["radius"][-1]
    values = (age, mass, mesh_radius, core_mass, core_radius, *interpolations(data, grid))
    sound_speed = _cell_curve(data["radius"], data["sound_speed"], grid)
    metadata = dict(profile_grid=grid, profile=Path(profile_file).name, model_number=model, history_index=row,
                    star_age_years=float(age), num_zones=len(data["radius"]))
    return StellarProfile(values, sound_speed, metadata)


def internal_structure(filename1, filename2, index, GB=False, *, plot=True):
    model = load_profile_files(filename1, filename2)
    if index != model.metadata["history_index"]:
        raise ValueError(f"Requested history index {index} disagrees with {model.metadata}")
    if plot:
        m, _, rho, T, P = model.values[5:]
        plot_internal_structure(m, rho, T, P, {"radius": m.x}, GB)
    return model.values
