import numpy as np
import scipy.signal as signal
from scipy.interpolate import PchipInterpolator
from .constants import G, c, k_B, m_p

def energy(r_1, phi_1, vr_1, vphi_1,
           r_2, phi_2, vr_2, vphi_2,
           G, m1, m2):
    
    """
    Returns the Energy calculated by the two numerical methods in the order: E_1, E_2.
    """
    
    E_1 = np.zeros_like(r_1)
    E_2 = np.zeros_like(r_2)

    for i in range(len(r_1)):
        M = m1 + m2 ; mu = (m1*m2) / M
        E_1[i] = (mu/2)*(vr_1[i]**2 + (r_1[i]**2)*(vphi_1[i]**2)) - G*M*mu/r_1[i]

    for i in range(len(r_2)):
        M = m1 + m2 ; mu = (m1*m2) / M
        E_2[i] = (mu/2)*(vr_2[i]**2 + (r_2[i]**2)*(vphi_2[i]**2)) - G*M*mu/r_2[i]
    
    return E_1, E_2

def wrap_to_2pi(angle):
    """
    Convert a list of angles to their equivalent values in the range [0, 2*pi].
    """
    angle %= 2*np.pi
    
    if angle < 0:
        angle += 2*np.pi
    
    return angle

def velocity(r_1, phi_1, vr_1, vphi_1,
             r_2, phi_2, vr_2, vphi_2):
    
    """
    Returns the norm of the velocity in polar coordinates based on the orbital coordinates for two numerical methods in the order:
    v_1, v_2.
    """
    
    r_1 = np.array(r_1) ; phi_1 = np.array(phi_1) ; vr_1 = np.array(vr_1) ; vphi_1 = np.array(vphi_1)
    r_2 = np.array(r_2) ; phi_2 = np.array(phi_2) ; vr_2 = np.array(vr_2) ; vphi_2 = np.array(vphi_2)
    v_1 = np.zeros_like(r_1) ; v_2 = np.zeros_like(r_2)
    
    v_1[:] = np.sqrt((vr_1[:]**2) + (r_1[:]**2)*(vphi_1[:]**2))
    v_2[:] = np.sqrt((vr_2[:]**2) + (r_2[:]**2)*(vphi_2[:]**2))
    
    return v_1, v_2

def eccentricity(t_1, r_1, phi_1, vr_1, vphi_1,
                 t_2, r_2, phi_2, vr_2, vphi_2,
                 max_t1, max_t2):
    
    """
    Calculates the local minima and maxima of the orbital separation r that is calculated with two numerical methods,
    as well as the values of the angles at the corresponding positions. Using these measurements, the eccentricity is also calculated for each method. 
    Returns the following numpy arrays:
    t, t_phi_max, t_phi_min, phi_max_1, phi_min_1, phi_max_2, phi_min_2, e_1, e_2,
    trp_1, te_1, rp_1, e_dot_1, rp_dot_1, mean_e_1, mean_rp_1, trp_2, te_2, rp_2, e_dot_2, rp_dot_2, mean_e_2, mean_rp_2
    """
    
    e_1 = [] ; e_2 = []
    
    t_2 = np.array(t_2)
    t_1 = np.array(t_1)
    r_2 = np.array(r_2)
    r_1 = np.array(r_1)
    phi_2 = np.array(phi_2)
    phi_1 = np.array(phi_1)
    
    max_indices_2 = signal.argrelextrema(r_2, np.greater)[0]
    min_indices_2 = signal.argrelextrema(r_2, np.less)[0]
    r_max_2 = r_2[max_indices_2]
    r_min_2 = r_2[min_indices_2]
    phi_max_2 = phi_2[max_indices_2]
    phi_min_2 = phi_2[min_indices_2]
    
    if len(max_indices_2) > 0:
        for i in range(len(max_indices_2)):
            phi_max_2[i] = wrap_to_2pi(phi_max_2[i])
    else:
        phi_max_2 = np.array([0])
    if len(min_indices_2) > 0:
        for i in range(len(min_indices_2)):
            phi_min_2[i] = wrap_to_2pi(phi_min_2[i])
    else:
        phi_min_2 = np.array([0])
    
    max_indices_1 = signal.argrelextrema(r_1, np.greater)[0]
    min_indices_1 = signal.argrelextrema(r_1, np.less)[0]
    r_max_1 = r_1[max_indices_1]
    r_min_1 = r_1[min_indices_1]
    phi_max_1 = phi_1[max_indices_1]
    phi_min_1 = phi_1[min_indices_1]
    
    if len(max_indices_1) > 0:
        for i in range(len(max_indices_1)):
            phi_max_1[i] = wrap_to_2pi(phi_max_1[i])
    else:
        phi_max_1 = np.array([0])
    if len(min_indices_1) > 0:
        for i in range(len(min_indices_1)):
            phi_min_1[i] = wrap_to_2pi(phi_min_1[i])
    else:
        phi_min_1 = np.array([0])
     
    if len(r_min_1) == 0 or len(r_max_1) == 0:
        e_1 = np.array([0])
        te_1 = np.array([0])
    elif len(r_min_1) <= len(r_max_1):
        te_1 = t_1[min_indices_1]
        for i in range(len(r_min_1)):   
            e_1.append((r_max_1[i] - r_min_1[i]) / (r_max_1[i] + r_min_1[i]))
    else:
        te_1 = t_1[max_indices_1]
        for i in range(len(r_max_1)):   
            e_1.append((r_max_1[i] - r_min_1[i]) / (r_max_1[i] + r_min_1[i]))

    if len(r_min_2) == 0 or len(r_max_2) == 0:
        e_2 = np.array([0])
        te_2 = np.array([0])
    elif len(r_min_2) <= len(r_max_2):
        te_2 = t_2[min_indices_2]
        for i in range(len(r_min_2)):   
            e_2.append((r_max_2[i] - r_min_2[i]) / (r_max_2[i] + r_min_2[i]))
    else:
        te_2 = t_2[max_indices_2]
        for i in range(len(r_max_2)):   
            e_2.append((r_max_2[i] - r_min_2[i]) / (r_max_2[i] + r_min_2[i]))
    
    t_e1 = np.linspace(0, max_t1, len(e_1))
    t_e2 = np.linspace(0, max_t2, len(e_2))
    t_phi_max_1 = np.linspace(0, max_t1, len(phi_max_1))
    t_phi_min_1 = np.linspace(0, max_t1, len(phi_min_1))
    t_phi_max_2 = np.linspace(0, max_t2, len(phi_max_2))
    t_phi_min_2 = np.linspace(0, max_t2, len(phi_min_2))
    
    # Compute dot{r}_{p} and \dot{e}.
    # Method 1
    if len(min_indices_1) > 0:
        trp_1 = t_1[min_indices_1]
        rp_1 = r_1[min_indices_1]
    else:
        trp_1 = np.array([0])
        rp_1 = np.array([0])

    if len(e_1) > 1 and len(te_1) > 1:
        e_dot_1 = np.gradient(e_1, te_1)
    else:
        e_dot_1 = np.array([0])

    if len(rp_1) > 1 and len(trp_1) > 1:
        rp_dot_1 = np.gradient(rp_1, trp_1)
    else:
        rp_dot_1 = np.array([0])

    mean_rp_1 = np.mean(rp_dot_1)
    mean_e_1 = np.mean(e_dot_1)

    # Method 2
    if len(min_indices_2) > 0:
        trp_2 = t_2[min_indices_2]
        rp_2 = r_2[min_indices_2]
    else:
        trp_2 = np.array([0])
        rp_2 = np.array([0])

    if len(e_2) > 1 and len(te_2) > 1:
        e_dot_2 = np.gradient(e_2, te_2)
    else:
        e_dot_2 = np.array([0])
    if len(rp_2) > 1 and len(trp_2) > 1:
        rp_dot_2 = np.gradient(rp_2, trp_2)
    else:
        rp_dot_2 = np.array([0])

    mean_rp_2 = np.mean(rp_dot_2)
    mean_e_2 = np.mean(e_dot_2)
    
    return t_e1, t_e2, t_phi_max_1, t_phi_min_1, t_phi_max_2, t_phi_min_2, phi_max_2, phi_min_2, phi_max_1, phi_min_1, e_2, e_1, \
           trp_1, te_1, rp_1, e_dot_1, rp_dot_1, mean_e_1, mean_rp_1, trp_2, te_2, rp_2, e_dot_2, rp_dot_2, mean_e_2, mean_rp_2

def get_x_y_coordinates(r_1, phi_1, vr_1, vphi_1,
                        r_2, phi_2, vr_2, vphi_2,
                        m1, m2):
    
    """
    Calculates the x and y coordinates of the orbital separation from the correpsonding r and phi coordinates attained from
    the numerical solutions of two different methods. Also calculates the orbit of each star, assuming that R_{CM}=0.
    
    Returns the following lists: 
    x_1, y_1, x_2, y_2, x1_1, x2_1, y1_1, y2_1, x1_2, x2_2, y1_2, y2_2
    """

    # Getting the x and y coordinates of the orbital separation r.
    
    x_1 = np.zeros_like(r_1) ; y_1 = np.zeros_like(r_1)
    x_2 = np.zeros_like(r_2) ; y_2 = np.zeros_like(r_2)

    x_1[:] = r_1[:] * np.cos(phi_1[:])
    y_1 = r_1[:] * np.sin(phi_1[:])
    x_2[:] = r_2[:] * np.cos(phi_2[:])
    y_2 = r_2[:] * np.sin(phi_2[:])

    # Getting the x and y coordinates of each point mass. 
    
    x1_1 = np.zeros_like(x_1) ; y1_1 = np.zeros_like(y_1)
    x2_1 = np.zeros_like(x_1) ; y2_1 = np.zeros_like(y_1)
    x1_2 = np.zeros_like(x_2) ; y1_2 = np.zeros_like(y_2)
    x2_2 = np.zeros_like(x_2) ; y2_2 = np.zeros_like(y_2)

    x1_1[:] = - (m2/(m1 + m2))*x_1[:] ; y1_1[:] = -(m2/(m1 + m2))*y_1[:] 
    x2_1[:] = + (m1/(m1 + m2))*x_1[:] ; y2_1[:] = + (m1/(m1 + m2))*y_1[:]
    x1_2[:] = - (m2/(m1 + m2))*x_2[:] ; y1_2[:] = -(m2/(m1 + m2))*y_2[:]
    x2_2[:] = + (m1/(m1 + m2))*x_2[:] ; y2_2[:] = + (m1/(m1 + m2))*y_2[:]
    
    return x_1, y_1, x_2, y_2, x1_1, x2_1, y1_1, y2_1, x1_2, x2_2, y1_2, y2_2

# Mass - Radius relation for Main Sequence Star.
def R_MS(M):
    if M < 1.66:
        return 1.06*(M**(0.945))
    else:
        return 1.33*(M**(0.555))
    
# Mass - Radius relation for White Dwarf.
def R_WD(M):
    return 0.013*(M**(-1/3))

# Mass - Luminosity relation for Main Sequence Star.
def L_MS(M):
    return 1.18*(M**(3.70))

# Retrieve Temperature via Luminosity and Radius.
def T_MS(L, R):
    Tsun = 5772 # in Kelvin
    return (L**(1/4))*(R**(-1/2))*Tsun

# Calculate the rate of energy loss due to the drag forces and due to gravitational radiation.

def dEdt(t1, r1, E1, t2, r2, E2, m, Mwd, MMS, RMS, window_length=101, polyorder=3):
    
    """
    Calculates the rate of energy loss due to drag forces based on the orbits attained numerically (indices 1, 2),
    as well as based on the theoretical quadrupole formula (indices 3, 4). 
    Returns the following arrays: dEdt1, dEdt2, dEdt3, dEdt4.
    """
    
    t1 = np.array(t1) ; r1 = np.array(r1) ; E1 = np.array(E1)
    t2 = np.array(t2) ; r2 = np.array(r2) ; E2 = np.array(E2)

    E1_interp = PchipInterpolator(t1, E1)
    E2_interp = PchipInterpolator(t2, E2)
    
    # Smooth the interpolated data.
    t1_smooth = np.linspace(t1.min(), t1.max(), len(t1))
    E1_smooth = E1_interp(t1_smooth)
    #E1_smooth = savgol_filter(E1_smooth, window_length, polyorder)

    t2_smooth = np.linspace(t2.min(), t2.max(), len(t2))
    E2_smooth = E2_interp(t2_smooth)
    #E2_smooth = savgol_filter(E2_smooth, window_length, polyorder)

    # Calculate the numerical derivatives.
    dEdt1 = np.gradient(E1_smooth, t1_smooth)
    dEdt2 = np.gradient(E2_smooth, t2_smooth)

    # Calculate derivatives based on quadrupole approximation.
    dEdt3 = - (32/5) * ((G**4)/(c**5)) * ((MMS * Mwd) ** 2) * (MMS + Mwd) / (r1 ** 5)
    dEdt4 = - (32/5) * ((G**4)/(c**5)) * ((MMS * Mwd) ** 2) * (MMS + Mwd) / (r2 ** 5)
    
    return dEdt1, dEdt2, dEdt3, dEdt4

# def tidal_disruption_radius(M_WD, R_WD, M_core, R_core):
#     """
#     Calculate the tidal disruption radius for a white dwarf system.

#     Parameters:
#     - M_WD: Mass of the white dwarf
#     - R_WD: Radius of the white dwarf
#     - M_core: Mass of the core
#     - R_core: Radius of the core

#     Returns:
#     - Tidal disruption radius
#     """

#     def f(rt):
#         denominator = (rt**2 - R_WD**2)
#         if denominator == 0:
#             # Handle special case to avoid division by zero
#             return np.inf
#         return (M_WD / M_core) - (4 * (R_WD ** 3) * rt) / (denominator ** 2)

#     def Df(rt):
#         denominator = (rt**2 - R_WD**2)
#         if denominator == 0:
#             # Handle special case to avoid division by zero
#             return np.inf
#         return 4 * (R_WD ** 3) * (3*(rt**2) + R_WD**2) / (denominator ** 3)

#     rt = ((M_WD / M_core) ** (1/3)) * R_core
#     solution = []

#     for i in range(100000):
#         # Check for potential issues before updating rt
#         if np.isnan(f(rt)) or np.isinf(Df(rt)):
#             raise RuntimeError("Numerical issues encountered. Adjust your parameters or initial guess.")
        
#         rt = rt - f(rt) / Df(rt)
#         solution.append(rt)

#         if i > 1 and np.abs(solution[i] - solution[i-1]) < 1e-15:
#             return solution[i]

#     raise RuntimeError("Tidal disruption radius calculation did not converge.")

def tidal_disruption_radius(M_WD, R_WD, M_core, R_core):
    """
    Calculate the tidal disruption radius for a white dwarf system.

    Parameters:
    - M_WD: Mass of the white dwarf
    - R_WD: Radius of the white dwarf
    - M_core: Mass of the core
    - R_core: Radius of the core

    Returns:
    - Tidal disruption radius
    """

    def f(rt):
        denominator = (rt**2 - R_core**2)
        if denominator == 0:
            # Handle special case to avoid division by zero
            return np.inf
        return (M_core / M_WD) - (4 * (R_core ** 3) * rt) / (denominator ** 2)

    def Df(rt):
        denominator = (rt**2 - R_core**2)
        if denominator == 0:
            # Handle special case to avoid division by zero
            return np.inf
        return 4 * (R_core ** 3) * (3*(rt**2) + R_core**2) / (denominator ** 3)

    rt = ((M_WD / M_core) ** (1/3)) * R_core
    solution = []

    for i in range(100000):
        # Check for potential issues before updating rt
        if np.isnan(f(rt)) or np.isinf(Df(rt)):
            raise RuntimeError("Numerical issues encountered. Adjust your parameters or initial guess.")
        
        rt = rt - f(rt) / Df(rt)
        solution.append(rt)

        if i > 1 and np.abs(solution[i] - solution[i-1]) < 1e-15:
            return solution[i]

    raise RuntimeError("Tidal disruption radius calculation did not converge.")


def downsample(x, factor=3):
    """Downsample the data by taking every `factor`-th point."""
    return x[::factor]
