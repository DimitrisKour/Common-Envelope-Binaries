"""
Contains all necessary utilities and plotting functions for the computation of tidal interactions. 
"""
from utils import *
from internal_structure import *

def k2(n):
    """
    Calculates the tidal love number of degree l=2 according to: 
    https://arxiv.org/abs/1709.02469
    """
    
    a1 = 6 
    a2 = 0.0701474990944
    a3 = -0.292565896945
    a4 = 0.0269208110373
    a5 = 411.691249849
    a6 = 17.6102741235
    
    return ((5 - n)**3) * (a1 + n*a2 + (n**2)*a3 + (n**3)*a4) / (1000 + n*a5 + (n**2)*a6)

def F_tidal(t, r, phi, vr, vphi, m, Mwd, MMS, RMS, n=1.5):
    
    """
    Calculates an array F_tidal(t) based on the norm of the tidal force. Built for plotting reasons.
    """
    f_r = np.zeros_like(r)

    r_more_than_RMS = r > RMS
    r_less_than_RMS = ~r_more_than_RMS
    
    lambda_1 = 2 * k2(n)
    
    if np.any(r_more_than_RMS):
        r_masked = r[r_more_than_RMS]
        f_r[r_more_than_RMS] = 6 * lambda_1 * G * Mwd * (RMS ** 5) * (r_masked ** -7)

    if np.any(r_less_than_RMS):
        r_masked = r[r_less_than_RMS]
        f_r[r_less_than_RMS] = lambda_1 * G * Mwd * (r_masked** -2) 

    norm_F = np.abs(f_r)

    return norm_F

def energy_tidal(r_1, phi_1, vr_1, vphi_1,
                 r_2, phi_2, vr_2, vphi_2,
                 G, m1, m2, lambda1):
    
    """
    Returns the Energy calculated by the two numerical methods in the order: E_1, E_2.
    """
    
    E_1 = np.zeros_like(r_1)
    E_2 = np.zeros_like(r_2)

    for i in range(len(r_1)):
        m2_eff = (1 + lambda1) * m2
        M = m1 + m2_eff; mu = (m1 * m2_eff) / M
        E_1[i] = (mu/2)*(vr_1[i]**2 + (r_1[i]**2)*(vphi_1[i]**2)) - G*M*mu/r_1[i]

    for i in range(len(r_2)):
        M = m1 + m2 ; mu = (m1*m2) / M
        E_2[i] = (mu/2)*(vr_2[i]**2 + (r_2[i]**2)*(vphi_2[i]**2)) - G*M*mu/r_2[i]
    
    return E_1, E_2

def dEdt_tidal(t1, r1, E1, t2, r2, E2):
    
    """
    Calculates the rate of energy loss due to drag forces based on the orbits attained numerically (indices 1, 2).
    Returns the following arrays: dEdt1, dEdt2.
    """
    
    t1 = np.array(t1) ; r1 = np.array(r1) ; E1 = np.array(E1)
    t2 = np.array(t2) ; r2 = np.array(r2) ; E2 = np.array(E2)
    
    E1 = PchipInterpolator(t1, E1)
    E2 = PchipInterpolator(t2, E2)
    
    dEdt1 = E1.derivative()(t1)
    dEdt2 = E2.derivative()(t2)
    
    return dEdt1, dEdt2
    
def plot_F_tidal(t1, r1, phi1, vr1, vphi1, t2, r2, phi2, vr2, vphi2, F_tidal, m, Mwd, MMS, RMS, n=1.5,
                 log=True):
    
    """
    Plots the norm of the gravitational attraction force and the GDF coefficient F.
    """
    
    r1 = np.array(r1) ;  phi1 = np.array(phi1) ; vr1 = np.array(vr1) ; vphi1 = np.array(vphi1)
    r2 = np.array(r2) ;  phi2 = np.array(phi2) ; vr2 = np.array(vr2) ; vphi2 = np.array(vphi2)
    
    fig, axs = plt.subplots(1, 2, figsize=(12, 6), tight_layout = True)
    
    ax = axs[0]
    ax.plot(t1 - t1[-1], F_tidal(t1, r1, phi1, vr1, vphi1, m, Mwd, MMS, RMS, n=1.5), color="black")
    ax.set_xlabel(r"$t-t_{*}$ [$days$]") ; ax.set_ylabel(r"$F_{tidal}^{DP}$ [$R_{\odot}\cdot days^{-2}$]")
    if log == True:
        ax.set_xscale("symlog")
        ax.set_xticks(ax.get_xticks().tolist() + [0.0])
    
    ax = axs[1]
    ax.plot(t2 - t2[-1], F_tidal(t2, r2, phi2, vr2, vphi2, m, Mwd, MMS, RMS, n=1.5), color="black")
    ax.set_xlabel(r"$t-t_{*}$ [$days$]") ; ax.set_ylabel(r"$F_{tidal}^{RKF}$ [$R_{\odot}\cdot days^{-2}$]")
    if log == True:
        ax.set_xscale("symlog")
        ax.set_xticks(ax.get_xticks().tolist() + [0.0])