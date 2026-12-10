import os
import numpy as np
import matplotlib as mpl
import matplotlib.pyplot as plt
from .constants import G
from .diagnostics import downsample

rcparams = {
           "savefig.bbox" : "tight",
           "agg.path.chunksize" : 10000,
           "font.family" : "serif",
           "font.size" : 22,
           "legend.fontsize" : 16,
           "legend.loc" : "upper right",
           "mathtext.fontset" : "stix",
           "text.usetex" : True,

           # Set x axis
           "xtick.direction" : "in",
           "xtick.major.size" : 6,
           "xtick.major.width" : 1,
           "xtick.minor.size" : 3,
           "xtick.minor.width" : 1,
           "xtick.minor.visible" : True,
           "xtick.top" : True,

           # Set y axis
           "ytick.direction" : "in",
           "ytick.major.size" : 6,
           "ytick.major.width" : 1,
           "ytick.minor.size" : 3,
           "ytick.minor.width" : 1,
           "ytick.minor.visible" : True,
           "ytick.right" : True,

           # Set line widths
           "axes.linewidth" : 0.5,
           "grid.linewidth" : 0.5,
           "lines.linewidth" : 1.,

           # Grid lines
           "axes.grid" : True,
           "axes.axisbelow" : True,
           "grid.linestyle" : "--",
           "grid.color" : "k",
           "grid.alpha" : 0.5,
           "grid.linewidth" : 0.5,

           # Legend
           "legend.frameon" : True,
           "legend.framealpha" : 1.0,
           "legend.fancybox" : True,
           "legend.numpoints" : 1,

           # Fontsizes
           "xtick.labelsize" : 16,
           "ytick.labelsize" : 16,
           "legend.fontsize" : 16,
           "legend.title_fontsize" : 16,
           "axes.titlesize" : 16,
           "axes.labelsize" : 16,
           }


def plot_orbital_separation(x_1, y_1,
                            x_2, y_2):
    
    """
    Plots the "x - y" diagram of the solutions that are attained via the DP and the RKF methods.
    """

    fig, axs = plt.subplots(1, 2, figsize=(12, 6), tight_layout = True)

    ax = axs[0]
    ax.plot(x_2, y_2, color = "black")
    ax.set_xlabel(r"$x$ [$R_{\odot}$]") ; ax.set_ylabel(r"$y$ [$R_{\odot}$]")
    ax.set_title("DP method")

    ax = axs[1]
    ax.plot(x_1, y_1, color = "black")
    ax.set_xlabel(r"$x$ [$R_{\odot}$]") ; ax.set_ylabel(r"$y$ [$R_{\odot}$]")
    ax.set_title("RKF method")
    
def plot_two_bodies(x1_1, y1_1, x2_1, y2_1,
                    x1_2, y1_2, x2_2, y2_2):
    
    """
    Plots the orbits of the two point masses m1 and m2 for both solutions that are attained via the DP and the RKF methods.
    """

    fig, axs = plt.subplots(1, 2, figsize=(12, 6), tight_layout = True)

    ax = axs[0]
    ax.plot(x1_2, y1_2, color = "black")
    ax.plot(x2_2, y2_2, color = "blue")
    ax.set_xlabel(r"$x$ [$R_{\odot}$]") ; ax.set_ylabel(r"$y$ [$R_{\odot}$]")
    ax.set_title("DP method")
    
    ax = axs[1]
    ax.plot(x1_1, y1_1, color = "black", label="Main Sequence Star")
    ax.plot(x2_1, y2_1, color = "blue", label="White Dwarf")
    ax.set_xlabel(r"$x$ [$R_{\odot}$]") ; ax.set_ylabel(r"$y$ [$R_{\odot}$]")
    ax.set_title("RKF method")
    
    fig.legend(bbox_to_anchor=(1.2,0.93), frameon=False, handlelength=1.4)
    
    
def time_plots(t_e1, t_e2,
               t_1, r_1, phi_1, vr_1, vphi_1, E_1, e_1,
               t_2, r_2, phi_2, vr_2, vphi_2, E_2, e_2,
               log = True):
    """
    Plots the diagrams "t - E", "t - e", t - r" of the solutions that are attained via the DP and the RKF methods.
    """

    fig, axs = plt.subplots(2, 3, figsize=(15, 8), tight_layout = True)
    
    ax = axs[0][0]
    ax.plot(t_2 - t_2[-1], (E_2-E_2[0])/E_2[0], color = "black", label="DP method",  linewidth=1.6)
    ax.set_xlabel(r"$t-t_{*}$ [$days$]") ; ax.set_ylabel(r"$\Delta E/E$")
    if log == True:
        ax.set_xscale("symlog")
        ax.set_xticks(ax.get_xticks().tolist() + [0.0]) 
    ax.set_yscale("symlog")
    ax.legend(loc="best", frameon=False, handlelength=0) 
    
    ax = axs[1][0]
    ax.plot(t_1 - t_1[-1], (E_1-E_1[0])/E_1[0], color = "black", label="RKF method",  linewidth=1.6)
    ax.set_xlabel(r"$t-t_{*}$ [$days$]") ; ax.set_ylabel(r"$\Delta E/E$")
    if log == True:
        ax.set_xscale("symlog")
        ax.set_xticks(ax.get_xticks().tolist() + [0.0])
    ax.set_yscale("symlog")
    ax.legend(loc="best", frameon=False, handlelength=0) 
    
    ax = axs[0][1]
    ax.plot(t_e2 - t_e2[-1], e_2, color="black", linewidth=1.6)
    ax.set_xlabel(r"$t-t_{*}$ [$days$]") ; ax.set_ylabel(r"Eccentricity $e$")
    if log == True:
        ax.set_xscale("symlog")
        ax.set_xticks(ax.get_xticks().tolist() + [0.0])
    
    ax = axs[1][1]
    ax.plot(t_e1 - t_e1[-1], e_1, color="black", linewidth=1.6)
    ax.set_xlabel(r"$t-t_{*}$ [$days$]") ; ax.set_ylabel(r"Eccentricity $e$")
    if log == True:
        ax.set_xscale("symlog")
        ax.set_xticks(ax.get_xticks().tolist() + [0.0])
    
    ax = axs[0][2]
    ax.plot(t_2 - t_2[-1], r_2, color="black", linewidth=1.6)
    ax.set_xlabel(r"$t-t_{*}$ [$days$]") ; ax.set_ylabel(r"$r$ $[R_{\odot}]$")
    if log == True:
        ax.set_xscale("symlog")
        ax.set_xticks(ax.get_xticks().tolist() + [0.0])
    
    ax = axs[1][2]
    ax.plot(t_1 - t_1[-1], r_1, color="black", linewidth=1.6)
    ax.set_xlabel(r"$t-t_{*}$ [$days$]") ; ax.set_ylabel(r"$r$ [$R_{\odot}$]")
    if log == True:
        ax.set_xscale("symlog")
        ax.set_xticks(ax.get_xticks().tolist() + [0.0])
    
def time_velocity_plots(t_1, r_1, phi_1, vr_1, vphi_1, E_1, e_1, v_1,
                        t_2, r_2, phi_2, vr_2, vphi_2, E_2, e_2, v_2,
                        log=True):
    """
    Plots the diagrams "t - vr", "t - vphi" of the solutions that are attained via the DP and the RKF methods.
    """

    fig, axs = plt.subplots(2, 3, figsize=(15, 8), tight_layout = True)
    #xticks = [10**(-1), 10**(0), 10**(1), 10**(2), 2*10**(2)]
    
    ax = axs[0][0]
    ax.plot(t_2 - t_2[-1], vr_2, color = "black", label="DP method",  linewidth=1.6)
    ax.set_xlabel(r"$t-t_{*}$ [$days$]") ; ax.set_ylabel(r"$\dot{r}$ [$R_{\odot}\cdot days^{-1}$]")
    ax.set_yscale("symlog")
    ax.legend(loc="best", frameon=False, handlelength=0)
    if log == True:
        ax.set_xscale("symlog")
        ax.set_xticks(ax.get_xticks().tolist() + [0.0])
    
    ax = axs[1][0]
    ax.plot(t_1 - t_1[-1], vr_1, color = "black", label="RKF method",  linewidth=1.6)
    ax.set_xlabel(r"$t-t_{*}$ [$days$]") ; ax.set_ylabel(r"$\dot{r}$ [$R_{\odot}\cdot days^{-1}$]")
    ax.set_yscale("symlog")
    ax.legend(loc="best", frameon=False, handlelength=0)
    if log == True:
        ax.set_xscale("symlog")
        ax.set_xticks(ax.get_xticks().tolist() + [0.0])
    
    ax = axs[0][1]
    ax.plot(t_2 - t_2[-1], vphi_2, color="black", linewidth=1.6)
    ax.set_xlabel(r"$t-t_{*}$ [$days$]") ; ax.set_ylabel(r"$\dot{\phi}$ [$rad\cdot days^{-1}$]")
    ax.set_yscale("symlog")
    if log == True:
        ax.set_xscale("symlog")
        ax.set_xticks(ax.get_xticks().tolist() + [0.0])
    
    ax = axs[1][1]
    ax.plot(t_1 - t_1[-1], vphi_1, color="black", linewidth=1.6)
    ax.set_xlabel(r"$t-t_{*}$ [$days$]") ; ax.set_ylabel(r"$\dot{\phi}$ [$rad\cdot days^{-1}$]")
    ax.set_yscale("symlog")
    if log == True:
        ax.set_xscale("symlog")
        ax.set_xticks(ax.get_xticks().tolist() + [0.0])
    
    ax = axs[0][2]
    ax.plot(t_2 - t_2[-1], v_2, color = "black",  linewidth=1.6)
    ax.set_xlabel(r"$t-t_{*}$ [$days$]") ; ax.set_ylabel(r"$\|v\|$ [$R_{\odot}\cdot days^{-1}$]")
    ax.set_yscale("symlog")
    if log == True:
        ax.set_xscale("symlog")
        ax.set_xticks(ax.get_xticks().tolist() + [0.0])
    
    ax = axs[1][2]
    ax.plot(t_1 - t_1[-1], v_1, color="black", linewidth=1.6)
    ax.set_xlabel(r"$t-t_{*}$ [$days$]") ; ax.set_ylabel(r"$\|v\|$ [$rad\cdot days^{-1}$]")
    ax.set_yscale("symlog")
    if log == True:
        ax.set_xscale("symlog")
        ax.set_xticks(ax.get_xticks().tolist() + [0.0])
    
def plot_precessions(te_1, te_2, trp_1, trp_2,
                     e_dot_1, e_dot_2, rp_dot_1, rp_dot_2):
    """
    Plots the rate of change of the periastron and the eccentricity for initially eccentric orits.
    """
    
    fig, axs = plt.subplots(1, 2, figsize=(12, 6), tight_layout = True)
    
    ax = axs[0]
    ax.plot(te_1, e_dot_1, color = "black", label=r"RKF method")
    ax.plot(te_2, e_dot_2, color = "red", label=r"DP method")
    ax.set_xlabel(r"$t$ [$days$]") ; ax.set_ylabel(r"$\dot{e}$ [$days^{-1}$]")
    ax.set_yscale("log") 
    ax.legend(handlelength=1.5, loc="best")
    
    ax = axs[1]
    ax.plot(trp_1, rp_dot_1, color = "black", label=r"RKF method")
    ax.plot(trp_2, rp_dot_2, color = "red", label=r"DP method")
    ax.set_xlabel(r"$t$ [$days$]") ; ax.set_ylabel(r"$\dot{r}_{p}$ [$R_{\odot}\cdot days^{-1}$]")
    ax.set_yscale("log")
    ax.legend(handlelength=1.5, loc="best")

def angle_plots(t_phi_min_1, t_phi_max_1,
                t_phi_min_2, t_phi_max_2,
                phi_max_1, phi_min_1,
                phi_max_2, phi_min_2,
                lim1=1e-1, lim2=1e-1, lim3=1e-1, lim4=1e-1):
    """
    Plots the angles that correspond to the maximum and minimum relative separation of the orbit.
    """

    fig, axs = plt.subplots(1, 2, figsize=(12, 6), tight_layout = True)
    #xticks = [10**(-1), 10**(0), 10**(1), 10**(2)]

    ax = axs[0]
    ax.plot(t_phi_max_2, phi_max_2 - phi_max_2[0], color = "blue", label=r"DP method")
    ax.plot(t_phi_max_1, phi_max_1 - phi_max_1[0], color = "red", label=r"RKF method")
    #phi0 = phi_max_1[0]
    #ax.set_ylim(phi0-lim1, phi0+lim2)
    ax.set_xlabel(r"$t$ [$days$]") ; ax.set_ylabel(r"$\Delta\phi\left(r_{max}\right)$ [$rad$]")
    #ax.set_xscale("log") ; ax.xaxis.set_ticks(xticks)
    ax.legend(handlelength=1.5, loc="best")
    
    ax = axs[1]
    ax.plot(t_phi_min_2, phi_min_2 - phi_min_2[0], color = "blue", label=r"DP method")
    ax.plot(t_phi_min_1, phi_min_1 - phi_min_1[0], color = "red", label=r"RKF method")
    #phi0 = phi_min_1[0]
    #ax.set_ylim(phi0-lim3, phi0+lim4)
    ax.set_xlabel(r"$t$ [$days$]") ; ax.set_ylabel(r"$\Delta\phi\left(r_{min}\right)$ [$rad$]")
    #ax.set_xscale("log") ; ax.xaxis.set_ticks(xticks)
    ax.legend(handlelength=1.5, loc="best")
    
def plot_energy_loss(r1, r2, dEdt1, dEdt2, dEdt3, dEdt4, sensitivity=1e-2, min_r=0.2, scatter=False):
    """
    Plots the rate of energy loss against the orbital separation r.
    """
    
    r1 = np.array(r1) 
    r2 = np.array(r2)
    dEdt1 = np.array(dEdt1) 
    dEdt2 = np.array(dEdt2) 
    dEdt3 = np.array(dEdt3) 
    dEdt4 = np.array(dEdt4)
    
    # Find the index within sensitivity range for r1 and r2.
    idx_r1 = np.where(np.isclose(r1, min_r, atol=sensitivity))[0][0]
    idx_r2 = np.where(np.isclose(r2, min_r, atol=sensitivity))[0][0]
    
    fig, axs = plt.subplots(2, 2, figsize=(10, 10), tight_layout=True)
    
    ax = axs[0][0]
    if scatter:
        ax.scatter(r1[:idx_r1], dEdt1[:idx_r1], color="black", s=1)
    else:
        ax.plot(r1[:idx_r1], dEdt1[:idx_r1], color="black")
    ax.set_xlabel(r"$r$ [$R_{\odot}$]") 
    ax.set_ylabel(r"$\dot{E}_{num}^{DP}$ [$M_{\odot}\cdot R_{\odot}^{2}\cdot days^{-3}$]")
    ax.set_yscale('symlog')

    ax = axs[1][0]
    if scatter:
        ax.scatter(r2[:idx_r2], dEdt2[:idx_r2], color="black", s=1)
    else:
        ax.plot(r2[:idx_r2], dEdt2[:idx_r2], color="black")
    ax.set_xlabel(r"$r$ [$R_{\odot}$]") 
    ax.set_ylabel(r"$\dot{E}_{num}^{RKF}$ [$M_{\odot}\cdot R_{\odot}^{2}\cdot days^{-3}$]")
    ax.set_yscale('symlog')

    ax = axs[0][1]
    ax.plot(r1[:idx_r1], dEdt3[:idx_r1], color="black")
    ax.set_xlabel(r"$r$ [$R_{\odot}$]") 
    ax.set_ylabel(r"$\dot{E}_{GW}^{DP}$ [$M_{\odot}\cdot R_{\odot}^{2}\cdot days^{-3}$]")

    ax = axs[1][1]
    ax.plot(r2[:idx_r2], dEdt4[:idx_r2], color="black")
    ax.set_xlabel(r"$r$ [$R_{\odot}$]") 
    ax.set_ylabel(r"$\dot{E}_{GW}^{RKF}$ [$M_{\odot}\cdot R_{\odot}^{2}\cdot days^{-3}$]")
    
def plot_forces(t1, r1, phi1, vr1, vphi1, t2, r2, phi2, vr2, vphi2, F, m, Mwd, MMS, RMS,
                log=True):
    
    """
    Plots the norm of the gravitational attraction force and the GDF coefficient F.
    """
    
    r1 = np.array(r1) ;  phi1 = np.array(phi1) ; vr1 = np.array(vr1) ; vphi1 = np.array(vphi1)
    r2 = np.array(r2) ;  phi2 = np.array(phi2) ; vr2 = np.array(vr2) ; vphi2 = np.array(vphi2)
    
    fig, axs = plt.subplots(2, 2, figsize=(10, 10), tight_layout = True)
    
    ax = axs[0][0]
    ax.plot(t1 - t1[-1], np.where(r1 < RMS, G*((m(r1) + Mwd)/(r1**2)), G*(MMS + Mwd)/(r1**2)), color="black")
    ax.set_xlabel(r"$t-t_{*}$ [$days$]") ; ax.set_ylabel(r"$F_{G}^{DP}$ [$R_{\odot}\cdot days^{-2}$]")
    if log == True:
        ax.set_xscale("symlog")
        ax.set_xticks(ax.get_xticks().tolist() + [0.0])
    ax.set_yscale("log")
    
    ax = axs[0][1]
    ax.plot(t1 - t1[-1], np.abs(F(r1, phi1, vr1, vphi1)), color="black")
    ax.set_xlabel(r"$t-t_{*}$ [$days$]") ; ax.set_ylabel(r"$F_{GDF}^{DP}$ [$R_{\odot}\cdot days^{-2}$]")
    if log == True:
        ax.set_xscale("symlog")
        ax.set_xticks(ax.get_xticks().tolist() + [0.0])
    ax.set_yscale("log")
            
    ax = axs[1][0]
    ax.plot(t2 - t2[-1], np.where(r2 < RMS, G*((m(r2) + Mwd)/(r2**2)), G*(MMS + Mwd)/(r2**2)), color="black")
    ax.set_xlabel(r"$t-t_{*}$ [$days$]") ; ax.set_ylabel(r"$F_{G}^{RKF}$ [$R_{\odot}\cdot days^{-2}$]")
    if log == True:
        ax.set_xscale("symlog")
        ax.set_xticks(ax.get_xticks().tolist() + [0.0])
    ax.set_yscale("log")
    
    ax = axs[1][1]
    ax.plot(t2 - t2[-1], np.abs(F(r2, phi2, vr2, vphi2)), color="black")
    ax.set_xlabel(r"$t-t_{*}$ [$days$]") ; ax.set_ylabel(r"$F_{GDF}^{RKF}$ [$R_{\odot}\cdot days^{-2}$]")
    if log == True:
        ax.set_xscale("symlog")
        ax.set_xticks(ax.get_xticks().tolist() + [0.0])
    ax.set_yscale("log")

def plot_F(R1, R2, F, type):
    
    """
    Plots the norm of a drag force against the orbital separation r.
    The norm of the velocity is calculated based on the conditions for circular motion: v = np.sqrt(G*M/r).
    """
    
    
    fig, ax = plt.subplots(figsize=(6, 5.6), tight_layout=True)
    r_ = np.linspace(2 * R2, R1, 1000)
    ax.plot(r_, F(r_), color="black")
    ax.set_xlabel(r"$r$ [$R_{\odot}$]")
    ax.set_ylabel(fr"$F_{{{type}}} / M_{{WD}}$ [$R_{{\odot}}\cdot days^{{-2}}$]")
    ax.set_yscale("log")

def plot_F_comparison(m1_1, R1_1, m_1, rho_1, cs_1,
                      m1_2, R1_2, m_2, rho_2, cs_2,
                      m2, R2,
                      F, type, mass_string):
    
    """
    Plots the norm of a drag force against the orbital separation r.
    The norm of the velocity is calculated based on the conditions for circular motion: v = np.sqrt(G*M/r).
    """
    
    fig, ax = plt.subplots(figsize=(6, 5.6), tight_layout=True)
    r_1, F_1 = F(m1_1, m2, R1_1, R2, rho_1, cs_1)
    r_2, F_2 = F(m1_2, m2, R1_2, R2, rho_2, cs_2)
    ax.plot(r_1 / R1_1, F_1, color="black", label=r"MS")
    ax.plot(r_2 / R1_2, F_2, color="red", label=r"RG")
    ax.set_xlabel(r"$r/R^{*}$")
    ax.set_ylabel(fr"$F_{{{type}}}$ [$R_{{\odot}}\cdot days^{{-2}}$]")
    ax.set_yscale("log")
    ax.legend(handlelength=1.5, loc="best", frameon=False, borderpad=1.0)
    ax.text(0.05, 0.05, r"$M=$" + str(mass_string) + r"$M_{\odot}$", color='black', fontsize=16, transform=ax.transAxes)
    ax.grid(False)
    
def plot_E_dot_num(r1, r2, dEdt1, dEdt2, sensitivity=1e-3, min_r=0.2):
    
    fig, axs = plt.subplots(1, 2, figsize=(12, 6), tight_layout = True)

    # Find the index within sensitivity range for r1 and r2
    idx_r1 = np.where(np.isclose(r1, min_r, atol=sensitivity))[0][0]
    idx_r2 = np.where(np.isclose(r2, min_r, atol=sensitivity))[0][0]
    
    ax = axs[0]
    ax.plot(r1[:idx_r1], dEdt1[:idx_r1], color="black")
    ax.set_xlabel(r"$r$ [$R_{\odot}$]") ; ax.set_ylabel(r"$\dot{E}_{num}^{DP}$ [$M_{\odot}\cdot R_{\odot}^{2}\cdot days^{-3}$]")
    ax.set_yscale("symlog")
    
    ax = axs[1]
    ax.plot(r2[:idx_r2], dEdt2[:idx_r2], color="black")
    ax.set_xlabel(r"$r$ [$R_{\odot}$]") ; ax.set_ylabel(r"$\dot{E}_{num}^{RKF}$ [$M_{\odot}\cdot R_{\odot}^{2}\cdot days^{-3}$]")
    ax.set_yscale("symlog")

def plot_compiled_orbits(x_1, y_1,
                         x_2, y_2,
                         x_3, y_3,
                         x_4, y_4,
                         M):
    
    fig, axs = plt.subplots(2, 2, figsize=(12, 11), tight_layout=True)

    ax = axs[0][0]
    ax.plot(x_1, y_1, color="black")
    ax.set_xlabel(r"$x$ [$R_{\odot}$]")
    ax.set_ylabel(r"$y$ [$R_{\odot}$]")
    ax.set_title(r"$M_{MS}$=" + str(M) + r"$M_{\odot}$, no tides")

    ax = axs[0][1]
    ax.plot(x_2, y_2, color="black")
    ax.set_xlabel(r"$x$ [$R_{\odot}$]")
    ax.set_ylabel(r"$y$ [$R_{\odot}$]")
    ax.set_title(r"$M_{MS}$=" + str(M) + r"$M_{\odot}$, with tides")

    ax = axs[1][0]
    ax.plot(x_3, y_3, color="black")
    ax.set_xlabel(r"$x$ [$R_{\odot}$]")
    ax.set_ylabel(r"$y$ [$R_{\odot}$]")
    ax.set_title(r"$M_{RG}$=" + str(M) + r"$M_{\odot}$, no tides")

    ax = axs[1][1]
    ax.plot(x_4, y_4, color="black")
    ax.set_xlabel(r"$x$ [$R_{\odot}$]")
    ax.set_ylabel(r"$y$ [$R_{\odot}$]")
    ax.set_title(r"$M_{RG}$=" + str(M) + r"$M_{\odot}$, with tides")


class FigureSaver:
    def __init__(self):
        self.figure_count = 1

    def save_last_figure(self, folder_name):
        if not os.path.exists(folder_name):
            os.makedirs(folder_name)

        file_name = f"{str(self.figure_count).zfill(2)}"
        
        # Save the current figure as .png and .pdf
        plt.savefig(f"{folder_name}/{file_name}.png", dpi=300)
        plt.savefig(f"{folder_name}/{file_name}.pdf", dpi=300)

        self.figure_count += 1  # Increment the figure count


FigureSaverSensitivity = FigureSaver
