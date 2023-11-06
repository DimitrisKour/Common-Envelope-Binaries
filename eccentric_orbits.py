"""
Contains all necessary plotting functions for the management of the eccentric orbits. 
"""
from utils import *

def plot_orbital_separation_e(x_1_1, y_1_1,
                              x_1_2, y_1_2,
                              x_1_3, y_1_3,
                              x_2_1, y_2_1,
                              x_2_2, y_2_2,
                              x_2_3, y_2_3,
):
    
    """
    Plots the "x - y" diagram of the solutions that are attained via the DP and the RKF methods.
    """

    fig, axs = plt.subplots(1, 2, figsize=(12, 6), tight_layout = True)

    ax = axs[0]
    ax.plot(x_2_1, y_2_1, color="black")
    ax.plot(x_2_2, y_2_2, color="black")
    ax.plot(x_2_3, y_2_3, color="black")
    ax.set_xlabel(r"$x\quad [R_{\odot}]$") ; ax.set_ylabel(r"$y\quad [R_{\odot}]$")
    ax.set_title("DP method")

    ax = axs[1]
    ax.plot(x_1_1, y_1_1, color="black")
    ax.plot(x_1_2, y_1_2, color="black")
    ax.plot(x_1_3, y_1_3, color="black")
    ax.set_xlabel(r"$x\quad [R_{\odot}]$") ; ax.set_ylabel(r"$y\quad [R_{\odot}]$")
    ax.set_title("RKF method")

def plot_two_bodies_e(x1_1_1, y1_1_1, x2_1_1, y2_1_1,
                      x1_1_2, y1_1_2, x2_1_2, y2_1_2,
                      x1_1_3, y1_1_3, x2_1_3, y2_1_3,
                      x1_2_1, y1_2_1, x2_2_1, y2_2_1,
                      x1_2_2, y1_2_2, x2_2_2, y2_2_2,
                      x1_2_3, y1_2_3, x2_2_3, y2_2_3,
):
    
    """
    Plots the orbits of the two point masses m1 and m2 for both solutions that are attained via the DP and the RKF methods.
    """

    fig, axs = plt.subplots(1, 2, figsize=(12, 6), tight_layout = True)

    ax = axs[0]
    ax.plot(x1_2_1, y1_2_1, color = "black")
    ax.plot(x1_2_2, y1_2_2, color = "black")
    ax.plot(x1_2_3, y1_2_3, color = "black")
    ax.plot(x2_2_1, y2_2_1, color = "blue")
    ax.plot(x2_2_2, y2_2_2, color = "blue")
    ax.plot(x2_2_3, y2_2_3, color = "blue")
    ax.set_xlabel(r"$x\quad [R_{\odot}]$") ; ax.set_ylabel(r"$y\quad [R_{\odot}]$")
    ax.set_title("DP method")
    
    ax = axs[1]
    ax.plot(x1_1_1, y1_1_1, color = "black")
    ax.plot(x1_1_2, y1_1_2, color = "black")
    ax.plot(x1_1_3, y1_1_3, color = "black")
    ax.plot(x2_1_1, y2_1_1, color = "blue")
    ax.plot(x2_1_2, y2_1_2, color = "blue")
    ax.plot(x2_1_3, y2_1_3, color = "blue", label="White Dwarf")
    ax.set_xlabel(r"$x\quad [R_{\odot}]$") ; ax.set_ylabel(r"$y\quad [R_{\odot}]$")
    ax.set_title("RKF method")
    
    fig.legend(bbox_to_anchor=(1.2,0.93), frameon=False, handlelength=1.4)
    
def plot_precessions_e(te_1_1, te_2_1, trp_1_1, trp_2_1,
                       te_1_2, te_2_2, trp_1_2, trp_2_2,
                       te_1_3, te_2_3, trp_1_3, trp_2_3,
                       e_dot_1_1, e_dot_2_1, rp_dot_1_1, rp_dot_2_1,
                       e_dot_1_2, e_dot_2_2, rp_dot_1_2, rp_dot_2_2,
                       e_dot_1_3, e_dot_2_3, rp_dot_1_3, rp_dot_2_3,
):
    """
    Plots the rate of change of the periastron and the eccentricity for initially eccentric orits.
    """
    
    fig, axs = plt.subplots(1, 2, figsize=(12, 6), tight_layout = True)
    
    ax = axs[0]
    ax.plot(te_1_1, e_dot_1_1, color = "black")
    ax.plot(te_1_2, e_dot_1_2, color = "black")
    ax.plot(te_1_3, e_dot_1_3, color = "black", label=r"RKF method")
    ax.plot(te_2_1, e_dot_2_1, color = "red")
    ax.plot(te_2_2, e_dot_2_2, color = "red")
    ax.plot(te_2_3, e_dot_2_3, color = "red", label=r"DP method")
    ax.set_xlabel(r"$t\quad [days]$") ; ax.set_ylabel(r"$\dot{e}\quad [days^{-1}]$")
    ax.set_yscale("log") 
    ax.legend(handlelength=1.5, loc="best")
    
    ax = axs[1]
    ax.plot(trp_1_1, rp_dot_1_1, color = "black")
    ax.plot(trp_1_2, rp_dot_1_2, color = "black")
    ax.plot(trp_1_3, rp_dot_1_3, color = "black", label=r"RKF method")
    ax.plot(trp_2_1, rp_dot_2_1, color = "red")
    ax.plot(trp_2_2, rp_dot_2_2, color = "red")
    ax.plot(trp_2_3, rp_dot_2_3, color = "red", label=r"DP method")
    ax.set_xlabel(r"$t\quad [days]$") ; ax.set_ylabel(r"$\dot{r}_{p}\quad [R_{\odot}\cdot days^{-1}]$")
    ax.set_yscale("log")
    ax.legend(handlelength=1.5, loc="best")
    
def time_plots_e(t_e1_1, t_e2_1,
                 t_e1_2, t_e2_2,
                 t_e1_3, t_e2_3,
                 t_1_1, r_1_1, phi_1_1, vr_1_1, vphi_1_1, E_1_1, e_1_1,
                 t_1_2, r_1_2, phi_1_2, vr_1_2, vphi_1_2, E_1_2, e_1_2,
                 t_1_3, r_1_3, phi_1_3, vr_1_3, vphi_1_3, E_1_3, e_1_3,
                 t_2_1, r_2_1, phi_2_1, vr_2_1, vphi_2_1, E_2_1, e_2_1,
                 t_2_2, r_2_2, phi_2_2, vr_2_2, vphi_2_2, E_2_2, e_2_2,
                 t_2_3, r_2_3, phi_2_3, vr_2_3, vphi_2_3, E_2_3, e_2_3,
):
    """
    Plots the diagrams "t - E", "t - e", t - r" of the solutions that are attained via the DP and the RKF methods.
    """

    fig, axs = plt.subplots(2, 3, figsize=(15, 8), tight_layout = True)
    
    ax = axs[0][0]
    ax.plot(t_2_1, (E_2_1-E_2_1[0])/E_2_1[0], color = "black", linewidth=1.6)
    ax.plot(t_2_2, (E_2_2-E_2_2[0])/E_2_2[0], color = "black", linewidth=1.6)
    ax.plot(t_2_3, (E_2_3-E_2_3[0])/E_2_3[0], color = "black", label="DP method",  linewidth=1.6)
    ax.set_xlabel(r"$t\quad [days]$") ; ax.set_ylabel(r"$\Delta E/E$")
    ax.set_yscale("log")
    ax.legend(loc="best", frameon=False, handlelength=0)
    ax.set_xscale("log") 
    
    ax = axs[1][0]
    ax.plot(t_1_1, (E_1_1-E_1_1[0])/E_1_1[0], color = "black",  linewidth=1.6)
    ax.plot(t_1_2, (E_1_2-E_1_2[0])/E_1_2[0], color = "black",  linewidth=1.6)
    ax.plot(t_1_3, (E_1_3-E_1_3[0])/E_1_3[0], color = "black", label="RKF method",  linewidth=1.6)
    ax.set_xlabel(r"$t\quad [days]$") ; ax.set_ylabel(r"$\Delta E/E$")
    ax.set_yscale("log")
    ax.legend(loc="best", frameon=False, handlelength=0)
    ax.set_xscale("log") 
    
    ax = axs[0][1]
    ax.plot(t_e2_1, e_2_1, color="black", linewidth=1.6)
    ax.plot(t_e2_2, e_2_2, color="black", linewidth=1.6)
    ax.plot(t_e2_3, e_2_3, color="black", linewidth=1.6)
    ax.set_xlabel(r"$t\quad [days]$") ; ax.set_ylabel(r"Eccentricity $e$")
    ax.set_xscale("log")
    
    ax = axs[1][1]
    ax.plot(t_e1_1, e_1_1, color="black", linewidth=1.6)
    ax.plot(t_e1_2, e_1_2, color="black", linewidth=1.6)
    ax.plot(t_e1_3, e_1_3, color="black", linewidth=1.6)
    ax.set_xlabel(r"$t\quad [days]$") ; ax.set_ylabel(r"Eccentricity $e$")
    ax.set_xscale("log") 
    
    ax = axs[0][2]
    ax.plot(t_2_1, r_2_1, color="black", linewidth=1.6)
    ax.plot(t_2_2, r_2_2, color="black", linewidth=1.6)
    ax.plot(t_2_3, r_2_3, color="black", linewidth=1.6)
    ax.set_xlabel(r"$t\quad [days]$") ; ax.set_ylabel("$r$ $[R_{\odot}]$")
    ax.set_xscale("log")
    
    ax = axs[1][2]
    ax.plot(t_1_1, r_1_1, color="black", linewidth=1.6)
    ax.plot(t_1_2, r_1_2, color="black", linewidth=1.6)
    ax.plot(t_1_3, r_1_3, color="black", linewidth=1.6)
    ax.set_xlabel(r"$t\quad [days]$") ; ax.set_ylabel("$r\quad [R_{\odot}]$")
    ax.set_xscale("log") 
    
def time_velocity_plots_e(t_1_1, r_1_1, phi_1_1, vr_1_1, vphi_1_1, E_1_1, e_1_1, v_1_1,
                          t_1_2, r_1_2, phi_1_2, vr_1_2, vphi_1_2, E_1_2, e_1_2, v_1_2,
                          t_1_3, r_1_3, phi_1_3, vr_1_3, vphi_1_3, E_1_3, e_1_3, v_1_3,
                          t_2_1, r_2_1, phi_2_1, vr_2_1, vphi_2_1, E_2_1, e_2_1, v_2_1,
                          t_2_2, r_2_2, phi_2_2, vr_2_2, vphi_2_2, E_2_2, e_2_2, v_2_2,
                          t_2_3, r_2_3, phi_2_3, vr_2_3, vphi_2_3, E_2_3, e_2_3, v_2_3,
):
    """
    Plots the diagrams "t - vr", "t - vphi" of the solutions that are attained via the DP and the RKF methods.
    """

    fig, axs = plt.subplots(2, 3, figsize=(15, 8), tight_layout = True)
    #xticks = [10**(-1), 10**(0), 10**(1), 10**(2), 2*10**(2)]
    
    ax = axs[0][0]
    ax.plot(t_2_1, vr_2_1, color = "black",  linewidth=1.6)
    ax.plot(t_2_2, vr_2_2, color = "black",  linewidth=1.6)
    ax.plot(t_2_3, vr_2_3, color = "black", label="DP method",  linewidth=1.6)
    ax.set_xlabel(r"$t\quad [days]$") ; ax.set_ylabel(r"$\dot{r}\quad [R_{\odot}\cdot days^{-1}]$")
    ax.set_yscale("symlog")
    ax.legend(loc="best", frameon=False, handlelength=0)
    ax.set_xscale("log") 
    
    ax = axs[1][0]
    ax.plot(t_1_1, vr_1_1, color = "black",  linewidth=1.6)
    ax.plot(t_1_2, vr_1_2, color = "black",  linewidth=1.6)
    ax.plot(t_1_3, vr_1_3, color = "black", label="RKF method",  linewidth=1.6)
    ax.set_xlabel(r"$t\quad [days]$") ; ax.set_ylabel(r"$\dot{r}\quad [R_{\odot}\cdot days^{-1}]$")
    ax.set_yscale("symlog")
    ax.legend(loc="best", frameon=False, handlelength=0)
    ax.set_xscale("log")
    
    ax = axs[0][1]
    ax.plot(t_2_1, vphi_2_1, color="black", linewidth=1.6)
    ax.plot(t_2_2, vphi_2_2, color="black", linewidth=1.6)
    ax.plot(t_2_3, vphi_2_3, color="black", linewidth=1.6)
    ax.set_xlabel(r"$t\quad [days]$") ; ax.set_ylabel(r"$\dot{\phi}\quad [rad\cdot days^{-1}]$")
    ax.set_yscale("symlog")
    ax.set_xscale("log") 
    
    ax = axs[1][1]
    ax.plot(t_1_1, vphi_1_1, color="black", linewidth=1.6)
    ax.plot(t_1_2, vphi_1_2, color="black", linewidth=1.6)
    ax.plot(t_1_3, vphi_1_3, color="black", linewidth=1.6)
    ax.set_xlabel(r"$t\quad [days]$") ; ax.set_ylabel(r"$\dot{\phi}\quad [rad\cdot days^{-1}]$")
    ax.set_yscale("symlog")
    ax.set_xscale("log") 
    
    ax = axs[0][2]
    ax.plot(t_2_1, v_2_1, color = "black", linewidth=1.6)
    ax.plot(t_2_2, v_2_2, color = "black", linewidth=1.6)
    ax.plot(t_2_3, v_2_3, color = "black", linewidth=1.6)
    ax.set_xlabel(r"$t\quad [days]$") ; ax.set_ylabel(r"$\|v\|\quad [R_{\odot}\cdot days^{-1}]$")
    ax.set_yscale("symlog")
    ax.set_xscale("log")
    
    ax = axs[1][2]
    ax.plot(t_1_1, v_1_1, color="black", linewidth=1.6)
    ax.plot(t_1_2, v_1_2, color="black", linewidth=1.6)
    ax.plot(t_1_3, v_1_3, color="black", linewidth=1.6)
    ax.set_xlabel(r"$t\quad [days]$") ; ax.set_ylabel(r"$\|v\|\quad [rad\cdot days^{-1}]$")
    ax.set_yscale("symlog")
    ax.set_xscale("log") 
    
def angle_plots_e(t_phi_min_1_1, t_phi_max_1_1,
                  t_phi_min_1_2, t_phi_max_1_2,
                  t_phi_min_1_3, t_phi_max_1_3,
                  t_phi_min_2_1, t_phi_max_2_1,
                  t_phi_min_2_2, t_phi_max_2_2,
                  t_phi_min_2_3, t_phi_max_2_3,
                  phi_max_1_1, phi_min_1_1,
                  phi_max_1_2, phi_min_1_2,
                  phi_max_1_3, phi_min_1_3,
                  phi_max_2_1, phi_min_2_1,
                  phi_max_2_2, phi_min_2_2,
                  phi_max_2_3, phi_min_2_3,
                  lim1=5e-1, lim2=5e-1, lim3=5e-1, lim4=5e-1
):
    """
    Plots the angles that correspond to the maximum and minimum relative separation of the orbit.
    """

    fig, axs = plt.subplots(1, 2, figsize=(12, 6), tight_layout = True)
    #xticks = [10**(-1), 10**(0), 10**(1), 10**(2)]

    ax = axs[0]
    ax.plot(t_phi_max_2_1, phi_max_2_1 - phi_max_2_1[0], color = "blue")
    ax.plot(t_phi_max_2_2, phi_max_2_2 - phi_max_2_2[0], color = "blue")
    ax.plot(t_phi_max_2_3, phi_max_2_3 - phi_max_2_3[0], color = "blue", label=r"DP method")
    ax.plot(t_phi_max_1_1, phi_max_1_1 - phi_max_1_1[0], color = "red")
    ax.plot(t_phi_max_1_2, phi_max_1_2 - phi_max_1_2[0], color = "red")
    ax.plot(t_phi_max_1_3, phi_max_1_3 - phi_max_1_3[0], color = "red", label=r"RKF method")
    #phi0 = phi_max_1[0]
    #ax.set_ylim(phi0-lim1, phi0+lim2)
    ax.set_xlabel(r"$t\quad [days]$") ; ax.set_ylabel(r"$\Delta\phi\left(r_{max}\right)\quad [rad]$")
    #ax.set_xscale("log") ; ax.xaxis.set_ticks(xticks)
    ax.legend(handlelength=1.5, loc="best")
    
    ax = axs[1]
    ax.plot(t_phi_min_2_1, phi_min_2_1 - phi_min_2_1[0], color = "blue")
    ax.plot(t_phi_min_2_2, phi_min_2_2 - phi_min_2_2[0], color = "blue")
    ax.plot(t_phi_min_2_3, phi_min_2_3 - phi_min_2_3[0], color = "blue", label=r"DP method")
    ax.plot(t_phi_min_1_1, phi_min_1_1 - phi_min_1_1[0], color = "red")
    ax.plot(t_phi_min_1_2, phi_min_1_2 - phi_min_1_2[0], color = "red")
    ax.plot(t_phi_min_1_3, phi_min_1_3 - phi_min_1_3[0], color = "red", label=r"RKF method")
    #phi0 = phi_min_1[0]
    #ax.set_ylim(phi0-lim3, phi0+lim4)
    ax.set_xlabel(r"$t\quad [days]$") ; ax.set_ylabel(r"$\Delta\phi\left(r_{min}\right)\quad [rad]$")
    #ax.set_xscale("log") ; ax.xaxis.set_ticks(xticks)
    ax.legend(handlelength=1.5, loc="best")
    
def plot_energy_loss_e(r1_1, r2_1, dEdt1_1, dEdt2_1, dEdt3_1, dEdt4_1,
                       r1_2, r2_2, dEdt1_2, dEdt2_2, dEdt3_2, dEdt4_2,
                       r1_3, r2_3, dEdt1_3, dEdt2_3, dEdt3_3, dEdt4_3,
):
    """
    Plots the rate of energy loss against the orbital separation r.
    """
    
    r1_1 = np.array(r1_1) ; r2_1 = np.array(r2_1)
    r1_2 = np.array(r1_2) ; r2_2 = np.array(r2_2)
    r1_3 = np.array(r1_3) ; r2_3 = np.array(r2_3)
    dEdt1_1 = np.array(dEdt1_1) ; dEdt2_1 = np.array(dEdt2_1) ; dEdt3_1 = np.array(dEdt3_1) ; dEdt4_1 = np.array(dEdt4_1)
    dEdt1_2 = np.array(dEdt1_2) ; dEdt2_2 = np.array(dEdt2_2) ; dEdt3_2 = np.array(dEdt3_2) ; dEdt4_2 = np.array(dEdt4_2)
    dEdt1_3 = np.array(dEdt1_3) ; dEdt2_3 = np.array(dEdt2_3) ; dEdt3_3 = np.array(dEdt3_3) ; dEdt4_3 = np.array(dEdt4_3)
    
    fig, axs = plt.subplots(2, 2, figsize=(10, 10), tight_layout = True)
    
    ax = axs[0][0]
    ax.plot(r1_1, dEdt1_1, color="black", linestyle="-.", linewidth=2)
    ax.plot(r1_2, dEdt1_2, color="black", linestyle="--", linewidth=2)
    ax.plot(r1_3[:-2], dEdt1_3[:-2], color="black", linestyle="-", linewidth=2)
    ax.set_xlabel(r"$r\quad [R_{\odot}]$") ; ax.set_ylabel(r"$\dot{E}_{num}^{DP}\quad [M_{\odot}\cdot R_{\odot}^{2}\cdot days^{-3}]$")
    ax.set_yscale('symlog')
    
    ax = axs[1][0]
    ax.plot(r2_1, dEdt2_1, color="black", linestyle="-.", linewidth=2)
    ax.plot(r2_2, dEdt2_2, color="black", linestyle="--", linewidth=2)
    ax.plot(r2_3[:-2], dEdt2_3[:-2], color="black", linestyle="-", linewidth=2)
    ax.set_xlabel(r"$r\quad [R_{\odot}]$") ; ax.set_ylabel(r"$\dot{E}_{num}^{RKF}\quad [M_{\odot}\cdot R_{\odot}^{2}\cdot days^{-3}]$")
    ax.set_yscale('symlog')
    
    ax = axs[0][1]
    ax.plot(r1_1, dEdt3_1, color="black", linestyle="-.", linewidth=2)
    ax.plot(r1_2, dEdt3_2, color="black", linestyle="--", linewidth=2)
    ax.plot(r1_3[:-2], dEdt3_3[:-2], color="black", linestyle="-", linewidth=2)
    ax.set_xlabel(r"$r\quad [R_{\odot}]$") ; ax.set_ylabel(r"$\dot{E}_{GW}^{DP}\quad [M_{\odot}\cdot R_{\odot}^{2}\cdot days^{-3}]$")
    
    ax = axs[1][1]
    ax.plot(r2_1, dEdt4_1, color="black", linestyle="-.", linewidth=2)
    ax.plot(r2_2, dEdt4_2, color="black", linestyle="--", linewidth=2)
    ax.plot(r2_3[:-2], dEdt4_3[:-2], color="black", linestyle="-", linewidth=2)
    ax.set_xlabel(r"$r\quad [R_{\odot}]$") ; ax.set_ylabel(r"$\dot{E}_{GW}^{RKF}\quad [M_{\odot}\cdot R_{\odot}^{2}\cdot days^{-3}]$")
