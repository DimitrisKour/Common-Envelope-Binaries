"""
Contains all necessary utility functions to calculate the waveforms in both time and frequency domains. 
Also contains some plotting functions for h_{+,x}(t) and \tilde{h}_{+,x}(f).
"""
from internal_structure import *
from utils import *
from scipy.signal import blackmanharris

# ----------------------------------------------------------------------------
# Initial conditions inside the star - Circular conditions.
# ----------------------------------------------------------------------------

def h(t, r, phi, vr, vphi, m1, m2, d, phi_n, theta_n, pad_factor=2):
    
    """
    Calculates gravitational waveforms using an FFT with optional Blackman-Harris window and zero-padding.

    Parameters:
    - t: Time array
    - r: Radial separation array
    - phi: Azimuthal angle array
    - vr: Radial velocity array
    - vphi: Azimuthal velocity array
    - m1: Mass of object 1
    - m2: Mass of object 2
    - d: Distance to the source
    - phi_n: Azimuthal angle of the source
    - theta_n: Polar angle of the source (inclination)
    - pad_factor: Factor determining the amount of zero-padding (default is 2)

    Returns:
    - t: Time array
    - hpt_original: Original h_{+}(t) based on theoretical quadrupole formula
    - hxt_original: Original h_{x}(t) based on theoretical quadrupole formula
    - f: Frequency array
    - hpf: Amplitude of h_{+}(f) after windowing and zero-padding
    - hxf: Amplitude of h_{x}(f) after windowing and zero-padding
    """

    # d will be given in kpc, but the orbits are calculated in R_{\odot}.
    kpc_to_Rsun = 4.435 * 1e10
    d *= kpc_to_Rsun
    
    # Turn all inputs into numpy arrays, except for m1, because an interpolated function is passed in.
    t = np.array(t) ; r = np.array(r) ; phi = np.array(phi) ; vr = np.array(vr) ; vphi = np.array(vphi)
    m2 = np.array(m2) ; d = np.array(d) ; phi_n = np.array(phi_n) ; theta_n = np.array(theta_n)
    
    # Interpolate orbits. This gives a more uniform representation of the orbital evolution (which was calculated adaptively).
    r = PchipInterpolator(t, r) ; phi = PchipInterpolator(t, phi) ; vr = PchipInterpolator(t, vr) ; vphi = PchipInterpolator(t, vphi)
    N = len(t)
    t = np.linspace(t[0], t[-1], N)
    r = r(t) ; phi = phi(t) ; vr = vr(t) ; vphi = vphi(t)
    
    # Calculate necessary velocities and accelerations that will be needed for \ddot{M}_{ij}.
    mu = m1 * m2 / (m1 + m2)
    vmu = 0
    amu = 0
    ar = np.gradient(vr, t)
    aphi = np.gradient(vphi, t)
    
    # Calculate non-zero components of \ddot{M}_{ij}.
    ddot_M11 = ((amu * (r**2) * (np.cos(phi)**2)) + (4 * vmu * r * vr * (np.cos(phi)**2)) - (2 * vmu * (r**2) * vphi * np.sin(2*phi))
                - (4 * mu * r * vr * vphi * np.sin(2*phi)) + (2 * mu * (vr**2) * (np.cos(phi)**2)) + (2 * mu * r * ar * (np.cos(phi)**2))
                - (2 * mu * (r**2) * (vphi**2) * np.cos(2*phi)) - (mu * (r**2) * aphi * np.sin(2*phi))
    )
    
    ddot_M12 = (((1/2) * amu * (r**2) * np.sin(2*phi)) + (2 * vmu * r * vr * np.sin(2*phi)) + (2 * vmu * (r**2) * vphi * np.cos(2*phi))
                + (4 * mu * r * vr * vphi * np.cos(2*phi)) + (mu * (vr**2) * np.sin(2*phi)) + (mu * r * ar * np.sin(2*phi))
                - (2 * mu * (r**2) * (vphi**2) * np.sin(2*phi)) + (mu * (r**2) * aphi * np.cos(2*phi))
    )
    
    ddot_M22 = ((amu * (r**2) * (np.sin(phi)**2)) + (4 * vmu * r * vr * (np.sin(phi)**2)) + (2 * vmu * (r**2) * vphi * np.sin(2*phi))
                + (4 * mu * r * vr * vphi * np.sin(2*phi)) + (2 * mu * (vr**2) * (np.sin(phi)**2)) + (2 * mu * r * ar * (np.sin(phi)**2))
                + (2 * mu * (r**2) * (vphi**2) * np.cos(2*phi)) + (mu * (r**2) * aphi * np.sin(2*phi))
    )
    
    # Calculate h_{+,x}(t).
    coef = (1 / d) * (G / (c**4))
    hpt_original = coef * (
                    ddot_M11 * ((np.cos(phi_n)**2) - (np.sin(phi_n)**2) * (np.cos(theta_n)**2)) + 
                    ddot_M22 * ((np.sin(phi_n)**2) - (np.cos(phi_n)**2) * (np.cos(theta_n)**2)) - 
                    ddot_M12 * np.sin(2*phi_n) * (1 + (np.cos(theta_n)**2))
                    )
    
    hxt_original = coef * ( 
                    (ddot_M11 - ddot_M22) * np.sin(2*phi_n) * np.cos(theta_n) + 
                    2 * ddot_M12 * np.cos(2*phi_n) * np.cos(theta_n)
                    )
    
    # Interpolate hpt and hxt based on the previous arrays and create a linspaced array t to do the FFT. (Depricated, because now the orbits themselves are interpolated.)

    # hpt_original = PchipInterpolator(t, hpt_original)
    # hxt_original = PchipInterpolator(t, hxt_original)
    # t = np.linspace(t[0], t[-1], len(t))
    # hpt_original = hpt_original(t)
    # hxt_original = hxt_original(t)

    # # Zero-padding.
    # hpt = np.pad(hpt_original, (0, int(len(hpt_original) * (pad_factor - 1))), mode="constant")
    # hxt = np.pad(hxt_original, (0, int(len(hxt_original) * (pad_factor - 1))), mode="constant")

    # # Apply Blackman-Harris window to the original signals.
    # window = blackmanharris(len(hpt)) 
    # hpt *= window
    # hxt *= window
    
    # Calculate f, h_{+,x}(f) by applying an FFT.
    N = len(hpt_original) 
    dt = t[1] - t[0]
    f = np.fft.rfftfreq(N, d=dt)
    hpf = np.abs(np.fft.rfft(hpt_original, n=N)) 
    hxf = np.abs(np.fft.rfft(hxt_original, n=N)) 
    
    return t, hpt_original, hxt_original, f, hpf, hxf

def plot_ht(t, hpt, hxt, method, log=True):
    """
    Plots the waveforms h_{+,x}(t) against time.
    """
    # Interpolations for continuous plotting. 
    t_int = np.linspace(t[0], t[-1], len(t)) # Could change to n*len(t) for visual purposes.
    hpt_int = PchipInterpolator(t, hpt)
    hxt_int = PchipInterpolator(t, hxt)
    
    fig, axs = plt.subplots(2, 1, figsize=(10,8), tight_layout = True)
    
    ax = axs[0]
    ax.plot(t_int - t_int[-1], hpt_int(t_int), color="black", label=method+" method")
    #ax.scatter(t, hpt, s=0.5, color="black")
    ax.set_xlabel(r"$t-t_{*}\quad [days]$") ; ax.set_ylabel(r"$h_{+}(t)$")
    if log == True:
        ax.set_xscale("symlog")
        ax.set_xticks(ax.get_xticks().tolist() + [0.0])
    ax.legend(loc="upper left", frameon=False, handlelength=0)
    ax.grid(False)
    
    ax = axs[1]
    ax.plot(t_int - t_int[-1], hxt_int(t_int), color="black", label=method+" method")
    #ax.scatter(t, hxt, s=0.5, color="black")
    ax.set_xlabel(r"$t-t_{*}\quad [days]$") ; ax.set_ylabel(r"$h_{\times}(t)$")
    if log == True:
        ax.set_xscale("symlog")
        ax.set_xticks(ax.get_xticks().tolist() + [0.0])
    ax.grid(False)
    
def plot_hf(f, hpf, hxf, method):
    """
    Plots the waveforms h_{+,x}(f) against frequency.
    """
    # f in mHz.
    days_rev_to_Hz = 1 / (24 * 60 * 60)
    
    # Plot.
    fig, axs = plt.subplots(2, 1, figsize=(10, 8), tight_layout = True)
    
    ax = axs[0]
    ax.plot(f*days_rev_to_Hz, hpf/days_rev_to_Hz, color="black", label=method+" method")
    ax.set_xlabel(r"$f\quad [Hz]$") ; ax.set_ylabel(r"$|\tilde{h}_{+}(f)|\quad[Hz^{-1}]$")
    ax.set_xscale("log")
    ax.legend(loc="upper left", frameon=False, handlelength=0)
    ax.grid(False)
    
    ax = axs[1]
    ax.plot(f*days_rev_to_Hz, hxf/days_rev_to_Hz, color="black")
    ax.set_xlabel(r"$f\quad [Hz]$") ; ax.set_ylabel(r"$|\tilde{h}_{\times}(f)|\quad[Hz^{-1}]$")
    ax.set_xscale("log")
    ax.grid(False)
    
def plot_hf_loglog(f, hpf, hxf, method):
    """
    Plots the waveforms h_{+,x}(f) against frequency.
    """
    # f in mHz.
    days_rev_to_Hz = 1 / (24 * 60 * 60)
    
    # Plot.
    fig, axs = plt.subplots(2, 1, figsize=(10, 8), tight_layout = True)
    
    ax = axs[0]
    ax.plot(f*days_rev_to_Hz, hpf/days_rev_to_Hz, color="black", label=method+" method")
    ax.set_xlabel(r"$f\quad [Hz]$") ; ax.set_ylabel(r"$|\tilde{h}_{+}(f)|\quad[Hz^{-1}]$")
    ax.set_xscale("log") ; ax.set_yscale("log")
    ax.legend(loc="upper left", frameon=False, handlelength=0)
    ax.grid(False)
    
    ax = axs[1]
    ax.plot(f*days_rev_to_Hz, hxf/days_rev_to_Hz, color="black")
    ax.set_xlabel(r"$f\quad [Hz]$") ; ax.set_ylabel(r"$|\tilde{h}_{\times}(f)|\quad[Hz^{-1}]$")
    ax.set_xscale("log") ; ax.set_yscale("log") 
    ax.grid(False)

def Sensitivity_Curves_all(f_1, hpf_1, hxf_1,
                           f_2, hpf_2, hxf_2,
                           f_3, hpf_3, hxf_3,
                           f_4, hpf_4, hxf_4,
                           M_chirp,
                           lim1, lim2, lim3, lim4):
    
    # Read data from lisasens.txt.
    data = np.loadtxt("lisasens.txt")
    frequencies, Sn = data[:, 0], data[:, 1]
    hn = np.sqrt(frequencies * Sn / 2)
    
    # Get frequency in Hz.
    days_rev_to_Hz = 1 / (24 * 60 * 60)
    f_1 *= days_rev_to_Hz 
    f_2 *= days_rev_to_Hz 
    f_3 *= days_rev_to_Hz 
    f_4 *= days_rev_to_Hz

    # Calculate \tilde{h}(f) = \tilde{h}_{+}(f) + \tilde{h}_{\times}(f).
    # Calculate h_{c}(f) = 2*f*\tilde{h}(f).
    hf_1 = np.sqrt(hpf_1**2 + hxf_1**2) / days_rev_to_Hz
    hc_1 = 2 * f_1 * hf_1
    hf_2 = np.sqrt(hpf_2**2 + hxf_2**2) / days_rev_to_Hz
    hc_2 = 2 * f_2 * hf_2
    hf_3 = np.sqrt(hpf_3**2 + hxf_3**2) / days_rev_to_Hz
    hc_3 = 2 * f_3 * hf_3
    hf_4 = np.sqrt(hpf_4**2 + hxf_4**2) / days_rev_to_Hz
    hc_4 = 2 * f_4 * hf_4

    # Plot.
    fig, ax = plt.subplots(1, 1, figsize=(6, 5), tight_layout=True)

    # Plot hc_i with different colors and add text with chirp mass.
    ax.plot(f_1, hc_1, label=r"$\mathcal{{M}}$ = {:.2f} $M_\odot$".format(M_chirp[0]), linewidth=1.4, color="dodgerblue")
    ax.plot(f_2, hc_2, label=r"$\mathcal{{M}}$ = {:.2f} $M_\odot$".format(M_chirp[1]), linewidth=1.4, color="crimson")
    ax.plot(f_3, hc_3, label=r"$\mathcal{{M}}$ = {:.2f} $M_\odot$".format(M_chirp[2]), linewidth=1.4, color="darkorange")
    ax.plot(f_4, hc_4, label=r"$\mathcal{{M}}$ = {:.2f} $M_\odot$".format(M_chirp[3]), linewidth=1.4, color="mediumpurple")

    # Plot hn
    ax.plot(frequencies, hn, "k--", label=r"LISA sensitivity", linewidth=1.4)

    ax.set_xlim(lim1, lim2) ; ax.set_ylim(lim3, lim4)
    ax.set_xscale("log") ; ax.set_yscale("log")
    ax.set_xlabel("Frequency [$\mathrm{Hz}$]") ; ax.set_ylabel("Characteristic Strain")
    fig.legend(frameon=False, handlelength=1, fontsize=14, bbox_to_anchor=(1.25, 0.95))  

def Sensitivity_Curves_strong(t_1, f_1, hpf_1, hxf_1,
                              t_2, f_2, hpf_2, hxf_2,
                              t_3, f_3, hpf_3, hxf_3,
                              M_chirp,
                              lim1, lim2, lim3, lim4):
    
    # Read data from lisasens.txt.
    data = np.loadtxt("lisasens.txt")
    frequencies, Sn = data[:, 0], data[:, 1]
    hn = np.sqrt(frequencies * Sn / 2)
    
    # Get frequency in Hz.
    days_rev_to_Hz = 1 / (24 * 60 * 60)
    f_1 *= days_rev_to_Hz 
    f_2 *= days_rev_to_Hz 
    f_3 *= days_rev_to_Hz

    # Calculate \tilde{h}(f) = \tilde{h}_{+}(f) + \tilde{h}_{\times}(f).
    # Calculate h_{c}(f) = 2*f*\tilde{h}(f).
    hf_1 = np.sqrt(hpf_1**2 + hxf_1**2) / t_1[-1] / days_rev_to_Hz
    hc_1 = 2 * f_1 * hf_1
    hf_2 = np.sqrt(hpf_2**2 + hxf_2**2) / t_2[-1] / days_rev_to_Hz
    hc_2 = 2 * f_2 * hf_2
    hf_3 = np.sqrt(hpf_3**2 + hxf_3**2) / t_3[-1] / days_rev_to_Hz
    hc_3 = 2 * f_3 * hf_3

    # Plot.
    fig, ax = plt.subplots(1, 1, figsize=(6, 5), tight_layout=True)

    # Plot hc_i with different colors and add text with chirp mass.
    ax.plot(f_1, hc_1, label=r"$\mathcal{{M}}_{{\mathrm{{WDMS}}}}$ = {:.2f} $M_\odot$".format(M_chirp[0]), linewidth=1.4, color="dodgerblue")
    ax.plot(f_2, hc_2, label=r"$\mathcal{{M}}_{{\mathrm{{WDRG}}}}$ = {:.2f} $M_\odot$".format(M_chirp[1]), linewidth=1.4, color="crimson")
    ax.plot(f_3, hc_3, label=r"$\mathcal{{M}}_{{\mathrm{{WDRG}}}}$ = {:.2f} $M_\odot$".format(M_chirp[2]), linewidth=1.4, color="darkorange")

    # Plot hn
    ax.plot(frequencies, hn, "k--", label=r"LISA sensitivity", linewidth=1.4)

    ax.set_xlim(lim1, lim2) ; ax.set_ylim(lim3, lim4)
    ax.set_xscale("log") ; ax.set_yscale("log")
    ax.set_xlabel("Frequency [$\mathrm{Hz}$]") ; ax.set_ylabel("Characteristic Strain")
    ax.legend(frameon=False, handlelength=1, fontsize=12, loc="upper right")  
    ax.grid(False)

# ----------------------------------------------------------------------------
# Initially eccentric orbits..
# ----------------------------------------------------------------------------
    
# def plot_ht_e(t_1, hpt_1, hxt_1,
#             t_2, hpt_2, hxt_2,
#             t_3, hpt_3, hxt_3,
#             method
# ):
#     """
#     Plots the waveforms h_{+,x}(t) against time.
#     """
#     # Interpolations for continuous plotting.
#     t_int_1 = np.linspace(t_1[0], t_1[-1], 20*len(t_1))
#     hpt_int_1 = PchipInterpolator(t_1, hpt_1)
#     hxt_int_1 = PchipInterpolator(t_1, hxt_1)
#     t_int_2 = np.linspace(t_2[0], t_2[-1], 20*len(t_2))
#     hpt_int_2 = PchipInterpolator(t_2, hpt_2)
#     hxt_int_2 = PchipInterpolator(t_2, hxt_2)
#     t_int_3 = np.linspace(t_3[0], t_3[-1], 20*len(t_3))
#     hpt_int_3 = PchipInterpolator(t_3, hpt_3)
#     hxt_int_3 = PchipInterpolator(t_3, hxt_3)
    
#     fig, axs = plt.subplots(2, 1, figsize=(10,8), tight_layout = True)
    
#     ax = axs[0]
#     ax.plot(t_int_1, hpt_int_1(t_int_1), color="black", label=method +" method")
#     ax.plot(t_int_2, hpt_int_2(t_int_2), color="black")
#     ax.plot(t_int_3, hpt_int_3(t_int_3), color="black")
#     #ax.scatter(t, hpt, s=0.5, color="black")
#     ax.set_xlabel(r"$t\quad [days]$") ; ax.set_ylabel(r"$h_{+}(t)$")
#     ax.set_xscale("log")
#     ax.legend(loc="upper left", frameon=False, handlelength=0)
#     ax.grid(False)
    
#     ax = axs[1]
#     ax.plot(t_int_1, hxt_int_1(t_int_1), color="black", label=method+" method")
#     ax.plot(t_int_2, hxt_int_2(t_int_2), color="black")
#     ax.plot(t_int_3, hxt_int_3(t_int_3), color="black")
#     #ax.scatter(t, hxt, s=0.5, color="black")
#     ax.set_xlabel(r"$t\quad [days]$") ; ax.set_ylabel(r"$h_{\times}(t)$")
#     ax.set_xscale("log")
#     ax.grid(False)
    
# def plot_hf_e(f_1, hpf_1, hxf_1,
#               f_2, hpf_2, hxf_2,
#               f_3, hpf_3, hxf_3,
#               method
# ):
#     """
#     Plots the waveforms h_{+,x}(f) against frequency.
#     """
#     # f in mHz.
#     days_rev_to_mHz = 1 / (24 * 60 * 60) * 1e3
    
#     # Plot.
#     fig, axs = plt.subplots(2, 1, figsize=(10, 8), tight_layout = True)
    
#     ax = axs[0]
#     ax.plot(f_1*days_rev_to_mHz, hpf_1, color="black", label=method+" method")
#     ax.plot(f_2*days_rev_to_mHz, hpf_2, color="black")
#     ax.plot(f_3*days_rev_to_mHz, hpf_3, color="black")
#     ax.set_xlabel(r"$f\quad [mHz]$") ; ax.set_ylabel(r"$|\tilde{h}_{+}(f)|$")
#     ax.set_xscale("log")
#     ax.legend(loc="upper left", frameon=False, handlelength=0)
#     ax.grid(False)
    
#     ax = axs[1]
#     ax.plot(f_1*days_rev_to_mHz, hxf_1, color="black")
#     ax.plot(f_2*days_rev_to_mHz, hxf_2, color="black")
#     ax.plot(f_3*days_rev_to_mHz, hxf_3, color="black")
#     ax.set_xlabel(r"$f\quad [mHz]$") ; ax.set_ylabel(r"$|\tilde{h}_{\times}(f)|$")
#     ax.set_xscale("log")
#     ax.grid(False)
    
# def plot_hf_loglog_e(f_1, hpf_1, hxf_1,
#                      f_2, hpf_2, hxf_2,
#                      f_3, hpf_3, hxf_3,
#                      method
# ):
#     """
#     Plots the waveforms h_{+,x}(f) against frequency.
#     """
#     # f in mHz.
#     days_rev_to_mHz = 1 / (24 * 60 * 60) * 1e3
    
#     # Plot.
#     fig, axs = plt.subplots(2, 1, figsize=(10, 8), tight_layout = True)
    
#     ax = axs[0]
#     ax.plot(f_1*days_rev_to_mHz, hpf_1, color="black", label=method+" method")
#     ax.plot(f_2*days_rev_to_mHz, hpf_2, color="black")
#     ax.plot(f_3*days_rev_to_mHz, hpf_3, color="black")
#     ax.set_xlabel(r"$f\quad [mHz]$") ; ax.set_ylabel(r"$|\tilde{h}_{+}(f)|$")
#     ax.set_xscale("log") ; ax.set_yscale("log")
#     ax.legend(loc="upper left", frameon=False, handlelength=0)
#     ax.grid(False)
    
#     ax = axs[1]
#     ax.plot(f_1*days_rev_to_mHz, hxf_1, color="black")
#     ax.plot(f_2*days_rev_to_mHz, hxf_2, color="black")
#     ax.plot(f_3*days_rev_to_mHz, hxf_3, color="black")
#     ax.set_xlabel(r"$f\quad [mHz]$") ; ax.set_ylabel(r"$|\tilde{h}_{\times}(f)|$")
#     ax.set_xscale("log") ; ax.set_yscale("log") 
#     ax.grid(False)