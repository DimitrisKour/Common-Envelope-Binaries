"""
Contains all necessary utility functions to calculate the waveforms in both time and frequency domains. 
Also contains some plotting functions for h_{+,x}(t) and \tilde{h}_{+,x}(f).
"""
from internal_structure import *
from utils import *
from scipy.signal import blackmanharris
from scipy.fft import rfft, rfftfreq

# ----------------------------------------------------------------------------
# Initial conditions inside the star - Circular conditions.
# ----------------------------------------------------------------------------

def h(t, r, phi, vr, vphi, m1, m2, d, phi_n, theta_n, dt=5, pad_factor=2):
    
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
    - d: Distance to the source [kpc]
    - phi_n: Azimuthal angle of the source
    - theta_n: Polar angle of the source (inclination)
    - dt: time-step [sec]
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

    # Return in Hz.
    days_rev_to_Hz = 1 / (24 * 60 * 60)
    
    # Turn all inputs into numpy arrays, except for m1, because an interpolated function is passed in.
    t = np.array(t) ; r = np.array(r) ; phi = np.array(phi) ; vr = np.array(vr) ; vphi = np.array(vphi)
    m2 = np.array(m2) ; d = np.array(d) ; phi_n = np.array(phi_n) ; theta_n = np.array(theta_n)
    
    # Interpolate orbits. This gives a uniform representation of the orbital evolution (which was calculated adaptively).
    r = PchipInterpolator(t, r) ; phi = PchipInterpolator(t, phi) ; vr = PchipInterpolator(t, vr) ; vphi = PchipInterpolator(t, vphi)
    dt *= 1 / (24 * 60 * 60) # given in days.
    sample_rate = 1 / dt
    N = int(sample_rate * t[-1])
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

    # Zero-padding.
    hpt = np.pad(hpt_original, (0, int(N * (pad_factor - 1))), mode="constant")
    hxt = np.pad(hxt_original, (0, int(N * (pad_factor - 1))), mode="constant")

    # Apply Blackman-Harris window to the original signals.
    window = blackmanharris(len(hpt)) 
    hpt *= window
    hxt *= window
    
    # Calculate f, \tilde{h}_{+,x}(f).
    N_ = len(hpt) 
    f = rfftfreq(N_, dt)
    hpf = np.abs(rfft(hpt)) / np.sqrt(N_)
    hxf = np.abs(rfft(hxt))  / np.sqrt(N_)

    return t, hpt_original, hxt_original, f * days_rev_to_Hz, hpf / days_rev_to_Hz, hxf / days_rev_to_Hz # FFT is in f^{-1} units. Turn to Hz^{-1}.

def SNR(f, hp, hx, d):
    # Read data from lisasens.txt. (Sn^{double_sided} = 1/2 * Sn)
    data = np.loadtxt("lisasens.txt")
    frequencies, Sn = data[:, 0], data[:, 1]  # Assuming lisasens.txt has two columns

    # Interpolate Sn with respect to frequencies. Then get a new Sn array with respect to f.
    Sn_interp = PchipInterpolator(frequencies, Sn)
    Sn = Sn_interp(f)

    # Calculate integrand.
    integrand = 4 * (np.abs(hx)**2 + np.abs(hp)**2) / Sn

    # Calculate SNR using numerical integration
    integral = np.trapz(integrand, f)
    snr = np.sqrt(integral)

    print(f"\nDistance from the source: {d} kpc.")
    print(f"Calculated SNR: {snr}\n")

    return snr

def plot_ht(t, hpt, hxt, mu, M, log=True, MS=True):
    """
    Plot the waveforms h_{+,x}(t) against time.

    Parameters:
    - t (array): Time array.
    - hpt (array): Waveform array for h_{+}.
    - hxt (array): Waveform array for h_{\times}.
    - mu (float): Mass ratio.
    - M (float): Total mass.
    - log (bool, optional): Whether to use a logarithmic scale on the x-axis. Default is True.
    - MS (bool, optional): If True, label the y-axis with WDMS; otherwise, label with WDRG. Default is True.
    """

    # Interpolations for continuous plotting. 
    t_int = np.linspace(t[0], t[-1], len(t)) # Could change to n*len(t) for visual purposes.
    hpt_int = PchipInterpolator(t, hpt)
    hxt_int = PchipInterpolator(t, hxt)

    # Chirp mass calculation.
    M_chirp = (mu**(3/5)) * (M**(2/5))
    
    fig, axs = plt.subplots(2, 1, figsize=(10,8), tight_layout = True)
    
    ax = axs[0]
    if MS == True:
        ax.plot(t_int - t_int[-1], hpt_int(t_int), color="black", label=r"$\mathcal{{M}}_{{\mathrm{{WDMS}}}}$ = {:.2f} $M_\odot$".format(M_chirp))
    else:
        ax.plot(t_int - t_int[-1], hpt_int(t_int), color="black", label=r"$\mathcal{{M}}_{{\mathrm{{WDRG}}}}$ = {:.2f} $M_\odot$".format(M_chirp))
    ax.set_xlabel(r"$t-t_{*}$ [$days$]") ; ax.set_ylabel(r"$h_{+}(t)$")
    if log == True:
        ax.set_xscale("symlog")
        ax.set_xticks(ax.get_xticks().tolist() + [0.0])
    ylim = max(abs(lim) for lim in ax.get_ylim())
    ax.set_ylim(-ylim, ylim)
    ax.legend(loc="upper left", frameon=False, handlelength=0)
    ax.grid(False)
    
    ax = axs[1]
    ax.plot(t_int - t_int[-1], hxt_int(t_int), color="black")
    ax.set_xlabel(r"$t-t_{*}$ [$days$]") ; ax.set_ylabel(r"$h_{\times}(t)$")
    if log == True:
        ax.set_xscale("symlog")
        ax.set_xticks(ax.get_xticks().tolist() + [0.0])
    ylim = max(abs(lim) for lim in ax.get_ylim())
    ax.set_ylim(-ylim, ylim)
    ax.grid(False)

def plot_ht_ecc(t, hpt, hxt, mu, M, log=True, MS=True):
    """
    Plot the waveforms h_{+,x}(t) against time (for eccentric orbits, interpolations not needed).

    Parameters:
    - t (array): Time array.
    - hpt (array): Waveform array for h_{+}.
    - hxt (array): Waveform array for h_{\times}.
    - mu (float): Mass ratio.
    - M (float): Total mass.
    - log (bool, optional): Whether to use a logarithmic scale on the x-axis. Default is True.
    - MS (bool, optional): If True, label the y-axis with WDMS; otherwise, label with WDRG. Default is True.
    """

    # Chirp mass calculation.
    M_chirp = (mu**(3/5)) * (M**(2/5))
    
    fig, axs = plt.subplots(2, 1, figsize=(10,8), tight_layout = True)
    
    ax = axs[0]
    if MS == True:
        ax.plot(t - t[-1], hpt, color="black", label=r"$\mathcal{{M}}_{{\mathrm{{WDMS}}}}$ = {:.2f} $M_\odot$".format(M_chirp))
    else:
        ax.plot(t - t[-1], hpt, color="black", label=r"$\mathcal{{M}}_{{\mathrm{{WDRG}}}}$ = {:.2f} $M_\odot$".format(M_chirp))
    ax.set_xlabel(r"$t-t_{*}$ [$days$]") ; ax.set_ylabel(r"$h_{+}(t)$")
    if log == True:
        ax.set_xscale("symlog")
        ax.set_xticks(ax.get_xticks().tolist() + [0.0])
    ylim = max(abs(lim) for lim in ax.get_ylim())
    ax.set_ylim(-ylim, ylim)
    ax.legend(loc="upper left", frameon=False, handlelength=0)
    ax.grid(False)
    
    ax = axs[1]
    ax.plot(t - t[-1], hxt, color="black")
    ax.set_xlabel(r"$t-t_{*}$ [$days$]") ; ax.set_ylabel(r"$h_{\times}(t)$")
    if log == True:
        ax.set_xscale("symlog")
        ax.set_xticks(ax.get_xticks().tolist() + [0.0])
    ylim = max(abs(lim) for lim in ax.get_ylim())
    ax.set_ylim(-ylim, ylim)
    ax.grid(False)

# Deprecated. Only loglog scaling is used for the final plots.
# def plot_hf(f, hpf, hxf, mu, M, MS=True):
#     """
#     Plots the waveforms h_{+,x}(f) against frequency.

#     Parameters:
#     - f (array): Frequency array.
#     - hpf (array): Waveform array for h_{+}.
#     - hxf (array): Waveform array for h_{\times}.
#     - mu (float): Mass ratio.
#     - M (float): Total mass.
#     - MS (bool, optional): If True, label the y-axis with WDMS; otherwise, label with WDRG. Default is True.
#     """

#     # Chirp mass calculation.
#     M_chirp = (mu**(3/5)) * (M**(2/5))
    
#     # Plot.
#     fig, axs = plt.subplots(2, 1, figsize=(10, 8), tight_layout = True)
    
#     ax = axs[0]
#     if MS == True:
#         ax.plot(f, hpf, color="black", label=r"$\mathcal{{M}}_{{\mathrm{{WDMS}}}}$ = {:.2f} $M_\odot$".format(M_chirp))
#     else:
#         ax.plot(f, hpf, color="black", label=r"$\mathcal{{M}}_{{\mathrm{{WDRG}}}}$ = {:.2f} $M_\odot$".format(M_chirp))
#     ax.set_xlabel(r"Frequency $[\mathrm{Hz}$]") ; ax.set_ylabel(r"$|\tilde{h}_{+}(f)|$ [$\mathrm{Hz}^{-1}$]")
#     ax.set_xscale("log")
#     ax.legend(loc="upper left", frameon=False, handlelength=0)
#     ax.grid(False)
    
#     ax = axs[1]
#     ax.plot(f, hxf, color="black")
#     ax.set_xlabel(r"Frequency $[\mathrm{Hz}$]") ; ax.set_ylabel(r"$|\tilde{h}_{\times}(f)|$ [$\mathrm{Hz}^{-1}$]")
#     ax.set_xscale("log")
#     ax.grid(False)
    
def plot_hf_loglog(f, hpf, hxf, mu, M, MS=True):
    """
    Plots the waveforms h_{+,x}(f) against frequency using a log-log scale.

    Parameters:
    - f (array): Frequency array.
    - hpf (array): Waveform array for h_{+}.
    - hxf (array): Waveform array for h_{\times}.
    - mu (float): Reduced mass.
    - M (float): Total mass.
    - MS (bool, optional): If True, label the y-axis with WDMS; otherwise, label with WDRG. Default is True.
    """

    # Chirp mass calculation.
    M_chirp = (mu**(3/5)) * (M**(2/5))
    
    # Plot.
    fig, axs = plt.subplots(2, 1, figsize=(10, 8), tight_layout = True)
    
    ax = axs[0]
    if MS == True:
        ax.plot(f, hpf, color="black", label=r"$\mathcal{{M}}_{{\mathrm{{WDMS}}}}$ = {:.2f} $M_\odot$".format(M_chirp))
    else:
        ax.plot(f, hpf, color="black", label=r"$\mathcal{{M}}_{{\mathrm{{WDRG}}}}$ = {:.2f} $M_\odot$".format(M_chirp))
    ax.set_xlabel(r"Frequency $[\mathrm{Hz}$]") ; ax.set_ylabel(r"$|\tilde{h}_{+}(f)|$ [$\mathrm{Hz}^{-1}$]")
    ax.set_xscale("log") ; ax.set_yscale("log")
    ax.legend(loc="best", frameon=False, handlelength=0)
    ax.grid(False)
    
    ax = axs[1]
    ax.plot(f, hxf, color="black")
    ax.set_xlabel(r"Frequency $[\mathrm{Hz}$]") ; ax.set_ylabel(r"$|\tilde{h}_{\times}(f)|$ [$\mathrm{Hz}^{-1}$]")
    ax.set_xscale("log") ; ax.set_yscale("log") 
    ax.grid(False)

def plot_hf_loglog_comparison(f_1, hpf_1, hxf_1,
                              f_2, hpf_2, hxf_2,
                              mu, M, MS=True):
    """
    Plots the waveforms h_{+,x}(f) against frequency using a log-log scale.

    Parameters:
    - f_1 (array): Frequency array for orbits excluding tides.
    - f_2 (array): Frequency array for orbits including tides.
    - hpf_1 (array): Waveform array for h_{+} for orbits excluding tides.
    - hpf_2 (array): Waveform array for h_{+} for orbits including tides.
    - hxf_1 (array): Waveform array for h_{\times} for orbits excluding tides.
    - hxf_2 (array): Waveform array for h_{\times} for orbits including tides.
    - mu (float): Reduced mass.
    - M (float): Total mass.
    - MS (bool, optional): If True, label the y-axis with WDMS; otherwise, label with WDRG. Default is True.
    """

    # Finding common frequency range
    min_freq = max(min(f_1), min(f_2))
    max_freq = min(max(f_1), max(f_2))

    # Masking the data within the common frequency range
    mask_1 = (f_1 >= min_freq) & (f_1 <= max_freq)
    mask_2 = (f_2 >= min_freq) & (f_2 <= max_freq)

    f_masked_1 = f_1[mask_1]
    f_masked_2 = f_2[mask_2]
    hpf_1_masked = hpf_1[mask_1]
    hxf_1_masked = hxf_1[mask_1]
    hpf_2_masked = hpf_2[mask_2]
    hxf_2_masked = hxf_2[mask_2]

    # Chirp mass calculation.
    M_chirp = (mu**(3/5)) * (M**(2/5))
    
    # Plot.
    fig, axs = plt.subplots(2, 1, figsize=(10, 8), tight_layout=True)
    
    ax = axs[0]
    if MS:
        ax.plot(f_masked_1, hpf_1_masked, color="black", label=r"$\mathcal{{M}}_{{\mathrm{{WDMS}}}}$ = {:.2f} $M_\odot$".format(M_chirp))
        ax.plot(f_masked_2, hpf_2_masked, color="red")
    else:
        ax.plot(f_masked_1, hpf_1_masked, color="black", label=r"$\mathcal{{M}}_{{\mathrm{{WDRG}}}}$ = {:.2f} $M_\odot$".format(M_chirp))
        ax.plot(f_masked_2, hpf_2_masked, color="red")
    ax.set_xlabel(r"Frequency $[\mathrm{Hz}]$") 
    ax.set_ylabel(r"$|\tilde{h}_{+}(f)|$ [$\mathrm{Hz}^{-1}$]")
    ax.set_xscale("log") 
    ax.set_yscale("log")
    ax.legend(loc="best", frameon=False, handlelength=0)
    ax.grid(False)
    
    ax = axs[1]
    ax.plot(f_masked_1, hxf_1_masked, color="black")
    ax.plot(f_masked_2, hxf_2_masked, color="red")
    ax.set_xlabel(r"Frequency $[\mathrm{Hz}]$") 
    ax.set_ylabel(r"$|\tilde{h}_{\times}(f)|$ [$\mathrm{Hz}^{-1}$]")
    ax.set_xscale("log") 
    ax.set_yscale("log") 
    ax.grid(False)

def Sensitivity_Curves_all(f_1, hpf_1, hxf_1,
                           f_2, hpf_2, hxf_2,
                           f_3, hpf_3, hxf_3,
                           f_4, hpf_4, hxf_4,
                           M_chirp,
                           lim1, lim2, lim3, lim4):
    """
    Plots sensitivity curves and gravitational waveforms for multiple sources.

    Parameters:
    - f_1, f_2, f_3, f_4 (array): Frequency arrays for sources 1 to 4.
    - hpf_1, hpf_2, hpf_3, hpf_4 (array): Waveform arrays for h_{+} for sources 1 to 4.
    - hxf_1, hxf_2, hxf_3, hxf_4 (array): Waveform arrays for h_{\times} for sources 1 to 4.
    - M_chirp (array): Chirp masses for sources 1 to 4.
    - lim1, lim2, lim3, lim4 (float): Axis limits for the plot.

    Note:
    The function reads LISA sensitivity data from "lisasens.txt" and calculates
    the characteristic strain hn for plotting. It then plots the gravitational
    waveforms hc_i for sources 1 to 4, as well as the LISA sensitivity curve.

    The characteristic strain hn is calculated as \sqrt(frequencies * Sn / 2),
    where Sn is the noise spectral density.

    The strains are plotted against frequency in log-log scale.

    The plot includes different colors for each source and text labels with the
    corresponding chirp mass.

    """
    
    # Read data from lisasens.txt.
    data = np.loadtxt("lisasens.txt")
    frequencies, Sn = data[:, 0], data[:, 1]
    hn = np.sqrt(frequencies * Sn / 2)

    # Calculate \tilde{h}(f) = \sqrt{\tilde{h}_{+}(f)^2 + \tilde{h}_{\times}(f)^2}.
    # Calculate h_{c}(f) = 2*f*\tilde{h}(f).
    hf_1 = np.sqrt(hpf_1**2 + hxf_1**2) 
    hc_1 = 2 * f_1 * hf_1
    hf_2 = np.sqrt(hpf_2**2 + hxf_2**2) 
    hc_2 = 2 * f_2 * hf_2
    hf_3 = np.sqrt(hpf_3**2 + hxf_3**2) 
    hc_3 = 2 * f_3 * hf_3
    hf_4 = np.sqrt(hpf_4**2 + hxf_4**2) 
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
    ax.grid(False)  

def Sensitivity_Curve_single(f, hpf, hxf,
                             M_chirp,
                             lim1, lim2, lim3, lim4):
    """
    Plots sensitivity curves and gravitational waveforms for multiple sources.

    Parameters:
    - f (array): Frequency array.
    - hpf (array): Waveform array for h_{+}.
    - hxf: Waveform arrays for h_{\times}.
    - M_chirp (float): Chirp mass.
    - lim1, lim2, lim3, lim4 (float): Axis limits for the plot.

    Note:
    The function reads LISA sensitivity data from "lisasens.txt" and calculates
    the characteristic strain hn for plotting. It then plots the gravitational
    waveform hc of the source, as well as the LISA sensitivity curve.

    The characteristic strain hn is calculated as \sqrt(frequencies * Sn / 2),
    where Sn is the noise spectral density.

    The strains are plotted against frequency in log-log scale.
    """
    
    # Read data from lisasens.txt.
    data = np.loadtxt("lisasens.txt")
    frequencies, Sn = data[:, 0], data[:, 1]
    hn = np.sqrt(frequencies * Sn / 2)

    # Calculate \tilde{h}(f) = \sqrt{\tilde{h}_{+}(f)^2 + \tilde{h}_{\times}(f)^2}.
    # Calculate h_{c}(f) = 2*f*\tilde{h}(f).
    hf = np.sqrt(hpf**2 + hxf**2) 
    hc = 2 * f * hf

    # Plot.
    fig, ax = plt.subplots(1, 1, figsize=(6, 5), tight_layout=True)

    # Plot hc_i with different colors and add text with chirp mass.
    ax.plot(f, hc, label=r"$\mathcal{{M}}$ = {:.2f} $M_\odot$".format(M_chirp), linewidth=1.4, color="dodgerblue")

    # Plot hn
    ax.plot(frequencies, hn, "k--", label=r"LISA sensitivity", linewidth=1.4)

    ax.set_xlim(lim1, lim2) ; ax.set_ylim(lim3, lim4)
    ax.set_xscale("log") ; ax.set_yscale("log")
    ax.set_xlabel("Frequency [$\mathrm{Hz}$]") ; ax.set_ylabel("Characteristic Strain")
    fig.legend(frameon=False, handlelength=1, fontsize=14, bbox_to_anchor=(1.25, 0.95))
    ax.grid(False)  

def Sensitivity_Curves_strong(t_1, f_1, hpf_1, hxf_1,
                              t_2, f_2, hpf_2, hxf_2,
                              t_3, f_3, hpf_3, hxf_3,
                              M_chirp,
                              lim1, lim2, lim3, lim4):
    """
    Plots sensitivity curves and gravitational waveforms for strong signals.

    Parameters:
    - t_1, t_2, t_3 (array): Time arrays for sources 1 to 3.
    - f_1, f_2, f_3 (array): Frequency arrays for sources 1 to 3.
    - hpf_1, hpf_2, hpf_3 (array): Waveform arrays for h_{+} for sources 1 to 3.
    - hxf_1, hxf_2, hxf_3 (array): Waveform arrays for h_{\times} for sources 1 to 3.
    - M_chirp (array): Chirp masses for sources 1 to 3.
    - lim1, lim2, lim3, lim4 (float): Axis limits for the plot.

    Note:
    The function reads LISA sensitivity data from "lisasens.txt" and calculates
    the characteristic strain hn for plotting. It then calculates the gravitational
    waveforms hc_i and plots them for sources 1 to 3, along with the LISA sensitivity curve.

    The characteristic strain hn is calculated as \sqrt(frequencies * Sn / 2),
    where Sn is the noise spectral density.

    The strains are plotted against frequency in log-log scale.

    The plot includes different colors for each source and text labels with the
    corresponding chirp mass.

    """
    
    # Read data from lisasens.txt.
    data = np.loadtxt("lisasens.txt")
    frequencies, Sn = data[:, 0], data[:, 1]
    hn = np.sqrt(frequencies * Sn / 2)

    # Calculate \tilde{h}(f) = \tilde{h}_{+}(f) + \tilde{h}_{\times}(f).
    # Calculate h_{c}(f) = 2*f*\tilde{h}(f).
    hf_1 = np.sqrt(hpf_1**2 + hxf_1**2) 
    hc_1 = 2 * f_1 * hf_1
    hf_2 = np.sqrt(hpf_2**2 + hxf_2**2) 
    hc_2 = 2 * f_2 * hf_2
    hf_3 = np.sqrt(hpf_3**2 + hxf_3**2) 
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