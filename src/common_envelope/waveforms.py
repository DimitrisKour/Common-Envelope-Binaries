"""
Contains all necessary utility functions to calculate the waveforms in both time and frequency domains. 
Also contains some plotting functions for h_{+,x}(t) and \tilde{h}_{+,x}(f).
"""
import matplotlib.pyplot as plt
import numpy as np
from scipy.interpolate import PchipInterpolator

from .constants import G, c
from .paths import LISA_NOISE
from scipy.signal.windows import blackmanharris
from scipy.integrate import trapezoid
from scipy.fft import next_fast_len, rfft, rfftfreq

# ----------------------------------------------------------------------------
# Initial conditions inside the star - Circular conditions.
# ----------------------------------------------------------------------------

def _polarizations(t, r, phi, vr, vphi, m1, m2, d, phi_n, theta_n):
    """Quadrupole projection in the original solar-radius, solar-mass and day units."""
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
    return hpt_original, hxt_original


def _spectrum(signal, window, fft_size, scale):
    return scale * np.abs(rfft(signal * window, n=fft_size))


def h(t, r, phi, vr, vphi, m1, m2, d, phi_n, theta_n, dt=5, pad_factor=2,
      *, convention="physical"):
    """Return uniform time [days], h+, hx, f [Hz], |h+(f)| and |hx(f)| [s].

    dt is the requested maximum waveform spacing in seconds. The physical grid
    includes both trajectory endpoints. Its actual spacing normalizes the
    continuous Fourier transform of the tapered finite record. pad_factor
    refines the frequency grid. The thesis convention reproduces the old grid,
    padded-window placement, and FFT amplitude scaling.
    """
    t = np.asarray(t)
    if t.ndim != 1 or len(t) < 2:
        raise ValueError("A waveform requires at least two orbit samples.")
    if not np.isfinite(dt) or dt <= 0 or not np.isfinite(pad_factor) or pad_factor < 1:
        raise ValueError("dt must be positive and pad_factor must be at least one.")
    if convention not in ("physical", "thesis"):
        raise ValueError(f"Unknown Fourier convention: {convention!r}")

    seconds_per_day = 86400.0
    days_per_second = 1 / seconds_per_day
    if convention == "thesis":
        step_days = dt * days_per_second
        n = int((1 / step_days) * t[-1])
    else:
        n = int(np.ceil((t[-1] - t[0]) * seconds_per_day / dt)) + 1
    if n < 2:
        raise ValueError("Too few waveform samples for the chosen cadence.")
    uniform = np.linspace(t[0], t[-1], n)
    tracks = [PchipInterpolator(t, series) for series in (r, phi, vr, vphi)]
    plus = np.empty(n)
    cross = np.empty(n)
    distance = d * 4.435e10  # kpc to solar radii

    # One overlapping sample at each edge gives the full-grid centred gradient
    # inside every block, without retaining four dense interpolated tracks.
    block_size = 262144
    for start in range(0, n, block_size):
        stop = min(start + block_size, n)
        left = max(0, start - 1)
        right = min(n, stop + 1)
        times = uniform[left:right]
        block_plus, block_cross = _polarizations(
            times, *(track(times) for track in tracks), m1, np.asarray(m2),
            np.asarray(distance), np.asarray(phi_n), np.asarray(theta_n))
        keep = slice(start - left, stop - left)
        plus[start:stop] = block_plus[keep]
        cross[start:stop] = block_cross[keep]

    requested = n + int(n * (pad_factor - 1))
    if convention == "thesis":
        # Window on the padded grid, then discard coefficients applied to zeros.
        window = blackmanharris(requested)[:n]
        freq = rfftfreq(requested, step_days) * days_per_second
        def amplitude(x):
            return np.abs(rfft(x * window, n=requested)) / np.sqrt(requested) / days_per_second
        return uniform, plus, cross, freq, amplitude(plus), amplitude(cross)

    step_seconds = (uniform[-1] - uniform[0]) * seconds_per_day / (n - 1)
    fft_size = next_fast_len(requested, real=True) if pad_factor > 1 else n
    window = blackmanharris(n)
    return (uniform, plus, cross, rfftfreq(fft_size, step_seconds),
            _spectrum(plus, window, fft_size, step_seconds),
            _spectrum(cross, window, fft_size, step_seconds))


def R(f):
    """
    Sky and polarization averaged signal response function for LISA. Based on arXiv:1803.01944v2  [astro-ph.HE]  15 Oct 2018.
    """

    f_star = 19.09 * (10**(-3)) # mHz

    return (3 / 10) * 1 / (1 + 0.6*((f / f_star)**2))

def SNR(f, hp, hx, d):
    # Read data from lisasens.txt. (Sn^{double_sided} = 1/2 * Sn)
    data = np.loadtxt(LISA_NOISE)
    frequencies, Sn = data[:, 0], data[:, 1]  # Assuming lisasens.txt has two columns

    # Interpolate Sn with respect to frequencies. Then get a new Sn array with respect to f.
    Sn_interp = PchipInterpolator(frequencies, Sn)
    Sn = Sn_interp(f)

    R_f = R(f)

    # Calculate integrand.
    integrand = 4 * (R_f * (np.abs(hx)**2 + np.abs(hp)**2)) / Sn

    # Calculate SNR using numerical integration
    integral = trapezoid(integrand, f)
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
    r"""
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
    data = np.loadtxt(LISA_NOISE)
    frequencies, Sn = data[:, 0], data[:, 1]
    hn = np.sqrt(frequencies * Sn / 2)

    # Calculate \tilde{h}(f) = \sqrt{\tilde{h}_{+}(f)^2 + \tilde{h}_{\times}(f)^2}.
    # Calculate h_{c}(f) = 2*f*\tilde{h}(f).
    hf_1 = np.sqrt(R(f_1) * (hpf_1**2 + hxf_1**2)) 
    hc_1 = 2 * f_1 * hf_1 
    hf_2 = np.sqrt(R(f_2) * (hpf_2**2 + hxf_2**2))
    hc_2 = 2 * f_2 * hf_2 
    hf_3 = np.sqrt(R(f_3) * (hpf_3**2 + hxf_3**2)) 
    hc_3 = 2 * f_3 * hf_3 
    hf_4 = np.sqrt(R(f_4) * (hpf_4**2 + hxf_4**2)) 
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
    ax.set_xlabel(r"Frequency [$\mathrm{Hz}$]") ; ax.set_ylabel("Characteristic Strain")
    fig.legend(frameon=False, handlelength=1, fontsize=14, bbox_to_anchor=(1.25, 0.95))
    ax.grid(False)  

def Sensitivity_Curve_single(f, hpf, hxf,
                             M_chirp,
                             lim1, lim2, lim3, lim4):
    r"""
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
    data = np.loadtxt(LISA_NOISE)
    frequencies, Sn = data[:, 0], data[:, 1]
    hn = np.sqrt(frequencies * Sn / 2)

    # Calculate \tilde{h}(f) = \sqrt{\tilde{h}_{+}(f)^2 + \tilde{h}_{\times}(f)^2}.
    # Calculate h_{c}(f) = 2*f*\tilde{h}(f).
    R_f = R(f)
    hf = np.sqrt(R_f * (hpf**2 + hxf**2)) 
    hc = 2 * f * hf

    # Plot.
    fig, ax = plt.subplots(1, 1, figsize=(6, 5), tight_layout=True)

    # Plot hc_i with different colors and add text with chirp mass.
    ax.plot(f, hc, label=r"$\mathcal{{M}}$ = {:.2f} $M_\odot$".format(M_chirp), linewidth=1.4, color="dodgerblue")

    # Plot hn
    ax.plot(frequencies, hn, "k--", label=r"LISA sensitivity", linewidth=1.4)

    ax.set_xlim(lim1, lim2) ; ax.set_ylim(lim3, lim4)
    ax.set_xscale("log") ; ax.set_yscale("log")
    ax.set_xlabel(r"Frequency [$\mathrm{Hz}$]") ; ax.set_ylabel("Characteristic Strain")
    fig.legend(frameon=False, handlelength=1, fontsize=14, bbox_to_anchor=(1.25, 0.95))
    ax.grid(False)  

def Sensitivity_Curves_strong(t_1, f_1, hpf_1, hxf_1,
                              t_2, f_2, hpf_2, hxf_2,
                              t_3, f_3, hpf_3, hxf_3,
                              M_chirp,
                              lim1, lim2, lim3, lim4):
    r"""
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
    data = np.loadtxt(LISA_NOISE)
    frequencies, Sn = data[:, 0], data[:, 1]
    hn = np.sqrt(frequencies * Sn / 2)

    # Calculate \tilde{h}(f) = \tilde{h}_{+}(f) + \tilde{h}_{\times}(f).
    # Calculate h_{c}(f) = 2*f*\tilde{h}(f).
    hf_1 = np.sqrt(R(f_1) * (hpf_1**2 + hxf_1**2)) 
    hc_1 = 2 * f_1 * hf_1
    hf_2 = np.sqrt(R(f_2) * (hpf_2**2 + hxf_2**2)) 
    hc_2 = 2 * f_2 * hf_2
    hf_3 = np.sqrt(R(f_3) * (hpf_3**2 + hxf_3**2)) 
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
    ax.set_xlabel(r"Frequency [$\mathrm{Hz}$]") ; ax.set_ylabel("Characteristic Strain")
    ax.legend(frameon=False, handlelength=1, fontsize=12, loc="upper right")  
    ax.grid(False)

import numpy as np
import matplotlib.pyplot as plt

def snr_grids(
    M_chirp,
    snr_at_d0,
    d0=7.0,
    d_min=5.0,
    d_max=15.0,
    n_d=300,
    cmap="YlGnBu"
):
    """
    Plot an SNR grid as a function of chirp mass and distance.

    Parameters
    ----------
    M_chirp : array-like
        Array of chirp masses (in solar masses).
    snr_at_d0 : array-like
        SNR values computed at reference distance d0 (same order as M_chirp).
    d0 : float, optional
        Reference distance (kpc) at which SNRs were computed.
    d_min : float, optional
        Minimum distance to plot (kpc).
    d_max : float, optional
        Maximum distance to plot (kpc).
    n_d : int, optional
        Number of distance points to use in the linspace.
    cmap : str, optional
        Matplotlib colormap.

    Returns
    -------
    fig : matplotlib.figure.Figure
        Figure object so the caller can save it externally.
    ax : matplotlib.axes.Axes
        Axes object.
    """

    M_chirp = np.array(M_chirp, dtype=float)
    snr_at_d0 = np.array(snr_at_d0, dtype=float)

    # Distance array
    d_vals = np.linspace(d_min, d_max, n_d)

    # Build 2D grid
    # shape: (len(M_chirp), len(d_vals))
    D, M = np.meshgrid(d_vals, M_chirp)

    # SNR scaling: snr(d) = snr_at_d0 * (d0 / d)
    # We broadcast over distance axis
    snr_grid = snr_at_d0[:, None] * (d0 / d_vals[None, :])

    # Plot
    fig, ax = plt.subplots(figsize=(7, 5))

    # pcolormesh wants the data in shape (N, M)
    pcm = ax.pcolormesh(D, M, snr_grid, shading='auto', cmap=cmap)

    # Labels
    ax.set_xlabel("Distance d (kpc)", fontsize=12)
    ax.set_ylabel(r"Chirp Mass $\mathcal{M}$ ($M_\odot$)", fontsize=12)

    # Colorbar
    cbar = fig.colorbar(pcm, ax=ax)
    cbar.set_label("SNR", fontsize=12)

    ax.set_title("SNR Grid", fontsize=14)

    plt.tight_layout()
    return fig, ax
