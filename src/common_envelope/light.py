import matplotlib.pyplot as plt
import numpy as np

from .lisa import characteristic_strain, noise_curve

def get_x_y_coordinates_simple(r, phi):
    """
    Converts polar coordinates (r, phi) to Cartesian coordinates (x, y).

    Parameters
    ----------
    r : array_like
        Radial coordinate
    phi : array_like
        Angular coordinate (radians)

    Returns
    -------
    x, y : ndarray
        Cartesian coordinates
    """
    x = r * np.cos(phi)
    y = r * np.sin(phi)

    return x, y

def plot_orbital_separation_simple(x, y):
    """
    Plots the x-y orbital separation.
    """
    plt.figure(figsize=(6, 6))
    plt.plot(x, y, color="black")
    plt.xlabel(r"$x$ [$R_{\odot}$]")
    plt.ylabel(r"$y$ [$R_{\odot}$]")
    plt.axis("equal")
    plt.tight_layout()

def Sensitivity_Curves_5(f_1, hpf_1, hxf_1,
                           f_2, hpf_2, hxf_2,
                           f_3, hpf_3, hxf_3,
                           f_4, hpf_4, hxf_4,
                           f_5, hpf_5, hxf_5,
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
    The comparison uses the one-sided effective LISA noise PSD.

    The strains are plotted against frequency in log-log scale.

    The plot includes different colors for each source and text labels with the
    corresponding chirp mass.

    """
    
    frequencies, hn = noise_curve(lim1, lim2)
    hc_1 = characteristic_strain(f_1, hpf_1, hxf_1)
    hc_2 = characteristic_strain(f_2, hpf_2, hxf_2)
    hc_3 = characteristic_strain(f_3, hpf_3, hxf_3)
    hc_4 = characteristic_strain(f_4, hpf_4, hxf_4)
    hc_5 = characteristic_strain(f_5, hpf_5, hxf_5)

    # Plot.
    fig, ax = plt.subplots(1, 1, figsize=(6, 5), tight_layout=True)

    # Plot hc_i with different colors and add text with chirp mass.
    ax.plot(f_1, hc_1, label=r"$\mathcal{{M}}$ = {:.2f} $M_\odot$".format(M_chirp[0]), linewidth=1.4, color="dodgerblue")
    ax.plot(f_2, hc_2, label=r"$\mathcal{{M}}$ = {:.2f} $M_\odot$".format(M_chirp[1]), linewidth=1.4, color="crimson")
    ax.plot(f_3, hc_3, label=r"$\mathcal{{M}}$ = {:.2f} $M_\odot$".format(M_chirp[2]), linewidth=1.4, color="darkorange")
    ax.plot(f_4, hc_4, label=r"$\mathcal{{M}}$ = {:.2f} $M_\odot$".format(M_chirp[3]), linewidth=1.4, color="mediumpurple")
    ax.plot(f_5, hc_5, label=r"$\mathcal{{M}}$ = {:.2f} $M_\odot$".format(M_chirp[4]), linewidth=1.4, color="seagreen")

    # Plot hn
    ax.plot(frequencies, hn, "k--", label=r"LISA sensitivity", linewidth=1.4)

    ax.set_xlim(lim1, lim2) ; ax.set_ylim(lim3, lim4)
    ax.set_xscale("log") ; ax.set_yscale("log")
    ax.set_xlabel(r"Frequency [$\mathrm{Hz}$]") ; ax.set_ylabel("Characteristic Strain")
    fig.legend(frameon=False, handlelength=1, fontsize=14, bbox_to_anchor=(1.25, 0.95))
    ax.grid(False)
