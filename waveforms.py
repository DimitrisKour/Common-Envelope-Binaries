"""
Contains all necessary utility functions to calculate the waveforms in both time and frequency domains. 
Also contains some plotting functions for h_{+,x}(t) and \tilde{h}_{+,x}(f).
"""
from internal_structure import *
from utils import *

# ----------------------------------------------------------------------------
# Initial conditions inside the star - Circular conditions.
# ----------------------------------------------------------------------------

def h(t, r, phi, vr, vphi, m1, m2, d, phi_n, theta_n):
    
    # d will be given in kpc, but the orbits are calculated in R_{\odot}.
    kpc_to_Rsun = 4.435 * 1e7
    d *= kpc_to_Rsun
    
    # Turn all inputs into numpy arrays, except for m1, because an interpolated function is passed in.
    t = np.array(t) ; r = np.array(r) ; phi = np.array(phi) ; vr = np.array(vr) ; vphi = np.array(vphi)
    m2 = np.array(m2) ; d = np.array(d) ; phi_n = np.array(phi_n) ; theta_n = np.array(theta_n)
    
    # Interpolate orbits, so as to get a more uniform representation of the orbital evolution (which was calculated adaptively).
    r = PchipInterpolator(t, r) ; phi = PchipInterpolator(t, phi) ; vr = PchipInterpolator(t, vr) ; vphi = PchipInterpolator(t, vphi)
    t = np.linspace(t[0], t[-1], len(t))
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
    hpt = (coef * 
          ddot_M11 * ((np.cos(phi_n)**2) - (np.sin(phi_n)**2) * (np.cos(theta_n)**2)) + 
          ddot_M22 * ((np.sin(phi_n)**2) - (np.cos(phi_n)**2) * (np.cos(theta_n)**2)) - 
          ddot_M12 * np.sin(2*phi_n) * (1 + (np.cos(theta_n)**2))
          )
    
    hxt = (coef * 
          (ddot_M11 - ddot_M22) * np.sin(2*phi_n) * np.cos(theta_n) + 
          2 * ddot_M12 * np.cos(2*phi_n) * np.cos(theta_n)
          )
    
    # Interpolate hpt and hxt based on the previous arrays and create a linspaced array t to do the FFT. (Depricated, because now the orbits themselves are interpolated.)
    # hpt = PchipInterpolator(t, hpt)
    # hxt = PchipInterpolator(t, hxt)
    # t = np.linspace(t[0], t[-1], len(t))
    # hpt = hpt(t)
    # hxt = hxt(t)
    
    # Calculate f, h_{+,x}(f) by applying an FFT.
    N = len(t) 
    f = np.fft.rfftfreq(N, d=(t[1] - t[0]))
    hpf = np.abs(np.fft.rfft(hpt))
    hxf = np.abs(np.fft.rfft(hxt))
    
    return t, hpt, hxt, f, hpf, hxf

def plot_ht(t, hpt, hxt, method):
    """
    Plots the waveforms h_{+,x}(t) against time.
    """
    # Interpolations for continuous plotting.
    t_int = np.linspace(t[0], t[-1], 20*len(t))
    hpt_int = PchipInterpolator(t, hpt)
    hxt_int = PchipInterpolator(t, hxt)
    
    fig, axs = plt.subplots(2, 1, figsize=(10,8), tight_layout = True)
    
    ax = axs[0]
    ax.plot(t_int, hpt_int(t_int), color="black", label=method+" method")
    #ax.scatter(t, hpt, s=0.5, color="black")
    ax.set_xlabel(r"$t\quad [days]$") ; ax.set_ylabel(r"$h_{+}(t)$")
    ax.set_xscale("log")
    ax.legend(loc="upper left", frameon=False, handlelength=0)
    ax.grid(False)
    
    ax = axs[1]
    ax.plot(t_int, hxt_int(t_int), color="black", label=method+" method")
    #ax.scatter(t, hxt, s=0.5, color="black")
    ax.set_xlabel(r"$t\quad [days]$") ; ax.set_ylabel(r"$h_{\times}(t)$")
    ax.set_xscale("log")
    ax.grid(False)
    
def plot_hf(f, hpf, hxf, method):
    """
    Plots the waveforms h_{+,x}(f) against frequency.
    """
    # f in mHz.
    days_rev_to_mHz = 1 / (24 * 60 * 60) * 1e3
    
    # Plot.
    fig, axs = plt.subplots(2, 1, figsize=(10, 8), tight_layout = True)
    
    ax = axs[0]
    ax.plot(f*days_rev_to_mHz, hpf, color="black", label=method+" method")
    ax.set_xlabel(r"$f\quad [mHz]$") ; ax.set_ylabel(r"$|\tilde{h}_{+}(f)|$")
    ax.set_xscale("log")
    ax.legend(loc="upper left", frameon=False, handlelength=0)
    ax.grid(False)
    
    ax = axs[1]
    ax.plot(f*days_rev_to_mHz, hxf, color="black")
    ax.set_xlabel(r"$f\quad [mHz]$") ; ax.set_ylabel(r"$|\tilde{h}_{\times}(f)|$")
    ax.set_xscale("log")
    ax.grid(False)
    
def plot_hf_loglog(f, hpf, hxf, method):
    """
    Plots the waveforms h_{+,x}(f) against frequency.
    """
    # f in mHz.
    days_rev_to_mHz = 1 / (24 * 60 * 60) * 1e3
    
    # Plot.
    fig, axs = plt.subplots(2, 1, figsize=(10, 8), tight_layout = True)
    
    ax = axs[0]
    ax.plot(f*days_rev_to_mHz, hpf, color="black", label=method+" method")
    ax.set_xlabel(r"$f\quad [mHz]$") ; ax.set_ylabel(r"$|\tilde{h}_{+}(f)|$")
    ax.set_xscale("log") ; ax.set_yscale("log")
    ax.legend(loc="upper left", frameon=False, handlelength=0)
    ax.grid(False)
    
    ax = axs[1]
    ax.plot(f*days_rev_to_mHz, hxf, color="black")
    ax.set_xlabel(r"$f\quad [mHz]$") ; ax.set_ylabel(r"$|\tilde{h}_{\times}(f)|$")
    ax.set_xscale("log") ; ax.set_yscale("log") 
    ax.grid(False)
    
# ----------------------------------------------------------------------------
# Initially eccentric orbits..
# ----------------------------------------------------------------------------
    
def plot_ht_e(t_1, hpt_1, hxt_1,
            t_2, hpt_2, hxt_2,
            t_3, hpt_3, hxt_3,
            method
):
    """
    Plots the waveforms h_{+,x}(t) against time.
    """
    # Interpolations for continuous plotting.
    t_int_1 = np.linspace(t_1[0], t_1[-1], 20*len(t_1))
    hpt_int_1 = PchipInterpolator(t_1, hpt_1)
    hxt_int_1 = PchipInterpolator(t_1, hxt_1)
    t_int_2 = np.linspace(t_2[0], t_2[-1], 20*len(t_2))
    hpt_int_2 = PchipInterpolator(t_2, hpt_2)
    hxt_int_2 = PchipInterpolator(t_2, hxt_2)
    t_int_3 = np.linspace(t_3[0], t_3[-1], 20*len(t_3))
    hpt_int_3 = PchipInterpolator(t_3, hpt_3)
    hxt_int_3 = PchipInterpolator(t_3, hxt_3)
    
    fig, axs = plt.subplots(2, 1, figsize=(10,8), tight_layout = True)
    
    ax = axs[0]
    ax.plot(t_int_1, hpt_int_1(t_int_1), color="black", label=method +" method")
    ax.plot(t_int_2, hpt_int_2(t_int_2), color="black")
    ax.plot(t_int_3, hpt_int_3(t_int_3), color="black")
    #ax.scatter(t, hpt, s=0.5, color="black")
    ax.set_xlabel(r"$t\quad [days]$") ; ax.set_ylabel(r"$h_{+}(t)$")
    ax.set_xscale("log")
    ax.legend(loc="upper left", frameon=False, handlelength=0)
    ax.grid(False)
    
    ax = axs[1]
    ax.plot(t_int_1, hxt_int_1(t_int_1), color="black", label=method+" method")
    ax.plot(t_int_2, hxt_int_2(t_int_2), color="black")
    ax.plot(t_int_3, hxt_int_3(t_int_3), color="black")
    #ax.scatter(t, hxt, s=0.5, color="black")
    ax.set_xlabel(r"$t\quad [days]$") ; ax.set_ylabel(r"$h_{\times}(t)$")
    ax.set_xscale("log")
    ax.grid(False)
    
def plot_hf_e(f_1, hpf_1, hxf_1,
              f_2, hpf_2, hxf_2,
              f_3, hpf_3, hxf_3,
              method
):
    """
    Plots the waveforms h_{+,x}(f) against frequency.
    """
    # f in mHz.
    days_rev_to_mHz = 1 / (24 * 60 * 60) * 1e3
    
    # Plot.
    fig, axs = plt.subplots(2, 1, figsize=(10, 8), tight_layout = True)
    
    ax = axs[0]
    ax.plot(f_1*days_rev_to_mHz, hpf_1, color="black", label=method+" method")
    ax.plot(f_2*days_rev_to_mHz, hpf_2, color="black")
    ax.plot(f_3*days_rev_to_mHz, hpf_3, color="black")
    ax.set_xlabel(r"$f\quad [mHz]$") ; ax.set_ylabel(r"$|\tilde{h}_{+}(f)|$")
    ax.set_xscale("log")
    ax.legend(loc="upper left", frameon=False, handlelength=0)
    ax.grid(False)
    
    ax = axs[1]
    ax.plot(f_1*days_rev_to_mHz, hxf_1, color="black")
    ax.plot(f_2*days_rev_to_mHz, hxf_2, color="black")
    ax.plot(f_3*days_rev_to_mHz, hxf_3, color="black")
    ax.set_xlabel(r"$f\quad [mHz]$") ; ax.set_ylabel(r"$|\tilde{h}_{\times}(f)|$")
    ax.set_xscale("log")
    ax.grid(False)
    
def plot_hf_loglog_e(f_1, hpf_1, hxf_1,
                     f_2, hpf_2, hxf_2,
                     f_3, hpf_3, hxf_3,
                     method
):
    """
    Plots the waveforms h_{+,x}(f) against frequency.
    """
    # f in mHz.
    days_rev_to_mHz = 1 / (24 * 60 * 60) * 1e3
    
    # Plot.
    fig, axs = plt.subplots(2, 1, figsize=(10, 8), tight_layout = True)
    
    ax = axs[0]
    ax.plot(f_1*days_rev_to_mHz, hpf_1, color="black", label=method+" method")
    ax.plot(f_2*days_rev_to_mHz, hpf_2, color="black")
    ax.plot(f_3*days_rev_to_mHz, hpf_3, color="black")
    ax.set_xlabel(r"$f\quad [mHz]$") ; ax.set_ylabel(r"$|\tilde{h}_{+}(f)|$")
    ax.set_xscale("log") ; ax.set_yscale("log")
    ax.legend(loc="upper left", frameon=False, handlelength=0)
    ax.grid(False)
    
    ax = axs[1]
    ax.plot(f_1*days_rev_to_mHz, hxf_1, color="black")
    ax.plot(f_2*days_rev_to_mHz, hxf_2, color="black")
    ax.plot(f_3*days_rev_to_mHz, hxf_3, color="black")
    ax.set_xlabel(r"$f\quad [mHz]$") ; ax.set_ylabel(r"$|\tilde{h}_{\times}(f)|$")
    ax.set_xscale("log") ; ax.set_yscale("log") 
    ax.grid(False)
