# mass_transfer.py
"""
Utility functions for Roche-lobe / mass-transfer estimates in WD+MS binaries.

Units / conventions:
 - Masses in solar masses (Msun)
 - Radii in solar radii (Rsun)
 - Distances/separations returned in solar radii (Rsun)
 - Dimensionless positions x are measured with star 1 at x=0 and star 2 at x=1.
 - q is defined as M2 / M1 
"""

import numpy as np
import matplotlib as mpl
import matplotlib.pyplot as plt

rcparams = {
           "savefig.bbox" : "tight",
           "agg.path.chunksize" : 10000,
           "font.family" : "serif",
           "font.size" : 22,
           "legend.fontsize" : 12,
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

           # Legend
           "legend.frameon" : False,

           # Fontsizes
           "xtick.labelsize" : 16,
           "ytick.labelsize" : 16,
           "legend.fontsize" : 16,
           "legend.title_fontsize" : 16,
           "axes.titlesize" : 16,
           "axes.labelsize" : 16,
           }

mpl.rcParams.update(rcparams)

dpi = 300

# ----------------------------
# Core dimensionless potential
# ----------------------------
def phi_dl(x, y, q):
    """
    Dimensionless Roche potential used by user (consistent with origin at star1, star2 at x=1).
    """
    s1 = np.sqrt(x**2 + y**2)
    s2 = np.sqrt((x - 1.0)**2 + y**2)
    return (2.0 / (1.0 + q)) * (1.0 / s1) + (2.0 * q / (1.0 + q)) * (1.0 / s2) + (x - q/(1.0+q))**2 + y**2


# ----------------------------
# L1 solver (polynomial approach)
# ----------------------------
def L1_point(q, tol=1e-12, maxiter=2000):
    """
    Returns [x_L1, 0] where x_L1 is the reduced x location of the inner Lagrange point L1
    with star1 at x=0 and star2 at x=1, given q = M2/M1.

    The method solves the 5th-degree polynomial the user gave using Newton iterations with
    a couple of starting guesses for robustness.
    """
    # coefficients consistent with user's polynomial: x^5 + a x^4 + b x^3 + c x^2 + d x + e = 0
    a = - (2.0 + 3.0*q) / (1.0 + q)
    b = (1.0 + 3.0*q) / (1.0 + q)
    c = - 1.0 / (1.0 + q)
    d = 2.0 / (1.0 + q)
    e = - 1.0 / (1.0 + q)

    def f(x): return x**5 + a*x**4 + b*x**3 + c*x**2 + d*x + e
    def Df(x): return 5.0*x**4 + 4.0*a*x**3 + 3.0*b*x**2 + 2.0*c*x + d

    # try multiple sensible starting points depending on q (L1 lies between the stars, 0 < x < 1)
    starts = [0.5, 0.3, 0.7, 0.9, 0.1]
    for x0 in starts:
        x = x0
        prev = None
        for i in range(maxiter):
            fx = f(x)
            dfx = Df(x)
            if dfx == 0:
                break
            x_new = x - fx/dfx
            # keep x within (0,1)
            if x_new <= 0 or x_new >= 1:
                break
            if prev is not None and abs(x_new - x) < tol:
                return [x_new, 0.0]
            prev = x
            x = x_new
    # fallback: use simple bracketing + bisection on f(x) in (0,1)
    xa, xb = 1e-8, 1.0 - 1e-8
    fa, fb = f(xa), f(xb)
    if fa*fb < 0:
        # bisection
        for i in range(2000):
            xm = 0.5*(xa+xb)
            fm = f(xm)
            if abs(fm) < tol or (xb-xa)/2 < tol:
                return [xm, 0.0]
            if fa*fm <= 0:
                xb, fb = xm, fm
            else:
                xa, fa = xm, fm
        return [0.5*(xa+xb), 0.0]
    # if all fails, raise
    raise RuntimeError(f"Could not converge to L1 for q={q:.4g}. Try checking q value.")


# ----------------------------
# mass-radius relations + Q
# ----------------------------
def Q(M1, M2):
    """q = M2 / M1"""
    return M2 / M1

def R_WD(m):
    """
    Simple WD mass-radius relation in solar radii.
    R_WD(m) = 0.013 * m^{-1/3} (user provided).
    Usually valid as a simple approximation for CO WDs ~0.3-1.3 Msun.
    """
    return 0.013 * m**(-1.0/3.0)

def R_MS(m):
    """
    Approximate zero-age/main-sequence mass-radius (in Rsun).
    - For m < 1.66: R = 1.06 m^0.945
    - Else: R = 1.33 m^0.555
    (user-provided piecewise)
    """
    if np.isscalar(m):
        if m < 1.66:
            return 1.06 * m**0.945
        else:
            return 1.33 * m**0.555
    else:
        # vectorized
        m = np.asarray(m)
        out = np.empty_like(m, dtype=float)
        mask = m < 1.66
        out[mask] = 1.06 * m[mask]**0.945
        out[~mask] = 1.33 * m[~mask]**0.555
        return out

def r(R, a):
    """Normalized radius R/a"""
    return R / a


# ----------------------------
# Lobe geometry utilities
# ----------------------------
def x1_x2_from_q(q):
    """
    Given q = M2/M1 returns (x1, x2) where:
     - x1 is the distance from star1 (x=0) to L1,
     - x2 = 1 - x1 is the distance from star2 (x=1) to L1.

    These are dimensionless fractions of the separation a.
    """
    L1x, _ = L1_point(q)
    return L1x, 1.0 - L1x


def eggleton_RL_over_a(q_for_star):
    """
    Eggleton (1983) Roche lobe radius approximation:
    R_L / a = 0.49 q^{2/3} / (0.6 q^{2/3} + ln(1 + q^{1/3})),
    where q_for_star = M_star / M_companion.

    Useful as a fast analytic alternative (gives a spherical-equivalent Roche radius).
    """
    q = q_for_star
    q23 = q**(2.0/3.0)
    return 0.49 * q23 / (0.6 * q23 + np.log(1.0 + q**(1.0/3.0)))

def critical_separations_for_mwd(mwd, mms_array,
                                 donor_is='ms',  # 'ms' means main-sequence star will be checked for overflow
                                 use_egg=False):
    """
    For a fixed white dwarf mass `mwd` and an array of main-sequence masses `mms_array`,
    compute the critical separations at which the MS star fills its Roche lobe.

    Returns:
      mms_array (np.array), a_crit_array (np.array, in Rsun), x_lobe_array (np.array)
    Notes:
      - If the MS star is the heavier object, the code will still handle the identity switch
        because L1 geometry depends on q = M2/M1 and we compute x1,x2 accordingly.
      - use_egg: if True, use Eggleton approximation for Roche lobe radius (spherical-equivalent).
    """
    mms = np.asarray(mms_array, dtype=float)
    a_crit_list = np.zeros_like(mms)
    x_lobe_list = np.zeros_like(mms)

    for i, mms_i in enumerate(mms):
        # masses: we need to decide which star is star1 (origin) and which is star2 (x=1).
        # We'll follow user's earlier convention: star1 is the heavier one and placed at origin.
        if mwd >= mms_i:
            M1, M2 = mwd, mms_i   # WD is star1 at origin
            donor_star = '2'      # MS is star2 (at x=1)
        else:
            M1, M2 = mms_i, mwd   # MS is star1 at origin
            donor_star = '1'      # MS is star1

        if use_egg:
            # use eggleton RL radius: q_star = M_donor / M_companion
            if donor_star == '1':
                q_star = M1 / M2
            else:
                q_star = M2 / M1
            RL_over_a = eggleton_RL_over_a(q_star)
            Rdonor = R_MS(mms_i)
            a_crit = Rdonor / RL_over_a
            x_lobe = RL_over_a
        else:
            # use L1 geometry x1,x2
            q = Q(M1, M2)  # M2/M1 as required by L1 solver
            x1, x2 = x1_x2_from_q(q)
            if donor_star == '1':
                x_lobe = x1
            else:
                x_lobe = x2
            Rdonor = R_MS(mms_i)
            a_crit = Rdonor / x_lobe

        a_crit_list[i] = a_crit
        x_lobe_list[i] = x_lobe

    return mms, a_crit_list, x_lobe_list


# ---------------------------- Visualisation utilities ----------------------------
def plot_critical_separation(mwd_array, mms_array_list, a_array_list):
    
    linestyles = ['-', '--', ':', '-.']
    fig, ax = plt.subplots()

    for i, mwd in enumerate(mwd_array):
        mms = mms_array_list[i]
        a   = a_array_list[i]
        
        ax.plot(
            mms,
            a,
            color='black',
            linestyle=linestyles[i % len(linestyles)],
            label=fr"$M_{{\rm WD}} = {mwd:.2f}\,M_\odot$"
        )
    
    ax.set_xlabel(r"$M_{\mathrm{MS}}\ (M_\odot)$")
    ax.set_ylabel(r"$a_{\mathrm{crit}}\ (R_\odot)$")
    ax.legend(
    loc="upper left",
    fontsize=12,         
    handlelength=1.2
    )
    ax.grid(False)
    fig.tight_layout()
    return fig


def plot_critical_separation_single(mwd, mms_array, a_array):
    import matplotlib.pyplot as plt

    fig, ax = plt.subplots()
    
    ax.plot(
        mms_array,
        a_array,
        color='black',
        linestyle='-',
        label=fr"$M_{{\rm WD}} = {mwd:.2f}\,M_\odot$"
    )
    
    ax.set_xlabel(r"$M_{\mathrm{MS}}\ (M_\odot)$")
    ax.set_ylabel(r"$a_{\mathrm{crit}}\ (R_\odot)$")
    ax.legend(
    loc="upper left",
    fontsize=12,         
    handlelength=1.2
    )
    ax.grid(False)
    fig.tight_layout()
    return fig