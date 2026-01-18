"""
Contains all necessary utility functions to solve systems of 4 ODEs. 
Also contains some other utility and plotting function related to mechanics problems.
"""
import os
import sys
import pickle
import time
import numpy as np
import scipy.signal as signal
import matplotlib as mpl
import matplotlib.pyplot as plt
from scipy.interpolate import PchipInterpolator
# from scipy.signal import savgol_filter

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

mpl.rcParams.update(rcparams)

# ----------------------------------------------------------------------------
# Define some constants.
# ----------------------------------------------------------------------------

# Defining c in R_sun * days^{-1}.

c = 3 * 1e8 * (1.43678e-9) * (1.1574e-5)**(-1)

# Defining G in Rsun^3 * Msun^(-1) * days^(-2).

G = 6.67e-11 * (1.43678e-9)**3 * (5e-31)**(-1) * (1.1574e-5)**(-2)

# Defining k_B in Rsun^2 * Msun * days^(-2) * K^(-1)

k_B = 1.380649 * 10**(-23) * (1.43678e-9)**(2) * (5e-31) * (1.1574e-5)**(-2)

# Defining the proton mass in Msun.

m_p = 1.67262192 * (10**(-27)) * (5e-31)

# Defining the radius of H+ in Rsun.

rHp = 10 * 10**(-12) * 1.4367816091954e-9

# ----------------------------------------------------------------------------
# Define some solvers.
# ----------------------------------------------------------------------------

# (Deprecated - Hard coding leads to faster results.)
# def Dormand_Prince_system_4(R1, R2, f1, f2, f3, f4, h1, h2, x0, xf, y1i, y2i, y3i, y4i, sensitivity1, sensitivity2, GB=False):
    
#     a = np.array([0, 1/5, 3/10, 4/5, 8/9, 1, 1], dtype=np.float64)
#     c = np.array([35/384, 0, 500/1113, 125/192, -2187/6784, 11/84, 0], dtype=np.float64)
#     b = np.array([[0, 0, 0, 0, 0, 0, 0],
#                   [1/5, 0, 0, 0, 0, 0, 0],
#                   [3/40, 9/40, 0, 0, 0, 0, 0],
#                   [44/45, -56/15, 32/9, 0, 0, 0, 0],
#                   [19372/6561, -25360/2187, 64448/6561, -212/729, 0, 0, 0],
#                   [9017/3168, -355/33, 46732/5247, 49/176, -5103/18656, 0, 0],
#                   [35/384, 0, 500/1113, 125/192, -2187/6784, 11/84, 0]], dtype=np.float64)

#     x = np.array([x0], dtype=np.float64)
#     y = np.array([[y1i, y2i, y3i, y4i]], dtype=np.float64)

#     for i in range(1, int((xf - x0) / h1) + 1):
#         h = h1 if y[-1, 0] > sensitivity1 else h2 if sensitivity2 <= y[-1, 0] < sensitivity1 else 1e-5

#         k = np.zeros((7, 4), dtype=np.float64)
#         t = x[-1]
#         k[0] = h * np.array([f1(t, *y[-1]), f2(t, *y[-1]), f3(t, *y[-1]), f4(t, *y[-1])], dtype=np.float64)

#         for j in range(1, 7):
#             t = x[-1] + a[j] * h
#             inner_sum = np.zeros(4, dtype=np.float64)
#             for m in range(j):
#                 inner_sum += b[j, m] * k[m]
#             k[j] = h * np.array([f1(t, *(y[-1] + inner_sum)),
#                                  f2(t, *(y[-1] + inner_sum)),
#                                  f3(t, *(y[-1] + inner_sum)),
#                                  f4(t, *(y[-1] + inner_sum))], dtype=np.float64)

#         y_next = y[-1] + np.dot(c, k)
#         if GB and y_next[0] <= (R1 + R2):
#             break
#         elif not GB and y_next[0] <= R2:
#             break

#         x = np.append(x, x[-1] + h)
#         y = np.append(y, [y_next], axis=0)

#     return x, y[:, 0], y[:, 1], y[:, 2], y[:, 3]

def Dormand_Prince_system_4(R1, R2, f1, f2, f3, f4, h1, h2, x0, xf, y1i, y2i, y3i, y4i, sensitivity1, sensitivity2, h3=1e-6, GB=False):
    
    """
    Performs the Dormand - Prince method for a system of 4 ODEs.
    Returns the lists x, y1, y2, y3, y4.
    """

    start_time = time.time()
    
    y1 = np.array([y1i]) ; y2 = np.array([y2i]) ; y3 = np.array([y3i]) ; y4 = np.array([y4i])
    x = np.array([x0])

    while x[-1] < xf:
        h = h1 if y1[-1] > sensitivity1 else h2 if sensitivity2 <= y1[-1] < sensitivity1 else h3
            
        k1 = h * f1(x[-1], y1[-1], y2[-1], y3[-1], y4[-1])
        l1 = h * f2(x[-1], y1[-1], y2[-1], y3[-1], y4[-1])
        m1 = h * f3(x[-1], y1[-1], y2[-1], y3[-1], y4[-1])
        n1 = h * f4(x[-1], y1[-1], y2[-1], y3[-1], y4[-1])

        k2 = h * f1(x[-1] + 1/5 * h, y1[-1] + 1/5 * k1, y2[-1] + 1/5 * l1, y3[-1] + 1/5 * m1, y4[-1] + 1/5 * n1)
        l2 = h * f2(x[-1] + 1/5 * h, y1[-1] + 1/5 * k1, y2[-1] + 1/5 * l1, y3[-1] + 1/5 * m1, y4[-1] + 1/5 * n1)
        m2 = h * f3(x[-1] + 1/5 * h, y1[-1] + 1/5 * k1, y2[-1] + 1/5 * l1, y3[-1] + 1/5 * m1, y4[-1] + 1/5 * n1)
        n2 = h * f4(x[-1] + 1/5 * h, y1[-1] + 1/5 * k1, y2[-1] + 1/5 * l1, y3[-1] + 1/5 * m1, y4[-1] + 1/5 * n1)

        k3 = h * f1(x[-1] + 3/10 * h, y1[-1] + 3/40 * k1 + 9/40 * k2, y2[-1] + 3/40 * l1 + 9/40 * l2, y3[-1] + 3/40 * m1 + 9/40 * m2, y4[-1] + 3/40 * n1 + 9/40 * n2)
        l3 = h * f2(x[-1] + 3/10 * h, y1[-1] + 3/40 * k1 + 9/40 * k2, y2[-1] + 3/40 * l1 + 9/40 * l2, y3[-1] + 3/40 * m1 + 9/40 * m2, y4[-1] + 3/40 * n1 + 9/40 * n2)
        m3 = h * f3(x[-1] + 3/10 * h, y1[-1] + 3/40 * k1 + 9/40 * k2, y2[-1] + 3/40 * l1 + 9/40 * l2, y3[-1] + 3/40 * m1 + 9/40 * m2, y4[-1] + 3/40 * n1 + 9/40 * n2)
        n3 = h * f4(x[-1] + 3/10 * h, y1[-1] + 3/40 * k1 + 9/40 * k2, y2[-1] + 3/40 * l1 + 9/40 * l2, y3[-1] + 3/40 * m1 + 9/40 * m2, y4[-1] + 3/40 * n1 + 9/40 * n2)

        k4 = h * f1(x[-1] + 4/5 * h, y1[-1] + 44/45 * k1 - 56/15 * k2 + 32/9 * k3, y2[-1] + 44/45 * l1 - 56/15 * l2 + 32/9 * l3,\
        y3[-1] + 44/45 * m1 - 56/15 * m2 + 32/9 * m3, y4[-1] + 44/45 * n1 - 56/15 * n2 + 32/9 * n3)
        l4 = h * f2(x[-1] + 4/5 * h, y1[-1] + 44/45 * k1 - 56/15 * k2 + 32/9 * k3, y2[-1] + 44/45 * l1 - 56/15 * l2 + 32/9 * l3,\
        y3[-1] + 44/45 * m1 - 56/15 * m2 + 32/9 * m3, y4[-1] + 44/45 * n1 - 56/15 * n2 + 32/9 * n3)
        m4 = h * f3(x[-1] + 4/5 * h, y1[-1] + 44/45 * k1 - 56/15 * k2 + 32/9 * k3, y2[-1] + 44/45 * l1 - 56/15 * l2 + 32/9 * l3,\
        y3[-1] + 44/45 * m1 - 56/15 * m2 + 32/9 * m3, y4[-1] + 44/45 * n1 - 56/15 * n2 + 32/9 * n3)
        n4 = h * f4(x[-1] + 4/5 * h, y1[-1] + 44/45 * k1 - 56/15 * k2 + 32/9 * k3, y2[-1] + 44/45 * l1 - 56/15 * l2 + 32/9 * l3,\
        y3[-1] + 44/45 * m1 - 56/15 * m2 + 32/9 * m3, y4[-1] + 44/45 * n1 - 56/15 * n2 + 32/9 * n3)

        k5 = h * f1(x[-1] + 8/9 * h, y1[-1] + 19372/6561 * k1 - 25360/2187 * k2 + 64448/6561 * k3 - 212/729 * k4,\
        y2[-1] + 19372/6561 * l1 - 25360/2187 * l2 + 64448/6561 * l3 - 212/729 * l4, y3[-1] + 19372/6561 * m1 - 25360/2187 * m2 + 64448/6561 * m3 - 212/729 * m4,\
        y4[-1] + 19372/6561 * n1 - 25360/2187 * n2 + 64448/6561 * n3 - 212/729 * n4)
        l5 = h * f2(x[-1] + 8/9 * h, y1[-1] + 19372/6561 * k1 - 25360/2187 * k2 + 64448/6561 * k3 - 212/729 * k4,\
        y2[-1] + 19372/6561 * l1 - 25360/2187 * l2 + 64448/6561 * l3 - 212/729 * l4, y3[-1] + 19372/6561 * m1 - 25360/2187 * m2 + 64448/6561 * m3 - 212/729 * m4,\
        y4[-1] + 19372/6561 * n1 - 25360/2187 * n2 + 64448/6561 * n3 - 212/729 * n4)
        m5 = h * f3(x[-1] + 8/9 * h, y1[-1] + 19372/6561 * k1 - 25360/2187 * k2 + 64448/6561 * k3 - 212/729 * k4,\
        y2[-1] + 19372/6561 * l1 - 25360/2187 * l2 + 64448/6561 * l3 - 212/729 * l4, y3[-1] + 19372/6561 * m1 - 25360/2187 * m2 + 64448/6561 * m3 - 212/729 * m4,\
        y4[-1] + 19372/6561 * n1 - 25360/2187 * n2 + 64448/6561 * n3 - 212/729 * n4)
        n5 = h * f4(x[-1] + 8/9 * h, y1[-1] + 19372/6561 * k1 - 25360/2187 * k2 + 64448/6561 * k3 - 212/729 * k4,\
        y2[-1] + 19372/6561 * l1 - 25360/2187 * l2 + 64448/6561 * l3 - 212/729 * l4, y3[-1] + 19372/6561 * m1 - 25360/2187 * m2 + 64448/6561 * m3 - 212/729 * m4,\
        y4[-1] + 19372/6561 * n1 - 25360/2187 * n2 + 64448/6561 * n3 - 212/729 * n4)

        k6 = h * f1(x[-1] + 1 * h, y1[-1] + 9017/3168 * k1 - 355/33 * k2 + 46732/5247 * k3 + 49/176 * k4 - 5103/18656 * k5,\
        y2[-1] + 9017/3168 * l1 - 355/33 * l2 + 46732/5247 * l3 + 49/176 * l4 - 5103/18656 * l5, y3[-1] + 9017/3168 * m1 - 355/33 * m2 + 46732/5247 * m3 + 49/176 * m4 - 5103/18656 * m5,\
        y4[-1] + 9017/3168 * n1 - 355/33 * n2 + 46732/5247 * n3 + 49/176 * n4 - 5103/18656 * n5)
        l6 = h * f2(x[-1] + 1 * h, y1[-1] + 9017/3168 * k1 - 355/33 * k2 + 46732/5247 * k3 + 49/176 * k4 - 5103/18656 * k5,\
        y2[-1] + 9017/3168 * l1 - 355/33 * l2 + 46732/5247 * l3 + 49/176 * l4 - 5103/18656 * l5, y3[-1] + 9017/3168 * m1 - 355/33 * m2 + 46732/5247 * m3 + 49/176 * m4 - 5103/18656 * m5,\
        y4[-1] + 9017/3168 * n1 - 355/33 * n2 + 46732/5247 * n3 + 49/176 * n4 - 5103/18656 * n5)
        m6 = h * f3(x[-1] + 1 * h, y1[-1] + 9017/3168 * k1 - 355/33 * k2 + 46732/5247 * k3 + 49/176 * k4 - 5103/18656 * k5,\
        y2[-1] + 9017/3168 * l1 - 355/33 * l2 + 46732/5247 * l3 + 49/176 * l4 - 5103/18656 * l5, y3[-1] + 9017/3168 * m1 - 355/33 * m2 + 46732/5247 * m3 + 49/176 * m4 - 5103/18656 * m5,\
        y4[-1] + 9017/3168 * n1 - 355/33 * n2 + 46732/5247 * n3 + 49/176 * n4 - 5103/18656 * n5)
        n6 = h * f4(x[-1] + 1 * h, y1[-1] + 9017/3168 * k1 - 355/33 * k2 + 46732/5247 * k3 + 49/176 * k4 - 5103/18656 * k5,\
        y2[-1] + 9017/3168 * l1 - 355/33 * l2 + 46732/5247 * l3 + 49/176 * l4 - 5103/18656 * l5, y3[-1] + 9017/3168 * m1 - 355/33 * m2 + 46732/5247 * m3 + 49/176 * m4 - 5103/18656 * m5,\
        y4[-1] + 9017/3168 * n1 - 355/33 * n2 + 46732/5247 * n3 + 49/176 * n4 - 5103/18656 * n5)

        temp1 = y1[-1] + 35/384 * k1 + 0 * k2 + 500/1113 * k3 + 125/192 * k4 + -2187/6784 * k5 + 11/84 * k6
        temp2 = y2[-1] + 35/384 * l1 + 0 * l2 + 500/1113 * l3 + 125/192 * l4 + -2187/6784 * l5 + 11/84 * l6
        temp3 = y3[-1] + 35/384 * m1 + 0 * m2 + 500/1113 * m3 + 125/192 * m4 + -2187/6784 * m5 + 11/84 * m6
        temp4 = y4[-1] + 35/384 * n1 + 0 * n2 + 500/1113 * n3 + 125/192 * n4 + -2187/6784 * n5 + 11/84 * n6

        if GB == True:
            if temp1 <= (R1 + R2):
                break
        else:
            if temp1 <= R2:
                break
        
        x = np.append(x, x[-1] + h)
        y1 = np.append(y1, temp1)
        y2 = np.append(y2, temp2)
        y3 = np.append(y3, temp3)
        y4 = np.append(y4, temp4)

    # End timing
    end_time = time.time()
    
    # Print elapsed time
    print(f"DP Integration lasted {end_time - start_time:.4f} seconds")

    return x, y1, y2, y3, y4

def RKF_system_4(R1, R2, f1, f2, f3, f4, h1, h2, x0, xf, y1i, y2i, y3i, y4i, sensitivity1, sensitivity2, h3=1e-6, GB=False):
    
    """
    Performs the Runge - Kutta - Fehlberg method for a system of 4 ODEs.
    Returns the lists x, y1, y2, y3, y4.
    """

    start_time = time.time()
    
    y1 = np.array([y1i]) ; y2 = np.array([y2i]) ; y3 = np.array([y3i]) ; y4 = np.array([y4i])
    x = np.array([x0])
    
    while x[-1] < xf:
        h = h1 if y1[-1] > sensitivity1 else h2 if sensitivity2 <= y1[-1] < sensitivity1 else h3
            
        k1 = h*f1(x[-1], y1[-1], y2[-1], y3[-1], y4[-1])
        l1 = h*f2(x[-1], y1[-1], y2[-1], y3[-1], y4[-1])
        m1 = h*f3(x[-1], y1[-1], y2[-1], y3[-1], y4[-1])
        n1 = h*f4(x[-1], y1[-1], y2[-1], y3[-1], y4[-1])
        
        k2 = h*f1(x[-1]+(1/4)*h, y1[-1]+(1/4)*k1, y2[-1]+(1/4)*l1, y3[-1]+(1/4)*m1, y4[-1]+(1/4)*n1)
        l2 = h*f2(x[-1]+(1/4)*h, y1[-1]+(1/4)*k1, y2[-1]+(1/4)*l1, y3[-1]+(1/4)*m1, y4[-1]+(1/4)*n1)
        m2 = h*f3(x[-1]+(1/4)*h, y1[-1]+(1/4)*k1, y2[-1]+(1/4)*l1, y3[-1]+(1/4)*m1, y4[-1]+(1/4)*n1)
        n2 = h*f4(x[-1]+(1/4)*h, y1[-1]+(1/4)*k1, y2[-1]+(1/4)*l1, y3[-1]+(1/4)*m1, y4[-1]+(1/4)*n1)
        
        k3 = h*f1(x[-1]+(3/8)*h, y1[-1]+(3/32)*k1+(9/32)*k2, y2[-1]+(3/32)*l1+(9/32)*l2,\
        y3[-1]+(3/32)*m1+(9/32)*m2, y4[-1]+(3/32)*n1+(9/32)*n2)
        l3 = h*f2(x[-1]+(3/8)*h, y1[-1]+(3/32)*k1+(9/32)*k2, y2[-1]+(3/32)*l1+(9/32)*l2,\
        y3[-1]+(3/32)*m1+(9/32)*m2, y4[-1]+(3/32)*n1+(9/32)*n2)
        m3 = h*f3(x[-1]+(3/8)*h, y1[-1]+(3/32)*k1+(9/32)*k2, y2[-1]+(3/32)*l1+(9/32)*l2,\
        y3[-1]+(3/32)*m1+(9/32)*m2, y4[-1]+(3/32)*n1+(9/32)*n2)
        n3 = h*f4(x[-1]+(3/8)*h, y1[-1]+(3/32)*k1+(9/32)*k2, y2[-1]+(3/32)*l1+(9/32)*l2,\
        y3[-1]+(3/32)*m1+(9/32)*m2, y4[-1]+(3/32)*n1+(9/32)*n2)
        
        k4 = h*f1(x[-1]+(12/13)*h, y1[-1]+(1932/2197)*k1-(7200/2197)*k2+(7296/2197)*k3, \
        y2[-1]+(1932/2197)*l1-(7200/2197)*l2+(7296/2197)*l3, y3[-1]+(1932/2197)*m1-(7200/2197)*m2+(7296/2197)*m3, \
        y4[-1]+(1932/2197)*n1-(7200/2197)*n2+(7296/2197)*n3)
        l4 = h*f2(x[-1]+(12/13)*h, y1[-1]+(1932/2197)*k1-(7200/2197)*k2+(7296/2197)*k3, \
        y2[-1]+(1932/2197)*l1-(7200/2197)*l2+(7296/2197)*l3, y3[-1]+(1932/2197)*m1-(7200/2197)*m2+(7296/2197)*m3, \
        y4[-1]+(1932/2197)*n1-(7200/2197)*n2+(7296/2197)*n3)
        m4 = h*f3(x[-1]+(12/13)*h, y1[-1]+(1932/2197)*k1-(7200/2197)*k2+(7296/2197)*k3, \
        y2[-1]+(1932/2197)*l1-(7200/2197)*l2+(7296/2197)*l3, y3[-1]+(1932/2197)*m1-(7200/2197)*m2+(7296/2197)*m3, \
        y4[-1]+(1932/2197)*n1-(7200/2197)*n2+(7296/2197)*n3)
        n4 = h*f4(x[-1]+(12/13)*h, y1[-1]+(1932/2197)*k1-(7200/2197)*k2+(7296/2197)*k3, \
        y2[-1]+(1932/2197)*l1-(7200/2197)*l2+(7296/2197)*l3, y3[-1]+(1932/2197)*m1-(7200/2197)*m2+(7296/2197)*m3, \
        y4[-1]+(1932/2197)*n1-(7200/2197)*n2+(7296/2197)*n3)
        
        k5 = h*f1(x[-1]+h, y1[-1]+(439/216)*k1-8*k2+(3680/513)*k3-(845/4104)*k4, \
        y2[-1]+(439/216)*l1-8*l2+(3680/513)*l3-(845/4104)*l4, y3[-1]+(439/216)*m1-8*m2+(3680/513)*m3-(845/4104)*m4, \
        y4[-1]+(439/216)*n1-8*n2+(3680/513)*n3-(845/4104)*n4)
        l5 = h*f2(x[-1]+h, y1[-1]+(439/216)*k1-8*k2+(3680/513)*k3-(845/4104)*k4, \
        y2[-1]+(439/216)*l1-8*l2+(3680/513)*l3-(845/4104)*l4, y3[-1]+(439/216)*m1-8*m2+(3680/513)*m3-(845/4104)*m4, \
        y4[-1]+(439/216)*n1-8*n2+(3680/513)*n3-(845/4104)*n4)
        m5 = h*f3(x[-1]+h, y1[-1]+(439/216)*k1-8*k2+(3680/513)*k3-(845/4104)*k4, \
        y2[-1]+(439/216)*l1-8*l2+(3680/513)*l3-(845/4104)*l4, y3[-1]+(439/216)*m1-8*m2+(3680/513)*m3-(845/4104)*m4, \
        y4[-1]+(439/216)*n1-8*n2+(3680/513)*n3-(845/4104)*n4)
        n5 = h*f4(x[-1]+h, y1[-1]+(439/216)*k1-8*k2+(3680/513)*k3-(845/4104)*k4, \
        y2[-1]+(439/216)*l1-8*l2+(3680/513)*l3-(845/4104)*l4, y3[-1]+(439/216)*m1-8*m2+(3680/513)*m3-(845/4104)*m4, \
        y4[-1]+(439/216)*n1-8*n2+(3680/513)*n3-(845/4104)*n4)
        
        k6 = h*f1(x[-1]+(1/2)*h, y1[-1]-(8/27)*k1+2*k2-(3544/2565)*k3+(1859/4104)*k4-(11/40)*k5, \
        y2[-1]-(8/27)*l1+2*l2-(3544/2565)*l3+(1859/4104)*l4-(11/40)*l5,\
        y3[-1]-(8/27)*m1+2*m2-(3544/2565)*m3+(1859/4104)*m4-(11/40)*m5,\
        y4[-1]-(8/27)*n1+2*n2-(3544/2565)*n3+(1859/4104)*n4-(11/40)*n5)
        l6 = h*f2(x[-1]+(1/2)*h, y1[-1]-(8/27)*k1+2*k2-(3544/2565)*k3+(1859/4104)*k4-(11/40)*k5, \
        y2[-1]-(8/27)*l1+2*l2-(3544/2565)*l3+(1859/4104)*l4-(11/40)*l5,\
        y3[-1]-(8/27)*m1+2*m2-(3544/2565)*m3+(1859/4104)*m4-(11/40)*m5,\
        y4[-1]-(8/27)*n1+2*n2-(3544/2565)*n3+(1859/4104)*n4-(11/40)*n5)
        m6 = h*f3(x[-1]+(1/2)*h, y1[-1]-(8/27)*k1+2*k2-(3544/2565)*k3+(1859/4104)*k4-(11/40)*k5, \
        y2[-1]-(8/27)*l1+2*l2-(3544/2565)*l3+(1859/4104)*l4-(11/40)*l5,\
        y3[-1]-(8/27)*m1+2*m2-(3544/2565)*m3+(1859/4104)*m4-(11/40)*m5,\
        y4[-1]-(8/27)*n1+2*n2-(3544/2565)*n3+(1859/4104)*n4-(11/40)*n5)
        n6 = h*f4(x[-1]+(1/2)*h, y1[-1]-(8/27)*k1+2*k2-(3544/2565)*k3+(1859/4104)*k4-(11/40)*k5, \
        y2[-1]-(8/27)*l1+2*l2-(3544/2565)*l3+(1859/4104)*l4-(11/40)*l5,\
        y3[-1]-(8/27)*m1+2*m2-(3544/2565)*m3+(1859/4104)*m4-(11/40)*m5,\
        y4[-1]-(8/27)*n1+2*n2-(3544/2565)*n3+(1859/4104)*n4-(11/40)*n5)
        
        temp1 = y1[-1] + ((16/135)*k1 + (6656/12825)*k3 + (28561/56430)*k4 - (9/50)*k5 + (2/55)*k6)
        temp2 = y2[-1] + ((16/135)*l1 + (6656/12825)*l3 + (28561/56430)*l4 - (9/50)*l5 + (2/55)*l6)
        temp3 = y3[-1] + ((16/135)*m1 + (6656/12825)*m3 + (28561/56430)*m4 - (9/50)*m5 + (2/55)*m6)
        temp4 = y4[-1] + ((16/135)*n1 + (6656/12825)*n3 + (28561/56430)*n4 - (9/50)*n5 + (2/55)*n6)
        
        if GB == True:
            if temp1 <= (R1 + R2):
                break
        else:
            if temp1 <= R2:
                break
            
        x = np.append(x, x[-1] + h)
        y1 = np.append(y1, temp1)
        y2 = np.append(y2, temp2)
        y3 = np.append(y3, temp3)
        y4 = np.append(y4, temp4)

    # End timing
    end_time = time.time()
    
    # Print elapsed time
    print(f"RKF Integration lasted {end_time - start_time:.4f} seconds")
        
    return x, y1, y2, y3, y4

def Euler_Heun_system_4(R1, R2, f1, f2, f3, f4, h, x0, xf, y1i, y2i, y3i, y4i, GB=False):
    
    """
    Performs the Euler - Heun method for a system of 4 ODEs.
    Returns the lists x, y1, y2, y3, y4.
    """
    
    y1 = [y1i] ; y2 = [y2i] ; y3 = [y3i] ; y4 = [y4i]
    n = int((xf-x0)/(2*h)) 
    x = [x0]
    
    for i in range(n-1):
        bar_y_1 = y1[i] + h*f1(x[i], y1[i], y2[i], y3[i], y4[i])
        bar_y_2 = y2[i] + h*f2(x[i], y1[i], y2[i], y3[i], y4[i])
        bar_y_3 = y3[i] + h*f3(x[i], y1[i], y2[i], y3[i], y4[i])
        bar_y_4 = y4[i] + h*f4(x[i], y1[i], y2[i], y3[i], y4[i])
        
        temp1 = bar_y_1 + h*f1(x[i], bar_y_1, bar_y_2, bar_y_3, bar_y_4) 
        temp2 = bar_y_2 + h*f2(x[i], bar_y_1, bar_y_2, bar_y_3, bar_y_4) 
        temp3 = bar_y_3 + h*f3(x[i], bar_y_1, bar_y_2, bar_y_3, bar_y_4) 
        temp4 = bar_y_4 + h*f4(x[i], bar_y_1, bar_y_2, bar_y_3, bar_y_4) 
        
        if GB == True:
            if temp1 <= (R1 + R2):
                break
        else:
            if temp1 <= R2:
                break
        
        x.append(x[i] + 2*h)
        y1.append(temp1)
        y2.append(temp2)
        y3.append(temp3)
        y4.append(temp4)
        
    
    x_max = x[-1]
    x = np.linspace(x0, x_max, len(y1))
    
    return x, y1, y2, y3, y4 # The Euler - Heun method is a correction method and, thus, skips a time-step with every calculation.
                             # This means that every resulting new step actually corresponds to: t[-1] + 2*h.

# ----------------------------------------------------------------------------
# Define some utility functions.
# ----------------------------------------------------------------------------   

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

# ----------------------------------------------------------------------------
# Define some plotting functions.
# ----------------------------------------------------------------------------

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

def downsample(x, factor=3):
    """Downsample the data by taking every `factor`-th point."""
    return x[::factor]

# ----------------------------------------------------------------------------
# Saving and retrieving python lists.
# ----------------------------------------------------------------------------

def save_data_to_file(data_dict, folder_name, file_name):
    
    """
    Save data dictionary to a pickle file in the specified folder.

    Args:
        data_dict (dict): Dictionary containing the data to be saved.
        folder_name (str): Name of the folder to save the data file.
        file_name (str): Name of the file to be saved.
    """
    
    # Create a directory if it doesn't exist
    if not os.path.exists(folder_name):
        os.makedirs(folder_name)

    # Define the file path
    file_path = os.path.join(folder_name, file_name)

    # Write the data to the file
    with open(file_path, "wb") as f:
        pickle.dump(data_dict, f)

    print(f"Data saved to {file_path} successfully.")

def load_data_from_file(folder_name, file_name):
    """
    Load data from a pickle file and return the lists as NumPy arrays.

    Args:
        folder_name (str): Name of the folder containing the data file.
        file_name (str): Name of the file to be loaded.

    Returns:
        tuple: A tuple containing t, r, phi, vr, and vphi as NumPy arrays.
    """
    
    # Define the file path
    file_path = os.path.join(folder_name, file_name)

    # Read the data from the file
    with open(file_path, "rb") as f:
        data_dict = pickle.load(f)

    # Convert dictionary items to a list of tuples
    items = list(data_dict.items())

    # Retrieve the elements using indexing
    t = np.array(items[0][1])
    r = np.array(items[1][1])
    phi = np.array(items[2][1])
    vr = np.array(items[3][1])
    vphi = np.array(items[4][1])

    return t, r, phi, vr, vphi

def save_strains(f_values, hc_values, block_index, folder_name='strains', file_name=None):
    # Prepare the data to save
    data_to_save = {
        'frequencies': f_values,
        'characteristic_strains': hc_values
    }
    
    # Create the folder if it doesn't exist
    os.makedirs(folder_name, exist_ok=True)
    
    # Define the filename
    if file_name is None:
        file_name = f"{block_index:02d}.pkl"  # Format block_index as two digits

    # Save the data to a .pkl file
    file_path = os.path.join(folder_name, file_name)
    with open(file_path, 'wb') as f:
        pickle.dump(data_to_save, f)
    
    print(f"Saved data for block {block_index} to {file_path}")

def load_strains(folder_name, file_name):
    # Construct the full path to the .pkl file
    file_path = f"{folder_name}/{file_name}"
    
    # Load the data from the .pkl file
    with open(file_path, 'rb') as f:
        data = pickle.load(f)
    
    # Unpack the frequencies and characteristic strains
    f_values = data['frequencies']
    hc_values = data['characteristic_strains']
    
    return f_values, hc_values

# ----------------------------------------------------------------------------
# Saving figures in .png and .pdf formats.
# ----------------------------------------------------------------------------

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

class FigureSaverSensitivity:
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
        
# ----------------------------------------------------------------------------
# Saving the output of the terminal.
# ----------------------------------------------------------------------------

def save_terminal_output_to_file(folder_path, file_name='output.txt'):
    """
    Save the output of the current script's execution in the terminal to a file.

    Parameters:
    folder_path (str): The path to the folder where the output file will be saved.
    file_name (str): The name of the output file. Defaults to 'output.txt'.
    """
    if not os.path.exists(folder_path):
        os.makedirs(folder_path)

    file_path = os.path.join(folder_path, file_name)

    # Redirect output to a file
    stdout_origin = sys.stdout
    sys.stdout = open(file_path, 'w')

    # Execute the script
    exec(open(os.path.basename(__file__)).read())

    # Restore original stdout
    sys.stdout.close()
    sys.stdout = stdout_origin