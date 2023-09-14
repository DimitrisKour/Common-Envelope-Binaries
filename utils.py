"""
Contains all necessary utility functions to solve systems of 4 ODEs. 
Also contains some other utility and plotting function related to mechanics problems.
"""
import numpy as np
import scipy.signal as signal
import matplotlib as mpl
import matplotlib.pyplot as plt
import scienceplots
plt.style.use(["science", "notebook", "grid"])

rcparams = {"axes.linewidth" : 0.5,
           "lines.linewidth" : 1.0,
           "font.family" : "serif",
           "font.size" : 22,
           "legend.fontsize" : 16,
           "agg.path.chunksize" : 10000,
           "legend.loc" : "upper right",
           "mathtext.fontset" : "stix",
           "text.usetex" : True}
mpl.rcParams.update(rcparams)

######### Defining some solvers. #########

def RKF_system_4(R1, R2, f1, f2, f3, f4, h, x0, xf, y1i, y2i, y3i, y4i, GB=False):
    
    """
    Performs the Runge - Kutta - Fehlberg method for a system of 6 ODEs.
    Returns the lists x, y1, y2, y3, y4, y5, y6.
    """
    
    y1 = [y1i] ; y2 = [y2i] ; y3 = [y3i] ; y4 = [y4i]
    n = int((xf-x0)/h) ; x = np.linspace(x0, xf, n)
    
    for i in range(n-1):
        k1 = h*f1(x[i], y1[i], y2[i], y3[i], y4[i])
        l1 = h*f2(x[i], y1[i], y2[i], y3[i], y4[i])
        m1 = h*f3(x[i], y1[i], y2[i], y3[i], y4[i])
        n1 = h*f4(x[i], y1[i], y2[i], y3[i], y4[i])
        
        k2 = h*f1(x[i]+(1/4)*h, y1[i]+(1/4)*k1, y2[i]+(1/4)*l1, y3[i]+(1/4)*m1, y4[i]+(1/4)*n1)
        l2 = h*f2(x[i]+(1/4)*h, y1[i]+(1/4)*k1, y2[i]+(1/4)*l1, y3[i]+(1/4)*m1, y4[i]+(1/4)*n1)
        m2 = h*f3(x[i]+(1/4)*h, y1[i]+(1/4)*k1, y2[i]+(1/4)*l1, y3[i]+(1/4)*m1, y4[i]+(1/4)*n1)
        n2 = h*f4(x[i]+(1/4)*h, y1[i]+(1/4)*k1, y2[i]+(1/4)*l1, y3[i]+(1/4)*m1, y4[i]+(1/4)*n1)
        
        k3 = h*f1(x[i]+(3/8)*h, y1[i]+(3/32)*k1+(9/32)*k2, y2[i]+(3/32)*l1+(9/32)*l2,\
        y3[i]+(3/32)*m1+(9/32)*m2, y4[i]+(3/32)*n1+(9/32)*n2)
        l3 = h*f2(x[i]+(3/8)*h, y1[i]+(3/32)*k1+(9/32)*k2, y2[i]+(3/32)*l1+(9/32)*l2,\
        y3[i]+(3/32)*m1+(9/32)*m2, y4[i]+(3/32)*n1+(9/32)*n2)
        m3 = h*f3(x[i]+(3/8)*h, y1[i]+(3/32)*k1+(9/32)*k2, y2[i]+(3/32)*l1+(9/32)*l2,\
        y3[i]+(3/32)*m1+(9/32)*m2, y4[i]+(3/32)*n1+(9/32)*n2)
        n3 = h*f4(x[i]+(3/8)*h, y1[i]+(3/32)*k1+(9/32)*k2, y2[i]+(3/32)*l1+(9/32)*l2,\
        y3[i]+(3/32)*m1+(9/32)*m2, y4[i]+(3/32)*n1+(9/32)*n2)
        
        k4 = h*f1(x[i]+(12/13)*h, y1[i]+(1932/2197)*k1-(7200/2197)*k2+(7296/2197)*k3, \
        y2[i]+(1932/2197)*l1-(7200/2197)*l2+(7296/2197)*l3, y3[i]+(1932/2197)*m1-(7200/2197)*m2+(7296/2197)*m3, \
        y4[i]+(1932/2197)*n1-(7200/2197)*n2+(7296/2197)*n3)
        l4 = h*f2(x[i]+(12/13)*h, y1[i]+(1932/2197)*k1-(7200/2197)*k2+(7296/2197)*k3, \
        y2[i]+(1932/2197)*l1-(7200/2197)*l2+(7296/2197)*l3, y3[i]+(1932/2197)*m1-(7200/2197)*m2+(7296/2197)*m3, \
        y4[i]+(1932/2197)*n1-(7200/2197)*n2+(7296/2197)*n3)
        m4 = h*f3(x[i]+(12/13)*h, y1[i]+(1932/2197)*k1-(7200/2197)*k2+(7296/2197)*k3, \
        y2[i]+(1932/2197)*l1-(7200/2197)*l2+(7296/2197)*l3, y3[i]+(1932/2197)*m1-(7200/2197)*m2+(7296/2197)*m3, \
        y4[i]+(1932/2197)*n1-(7200/2197)*n2+(7296/2197)*n3)
        n4 = h*f4(x[i]+(12/13)*h, y1[i]+(1932/2197)*k1-(7200/2197)*k2+(7296/2197)*k3, \
        y2[i]+(1932/2197)*l1-(7200/2197)*l2+(7296/2197)*l3, y3[i]+(1932/2197)*m1-(7200/2197)*m2+(7296/2197)*m3, \
        y4[i]+(1932/2197)*n1-(7200/2197)*n2+(7296/2197)*n3)
        
        k5 = h*f1(x[i]+h, y1[i]+(439/216)*k1-8*k2+(3680/513)*k3-(845/4104)*k4, \
        y2[i]+(439/216)*l1-8*l2+(3680/513)*l3-(845/4104)*l4, y3[i]+(439/216)*m1-8*m2+(3680/513)*m3-(845/4104)*m4, \
        y4[i]+(439/216)*n1-8*n2+(3680/513)*n3-(845/4104)*n4)
        l5 = h*f2(x[i]+h, y1[i]+(439/216)*k1-8*k2+(3680/513)*k3-(845/4104)*k4, \
        y2[i]+(439/216)*l1-8*l2+(3680/513)*l3-(845/4104)*l4, y3[i]+(439/216)*m1-8*m2+(3680/513)*m3-(845/4104)*m4, \
        y4[i]+(439/216)*n1-8*n2+(3680/513)*n3-(845/4104)*n4)
        m5 = h*f3(x[i]+h, y1[i]+(439/216)*k1-8*k2+(3680/513)*k3-(845/4104)*k4, \
        y2[i]+(439/216)*l1-8*l2+(3680/513)*l3-(845/4104)*l4, y3[i]+(439/216)*m1-8*m2+(3680/513)*m3-(845/4104)*m4, \
        y4[i]+(439/216)*n1-8*n2+(3680/513)*n3-(845/4104)*n4)
        n5 = h*f4(x[i]+h, y1[i]+(439/216)*k1-8*k2+(3680/513)*k3-(845/4104)*k4, \
        y2[i]+(439/216)*l1-8*l2+(3680/513)*l3-(845/4104)*l4, y3[i]+(439/216)*m1-8*m2+(3680/513)*m3-(845/4104)*m4, \
        y4[i]+(439/216)*n1-8*n2+(3680/513)*n3-(845/4104)*n4)
        
        k6 = h*f1(x[i]+(1/2)*h, y1[i]-(8/27)*k1+2*k2-(3544/2565)*k3+(1859/4104)*k4-(11/40)*k5, \
        y2[i]-(8/27)*l1+2*l2-(3544/2565)*l3+(1859/4104)*l4-(11/40)*l5,\
        y3[i]-(8/27)*m1+2*m2-(3544/2565)*m3+(1859/4104)*m4-(11/40)*m5,\
        y4[i]-(8/27)*n1+2*n2-(3544/2565)*n3+(1859/4104)*n4-(11/40)*n5)
        l6 = h*f2(x[i]+(1/2)*h, y1[i]-(8/27)*k1+2*k2-(3544/2565)*k3+(1859/4104)*k4-(11/40)*k5, \
        y2[i]-(8/27)*l1+2*l2-(3544/2565)*l3+(1859/4104)*l4-(11/40)*l5,\
        y3[i]-(8/27)*m1+2*m2-(3544/2565)*m3+(1859/4104)*m4-(11/40)*m5,\
        y4[i]-(8/27)*n1+2*n2-(3544/2565)*n3+(1859/4104)*n4-(11/40)*n5)
        m6 = h*f3(x[i]+(1/2)*h, y1[i]-(8/27)*k1+2*k2-(3544/2565)*k3+(1859/4104)*k4-(11/40)*k5, \
        y2[i]-(8/27)*l1+2*l2-(3544/2565)*l3+(1859/4104)*l4-(11/40)*l5,\
        y3[i]-(8/27)*m1+2*m2-(3544/2565)*m3+(1859/4104)*m4-(11/40)*m5,\
        y4[i]-(8/27)*n1+2*n2-(3544/2565)*n3+(1859/4104)*n4-(11/40)*n5)
        n6 = h*f4(x[i]+(1/2)*h, y1[i]-(8/27)*k1+2*k2-(3544/2565)*k3+(1859/4104)*k4-(11/40)*k5, \
        y2[i]-(8/27)*l1+2*l2-(3544/2565)*l3+(1859/4104)*l4-(11/40)*l5,\
        y3[i]-(8/27)*m1+2*m2-(3544/2565)*m3+(1859/4104)*m4-(11/40)*m5,\
        y4[i]-(8/27)*n1+2*n2-(3544/2565)*n3+(1859/4104)*n4-(11/40)*n5)
        
        temp1 = y1[i] + ((16/135)*k1 + (6656/12825)*k3 + (28561/56430)*k4 - (9/50)*k5 + (2/55)*k6)
        temp2 = y2[i] + ((16/135)*l1 + (6656/12825)*l3 + (28561/56430)*l4 - (9/50)*l5 + (2/55)*l6)
        temp3 = y3[i] + ((16/135)*m1 + (6656/12825)*m3 + (28561/56430)*m4 - (9/50)*m5 + (2/55)*m6)
        temp4 = y4[i] + ((16/135)*n1 + (6656/12825)*n3 + (28561/56430)*n4 - (9/50)*n5 + (2/55)*n6)
        
        if GB == True:
            if temp1 <= (R1 + R2):
                break
        else:
            if temp1 <= R2:
                break
                
        y1.append(temp1)
        y2.append(temp2) 
        y3.append(temp3) 
        y4.append(temp4)
        
        x_max = x[i]
    
    x = np.linspace(x0, x_max, len(y1))
        
    return x, y1, y2, y3, y4

def Euler_Heun_system_4(R1, R2, f1, f2, f3, f4, h, x0, xf, y1i, y2i, y3i, y4i, GB=False):
    
    """
    Performs the Euler - Heun method for a system of 4 ODEs.
    Returns the lists x, y1, y2, y3, y4.
    """
    
    y1 = [y1i] ; y2 = [y2i] ; y3 = [y3i] ; y4 = [y4i]
    n = int((xf-x0)/h) 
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
    
    return x, y1, y2, y3, y4 # The Euler - Heun method is a correction method and, thus, skips a time-step with every calculation. This means that every result at time t 
                               # is actually a result at time 2*t.


######### Defining some utility functions. #########

def energy(r_1, phi_1, vr_1, vphi_1,
           r_2, phi_2, vr_2, vphi_2,
           G, mu, M):
    
    """
    Returns the Energy calculated by the RKF and EH methods in the order: E_RKF, E_EH.
    """
    
    E_1 = np.zeros_like(r_1)
    E_2 = np.zeros_like(r_2)

    for i in range(len(r_1)):
        E_1[i] = (mu/2)*(vr_1[i]**2 + (r_1[i]**2)*(vphi_1[i]**2)) - G*M*mu/r_1[i]

    for i in range(len(r_2)):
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
    
    r_1 = np.array(r_1) ; phi_1 = np.array(phi_1) ; vr_1 = np.array(vr_1) ; vphi_1 = np.array(vphi_1)
    r_2 = np.array(r_2) ; phi_2 = np.array(phi_2) ; vr_2 = np.array(vr_2) ; vphi_2 = np.array(vphi_2)
    v_1 = np.zeros_like(r_1) ; v_2 = np.zeros_like(r_2)
    
    v_1[:] = np.sqrt((vr_1[:]**2) + (r_1[:]**2)*(vphi_1[:]**2))
    v_2[:] = np.sqrt((vr_2[:]**2) + (r_2[:]**2)*(vphi_2[:]**2))
    
    return v_1, v_2

def eccentricity(r_1, phi_1, vr_1, vphi_1,
                 r_2, phi_2, vr_2, vphi_2,
                 max_t1, max_t2):
    
    """
    Calculates the local minima and maxima of the orbital separation r that is calculated with the EH and RKF methods,
    as well as the values of the angles at the corresponding positions. Using these measurements, the eccentricity is also calculated for each method. 
    Returns the following numpy arrays:
    t, t_phi_max, t_phi_min, phi_max_EH, phi_min_EH, phi_max_RKF, phi_min_RKF, e_EH, e_RKF.
    """
    
    e_1 = [] ; e_2 = []
    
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
    
    if len(max_indices_2) >= 1:
        for i in range(len(max_indices_2)):
            phi_max_2[i] = wrap_to_2pi(phi_max_2[i])
    else:
        phi_max_2 = wrap_to_2pi(phi_max_2)
    if len(min_indices_2) >= 1:
        for i in range(len(min_indices_2)):
            phi_min_2[i] = wrap_to_2pi(phi_min_2[i])
    else:
        phi_min_2 = wrap_to_2pi(phi_min_2)
    
    max_indices_1 = signal.argrelextrema(r_1, np.greater)[0]
    min_indices_1 = signal.argrelextrema(r_1, np.less)[0]
    r_max_1 = r_1[max_indices_1]
    r_min_1 = r_1[min_indices_1]
    phi_max_1 = phi_1[max_indices_1]
    phi_min_1 = phi_1[min_indices_1]
    
    if len(max_indices_1) >= 1:
        for i in range(len(max_indices_1)):
            phi_max_1[i] = wrap_to_2pi(phi_max_1[i])
    else:
        phi_max_1 = wrap_to_2pi(phi_max_1)
    if len(min_indices_1) >= 1:
        for i in range(len(min_indices_1)):
            phi_min_1[i] = wrap_to_2pi(phi_min_1[i])
    else:
        phi_min_1 = wrap_to_2pi(phi_min_1)
     
    
    if len(r_min_1) == 0 or len(r_max_1) == 0:
        e_1 = [0]
    elif len(r_min_1) <= len(r_max_1):
        for i in range(len(r_min_1)):   
            e_1.append((r_max_1[i] - r_min_1[i]) / (r_max_1[i] + r_min_1[i]))
    else:
        for i in range(len(r_max_1)):   
            e_1.append((r_max_1[i] - r_min_1[i]) / (r_max_1[i] + r_min_1[i]))
            
    if len(r_min_2) == 0 or len(r_max_2) == 0:
        e_2 = [0]
    elif len(r_min_2) <= len(r_max_2):
        for i in range(len(r_min_2)):   
            e_2.append((r_max_2[i] - r_min_2[i]) / (r_max_2[i] + r_min_2[i]))
    else:
        for i in range(len(r_max_2)):   
            e_2.append((r_max_2[i] - r_min_2[i]) / (r_max_2[i] + r_min_2[i]))
    
    t_e1 = np.linspace(0, max_t1, len(e_1))
    t_e2 = np.linspace(0, max_t2, len(e_2))
    t_phi_max_1 = np.linspace(0, max_t1, len(phi_max_1))
    t_phi_min_1 = np.linspace(0, max_t1, len(phi_min_1))
    t_phi_max_2 = np.linspace(0, max_t2, len(phi_max_2))
    t_phi_min_2 = np.linspace(0, max_t2, len(phi_min_2))
    
    return t_e1, t_e2, t_phi_max_1, t_phi_min_1, t_phi_max_2, t_phi_min_2, phi_max_2, phi_min_2, phi_max_1, phi_min_1, e_2, e_1

def get_x_y_coordinates(r_1, phi_1, vr_1, vphi_1,
                          r_2, phi_2, vr_2, vphi_2,
                          m1, m2, M):
    
    """
    Calculates the x and y coordinates of the orbital separation from the correpsonding r and phi coordinates attained from
    the numerical solutions using the EH and RKF methods. Also calculates the orbit of each star, assuming that R_{CM}=0.
    
    Returns the following lists: 
    x_RKF, y_RKF, x_EH, y_EH, x1_RKF, x2_RKF, y1_RKF, y2_RKF, x1_EH, x2_EH, y1_EH, y2_EH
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

    x1_1[:] = - (m2/M)*x_1[:] ; y1_1[:] = -(m2/M)*y_1[:] 
    x2_1[:] = + (m1/M)*x_1[:] ; y2_1[:] = + (m1/M)*y_1[:]
    x1_2[:] = - (m2/M)*x_2[:] ; y1_2[:] = -(m2/M)*y_2[:]
    x2_2[:] = + (m1/M)*x_2[:] ; y2_2[:] = + (m1/M)*y_2[:]
    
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
    return (L**(1/4))*(R**(-1/2))*5772



######### Defining some plotting functions. #########

def plot_orbital_separation(x_1, y_1,
                            x_2, y_2):
    
    """
    Plots the "x - y" diagram of the solutions that are attained via the EH and the RKF methods.
    """

    fig, axs = plt.subplots(1, 2, figsize=(12, 6), tight_layout = True)

    ax = axs[0]
    ax.plot(x_2, y_2, color = "black")
    ax.set_xlabel(r"$x\quad [R_{\odot}]$") ; ax.set_ylabel(r"$y\quad [R_{\odot}]$")
    ax.set_title("EH method")

    ax = axs[1]
    ax.plot(x_1, y_1, color = "black")
    ax.set_xlabel(r"$x\quad [R_{\odot}]$") ; ax.set_ylabel(r"$y\quad [R_{\odot}]$")
    ax.set_title("RKF method")
    
def plot_two_bodies(x1_1, y1_1, x2_1, y2_1,
                    x1_2, y1_2, x2_2, y2_2):
    
    """
    Plots the orbits of the two point masses m1 and m2 for both solutions that are attained via the EH and the RKF methods.
    """

    fig, axs = plt.subplots(1, 2, figsize=(12, 6), tight_layout = True)

    ax = axs[0]
    ax.plot(x1_2, y1_2, color = "black")
    ax.plot(x2_2, y2_2, color = "blue")
    ax.set_xlabel(r"$x\quad [R_{\odot}]$") ; ax.set_ylabel(r"$y\quad [R_{\odot}]$")
    ax.set_title("EH method")
    
    ax = axs[1]
    ax.plot(x1_1, y1_1, color = "black", label="Main Sequence Star")
    ax.plot(x2_1, y2_1, color = "blue", label="White Dwarf")
    ax.set_xlabel(r"$x\quad [R_{\odot}]$") ; ax.set_ylabel(r"$y\quad [R_{\odot}]$")
    ax.set_title("RKF method")
    
    fig.legend(bbox_to_anchor=(1.2,0.93), frameon=False, handlelength=1.4)
    
    
def time_plots(t_e1, t_e2,
               t_1, r_1, phi_1, vr_1, vphi_1, E_1, e_1,
               t_2, r_2, phi_2, vr_2, vphi_2, E_2, e_2):
    """
    Plots the diagrams "t - E", "t - e", t - r" of the solutions that are attained via the EH and the RKF methods.
    """

    fig, axs = plt.subplots(2, 3, figsize=(15, 8), tight_layout = True)
    #xticks = [10**(-1), 10**(0), 10**(1), 10**(2), 2*10**(2)]
    
    ax = axs[0][0]
    ax.plot(t_2, (E_2-E_2[0])/E_2[0], color = "black", label="EH method",  linewidth=1.6)
    ax.set_xlabel(r"$t\quad [days]$") ; ax.set_ylabel(r"$\Delta E/E$")
    ax.legend(loc="best", frameon=False, handlelength=0)
    #ax.set_xscale("log") ; ax.xaxis.set_ticks(xticks)
    
    ax = axs[1][0]
    ax.plot(t_1, (E_1-E_1[0])/E_1[0], color = "black", label="RKF method",  linewidth=1.6)
    ax.set_xlabel(r"$t\quad [days]$") ; ax.set_ylabel(r"$\Delta E/E$")
    ax.legend(loc="best", frameon=False, handlelength=0)
    #ax.set_xscale("log") ; ax.xaxis.set_ticks(xticks)
    
    ax = axs[0][1]
    ax.plot(e_2, color="black", linewidth=1.6)
    ax.set_ylabel(r"Eccentricity $e$")
    #ax.set_xscale("log") ; ax.xaxis.set_ticks(xticks)
    
    ax = axs[1][1]
    ax.plot(e_1, color="black", linewidth=1.6)
    ax.set_ylabel(r"Eccentricity $e$")
    #ax.set_xscale("log") ; ax.xaxis.set_ticks(xticks)
    
    ax = axs[0][2]
    ax.plot(t_2, r_2, color="black", linewidth=1.6)
    ax.set_xlabel(r"$t\quad [days]$") ; ax.set_ylabel("$r$ $[R_{\odot}]$")
    #ax.set_xscale("log") ; ax.xaxis.set_ticks(xticks)
    
    ax = axs[1][2]
    ax.plot(t_1, r_1, color="black", linewidth=1.6)
    ax.set_xlabel(r"$t\quad [days]$") ; ax.set_ylabel("$r\quad [R_{\odot}]$")
    #ax.set_xscale("log") ; ax.xaxis.set_ticks(xticks)
    
def time_velocity_plots(t_1, r_1, phi_1, vr_1, vphi_1, E_1, e_1, v_1,
                        t_2, r_2, phi_2, vr_2, vphi_2, E_2, e_2, v_2):
    """
    Plots the diagrams "t - vr", "t - vphi" of the solutions that are attained via the EH and the RKF methods.
    """

    fig, axs = plt.subplots(2, 3, figsize=(15, 8), tight_layout = True)
    #xticks = [10**(-1), 10**(0), 10**(1), 10**(2), 2*10**(2)]
    
    ax = axs[0][0]
    ax.plot(t_2, vr_2, color = "black", label="EH method",  linewidth=1.6)
    ax.set_xlabel(r"$t\quad [days]$") ; ax.set_ylabel(r"$\dot{r}\quad [R_{\odot}\cdot days^{-1}]$")
    ax.legend(loc="best", frameon=False, handlelength=0)
    #ax.set_xscale("log") ; ax.xaxis.set_ticks(xticks)
    
    ax = axs[1][0]
    ax.plot(t_1, vr_1, color = "black", label="RKF method",  linewidth=1.6)
    ax.set_xlabel(r"$t\quad [days]$") ; ax.set_ylabel(r"$\dot{r}\quad [R_{\odot}\cdot days^{-1}]$")
    ax.legend(loc="best", frameon=False, handlelength=0)
    #ax.set_xscale("log") ; ax.xaxis.set_ticks(xticks)
    
    ax = axs[0][1]
    ax.plot(t_2, vphi_2, color="black", linewidth=1.6)
    ax.set_xlabel(r"$t\quad [days]$") ; ax.set_ylabel(r"$\dot{\phi}\quad [rad\cdot days^{-1}]$")
    #ax.set_xscale("log") ; ax.xaxis.set_ticks(xticks)
    
    ax = axs[1][1]
    ax.plot(t_1, vphi_1, color="black", linewidth=1.6)
    ax.set_xlabel(r"$t\quad [days]$") ; ax.set_ylabel(r"$\dot{\phi}\quad [rad\cdot days^{-1}]$")
    #ax.set_xscale("log") ; ax.xaxis.set_ticks(xticks)
    
    ax = axs[0][2]
    ax.plot(t_2, v_2, color = "black",  linewidth=1.6)
    ax.set_xlabel(r"$t\quad [days]$") ; ax.set_ylabel(r"$\|v\|\quad [R_{\odot}\cdot days^{-1}]$")
    #ax.set_xscale("log") ; ax.xaxis.set_ticks(xticks)
    
    ax = axs[1][2]
    ax.plot(t_1, v_1, color="black", linewidth=1.6)
    ax.set_xlabel(r"$t\quad [days]$") ; ax.set_ylabel(r"$\|v\|\quad [rad\cdot days^{-1}]$")
    #ax.set_xscale("log") ; ax.xaxis.set_ticks(xticks)
    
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
    ax.plot(t_phi_max_2, phi_max_2, color = "blue", label=r"EH method")
    ax.plot(t_phi_max_1, phi_max_1, color = "red", label=r"RKF method")
    #phi0 = phi_max_1[0]
    #ax.set_ylim(phi0-lim1, phi0+lim2)
    ax.set_xlabel(r"$t\quad [days]$") ; ax.set_ylabel(r"$\phi\left(r_{max}\right)\quad [rad]$")
    #ax.set_xscale("log") ; ax.xaxis.set_ticks(xticks)
    ax.legend(handlelength=1.5, loc="best")
    
    ax = axs[1]
    ax.plot(t_phi_min_2, phi_min_2, color = "blue", label=r"EH method")
    ax.plot(t_phi_min_1, phi_min_1, color = "red", label=r"RKF method")
    #phi0 = phi_min_1[0]
    #ax.set_ylim(phi0-lim3, phi0+lim4)
    ax.set_xlabel(r"$t\quad [days]$") ; ax.set_ylabel(r"$\phi\left(r_{min}\right)\quad [rad]$")
    #ax.set_xscale("log") ; ax.xaxis.set_ticks(xticks)
    ax.legend(handlelength=1.5, loc="best")
