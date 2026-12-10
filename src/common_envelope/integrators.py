"""Thesis Runge–Kutta methods, with step sizes selected by radial separation."""
from time import perf_counter

import numpy as np
from scipy.optimize import brentq


def _dormand_prince(rhs, t, y, h):
    k1 = h * rhs(t, y)
    k2 = h * rhs(t + (1/5)*h, y + (1/5)*k1)
    k3 = h * rhs(t + (3/10)*h, y + (3/40)*k1 + (9/40)*k2)
    k4 = h * rhs(t + (4/5)*h, y + (44/45)*k1 - (56/15)*k2 + (32/9)*k3)
    k5 = h * rhs(t + (8/9)*h,
                 y + (19372/6561)*k1 - (25360/2187)*k2 + (64448/6561)*k3 - (212/729)*k4)
    k6 = h * rhs(t + h,
                 y + (9017/3168)*k1 - (355/33)*k2 + (46732/5247)*k3 + (49/176)*k4 - (5103/18656)*k5)
    return y + (35/384)*k1 + 0*k2 + (500/1113)*k3 + (125/192)*k4 - (2187/6784)*k5 + (11/84)*k6


def _fehlberg(rhs, t, y, h):
    k1 = h * rhs(t, y)
    k2 = h * rhs(t + (1/4)*h, y + (1/4)*k1)
    k3 = h * rhs(t + (3/8)*h, y + (3/32)*k1 + (9/32)*k2)
    k4 = h * rhs(t + (12/13)*h, y + (1932/2197)*k1 - (7200/2197)*k2 + (7296/2197)*k3)
    k5 = h * rhs(t + h, y + (439/216)*k1 - 8*k2 + (3680/513)*k3 - (845/4104)*k4)
    k6 = h * rhs(t + (1/2)*h,
                 y - (8/27)*k1 + 2*k2 - (3544/2565)*k3 + (1859/4104)*k4 - (11/40)*k5)
    return y + ((16/135)*k1 + (6656/12825)*k3 + (28561/56430)*k4 - (9/50)*k5 + (2/55)*k6)


def crossing_state(t, h, start, finish, stop, functions):
    """Locate the bracketed first inward crossing on the cubic Hermite step."""
    start, finish = np.asarray(start), np.asarray(finish)
    d0 = np.array([fn(t, *start) for fn in functions])
    d1 = np.array([fn(t+h, *finish) for fn in functions])

    def state(u):
        return ((1-u)**2 * ((1+2*u)*start + u*h*d0)
                + u**2 * ((3-2*u)*finish + (u-1)*h*d1))

    u = brentq(lambda fraction: state(fraction)[0] - stop, 0, 1)
    result = state(u)
    result[0] = stop
    return t + u*h, result


def _integrate(step, name, functions, initial, t, end, stop, steps, thresholds, land_on_stop):
    start = perf_counter()
    outer_step, middle_step, inner_step = steps
    outer_radius, inner_radius = thresholds
    # Keep the original strict upper bound in the middle zone, including at the boundary.
    def rhs(time, state):
        return np.array([function(time, *state) for function in functions])

    times = [t]
    states = [np.asarray(initial)]
    while t < end:
        state = states[-1]
        radius = state[0]
        if radius > outer_radius:
            h = outer_step
        elif inner_radius <= radius < outer_radius:
            h = middle_step
        else:
            h = inner_step
        if land_on_stop:
            if radius <= stop:
                break
            h = min(h, end-t)
        next_state = step(rhs, t, state, h)
        if not np.all(np.isfinite(next_state)):
            raise FloatingPointError(f"Nonfinite {name} step at t={t}, r={radius}")
        if next_state[0] <= stop:
            if land_on_stop:
                event_t, event_state = crossing_state(t, h, state, next_state, stop, functions)
                times.append(event_t)
                states.append(event_state)
            break
        t += h
        times.append(t)
        states.append(next_state)
    print(f"{name} Integration lasted {perf_counter() - start:.4f} seconds")
    return (np.asarray(times), *np.asarray(states).T)


def Dormand_Prince_system_4(R1, R2, f1, f2, f3, f4, h1, h2, x0, xf,
                           y1i, y2i, y3i, y4i, sensitivity1, sensitivity2, h3=1e-6, GB=False, *, land_on_stop=False):
    """Fifth-order Dormand–Prince update. Set land_on_stop to include a localized endpoint."""
    return _integrate(_dormand_prince, "DP", (f1, f2, f3, f4), (y1i, y2i, y3i, y4i),
                      x0, xf, R1 + R2 if GB else R2, (h1, h2, h3), (sensitivity1, sensitivity2), land_on_stop)


def RKF_system_4(R1, R2, f1, f2, f3, f4, h1, h2, x0, xf,
                 y1i, y2i, y3i, y4i, sensitivity1, sensitivity2, h3=1e-6, GB=False, *, land_on_stop=False):
    """Fifth-order Fehlberg update with the thesis radial step schedule."""
    return _integrate(_fehlberg, "RKF", (f1, f2, f3, f4), (y1i, y2i, y3i, y4i),
                      x0, xf, R1 + R2 if GB else R2, (h1, h2, h3), (sensitivity1, sensitivity2), land_on_stop)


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

