"""Assemble the four orbit equations and integrate one catalogue case."""
import numpy as np

from .constants import G
from .diagnostics import R_WD
from .endpoints import stopping_condition
from .integrators import Dormand_Prince_system_4, RKF_system_4
from .internal_structure import compute_cs
from .tidal import k2


def equations(case, star, sound_speed=None):
    _, m1, radius, _, core_radius, enclosed, _, density, temperature, _ = star
    m2 = case.companion_mass
    companion_radius = case.companion_radius or R_WD(m2)
    collision_radius = {"core": core_radius + companion_radius, "companion": companion_radius,
                        "focusing": 0.0}[case.drag]
    love = 2 * k2(1.5) if case.tides else 0.0

    def inside(r):
        return r < radius if case.tides else r <= radius

    def drag(r, vr, omega):
        speed = np.sqrt(vr**2 + r**2 * omega**2)
        cs = sound_speed(r) if sound_speed is not None else compute_cs(r, temperature)
        mach = speed / cs
        bmin = max(G * m2 / speed**2, collision_radius)
        ratio = (2 * r) / bmin
        scale = 2 * np.pi * G**2 * m2 * density(r) / speed**3
        if mach < 1:
            return scale * np.log((1 + mach) / (1 - mach) * np.exp(-2 * mach))
        if case.tides and mach == 1:
            raise ValueError("The thesis tidal drag prescription is undefined at Mach 1.")
        return scale * np.log(ratio**2 - ratio**2 / mach**2)

    def radial_rate(t, r, phi, vr, omega):
        return vr

    def angular_rate(t, r, phi, vr, omega):
        return omega

    def radial_acceleration(t, r, phi, vr, omega):
        if inside(r):
            acceleration = r * omega**2 - G * (enclosed(r) + m2) / r**2
            if case.tides:
                acceleration -= love * G * m2 / r**2
            return acceleration - drag(r, vr, omega) * vr
        acceleration = r * omega**2 - G * (m1 + m2) / r**2
        if case.tides:
            acceleration -= 6 * love * G * m2 * radius**5 * r**(-7)
        return acceleration

    def angular_acceleration(t, r, phi, vr, omega):
        acceleration = -2 * (vr / r) * omega
        if inside(r):
            acceleration -= drag(r, vr, omega) * omega
        return acceleration

    return radial_rate, angular_rate, radial_acceleration, angular_acceleration


def integrate(case, star, solver="dp", backend="python", max_days=None, *,
              stop_rule="auto", sound_speed=None):
    """Return time [days], separation, phase, radial speed and angular speed."""
    _, m1, radius, *_ = star
    m2 = case.companion_mass
    companion_radius = case.companion_radius or R_WD(m2)
    initial_radius = radius - case.start_depth * companion_radius
    e = case.eccentricity
    if e:
        initial_radius *= (1 + e) / (1 - e)
    total_mass = m1 + m2
    orbit_mass = total_mass + 2 * k2(1.5) * m2 if case.tides else total_mass
    omega = case.speed_factor * np.sqrt(G * orbit_mass / initial_radius**3 * (1 - e))
    period = np.sqrt(4 * np.pi**2 * initial_radius**3 / (G * total_mass))
    end_time = case.periods * period
    if max_days is not None:
        if not np.isfinite(max_days) or max_days <= 0:
            raise ValueError("max_days must be finite and positive")
        end_time = min(end_time, max_days)

    if backend == "cython":
        from .ode_integrators import Dormand_Prince_system_4_cython, RKF_system_4_cython
        methods = {"dp": Dormand_Prince_system_4_cython, "rkf": RKF_system_4_cython}
        options = {}  # The compiled thesis solvers use a fixed inner step of 1e-5 days.
    elif backend == "python":
        methods = {"dp": Dormand_Prince_system_4, "rkf": RKF_system_4}
        options = {"h3": case.h_inner}
    else:
        raise ValueError(f"Unknown backend {backend!r}")
    endpoint = stopping_condition(case, star, stop_rule)
    return methods[solver](0, endpoint.separation,
                           *equations(case, star, sound_speed), case.h_outer, case.h_middle, 0, end_time,
                           initial_radius, 0, 0, omega, case.outer_radius(radius),
                           case.inner_threshold, land_on_stop=endpoint.rule != "thesis", **options)
