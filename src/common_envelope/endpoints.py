"""Geometric validity limits for an embedded, finite-size binary."""
from dataclasses import dataclass

import numpy as np

from .diagnostics import R_WD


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


@dataclass(frozen=True)
class Endpoint:
    rule: str
    event: str
    separation: float


def stopping_condition(case, star, rule="auto"):
    _, _, _, core_mass, core_radius, enclosed, *_ = star
    companion_radius = case.companion_radius or R_WD(case.companion_mass)
    if rule == "thesis" or (rule == "auto" and case.name == "betelgeuse-thesis"):
        limit = case.stop_radii * companion_radius + (core_radius if case.add_core else 0)
        return Endpoint("thesis", "thesis_cutoff", limit)
    if rule not in ("auto", "roche", "contact"):
        raise ValueError(f"Unknown stopping rule {rule}")
    has_core = core_mass > 0 and core_radius > 0
    if not has_core:
        if rule != "auto":
            raise ValueError(f"{rule} requires a resolved helium core; use auto for a coreless profile.")
        return Endpoint(rule, "inner_mesh_limit", enclosed.x[0] + companion_radius)

    limits = {"geometric_contact": core_radius + companion_radius,
              "inner_mesh_limit": enclosed.x[0] + companion_radius}
    if rule != "contact":
        q = core_mass / case.companion_mass
        limits["core_roche_overflow"] = core_radius / eggleton_RL_over_a(q)
        limits["companion_roche_overflow"] = companion_radius / eggleton_RL_over_a(1/q)
    event = max(limits, key=limits.get)
    return Endpoint(rule, event, float(limits[event]))
