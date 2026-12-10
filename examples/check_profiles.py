"""Cross-check every catalogue interpolator against the raw MESA-Web zone table."""
import numpy as np

from common_envelope.catalogue import MESA_DIR, PROFILES, load_profile


def check(model):
    preset = PROFILES[model]
    path = MESA_DIR / preset["directory"] / preset["profile"]
    # Independent column read in the file's native surface-to-center order.
    with path.open() as stream:
        for _ in range(5):
            next(stream)
        names = next(stream).split()
        columns = ["radius", "mass", "logT", "logRho", "pressure", "gamma1"]
        r, m, log_t, log_rho, pressure, gamma1 = np.loadtxt(
            stream, usecols=[names.index(name) for name in columns])[::-1].T
    centers = (np.r_[0., r[:-1]] + r)/2
    profile = load_profile(model)
    mass, _, density, temperature, p = profile.values[5:]
    # Independent cgs conversion with nominal solar scale values.
    rsun_cm, msun_g = 6.957e10, 1.98847e33
    rho_cgs = 10.**log_rho
    expected = [(mass, r, m, 1e-12), (temperature, centers, 10.**log_t, 1e-12),
                (density, centers, rho_cgs*rsun_cm**3/msun_g, .008),
                (p, centers, pressure*rsun_cm*86400**2/msun_g, .008),
                (profile.sound_speed, centers, np.sqrt(gamma1*pressure/rho_cgs)*86400/rsun_cm, .008)]
    for curve, nodes, values, tol in expected:
        at_nodes = curve(nodes)
        np.testing.assert_allclose(at_nodes, values, rtol=tol, atol=0)
        mid = curve((nodes[:-1]+nodes[1:])/2)
        low = np.minimum(at_nodes[:-1], at_nodes[1:])
        high = np.maximum(at_nodes[:-1], at_nodes[1:])
        if np.any((mid < low*(1-2e-14)) | (mid > high*(1+2e-14))):
            raise ValueError(f"{model}: interpolation overshoot")
    shell_mass = (4*np.pi/3) * np.diff(np.r_[0., r]**3) * rho_cgs*rsun_cm**3/msun_g
    mass_error = np.max(abs(shell_mass / np.diff(np.r_[0., m]) - 1))
    print(f"{model}: model {profile.metadata['model_number']}, {len(r)} zones, "
          f"T(inner, outer) = ({10.**log_t[0]:.6g}, {10.**log_t[-1]:.6g}) K, "
          f"max shell mass difference = {mass_error:.3%}")


if __name__ == "__main__":
    for name in PROFILES:
        check(name)
