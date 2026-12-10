"""One-sided effective LISA strain noise, Robson, Cornish & Liu (2019)."""
import numpy as np


TRANSFER_FREQUENCY = 19.09e-3  # Hz for 2.5 Gm arms
SNR_BAND = (1e-5, 0.1)  # Hz, as in the four-giant comparison


def R(f):
    """Approximate sky- and polarization-averaged two-channel power response."""
    return 0.3 / (1 + 0.6 * (np.asarray(f) / TRANSFER_FREQUENCY)**2)


def lisa_psd(f):
    """Effective strain PSD [1/Hz] at positive frequencies [Hz], Eqs. 13–14."""
    f = np.asarray(f, dtype=float)
    if np.any(~np.isfinite(f) | (f <= 0)):
        raise ValueError("LISA noise requires positive, finite frequencies.")
    optical = (1.5e-11)**2 * (1 + (2e-3 / f)**4)
    acceleration = (3e-15)**2 * (1 + (0.4e-3 / f)**2) * (1 + (f / 8e-3)**4)
    transfer = 2 * (1 + np.cos(f / TRANSFER_FREQUENCY)**2) / (2*np.pi*f)**4
    instrument = (optical + transfer * acceleration) / ((2.5e9)**2 * R(f))
    # Evaluate the four-year confusion fit in log space at its high-frequency tail.
    log_rolloff = np.log(2) - np.logaddexp(0, 2 * 1680 * (f - 0.00113))
    confusion = 9e-45 * f**(-7/3) * np.exp(-f**0.138 - 221*f*np.sin(521*f) + log_rolloff)
    return instrument + confusion


def characteristic_strain(f, hp, hx):
    """Source characteristic strain from Fourier polarizations in seconds."""
    return 2 * np.asarray(f) * np.hypot(np.abs(hp), np.abs(hx))


def noise_curve(low=1e-5, high=1.0):
    """Return frequencies and characteristic noise for log-frequency plots."""
    f = np.geomspace(low, high, 2400)
    return f, np.sqrt(f * lisa_psd(f))
