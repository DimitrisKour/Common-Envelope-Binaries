"""Regression tests for the physical Fourier transform and the thesis mode."""
import unittest

import numpy as np
from scipy import constants as si
from scipy.integrate import trapezoid
from scipy.fft import next_fast_len, rfft, rfftfreq
from scipy.signal.windows import blackmanharris, tukey

from common_envelope.lisa import characteristic_strain, lisa_psd, noise_curve
from common_envelope.waveforms import SNR, _spectrum, h


def circular_orbit(duration, start=0):
    t = np.linspace(start, start + duration / 86400, 501)
    omega = 2*np.pi*86400/100
    return (t, np.ones_like(t), omega*t, np.zeros_like(t), np.full_like(t, omega))


class WaveformFFTTests(unittest.TestCase):
    def test_taper_precedes_padding_and_amplitude_has_units_of_seconds(self):
        orbit = circular_orbit(510, start=1.5)
        for padding in (1, 2, 4):
            t, plus, cross, f, hp, hx = h(*orbit, 1, 1, 7, 0, 0.3, dt=2, pad_factor=padding)
            nfft = next_fast_len(len(t)*padding, real=True) if padding > 1 else len(t)
            cadence = (t[-1] - t[0])*86400/(len(t)-1)
            np.testing.assert_allclose(f, rfftfreq(nfft, cadence), rtol=2e-14)
            for polarization, amplitude in ((plus, hp), (cross, hx)):
                window = tukey(len(t), 2 * 3 * 50 / ((t[-1] - t[0])*86400))
                expected = cadence*abs(rfft(polarization*window, n=nfft))
                np.testing.assert_allclose(amplitude, expected, rtol=1e-12, atol=1e-38)
            self.assertGreater(f[-1], 0.1)

    def test_padding_preserves_amplitude_at_common_bins(self):
        orbit = circular_orbit(510)
        unpadded = h(*orbit, 1, 1, 7, 0, 0.3, dt=2, pad_factor=1)
        padded = h(*orbit, 1, 1, 7, 0, 0.3, dt=2, pad_factor=2)
        for a, b in zip(unpadded[3:], padded[3:]):
            np.testing.assert_allclose(a, b[::2], rtol=1e-12, atol=10*np.finfo(float).eps*np.max(a))

    def test_absolute_tone_amplitude_and_parseval(self):
        n = 2048
        dt = 1.5
        bin_index = 73
        amplitude = 3e-22
        phase = 2*np.pi*bin_index*np.arange(n)/n + 0.45
        strain = amplitude*np.cos(phase)
        for padding in (1, 2, 4):
            nfft = n*padding
            for window in (np.ones(n), blackmanharris(n)):
                spectrum = _spectrum(strain, window, nfft, dt)
                # Independent finite sum at the tone frequency.
                expected = dt*abs(np.sum(strain*window*np.exp(-1j*phase)))
                np.testing.assert_allclose(spectrum[bin_index*padding], expected, rtol=1e-12, atol=0)
                if np.all(window == 1):
                    np.testing.assert_allclose(expected, amplitude*n*dt/2, rtol=1e-12, atol=0)
                energy = spectrum[0]**2 + spectrum[-1]**2 + 2*np.sum(spectrum[1:-1]**2)
                np.testing.assert_allclose(energy/(nfft*dt), dt*np.sum((strain*window)**2),
                                           rtol=1e-12, atol=0)

    def test_circular_quadrupole_amplitude_in_si_units(self):
        orbit = circular_orbit(510)
        # One solar radius, two solar masses of 1 each, 100-second orbital period.
        mu_kg = 0.5*1.98847e30
        omega = 2*np.pi/100
        scale = si.G*mu_kg*(6.957e8*omega)**2/(si.c**4 * 7000*si.parsec)
        azimuth = 0.37
        for inclination in (0, 0.48, np.pi/2):
            t, plus, cross, *_ = h(*orbit, 1, 1, 7, azimuth, inclination)
            phase = 2*(omega*t*86400 + azimuth)
            q = np.cos(inclination)
            expected_plus = -2*scale*(1+q*q)*np.cos(phase)
            expected_cross = -4*scale*q*np.sin(phase)
            # Original constants in stellar units are rounded to about 0.3%.
            for actual, expected in ((plus, expected_plus), (cross, expected_cross)):
                np.testing.assert_allclose(actual, expected, rtol=0.004, atol=scale*1e-11)

    def test_variable_taper_length(self):
        for cycles in (0, 1, 10):
            t, p, _, _, hp, _ = h(*circular_orbit(510), 1, 1, 7, 0, 0,
                                  dt=2, pad_factor=1, taper_cycles=cycles)
            dt = 86400*(t[-1] - t[0])/(len(t)-1)
            window = tukey(len(t), min(1, 2*cycles*50/((len(t)-1)*dt)))
            np.testing.assert_allclose(hp, dt*abs(rfft(p*window)), atol=10*np.finfo(float).eps*hp.max(), rtol=1e-10)

    def test_noise_and_snr_use_one_effective_psd(self):
        # Independent reference including four-year confusion and the authors'
        # tabulated two-channel response (R.txt). Eq. 13 fits it at these bins.
        f = np.array([0.001, 0.003, 0.01])
        reference_hn = [9.1079e-21, 9.6533e-22, 1.1660e-21]
        np.testing.assert_allclose(np.sqrt(f*lisa_psd(f)), reference_hn, atol=0, rtol=0.031)
        f, hn = noise_curve(1e-5, 0.1)
        hp = 2e-20*np.exp(-f/0.004)
        hx = 1j*hp/2
        from_plot = trapezoid((characteristic_strain(f, hp, hx)/hn)**2, np.log(f))
        np.testing.assert_allclose(SNR(f, hp, hx, 7)**2, from_plot, rtol=4e-6, atol=0)

    def test_thesis_mode(self):
        orbit = circular_orbit(512)
        t, plus, _, f, hp, _ = h(*orbit, 1, 1, 7, 0, 0.3, dt=2, convention="thesis")
        padded = np.pad(plus, (0, len(t)))
        expected = abs(rfft(padded*blackmanharris(len(padded))))/np.sqrt(len(padded))*86400
        np.testing.assert_allclose(hp, expected, rtol=2e-15)
        self.assertAlmostEqual(f[-1], 0.25)
