"""Regression tests for the physical Fourier transform and the thesis mode."""
import unittest

import numpy as np
from scipy.fft import next_fast_len, rfft, rfftfreq
from scipy.signal.windows import blackmanharris

from common_envelope.waveforms import h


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
                expected = cadence*abs(rfft(polarization*blackmanharris(len(t)), n=nfft))
                np.testing.assert_allclose(amplitude, expected, rtol=1e-12, atol=1e-38)
            self.assertGreater(f[-1], 0.1)

    def test_padding_preserves_amplitude_at_common_bins(self):
        orbit = circular_orbit(510)
        unpadded = h(*orbit, 1, 1, 7, 0, 0.3, dt=2, pad_factor=1)
        padded = h(*orbit, 1, 1, 7, 0, 0.3, dt=2, pad_factor=2)
        for a, b in zip(unpadded[3:], padded[3:]):
            np.testing.assert_allclose(a, b[::2], rtol=1e-12, atol=10*np.finfo(float).eps*np.max(a))

    def test_thesis_mode(self):
        orbit = circular_orbit(512)
        t, plus, _, f, hp, _ = h(*orbit, 1, 1, 7, 0, 0.3, dt=2, convention="thesis")
        padded = np.pad(plus, (0, len(t)))
        expected = abs(rfft(padded*blackmanharris(len(padded))))/np.sqrt(len(padded))*86400
        np.testing.assert_allclose(hp, expected, rtol=2e-15)
        self.assertAlmostEqual(f[-1], 0.25)
