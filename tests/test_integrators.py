"""Regression values from the original utils.py at d929c3f."""
import unittest

import numpy as np

from common_envelope.integrators import Dormand_Prince_system_4, RKF_system_4


class IntegratorTests(unittest.TestCase):
    def test_radius_switches_and_last_accepted_step(self):
        equations = (lambda t, r, p, v, w: v, lambda t, r, p, v, w: w,
                     lambda t, r, p, v, w: -r + t*p, lambda t, r, p, v, w: r - 2*w + t)
        expected = {
            Dormand_Prince_system_4: [0.9329571527806468, 0.0334561057499485,
                                      -0.6159600894403467, 0.3064044234374628],
            RKF_system_4: [0.932957152780716, 0.03345610574994329,
                           -0.6159600894404335, 0.30640442343755864],
        }
        for method, final in expected.items():
            with self.subTest(method=method.__name__):
                time, *state = method(0, 0.93, *equations, 0.03, 0.02, 0, 1,
                                      1, 0, -0.5, 0.25, 1, 0.97, h3=0.01)
                np.testing.assert_allclose(time, [0, .01, .03, .05, .07, .08, .09, .10, .11, .12],
                                           rtol=0, atol=1e-16)
                np.testing.assert_allclose([s[-1] for s in state], final, rtol=0, atol=2e-15)
