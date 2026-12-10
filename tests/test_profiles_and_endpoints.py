"""Profile units, snapshot matching and binary separation events."""
import unittest
from io import StringIO
from contextlib import redirect_stdout
from types import SimpleNamespace
from unittest.mock import patch

import numpy as np

from common_envelope.catalogue import CASES
from common_envelope.endpoints import stopping_condition
from common_envelope.integrators import Dormand_Prince_system_4, RKF_system_4
from common_envelope.internal_structure import load_profile_files


class ProfileTests(unittest.TestCase):
    def setUp(self):
        self.profile = dict(model_number=4, star_age=7., star_mass=1., he_core_mass=0.,
                            num_zones=3, radius=np.array([.01, .5, 1.]), mass=np.array([.001, .5, 1.]),
                            logRho=np.array([2., 0., -5.]), logT=np.array([7., 6., 4.]),
                            pressure=np.array([1e16, 1e13, 1e6]), gamma1=np.full(3, 5/3))
        self.history = dict(model_number=np.array([4, 3, 4]), star_age=[6., 5., 7.],
                            star_mass=[1.]*3, he_core_mass=[0.]*3, he_core_radius=[0.]*3,
                            log_R=[0.]*3)

    def load(self):
        with patch("common_envelope.internal_structure.read_profile", return_value=self.profile), \
             patch("common_envelope.internal_structure.read_history", return_value=self.history), \
             redirect_stdout(StringIO()):
            return load_profile_files("history", "profile9.data", expected_model=4)

    def test_units_and_last_matching_model(self):
        star = self.load()
        self.assertEqual(star.metadata["history_index"], 2)
        r = self.profile["radius"]
        m, _, rho, T, P = star.values[5:]
        centers = (np.r_[0, r[:-1]] + r)/2
        np.testing.assert_allclose(T(centers), 10.**self.profile["logT"], atol=0)
        np.testing.assert_allclose(m(r), self.profile["mass"])
        np.testing.assert_allclose(rho(centers), 10.**self.profile["logRho"]*6.957e10**3/1.98847e33, rtol=.008)
        np.testing.assert_allclose(P(centers), self.profile["pressure"]*.1*6.957e8*86400**2/1.98847e30, rtol=.008)
        np.testing.assert_allclose(star.sound_speed(centers)**2, self.profile["gamma1"]*P(centers)/rho(centers))
        self.assertTrue(np.all(np.isnan(T([-.01, 1.1]))))

    def test_mismatched_history_rejected(self):
        self.history["star_age"][-1] += 1
        with self.assertRaisesRegex(ValueError, "star_age"):
            self.load()


class EndpointTests(unittest.TestCase):
    def test_roche_and_contact(self):
        star = (0, 1, 8, .222, .03033, SimpleNamespace(x=[.0001]))
        case = CASES["rg1-tides"]
        roche = stopping_condition(case, star)
        self.assertEqual(roche.event, "core_roche_overflow")
        self.assertAlmostEqual(roche.separation, .11707, places=4)
        self.assertAlmostEqual(stopping_condition(case, star, "contact").separation, .04333)
        self.assertAlmostEqual(stopping_condition(case, star, "thesis").separation, .10833)
        coreless = (0, 1, 1, 0, 0, star[-1])
        self.assertEqual(stopping_condition(case, coreless).event, "inner_mesh_limit")
        with self.assertRaises(ValueError):
            stopping_condition(case, coreless, "roche")

    def check_solver(self, method):
        # Constant radial acceleration gives an analytic state at the crossing.
        eq = (lambda t,r,p,v,w:v, lambda t,r,p,v,w:w,
              lambda t,r,p,v,w:-2, lambda t,r,p,v,w:0)
        def run(end, stop=.8):
            return method(0, stop, *eq, .15, .15, 0, end, 1, 0, -.2, 2, .5, .2, land_on_stop=True)
        cross = (-.2 + np.sqrt(.04+.8))/2
        t,r,p,v,w = run(2)
        np.testing.assert_allclose([t[-1],r[-1],p[-1],v[-1],w[-1]],
                                   [cross,.8,2*cross,-.2-2*cross,2], rtol=1e-12)
        self.assertTrue(np.all(np.diff(t)>0))
        self.assertEqual(run(.19)[0][-1], .19)
        self.assertEqual(len(run(2, 1.01)[0]), 1)

    def test_python_event(self):
        for method in (Dormand_Prince_system_4, RKF_system_4):
            self.check_solver(method)

    def test_compiled_event(self):
        try:
            from common_envelope.ode_integrators import Dormand_Prince_system_4_cython, RKF_system_4_cython
        except ImportError:
            self.skipTest("Cython extension is optional")
        for method in (Dormand_Prince_system_4_cython, RKF_system_4_cython):
            self.check_solver(method)
