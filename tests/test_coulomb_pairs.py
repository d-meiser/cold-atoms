"""Regression checks for additive, single-charge Coulomb impulses."""
import unittest

import numpy as np

import coldatoms_lib


class TestCoulombPairs(unittest.TestCase):
    def test_against_ordered_sum(self):
        rng = np.random.RandomState(105)
        for n in (1, 2, 3, 10, 100):
            x = rng.normal(size=(n, 3))
            for q, dt, delta in ((1., .01, 0.), (-2., -.1, .25), (0., .1, .5)):
                initial = rng.normal(size=x.shape)
                expected = initial.copy()
                actual = initial.copy()
                for i in range(n):
                    for j in range(n):
                        if i != j:
                            r = x[i] - x[j]
                            expected[i] += q*q*dt*1.7*r / (np.dot(r, r) + delta)**1.5
                coldatoms_lib.coulomb_force(x, q, dt, delta, 1.7, actual)
                np.testing.assert_allclose(actual, expected, rtol=1e-12, atol=1e-12)
                np.testing.assert_allclose((actual-initial).sum(axis=0), 0., atol=1e-12)

    def test_softened_coincidence(self):
        x = np.array([[0., 0., 0.], [0., 0., 0.], [1., 0., 0.]])
        f = np.zeros_like(x)
        coldatoms_lib.coulomb_force(x, 1., 1., 3., 1., f)
        np.testing.assert_allclose(f[:, 0], [-.125, -.125, .25])
        np.testing.assert_array_equal(f[:, 1:], 0.)

    def test_per_particle_charges(self):
        x = np.array([[0., 0., 0.], [2., 0., 0.]])
        f = np.ones_like(x)
        coldatoms_lib.coulomb_force_per_particle_charge(
            x, np.array([1., -2.]), 1., 0., 1., f)
        np.testing.assert_allclose(f, [[1.5, 1., 1.], [.5, 1., 1.]])
