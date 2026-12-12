"""Проверка воспроизводимости исходной модели бака."""
import unittest

import numpy as np

from src.tank_pressure import simulate


class TankTest(unittest.TestCase):
    def test_time_series(self):
        time, pressure, flow, velocity = simulate()
        self.assertEqual(len(time), 311)
        for series in (pressure, flow, velocity):
            self.assertEqual(len(time), len(series))
            self.assertTrue(np.all(np.isfinite(series)))
        np.testing.assert_allclose(np.diff(time), 0.01)
        self.assertTrue(np.all(np.diff(pressure) < 0))
        self.assertTrue(np.all(flow > 0))
        self.assertAlmostEqual(velocity[0], 0.0)

    def test_reference_values(self):
        _, pressure, flow, velocity = simulate()
        self.assertAlmostEqual(pressure[0], 189.332898, places=5)
        self.assertAlmostEqual(flow[0], 938.985802, places=5)
        self.assertAlmostEqual(velocity[-1], 462.971485, places=5)
        self.assertEqual(np.flatnonzero(pressure <= 1)[0], 96)
        self.assertLessEqual(pressure[-1], 1e-5)
