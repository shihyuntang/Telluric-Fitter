"""Run with unittest after building the FittingUtilities extension."""
import unittest

import numpy as np

import DataStructures
import FittingUtilities


class RebinTests(unittest.TestCase):
    def test_linear_flux_on_irregular_bins(self):
        wave = np.linspace(1500, 1510, 1001)
        grid = 1501 + 8 * np.linspace(0, 1, 81) ** 1.2
        edges = np.r_[1.5 * grid[0] - 0.5 * grid[1],
                      (grid[:-1] + grid[1:]) / 2,
                      1.5 * grid[-1] - 0.5 * grid[-2]]
        expected = 1 + 0.1 * ((edges[:-1] + edges[1:]) / 2 - 1500)
        result = FittingUtilities.rebin_spec(wave, 1 + 0.1 * (wave - 1500), grid)
        np.testing.assert_allclose(result, expected, rtol=1e-12, atol=1e-12)

    def test_legacy_taper(self):
        wave = np.linspace(1500, 1510, 1001)
        grid = np.linspace(1499.99, 1510.01, 251)
        result = FittingUtilities.rebin_spec(wave, np.ones(wave.size), grid)
        # Reference values from pysynphot 2.0.0 with force='taper'.
        np.testing.assert_allclose(result[[0, -1]],
                                   [0.37524866933475637, 0.37525032716569257],
                                   rtol=1e-10, atol=1e-10)
        np.testing.assert_allclose(result[1:-1], 1, rtol=1e-12, atol=1e-12)

    def test_rebin_data_preserves_endpoint_override(self):
        wave = np.linspace(1500, 1510, 1001)
        data = DataStructures.xypoint(x=wave, y=1 + 0.1 * (wave - 1500))
        grid = np.linspace(1501, 1509, 81)
        result = FittingUtilities.RebinData(data, grid)
        np.testing.assert_array_equal(result.x, grid)
        np.testing.assert_array_equal(result.y[[0, -1]], data.y[[100, 900]])

    def test_direct_rebin_matches_synphot(self):
        wave = 1500 + 10 * np.linspace(0, 1, 1001) ** 1.1
        line = 1 - 0.9 * np.exp(-((wave - 1504.2) / 0.047) ** 2)
        data = DataStructures.xypoint(
            x=wave, y=line, cont=1 + (wave - 1500) / 100,
            err=0.01 + np.sqrt(line) / 100
        )
        grids = (1500 + 10 * np.linspace(0, 1, 413) ** 1.3,
                 np.linspace(1499.99, 1510.01, 413))
        for grid in grids:
            with self.subTest(first_wavelength=grid[0]):
                result = FittingUtilities.RebinData(data, grid)
                endpoints = [np.argmin(abs(wave - grid[0])),
                             np.argmin(abs(wave - grid[-1]))]
                for name in ('y', 'cont', 'err'):
                    values = getattr(data, name)
                    expected = FittingUtilities.rebin_spec(wave, values, grid)
                    expected[[0, -1]] = values[endpoints]
                    np.testing.assert_array_equal(getattr(result, name), expected)
                np.testing.assert_array_equal(FittingUtilities.RebinFlux(data, grid), result.y)


if __name__ == '__main__':
    unittest.main()
