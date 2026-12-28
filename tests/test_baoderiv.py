import sys
import unittest
from fractions import Fraction as F
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent.parent))
from baoderiv_lab import core as c  # noqa: E402


class TestFlatness(unittest.TestCase):
    def test_headline_pull(self):
        self.assertEqual(c.pull(F(117, 100), F(13, 100)), F(17, 13))

    def test_curvature_product(self):
        self.assertEqual(c.curvature_product(F(117, 100)), F(3689, 10000))
        self.assertEqual(c.curvature_product(F(1)), F(0))

    def test_omega_k_degeneracy(self):
        # Halving x quadruples implied Omega_k at fixed R.
        r = F(117, 100)
        self.assertEqual(c.omega_k(r, F(1, 2)), 4 * c.omega_k(r, F(1)))

    def test_ratio_roundtrip(self):
        self.assertAlmostEqual(c.ratio_from_curvature(0.0, 0.75), 1.0)
        self.assertAlmostEqual(
            c.ratio_from_curvature(float(c.omega_k(F(117, 100), F(3, 4))), 0.75),
            1.17, places=12)


class TestBinSlope(unittest.TestCase):
    def test_secant_bias(self):
        self.assertEqual(c.secant_bias_cubic(F(1), F(2, 5)), F(1, 25))
        self.assertEqual(c.secant_bias_cubic(F(0), F(4, 5)), F(0))

    def test_secant_bias_quadratic_in_width(self):
        self.assertEqual(c.secant_bias_cubic(F(3), F(2, 5)),
                         4 * c.secant_bias_cubic(F(3), F(1, 5)))

    def test_offset_bias(self):
        self.assertEqual(c.slope_at_offset(F(20), F(-2), F(1, 20)), F(199, 10))

    def test_taylor_error(self):
        self.assertEqual(c.taylor_extrapolation_error(F(-2), F(1, 2)), F(-1, 4))


class TestMoment(unittest.TestCase):
    def test_uniform_variance(self):
        self.assertEqual(c.uniform_bin_variance(F(2, 5)), F(1, 75))

    def test_shift(self):
        self.assertEqual(c.weighted_mean_shift(F(2), F(1, 75)), F(2, 75))
        self.assertEqual(c.weighted_mean_shift(F(0), F(1, 75)), F(0))

    def test_position_bias(self):
        self.assertEqual(c.moment_position_bias(F(20), F(1), F(1, 300)),
                         F(1, 15))


class TestDerived(unittest.TestCase):
    def test_dv_log_derivative(self):
        dv = c.dv_log_derivative(F(1, 2), F(13), F(20), F(22), F(-8))
        self.assertEqual(dv, F(2, 3) + F(40, 39) - F(4, 33))

    def test_dv_frozen_distances(self):
        # Both slopes zero: only the 1/(3z) geometry term survives.
        self.assertEqual(
            c.dv_log_derivative(F(1, 2), F(13), F(0), F(22), F(0)), F(2, 3))

    def test_ap_log_derivative(self):
        self.assertEqual(c.ap_log_derivative(F(13), F(20), F(22), F(-8)),
                         F(20, 13) + F(4, 11))


class TestInformation(unittest.TestCase):
    def test_area(self):
        self.assertEqual(c.area_factor(F(1, 2)), F(2, 3))
        self.assertEqual(c.determinant_factor(F(1, 2)), F(9, 4))
        self.assertAlmostEqual(c.isotropic_sigma_factor(F(1, 2)),
                               0.816496580927726)

    def test_no_gain(self):
        self.assertEqual(c.area_factor(F(0)), F(1))


class TestCorrelation(unittest.TestCase):
    def test_anticorrelation(self):
        self.assertEqual(c.sum_variance_factor(F(-1, 2)), F(1))
        self.assertEqual(c.diff_variance_factor(F(-1, 2)), F(3))
        self.assertEqual(c.det_factor_rho(F(-1, 2)), F(3, 4))

    def test_independent(self):
        self.assertEqual(c.sum_variance_factor(F(0)), F(2))
        self.assertEqual(c.det_factor_rho(F(0)), F(1))


class TestManySlopes(unittest.TestCase):
    def test_reduced_chi2(self):
        self.assertEqual(c.reduced_chi2(F(141, 10), 10), F(141, 100))

    def test_expected_beyond(self):
        self.assertAlmostEqual(c.expected_beyond(10, 0.0455), 0.455)

    def test_prob_at_least_two(self):
        p = c.prob_at_least_k_beyond(10, 2, 0.0455)
        self.assertTrue(0.06 < p < 0.08)


class TestPrecision(unittest.TestCase):
    def test_snr(self):
        self.assertEqual(c.slope_snr(F(8, 100)), F(25, 2))
        self.assertEqual(c.slope_snr(F(53, 100)), F(100, 53))

    def test_combine(self):
        one = c.combine_frac_errors([F(1, 10)])
        self.assertAlmostEqual(one, 0.1)
        two = c.combine_frac_errors([F(1, 10), F(1, 10)])
        self.assertAlmostEqual(two, 0.1 / 2 ** 0.5)

    def test_census(self):
        cells, near = c.census_curvature(
            [F(i, 4) for i in range(1, 9)],
            [F(104, 100), F(117, 100), F(130, 100)])
        self.assertEqual(len(cells), 24)
        self.assertTrue(0 <= near <= 24)


if __name__ == "__main__":
    unittest.main()
