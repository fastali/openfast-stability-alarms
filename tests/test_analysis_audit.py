import unittest
import numpy as np
from analysis_pipeline import demod
import analysis_pipeline as post


class AuditRegressions(unittest.TestCase):
    def test_fractional_cycle_with_trend_and_unknown_phase(self):
        t = np.linspace(-1, 1, 150)
        phase = 2*np.pi*(1.12*t + .09*t*t)
        tone = (2 + 3*t + .013*np.cos(phase + .37))[:, None]
        self.assertAlmostEqual(abs(demod(tone, phase)[0]), .013, places=9)
        self.assertAlmostEqual(abs(demod(tone, phase + 2.7)[0]), .013, places=9)

    def test_incomplete_and_duplicate_windows_are_rejected(self):
        for windows in ([(0, 1), (2, 1)], [(0, 1), (0, 1), (1, 1)]):
            with self.subTest(windows=windows), self.assertRaises(ValueError):
                post.run_summary(windows, healthy=True, expected_windows=3)

    def test_healthy_run_has_no_fault_detection_or_censor_count(self):
        windows = list(enumerate([0, 1, 1, 0, 1]))
        healthy = post.run_summary(windows, healthy=True, expected_windows=5)
        self.assertEqual(healthy, (2, 120))
        fault = post.run_summary(list(enumerate([1, 1, 0, 0, 1])), healthy=False, expected_windows=5)
        self.assertEqual(fault, (1, 180))

    def test_zero_event_bound_is_not_degenerate(self):
        lo, hi = post.boundary_limits(np.zeros(12), np.zeros(12))
        self.assertEqual(lo, 0)
        self.assertAlmostEqual(hi, .22092219194555585)
        lo, hi = post.boundary_limits(np.ones(12), np.ones(12))
        self.assertAlmostEqual(lo, 1-.22092219194555585)
        self.assertEqual(hi, 1)
        self.assertEqual(post.boundary_limits(np.zeros(12), np.ones(12)), (None, None))

    def test_telemetry_quantized_at_one_hz_and_uses_no_late_sample(self):
        rpm = np.full(40*61, 9.06)
        changed = rpm.copy(); changed[60*40:] = 123
        p, r = post.telemetry_phase(rpm, 243, sigma=0)
        q, _ = post.telemetry_phase(changed, 243, sigma=0)
        np.testing.assert_array_equal(r[:60], np.full(60, 9.1))
        np.testing.assert_array_equal(p[:60*40], q[:60*40])
        np.testing.assert_allclose(np.diff(p[:60*40]), 9.1*2*np.pi/(60*40), atol=1e-13)

    def test_threshold_fit_reports_actual_calibration_exceedances(self):
        values = [dict(rms=float(i), mean_rpm=8., split='calibration', mass_kg=0) for i in range(80)]
        fit = post.fit_threshold(values, 'rms', 'fixed')
        self.assertEqual((fit['threshold'], fit['windows'], fit['exceeds']), (76., 80, 3))
        with self.assertRaises(ValueError):
            post.fit_threshold([], 'rms', 'fixed')


if __name__ == '__main__':
    unittest.main()
