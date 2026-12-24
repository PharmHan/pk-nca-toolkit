"""Synthetic tests: no clinical data."""
import math
import unittest

from pknca.steady_state import steady_state_profile


def calc(times=(0, 2, 4), concentrations=(10, 20, 10), **overrides):
    kw = dict(tau_h=4, dose=2, dose_unit="mg", conc_unit="ng/mL")
    kw.update(overrides)
    return steady_state_profile(times, concentrations, **kw)


class SteadyStateTests(unittest.TestCase):
    def test_constant_profile_and_units(self):
        r = calc(concentrations=(100, 100, 100))
        self.assertEqual(r["AUCtau"], 400)
        self.assertEqual(r["Cavg"], 100)
        self.assertEqual(r["CLss/F"], 5)
        equivalent = calc(concentrations=(0.1, 0.1, 0.1),
                          dose=0.002, dose_unit="g", conc_unit="mg/L")
        for name in r:
            self.assertAlmostEqual(equivalent[name], r[name])

    def test_exponential_and_mixed_linear_log(self):
        r = calc(concentrations=(100, 100 * math.exp(-0.4), 100 * math.exp(-0.8)))
        self.assertAlmostEqual(r["AUCtau"], 100 * (1 - math.exp(-0.8)) / 0.2)
        mixed = calc()
        self.assertAlmostEqual(mixed["AUCtau"], 30 + 20 / math.log(2))
        self.assertEqual(mixed["Tmax"], 2)
        near_equal = calc(concentrations=(1.0, 1.000000000001, 1.0))
        self.assertAlmostEqual(near_equal["AUCtau"], 4, places=9)

    def test_unit_concentration_equivalence_and_dose(self):
        a = calc(concentrations=(0.01, 0.02, 0.01), conc_unit="ug/mL",
                 dose=2000, dose_unit="ug")
        b = calc(conc_unit="ug/L")
        for name in a:
            self.assertAlmostEqual(a[name], b[name])

    def test_coverage_missing_duplicates_and_negative(self):
        invalid = [
            ((1, 2, 4), (10, 20, 10)), ((0, 2, 5), (10, 20, 10)),
            ((0, 0, 4), (10, 20, 10)), ((0, 3, 2, 4), (1, 2, 3, 4)),
            ((0, 2, 4), (10, None, 10)), ((0, 2, 4), (10, "", 10)),
            ((0, 2, 4), (10, -1, 10)), ((0, 2, 4), (0, 0, 0)),
            ((0, float("nan"), 4), (10, 20, 10)),
            ((0, 2, 4), (10, float("inf"), 10)), ((0, 4), (10,)),
            ((0,), (10,)), ((0, 2, 4), (1e308, 1e308, 1e308)),
        ]
        for times, conc in invalid:
            with self.subTest(times=times, conc=conc):
                with self.assertRaises(ValueError):
                    calc(times, conc)

    def test_blq_and_method_defined_gap(self):
        with self.assertRaises(ValueError):
            calc(concentrations=("BLQ", 10, 10))
        self.assertEqual(calc(concentrations=("BLQ", 10, 10), blq="zero")["AUCtau"], 30)
        with self.assertRaises(ValueError):
            calc(max_gap_h=1)
        self.assertGreater(calc(max_gap_h=2)["AUCtau"], 0)

    def test_invalid_settings(self):
        for setting in (dict(tau_h=0), dict(tau_h=float("inf")), dict(dose=0),
                        dict(dose_unit="tablet"), dict(conc_unit="mg"),
                        dict(max_gap_h=-1), dict(blq="guess")):
            with self.subTest(setting=setting):
                with self.assertRaises(ValueError):
                    calc(**setting)


if __name__ == "__main__":
    unittest.main()
