import unittest
from verified_target_triage import compute_atom_sasa, fmt_minus, haldane_or_ci95, nowrap_ci


class TestVerifiedTargetTriage(unittest.TestCase):
    def test_isolated_carbon_sasa(self):
        # 4 * pi * (1.70 + 1.40)^2 = 120.7628 A^2
        res = compute_atom_sasa([0], [(0.0, 0.0, 0.0)], ["C"])
        self.assertAlmostEqual(res[0], 120.763, delta=0.1)

    def test_haldane_or_ci95(self):
        or_val, lo, hi = haldane_or_ci95(12, 24, 6, 60)
        self.assertGreater(or_val, 4.5)
        self.assertLess(lo, or_val)
        self.assertGreater(hi, or_val)

    def test_typography_helpers(self):
        self.assertIn("\u2212", fmt_minus(-0.42))
        self.assertIn("white-space:nowrap", nowrap_ci(1.05, 2.85))


if __name__ == "__main__":
    unittest.main()
