import unittest
from verified_target_triage import (
    compute_atom_sasa,
    compute_heavy_atom_rmsd,
    fmt_minus,
    haldane_or_ci95,
    nowrap_ci,
    score_complex_vina_empirical,
)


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

    def test_3d_rmsd_and_vina_empirical_score(self):
        rmsd = compute_heavy_atom_rmsd([(0.0, 0.0, 0.0), (1.0, 0.0, 0.0)], [(0.0, 0.0, 0.0), (1.0, 1.0, 0.0)])
        self.assertAlmostEqual(rmsd, 0.7071, places=3)
        rec = [{"chain": "A", "resn": "ASP", "resi": "100", "element": "O", "x": 0.0, "y": 0.0, "z": 0.0}]
        lig = [{"element": "N", "x": 2.9, "y": 0.0, "z": 0.0}]
        sc = score_complex_vina_empirical(rec, lig, n_rotatable=2)
        self.assertLess(sc["delta_g_kcal_mol"], 0.0)


if __name__ == "__main__":
    unittest.main()
