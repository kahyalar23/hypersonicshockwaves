import math
import unittest

from src.shock import bow_shock, expansion_fan, normal_shock, oblique_shock


class NormalShockTests(unittest.TestCase):
    def test_mach_10_reference_values(self):
        result = normal_shock(10)

        self.assertAlmostEqual(result["mach_after"], 0.388, places=3)
        self.assertAlmostEqual(result["pressure_ratio"], 116.5, places=1)
        self.assertAlmostEqual(result["density_ratio"], 5.714, places=3)
        self.assertAlmostEqual(result["temperature_ratio"], 20.387, places=3)

    def test_rejects_subsonic_input(self):
        with self.assertRaises(ValueError):
            normal_shock(1.0)

    def test_rejects_invalid_gamma(self):
        with self.assertRaises(ValueError):
            normal_shock(5, gamma=1.0)


class ObliqueShockTests(unittest.TestCase):
    def test_weak_solution_at_mach_10(self):
        result = oblique_shock(10, 20)

        self.assertAlmostEqual(result["shock_angle_deg"], 25.82, places=2)
        self.assertGreater(result["mach_after"], 1)
        self.assertAlmostEqual(result["deflection_angle_deg"], 20, places=2)

    def test_rejects_shock_angle_below_mach_angle(self):
        with self.assertRaises(ValueError):
            oblique_shock(5, 5, angle_type="shock")

    def test_rejects_detached_solution(self):
        with self.assertRaises(ValueError):
            oblique_shock(2, 30)


class ExpansionTests(unittest.TestCase):
    def test_expansion_speeds_up_and_cools_flow(self):
        result = expansion_fan(5, 10)

        self.assertAlmostEqual(result["mach_after"], 6.297, places=3)
        self.assertLess(result["pressure_ratio"], 1)
        self.assertLess(result["temperature_ratio"], 1)


class BowShockTests(unittest.TestCase):
    def test_scales_with_nose_radius(self):
        small = bow_shock(7.6, 1)
        large = bow_shock(7.6, 6)

        self.assertAlmostEqual(
            large.standoff_distance,
            6 * small.standoff_distance,
            places=10,
        )
        self.assertTrue(math.isfinite(large.pitot_pressure_ratio))

    def test_rejects_non_positive_radius(self):
        with self.assertRaises(ValueError):
            bow_shock(7.6, 0)


if __name__ == "__main__":
    unittest.main()
