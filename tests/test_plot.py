import os
import tempfile
import unittest

os.environ.setdefault("MPLBACKEND", "Agg")

from src.plot import plot_bow_shock_shape, plot_mach_cones
from src.shock import bow_shock


class PlotTests(unittest.TestCase):
    def test_bow_shock_plot_is_saved(self):
        with tempfile.TemporaryDirectory() as directory:
            output = os.path.join(directory, "bow-shock.png")
            result = bow_shock(7.6, 6)

            figure = plot_bow_shock_shape(result, save_path=output)

            self.assertTrue(os.path.isfile(output))
            self.assertGreater(os.path.getsize(output), 0)
            self.assertIsNotNone(figure)

    def test_single_mach_cone_is_supported(self):
        figure = plot_mach_cones((5,))

        self.assertEqual(len(figure.axes), 1)


if __name__ == "__main__":
    unittest.main()
