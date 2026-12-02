import importlib
import tempfile
import unittest
from pathlib import Path
from unittest.mock import patch

import numpy as np
from scipy.integrate import simpson, trapezoid

import rampy as rp
from rampy.maps import maps, peak, read_horiba, read_renishaw


ROOT = Path(__file__).resolve().parents[1]


class TestMaps(unittest.TestCase):
    def setUp(self):
        self.directory = tempfile.TemporaryDirectory()
        self.addCleanup(self.directory.cleanup)
        self.path = Path(self.directory.name) / "map.txt"

    def write_map(self, text):
        self.path.write_text(text)
        return self.path

    def test_renishaw_with_and_without_header(self):
        rows = (
            "-2\t0.5\t300\t10\n"
            "-2\t0.5\t200\t20\n"
            "-2\t0.5\t100\t30\n"
            "1\t2.5\t300\t40\n"
            "1\t2.5\t200\t50\n"
            "1\t2.5\t100\t60\n"
        )
        with tempfile.TemporaryDirectory() as directory:
            for header in ("", "X\tY\tRaman shift\tIntensity\n",
                           "X_position\tY_position\tRaman shift\tIntensity\n"):
                with self.subTest(header=bool(header)):
                    path = Path(directory) / "map.txt"
                    path.write_text(header + rows)
                    result = maps(path, spectrometer_type="renishaw")

                    np.testing.assert_array_equal(result.X, [-2, 1])
                    np.testing.assert_array_equal(result.Y, [0.5, 2.5])
                    np.testing.assert_array_equal(result.w, [100, 200, 300])
                    np.testing.assert_array_equal(result.I, [[30, 60], [20, 50], [10, 40]])

    def test_notebook_renishaw_map_and_processing(self):
        path = ROOT / "docs" / "notebooks" / "data" / "4338-NDC1-(31)_4X4.txt"
        result = maps(path, spectrometer_type="renishaw")

        self.assertEqual(result.I.shape, (997, 196))
        np.testing.assert_allclose([result.X[0], result.Y[0], result.X[-1], result.Y[-1]],
                                   [-2, -2, 1.9, 1.9])
        np.testing.assert_allclose(result.w[[0, -1]], [1310.41, 2825.97])
        np.testing.assert_allclose(result.I[[0, -1], 0], [5359.32, 6407.47])
        np.testing.assert_allclose(result.I[[0, -1], -1], [5263.49, 6361.66])
        self.assertTrue(np.all(np.diff(result.w) > 0))

        baseline_regions = np.array([[1300, 1350], [2000, 2400], [2800, 2850]])
        result.background(baseline_regions, method="poly", polynomial_order=2)
        np.testing.assert_allclose(result.I_corrected + result.I_background, result.I)
        result.normalise(result.I_corrected, method="area")
        np.testing.assert_allclose(simpson(result.I_normalised, x=result.w, axis=0), 1)

        region = np.array([[2600, 2850]])
        selected = (result.w > 2600) & (result.w < 2850)
        signal = result.I_normalised[selected, :]
        result.centroid(result.I_normalised, region)
        result.intensity(result.I_normalised * 1000, region)
        np.testing.assert_allclose(result.centroid_position,
                                   np.sum(signal * result.w[selected, None], axis=0)
                                   / np.sum(signal, axis=0))
        np.testing.assert_allclose(result.I_max, np.max(signal * 1000, axis=0))

        regions = np.array([[1500, 1600], [2600, 2850]])
        result.intensity_ratio(result.I_normalised, regions)
        first = (result.w > 1500) & (result.w < 1600)
        np.testing.assert_allclose(result.I_ratio,
                                   np.max(result.I_normalised[first], axis=0)
                                   / np.max(signal, axis=0))
        result.area_ratio(result.I_normalised, regions)
        np.testing.assert_allclose(result.A_ratio,
                                   trapezoid(result.I_normalised[first], x=result.w[first], axis=0)
                                   / trapezoid(signal, x=result.w[selected], axis=0))

    def test_horiba_fixture(self):
        result = maps(ROOT / "tests" / "map_test.txt", spectrometer_type="horiba")

        self.assertEqual(result.I.shape, (1024, 1681))
        np.testing.assert_array_equal([result.X[0], result.Y[0], result.X[-1], result.Y[-1]],
                                      [-100, -100, 100, 100])
        np.testing.assert_allclose(result.w[[0, -1]], [2039.21, 3581.38])
        np.testing.assert_array_equal(result.I[[0, -1], 0], [480, 462])
        np.testing.assert_array_equal(result.I[[0, -1], -1], [418, 448])
        self.assertTrue(np.all(np.diff(result.w) > 0))

    def test_horiba_line_map(self):
        data = "\t300\t200\t100\n1\t10\t20\t30\n2\t40\t50\t60\n"
        with tempfile.TemporaryDirectory() as directory:
            path = Path(directory) / "line.txt"
            path.write_text(data)
            result = maps(path, spectrometer_type="horiba", map_type="1D")

        np.testing.assert_array_equal(result.X, [1, 2])
        np.testing.assert_array_equal(result.w, [100, 200, 300])
        np.testing.assert_array_equal(result.I, [[30, 60], [20, 50], [10, 40]])

    def test_renishaw_blank_lines_and_single_position(self):
        path = self.write_map(
            "\n#Position X\t#Position Y\tShift\tIntensity\n\n1\t2\t200\t4\n1\t2\t100\t3\n"
        )
        x, y, w, intensities = read_renishaw(path)
        np.testing.assert_array_equal(x, [1])
        np.testing.assert_array_equal(y, [2])
        np.testing.assert_array_equal(w, [200, 100])
        np.testing.assert_array_equal(intensities, [[4], [3]])
        result = maps(path, spectrometer_type="renishaw")
        np.testing.assert_array_equal(result.w, [100, 200])
        np.testing.assert_array_equal(result.I, [[3], [4]])

    def test_invalid_renishaw_data(self):
        cases = {
            "empty": "",
            "bad first data row": "0\t0\t100\tbad\n0\t0\t200\t2\n",
            "bad later row": "0\t0\t100\t1\n0\t0\t200\tbad\n",
            "incomplete spectrum": "0\t0\t100\t1\n0\t0\t200\t2\n1\t0\t100\t3\n",
            "different axis": "0\t0\t100\t1\n0\t0\t200\t2\n1\t0\t100\t3\n1\t0\t250\t4\n",
            "slightly different axis": "0\t0\t100\t1\n0\t0\t200\t2\n1\t0\t100\t3\n1\t0\t200.00000001\t4\n",
            "nonmonotonic axis": "0\t0\t100\t1\n0\t0\t300\t2\n0\t0\t200\t3\n",
            "nonfinite": "0\t0\t100\t1\n0\t0\t200\tinf\n",
        }
        for label, text in cases.items():
            with self.subTest(case=label):
                with self.assertRaisesRegex(ValueError, ".+"):
                    read_renishaw(self.write_map(text))

    def test_invalid_horiba_and_spectrometer(self):
        for text in ("\t100\t100\n1\t2\t3\n", "\t100\t200\n1\t2\tbad\n",
                     "\t100\t200\n1\t2\n"):
            with self.subTest(text=text):
                with self.assertRaisesRegex(ValueError, ".+"):
                    read_horiba(self.write_map(text), map_type="1D")
        with self.assertRaisesRegex(ValueError, "spectrometer"):
            maps(self.path, spectrometer_type="unknown")
        with self.assertRaisesRegex(ValueError, "spectrometer"):
            maps(self.path, spectrometer_type="renishaw", map_type="1D")

    def test_background_normalise_smooth_and_despike(self):
        x = np.arange(101, dtype=float)
        baseline = 2 + 0.5 * x
        signal = baseline.copy()
        signal[50] += 100
        rows = ["\t" + "\t".join(str(v) for v in x)]
        rows.append("0\t" + "\t".join(str(v) for v in signal))
        rows.append("1\t" + "\t".join(str(v) for v in baseline))
        path = self.write_map("\n".join(rows) + "\n")
        result = maps(path, map_type="1D")
        result.background(np.array([[-1, 40], [60, 101]]), polynomial_order=1)
        np.testing.assert_allclose(result.I_background[:, 0], baseline, atol=1e-10)
        np.testing.assert_allclose(result.I_corrected[50], [100, 0], atol=1e-10)
        result.smooth(result.I, method="savgol", window_length=5, polyorder=2)
        np.testing.assert_allclose(result.y_smoothed[:, 0],
                                   rp.smooth(x, signal, method="savgol", window_length=5,
                                             polyorder=2))
        for neigh in (4, 5):
            with self.subTest(neigh=neigh):
                cleaned = maps(path, map_type="1D", despiking=True, neigh=neigh)
                self.assertEqual(cleaned.I.shape, (101, 2))
                np.testing.assert_allclose(cleaned.I[:, 0], rp.despiking(x, signal, neigh=neigh))
                np.testing.assert_allclose(cleaned.I[:, 1], baseline)
                self.assertLess(cleaned.I[50, 0], result.I[50, 0])
        with patch.object(rp, "despiking", return_value=np.full(101, np.nan)):
            with self.assertRaisesRegex(ValueError, "Despiked spectra"):
                maps(path, map_type="1D", despiking=True)

    def test_integer_inputs_preserve_fractional_results(self):
        path = self.write_map("\t100\t200\t300\t400\n0\t1\t2\t3\t5\n1\t4\t3\t2\t1\n")
        result = maps(path, map_type="1D")
        result.normalise(result.I)
        np.testing.assert_allclose(result.I_normalised[:, 0], [0.2, 0.4, 0.6, 1])
        result.centroid(result.I, [[0, 500]])
        np.testing.assert_allclose(result.centroid_position[0], 3400 / 11)
        result.intensity(result.I / 2, [[0, 500]])
        np.testing.assert_allclose(result.I_max, [2.5, 2])
        result.area(result.I, [[0, 500]])
        np.testing.assert_allclose(result.A, [800, 750])
        result.area(-result.I, [[0, 500]])
        np.testing.assert_allclose(result.A, [-800, -750])
        result.intensity_ratio(result.I, np.array([[0, 250], [250, 500]]))
        np.testing.assert_allclose(result.I_ratio, [0.4, 2])
        result.area_ratio(result.I, np.array([[0, 250], [250, 500]]))
        np.testing.assert_allclose(result.A_ratio, [3 / 8, 7 / 3])
        result.smooth(result.I, method="savgol", window_length=3, polyorder=1)
        self.assertFalse(np.all(result.y_smoothed[:, 0] == result.y_smoothed[:, 0].astype(int)))

    def test_undefined_calculations_and_invalid_shapes(self):
        path = self.write_map("\t100\t200\t300\t400\n0\t1\t2\t3\t4\n")
        result = maps(path, map_type="1D")
        zeros = np.zeros_like(result.I)
        for method in ("intensity", "area", "minmax"):
            with self.subTest(method=method):
                with self.assertRaisesRegex(ValueError, "zero"):
                    result.normalise(zeros, method=method)
        for method in (result.centroid, result.intensity_ratio, result.area_ratio):
            roi = [[0, 500]] if method == result.centroid else [[0, 250], [250, 500]]
            with self.subTest(method=method.__name__):
                with self.assertRaisesRegex(ValueError, "zero"):
                    method(zeros, np.array(roi))
        with self.assertRaisesRegex(ValueError, "shape"):
            result.normalise(np.ones((4, 2)))
        with self.assertRaisesRegex(ValueError, "[Rr]egion"):
            result.intensity(result.I, [[500, 600]])

    def test_processing_failure_does_not_replace_previous_results(self):
        path = self.write_map("\t100\t200\t300\t400\n0\t1\t2\t3\t4\n1\t4\t3\t2\t1\n")
        result = maps(path, map_type="1D")
        result.intensity_ratio(result.I, [[0, 250], [250, 500]])
        previous = result.I_ratio.copy()
        signal = result.I.astype(float)
        signal[2:, 1] = 0
        with self.assertRaisesRegex(ValueError, "spectrum 1.*zero"):
            result.intensity_ratio(signal, [[0, 250], [250, 500]])
        np.testing.assert_array_equal(result.I_ratio, previous)

    def test_peak_models_and_coordinate_grid(self):
        x = np.array([1, 0, 1, 0])
        y = np.array([0, 1, 1, 0])
        w = np.linspace(-5, 5, 101)
        amplitudes = np.array([4, 5, 6, 7])
        for name, shape in (("gauss", rp.gaussian), ("lorenz", rp.lorentzian)):
            with self.subTest(model=name):
                spectra = np.column_stack([shape(w, a, 0.2, 1.1) + 2 + 0.1 * w
                                           for a in amplitudes])
                params, grid = peak(x, y, w, spectra, name, [0, len(w)], 5, 0, 1, 2, 0.1)
                self.assertEqual(params.shape, (4, 5))
                self.assertEqual(grid.shape, (2, 2, 5))
                np.testing.assert_allclose(params[:, 0], amplitudes, atol=1e-5)
                np.testing.assert_allclose(params[:, 1:], np.tile([0.2, 1.1, 2, 0.1], (4, 1)),
                                           atol=1e-5)
                np.testing.assert_allclose(grid[:, :, 0], [[7, 4], [5, 6]], atol=1e-5)

    def test_peak_invalid_grid_and_fit_failure(self):
        x = np.array([0, 1])
        y = np.array([0, 1])
        w = np.linspace(-5, 5, 20)
        signal = np.column_stack([rp.gaussian(w, 4, 0, 1) + 1] * 2)
        with self.assertRaisesRegex(ValueError, "grid"):
            peak(x, y, w, signal, "gauss", [0, 20], 4, 0, 1, 1, 0)
        with self.assertRaisesRegex(ValueError, "function"):
            peak(x, np.array([0, 0]), w, signal, "invalid", [0, 20], 4, 0, 1, 1, 0)
        with self.assertRaisesRegex(ValueError, "Xrange"):
            peak(x, np.array([0, 0]), w, signal, "gauss", None, 4, 0, 1, 1, 0)
        with self.assertRaisesRegex(ValueError, "half-width"):
            peak(x, np.array([0, 0]), w, signal, "gauss", [0, 20], 4, 0, 0, 1, 0)
        module = importlib.import_module("rampy.maps")
        with patch.object(module, "curve_fit", side_effect=RuntimeError("no convergence")):
            with self.assertRaisesRegex(RuntimeError, "spectrum 0"):
                peak(x, np.array([0, 0]), w, signal, "gauss", [0, 20], 4, 0, 1, 1, 0)

    def test_peak_single_position(self):
        w = np.linspace(5, -5, 101)
        spectrum = (rp.gaussian(w, 4, 0.2, 1.1) + 2 + 0.1 * w)[:, None]
        params, grid = peak([3], [-2], w, spectrum, "gauss", [0, len(w)], 4, 0, 1, 2, 0)
        np.testing.assert_allclose(params[0], [4, 0.2, 1.1, 2, 0.1], atol=1e-5)
        self.assertEqual(grid.shape, (1, 1, 5))
        np.testing.assert_array_equal(grid[0, 0], params[0])


if __name__ == "__main__":
    unittest.main()
