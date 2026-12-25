import gzip
import io
import os
import tempfile
import unittest
from pathlib import Path

import numpy as np

import rampy as rp

SAMPLE_DATA_TSV = (
    "-2\t-2\t2825.97\t6407.47\n"
    "-2\t-2\t2824.6\t6416.63\n"
    "-1\t-2\t2825.97\t5100.25\n"
    "-1\t-2\t2824.6\t5200.50\n"
)

SAMPLE_DATA_CSV = SAMPLE_DATA_TSV.replace("\t", ",")


class _NonSeekableTextStream:
    """Minimal non-seekable text stream wrapper for regression testing."""

    def __init__(self, text):
        self._buf = io.StringIO(text)

    def readline(self):
        return self._buf.readline()

    def read(self):
        return self._buf.read()

    def seekable(self):
        return False


class TestMaps(unittest.TestCase):

    def _assert_sample_map(self, X, Y, lambdas, intensities):
        np.testing.assert_allclose(X, [-2.0, -1.0])
        np.testing.assert_allclose(Y, [-2.0, -2.0])
        np.testing.assert_allclose(lambdas, [2825.97, 2824.6])
        np.testing.assert_allclose(
            intensities,
            [[6407.47, 5100.25], [6416.63, 5200.50]],
        )
        for arr in (X, Y, lambdas, intensities):
            self.assertTrue(np.issubdtype(arr.dtype, np.number))

    def test_read_renishaw_headerless_and_headers_match(self):
        variants = [
            SAMPLE_DATA_TSV,
            "\ufeff" + SAMPLE_DATA_TSV,
            "#X\t#Y\t#Wave\t#Intensity\n" + SAMPLE_DATA_TSV,
            "X\tY\tWave\tIntensity\n" + SAMPLE_DATA_TSV,
            "0\t1\tWave\tIntensity\n" + SAMPLE_DATA_TSV,
            "# Renishaw WiRE export, 532nm\n#X\t#Y\t#Wave\t#Intensity\n" + SAMPLE_DATA_TSV,
            "\n#X\t#Y\t#Wave\t#Intensity\n" + SAMPLE_DATA_TSV,
            "\ufeff#X\t#Y\t#Wave\t#Intensity\n" + SAMPLE_DATA_TSV,
            SAMPLE_DATA_CSV,
            "X,Y,Wave,Intensity\n" + SAMPLE_DATA_CSV,
            "# Renishaw WiRE export, 532nm\nX,Y,Wave,Intensity\n" + SAMPLE_DATA_CSV,
        ]
        with tempfile.TemporaryDirectory() as tmpdir:
            for idx, content in enumerate(variants):
                path = Path(tmpdir) / f"map_{idx}.txt"
                path.write_text(content, encoding="utf-8")
                X, Y, w, I = rp.read_renishaw(str(path))
                self._assert_sample_map(X, Y, w, I)

    def test_read_renishaw_latin1_header_gzip_and_pathlib(self):
        with tempfile.TemporaryDirectory() as tmpdir:
            path = Path(tmpdir) / "latin1_header.txt"
            raw = b"X (\xb5m)\tY (\xb5m)\tWave (cm-1)\tIntensity\n" + SAMPLE_DATA_TSV.encode("ascii")
            path.write_bytes(raw)
            X, Y, w, I = rp.read_renishaw(path)
            self._assert_sample_map(X, Y, w, I)

            gz_path = Path(tmpdir) / "headed_map.txt.gz"
            with gzip.open(gz_path, "wt", encoding="utf-8") as handle:
                handle.write("#X\t#Y\t#Wave\t#Intensity\n" + SAMPLE_DATA_TSV)
            X_gz, Y_gz, w_gz, I_gz = rp.read_renishaw(gz_path)
            self._assert_sample_map(X_gz, Y_gz, w_gz, I_gz)

    def test_read_renishaw_streams_and_maps_class(self):
        text = "#X\t#Y\t#Wave\t#Intensity\n" + SAMPLE_DATA_TSV
        self._assert_sample_map(*rp.read_renishaw(io.StringIO(text)))
        self._assert_sample_map(*rp.read_renishaw(io.StringIO("\ufeff" + SAMPLE_DATA_TSV)))
        self._assert_sample_map(*rp.read_renishaw(io.BytesIO(text.encode("utf-8"))))
        self._assert_sample_map(
            *rp.read_renishaw(io.BytesIO(b"\xef\xbb\xbf" + SAMPLE_DATA_TSV.encode("utf-8")))
        )
        self._assert_sample_map(*rp.read_renishaw(_NonSeekableTextStream(text)))

        with tempfile.TemporaryDirectory() as tmpdir:
            for name, content in (
                ("headerless.txt", SAMPLE_DATA_TSV),
                ("headed.txt", text),
            ):
                path = os.path.join(tmpdir, name)
                with open(path, "w", encoding="utf-8") as handle:
                    handle.write(content)
                m = rp.maps(path, spectrometer_type="renishaw")
                np.testing.assert_allclose(m.X, [-2.0, -1.0])
                np.testing.assert_allclose(m.Y, [-2.0, -2.0])
                # maps() flips decreasing wavenumber axes to ascending order
                np.testing.assert_allclose(m.w, [2824.6, 2825.97])
                np.testing.assert_allclose(m.I, [[6416.63, 5200.50], [6407.47, 5100.25]])

    def test_read_renishaw_single_spectrum(self):
        single = "#X\t#Y\t#Wave\t#Intensity\n-2\t-2\t100.0\t10.0\n-2\t-2\t200.0\t20.0\n"
        X, Y, w, I = rp.read_renishaw(io.StringIO(single))
        np.testing.assert_allclose(X, [-2.0])
        np.testing.assert_allclose(Y, [-2.0])
        np.testing.assert_allclose(w, [100.0, 200.0])
        np.testing.assert_allclose(I, [[10.0], [20.0]])

    def test_read_renishaw_invalid_inputs_raise_value_error(self):
        truncated = (
            "-2\t-2\t2825.97\t6407.47\n"
            "-2\t-2\t2824.6\t6416.63\n"
            "-1\t-2\t2825.97\t5100.25\n"
        )
        short_row = SAMPLE_DATA_TSV + "-1\t-2\n"
        corrupt_row = SAMPLE_DATA_TSV + "bad\trow\there\tnow\n"
        cases = [
            ("", "numeric 4-column"),
            ("#X\t#Y\t#Wave\t#Intensity\n", "numeric 4-column"),
            ("\n#X\t#Y\t#Wave\t#Intensity\n\n", "numeric 4-column"),
            ("not\tnumeric\tdata\there\n", "numeric 4-column"),
            (truncated, "not an exact multiple"),
            (short_row, "missing or non-finite"),
            (corrupt_row, "non-numeric"),
        ]
        for bad, pattern in cases:
            with self.assertRaisesRegex(ValueError, pattern):
                rp.read_renishaw(io.StringIO(bad))

    def test_read_renishaw_repo_sample_parity(self):
        sample_path = (
            Path(__file__).resolve().parents[1]
            / "docs"
            / "notebooks"
            / "data"
            / "4338-NDC1-(31)_4X4.txt"
        )
        if not sample_path.exists():
            self.skipTest("Sample Renishaw dataset not present")
        X0, Y0, w0, I0 = rp.read_renishaw(sample_path)
        self.assertEqual(X0.shape, (196,))
        self.assertEqual(w0.shape, (997,))
        self.assertEqual(I0.shape, (997, 196))

        with tempfile.TemporaryDirectory() as tmpdir:
            headed = Path(tmpdir) / "headed_sample.txt"
            headed.write_text(
                "#X\t#Y\t#Wave\t#Intensity\n" + sample_path.read_text(encoding="utf-8"),
                encoding="utf-8",
            )
            X1, Y1, w1, I1 = rp.read_renishaw(headed)
            np.testing.assert_array_equal(X0, X1)
            np.testing.assert_array_equal(Y0, Y1)
            np.testing.assert_array_equal(w0, w1)
            np.testing.assert_array_equal(I0, I1)


if __name__ == "__main__":
    unittest.main()
