import importlib.util
import io
import json
from pathlib import Path
import subprocess
import sys
import tempfile
import unittest

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
SCRIPT = ROOT / "svg-to-fourier.py"
spec = importlib.util.spec_from_file_location("svg_fourier", SCRIPT)
tool = importlib.util.module_from_spec(spec)
sys.modules[spec.name] = tool
spec.loader.exec_module(tool)


class SVGFourierTests(unittest.TestCase):
    def test_uniform_unit_circle(self):
        # Use a sample count for which floating-point frequency labels can round down.
        t = np.arange(9997) / 9997
        shape = np.exp(2j * np.pi * t)
        terms = tool.coefficients(shape, 2)
        self.assertEqual(len(terms), 5)
        self.assertEqual(terms[0][0], 1)
        self.assertAlmostEqual(terms[0][1], 1 + 0j)
        np.testing.assert_allclose(tool.reconstruct(terms, t), shape, atol=1e-12)

    def test_signed_orders_nyquist_and_reconstruction(self):
        t = np.arange(32) / 32
        shape = 1 + 2j + 3 * np.exp(-2j * np.pi * 2 * t) + 2 * np.exp(2j * np.pi * 4 * t)
        small = tool.coefficients(shape, 2)
        larger = tool.coefficients(shape, 4)
        self.assertAlmostEqual(dict(small)[-2], 3)
        self.assertEqual(len(larger), 9)
        self.assertEqual(len(tool.coefficients(shape, 20)), 32)
        self.assertIn(-16, dict(tool.coefficients(shape, 20)))
        self.assertNotIn(16, dict(tool.coefficients(shape, 20)))
        np.testing.assert_allclose(tool.reconstruct(larger, t), shape, atol=1e-12)
        self.assertGreater(np.linalg.norm(tool.reconstruct(small, t) - shape), 1)

    def test_svg_circle_and_cartesian_conversion(self):
        paths = tool.extract_contours(ROOT / "examples/circle.svg")
        self.assertEqual(len(paths), 1)
        values, center = tool.center_cartesian(tool.sample_contours(paths, 256))
        self.assertAlmostEqual(center, 12 + 12j)
        np.testing.assert_allclose(np.abs(values), 10, atol=1e-10)
        self.assertEqual(tool.coefficients(values, 1)[0][0], 1)

    def test_uses_without_rendering_defs_and_affine_transform_order(self):
        svg = io.BytesIO(b"""<svg xmlns="http://www.w3.org/2000/svg"
            xmlns:xlink="http://www.w3.org/1999/xlink"><defs>
              <g id="group" transform="translate(1,0)"><path d="M0 0 L2 0 M4 0 L4 1"/></g>
              <path id="unused" d="M-30 0 L-29 0"/>
            </defs>
            <g transform="translate(10,20) scale(2,3)">
              <g transform="matrix(1 0 0 1 0 1) rotate(90)"><use href="#group" x="2" y="3"/></g>
            </g>
            <use xlink:href="#group" x="10"/>
        </svg>""")
        contours = tool.extract_contours(svg)
        self.assertEqual(len(contours), 4)
        self.assertEqual([round(p.point(0).real) for p in contours], [4, 4, 11, 15])
        np.testing.assert_allclose([p.point(0).imag for p in contours], [32, 44, 0, 0])
        np.testing.assert_allclose([p.length() for p in contours], [6, 2, 2, 1])

    def test_proportional_allocation_and_minimum(self):
        svg = io.BytesIO(b'<svg><path d="M0,0 L1,0 M2,0 L6,0"/></svg>')
        contours = tool.extract_contours(svg)
        points = tool.sample_contours(contours, 40)
        self.assertEqual(len(points), 47)
        self.assertEqual(sum(points.real < 2), 15)
        self.assertEqual(points[15], 2 + 0j)

    def test_equation_rounding_and_omission(self):
        equation, count = tool.equation([(1, 2.125 - 3.25j), (-2, .00001 + .00001j), (0, .25j)], 3)
        self.assertEqual(count, 2)
        self.assertIn(r"2.125\cos(1\cdot 2\pi t) + 3.250\sin", equation)
        self.assertIn(r"2.125\sin(1\cdot 2\pi t) - 3.250\cos", equation)
        self.assertNotIn(r"-2\cdot", equation)
        self.assertEqual(tool.equation([(0, 0j)]), ("(0, 0)", 0))

    def test_reject_empty_invalid_unsupported_and_cyclic_svg(self):
        for text in (b"<svg/>", b'<svg><path d="M0 0"/></svg>'):
            with self.assertRaises(ValueError):
                tool.sample_contours(tool.extract_contours(io.BytesIO(text)), 128)
        for text in (b"<xml/>", b'<svg><circle r="1"/></svg>',
                     b'<svg><path transform="broken" d="M0 0 L1 2"/></svg>',
                     b'<svg><g id="a"><use href="#a"/></g></svg>'):
            with self.assertRaises(ValueError):
                tool.extract_contours(io.BytesIO(text))

    def test_cli_headless_json_and_invalid_options(self):
        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory)
            out, exported = root / "equation.txt", root / "coefficients.json"
            cmd = [sys.executable, "-B", str(SCRIPT), str(ROOT / "examples/circle.svg")]
            result = subprocess.run(cmd + ["--no-animation", "--out", str(out), "--json", str(exported),
                                           "--samples", "256", "--harmonics", "1"],
                                    capture_output=True, text=True, check=True)
            self.assertIn("selected=3; equation terms=1", result.stdout)
            self.assertIn(r"\cdot", out.read_text(encoding="utf-8"))
            coefficients = json.loads(exported.read_text(encoding="utf-8"))
            self.assertEqual(coefficients["sample_count"], 256)
            self.assertEqual(coefficients["coefficients"][0][0], 1)
            invalid = subprocess.run(cmd + ["--harmonics", "-1"], capture_output=True)
            self.assertEqual(invalid.returncode, 2)


if __name__ == "__main__":
    unittest.main()
