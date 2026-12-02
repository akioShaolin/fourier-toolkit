#!/usr/bin/env python3
"""Analyze a single, concatenated sequence of SVG path contours."""

from __future__ import annotations

import argparse
import json
import math
from dataclasses import dataclass
from itertools import pairwise
from pathlib import Path
from xml.etree import ElementTree as ET

import numpy as np
from svgpathtools import parse_path
from svgpathtools.parser import parse_transform

SVG = "http://www.w3.org/2000/svg"
XLINK = "http://www.w3.org/1999/xlink"
OMISSION_THRESHOLD = 1e-4
MAX_SAMPLES = 200_000


@dataclass(frozen=True)
class Contour:
    path: object
    matrix: np.ndarray

    def transform(self, point: complex) -> complex:
        x, y, _ = self.matrix @ (point.real, point.imag, 1)
        return complex(x, y)

    def point(self, t: float) -> complex:
        return self.transform(self.path.point(t))

    def length(self) -> float:
        # Rigid and uniform transformations preserve the original length ratios.
        linear = self.matrix[:2, :2]
        gram = linear.T @ linear
        if np.allclose(gram, np.eye(2) * gram[0, 0], rtol=1e-12, atol=0):
            return self.path.length() * math.sqrt(gram[0, 0])
        # Approximate lengths only for allocation after a non-uniform affine transform.
        return sum(abs(b - a) for segment in self.path
                   for a, b in pairwise(self.transform(segment.point(i / 128)) for i in range(129)))


def extract_contours(source) -> list[Contour]:
    """Traverse visible path geometry and resolve local, non-cyclic uses."""
    root = ET.parse(source).getroot()
    if root.tag not in ("svg", f"{{{SVG}}}svg"):
        raise ValueError("Expected an SVG document.")
    by_id = {}
    for element in root.iter():
        if "id" in element.attrib:
            key = element.attrib["id"]
            if key in by_id:
                raise ValueError(f"Duplicate SVG ID: {key}.")
            by_id[key] = element
    result = []

    def visit(node, parent, via=(), referenced=False):
        name = node.tag.rsplit("}", 1)[-1]
        if node.tag not in (name, f"{{{SVG}}}{name}"):
            return
        if name in {"defs", "title", "desc", "metadata"} or (name == "symbol" and not referenced):
            return
        style = dict((k.strip(), v.strip()) for k, v in
                     (rule.split(":", 1) for rule in node.get("style", "").split(";") if ":" in rule))
        if style.get("display", node.get("display")) == "none":
            return
        if "transform" in style:
            raise ValueError("Use the SVG transform attribute rather than a CSS transform.")
        matrix = parent @ parse_transform(node.get("transform"), strict=True)
        if not np.isfinite(matrix).all():
            raise ValueError("SVG transformation must be finite.")
        if name == "use":
            href = node.get("href") or node.get(f"{{{XLINK}}}href") or ""
            key = href[1:] if href.startswith("#") else ""
            if not key or key not in by_id or key in via:
                raise ValueError("Each use must reference a valid, non-cyclic local SVG ID.")
            move = np.eye(3)
            move[:2, 2] = [float(node.get("x", 0)), float(node.get("y", 0))]
            visit(by_id[key], matrix @ move, (*via, key), referenced=True)
        elif name == "path":
            if node.get("d"):
                path = parse_path(node.attrib["d"])
                if len(path):
                    result.extend(Contour(sub, matrix) for sub in path.continuous_subpaths())
        elif node is root or name == "g" or (name == "symbol" and "viewBox" not in node.attrib):
            for child in node:
                visit(child, matrix, via)
        else:
            raise ValueError(f"Unsupported SVG element: {name}; convert drawing geometry to paths.")

    visit(root, np.eye(3))
    return sorted(result, key=lambda item: item.point(0).real)


def sample_contours(contours: list[Contour], target: int) -> np.ndarray:
    if not 1 <= target <= MAX_SAMPLES:
        raise ValueError(f"Target sample count must be between 1 and {MAX_SAMPLES}.")
    measured = [(contour, contour.length()) for contour in contours]
    total = sum(length for _, length in measured)
    if not math.isfinite(total) or total <= 0:
        raise ValueError("SVG has no paths of positive, finite length.")
    counts = [(contour, max(15, int(target * length / total))) for contour, length in measured if length > 0]
    if sum(count for _, count in counts) > MAX_SAMPLES:
        raise ValueError(f"Actual sample count exceeds {MAX_SAMPLES}; reduce --samples or simplify the SVG.")
    return np.array([contour.point(t) for contour, count in counts
                     for t in np.linspace(0, 1, count, endpoint=False)], dtype=complex)


def center_cartesian(samples: np.ndarray) -> tuple[np.ndarray, complex]:
    mean = complex(np.mean(samples))
    return np.conjugate(samples - mean), mean


def coefficients(samples: np.ndarray, harmonics: int) -> list[tuple[int, complex]]:
    n = len(samples)
    if n == 0 or harmonics < 0 or not np.isfinite(samples).all():
        raise ValueError("Use finite, nonempty samples and a nonnegative harmonic cutoff.")
    # Exact signed FFT indices; float-to-int truncation can mislabel a bin.
    indices = np.arange(n)
    orders = np.where(indices < (n + 1) // 2, indices, indices - n)
    values = np.fft.fft(samples) / n
    if not np.isfinite(values).all():
        raise ValueError("Fourier coefficients exceeded the numeric range.")
    return sorted([(int(k), complex(c)) for k, c in zip(orders, values) if abs(k) <= harmonics],
                  key=lambda entry: -abs(entry[1]))


def reconstruct(terms: list[tuple[int, complex]], t):
    return sum((c * np.exp(2j * np.pi * k * t) for k, c in terms), 0j)


def equation(terms: list[tuple[int, complex]], precision: int = 4) -> tuple[str, int]:
    x, y = [], []
    for k, c in terms:
        a, b = c.real, c.imag
        if abs(a) < OMISSION_THRESHOLD and abs(b) < OMISSION_THRESHOLD:
            continue
        if k == 0:
            x.append(f"{a:.{precision}f}")
            y.append(f"{b:.{precision}f}")
        else:
            angle = f"{k}\\cdot 2\\pi t"
            x.append(f"({a:.{precision}f}\\cos({angle}) {'-' if b >= 0 else '+'} {abs(b):.{precision}f}\\sin({angle}))")
            y.append(f"({a:.{precision}f}\\sin({angle}) {'+' if b >= 0 else '-'} {abs(b):.{precision}f}\\cos({angle}))")
    return f"({' + '.join(x) or '0'}, {' + '.join(y) or '0'})", len(x)


def animation(samples, terms, frames, interval, save=None):
    import matplotlib.pyplot as plt
    from matplotlib.animation import FuncAnimation, PillowWriter

    fig, ax = plt.subplots(figsize=(7, 4))
    t = np.linspace(0, 1, frames)
    curve = reconstruct(terms, t)
    ax.plot(samples.real, samples.imag, color="#888888", alpha=.28, linewidth=1)
    ax.set_aspect("equal")
    ax.axis("off")
    trace, = ax.plot([], [], color="#2174a6", linewidth=2)
    vectors, = ax.plot([], [], color="#333333", linewidth=.7)
    dc = next((value for k, value in terms if k == 0), 0j)
    rotating = [(k, value) for k, value in terms if k and value]
    orbits = [plt.Circle((dc.real, dc.imag), abs(value), fill=False, color="#888888", alpha=.4)
              for _, value in rotating]
    for circle in orbits:
        ax.add_patch(circle)
    ax.update_datalim(np.column_stack((curve.real, curve.imag)))
    ax.autoscale_view()

    def frame(index):
        edges = np.cumsum([dc, *(value * np.exp(2j * np.pi * k * t[index]) for k, value in rotating)])
        for circle, position in zip(orbits, edges):
            circle.center = (position.real, position.imag)
        trace.set_data(curve.real[:index + 1], curve.imag[:index + 1])
        vectors.set_data(edges.real, edges.imag)
        return trace, vectors, *orbits

    movie = FuncAnimation(fig, frame, frames=frames, interval=interval, repeat=False, blit=True)
    if save:
        movie.save(save, writer=PillowWriter(fps=1000 / interval))
        plt.close(fig)
    else:
        plt.show()


def parser():
    args = argparse.ArgumentParser(description=__doc__)
    args.add_argument("svg", type=Path, help="input SVG with paths")
    args.add_argument("--harmonics", type=int, default=120, help="maximum absolute Fourier order")
    args.add_argument("--samples", type=int, default=10_000, help="target sample count")
    args.add_argument("--out", type=Path, default=Path("equacao_fourier.txt"))
    args.add_argument("--precision", type=int, default=4, help="decimal places in equation text (0–15)")
    args.add_argument("--json", type=Path, help="also export full-precision coefficients")
    preview = args.add_mutually_exclusive_group()
    preview.add_argument("--animate", action="store_true", help="open an interactive Matplotlib animation")
    preview.add_argument("--no-animation", action="store_true", help="export without a window (default)")
    preview.add_argument("--save-animation", type=Path, metavar="FILE.gif", help="render an animated GIF without a window")
    args.add_argument("--frames", type=int, default=300)
    args.add_argument("--interval", type=int, default=20, help="animation frame interval in milliseconds")
    return args


def run(args):
    if not 0 <= args.harmonics <= MAX_SAMPLES or not 0 <= args.precision <= 15:
        raise ValueError("Harmonic cutoff or precision is out of range.")
    if not 2 <= args.frames <= 2_000 or not 1 <= args.interval <= 10_000:
        raise ValueError("Use 2–2,000 frames and a 1–10,000 ms interval.")
    if args.save_animation and args.save_animation.suffix.lower() != ".gif":
        raise ValueError("--save-animation requires a .gif path.")
    paths = [path for path in (args.svg, args.out, args.json, args.save_animation) if path is not None]
    if len({path.resolve() for path in paths}) != len(paths) or any(
        a.exists() and b.exists() and a.samefile(b) for i, a in enumerate(paths) for b in paths[i+1:]
    ):
        raise ValueError("Input and output files must be distinct.")
    samples, center = center_cartesian(sample_contours(extract_contours(args.svg), args.samples))
    terms = coefficients(samples, args.harmonics)
    if (args.animate or args.save_animation) and len(terms) > 2_001:
        raise ValueError("Reduce --harmonics to animate; headless equation export has no animation limit.")
    text, term_count = equation(terms, args.precision)
    args.out.write_text(text + "\n", encoding="utf-8")
    if args.json:
        packet = {
            "sample_count": len(samples), "max_order_requested": args.harmonics,
            "orientation": "centered Cartesian, y up", "original_svg_center": [center.real, center.imag],
            "coefficients": [[n, c.real, c.imag] for n, c in terms],
        }
        args.json.write_text(json.dumps(packet, indent=2, allow_nan=False) + "\n", encoding="utf-8")
    if args.animate or args.save_animation:
        animation(samples, terms, args.frames, args.interval, args.save_animation)
    print(f"N={len(samples)}; K={args.harmonics}; selected={len(terms)}; equation terms={term_count}")


def main():
    cli = parser()
    try:
        run(cli.parse_args())
    except (OSError, ValueError, ET.ParseError, AssertionError) as error:
        cli.error(str(error) or "Invalid SVG path data.")


if __name__ == "__main__":
    main()
