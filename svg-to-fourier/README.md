# SVG-to-Fourier

A Python experiment that turns SVG paths into complex Fourier coefficients,
exports Cartesian parametric equations and optionally draws the result with
animated epicycles. The original experiment used the minus sign and digits
2, 0, 4 and 8 from Galeria -2048. This repository ships generic geometry so
the same process can be reproduced without the original artwork.

[Construção Espectral — Galeria -2048](https://www.galeria-2048.com.br/artigos/construcao-espectral/)
shows the original motivation and a separate reconstruction that keeps
the contours independent in the article's footer.

## Setup and examples

From this tool's directory, using Python 3.13 on Windows (PowerShell):

```powershell
py -3.13 -m venv .venv
.venv/Scripts/python.exe -m pip install -r requirements.txt
.venv/Scripts/python.exe svg-to-fourier.py examples/circle.svg --no-animation --harmonics 1 --samples 10000 --out circle-equation.txt --json circle-coefficients.json
.venv/Scripts/python.exe -m unittest discover -s tests -v
```

On Linux, create the environment with `python3 -m venv .venv` and use
`.venv/bin/python` in place of `.venv/Scripts/python.exe`.

The [circle](examples/circle.svg) needs just one nonzero rotating term.
The [triangle](examples/triangle.svg) has corners. Compare its generated
[order-1 equation](examples/equations/triangle-k1.txt) with the
[order-12 equation](examples/equations/triangle-k12.txt). To reproduce them:

```powershell
.venv/Scripts/python.exe svg-to-fourier.py examples/triangle.svg --harmonics 1 --out triangle-k1.txt
.venv/Scripts/python.exe svg-to-fourier.py examples/triangle.svg --harmonics 12 --out triangle-k12.txt
```

For animation, install `requirements-animation.txt` in the same environment:

```powershell
.venv/Scripts/python.exe -m pip install -r requirements-animation.txt
.venv/Scripts/python.exe svg-to-fourier.py examples/triangle.svg --harmonics 12 --out triangle-k12.txt --save-animation triangle.gif --frames 60 --interval 40
```

Use `--animate` instead of `--save-animation` to open an interactive window
where a graphical Matplotlib backend is available. Export without graphics is
the default; `--no-animation` makes that choice explicit.

![Triangle reconstructed at order 12: the blue curve follows the gray source, with rotating-vector circles at the endpoint.](examples/triangle-reconstruction.png)

| Argument | Meaning |
| --- | --- |
| `svg` | Input SVG file containing path geometry. |
| `--harmonics K` | Maximum absolute harmonic index (default 120). |
| `--samples N` | Target number of points (default 10,000; actual count can differ). |
| `--out FILE` | Equation output path (default `equacao_fourier.txt`). |
| `--precision N` | Equation decimal places, 0–15 (default 4). |
| `--json FILE` | Also export unrounded coefficients, actual sample count and original SVG center. |
| `--animate`, `--no-animation`, `--save-animation FILE.gif` | Choose at most one preview or export mode. |
| `--frames N`, `--interval MS` | Animation frame count and milliseconds per frame (300 and 20 by default). |

Output paths must be different from the input and each other. Existing
output files at those paths can be replaced. Preview/GIF export is limited
to 2,001 selected coefficients and 2,000 frames; the equation can be
exported without the animation limit.

## From paths to a series

1. Read SVG paths, resolving supported transforms and local references.
2. Split disconnected paths into continuous subpaths. Sort by the initial
   X coordinate after transforms.
3. Allocate samples in proportion to subpath length using integer rounding
   down and at least 15 points per nonempty subpath. Evaluate the local path
   parameter on a uniform grid, excluding the endpoint.
4. Concatenate the samples, subtract their overall mean and flip SVG Y into
   Cartesian Y. This gives complex samples `z[k] = x[k] + i·y[k]`.
5. Compute a complex FFT, divide by the actual sample count, keep the
   requested signed harmonic range, then sort the retained terms by
   magnitude for the animation.
6. Export the equation and optionally JSON or an animation.

For `N` actual samples, the coefficient is
`c_n = (1/N) · Σ[k=0…N−1] z[k] · exp(−i·2π·n·k/N)`.
The reconstruction is `z(t) = Σ[n] c_n · exp(i·2π·n·t)`; here `t` is
a normalized traversal parameter on `[0, 1]`, not elapsed seconds.
Euler's formula gives the real and imaginary contributions of
`c_n = a_n + i·b_n`:

- `x_n(t) = a_n cos(2πnt) − b_n sin(2πnt)`
- `y_n(t) = a_n sin(2πnt) + b_n cos(2πnt)`

Add the contributions to get the tip of a chain of rotating vectors.
The radius of each rotating vector is `|c_n|`, its initial phase is
`arg(c_n)`, and the signed order determines its rotation rate and
direction. The zero-order term is an offset, not a rotation.
The JSON original center is in SVG coordinates; add it back after
flipping the reconstructed Y to recover the original placement.

### What K counts

The historical equation labels 1, 2, 5, 10, 20, 40, 75 and 120 refer to the
maximum absolute harmonic index, not to a fixed number of epicycles. At
`K=120` a sufficiently long array can supply 241 coefficients, including
order zero. At most 240 of those rotate; exact-zero vectors are not drawn.
In general, the cutoff selects at most `min(N, 2K + 1)` bins. The number
of displayed circles and exported equation terms can differ from that count.
For an even-length array the Nyquist order appears only once, on the negative
side of NumPy's indexing convention. Magnitude sorting is done only after
the cutoff; it does not select the strongest terms from the whole FFT.

More terms generally reproduce finer details but can still ring near jumps.
The text equation omits a coefficient only if both components are below
`0.0001` in magnitude, then rounds the remaining coefficients to the chosen
precision. The animation and JSON use the full selected values. The equation
uses LaTeX-style syntax for a pair of parametric expressions; individual
plotting tools may require syntax adjustments.

## SVG support and limitations

- Standard SVG namespace or namespace-free SVG; path data and nested
  groups; affine `transform` attributes including matrices, translation,
  rotation and non-uniform scale. Transforms compose in SVG order.
- Local `href` and `xlink:href` on `use` can reference paths or groups
  with unitless `x` and `y`. Definitions under `defs` are not drawn by
  themselves. Cycles and external references are rejected.
- Path geometry is analyzed in SVG user units. This is not a renderer:
  convert primitive shapes and text to paths first. CSS transforms,
  CSS stylesheets, nested viewports, symbols with a `viewBox`, clipping
  and masks are not supported. Stroke thickness and paint do not change
  which coordinates are sampled.
- Uniform steps in the local path parameter are not perfectly uniform
  arc-length samples, especially on Bézier segments. Lengths after
  non-uniform transforms are approximated for allocation.
- Concatenating disconnected contours introduces jumps, including where
  the last sample loops back to the first. Open paths can jump there too.
  This can produce connecting strokes and ringing; the tool intentionally
  preserves the original single-sequence approach. The article's footer
  uses a separate reconstruction per contour.

## Historical script

[The original experiment](history/svg-to-fourier-original.py) is preserved
for reference. It hard-coded `ARQUIVO_SVG` (the input drawing),
`N_CIRCULOS` (the absolute-order limit), and `N_PONTOS` (the sampling
target), then wrote the equation and opened a window. The CLI keeps the
original sampling, centering and synthesis method, but fixes exact signed
bin labels and supported SVG transforms. The historical SVGs, sK1 files,
equations and ZIP are not part of the published example set.
