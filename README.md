# Fourier Toolkit

Independent Python tools for Fourier analysis and reconstruction, maintained
by **akioShaolin**.

| Tool | Purpose | Documentation |
| --- | --- | --- |
| [FFT-CSV](fft-csv/) | Analyze frequency components in sampled time-series CSV data. | [Setup, examples and interpretation](fft-csv/README.md) |
| [SVG-to-Fourier](svg-to-fourier/) | Reconstruct SVG paths with complex Fourier coefficients and rotating vectors. | [Setup, examples and mathematical conventions](svg-to-fourier/README.md) |

FFT-CSV decomposes a sampled signal to investigate when patterns recur.
SVG-to-Fourier uses an FFT as well, but its samples are positions along a
drawing. It evaluates the resulting Fourier series to trace the shape.
The tools are separate programs: neither calls or installs the other.

Each directory contains its own script, requirements, examples and tests.
Start in the directory of the tool you want to use. Both were validated
with Python 3.13; Matplotlib is needed only for graphical features. At the
repository root, `fft_csv.py` and `requirements.txt` forward to FFT-CSV for
older commands and links.

## Construção Espectral

[Construção Espectral — Galeria -2048](https://www.galeria-2048.com.br/artigos/construcao-espectral/)
tells the story behind the measurements and explains the mathematics with
interactive examples. This repository contains the executable software and
self-contained synthetic experiments, not the industrial measurement logs
or the editable Galeria artwork.

## License

The software is available under the [MIT License](LICENSE),
Copyright (c) 2025 Pedro Akio Sakuma. This does not license third-party
materials, private measurements or the Galeria brand artwork.
