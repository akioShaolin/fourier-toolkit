# FFT-CSV

Find slow recurrences in a time series without confusing the acquisition rate
with the cycles being investigated. The tool accompanies
[Construção Espectral](https://www.galeria-2048.com.br/artigos/construcao-espectral/),
an article in Galeria -2048. It is an exploratory analyzer, not a tool for
identifying machinery from aggregate measurements.

## Getting started

Run the commands below from this tool's `fft-csv/` directory. Test target: Python 3.13 with NumPy 2.2.4 and pandas 2.2.3. Matplotlib is
optional for plotting. On Windows, use PowerShell:

```powershell
py -3.13 -m venv .venv
.venv/Scripts/python.exe -m pip install -r requirements.txt
.venv/Scripts/python.exe examples/generate.py synthetic.csv
.venv/Scripts/python.exe fft_csv.py synthetic.csv --time-format seconds --col-t elapsed_s --col-x signal --detrend --min-period 40m --max-period 50m --out spectrum.csv
.venv/Scripts/python.exe -m unittest discover -s tests -v
```

On Linux, replace the interpreter with `.venv/bin/python` after creating the
environment using `python3 -m venv .venv`. To plot, install Matplotlib into
the same environment (for example, `matplotlib==3.10.1`), then append `--plot` and optionally `--period-axis`.

## Reading the result

Frequency is measured in hertz, and a nonzero frequency corresponds to a
period `T = 1/f` in seconds. A recording with one sample per second can still
contain cycles that last minutes, hours, or days, as long as it spans enough
cycles to see the repeat. The example covers 12 hours and samples every
five seconds; look for a bin near the 45-minute recurrence, not a five-second
cycle. Values printed as bin centers are not physical periods known to that
precision.

The reported `fs = 1/Δt` is the sampling frequency of the uniform grid
analyzed by the FFT. If the input was irregular, this is the resampling
rate, not a claim about the timing of the original acquisition. The DFT
window spans `N·Δt` by convention; the time from the first to the last
grid point is `(N−1)·Δt`. Neither measure changes with zero-padding.

A finite observation can spread one component across many bins (spectral
leakage). Window choices trade a wider main lobe for lower side lobes, which
can make nearby components harder to separate. The unpadded grid is spaced by
`1/(N·Δt)`; after zero-padding it is `1/(N_fft·Δt)`, with no additional
observation or improved ability to resolve close tones. Non-sinusoidal pulses
produce harmonics; variable recurrence intervals can broaden a peak.
Undersampling can fold fast components down (aliasing), and interpolation or
arithmetic bin means do not undo it. Nearby peaks or the absence of a sharp
peak do not prove how many physical loads were operating. The linked article
uses audio and slow hypothetical cycles to illustrate the close-tone case.
Their envelope varies at the difference frequency; the ideal spectrum of
the linear sum still contains only the two input tones.

## CSV and time

- CSV needs a header. Use `--sep ";" --decimal ","` for decimal-comma
  exports; `--decimal "."` retains decimal-dot values. Blank fields or
  invalid selected values are counted and omitted before any grid is made.
  Empty trailing delimiters are accepted. Thousands separators are not.
- Full DTSU666-shaped exports prefer `DataHora` and `Pt`, not the second
  column or `Freq_Hz`. For your own compatible log, use
  `--col-t DataHora --col-x Pt --time-format datetime --dayfirst`.
  The script does not guess the signal unit or invert its sign.
- Use explicit `--time-format seconds` for elapsed seconds and `excel` for
  modern 1900-system serial days (serial 61 or later; no 1904 support).
  Numeric fields are not implicitly interpreted as calendar dates. Datetimes
  with explicit offsets are converted to a common UTC coordinate; without
  offsets, the strings are treated as one common clock. Use consistent input.
- Duplicates are averaged by default; `--dedup last` keeps the last valid
  input value at an instant. Invalid rows are removed as time/value pairs.

## Grid and output

An irregular record needs `--resample 5s` or `--auto-resample` (median step).
Linear interpolation is the default. `--method mean` first takes the
arithmetic sample mean in each bin anchored at the first timestamp, then
interpolates permitted bounded internal holes. A per-bin mean is not an
ideal anti-alias filter or a time-weighted average. Large gaps are rejected
unless `--gap-policy segment` is selected, in which case the longest
continuous segment by duration is analyzed. The default gap threshold is
five median raw steps; override it deliberately with `--max-gap`.

Periodic Hann is the default window; rectangular, Hamming and Blackman are
also available. `--detrend` removes the mean; `--detrend linear` removes a
least-squares line. The default leaves the signal unaltered. The output
`freq_hz;mag` is a one-sided amplitude spectrum in the input signal unit,
not RMS, energy, or PSD. Normalize by the sum of the window weights and
double positive interior bins; neither DC nor the even-length Nyquist bin
is doubled. `--pad-pow2` densifies the FFT grid, not the actual resolution.

Frequency and period filters govern the displayed and ranked bins; add
`--filtered-out` to restrict the CSV too. Ranking is by magnitude, not a
claim that adjacent bins are independent peaks. DC has no finite period.
Suffixes are seconds, minutes, hours, days, weeks, and `mo` (30 days). An
interpretable recurrence requires enough observed cycles; the suffix alone
does not make a short recording suitable. Use `--out` to choose a distinct
destination.

The example is an artificial 90 s pulse every 45 min with a small
deterministic perturbation. Original workbooks, meter exports, images and
company data are not distributed here. The MIT license covers the code,
not private logs or third-party material.
