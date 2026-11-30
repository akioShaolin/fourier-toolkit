# fft-csv

Find slow recurrences in a time series without confusing the acquisition rate
with the cycles being investigated. The tool accompanies
[Construção Espectral](https://www.galeria-2048.com.br/artigos/construcao-espectral/),
an article in Galeria -2048. It is an exploratory analyzer, not a tool for
identifying machinery from aggregate measurements.

## Getting started

Test target: Python 3.13 with NumPy 2.2.4 and pandas 2.2.3. Matplotlib is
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
the same environment, then append `--plot` (and optionally `--period-axis`).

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
