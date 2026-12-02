#!/usr/bin/env python3
"""One-sided FFT amplitude for time series in CSV."""
from __future__ import annotations

import argparse
import csv
import re
import sys
from dataclasses import dataclass
from pathlib import Path

import numpy as np
import pandas as pd

MAX_POINTS = 2_000_000
UNITS = {"": 1, "s": 1, "m": 60, "min": 60, "h": 3600, "d": 86400, "w": 604800, "mo": 2592000}


def duration(value):
    m = re.fullmatch(r"([0-9]+(?:[.,][0-9]+)?)\s*([a-z]*)", str(value).strip().lower())
    if not m or m[2] not in UNITS:
        raise ValueError("use segundos ou um sufixo como s, m, h, d, w ou mo")
    result = float(m[1].replace(",", ".")) * UNITS[m[2]]
    if not np.isfinite(result) or result <= 0:
        raise ValueError("a duração deve ser positiva e finita")
    return result


def decimal_values(values, separator):
    text = pd.Series(values, dtype="string").str.strip()
    if separator == "auto":
        comma = text.str.contains(",", regex=False).any()
        dot = text.str.contains(".", regex=False).any()
        if comma and dot:
            raise ValueError("separador decimal ambíguo: informe --decimal")
        separator = "," if comma else "."
    if separator == ",":
        text = text.mask(text.str.contains(".", regex=False, na=False)).str.replace(",", ".", regex=False)
    return pd.to_numeric(text, errors="coerce").to_numpy(dtype=float, na_value=np.nan)


@dataclass
class Records:
    t: np.ndarray
    x: np.ndarray
    total: int
    invalid: int
    duplicates: int


def load(path, col_t=None, col_x=None, dayfirst=False, dedup="mean", time_format="auto", sep=None, decimal="auto"):
    with Path(path).open(encoding="utf-8-sig", newline="") as file:
        first = file.readline()
        file.seek(0)
        delim = sep or csv.Sniffer().sniff(first, delimiters=",;\t").delimiter
        reader = csv.reader(file, delimiter=delim, strict=True)
        header = [name.strip() for name in next(reader, [])]
        while header and header[-1] == "":
            header.pop()
        if len(header) < 2 or len(set(header)) != len(header) or "" in header:
            raise ValueError("cabeçalho CSV inválido ou ambíguo")
        col_t = col_t or ("DataHora" if "DataHora" in header else header[0])
        col_x = col_x or ("Pt" if col_t == "DataHora" and "Pt" in header else header[1] if len(header) == 2 else None)
        if col_x not in header or col_t not in header or col_t == col_x:
            raise ValueError("selecione explicitamente colunas distintas com --col-t e --col-x")
        i, j = header.index(col_t), header.index(col_x)
        rows = []
        for row in reader:
            if not row or not any(cell.strip() for cell in row):
                continue
            if any(cell.strip() for cell in row[len(header):]):
                raise ValueError("há campos não vazios depois do cabeçalho")
            rows.append((row[i] if i < len(row) else "", row[j] if j < len(row) else ""))
    if not rows:
        raise ValueError("CSV sem amostras")
    raw_t, raw_y = zip(*rows)
    x = decimal_values(raw_y, decimal)
    if time_format == "auto":
        numeric = pd.Series(raw_t, dtype="string").str.strip().str.fullmatch(r"[+-]?[0-9]+(?:[.,][0-9]+)?", na=False)
        if numeric.sum() > len(rows) / 2:
            raise ValueError("tempo numérico: use --time-format seconds ou excel explicitamente")
        time_format = "datetime"
    if time_format == "datetime":
        text = pd.Series(raw_t, dtype="string").str.strip()
        numeric = text.str.fullmatch(r"[+-]?[0-9]+(?:[.,][0-9]+)?", na=False)
        # Without an offset, treat these strings as one common clock, not the host locale.
        stamp = pd.to_datetime(text.mask(numeric), errors="coerce", format="mixed", dayfirst=dayfirst, utc=True)
        t = (stamp - stamp.min()).dt.total_seconds().to_numpy(dtype=float)
    else:
        t = decimal_values(raw_t, decimal)
        if time_format == "excel":
            t[(t < 61) | (t >= 2_958_466)] = np.nan
        ok_time = np.isfinite(t)
        if ok_time.any():
            t = (t - t[ok_time].min()) * (86400 if time_format == "excel" else 1)
            if time_format == "excel":
                t = np.round(t, 6)
    ok = np.isfinite(t) & np.isfinite(x)
    grouped = pd.DataFrame({"t": t[ok], "x": x[ok]}).groupby("t", sort=True)["x"]
    values = grouped.mean() if dedup == "mean" else grouped.last()
    if len(values) < 8:
        raise ValueError("são necessários no mínimo oito instantes distintos e válidos")
    times = values.index.to_numpy(dtype=float)
    return Records(times-times[0], values.to_numpy(dtype=float), len(rows), int((~ok).sum()), int(ok.sum()-len(values)))


@dataclass
class Grid:
    t: np.ndarray
    x: np.ndarray
    step: float
    max_gap: float
    segments: int
    filled: int
    source_span: float


def regularize(t, x, step=None, auto=False, method="linear", max_gap=None, gap_policy="reject"):
    t, x = np.asarray(t, dtype=float), np.asarray(x, dtype=float)
    if t.size < 8 or t.shape != x.shape or not (np.isfinite(t).all() and np.isfinite(x).all()):
        raise ValueError("amostras inválidas ou insuficientes")
    delta = np.diff(t)
    if np.any(delta <= 0):
        raise ValueError("instantes fora de ordem ou repetidos")
    nominal = float(np.median(delta))
    source_span = float(t[-1]-t[0])
    gap = float(max_gap if max_gap is not None else 5 * nominal)
    if not np.isfinite(gap) or gap <= 0:
        raise ValueError("limite de lacuna inválido")
    edges = np.r_[0, np.flatnonzero(delta > gap) + 1, len(t)]
    segments = len(edges)-1
    if segments > 1:
        if gap_policy == "reject":
            raise ValueError(f"{segments-1} lacuna(s) maiores que {gap:g} s; revise o limite ou selecione --gap-policy segment")
        a, b = max(zip(edges[:-1], edges[1:]), key=lambda pair: t[pair[1]-1]-t[pair[0]])
        t, x = t[a:b], x[a:b]
        if len(t) < 8:
            raise ValueError("segmento contínuo com menos de oito amostras")
        delta = np.diff(t)
        nominal = float(np.median(delta))
    uniform = np.allclose(delta, nominal, rtol=1e-7, atol=2e-6)
    if step is None and uniform:
        return Grid(t, x, nominal, gap, segments, 0, source_span)
    if step is None and not auto:
        raise ValueError("amostragem irregular: use --resample ou --auto-resample")
    step = float(nominal if step is None else step)
    if not np.isfinite(step) or step <= 0:
        raise ValueError("passo de reamostragem inválido")
    count = int(np.floor((t[-1]-t[0])/step + 1e-10)) + 1
    if not 8 <= count <= MAX_POINTS:
        raise ValueError(f"grade inválida: use de 8 a {MAX_POINTS} pontos")
    times = t[0] + np.arange(count) * step
    if method == "linear":
        return Grid(times, np.interp(times, t, x), step, gap, segments, int((~np.isin(times,t)).sum()), source_span)
    if method != "mean":
        raise ValueError("método de reamostragem inválido")
    # This is a per-bin sample mean, not a time-weighted integration or an ideal low-pass.
    bucket = np.clip(np.floor((t-t[0])/step + 1e-10).astype(int), 0, count-1)
    hits = np.bincount(bucket, minlength=count)
    sums = np.bincount(bucket, weights=x, minlength=count)
    present = hits > 0
    at = times[present]
    y = sums[present]/hits[present]
    if len(at) < 2 or (np.diff(at) > max(gap, step) + 1e-6).any():
        raise ValueError("a grade faria uma ponte entre médias além do limite de lacuna")
    return Grid(times, np.interp(times, at, y), step, gap, segments, int((~present).sum()), source_span)


def amplitude(x, step, window="hann", detrend="none", pad=False):
    x = np.asarray(x, dtype=float)
    n = len(x)
    if n < 8 or n > MAX_POINTS or not np.isfinite(x).all() or not np.isfinite(step) or step <= 0:
        raise ValueError("entrada inválida para a FFT")
    if detrend == "mean":
        x = x-x.mean()
    elif detrend == "linear":
        q = np.linspace(-1,1,n)
        x = x-x.mean()-q*np.dot(q,x)/np.dot(q,q)
    if window not in ("hann", "rect", "hamming", "blackman"):
        raise ValueError("janela inválida")
    angle = 2*np.pi*np.arange(n)/n
    w = {
        "rect": lambda: np.ones(n), "hann": lambda: .5-.5*np.cos(angle),
        "hamming": lambda: .54-.46*np.cos(angle),
        "blackman": lambda: .42-.5*np.cos(angle)+.08*np.cos(2*angle),
    }[window]()
    n_fft = 1 << (n-1).bit_length() if pad else n
    arr = np.abs(np.fft.rfft(x*w,n=n_fft))/w.sum()
    arr[1:-1 if n_fft % 2 == 0 else None] *= 2
    freq = np.fft.rfftfreq(n_fft,d=step)
    if not np.isfinite(arr).all() or not np.isfinite(freq).all():
        raise ValueError("resultado não finito")
    return freq, arr, n_fft


def select_bins(f, min_period=None, max_period=None, max_freq=None):
    if min_period and max_period and min_period > max_period:
        raise ValueError("--min-period deve ser menor ou igual a --max-period")
    mask = np.ones(len(f), dtype=bool)
    if min_period is not None:
        mask &= (f > 0) & (f <= 1/min_period)
    if max_period is not None:
        mask &= f >= 1/max_period
    if max_freq is not None:
        if max_freq <= 0 or not np.isfinite(max_freq):
            raise ValueError("--max-freq deve ser positivo e finito")
        mask &= f <= max_freq
    return mask


def parser():
    p = argparse.ArgumentParser(description="FFT unilateral de uma série temporal em CSV.")
    p.add_argument("csv", type=Path)
    p.add_argument("--col-t")
    p.add_argument("--col-x")
    p.add_argument("--dayfirst", action="store_true")
    p.add_argument("--time-format", choices=("auto","datetime","excel","seconds"), default="auto")
    p.add_argument("--sep", choices=(";",",","\t"))
    p.add_argument("--decimal", choices=("auto",".",","), default="auto")
    p.add_argument("--dedup", choices=("mean","last"), default="mean")
    p.add_argument("--resample", type=duration)
    p.add_argument("--auto-resample", action="store_true")
    p.add_argument("--method", choices=("linear","mean"), default="linear")
    p.add_argument("--max-gap", type=duration)
    p.add_argument("--gap-policy", choices=("reject","segment"), default="reject")
    p.add_argument("--window", choices=("rect","hann","hamming","blackman"), default="hann")
    p.add_argument("--detrend", choices=("none","mean","linear"), nargs="?", const="mean", default="none")
    p.add_argument("--pad-pow2", action="store_true")
    p.add_argument("--min-period", type=duration)
    p.add_argument("--max-period", type=duration)
    p.add_argument("--max-freq", type=float)
    p.add_argument("--peaks", type=int, default=8)
    p.add_argument("--out", type=Path)
    p.add_argument("--filtered-out", action="store_true")
    p.add_argument("--period-axis", action="store_true")
    p.add_argument("--plot", action="store_true")
    return p


def run(a):
    if a.peaks < 0:
        raise ValueError("--peaks deve ser não negativo")
    dst = a.out or a.csv.with_name(a.csv.stem+"_fft.csv")
    if dst.resolve() == a.csv.resolve() or (dst.exists() and dst.samefile(a.csv)):
        raise ValueError("a saída não pode sobrescrever a entrada")
    raw = load(a.csv, a.col_t, a.col_x, a.dayfirst, a.dedup, a.time_format, a.sep, a.decimal)
    grid = regularize(raw.t, raw.x, a.resample, a.auto_resample, a.method, a.max_gap, a.gap_policy)
    f, mag, n_fft = amplitude(grid.x, grid.step, a.window, a.detrend, a.pad_pow2)
    mask = select_bins(f, a.min_period, a.max_period, a.max_freq)
    if a.period_axis:
        mask &= f > 0
    if not mask.any():
        raise ValueError("nenhum bin na faixa; reveja a duração e os filtros")
    selected = mask if a.filtered_out else np.ones(len(f), dtype=bool)
    pd.DataFrame({"freq_hz": f[selected], "mag": mag[selected]}).to_csv(dst, sep=";", decimal=",", index=False, float_format="%.17g")
    print(f"N={len(grid.t)}, N_fft={n_fft}, dt={grid.step:g} s, fs={1/grid.step:.9g} Hz")
    print(f"Registros={raw.total}, inválidos={raw.invalid}, duplicados={raw.duplicates} ({a.dedup}); segmentos={grid.segments}; lacuna limite={grid.max_gap:g} s; pontos preenchidos={grid.filled}")
    print(f"Trecho relativo=[{grid.t[0]:g}, {grid.t[-1]:g}] s, extensão da fonte={grid.source_span:g} s, N·dt={len(grid.t)*grid.step:g} s")
    print(f"Grade FFT={1/(n_fft*grid.step):.9g} Hz; sem padding={1/(len(grid.t)*grid.step):.9g} Hz; janela={a.window}; tendência={a.detrend}; saída={dst.name}")
    if a.peaks:
        bins=np.flatnonzero(mask & (f>0))
        bins=bins[np.argsort(-mag[bins],kind="stable")][:a.peaks]
        for k in bins:
            print(f"  bin {k}: {f[k]:.8g} Hz · {1/f[k]/60:.6g} min · magnitude {mag[k]:.7g}")
    if a.plot:
        try:
            import matplotlib.pyplot as plt
        except ImportError as error:
            raise ValueError("instale matplotlib para usar --plot") from error
        axis = 1/f[mask]/60 if a.period_axis else f[mask]
        order = np.argsort(axis)
        plt.plot(axis[order],mag[mask][order])
        plt.xlabel("Período (min)" if a.period_axis else "Frequência (Hz)")
        plt.ylabel("Amplitude unilateral (unidade do sinal)")
        plt.tight_layout()
        plt.show()
    return f, mag


def main():
    p = parser()
    try:
        run(p.parse_args())
    except (ValueError, OSError, csv.Error, OverflowError) as error:
        p.error(str(error))


if __name__ == "__main__":
    main()
