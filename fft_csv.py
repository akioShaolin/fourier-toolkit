#!/usr/bin/env python3
"""Compatibility entry point; the FFT-CSV implementation is in fft-csv/fft_csv.py."""

import importlib.util
from pathlib import Path
import sys

_spec = importlib.util.spec_from_file_location("_fourier_toolkit_fft_csv", Path(__file__).parent / "fft-csv" / "fft_csv.py")
_impl = importlib.util.module_from_spec(_spec)
sys.modules[_spec.name] = _impl
_spec.loader.exec_module(_impl)


def __getattr__(name):
    return getattr(_impl, name)


if __name__ == "__main__":
    _impl.main()
