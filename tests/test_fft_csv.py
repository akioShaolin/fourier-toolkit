import csv
import tempfile
import unittest
from pathlib import Path

import numpy as np

from fft_csv import amplitude, duration, load, parser, regularize, run, select_bins


class TestFFT(unittest.TestCase):
    def test_odd_last_bin_and_even_nyquist(self):
        t = np.arange(15)
        f, y, n = amplitude(2 + 3*np.cos(2*np.pi*7*t/15), 1, "rect")
        self.assertEqual(n, 15)
        self.assertAlmostEqual(f[-1], 7/15)
        self.assertAlmostEqual(y[-1], 3)
        self.assertAlmostEqual(y[0], 2)
        _, even, _ = amplitude(2+3*(-1.0)**np.arange(16), 1, "rect")
        self.assertAlmostEqual(even[-1], 3)

    def test_window_gain_and_padding(self):
        t = np.arange(60)/60
        values = 4 * np.cos(2*np.pi*8*t)
        for window in ("hann","hamming","blackman","rect"):
            f, y, n = amplitude(values,1/60,window)
            self.assertEqual(f[y.argmax()],8)
            self.assertAlmostEqual(y.max(),4)
            fp, _, npad = amplitude(values,1/60,window,pad=True)
            self.assertGreater(npad,n)
            self.assertLess(fp[1],f[1])
        self.assertTrue(np.allclose(amplitude(np.ones(32), 1, detrend="mean")[1],0))

    def test_synthetic_pulses_and_sampling(self):
        t=np.arange(0,43200,5)
        x=(t%2700 < 90).astype(float)
        f,y,_=amplitude(x,5,"rect","mean")
        mask=select_bins(f,2400,3000)
        self.assertAlmostEqual(f[mask][np.argmax(y[mask])],1/2700)
        fast=regularize(t,x,60,method="mean")
        self.assertEqual(len(fast.t),720)
        self.assertTrue(np.any((fast.x>0)&(fast.x<1)))
        self.assertAlmostEqual(fast.x.mean(),x.mean())

    def test_excel_and_numeric_alignment(self):
        with tempfile.TemporaryDirectory() as d:
            p=Path(d)/"t.csv"
            p.write_text("t;x;\n" + "".join(f"{45000+i/86400:.12f}".replace(".",",")+f";{i},5;\n" for i in range(8)))
            dates=load(p,time_format="excel",sep=";",decimal=",")
            self.assertAlmostEqual(dates.t[-1],7,places=5)
            self.assertEqual(dates.x[-1],7.5)
            p.write_text("t,x\n" + "".join(f"{i},{i}.5\n" for i in range(8))+"bad,999\n2,2.75\n")
            num=load(p,time_format="seconds",dedup="last")
            self.assertEqual((num.invalid,num.duplicates),(1,1))
            self.assertEqual(num.x[2],2.75)
            with self.assertRaises(ValueError):
                load(p)

    def test_pt_not_second_column(self):
        with tempfile.TemporaryDirectory() as d:
            p=Path(d)/"test.csv"
            p.write_text("DataHora;Uab;Pt;Freq_Hz\n"+"".join(f"17/01/2000 00:00:{i:02d};380;{i},1;60\n" for i in range(8))+"17/01/2000 00:00:03;380;5,1;60\n")
            records=load(p,dayfirst=True)
            self.assertEqual(records.duplicates,1)
            self.assertEqual(records.x[3],4.1)
            self.assertEqual(records.t[-1],7)

    def test_lacuna_keeps_clock(self):
        t=np.r_[np.arange(10),100+np.arange(14)]
        x=t.copy()
        with self.assertRaises(ValueError):
            regularize(t,x)
        cropped=regularize(t,x,gap_policy="segment")
        self.assertEqual(cropped.t[0],100)
        self.assertEqual(cropped.t[-1],113)
        self.assertEqual(cropped.source_span,113)
        missing=np.delete(np.arange(20),9)
        with self.assertRaises(ValueError):
            regularize(missing,missing)
        fill=regularize(missing,missing,auto=True)
        self.assertEqual((fill.filled,fill.x[9]),(1,9))

    def test_cli_filters_and_round_trip(self):
        self.assertEqual(duration("2mo"), 60*86400)
        self.assertEqual(duration("40m"),2400)
        with self.assertRaises(ValueError): duration("0")
        with self.assertRaises(ValueError): select_bins(np.array([0,.1]),10,2)
        with tempfile.TemporaryDirectory() as d:
            s, o = [Path(d)/f"{x}.csv" for x in ("in","out")]
            s.write_text("t,y\n"+"".join(f"{i},{2*np.cos(2*np.pi*i/8)}\n" for i in range(64)))
            run(parser().parse_args([str(s),"--time-format","seconds","--window","rect","--out",str(o),"--min-period","8s","--max-period","8s","--filtered-out","--peaks","0"]))
            with o.open(newline="") as file:
                rows=list(csv.DictReader(file,delimiter=";"))
            self.assertEqual(len(rows),1)
            self.assertAlmostEqual(float(rows[0]["mag"].replace(",",".")),2)

    def test_long_periods_on_a_synthetic_six_month_record(self):
        step = 3600
        t = np.arange(0, 210*86400, step)
        for days in (1, 7, 30):
            f, amp, _ = amplitude(np.cos(2*np.pi*t/(days*86400)), step, "rect", "mean")
            self.assertAlmostEqual(f[amp.argmax()], 1/(days*86400), places=13)


if __name__ == "__main__":
    unittest.main()
