"""Write a synthetic 12-hour signal; does not contain operational data."""
import csv
import math
import sys
from pathlib import Path

target = Path(sys.argv[1] if len(sys.argv) > 1 else "synthetic.csv")
with target.open("x", encoding="utf-8", newline="") as file:
    writer = csv.writer(file)
    writer.writerow(["elapsed_s", "signal"])
    for t in range(0, 12*3600, 5):
        writer.writerow([t, 10 + 5*(t%2700 < 90) + .08*math.sin(t*.13)])
