"""Compare complete, equally spaced Moselle gauge series using the standard library."""
import csv
import math
import sys


def read(path):
    with open(path, newline="") as stream:
        rows = list(csv.DictReader(stream))
    if len(rows) != 31:
        raise ValueError(f"Expected 31 daily rows in {path}")
    gauges = {k: [float(r[k]) for r in rows] for k in rows[0] if k.startswith("Q_")}
    if not gauges or not all(math.isfinite(q) for series in gauges.values() for q in series):
        raise ValueError(f"Missing or nonfinite gauge data in {path}")
    return [r["time"] for r in rows], gauges


def compare(path, dates, reference):
    times, candidate = read(path)
    if times != dates or candidate.keys() != reference.keys():
        raise ValueError(f"Gauge or time mismatch in {path}")
    errors, peaks, volumes, shifts = [], [], [], []
    for key, a in reference.items():
        b = candidate[key]
        errors.append(max(abs(x - y) for x, y in zip(a, b)))
        if max(a) > 0:
            peaks.append(abs(max(b) / max(a) - 1) * 100)
        if sum(a) > 0:
            volumes.append(abs(sum(b) / sum(a) - 1) * 100)
        shifts.append(abs(a.index(max(a)) - b.index(max(b))))
    return [path, len(reference), max(errors), max(peaks, default=None),
            max(volumes, default=None), max(shifts)]


if __name__ == "__main__":
    if len(sys.argv) < 3:
        sys.exit("Usage: compare_gauges.py REFERENCE.csv CANDIDATE.csv [...]")
    dates, reference = read(sys.argv[1])
    writer = csv.writer(sys.stdout)
    writer.writerow(["file", "gauges", "max_dQ_m3s", "max_peak_pct",
                     "max_volume_pct", "max_peak_shift_days"])
    for path in sys.argv[2:]:
        writer.writerow(compare(path, dates, reference))
