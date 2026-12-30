"""Source announcements and predictions from P, before any use of R's reader."""

from fractions import Fraction
from hashlib import sha256
import gzip
import json
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
LAB = run_path(str(HERE / "interval.py"))
F, P, R, B = 62737, 63112, 62742, 62832


def load():
    rows = json.loads(gzip.decompress((HERE / "panels.json.gz").read_bytes()))
    assert set(rows) == {"64/1"} | {f"{r}/{v}" for r in (46, 54, 62, 66) for v in (0, 1)}
    return rows


def decode(row, u):
    near, order, word = row["books"][str(u)]
    return near, order, bytes.fromhex(word)


def release(row):
    return [(x[0][1], x[1][1]) for y, x in LAB["blocks"](decode(row, F))
            if tuple(v for v, _ in y) == (B, P) and tuple(v for v, _ in x) == (P, R)]


def reader(row, side, announced, size="arms"):
    panel = {u: decode(row, u) for u in row[size][side]}
    return LAB["compare"](panel, F, (P, R)[side], [m[side] for m in announced])


def predict(row):
    announced = release(row)
    results = reader(row, 0, announced)
    if results is None:
        return {}
    opening = results[0, 1][0]
    return {pair: Fraction(n, opening) for pair, (n, fixed) in results.items() if fixed}


def commitment(forecasts):
    rows = [(k, i, j, v.numerator, v.denominator)
            for k, fc in sorted(forecasts.items())
            for (i, j), v in sorted(fc.items()) if (i, j) != (0, 1)]
    return sha256(json.dumps(rows, separators=(",", ":")).encode()).hexdigest()


TRANSFER = "1028490e2994a6d3668e0445eee897348ae9c8957e602eee9e78cbc8ae6a99ad"


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    forecasts = {k: predict(row) for k, row in load().items() if k != "64/1"}
    assert commitment(forecasts) == TRANSFER
    print(sum(len(f)-1 for f in forecasts.values()), "P predictions beyond calibration")
