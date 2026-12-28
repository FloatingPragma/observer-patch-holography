"""Recover positive spectral cell weights from each observer's nine optical readings."""

from fractions import Fraction as F
import gzip
import json
from pathlib import Path
import runpy

HERE = Path(__file__).resolve().parent
reports = runpy.run_path(str(HERE.parent / "read.py"))
READER = reports["READER"]
EPS = F(1, 2**21) + F(5, 10**8)
PRODUCT_ERROR = 4 * EPS + 4 * EPS**2
ROOT_ERROR = F(1, 10**9)
ROOT = F(707106781, 10**9)
assert ROOT**2 < F(1, 2) < (ROOT + ROOT_ERROR) ** 2
COS = (1, ROOT, 0, -ROOT, -1, -ROOT, 0, ROOT)
SIN = (0, ROOT, 1, ROOT, 0, -ROOT, -1, -ROOT)
CELLS = tuple(range(-4, 4))


def samples(book, observer):
    local = book["books"][observer]
    codes = READER["decode"](local)
    dates = READER["clock"](local)["read"]
    assert len(codes) == len(dates) == 18 and all(
        a < b for a, b in zip(dates, dates[1:])
    )
    z = [(F(x, 2**20), F(y, 2**20)) for x, y in zip(codes[::2], codes[1::2])]
    assert z[0] == (1, 0)
    return z


def difference(signal, reference):
    # Characteristic function of an independently drawn difference frequency.
    return [
        (x * a + y * b, y * a - x * b)
        for (x, y), (a, b) in zip(signal, reference, strict=True)
    ]


def spectrum(signal):
    weights = {}
    revival_loss = 2 * (1 - signal[8][0] + PRODUCT_ERROR)
    assert 0 <= revival_loss < F(1, 100000)
    filter_error = PRODUCT_ERROR + 2 * ROOT_ERROR * (1 + PRODUCT_ERROR)
    # Difference between Fejer response and the nearest-bin indicator.
    cell_error = filter_error + F(7, 4) * revival_loss
    for k in CELLS:
        intensity = F(1, 8)
        for t in range(1, 8):
            c, s = COS[k * t % 8], SIN[k * t % 8]
            x, y = signal[t]
            intensity += F(2 * (8 - t), 64) * (x * c - y * s)
        weights[k] = intensity
    assert sum(weights.values()) == 1
    return weights, cell_error, 16 * revival_loss


def score(archive, observer):
    reference = samples(archive["off"], observer)
    results = {
        key: spectrum(difference(samples(book, observer), reference))
        for key, book in archive.items()
    }
    expected = {
        "off": {0: 1},
        "on": {1: F(2, 3), -2: F(1, 3)},
        "reversed offsets": {-1: F(2, 3), 2: F(1, 3)},
        "reversed weights": {1: F(1, 3), -2: F(2, 3)},
        "positive alone": {1: 1},
        "negative alone": {-2: 1},
    }
    assert set(results) == set(expected)
    for name, peaks in expected.items():
        data, error, tail = results[name]
        assert error < F(1, 50000) and tail < F(1, 10000)
        assert all(abs(data[k] - peaks.get(k, 0)) <= error for k in data)
        assert {k for k, weight in data.items() if weight - error > F(3, 10)} == set(
            peaks
        )
    return results


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    archive = json.loads(gzip.decompress((HERE / "books.json.gz").read_bytes()))
    a, b = (score(archive, observer) for observer in ("Ada", "Bea"))
    assert a == b
    for key in (
        "off",
        "positive alone",
        "negative alone",
        "on",
        "reversed offsets",
        "reversed weights",
    ):
        data, error, tail = a[key]
        peaks = [(k, round(float(v), 8)) for k, v in data.items() if v > F(3, 10)]
        print(
            f"{key}: {peaks}; cell uncertainty < {(int(error * 10**7) + 1) / 10**7:.7f}; "
            f"total weight beyond narrow bands < {(int(tail * 10**6) + 1) / 10**6:.6f}"
        )
    print(
        sum(row["paid"] for row in archive.values()),
        "native payments for 108 optical quadratures.",
    )
