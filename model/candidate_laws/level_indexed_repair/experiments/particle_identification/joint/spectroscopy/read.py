"""Forecast the held spatial words using only earlier optical and aperture reports."""

from fractions import Fraction as F
import gzip
import json
from pathlib import Path
import runpy

HERE = Path(__file__).resolve().parent
READER = runpy.run_path(str(HERE.parents[2] / "energy_closure/check.py"))
GAIN = 2**20
EPS = F(1, 2 * GAIN) + F(5, 10**8)


def decode(path, observer):
    book = json.loads(gzip.decompress((HERE / path).read_bytes()))["books"][observer]
    dates = READER["clock"](book)["read"]
    data = [F(v, GAIN) for v in READER["decode"](book)]
    assert len(dates) == len(data) and all(b > a for a, b in zip(dates, dates[1:]))
    return data, dates


def mul(z, w):
    x, y = z
    a, b = w
    return (x * a - y * b, x * b + y * a)


def forecast(z, m, mean, cosine, sine, both):
    phase = (F(1), F(0))
    for _ in range(m):
        phase = mul(phase, z)
    signal = mul((cosine, sine), phase)[0]
    # Each optical unit phasor is within 2*EPS of the decoded complex center.
    delta = 4 * EPS + 4 * EPS**2
    magnitude = (1 + delta) ** m
    phase_error = m * (1 + delta) ** (m - 1) * delta
    # The true spatial modulation amplitude is <=1 for a probability effect.
    error = EPS + (1 + int(both)) * EPS * magnitude + phase_error
    return mean + signal, mean - signal, error


def check_held(triple, prediction, mean):
    up, down, error = prediction
    assert abs(triple[0] - up) <= error + EPS
    assert abs(triple[1] - down) <= error + EPS
    assert abs(triple[2] - mean) <= 2 * EPS
    return tuple(float(v) for v in (up, down, error))


def score(observer):
    words, dates = decode("books.json.gz", observer)
    assert len(words) == 13
    x3, y3, x4, y4 = words[:4]
    z = mul((x4, y4), (x3, -y3))
    p, n, baseline = words[4:7]
    mean, amplitude = (p + n) / 2, (p - n) / 2
    assert abs(mean - baseline) <= 2 * EPS
    assert amplitude - EPS > F(20853, 100000)
    predictions = [forecast(z, m, mean, amplitude, 0, False) for m in (3, 6)]
    held = [check_held(words[i : i + 3], f, mean) for i, f in zip((7, 10), predictions)]
    assert words[7] < F(44, 100) < F(84, 100) < words[10]
    assert words[6] == words[9] == words[12]

    extra, other_dates = decode("quarter.json.gz", observer)
    assert len(extra) == 8
    p, n, i_plus, i_minus, baseline = extra[:5]
    mean, cosine, sine = (p + n) / 2, (p - n) / 2, (i_minus - i_plus) / 2
    assert abs(mean - baseline) <= 2 * EPS and p == n
    assert sine - EPS > F(20853, 100000)
    held.append(check_held(extra[5:], forecast(z, 1, mean, cosine, sine, True), mean))
    assert abs(extra[5] - mean) > F(17, 100) and extra[7] == baseline
    return held, dates[5], dates[-1], other_dates[-1]


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    a, b = score("Ada"), score("Bea")
    assert a[0] == b[0]
    for label, (up, down, error) in zip(("27", "54", "quarter 9"), a[0]):
        print(
            f"{label}: forecast {up:.8f}, {down:.8f} within {error:.8f}; both reports agree."
        )
    print("Calibration and final report credits:", a[1:], b[1:])
