"""One sharp preparation, one end detector and a two-visit persistence test."""

import argparse
import json
from collections import Counter
from hashlib import sha256
from math import acos, hypot, log, pi, sin, sqrt
from pathlib import Path

from ..world.records import stream

FILE = Path(__file__).with_suffix(".json")
BANK = "ffd874575516b24d321ec003f1a6e6b0f547b99af1cd0967c54b0c90a7f79522"
N = 2**48
STOPS = (103, 257)
EPS = sqrt(log(2 * 1760 / 0.001) / (2 * N)) + 1e-10


def extract(source):
    """Keep only the first home's sharp readings, including the interrupted arm."""
    raw = Path(source).read_bytes()
    assert sha256(raw).hexdigest() == BANK
    bank = json.loads(raw)
    assert bank["manifest"] == stream.PIN
    assert bank["confirmation"]["earlyN"] == N
    assert tuple(bank["confirmation"]["stops"]) == STOPS
    return [
        x["homes"] + x["charges"] + x["early"][:2] + x["late"][0]
        for x in bank["records"]
    ]


def samples():
    data = json.loads(FILE.read_bytes())
    assert data["source"] == BANK and data["manifest"] == stream.PIN
    assert data["trials"] == N and len(data["samples"]) == 352
    return data["samples"]


def infer(p, y):
    """Two sharp rates determine all later visits, with no absolute clock."""
    c = y / (2 * p) - 1
    return 2 * p / (1 - c), acos(c)


def hit(a, w, n):
    return a * sin(n * w / 2) ** 2


def forecast(p, y, error=EPS):
    """Limit the forecast error on each independent frequency."""
    a, w = infer(p, y)
    lo = (y - error) / (2 * (p + error)) - 1
    hi = (y + error) / (2 * (p - error)) - 1
    assert -0.008 < lo <= hi < 0.008 and abs(p - 0.5) + error < 0.001
    amin, amax = 2 * (p - error) / (1 - lo), 2 * (p + error) / (1 - hi)
    assert amin > 0.99
    # The two orders exhaust the sharp response, so the exact amplitude is <= 1.
    assert amin <= 1
    da = max(a - amin, amax - a)
    dw = max(w - acos(hi), acos(lo) - w)

    def prediction(n):
        return hit(a, w, n), da + n * dw / 2 + error + 1e-10

    return [prediction(n) for n in STOPS]


def law(q):
    g = pi / 4
    r = hypot(g, q**2 / 216)
    return (g / r) ** 2, 2 * r


def check(records, sites):
    largest, allowance, calibration = 0.0, 0.0, 0.0
    separation, wrong = 1.0, 1.0
    counts = Counter()
    for row, site in zip(records, sites, strict=True):
        assert row[:4] == site["homes"] + site["charges"]
        assert site["flux"] == 0 and site["loads"] == [1, 1]
        assert all(type(h) is int and 0 <= h <= N for h in row[4:])
        q = abs(row[2] - row[3])
        counts[q] += 1
        p, y, v, u, copied = [h / N for h in row[4:]]
        predictions = forecast(p, y)
        for observed, (pred, radius) in zip((v, u), predictions, strict=True):
            assert abs(pred - observed) < radius
            largest = max(largest, abs(pred - observed))
            allowance = max(allowance, radius)
        assert abs(predictions[-1][0] - copied) > predictions[-1][1]
        separation = min(separation, abs(u - copied))
        # Independent cross-check including the copied arm, without fitting p1 or p2.
        a, w = law(q)
        x = hit(a, w, 1)
        values = [hit(a, w, n) for n in (1, 2, *STOPS)]
        values.append(x + (1 - 2 * x) * hit(a, w, 256))
        for h, value in zip(row[4:], values, strict=True):
            calibration = max(calibration, abs(h / N - value))
        for other in {1, 3, 4} - {q}:
            wrong = min(wrong, abs(y - hit(*law(other), 2)))
    assert counts == {1: 146, 3: 60, 4: 146}
    assert calibration < EPS and wrong > 2 * EPS
    return {
        "pairs": len(records),
        "per_contrast": dict(counts),
        "held": 2 * len(records),
        "largest_error": largest,
        "largest_allowance": allowance,
        "minimum_copy_gap": separation,
        "largest_law_error": calibration,
        "minimum_wrong_contrast_error_at_two": wrong,
        "per_rate_allowance": EPS,
    }


if __name__ == "__main__":
    from . import pair_sites

    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--source", type=Path)
    inputs = parser.parse_args()
    rows = samples()
    if inputs.source:
        assert rows == extract(inputs.source)
    print(json.dumps(check(rows, pair_sites.cases()), indent=2))
