"""Recover the two spectral centroids without the spatial energy codes, then compare ratios."""

from fractions import Fraction as F
from itertools import product
import gzip
import json
from math import ceil, floor, isqrt
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
TAG = run_path(str(HERE.parent / "read.py"))
UP = TAG["UP"]
GAIN = 2**23 - 1
GAMMA = F(1, 16384)


def load(path):
    return json.loads(gzip.decompress(path.read_bytes()))


def root_upper(x):
    unit = 10**18
    root = F(isqrt(floor(x * unit**2)) + 1, unit)
    assert root**2 >= x
    return root


def detuning(row, port):
    # Cumulative accepted power is unnormalized. The interferometer is
    # measured on equal normalized copies of that same port output.
    power = F(row[1 + port], GAIN) - F(1, GAIN)
    assert power > 0
    bounds = []
    for i, t in enumerate((32, -32, 64, -64)):
        start = 8 + 8 * port + 2 * i
        plus, minus = row[start:start + 2]
        assert plus + minus == GAIN
        observed = F(plus - minus, GAIN * t)
        # For the exact three stages on a unit field, the unnormalized
        # |a-a/(1+t²a²/4)|-weighted norm squared is <= t² gamma³/32.
        ideal = F(t*t, 32) * GAMMA**3 * (1 + F(1, GAIN))
        # For the stored arrays include both pump residuals (one per sector).
        # |bias(a)| <= |a| <= 1600, so its square root amplifies norm
        # error by at most 40. This retains the exact ideal-filter bound.
        finite = (root_upper(ideal) + 40 * F(283, 10**10))**2 / power
        rounding_and_solve = (F(1, GAIN) + F(2, 10**9)) / abs(t)
        radius = finite + rounding_and_solve
        bounds.append((observed - radius, observed + radius))
    result = max(a for a, _ in bounds), min(b for _, b in bounds)
    assert 0 < result[0] < result[1]
    return result


def shared_energy_ratio(row):
    # Linear-fractional in each individual variable with the others fixed.
    # Each vertex gives a single reference and a common pair of gains.
    upstream = UP["open_books"]("books.json.gz")
    decode = UP["PREVIOUS"]["decode"]
    reference = decode(upstream["202"]["p reference"]["books"]["Ada"])[1:3]
    assert reference == decode(upstream["4"]["p reference"]["books"]["Bea"])[1:3]
    all_codes = row[4:8] + reference
    kinetic, attraction = (F("255.12"), F("256.76")), (F("15.85"), F("16.15"))
    calibration = json.loads((TAG["PULSED"].parents[1] / "books.json").read_bytes())["arms"]
    standard_count = 0
    for arm in calibration:
        if arm["label"] == "original" and arm["level"] in (4, 202):
            for book in arm["books"].values():
                estimate = UP["PREVIOUS"]["estimate"](arm["settings"], decode(book))
                for key, endpoints in (("stencilKinetic", kinetic), ("stencilAttraction", attraction)):
                    lo, hi = estimate[key]
                    assert endpoints[0] <= lo <= hi <= endpoints[1]
                standard_count += 1
    assert standard_count == 4
    values = []
    for k, c in product(kinetic, attraction):
        for errors in product((-1, 1), repeat=6):
            words = [v + e for v, e in zip(all_codes, errors, strict=True)]
            red, high, base = [k * words[i] / 2**30 - c * words[i+1] / 2**28 for i in (0, 2, 4)]
            assert red > base and high > red
            values.append((high - base) / (red - base))
    return min(values), max(values)


def outward(pair):
    return f"[{floor(pair[0] * 10**10) / 10**10:.10f}, {ceil(pair[1] * 10**10) / 10**10:.10f}]"


def main():
    prior = load(HERE.parent / "books.json.gz")
    actual = load(HERE / "books.json.gz")
    assert set(actual) == {"4", "202"}
    combined = []
    for level, arms in actual.items():
        assert set(arms) == {"balanced", "balanced reversed", "red", "higher", "higher d reversed",
                             "red-rich", "higher-rich", "blank"}
        for who in ("Ada", "Bea"):
            rows = {}
            for name, bank in arms.items():
                book = bank["books"][who]
                row = UP["PREVIOUS"]["decode"](book)
                assert row[:8] == UP["PREVIOUS"]["decode"](prior[level][name]["books"][who])
                assert len(row) == len(UP["CLOCK"](book)["sample"]) == len(UP["CLOCK"](book)["read"]) == 24
                assert max(book["sampleCredits"]) < min(book["wordCompleteCredits"])
                if level == "202":
                    assert bank["paid"] == 429574 and book["wordCompleteCredits"][-1] == {"Ada": 47581, "Bea": 95610}[who]
                for port in (0, 1):
                    quad = row[8 + 8 * port:16 + 8 * port]
                    if row[1 + port] == 0:
                        assert quad == [0] * 8
                    else:
                        for k in (0, 4):
                            assert quad[k:k+2] == quad[k+2:k+4][::-1]
                rows[name] = row
            combined.append(rows)
    rows = combined[0]
    assert all(group == rows for group in combined)
    assert rows["blank"] == [0] * 24
    assert rows["higher"] == rows["higher d reversed"]
    assert rows["red"][8:16] == rows["balanced"][8:16]
    assert rows["higher"][16:] == rows["balanced"][16:]
    assert all(rows[label][4:] == rows["balanced"][4:]
               for label in ("balanced reversed", "red-rich", "higher-rich"))
    row = rows["balanced"]
    dr, dh = [detuning(row, port) for port in (0, 1)]
    red = F(4, 3) * F(853, 16384)
    nominal = F(27, 20)
    observed = (red * nominal + dh[0]) / (red + dr[1]), (red * nominal + dh[1]) / (red + dr[0])
    energy = shared_energy_ratio(row)
    assert energy[0] < observed[0] < observed[1] < energy[1] < nominal
    quotient = energy[0] / observed[1], energy[1] / observed[0]
    assert quotient[0] > F("0.999988") and quotient[1] < F("1.000010")
    for name, result in (("red detuning", dr), ("higher detuning", dh),
                         ("frequency ratio", observed), ("energy ratio", energy),
                         ("ratio of energy ratio to frequency ratio", quotient)):
        print(name, outward(result))
    return observed, energy, quotient


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    main()
