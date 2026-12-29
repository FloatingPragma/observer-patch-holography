"""Verify compatible positive spectra and signed predictions on previously unused contacts."""

from fractions import Fraction
from gzip import decompress
import json
from math import isqrt
from pathlib import Path
from runpy import run_path

import numpy as np

HERE = Path(__file__).resolve().parent
books = run_path(str(HERE / "read.py"))["books"]


FREQUENCY = 2**40
WEIGHT = 2**30
GRID = 2**20
AMPLITUDE = 2**29
GAIN = 32767


def cosine_table():
    unit = 2**88
    low = high = 0  # cos(pi/2)
    for _ in range(GRID.bit_length() - 3):
        low = isqrt(unit * (unit + low) // 2)
        high = isqrt(unit * (unit + high) // 2) + 1
    sine_low = isqrt(unit**2 - high**2)
    sine_high = isqrt(unit**2 - low**2) + 1
    # The lower-corner rotation is a contraction. At each step, bound the
    # error in its real/imaginary coordinates and the two fixed-point floors.
    assert GRID * (high - low + sine_high - sine_low + 2) * AMPLITUDE < unit
    table = np.empty(GRID, dtype=np.int64)
    x, y = unit, 0
    for k in range(GRID):
        table[k] = x * AMPLITUDE // unit
        x, y = (low * x - sine_low * y) // unit, (sine_low * x + low * y) // unit
    assert int(np.abs(table).max()) * WEIGHT < 2**62
    return table


def certify(arm, entries, codes, table):
    assert entries and all(
        len(e) == 2 and all(type(v) is int for v in e) for e in entries
    )
    assert all(0 <= f <= FREQUENCY and 0 < w <= WEIGHT for f, w in entries)
    assert sum(w for _, w in entries) == WEIGHT
    frequency, weights = np.array(entries, dtype=np.int64).T
    scale = AMPLITUDE * WEIGHT
    assert (len(codes) - 1) * FREQUENCY + FREQUENCY // (2 * GRID) < 2**63
    assert int(np.min(codes)) >= -GAIN and int(np.max(codes)) <= GAIN
    # The certificate frequencies themselves are exact. Also allow a rate
    # half a frequency bin away, accumulating its phase over the whole book.
    phase_error = Fraction(22, 7) * (
        Fraction(1, GRID) + Fraction(len(codes) - 1, FREQUENCY)
    )
    allowance = (scale * (phase_error + Fraction(2, AMPLITUDE))).__ceil__()

    # Precompute the exact delivered code c as (origin + remainder/GAIN)/scale.
    # Python integers avoid overflow before the large parts cancel.
    origin, remainder = zip(*(divmod(c * scale, GAIN) for c in range(-GAIN, GAIN + 1)))
    origin = np.array(origin, dtype=np.int64)
    remainder = np.array(remainder, dtype=np.int64)
    max_residual = 0
    for start in range(0, len(codes), 256):
        t = np.arange(start, min(start + 256, len(codes)), dtype=np.int64)
        phase = t[:, None] * frequency
        nearest = ((phase + FREQUENCY // (2 * GRID)) // (FREQUENCY // GRID)) % GRID
        estimate = table[nearest] @ weights
        index = codes[t].astype(np.int64) + GAIN
        delta = estimate - origin[index]
        assert int(np.abs(delta).max()) <= scale // GAIN + 2
        residual = np.abs(delta * GAIN - remainder[index])
        max_residual = max(max_residual, int(residual.max()))
    # max_residual/scale is in ADC codes; allowance/scale is in optical units.
    bound = Fraction(max_residual + GAIN * allowance, scale)
    assert bound < 1
    thousandths = (1000 * bound).__ceil__()
    print(
        f"{arm}: {len(entries)} positive atoms, all errors ≤ {thousandths}/1000 ADC code."
    )
    return bound


def recurrence(arm, trace, alternative):
    n = len(trace) // 2
    z = trace.astype(np.int64)
    # The first maximum in the upper half of the prefix fixes the recurrence lag.
    lag = n // 2 + int(np.argmax(z[n // 2 : n]))
    earlier = z[n - lag : n]
    held = z[n : n + lag]
    threshold = 2 * GAIN * (GAIN - int(z[lag]) + 1)
    panels = {
        "observed": held,
        "zero": np.zeros_like(held),
        "reversed sign": -held,
        "other arm": alternative[n : n + lag].astype(np.int64),
    }
    misses = {
        label: int(
            np.count_nonzero(
                np.maximum(np.abs(panel - earlier) - 2, 0) ** 2 > threshold
            )
        )
        for label, panel in panels.items()
    }
    assert misses["observed"] == 0 and all(
        misses[k] > 0 for k in ("zero", "reversed sign", "other arm")
    )
    print(
        f"{arm}: lag {lag}, held indices {n} through {n + lag - 1}, failed comparisons {misses}."
    )
    return lag, misses


def main():
    if not __debug__:
        raise SystemExit("Run with assertions enabled.")
    model = json.loads(decompress((HERE / "measures.json.gz").read_bytes()))
    traces = books()
    assert model.keys() == traces.keys() == {"fillable", "alreadyFull"}
    table = cosine_table()
    for arm, other in (("fillable", "alreadyFull"), ("alreadyFull", "fillable")):
        certify(arm, model[arm], traces[arm], table)
        recurrence(arm, traces[arm], traces[other])
    run_path(str(HERE / "held_bands.py"))["verify"](traces)


if __name__ == "__main__":
    main()
