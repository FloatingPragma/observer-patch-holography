"""Predict four signed optical readings using only later contacts for their measurement."""

from fractions import Fraction
from math import ceil, floor
from pathlib import Path
from runpy import run_path

import numpy as np

LAB = run_path(str(Path(__file__).resolve().with_name("read.py")))


def verify(traces):
    prefix = 65536
    length = prefix // 4
    radius = length - 2
    red = LAB["red_frequency"](traces["fillable"])
    table, coeff = LAB["basis"](length)
    scale, gain = LAB["TABLE"], LAB["GAIN"]
    t = np.arange(radius + 1, dtype=np.int64)
    source = traces["fillable"].astype(np.int64)
    blank = traces["alreadyFull"].astype(np.int64)
    for n in (3, 4, 5, 6):
        centre = (
            red
            * (Fraction(1, 4) - Fraction(1, n * n))
            / (Fraction(1, 4) - Fraction(1, 9))
        )
        width = Fraction(24, prefix)
        lo, hi = ceil((centre - width) * length), floor((centre + width) * length)
        assert 0 < lo <= hi < length // 2
        sums = np.zeros(radius + 1, dtype=np.int64)
        for j in range(lo, hi + 1):
            sums += table[j * t % length] + table[-j * t % length]
        weights = [c * int(s) for c, s in zip(coeff, sums, strict=True)]
        denominator = length * coeff[0] * scale
        bins = 2 * (hi - lo + 1)
        error = Fraction(
            2 * sum(map(abs, weights)) - abs(weights[0]), gain * denominator
        )
        error += Fraction(4 * bins * (sum(coeff) - coeff[0]), denominator)

        def moment(z, lag):
            # cos(a)cos(b) = [cos(a-b) + cos(a+b)]/2. The two words come from the mounted optical book.
            values = z[abs(lag - t[1:])] + z[lag + t[1:]]
            total = weights[0] * int(z[lag]) + sum(
                w * v for w, v in zip(weights[1:], values.tolist(), strict=True)
            )
            return Fraction(total, gain * denominator)

        # The FFT proposes a lag from the prefix. The proof and every
        # comparison below use exact integer-weighted sums at that single lag.
        half = np.array(weights, dtype=np.float64) / float(denominator)
        kernel = np.concatenate((half[:0:-1], half))
        size = 2 * prefix
        early = np.fft.irfft(
            np.fft.rfft(source[:prefix], size) * np.fft.rfft(kernel, size), size
        )
        first, last = (prefix + radius + 1) // 2, prefix - 1 - radius
        lag = first + int(np.argmax(early[radius + first : radius + last + 1]))
        assert lag - radius >= 0 and lag + radius < prefix
        assert prefix <= 2 * lag - radius and 2 * lag + radius < len(source)

        mass = moment(source, 0)
        early_moment = moment(source, lag)
        assert mass - error > 0 and early_moment - error > 0
        upper = mass + error
        lower = 2 * (early_moment - error) ** 2 / upper - upper
        observed = moment(source, 2 * lag)
        other = moment(blank, 2 * lag)
        assert lower <= observed - error <= observed + error <= upper
        assert all(v + error < lower for v in (Fraction(0), -observed, other))
        print(
            f"n={n}, lag={lag}, predicted ≥ {floor(lower * 1_000_000) / 1_000_000:.6f}, "
            f"measured {float(observed):.6f} ± {ceil(error * 1_000_000) / 1_000_000:.6f}. "
            "erased, reversed and substituted suffixes excluded."
        )
