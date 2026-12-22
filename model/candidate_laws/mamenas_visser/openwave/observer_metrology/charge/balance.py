"""A finite Fourier momentum reader and a separate clock for the test body's kinetic work."""

from functools import cache
from itertools import permutations
from math import comb
import numpy as np

SHOTS = 2**21
RADIUS = float(np.sqrt(np.log(2 * 32768 / 0.01) / (2 * SHOTS)))
ROTOR = 41
CLK = 512


def interval(mean, width):
    return [float(mean), float(mean - width), float(mean + width)]


def divide(a, b):
    if b[1] <= 0:
        raise ValueError("unresolved positive calibration")
    ends = [x / y for x in a[1:] for y in b[1:]]
    return [a[0] / b[0], min(ends), max(ends)]


def hist(counts):
    return {str(k): int(n) for k, n in counts if n}


def mean(h):
    return sum(int(k) * n for k, n in h.items()) / SHOTS


def impulse_law(word, host, arm):
    n = len(word)
    loaded = sum(word)
    h = sum(host) / len(host)
    if len(host) != 3:
        raise ValueError("expected three calibrated reference slots")
    if arm == "distributed":
        return {3 * loaded - n * sum(host): 1.0}
    if arm == "same_slot":
        return {3 * (loaded - n * b): host.count(b) / 3 for b in set(host)}
    if arm == "fresh_slots":
        return {
            3 * loaded - k: comb(3 * n, k) * h**k * (1 - h) ** (3 * n - k)
            for k in range(3 * n + 1)
        }
    if arm == "without_replacement":
        if n != 3:
            raise ValueError("this arm resolves one slot per constituent")
        totals = [
            3 * sum(m - b for m, b in zip(word, ref, strict=True))
            for ref in permutations(host)
        ]
        return {j: totals.count(j) / len(totals) for j in set(totals)}
    if arm == "off":
        return {0: 1.0}
    raise ValueError(arm)


@cache
def kick_probabilities(initial, kick):
    x = np.arange(ROTOR)
    incoming = np.exp(2j * np.pi * initial * x / ROTOR) / np.sqrt(ROTOR)
    field = np.exp(2j * np.pi * kick * x / ROTOR)
    return abs(np.fft.fft(field * incoming, norm="ortho")) ** 2


@cache
def clock_effect(momentum):
    # Phase estimation reads p² Fourier clock cycles, with a 512-slot hand.
    t = np.arange(CLK)
    hand = np.exp(2j * np.pi * momentum**2 * t / CLK) / np.sqrt(CLK)
    return abs(np.fft.fft(hand, norm="ortho")) ** 2


def rotor_bank(law, polarity, offset, energy, rng, n):
    p = sum(w * kick_probabilities(offset, polarity * k) for k, w in law.items())
    indices = np.rint(np.fft.fftfreq(ROTOR) * ROTOR).astype(int)
    possible = abs(indices - offset) <= 3 * n
    if np.sum(p[~possible]) > 1e-13:
        raise ArithmeticError("impulse exceeds the physical contact bound")
    if energy:
        out = sum(
            v * clock_effect(int(k))
            for k, v in zip(indices[possible], p[possible], strict=True)
        )
        number = np.arange(CLK)
        readable = number <= (abs(offset) + 3 * n) ** 2
        if out[~readable].sum() > 1e-13:
            raise ArithmeticError("quadratic clock alias")
        read = out[readable]
        bins = number[readable]
    else:
        read = p[possible]
        bins = indices[possible]
    return hist(zip(bins, rng.multinomial(SHOTS, read / read.sum()), strict=True))


def read(word, host, arm, rng):
    return read_kicks(impulse_law(word, host, arm), len(word), rng)


def read_kicks(law, n, rng):
    counts = {}
    for pol in (-1, 1):
        counts[str(pol)] = {
            "momentum": rotor_bank(law, pol, 0, False, rng, n),
            "energy": {
                str(k): rotor_bank(law, pol, k, True, rng, n) for k in (-2, 0, 2)
            },
        }
    s = counts["1"]
    r = counts["-1"]
    p = (mean(s["momentum"]) - mean(r["momentum"])) / 2
    # H(p)=p² in the independently read kinetic clock; uncalibrated impulse in its units.
    a = (
        mean(s["energy"]["2"])
        - mean(s["energy"]["-2"])
        - mean(r["energy"]["2"])
        + mean(r["energy"]["-2"])
    ) / 16
    b = (mean(s["energy"]["0"]) + mean(r["energy"]["0"])) / 2
    return {
        "counts": counts,
        "raw": {
            "momentum": interval(p, 6 * n * RADIUS),
            "work_odd": interval(a, (2 + 3 * n) ** 2 * RADIUS / 4),
            "work_even": interval(b, (3 * n) ** 2 * RADIUS),
        },
    }


def in_units(row, reference):
    ref = reference["raw"]
    calibrated = {k: divide(v, ref[k]) for k, v in row["raw"].items()}
    a, b = calibrated["work_odd"], calibrated["work_even"]
    low_sq = 0 if a[1] <= 0 <= a[2] else min(a[1] ** 2, a[2] ** 2)
    calibrated["impulse_variance"] = [
        b[0] - a[0] ** 2,
        b[1] - max(a[1] ** 2, a[2] ** 2),
        b[2] - low_sq,
    ]
    return calibrated


def spatial_record(word, host, weights, orientation, unit, rng):
    # Reversed slots describe the same wired triple seen by a reflected profile.
    words = {"forward": (word,), "reverse": (word[::-1],), "blind": (word, word[::-1])}
    kicks = [
        sum(g * (3 * m - sum(host)) for m, g in zip(v, weights, strict=True))
        for v in words[orientation]
    ]
    law = {k: kicks.count(k) / len(kicks) for k in set(kicks)}
    entry = read_kicks(law, sum(abs(g) for g in weights), rng)
    entry["calibrated"] = in_units(entry, unit)
    return entry
