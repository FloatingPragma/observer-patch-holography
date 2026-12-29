"""Recover long-wave forecasts and moving-packet speeds from the paid books."""

from fractions import Fraction as F
import gzip
import json
from math import ceil, comb, floor
from pathlib import Path
from runpy import run_path


HERE = Path(__file__).resolve().parent
OLD = run_path(str(HERE.parent / "read.py"))
COAST = (
    HERE.parents[2]
    / "particle_identification/energy/rest_pair/isotope/spatial/differential_recoil/free_coast"
)
MOVING = run_path(str(COAST / "read.py"))
G = 2**23 - 1
add, sub, times, divide, point = (
    OLD[k] for k in ("add", "sub", "times", "divide", "point")
)
overlap = OLD["overlaps"]


def book(path):
    with gzip.open(path, "rt") as stream:
        return json.load(stream)


def scale(x, k):
    return times(x, point(k))


def decimal_band(x, digits=13):
    unit = 10**digits
    return F(floor(x[0] * unit), unit), F(ceil(x[1] * unit), unit)


def asin(x):
    """Rational enclosure of asin on the measured residual-phase branch."""
    if x < 0:
        return scale(asin(-x), -1)
    assert x < F(1, 2)
    n = 16
    total = sum(
        F(comb(2 * j, j), 4**j * (2 * j + 1)) * x ** (2 * j + 1) for j in range(n)
    )
    tail = x ** (2 * n + 1) / (1 - x * x)
    return decimal_band((total, total + tail))


def clocks(arm):
    b = arm["books"]
    readings = []
    for who in ("Ada", "Bea"):
        timesheet = MOVING["clock"](b[who])
        words = OLD["DECODER"](b[who])
        assert len(timesheet["sample"]) == len(timesheet["read"]) == len(words)
        assert max(timesheet["sample"]) < min(timesheet["read"])
        readings.append(words)
    assert readings[0] == readings[1]
    return readings[0]


def drift_samples(older, codes):
    coarse = OLD["decode"](older["books"]["Ada"])
    assert coarse == OLD["decode"](older["books"]["Bea"])
    assert len(codes) == 24
    result = []
    for i, (n, purity, c1, s1, c2, s2) in enumerate(
        zip(*[iter(codes)] * 6, strict=True)
    ):
        assert n == 32 * (i + 1) and purity == G and F(n, 256) ** 2 == coarse[i][0]
        low, high = coarse[i][1]
        ref = F(round((low + high) * 512), 1024)
        estimates = []
        for t, cosine, sine in ((64, c1, s1), (256, c2, s2)):
            assert (
                max(abs(low - ref), abs(high - ref)) * t < 1
            )  # radians; no winding ambiguity
            assert cosine > G / 2 and abs(sine) < G / 2
            # A normalized spatial peak can hide at most half a code plus the
            # spatial-meter allowance. Its off-mode survival contribution moves
            # either quadrature by at most twice this fraction.
            error = F(1, 2 * G) + 2 * OLD["PURITY_ERROR"] + F(2, 10**9)
            a = asin(F(sine, G) - error)[0]
            b = asin(F(sine, G) + error)[1]
            estimates.append(decimal_band((ref + a / t, ref + b / t)))
        assert overlap(*estimates)
        result.append((max(y[0] for y in estimates), min(y[1] for y in estimates)))
    return result


def massive_four(y):
    # y is frequency above the same arbitrary clock zero; x=(n/32)^2.
    # Square a positive-branch relation and subtract the value at x=1.
    delta = sub(y[2], y[0])
    small = sub(y[1], y[0])
    f, s = F(3, 8), F(15, 8)
    num = sub(scale(times(delta, delta), f), times(small, small))
    den = sub(small, scale(delta, f))
    B = divide(num, den)  # twice the positive absolute frequency at x=1
    assert B[0] > 0 and delta[0] > 0
    # t=y4-y1. Concavity implies delta <= t <= s*delta. Rationalize its
    # small departure from linear extrapolation to avoid correlated roundoff.
    first = scale(delta, s)
    bound = (delta[0], first[1])
    for _ in range(2):
        corr = divide(
            scale(times(delta, delta), s * (1 - s)), add(add(B, first), bound)
        )
        bound = add(first, corr)
    return decimal_band(add(y[0], bound)), decimal_band(sub(scale(B, F(1, 2)), y[0]))


def audit():
    archive = book(HERE / "books.json.gz")
    older = book(HERE.parent / "books.json.gz")
    coast = book(COAST / "books.json.gz")
    results = {}
    outputs = {}
    for name in ("free", "standard", "traveller"):
        a, b = (clocks(archive[lv][name]) for lv in ("4", "202"))
        assert a == b
        outputs[name] = a
    for name in ("free", "standard"):
        y = drift_samples(older["4"][name], outputs[name])
        assert y == drift_samples(older["202"][name], outputs[name])
        predicted, offset = massive_four(y)
        assert overlap(predicted, y[3]) == (name == "standard")
        results[name] = {
            "measured": y[3],
            "predicted": predicted,
            "offset": offset,
            "error": sub(predicted, y[3]),
        }
        if name == "free":
            shapes = [OLD["kinetic_shape"](n) for n in (32, 96, 128)]
            hopping = divide(sub(y[2], y[0]), sub(shapes[1], shapes[0]))
            local = add(y[0], times(hopping, sub(shapes[2], shapes[0])))
            assert overlap(local, y[3]) and hopping[0] <= 256 <= hopping[1]
            results[name].update(
                kinetic=decimal_band(hopping), local=decimal_band(local)
            )
    raw = outputs["traveller"]
    assert len(raw) == 8
    for level in ("4", "202"):
        outcomes = {key: clocks(arm) for key, arm in coast[level].items()}
        MOVING["measures"](outcomes)
        observations = []
        for i, (a, b) in enumerate(zip(*[iter(raw)] * 2, strict=True)):
            assert a + b == G
            # Complete-book centroid positions provide the independent held
            # displacements. Their individual rounding is already in CODE.
            row = outcomes["interior/" + str(max(0, i - 1) * 256)]
            MOVING["boundary"](row[12])
            j = 0 if i == 0 else 2
            mean = F(row[j + 2] - row[j], 2**18)
            observed = mean - 2 * MOVING["CODE"], mean + 2 * MOVING["CODE"]
            corr = F(a - b, G)
            meter = F(1, G) + F(1, 10**9)
            current = times(scale(hopping, F(1, 16)), (corr - meter, corr + meter))
            # The independent wall bound gives |acceleration|<1e-10 during
            # each unit coast, including any drift of this initial current.
            target = current[0] - F(1, 10**10), current[1] + F(1, 10**10)
            assert overlap(target, observed)
            observations.append((decimal_band(target), decimal_band(observed)))
        if "coasts" in results:
            assert observations == results["coasts"]
        results["coasts"] = observations
    return results


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    for name, readings in audit().items():
        print(name)
        if isinstance(readings, dict):
            for key, pair in readings.items():
                print(key, *(float(v) for v in pair))
        else:
            for forecast, observed in readings:
                print(
                    "predicted",
                    *[float(v) for v in forecast],
                    "observed",
                    *[float(v) for v in observed],
                )
