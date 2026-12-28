"""Forecast resolved optical slopes from the commissioning work and two unresolved readings."""

from fractions import Fraction as F
from math import factorial
from pathlib import Path
import argparse
import json
import sys

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent))
from check import (
    ENERGY_ERROR,
    G,
    T,
    clock,
    decode,
    original,
    product,
    public_numbers,
    ratio,
)

STEP = F(1, 32768)
GAIN = 2**31
STRENGTH_GAIN = 2**15
WEIGHTS = (F(8, 5), -F(2, 5), F(8, 105), -F(1, 140))
NUMERICAL = F(1, 10**8)
# Each commonly shifted radial generator has norm at most 1024. Differentiating
# the two-sided overlap nine times gives the sum of their norms to the ninth.
TRUNCATION = (
    256**2
    * 2048**9
    * STEP**8
    * sum(abs(w) * k**9 for k, w in enumerate(WEIGHTS, 1))
    / factorial(9)
)
ERROR = TRUNCATION + sum(map(abs, WEIGHTS)) * (F(1, 2 * GAIN) + NUMERICAL) / STEP


def span(x, e):
    return (x - e, x + e)


def scale(a, k):
    return tuple(sorted((a[0] * k, a[1] * k)))


def add(a, b):
    return a[0] + b[0], a[1] + b[1]


def overlap(a, b):
    return max(a[0], b[0]) <= min(a[1], b[1])


def slopes(words):
    assert len(words) % 4 == 0
    return [
        span(
            sum(w * x for w, x in zip(WEIGHTS, words[i : i + 4], strict=True))
            / (STEP * GAIN),
            ERROR,
        )
        for i in range(0, len(words), 4)
    ]


def work_coherence(observer):
    arm = original()
    words = decode(arm["books"][observer])
    readings = {}
    for tag in ("bound", "pair"):
        # Select the zero and two opposite grating holds for this preparation.
        indices = [
            i for i, label in enumerate(arm["settings"]) if label.startswith(tag + "/")
        ]
        assert [int(arm["settings"][i].split("/")[1]) for i in indices[:3]] == [
            0,
            8,
            -8,
        ]
        selected = [word for i in indices[:3] for word in words[2 * i : 2 * i + 2]]
        means = [F(8 * selected[i + 1] - selected[i], 3 * G * T) for i in (0, 2, 4)]
        readings[tag] = span((means[1] + means[2]) / 2 - means[0], 2 * ENERGY_ERROR)
    return ratio(readings["bound"], scale(readings["pair"], 2))


def analyze(books, who):
    for power in (1, 3, 5, 7):
        assert sum(w * k**power for k, w in enumerate(WEIGHTS, 1)) == int(power == 1)
    C = work_coherence(who)
    bplus, bminus = slopes(decode(books["calibration"]["books"][who]))
    x = add(bplus, scale(bminus, -1))
    y = scale(add(bplus, bminus), F(1, 2))
    u = scale(add(scale(x, 4), scale(y, -1)), F(1, 6))
    v = scale(add(scale(x, 2), y), F(1, 6))
    assert 0 < u[0] and 0 < v[0]
    result = {}
    for state, sign in (("bound", 1), ("staggered", -1)):
        co = scale(C, sign)
        s = product(u, add(co, (-2, -2)))
        d = product(v, add(co, (4, 4)))
        for changed in (False, True):
            label = state + (" detuned" if changed else "")
            codes = decode(books[label]["books"][who])
            assert len(codes) == 13
            strength = span(
                F(codes[0], STRENGTH_GAIN), F(1, 2 * STRENGTH_GAIN) + NUMERICAL
            )
            correction = scale(product(v, strength), F(1, 8))
            observations = slopes(codes[1:])
            pred = [s, d, add(s, d)]
            assert [overlap(a, b) for a, b in zip(pred, observations)] == [
                True,
                not changed,
                not changed,
            ]
            calibrated = (
                [s, add(d, correction), add(add(s, d), correction)] if changed else pred
            )
            assert all(
                a[0] <= b[0] <= b[1] <= a[1]
                for a, b in zip(calibrated, observations, strict=True)
            )
            result[label] = dict(
                strength=strength,
                forecast=pred,
                afterDetuningCorrection=calibrated,
                observed=observations,
            )
    assert len({r["strength"] for r in result.values()}) == 1
    # Any fixed diagonal output perturbation cancels between inputs with
    # identical populations. This comparison needs no detuning measurement.
    contrast_forecast = scale(product(x, C), 2)
    contrasts = {}
    for suffix in ("", " detuned"):
        upper = result["bound" + suffix]["observed"][2]
        lower = result["staggered" + suffix]["observed"][2]
        observed = add(upper, scale(lower, -1))
        assert (
            contrast_forecast[0] <= observed[0] <= observed[1] <= contrast_forecast[1]
        )
        contrasts["detuned" if suffix else "original"] = observed
    return dict(
        totalContrast=dict(forecast=contrast_forecast, observed=contrasts),
        coherence=C,
        unresolved=[bplus, bminus],
        angularHalfWeights=[u, v],
        arms=result,
        slopeError=ERROR,
        truncation=TRUNCATION,
    )


def inspect(books):
    result = analyze(books, "Ada")
    assert result == analyze(books, "Bea")
    for name, arm in books.items():
        assert arm["level"] == 202
        dates = {who: clock(book) for who, book in arm["books"].items()}
        result.setdefault("delivery", {})[name] = {
            "paid": arm["paid"],
            "credits": {who: [v["read"][0], v["read"][-1]] for who, v in dates.items()},
        }
    return public_numbers(result)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--record", action="store_true")
    args = parser.parse_args()
    result = inspect(json.loads((HERE / "books.json").read_bytes()))
    file = HERE / "readings.json"
    if args.record:
        file.write_text(json.dumps(result, indent=2) + "\n")
    assert result == json.loads(file.read_bytes())
    print(json.dumps(result))
