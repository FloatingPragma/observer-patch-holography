"""What the ring contrast implies for the five diagonal readings."""

from math import log, sqrt
import argparse
import json
from pathlib import Path

import numpy as np

from . import echo, face_read as reader, face_trial as trial, flight, outside


def bounds(delta, n, shared, alpha=0.05):
    """Two-sided Hoeffding for two simultaneous differences of probabilities."""
    radius = sqrt(log(4 / alpha) / n)
    lo, hi = max(-1, delta - radius), min(1, delta + radius)
    result = {}
    for key, multiplier in (
        ("ring", 1.0),
        ("front", reader.RATIO),
        ("inside", reader.DIAGONAL),
        ("products", reader.DIAGONAL * outside.gain(shared)),
        ("one_pair", reader.DIAGONAL * outside.gain(shared) * outside.P**2 / 5),
    ):
        result[key] = [lo * multiplier, hi * multiplier]
    # The derivative with respect to the launch mixture is at least
    # log(80/3) times the diagonal contrast when the latter is positive.
    result["entropy_lower"] = result["inside"][0] * log(80 / 3) if lo > 0 else None
    return result


def instruments(page):
    """Each face question contributes all five diagonal products."""
    terms = []
    for (kind, homes), _, bits, before, _ in page:
        if kind != "face":
            continue
        assert set(homes) == trial.FRONT
        y = {h: 1 - ready / outside.P for h, ready in zip(homes, bits, strict=True)}
        terms.append(sum(y[h] * y[10 + (h - 8) % 5] for h in range(10, 15)))
    return dict(products=sum(terms), views=len(terms))


def entropy(d):
    if not 0 < d < 1:
        raise ValueError("Check diagonal frequency")
    return -d * log(d / 5) - (1 - d) * log(1 - d)


def direct(folder, summary):
    # Diagnostic using only the held face bits. Entropy is estimated
    # separately using its diagonal frequency and rotational symmetry.
    cases = reader.runs(folder)
    output = {}
    for name in flight.LAWS:
        arms = []
        entropies = []
        for arm in trial.ARMS:
            samples = []
            for r in cases:
                if r["law"] != name or r["arm"] != arm:
                    continue
                page = reader.deliver(echo.packet(folder, r), trial.FRONT)
                samples.append(instruments(page) | reader.face_read(page, trial.FRONT))
            arms.append(reader.estimate(samples, "products", "views"))
            d, se = reader.estimate(samples, "inside", "views")
            entropies.append([entropy(d), se * abs(log(5 * (1 - d) / d))])
        delta, err = summary["panels"][name]["ring"]
        gain = outside.gain(name == trial.candidate.NAME) * reader.DIAGONAL
        measured = reader.difference(*arms)
        predicted = [gain * delta, gain * err]
        output[name] = dict(
            measured=measured,
            predicted=predicted,
            error=reader.difference(measured, predicted),
            entropy=reader.difference(*entropies),
        )
    return output


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable checks")
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("directory", type=Path)
    parser.add_argument("action", choices=("infer", "compare"))
    args = parser.parse_args()
    base = args.directory
    forecasts = json.loads((base / "forecast.json").read_bytes())
    if args.action == "infer":
        result = {
            name: bounds(
                r["ring"][0], trial.SIZES["ring"], name == trial.candidate.NAME
            )
            for name, r in forecasts["panels"].items()
        }
    else:
        result = direct(base / "face", forecasts)
    print(json.dumps(result))
