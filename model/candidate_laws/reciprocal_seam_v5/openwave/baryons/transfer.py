"""Transport two recorded charge channels to a different neutral encounter."""

import json
from math import acos, hypot, pi, sin, sqrt

from ..row_04 import strict_component as source
from . import reaction


def observations():
    """Per original attempt, score a failed guard zero in both channels."""
    homes, route, edges = source.read()
    _, _, left, right, donor = route
    assert source.archived(homes, route, edges)[:2] == (1, 4)
    colour = bytes.fromhex(homes[donor]["visits"])[0]
    trials = source.fresh(homes, route, edges, colour)
    joint = {(1, 4, 4, colour, True): 1, (1, 4, 5, colour, True): 4}
    rates = {}
    success = 0.0
    for key, jump in joint.items():
        weight = trials[key] / sum(trials.values())
        success += weight
        tag = key[2]
        initial = source.law.launch((tag, colour), (0,))
        rates[jump] = []
        for n in (1, 2):
            end = source.law.release(initial, [(left, right)], n)
            # Each tag is identified by charge at the right home. The two
            # initial orientations have different total pair charges.
            rate = sum(
                p
                for (word, _), p in source.law.distribution(end).items()
                if source.law.Q[word[1]] == source.law.Q[tag]
            )
            rates[jump].append(float(weight * rate))
    return [left, right], success, rates


def infer(rates):
    """Positive coefficients on the first arc, blind to both preparation weights."""
    u, v = (acos(sqrt(rates[j][1] / (4 * rates[j][0]))) ** 2 for j in (1, 4))
    return sqrt((256 * u - v) / 255), 2 * sqrt((v - u) / 255)


def forecast(g, chi, half_jump=4):
    angle = hypot(g, half_jump * chi)
    return (g * sin(angle) / angle) ** 2 / 2


def alias(rates):
    # A finite-precision control only. Generate it from the law coefficients.
    g, chi = pi / 4, 1 / 108
    scale = 1 + 46151 * pi / hypot(g, chi / 2)
    drift = []
    for j in (1, 4):
        w = hypot(g, j * j * chi / 2)
        for n, rate in enumerate(rates[j], 1):
            drift.append(abs((g * sin(scale * n * w) / w) ** 2 / 16 - rate))
    return {
        "scale": scale,
        "max_drift": max(drift),
        "held": forecast(g * scale, chi * scale),
    }


def report():
    holders, success, rates = observations()
    g, chi = infer(rates)
    links, _, _ = reaction.guide.registration()
    assert [links[k, k + 1] for k in range(6, 9)] == [4, 5, 43]
    # No use of the separate sharp/strict inversion or its saved forecasts.
    terminal = source.law.distribution(reaction.quartet())
    yes = sum(p for (word, _), p in terminal.items() if source.law.Q[word[-1]] == 1)
    return {
        "manifest": source.stream.PIN,
        "calibration": holders,
        "guard": success,
        "rates": {str(j): line for j, line in rates.items()},
        "exchange": g,
        "electric": chi,
        "holdout": list(reaction.ROUTE),
        "predicted": forecast(g, chi),
        "terminal": float(yes),
        "linear_between_1_and_4": forecast(g, chi, 5),
        "alias": alias(rates),
    }


if __name__ == "__main__":
    print(json.dumps(report(), indent=2))
