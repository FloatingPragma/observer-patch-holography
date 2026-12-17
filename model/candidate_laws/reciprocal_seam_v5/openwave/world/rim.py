"""Predict the withheld contact 10 from three signed rates at boundary contact 9."""

import json
from collections import Counter
from functools import cache
from math import prod
from pathlib import Path

import numpy as np
from flint import arb

from ... import dynamics as law
from . import frames, stress

OUT = Path(__file__).with_suffix(".json")


def register():
    names, edges, rows = stress.panel()
    survey = json.loads((OUT.parents[1] / "echo" / "survey.json").read_bytes())
    assert survey["manifest"] == frames.stream.PIN and survey["sites"] == names
    region = survey["distance"][names.index(1115)]
    cuts = [k for k, (a, b) in enumerate(edges) if (region[a] <= 3) != (region[b] <= 3)]
    assert cuts == [5, 6, 9] and all(region[i] <= 3 for i in edges[10])
    assert [[names[i] for i in edges[k]] for k in (9, 10)] == [
        [1106, 1107],
        [1118, 1119],
    ]
    first = {}
    labels = list(zip(law.LOADS, law.Q, strict=True))
    for row in rows:
        for h, x, q in zip(
            row["owners"], row["incoming"], row["charges_in"], strict=True
        ):
            first.setdefault(h - stress.BASE, labels.index((x, q)))
    assert first[1106] == 5
    return names, edges, first, cuts


@cache
def pulse(edge, stocks, field, jump):
    """Read the final field minus its sharp starting value. Never release a double."""
    if 6 in stocks:
        return np.zeros(3)
    s = law.Sector([edge], dict(zip(edge, stocks, strict=True)), [field])
    hit = np.array([v[0] - field == jump for v in s.fluxes])
    one = abs(s.evolve(1)) ** 2
    two = abs(s.evolve(2)) ** 2
    # Separate fresh copy. Record order after visit 1, then forget the result.
    unread = sum(
        weight * abs(s.evolve(1, state)) ** 2
        for weight, state in zip(one, np.eye(len(one)), strict=True)
    )
    return np.array([one @ hit, unread @ hit, two @ hit])


def amplitudes(rates):
    """Cohort scale cancels from the one-visit hop and squared cosine."""
    first, unread, two = map(arb, rates)
    if not first > 0:
        raise ValueError("No signed pulse")
    p = 1 - unread / (2 * first)
    a = 1 - 6 * first / p
    w = (two / (4 * first)).sqrt().acos()
    return p, a, w


def forecast(rates, reflected=False):
    p, a, w = amplitudes(rates)
    if reflected:
        w = arb.pi() - w
    g = w * p.sqrt() / w.sin()
    chi = 2 * (w**2 - g**2).sqrt() / 9
    z = (g**2 + (8 * chi) ** 2).sqrt()
    return a, g, chi, a * (g * z.sin() / z) ** 2 / 2


def forecast_exterior(rates):
    """Full predecessor list with the native exterior conditional weights."""
    return forecast([arb(r) * 8 / 15 for r in rates])


def collect(marker):
    names, edges, first, cuts = register()
    first[1106] = marker
    form = [first[n] for n in names]
    mass = Counter()
    bins = [Counter() for _ in range(3)]
    for (x, f, t), v in law.primary(form, edges, [0] * len(edges)).items():
        if f[4] != 3:
            continue
        denominator = prod(1 << abs(m - n) for _, _, m, n, _ in t)
        assert 16384 % denominator == 0 and abs(denominator * abs(v) ** 2 - 1) < 1e-12
        cell = (((2, 1), 0), ((2, 1), 4), ((1, 1), 0)).index((t[10][2:4], f[10]))
        B = sum(t[k][2:4].count(1) for k in cuts)
        assert B + (cell == 2) == 3
        wt = 16384 // denominator
        mass[cell] += wt
        a, b = edges[9]
        c, d = edges[10]
        bins[cell][x[a], x[b], f[9], x[c], x[d], f[10]] += wt
    cells = []
    for cell, group in enumerate(bins):
        hits = np.zeros(3)
        held = 0.0
        coherent_51 = 0
        rim = Counter()
        for (a, b, f, c, d, h), wt in group.items():
            rim[a, b, f] += wt
            if (c, d, h) == (5, 1, 0):
                coherent_51 += wt
            hits += wt * pulse((stress.BASE + 1106, stress.BASE + 1107), (a, b), f, 3)
            held += (
                wt * pulse((stress.BASE + 1118, stress.BASE + 1119), (c, d), h, 4)[0]
            )
        cells.append(
            {
                "mass": mass[cell],
                "start_51_at_zero": coherent_51,
                "rim_inputs": [[*k, v] for k, v in sorted(rim.items())],
                "plus_three": list(hits / mass[cell]),
                "held_plus_four": held / mass[cell],
            }
        )
    return cells


def mix(cells, weights):
    probs = np.array(weights) / sum(weights)
    return probs @ np.array([x["plus_three"] for x in cells]), float(
        probs @ [x["held_plus_four"] for x in cells]
    )


def report():
    cells = collect(5)
    control = collect(1)
    rates, held = mix(control, [3, 3, 2])
    assert [x["mass"] for x in control] == [x["mass"] for x in cells]
    return {
        "manifest": frames.stream.PIN,
        "cells": cells,
        "colour_control": [*rates, held],
    }


if __name__ == "__main__":
    print(json.dumps(report(), indent=2))
