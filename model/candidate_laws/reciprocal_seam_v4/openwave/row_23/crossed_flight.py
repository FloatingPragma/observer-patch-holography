"""Joint sharp terminal hits after two released marks cross at their flight fronts."""

import json
from pathlib import Path

import numpy as np
from scipy.linalg import expm

from . import double_front, price_distance

OUT = Path(__file__).with_suffix(".json")
PATH = double_front.pair.PATH
EDGES = double_front.pair.EDGES
# (first sender, write, half receiver separation). Last two are checks on
# separation at fixed overlap, then absence of an overlapping link.
PANELS = tuple((s, n, 1) for n in range(2, 6) for s in range(0, 11 - 2 * n, 2)) + (
    (0, 3, 2),
    (0, 3, 3),
)


def apparatus(charge):
    if charge == 1:
        sector, _ = double_front.apparatus()
    else:
        assert charge == -3
        sector, _, _ = price_distance.guide(double_front.pair.c.waves.wiring(False), 1)
    other = 2 if charge == 1 else 5
    xy = np.array(
        [
            [PATH.index(sector.owners[word.index(t)]) for t in (1, other)]
            for word in sector.words
        ]
    )
    return sector, xy


def records(sector, xy, control):
    lookup = {tuple(z): j for j, z in enumerate(xy)}
    extra = np.zeros(len(xy))
    if control == "one_body":
        extra = 0.17 * np.sin(xy[:, 0]) + 0.13 * np.cos(xy[:, 1])
    elif control == "cut":
        extra = np.array(sector.fluxes)[:, sector.edges.index(EDGES[2])] ** 2 / 216
    else:
        assert control in ("native", "late")
    layers = [
        expm(-1j * (sector._generator(row) + np.diag(extra))) for row in sector.layers
    ]
    tape = [np.eye(len(xy))]
    for step in range(5):
        op = layers[step % 2]
        if control == "late" and step == 3:
            change = np.array(sector.fluxes)[:, sector.edges.index(EDGES[5])] ** 2 / 216
            op = expm(-1j * (sector._generator(sector.layers[1]) + np.diag(change)))
        tape.append(op @ tape[-1])
    table = []
    for s, n, j in PANELS:
        end = lookup[s + n, s + n + 2 * j]
        rates = []
        for y in (s + 2 * j, s + 2 * j + 2 * n - 1):
            a, b = tape[n][end, [lookup[s, y], lookup[s + 2 * n - 1, y]]]
            rates.append(
                (abs(a + b * np.array([1, 1j, -1, -1j])) ** 2 / 2).round(14).tolist()
            )
        table.append(rates)
    return table


def fringes(table):
    a, b, c, d = np.moveaxis(np.asarray(table), -1, 0)
    return (a - c + 1j * (b - d)) / 2


def phases(table):
    first, second = fringes(table).T
    return np.angle(first * second.conj())


def recover(positive, lower):
    """Remove any common encounter phase. Assumes a short branch of the result."""
    return np.angle(np.exp(1j * (phases(lower) - phases(positive)))) / 4


def predict(raw):
    """Predict longer flights using only the first seven measured phases."""
    prices = np.zeros(7)
    prices[::2] = raw[:4]
    prices[1::2] = (raw[4:7] - raw[0:3] - raw[1:4]) / 3
    held = []
    for s, n, j in PANELS[7:]:
        m, c = n - j, s + n + j - 1
        weights = np.maximum(2 * m - 1 - 2 * abs(np.arange(2, 9) - c), 0)
        held.append(weights @ prices)
    return prices, np.asarray(held)


def report():
    guides = [apparatus(charge) for charge in (1, -3)]
    readings = {}
    for control in ("native", "one_body", "cut", "late"):
        plus, lower = [records(*g, control) for g in guides]
        raw = recover(plus, lower)
        prices, held = predict(raw)
        readings[control] = dict(
            positive=plus,
            lower=lower,
            exposure=raw.round(11).tolist(),
            prices=prices.round(11).tolist(),
            held_prediction=held.round(11).tolist(),
        )
    return dict(path=PATH, panels=PANELS, readings=readings)


if __name__ == "__main__":
    OUT.write_text(json.dumps(report(), indent=2) + "\n")
