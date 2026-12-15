"""Ramsey prices of two probe charges sharing one active contact."""

from functools import lru_cache
from itertools import product
import json
from pathlib import Path

import numpy as np
from scipy.linalg import expm

from . import bias_response as b

OUT = Path(__file__).with_suffix(".json")
ROUTES = {4: (3, 7), 5: (3, 8), 7: (1, 8)}
STOPS = (1, 2, 3, 4, 17, 128, 512)
EXTRA = 1 / 500


def cross(model, words, i, j):
    """Whole exchanges and reciprocal writes, restoring intervening labels."""
    for k in (*range(i, j), *range(j - 2, i - 1, -1)):
        words = model.swaps[k, words]
    return words


@lru_cache(maxsize=2)
def stock(f):
    model, _, ids = b.book(f)
    return model, ids[[0, 2]]


def chamber(f, length, control=False):
    model, ids = stock(f)
    left, right = ROUTES[length]
    if left != 1:
        ids = cross(model, ids, 1, left)
    turns = []
    for a, c in product(range(2), repeat=2):
        v = ids
        if a:
            v = cross(model, v, 0, 9)
        if c:
            v = cross(model, v, left, right)
        # Each visit holds both probes. Only 73 and 53 exchange occupations.
        assert np.array_equal(model.swaps[4, v], v[::-1])
        fields = np.array([model.fluxes[i] for i in v])
        assert list(fields[:, 4]) == [f - a - c, f - a - c + 3]
        price = model.electric[v]
        if control:
            price = price + EXTRA * (fields[:, 1] == 0)
        turns.append(np.diag(price) + b.RATE * np.array([[1, -1], [-1, 1]]))
        if c:
            v = cross(model, v, left, right)
        if a:
            v = cross(model, v, 0, 9)
        assert np.array_equal(v, ids)
    return np.array(turns)


def readout(f, length, control=False):
    h = chamber(f, length, control)
    _, launch = np.linalg.eigh(h[0])
    turns = [expm(-1j * x) for x in h]
    rows = []
    for n in STOPS:
        arms = [np.linalg.matrix_power(u, n) @ launch for u in turns]
        # The reference path has the same total dwell. Sum over both
        # final locations of the lower, without a projection onto its launch.
        ports = [
            np.sum(abs(arms[0] + z * other) ** 2, axis=0) / 4
            for other in arms[1:]
            for z in (1, -1j)
        ]
        rows.append(b.rates(np.array(ports).reshape(3, 2, 2)))
    return rows


def analyse(rows):
    """Return joint quotients, for low, high and their equal mixture."""
    raw = 2 * np.array(rows) / b.UNIT - 1
    z = raw[:, :, 0] + 1j * raw[:, :, 1]
    z = np.concatenate((z, z.mean(axis=2, keepdims=True)), axis=2)
    return z, z[:, 2] / (z[:, 0] * z[:, 1])


def read():
    chart, links = b.wiring()
    panels = [
        dict(
            field=f, overlap=length, changed=changed, rates=readout(f, length, changed)
        )
        for f, length, changed in product((0, -1), ROUTES, (False, True))
    ]
    return dict(
        chart=chart,
        path=b.PATH,
        priority=[links[e] for e in b.EDGES],
        stops=STOPS,
        unit=b.UNIT,
        panels=panels,
    )


if __name__ == "__main__":
    OUT.write_text(json.dumps(read(), indent=2) + "\n")
