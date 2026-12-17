"""Conditional four-home World playback. One extra local bit on one arm only."""

import json
from itertools import pairwise
from pathlib import Path

import numpy as np
from scipy.linalg import expm

from . import field_extra as path

OUTPUT = Path(__file__).with_suffix(".json")
SOURCES = (787, 1106, 1113, 1119)
LOCATORS = [(2, 0, 2), (1, 0, 1), (0, 3, 2), (1, 1, 1)]


def series(labels):
    """Use the registered electric prices on all three links at every visit."""
    edges = list(pairwise(path.PATH))
    s = path.dynamics.Sector(edges, dict(zip(path.PATH, labels, strict=True)), [0] * 3)
    assert s.owners == path.PATH and s.layers == ((0,), (1,), (2,))
    gates = [expm(-1j * s._generator(layer)) for layer in s.layers]
    hits = np.array([[w[i] == 5 for w in s.words] for i in range(4)])
    state = s.launch()[:, None]  # columns are mutually exclusive detector records
    free, copied = [], []
    for n in range(3):
        if n:
            for k, gate in enumerate(gates):
                state = gate @ state
                if (n, k) == (1, 0):
                    state = np.column_stack(
                        (state[:, 0] * hits[0], state[:, 0] * ~hits[0])
                    )
        # Recombination with no copy, versus an unread yes/no copy at 785.
        free.append(hits @ abs(state.sum(axis=1)) ** 2)
        copied.append(hits @ (abs(state) ** 2).sum(axis=1))
    return {
        "free": np.round(free, 13).tolist(),
        "copied": np.round(copied, 13).tolist(),
    }


def report():
    rows = path.registration()
    archive = path.a.ldc(rows)
    answers = {
        (t[0], p[0], load): (k, t, point)
        for k, load, t, p, point in archive["rows"]
        if t[0] <= 2
    }
    assert len(answers) == len(path.a.ball(lambda i: path.a.links(rows[i]), 1118, 2))
    selected = [answers[q] for q in LOCATORS]
    homes = [k for k, _, _ in selected]
    assert homes == [path.a.BASE + h for h in path.PATH]
    mass = path.acceptance(rows)
    labels = [rows[h][4] for h in SOURCES]
    assert labels == [1, 5, 4, 2]
    order = [[i, i + 1] for i in range(3)]
    return {
        "manifest": archive["manifest"],
        "homes": homes,
        "point": [x for _, _, x in selected],
        "counts": [t for _, t, _ in selected],
        "firstReports": [list(x) for x in LOCATORS],
        "archivedLoads": [bytes.fromhex(rows[h][3])[1] for h in path.PATH],
        "admission": [mass.numerator, mass.denominator],
        "contactOrder": order,
        "visitsPerList": [sum(i in edge for edge in order) for i in range(4)],
        "status": "Archive refused. Prediction conditional on fresh sharp starts passing the guard.",
        "clock": "Completed lists 0, 1, 2. Count further local visits from activation.",
        "detector": "Probability of the unique charge -3 in thirds, on separate terminal trials.",
        "copy": "Only after contact 0 to 1 of list one, copy the negative-charge bit at 0 once.",
        "calibration": "Sharp input with distinct positive colours. Charge readings alone do not fix this.",
        **series(labels),
        "sameColourControl": series([1, 5, 4, 1]),
    }


if __name__ == "__main__":
    OUTPUT.write_text(json.dumps(report(), indent=2) + "\n")
