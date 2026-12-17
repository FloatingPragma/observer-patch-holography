"""Three successive transfers from one four-home World release."""

import json
from math import pi

import numpy as np

from ... import dynamics as law
from ..world import frames, stress

# Observer 0 followed by its neighbours in the order of continuing visits.
NAMES = tuple(stress.BASE + i for i in (1118, 1113, 1106, 1119))
SEATS = [sorted(NAMES).index(k) for k in NAMES]
EDGES = [(SEATS[0], j) for j in SEATS[1:]]
PHASES = ((4, 0, 0), (0, 4, 0), (0, 0, 4), (1, 2, 4))


def registration():
    frames.admit(NAMES)
    rows = [r for r in stress.panel()[2] if NAMES[0] in r["owners"]]
    assert [set(r["owners"]) for r in rows] == [{NAMES[0], k} for k in NAMES[1:]]
    assert [r["depth"] for r in rows] == [6, 15, 19]
    assert [r["flux"] for r in rows] == [0, 0, 0]
    return [r["id"] for r in rows]


def prepare(phases):
    """A fresh all-single pass. Phase units are pi/8, contacts point out."""
    launch = {}
    angles = (0,) if phases is None else (0, *phases)
    for k, phase in enumerate(angles):
        labels = [4] * 4
        labels[SEATS[k]] = 5
        fields = [2 if j == k else -1 for j in (1, 2, 3)]
        [(key, weight)] = law.primary(labels, EDGES, fields).items()
        assert key[:2] == (tuple(labels), tuple(fields)) and weight == 1
        launch[key] = np.exp(1j * phase * pi / 8) / np.sqrt(len(angles))
    assert len(launch) in (1, 4) and len({k[2] for k in launch}) == 1
    return launch


def readings(phases, stop=3, *, copied=False):
    """Marginal tag probabilities from terminal trials. Optional copy at launch."""
    launch = prepare(phases)
    blocks = [{k: z} for k, z in launch.items()] if copied else [launch]
    rates = np.zeros(4)
    for block in blocks:
        for (word, _, _), z in law.release(block, EDGES, stop).items():
            rates[SEATS.index(word.index(5))] += abs(z) ** 2
    assert abs(sum(rates) - 1) < 1e-12
    return rates


def report():
    rows = []
    for phases in PHASES:
        plus = readings(phases)
        minus = readings(np.negative(phases))
        rows.append(
            {"pi_over_8": phases, "plus": plus.tolist(), "minus": minus.tolist()}
        )
    return {
        "manifest": frames.stream.PIN,
        "homes": NAMES,
        "contacts": registration(),
        "sharp": readings(None).tolist(),
        "launch": readings(PHASES[0], 0).tolist(),
        "copied": readings(PHASES[0], copied=True).tolist(),
        "comparisons": rows,
    }


if __name__ == "__main__":
    print(json.dumps(report(), indent=2, allow_nan=False))
