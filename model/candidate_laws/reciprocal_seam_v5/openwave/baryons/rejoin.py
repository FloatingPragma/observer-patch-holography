"""Terminal two-cut tests of a repeated companion exchange."""

import json
from hashlib import sha256
from math import hypot, pi, sin, sqrt

import numpy as np
from scipy.sparse.linalg import expm_multiply

from ..row_14 import profile
from ..world.frames import admit
from .guide import PATH

UNIT = profile.UNIT
G = pi / 4
RATE = (G * sin(hypot(G, 1 / 24)) / hypot(G, 1 / 24)) ** 2


def terminal(cuts, *branches):
    """Companion U, L, then joint 5-4, 4-5 in that order. Every rate per launch."""
    probabilities = sum(
        (abs(state.reshape(-1, 5, 2)) ** 2).sum(axis=1) for state in branches
    )
    assert np.max(abs(probabilities.sum(axis=0) - 1)) < 1e-11
    pair = cuts[:, 7] == 3
    upper, lower = (cuts[:, 8] == e for e in (0, 3))
    return np.array([upper, lower, pair & upper, pair & lower]) @ probabilities


def mismatch(p, q):
    """Least orthogonal weight forced by one binary question."""
    return (sqrt(p * (1 - q)) - sqrt(q * (1 - p))) ** 2


def compare(rows, arm):
    p, q = rows[arm][3][:2]
    x, y = rows[arm][6][2:]
    assert np.max(abs(rows[arm][6][:2] - [p, q])) < 1e-11
    a, b = rows["N"][2][2], rows["P"][2][3]
    ordinary = (1 - RATE) * x + RATE * y
    limit = 2 * sqrt(RATE * (1 - RATE) * p * q * a * b)
    return [
        (p + q) * max(a, b),
        p * a + q * b,
        x + y,
        x / p,
        y / q,
        mismatch(x / p, a),
        mismatch(y / q, b),
        ordinary,
        rows[arm][7][2] - ordinary,
        limit,
    ]


def report():
    raw = profile.METER.read_bytes()
    ref = json.loads(raw)
    profile.register(ref)
    assert admit(PATH) and list(PATH) == ref["holders"]
    g = profile.source.guide(False)
    words, _, _, cuts = g.data
    assert np.array_equal(cuts, np.cumsum(np.array(profile.v5.Q)[words], axis=1))
    assert np.array_equal(
        cuts[:, 7] == 3, (np.sort(words[:, 8:]) == [4, 5]).all(axis=1)
    )
    lines = [profile.line(g, ref, key, label)[0] for key, label in (("N", 4), ("P", 5))]
    current = np.column_stack(lines)
    rows = {"N": {}, "P": {}}
    held = None
    for step in range(1, 8):
        h = g.generator(ref["layers"][(step - 1) % 4])
        current = expm_multiply(-1j * h, current)
        if step in (2, 3, 6, 7):
            for key, reading in zip(rows, terminal(cuts, current).T, strict=True):
                rows[key][step] = reading
        if step == 2:
            parked = current
            for k in (2, 3, 0, 1):
                parked = expm_multiply(
                    -1j * g.generator(profile.source.LAYERS[k]), parked
                )
        if step == 6:
            held = current
    assert held is not None
    # Optional control on separate releases. Copy one bit before the last visit.
    keep = np.repeat(cuts[:, 8] == 0, 5)[:, None]
    marked = terminal(
        cuts, *(expm_multiply(-1j * h, held * mask) for mask in (keep, ~keep))
    )
    return {
        "manifest": profile.stream.PIN,
        "line_source_sha256": sha256(raw).hexdigest(),
        "readers": list(PATH[7:]),
        "unit": UNIT,
        "hop": round(RATE * UNIT),
        "columns": ["E8=0", "E8=3", "E7=3,E8=0", "E7=3,E8=3"],
        "tests": [
            "coarse_ceiling",
            "fine_prediction",
            "pair_rate",
            "54_given_4",
            "45_given_5",
            "outside_N",
            "outside_P",
            "mixed_54",
            "excess_54",
            "two_line_interference_bound",
        ],
        "arms": {
            key: {
                "parked_6": profile.record(terminal(cuts, parked)[:, j]),
                "stops": {str(t): profile.record(x) for t, x in rows[key].items()},
                "control_7": profile.record(marked[:, j]),
                "comparison": profile.record(compare(rows, key)),
            }
            for j, key in enumerate(rows)
        },
    }


if __name__ == "__main__":
    print(json.dumps(report(), indent=2))
