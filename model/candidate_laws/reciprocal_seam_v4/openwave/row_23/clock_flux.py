"""Can the positive exchange score move at the measured prompt relay speed?"""

import json
from pathlib import Path

import numpy as np

from ..row_26 import wide_push as w

OUT = Path(__file__).with_suffix(".json")
CUT = 58


def clocks():
    """The immediate-departure echo ruler in units of a continuing write."""
    layers, _ = w.calendar()
    ranks = {j: k for k, layer in enumerate(layers) for j in layer}
    n = w.step.N
    assert len(layers) == 5 and len(ranks) == n - 1
    waits = np.array(
        [1] + [(ranks[j] - ranks[j - 1]) % 5 for j in range(1, n - 1)] + [1]
    )
    offsets = np.r_[0, np.cumsum(5 - waits[:-1] - waits[1:])]
    positions = (5 * np.arange(n) + 1 - waits) / 2
    return waits, offsets, positions


def norm(x):
    return np.sum(abs(x) ** 2, axis=1)


def layer(x, parity):
    """Each column is a weighted single mark. Include the missing outer turns."""
    n = len(x)
    a = np.arange(parity, n - 1, 2)
    b = np.arange(1 - parity, n - 1, 2)
    z = x.copy()
    hop = (1 + 1j) / 2 * (x[a] - x[a + 1])
    z[a] -= hop
    z[a + 1] += hop
    p = np.zeros(n)
    p[a] = p[a + 1] = norm(x[a] - x[a + 1]) / 2
    q = p.copy()
    q[[0, -1]] *= 2
    left = norm(z[b] - x[b + 1])
    right = norm(x[b] - z[b + 1])
    q[b] += left
    q[b + 1] += right
    current = np.zeros(n - 1)
    current[b] = left - right
    return z, q, p, current


def prepared():
    """First six layers, with the full occupied fraction and no hit selection."""
    v, y = w.prepare(22, 1)
    x = y.reshape(len(v), len(v), -1)[w.LOWER] / v[w.LOWER]
    assert np.nonzero(norm(x))[0].max() + 14 < np.nonzero(v)[0].min()
    return np.column_stack((x / np.sqrt(1 + np.linalg.norm(x) ** 2), v))


def report():
    x = prepared()
    d, offset2, radius = clocks()
    counts = (31 + 5 * np.arange(7)[:, None] - offset2) // 2
    q, j = [], []
    for t in range(7):
        x, scores, _, flux = layer(x, t % 2)
        q.append(scores)
        j.append(flux)
    c = CUT
    sites = slice(c, c + 3)
    first = q[4][: c + 2].sum()
    last = q[6][: c + 1].sum()
    gain = -j[5][c] - q[4][c + 1]
    return dict(
        release=w.step.s.RELEASE,
        seed=w.step.s.SEED,
        manifest=w.step.PIN,
        slots=[c, c + 1, c + 2],
        holders=w.step.SITES[sites],
        wait_right=d[sites].tolist(),
        offset_twice=offset2[sites].tolist(),
        first_writes=counts[4, sites].tolist(),
        last_writes=counts[6, sites].tolist(),
        length=float(radius[c + 2] - radius[c]),
        first_through_59=float(first),
        last_through_58=float(last),
        initial_59=float(q[4][c + 1]),
        left_across_58=float(-j[5][c]),
        forecast=float(first + gain),
        excess=float(last - first),
        unit_speed_radius=float(np.max(abs(d - 2.5)) / 2),
        held_currents_65_79=j[4][[65, 79]].tolist(),
    )


if __name__ == "__main__":
    OUT.write_text(json.dumps(report(), indent=2, allow_nan=False) + "\n")
