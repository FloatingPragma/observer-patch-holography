"""Can the actual appointments support a proposed discriminating echo?"""

from collections import Counter
import json
from pathlib import Path

import numpy as np

from ....unison_reply import front, packet
from ..refinement import chart
from . import held, response

OUT = Path(__file__).with_suffix(".json")
START = 12
MIRRORS = [33, 2, 21]
REPEATS = np.array([7, 6, 1])
WINDOWS = np.array([3, 6, 1])


def proposed(info):
    _, n = chart.bearings(info)
    theta = np.arccos(np.clip(n[MIRRORS] @ n[START], -1, 1))
    # The final location is exactly antipodal.
    np.testing.assert_allclose(n[MIRRORS[2]], -n[START], atol=1e-12)
    theta[-1] = np.pi
    d = 2 * np.arcsin(response.RHO * np.sin(theta / 2))
    total = 2 * REPEATS * d / response.LIGHT
    i, j, k = theta
    u, _, w = WINDOWS / REPEATS
    lower = (WINDOWS[1] - 1) / REPEATS[1]
    surface = u + (w - u) * (j - i) / (k - i)
    chord = u * np.sin(j / 2) / np.sin(i / 2)
    return dict(
        angles=np.rad2deg(theta).tolist(),
        totals=total.tolist(),
        surface_upper=float(surface),
        chord_upper=float(chord),
        required_above=float(lower),
    )


def trips(order, start, far):
    # A tag may wait, move or copy at every visit. One further hit
    # is possible only when it reaches the opposite station.
    best = np.where(start, 0, -1)
    for layer in order:
        for a, b in layer:
            z = max(best[a], best[b])
            if z < 0:
                continue
            goal = far if z % 2 == 0 else start
            best[a] = z + int(goal[a])
            best[b] = z + int(goal[b])
    return int(best[start].max() // 2)


def report():
    counts = [Counter() for _ in MIRRORS]
    rows = []
    for key, (info, tape, _) in held.load():
        faces = np.array(info["faces"])
        start = (faces == START).any(axis=1)
        assert start[8]
        orders = [list(front._contacts(q)) for q in tape["lab"]]
        reading = []
        for idx, (v, p) in enumerate(zip(MIRRORS, WINDOWS, strict=True)):
            far = (faces == v).any(axis=1)
            assert not (far & start).any()
            values = [
                trips(orders[j : j + p], start, far) for j in range(len(orders) - p + 1)
            ]
            counts[idx].update(map(str, values))
            reading.append(values)
        rows.append(dict(seed=key[0], trips=reading))
    return dict(
        receipt=packet.digest(held.paths("held")[0]),
        prediction=proposed(info),
        mirrors=MIRRORS,
        repeats=REPEATS.tolist(),
        periods=WINDOWS.tolist(),
        observed_order_bounds=counts,
        rows=rows,
    )


if __name__ == "__main__":
    data = report()
    print({k: v for k, v in data.items() if k != "rows"})
    OUT.write_text(json.dumps(data, indent=2, allow_nan=False) + "\n")
