"""Read the three colour pairs after the positions of the weak members are resolved."""

import json
from itertools import product
import numpy as np
from scipy.linalg import expm
from ...dynamics import RATE, _layers
from ..free_records.box import cli
from ..tie_code.path import path
from ..tie_code.study import patterns, prefix, source, camera, Q

LAYOUTS = tuple(product(range(3), repeat=3))
COUNTS = (0, 1, 2, 4, 8, 16, 37, 64, 128)


def word(layout, p, g):
    w = [1] * 9 + [4 + p]
    for i, k in enumerate(layout):
        w[3 * i + k] = 4 + p if i == g else 5 - p
    return tuple(w)


def outcome(layout):
    w = word(layout, 0, 0)
    for j in (3, 6, 9):
        if w[j - 1] == 1 and w[j] == 1:
            return "colour"
        if w[j - 1] != 1 and w[j] != 1:
            return "weak"
    return "ambiguous" if w[0] != 1 else "identified"


def geometry(mounted):
    chart, _ = source(mounted)
    route, leg = path(mounted)
    seats = route[-10:] + [leg]
    data = json.loads(
        (camera.HERE.parents[1] / "row_04" / "phase-aperture.json").read_bytes()
    )
    levels = {(u, v): p for u, v, p, *rest in data["gateways"] if p}
    edges = list(zip(seats, seats[1:]))
    priorities = [levels[tuple(sorted(e))] for e in edges]
    order = sorted(range(10), key=priorities.__getitem__)
    schedule = [
        [order[k] for k in layer] for layer in _layers([edges[k] for k in order])
    ]
    return chart, seats, priorities, schedule


def motion(w, layers):
    # Vacancy j lies after j occupied positions. All labels keep their block order.
    f = np.asarray(prefix(w))
    total = f[1:-1] @ f[1:-1] + f * f
    charge = np.array(Q)[list(w)]
    core = []
    for j in range(11):
        x = np.arange(10) + (np.arange(10) >= j)
        core.append(charge[abs(x - x[4]) <= 1].sum() / 3)

    def layer(active):
        price = np.diag(total / 108)
        for k in active:
            for j in range(11):
                if j == k or j == k + 1:
                    price[j, j] += RATE
                    price[j, 2 * k + 1 - j] -= RATE
                else:
                    a = k - int(j < k)
                    if w[a] == w[a + 1] == 1:
                        price[j, j] += 2 * RATE
                    else:
                        assert min(w[a], w[a + 1]) == 1
        return expm(-1j * price)

    ops = [layer(m) for m in layers]
    v = np.eye(11, dtype=complex)[:, 0]
    rows = []
    for n in range(max(COUNTS) + 1):
        if n in COUNTS:
            p = abs(v) ** 2
            np.testing.assert_allclose(p.sum(), 1, atol=2e-12, rtol=0)
            rows.append([float(1 - p[0]), float(p[-1]), float(p @ core)])
        v = ops[n % len(layers)] @ v
    return np.array(rows)


def read(mounted=False):
    chart, seats, pr, layers = geometry(mounted)
    classification = {
        k: [list(i + 1 for i in a) for a in LAYOUTS if outcome(a) == k]
        for k in ("identified", "ambiguous", "colour", "weak")
    }
    cases = [x for x in LAYOUTS if outcome(x) == "identified"]
    trials = []
    for p in (0, 1):
        amplitudes = patterns(p)
        raw = np.zeros((len(COUNTS), 3))
        flat = np.zeros_like(raw)
        costs = []
        for a in cases:
            bills = np.zeros(3)
            for g in range(3):
                w = word(a, p, g)
                weight = amplitudes[w[:-1]] ** 2 / 6
                rows = motion(w, layers)
                raw += weight * rows / len(cases)
                flat += rows / (3 * len(cases))
                f = np.asarray(prefix(w))[1:-1]
                for i, h in enumerate((-1, 0, 1)):
                    bills[i] += weight * float((f + h) @ (f + h))
            costs.append(bills.tolist())
        trials.append(
            dict(
                launch="P" if p else "N",
                costs=costs,
                records=[
                    dict(count=n, first_moved=x, last_moved=y, core=z, flat_core=m)
                    for n, (x, y, z), m in zip(
                        COUNTS, raw.tolist(), flat[:, 2].tolist(), strict=True
                    )
                ],
            )
        )
    return dict(
        manifest_sha256=chart["manifest_sha256"],
        seats=seats,
        priorities=pr,
        layers=layers,
        placements=classification,
        chance_on_full_source=len(cases) / 27,
        cases=trials,
    )


if __name__ == "__main__":
    cli(read, __file__)
