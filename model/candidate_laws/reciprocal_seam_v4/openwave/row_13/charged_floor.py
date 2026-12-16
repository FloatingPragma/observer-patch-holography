"""Any seven-layer path. Exposed neutral seats within a released N or P inventory."""

from itertools import product
import json
from math import hypot, pi, sin
from pathlib import Path

import numpy as np
from scipy.sparse import diags, eye
from scipy.sparse.linalg import expm_multiply

from ... import dynamics

OUT = Path(__file__).with_suffix(".json")
UNIT = 10**8
CAP = {"N": 78, "P": 84}


def blocks(width):
    """All padded pairs of directed translation chains, dropping redundant flank factors."""
    n, m = 9 - width, 5
    for left, right in product((-1, 1), repeat=2):
        for gap in range(1 - m, n + 1):
            walls = [(True, True)] if gap == n else [(True, False), (False, True)]
            for lwall, rwall in walls:
                cells = [(i, j) for i in range(n) for j in range(m) if i <= gap + j]
                index = {pair: k for k, pair in enumerate(cells)}
                a = np.zeros((len(cells), len(cells)), dtype=object)
                for col, (i, j) in enumerate(cells):
                    for di, dj in product((0, left), (0, right)):
                        x, y = i + di, j + dj
                        if (x, y) not in index:
                            continue
                        inner = int(max(i - j, x - y) < gap)
                        u = (
                            (3540 if width == 3 else 2500)
                            if di
                            else flank(inner, lwall and i == 0)
                        )
                        v = 2500 if dj else flank(inner, rwall and j == m - 1)
                        a[index[x, y], col] = u * v
                yield a


def flank(inner, wall):
    return [10000, 7100, 5041][inner + int(not wall)]


def certify(side):
    count = largest = steps = 0
    for a in blocks(4 if side == "N" else 3):
        count += 1
        largest = max(largest, len(a))
        g = a.T @ a
        v = np.ones(len(a), dtype=object)
        for k in range(1, 61):
            w = g @ v
            if all(w < (UNIT * CAP[side] // 100) ** 2 * v):
                break
            v = w
        else:
            raise ValueError("No strict positive-vector certificate")
        steps = max(steps, k)
    return dict(blocks=count, dim=largest, steps=steps, norm_percent=CAP[side])


def replay(side, chart):
    """A sharp control on the registered right end, with the U stocks remote."""
    ids = chart["holders"][1:]
    priorities = chart["priorities"][1:]
    order = sorted(range(len(priorities)), key=priorities.__getitem__)
    slots = np.zeros(len(order), int)
    for i, layer in enumerate(
        dynamics._layers([(ids[k], ids[k + 1]) for k in order]), 1
    ):
        slots[[order[k] for k in layer]] = i
    assert len(ids) == 456 and max(slots) == 7
    run = [1, 1, 5, 1, 1, 1, 5, 1] if side == "N" else [1, 1, 1, 1, 1, 5, 1]
    x = 456 - len(run)
    # No possible charge transfer beyond the retained interval.
    first = x
    for t in range(1, 8):
        if slots[first - 1] == t:
            first -= 1
    assert first >= 446
    positions = ids[446:]
    edges = sorted(range(9), key=priorities[446:].__getitem__)
    labels = [0] * (10 - len(run)) + run
    initial = np.cumsum(np.array(dynamics.CHARGE_THIRDS)[labels])
    initial -= initial[-1]
    sector = dynamics.Sector(
        [(positions[i], positions[i + 1]) for i in edges],
        dict(zip(positions, labels, strict=True)),
        initial[edges],
    )
    v = sector.launch()
    control = v.copy()
    identity = eye(len(v), format="csr")
    for t in range(1, 8):
        h = diags(sector.electric, format="csr")
        withheld = None
        for k, i in enumerate(edges):
            if slots[446 + i] == t:
                gate = dynamics.RATE * (identity - identity[sector.swaps[k]])
                h = h + gate
                if i + 446 == x - 1:
                    withheld = gate
        if withheld is None:
            v, control = expm_multiply(-1j * h, np.column_stack([v, control])).T
        else:
            v = expm_multiply(-1j * h, v)
            control = expm_multiply(-1j * (h - withheld), control)
    words = np.array(sector.words)[:, [sector.owners.index(i) for i in positions]]
    cuts = np.array(sector.fluxes)[:, np.argsort(edges)]
    left = np.maximum.accumulate(words, axis=1)[:, 1:-1] > 0
    right = np.maximum.accumulate(words[:, ::-1], axis=1)[:, -2:0:-1] > 0
    hit = (words[:, 1:-1] == 0) & (cuts[:, 1:] % 4 != 0) & left & right
    j = 1 if side == "N" else 5
    w = hypot(pi / 4, j / 216)
    return dict(
        first=ids[x],
        slots=slots[-11:].tolist(),
        words=len(v),
        hit=float(abs(v) ** 2 @ hit.any(1)),
        prediction=(pi / 4 * sin(w) / w) ** 2,
        blocked=float(abs(control) ** 2 @ hit.any(1)),
    )


def report():
    chart = json.loads(OUT.with_name("front_gap.json").read_text())
    return dict(
        manifest=chart["manifest"],
        cases={k: dict(**certify(k), **replay(k, chart)) for k in CAP},
    )


if __name__ == "__main__":
    OUT.write_text(json.dumps(report(), indent=2) + "\n")
