"""Three-even colour records at the first two visits and a finite wall bound."""

import json
from math import hypot, pi, sin
from pathlib import Path

import numpy as np

from . import credit_sector as c

OUT = Path(__file__).with_suffix(".json")
LEVELS = {"N": (12, 16), "P": (30,)}
AB = ((2, 6), (1, 5, 7))
SCALE = 10**10


def transfer(d):
    h = hypot(pi / 4, d / 216)
    return (pi * sin(h) / (4 * h)) ** 2


def meet(word, links):
    return sum(
        word[k] == word[k + 1] == 1 and word[:k].count(1) in (1, 3) for k in links
    )


def layouts(side):
    return sorted(w[-10:] for price in LEVELS[side] for w in c.seeds(side, price))


def forced(side):
    """Check the pivot in every A orbit without an immediate crossing."""
    words = layouts(side)
    counts = [0, 0, 0]
    for w in words:
        if meet(w, AB[0]):
            counts[0] += 1
            continue
        start = (1, 1, 5 if side == "N" else 4, 1)
        k = 2 if w[:4] == start else 6
        if k == 6:
            assert side == "N" and w[6:] == (1, 5, 1, 1)
        counts[1 if k == 2 else 2] += 1
        orbit = {w}
        for j in AB[0]:
            orbit |= {a[:j] + a[j : j + 2][::-1] + a[j + 2 :] for a in orbit}
        for a in orbit:
            if a[k] != w[k]:
                assert a not in words and meet(a, AB[1])
                # Hold the other link fixed for this price difference.
                swapped = a[:k] + a[k : k + 2][::-1] + a[k + 2 :]
                diff = c.g.price((0,) * 8 + swapped) - c.g.price((0,) * 8 + a)
                assert abs(diff) == (8 if side == "N" else 1)
    return counts


def run(side):
    panel, _ = c.pc.idle.packed.t.f.panel(side)
    lines = c.pc.idle.lines
    path = lines.N_PHASE if side == "N" else lines.P_PHASE
    data, x = lines.lines(side, json.loads(path.read_bytes()))
    assert np.array_equal(data[0], panel.data[0])
    ident = np.eye(5)
    even = np.linalg.multi_dot([(ident + panel.signs[i]) / 2 for i in (0, 2, 4)])
    ray = even[:, np.argmax(even.diagonal())]
    ray /= np.linalg.norm(ray)
    rows = {tuple(w): i for i, w in enumerate(data[0])}
    ids = [rows[w] for w in layouts(side)]
    # First two columns unprobed, then launch yes. Their difference is launch no.
    size = 4 + len(ids)
    y = np.zeros((len(rows), 5, size), complex)
    y[:, :, :2] = x
    y[:, :, 2:4] = ray[:, None] * (ray @ x)[:, None]
    y[ids, :, 4 + np.arange(len(ids))] = ray
    floors = []
    for links in AB:
        y = (panel.layer(links) @ y.reshape(-1, size)).reshape(y.shape)
        observed = ray @ y
        z = observed[:, 4:]
        floors.append(float(1 - np.linalg.eigvalsh(z.conj().T @ z)[-1]))
    bound = 3 * transfer(8 if side == "N" else 1) / 8
    np.testing.assert_allclose(floors, [0, bound], rtol=0, atol=1e-12)

    def probe(v):
        a, b = v.T
        return [
            round(SCALE * np.vdot(t, t).real)
            for t in (a, b, (a + b) / np.sqrt(2), (a + 1j * b) / np.sqrt(2))
        ]

    free, yes = np.split(observed[:, :4], 2, axis=1)
    return dict(
        layouts_by_witness=forced(side),
        tagged_min_B_loss=round(bound, 12),
        free=probe(free),
        launch_yes=probe(yes),
        launch_no=probe(free - yes),
    )


def denominator(width):
    """A lower bound on the largest contact rate is its inverse."""
    return (6 * (6**width - 1) // 5 - width) // 5


def report():
    homes, slots = c.g.first.d.launch.n.chart()
    assert slots[445] == 3
    for idx, group in enumerate(AB, 1):
        assert tuple(np.flatnonzero(slots[446:] == idx)) == group
    return dict(
        scale=SCALE,
        holders=homes[446:],
        denominator_digits={str(w): len(str(denominator(w))) for w in (448, 451)},
        **{side: run(side) for side in LEVELS},
    )


if __name__ == "__main__":
    OUT.write_text(json.dumps(report(), indent=2) + "\n")
