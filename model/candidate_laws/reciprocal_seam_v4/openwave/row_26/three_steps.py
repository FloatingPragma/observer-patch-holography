"""First position response to a colour pair on a registered three-holder release."""

from functools import cache
from itertools import pairwise
import json
from pathlib import Path

import numpy as np

from . import mark_dark as dark
from ...dynamics import Sector
from ..row_23 import pair_kick

OUT = Path(__file__).with_suffix(".json")
PATH = pair_kick.PATH[:3]
EDGES = tuple(pairwise(PATH))
FIELDS = (0, -2, -4)


def exterior(f):
    routes = (
        ((2964, 3048, 3051, 3049, 2966, 2967), 1),
        ((2996, 2999, 2998, 2965, 2967), 1 + f),
        ((2966, 2967), 1),
    )
    ext = {}
    for path, amount in routes:
        for edge in pairwise(path):
            ext[edge] = ext.get(edge, 0) + amount
    return [[x, y, n] for (x, y), n in sorted(ext.items())]


@cache
def sector(f, pair=(1, 2)):
    return Sector(EDGES, dict(zip(PATH, (5, *pair), strict=True)), [f, f])


def locations(s):
    return np.array([PATH.index(s.owners[w.index(5)]) for w in s.words])


def columns(s):
    """At location 0 retain both possible orders of the two distinct letters."""
    x = s.launch()
    other = x[s.swaps[1]]
    return np.stack([x, other], axis=1)


def read(s, y):
    return np.array([np.sum(abs(y[locations(s) == j]) ** 2) for j in range(3)])


@cache
def response(f):
    """Third-stop probabilities on input 11 and the coherent joint space 12,21."""
    a, b = sector(f, (1, 1)), sector(f)
    one = read(a, a.evolve(3))
    y = np.stack([b.evolve(3, v) for v in columns(b).T], axis=1)
    effects = []
    for j in range(3):
        out = y[locations(b) == j]
        effects.append(out.conj().T @ out)
    return one, np.stack(effects)


def control(f):
    s = sector(f)
    rows = []
    for parity in (1, -1):
        v = columns(s) @ np.array([1, parity]) / np.sqrt(2)
        history = [read(s, s.evolve(i, v)).tolist() for i in range(4)]
        # Copy the first electric write to an unread pointer, then continue BA.
        copied = np.zeros(3)
        for j in (0, 1):
            y = s.evolve(1, v) * (locations(s) == j)
            for match in (1, 0):
                y = s_unitary(s, match) @ y
            copied += read(s, y)
        rows.append(dict(history=history, copied=copied.tolist()))
    gain = np.dot([0, 1, 2], np.subtract(*[x["history"][3] for x in rows[::-1]]))
    return dict(f=f, exterior=exterior(f), even=rows[0], odd=rows[1], gain=float(gain))


def s_unitary(s, match):
    from scipy.linalg import expm

    return expm(-1j * s._generator(s.layers[match]))


def pool(x):
    """Uniformly choose a B pair on either guide. Trace unchosen holders."""
    blank = 1 / (1 + np.vdot(x, x).real)
    block = np.zeros((2, 2), complex)
    count = 0
    for path in (x.T, x):
        left = path[:, 1:-1:2]
        right = path[:, 2::2]
        v = np.stack((right.ravel(), left.ravel()))
        block += v @ v.conj().T
        count += left.shape[1]
    return count, float(blank), block * (blank / count)


def position(f, block):
    one, effects = response(f)
    return (1 - block.trace().real) * one + np.einsum("kij,ji->k", effects, block).real


def trial(n, width, gain):
    count, blank, block = pool(dark.packet(n, width))
    distributions = [position(f, block).tolist() for f in FIELDS]
    delta = float(response(0)[0][0] - distributions[0][0])
    contact = count * delta / (gain * blank)
    return dict(
        sweeps=n,
        width=width,
        choices=count,
        blank=blank,
        locations=distributions,
        mean_shift=delta,
        inferred=2 * n * contact,
        measured_odd_sum=float(count * (block.trace().real / 2 - block[0, 1].real)),
        copied_source=position(0, np.diag(block.diagonal())).tolist(),
    )


def report():
    waves = pair_kick.c.waves
    links = waves.wiring(False)
    priority = [links[e] for e in EDGES]
    assert priority == [19, 23] and sector(0).layers == ((0,), (1,))
    base = [control(f) for f in FIELDS]
    for arm in base:
        for a, b, _ in arm["exterior"]:
            assert links[a, b] == links[b, a] > 0
    return dict(
        scope="Supplied coherent transfer to a three-write charge detector. Positions count links.",
        manifest_sha256=waves.step.PIN,
        holders=PATH,
        priority=priority,
        controls=base,
        pulse=[
            trial(n, b, base[0]["gain"])
            for b in dark.marks.p.WIDTHS
            for n in (960, 10240)
        ],
    )


if __name__ == "__main__":
    OUT.write_text(json.dumps(report(), indent=2, allow_nan=False) + "\n")
