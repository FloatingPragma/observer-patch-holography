"""Three singleton marks at one end. Two fresh trials with and without the middle count."""

from fractions import Fraction as Q
from functools import cache
import json
from pathlib import Path

import numpy as np

from . import nested_screen as n

OUT = Path(__file__).with_suffix(".json")
HIDDEN = (1888025, -41045072, 0, 6373376)


def monitored(group):
    """Joint probabilities of (middle, final) conditional on a full initial count."""
    y = Q(1, 4) if group == "GHI" else Q(1, 2)
    return {
        (3, 3): Q(1, 4),
        (3, 2): Q(1, 4),
        (2, 3): y / 16,
        (2, 1): 3 * (1 - y) / 16,
        (2, 2): (5 + 2 * y) / 16,
    }


def full(group):
    words = n.basis()[1]
    return np.all(words[:, list(map(n.LABELS.index, group))] == 2, axis=1)


def exterior(group):
    """64 times the interference correction, real and imaginary parts."""
    words = n.basis()[1][full(group)]
    lookup = {tuple(row): j for j, row in enumerate(words)}

    def swap(edge):
        i, j = map(n.LABELS.index, edge)
        w = words.copy()
        w[:, [i, j]] = w[:, [j, i]]
        return np.eye(len(w), dtype=int)[[lookup[tuple(row)] for row in w]]

    x = swap("CD")
    if group == "GHI":
        t, y = swap("BC"), swap("DE")
        a, b = 2 * (x + y), y @ x - x @ y
    else:
        t = swap("DG")
        a, b = 4 * x, 0 * x
    return a + t @ a @ t + t @ b - b @ t, b + t @ b @ t + a @ t - t @ a


@cache
def sources():
    raw, first, den = n.preparation()
    f = n.powers()

    def centred(table):
        v = sum(x * t for x, t in zip(HIDDEN, table[1:8:2], strict=True))
        return 42 * v - v.trace() * n.EYE.astype(object)

    hidden = tuple(centred(z) for z in f)
    return dict(
        reference=(raw, 42 * den),
        cosine1=(first, 42 * den),
        fixed_ends=(hidden, 42**2 * n.DEN * sum(map(abs, HIDDEN))),
    )


def rates(group):
    w = n.basis()[0]
    gram = w.T @ w
    inv = np.rint(360 * np.linalg.inv(gram)).astype(int)
    assert np.array_equal(inv @ gram, 360 * n.EYE)
    z = w[full(group)]
    er, ei = exterior(group)
    out = {}
    for name, ((a, b), den) in sources().items():
        real, imag = (z @ v @ inv @ z.T for v in (a, b))
        assert np.array_equal(real, real.T) and np.array_equal(imag, -imag.T)
        trigger = Q(int(real.trace()), 360 * den)
        correction = Q(int((real @ er - imag @ ei).trace()), 64 * 360 * den)
        out[name] = (trigger, correction)
    return out


def report():
    data = {}
    for group in n.REGIONS:
        row = monitored(group)
        back = row[3, 3] + row[2, 3]
        r = rates(group)
        p, c = r["reference"]
        arms = {}
        for key, radius in (("cosine1", Q(1, 8)), ("fixed_ends", Q(1, 16))):
            dp, dc = r[key]
            arms[key] = [back + (c + t * dc) / (p + t * dp) for t in (-radius, radius)]
        data[group] = dict(
            monitored={f"{x}{y}": v for (x, y), v in row.items()},
            monitored_return=back,
            trigger_and_interference=r,
            unmonitored_low_high=arms,
        )
    return dict(manifest_sha256=n.reg.DIGEST, stops=[0, 5, 10], regions=data)


if __name__ == "__main__":
    OUT.write_text(json.dumps(report(), indent=2, default=str) + "\n")
