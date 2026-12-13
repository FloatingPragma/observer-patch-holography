"""The three possible minority positions and their two boundary sign observations."""

from itertools import product
from math import sqrt

import numpy as np

from ....reciprocal_seam.electric import repair_terms
from ..contact_price.release import paths
from ..tie_code.study import source, signed
from ..free_records.box import cli

EVEN = np.array([-1.0, 2.0, -1.0]) / sqrt(6)
ODD = np.array([1.0, 0.0, -1.0]) / sqrt(2)
UNIFORM = np.ones(3) / sqrt(3)
PLANE = np.column_stack((EVEN, ODD))


def columns(p):
    # Undo the previous minority weights, keeping all internal and colour signs.
    for word, amplitude in signed(p).items():
        group = word.index(4 + p) // 3
        yield word + (4 + p,), group, amplitude // (-1, 2, -1)[group]


def boundary(p, cut):
    support = {w: (j, a) for w, j, a in columns(p)}
    h = np.zeros((3, 3), int)
    for w, (j, a) in support.items():
        out = list(w)
        out[cut - 1], out[cut] = out[cut], out[cut - 1]
        if tuple(out) in support:
            k, b = support[tuple(out)]
            h[k, j] += a * b
    return h


def pairs():
    # Two identical strict columns, sorted as A,companion and B,C.
    # Keep the coin records separate and condition only on their own outcome.
    writes = list(repair_terms(6, 0, 0))
    assert {t.collar for t in writes} == {(0, 2), (1, 2)}
    data = {}
    for r, s in product(writes, repeat=2):
        words = (r.left, s.left, s.right)
        j = words.index(r.right)
        key = (r.collar[0], s.collar[0], r.right)
        z = data.setdefault(key, np.zeros(3))
        z[j] += float(r.amplitude * s.amplitude)
    return data


def read(mounted=False):
    chart, _ = source(mounted)
    seats, _, _ = paths(mounted)
    signs = [boundary(0, j) for j in (3, 6)]
    for j, h in zip((3, 6), signs, strict=True):
        assert np.array_equal(h, boundary(1, j))
    assert all(np.all(h % 144 == 0) for h in signs)
    measured = sum(signs) / 1296
    records = {}
    for key, v in pairs().items():
        prob = float(v @ v)
        x = v / sqrt(prob)
        records[str(key)] = dict(
            probability=prob,
            even=float((x @ EVEN) ** 2),
            sum_signs=float(x @ measured @ x),
            copied_minority=float(x**2 @ np.diag(measured)),
        )
    assert abs(sum(a["probability"] for a in records.values()) - 1) < 1e-13
    probes = {}
    for name, x in (("even", EVEN), ("odd", ODD), ("uniform", UNIFORM)):
        probes[name] = dict(
            signs=[float(x @ h @ x / 1296) for h in signs],
            centre=float(x[1] ** 2 - 1 / 3),
        )
    return dict(
        manifest_sha256=chart["manifest_sha256"],
        holders=seats,
        denominator=1296,
        sign_numerators=[a.tolist() for a in signs],
        strict_columns=records,
        probes=probes,
    )


if __name__ == "__main__":
    cli(read, __file__)
