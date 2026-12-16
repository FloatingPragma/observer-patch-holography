"""Independent controls for the finite dimension tests."""

import json
from fractions import Fraction
from itertools import product

import numpy as np
import pytest

from . import panels as p

RUNS = json.loads((p.HERE / "results.json").read_text())["levels"]


def test_exact_counts_and_blind_prediction():
    for run in RUNS:
        t = run["totals"]
        assert t["direct_three_panels"] + t["direct_four_panels"] == t["panels"]
        assert (
            t["before_direct_three"] - t["direct_three_panels"]
            == t["changed_by_direct"]
        )
        assert t["exact_four"] + len(run["three_or_unresolved"]) == t["panels"]
        assert t["eligible_centres"] == t["centres_exact_some"]
    for run, expect in zip(RUNS, [(19, 4), (22, 22), (48, 42), (97, 95)], strict=True):
        f = run["examples"]["fixed"]
        x, y = f["readings"]
        assert (x[0] + y[0], f["direct"]) == expect
        assert f["direct"] <= min(x[0] + y[0], x[4] + y[4])


def alt_signs(high, D):
    # Direct inequalities over rational numbers without binned coefficients.
    rows = [
        (tuple(map(int, z + 1)), D - int(h))
        for h, z in zip(high, p.DELTA, strict=True)
        if h != -p.INF
    ]
    pos = sum(min(Fraction(q, w[j]) for w, q in rows if w[j]) for j in range(3)) < D
    neg = []
    for i in range(3):
        j, k = (i + 1) % 3, (i + 2) % 3
        lo, hi = 0, None
        zero = False
        for (w, q), (v, s) in product(rows, repeat=2):
            if not w[j] or not v[k]:
                continue
            lhs = Fraction(w[i], w[j]) + Fraction(v[i], v[k]) - 1
            rhs = D - Fraction(q, w[j]) - Fraction(s, v[k])
            if lhs > 0:
                lo = max(lo, rhs / lhs)
            elif lhs < 0:
                hi = rhs / lhs if hi is None else min(hi, rhs / lhs)
            else:
                zero |= rhs > 0
        neg.append(zero or (hi is not None and hi < lo))
    return pos, neg


def direct_chart(d, c, a, b):
    D = int(d[c, b])
    anchors = np.array(
        [[0] * 4, [1, -1, 1, 1], [1, 1, -1, 1], [1, 1, 1, -1], [D, D - 2, D - 2, D - 2]]
    )
    ids = np.flatnonzero(d[c] > 0)
    r = d[c, ids]
    z = d[np.ix_(a, ids)]
    v = d[b, ids]
    x = np.vstack((D - v, z - 1))
    m = np.flatnonzero(z.max(axis=0) <= r)
    x[0, m] = r[m]
    x[1 + z[:, m].argmin(axis=0), m] = D - 2 - v[m]
    for i, j in enumerate([c, *a, b]):
        assert np.array_equal(np.max(abs(x - anchors[i, :, None]), axis=0), d[j, ids])


@pytest.mark.skipif(
    not p.DEFAULT.is_dir(), reason="Requires the mounted complete v5 journals"
)
@pytest.mark.parametrize("level", [1, 2, 3, 4])
def test_archived_panels(level):
    info, d, port = p.load(p.DEFAULT, level)
    assert RUNS[level - 1]["file_sha256"] == info["file_sha256"]
    fixed = RUNS[level - 1]["examples"]["fixed"]
    for c in range(len(d)) if level <= 2 else [fixed["panel"][0]]:
        a = np.flatnonzero(d[c] == 1)
        if len(a) != 3:
            continue
        a = a[np.argsort(port[c, a])]
        data = p.panel(d, c, a)
        if data is None:
            continue
        far, D, high, *_ = data
        pos, neg = p.signs(high, D)
        for k, b in enumerate(far):
            direct_chart(d, c, a, b)
            positive, negative = alt_signs(high[:, k], int(D[k]))
            assert positive == pos[k] and negative == neg[:, k].tolist()
    for c, b, cap in RUNS[level - 1]["three_or_unresolved"]:
        if cap:
            a = np.flatnonzero(d[c] == 1)
            assert p.sum_chart(d, c, a[np.argsort(port[c, a])], b) == cap
