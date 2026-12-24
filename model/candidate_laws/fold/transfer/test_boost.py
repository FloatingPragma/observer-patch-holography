"""Compare every branch of the public two-tip rule to the inferred maps."""

from collections import defaultdict
from fractions import Fraction as Q
import json
from itertools import product
from math import log, sqrt

from .. import law, play
from . import boost
from . import mirror
from .service import SIGNS, X, Y, Z
from .test_service import paths


def apply(t, r, n, u, w):
    dot = law.dot(r, n)
    return (
        t + w * dot,
        tuple(u * x + ((1 - u) * dot + w * t) * y for x, y in zip(r, n, strict=True)),
    )


def predict(arm, opening, q):
    t, r = 1, opening
    for n, (u, _, w), sign in zip(boost.axes(arm), boost.settings(arm), q, strict=True):
        t, r = apply(t, r, n, u, sign * w)
    return t, r


def test_transfer_cone():
    for d in (X, Y, Z, (-1, 0, 0)):
        for u, w in ((Q(3, 5), Q(4, 5)), (Q(4, 5), Q(3, 5))):
            for axis in law.axes:
                plan = [((), ((None, (u, 0, w)),)), ((), ((Z, Z),)), ((), ((X, None),))]
                final = tuple(
                    (None, boost.chart(axis, Z, row)) for row in boost.CLASSES
                )
                plan.append(((0, 1, 2), final))
                joint = defaultdict(Q)
                for (a, s, h, k), p in paths((d, X), play.register((d, X), plan)):
                    joint[a * s, k] += p
                for q, k in product(SIGNS, repeat=2):
                    t, r = apply(1, d, Z, u, q * w)
                    assert joint[q, k] == Q(t + k * law.dot(r, axis), 4)
            assert (1 + w) / u in (2, 3)


def test_quarter_turns():
    # The arms use cyclic choices of (local X, local Y, local Z).
    for i in range(3):
        x, y, z = law.axes[i:] + law.axes[:i]
        for d in law.axes:
            t = play.initial((d, y))
            for s, h in product(SIGNS, repeat=2):
                stage = play.after(t, (z, z), s)
                stage = play.after(stage, (x, None), h)
                out = play.vector(stage, (None, X))
                assert law.dot(out, x) * h == -s * law.dot(d, y)
                assert law.dot(out, y) * h * s == s * law.dot(d, x)
                assert law.dot(out, z) * s == law.dot(d, z)


def trial(arm, opening, terminal):
    plan = boost.programme(arm, terminal)
    weights = defaultdict(Q)
    for signs, p in paths((opening, X), play.register((opening, X), plan)):
        weights[boost.classify(signs)] += p
    assert sum(weights.values()) == 1
    for q, r in product(boost.CLASSES, SIGNS):
        t, out = predict(arm, opening, q)
        assert weights[q, r] == Q(t + r * law.dot(out, terminal), 16)


def target(i):
    if i == 2:
        return Q(1, 4), (0, 0, 1, 1, 1)
    s = Q(25424, 54665) * (1 if i == 0 else -1)
    c = Q(48393, 54665)
    assert c * c + s * s == 1
    return Q(1053, 21940), (s, -s, c, c, 1)


def test_all_registered_settings():
    for i, arm in enumerate(("ordinary", "mirror", "control")):
        probability, means = target(i)
        for (opening, d), mean in zip(boost.PANELS, means, strict=True):
            for q in SIGNS:
                t, r = predict(arm, opening, (q,) * 3)
                assert Q(t, 4) == probability and law.dot(r, d) == mean * t
            trial(arm, opening, d)


def test_responses():
    data = json.loads(boost.OUT.read_text())
    assert set(data) == {"20", "80"}
    unresolved = set()
    for size, record in data.items():
        for i, rows in enumerate(record["counts"]):
            prob, means = target(i)
            for k, (row, target_mean) in enumerate(zip(rows, means, strict=True)):
                assert len(row) == 16 and sum(row) == boost.N
                count, mean = boost.closed(row)
                assert abs(count / boost.N - prob) <= sqrt(log(12000) / (2 * boost.N))
                eps = sqrt(2 * log(12000) / count)
                assert abs(mean - target_mean) <= eps
                if k < 2 and i == 2:
                    assert abs(mean) <= eps
                elif k < 2 and abs(mean) <= eps:
                    unresolved.add((size, i, k))
    # Preserve the failed detection criterion in the first cohort.
    assert unresolved == {("20", 1, 1)}


def test_fresh_mirror():
    reports = json.loads(mirror.FILE.read_text())
    assert set(reports) == {"20", "80"}
    p, means = target(1)
    for record in reports.values():
        row = record["counts"]
        assert len(row) == 16 and sum(row) == mirror.N
        n, m = boost.closed(row)
        assert abs(n / mirror.N - p) <= sqrt(log(12000) / (2 * mirror.N))
        eps = sqrt(2 * log(12000) / n)
        assert abs(m - means[1]) <= eps < m
        assert mirror.score(row) >= log(200)
