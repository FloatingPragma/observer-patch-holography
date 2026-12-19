"""Independent walks, stationary graph controls and exact geometric predictions."""

import itertools
import json
from fractions import Fraction
import numpy as np

from . import audit, common, flat, projection, read, transfer


def saved(name):
    return json.loads((read.HERE / (name + ".json")).read_bytes())


def test_second_receiver():
    assert [(r["table"], r["label"], r["margin"]) for r in audit.run()] == [
        ("reply", 3, 1),
        ("reply", 190, 1),
        ("one_later", 140, 1),
        ("one_later", 143, 1),
        ("one_later", 189, 1),
    ]


def test_triangle_and_tetra_controls():
    # Four vertices of a regular tetrahedron, and its centre. The
    # outer pair is nearest far out along their common bisector.
    pts = np.array([[1, 1, 1], [1, -1, -1], [-1, 1, -1], [-1, -1, 1], [0, 0, 0]])
    points = [(pts[a] + pts[b]) * (2 if b != 4 else 0.5) for a, b in read.PAIRS]
    costs = np.sum((np.array(points)[:, None] - pts[None]) ** 2, axis=2)
    assert read.scores(costs)[0].min() > 0
    assert len(flat.splits(costs, np.arange(10))) < 30
    # Merging reports into a single bin erases the distinctions.
    assert read.scores(costs * 0)[0].max() == 0
    # A convex pentagon with equal offsets cannot give all ten.
    angle = np.arange(5) * np.pi * 2 / 5
    p = np.stack((np.sin(angle), np.cos(angle)), axis=1)
    surrounding = np.array([p[a] + p[b] for a, b in read.PAIRS])
    q = np.sum((surrounding[:, None] - p[None]) ** 2, axis=2).round(8)
    assert (read.scores(q)[0] > 0).sum() == 5
    for ctrl in saved("results")["control"].values():
        assert ctrl["maximum_pairs"] == 5
        assert ctrl["reversal_margin"] == 0


def test_all_five_order_types():
    allrows = np.array(list(itertools.product(range(5), repeat=5)))
    allowed, limit = transfer.predict(allrows[:, :4])
    impossible = allowed & (allrows[:, 4] > limit)
    possible = allrows[~impossible]
    num, den = projection.project(possible)
    assert impossible.any() and len(possible) > 0
    # Check rational coordinates as actual squared distances, with an
    # independent choice of arithmetic on every row of this small grid.
    for row, vec, d in zip(possible, num, den, strict=True):
        x = tuple(Fraction(int(v), int(d)) for v in vec)
        distances = [
            sum((a - int(b)) ** 2 for a, b in zip(x, p, strict=True))
            for p in projection.SITES
        ]
        assert all(
            distances[i] < distances[j]
            for i in range(5)
            for j in range(5)
            if row[i] < row[j]
        )
    # Every forbidden weak ranking has nonnegative coefficient on
    # each proper prefix, even breaking ties in its favour.
    for row in allrows[impossible]:
        prefixes = [
            sum(projection.C[k] for k in subset)
            for subset in flat.SPLITS
            if max(row[list(subset)]) <= min(row[list(set(range(5)) - set(subset))])
        ]
        assert min(prefixes) >= 0
        for subset in flat.SPLITS:
            outside = sorted(set(range(5)) - set(subset))
            if max(row[outside]) <= min(row[list(subset)]):
                assert sum(projection.C[outside]) >= 0


def test_transfer():
    assert transfer.report() == saved("transfer")
    trials = np.array([[6, 9, 7, 8, k] for k in (6, 7, 9)])
    mask, limit = transfer.predict(trials[:, :4])
    assert mask.all() and (limit == 6).all()
    assert projection.project(trials[:1]) is not None
    assert projection.project(trials[1:]) is None


def check_exclusion(direct, mixed):
    # A dependence has a nonempty proper negative support N.
    # Enumerate all 30 possibilities, checking strict inequalities.
    partitions = set()
    for w in direct:
        x = w["readings"]
        member = set(w["subset"])
        other = set(range(5)) - member
        left, right = (member, other) if w["which"] == "near" else (other, member)
        assert max(x[k] for k in left) < min(x[k] for k in right)
        partitions.add(tuple(sorted(right)))
    for pair in mixed:
        neg = pair["negative"]
        assert sorted(w["first"] for w in pair["checks"]) == neg
        covered = set(neg)
        for w in pair["checks"]:
            y = w["readings"]
            assert sorted([w["first"], w["last"]]) == neg
            assert y[w["last"]] > max(y[k] for k in range(5) if k != w["last"])
            assert not (set(w["before"]) & set(neg))
            assert all(y[k] < y[w["first"]] for k in w["before"])
            covered.update(w["before"])
        assert covered == set(range(5))
        partitions.add(tuple(neg))
    assert len(partitions) == 30


def test_general_exclusions():
    for direct, proof in zip(
        saved("flat")["cases"], saved("projection")["checks"], strict=True
    ):
        if "fit" not in proof:
            check_exclusion(direct["witnesses"], proof["mixed"])
    assert common.report() == saved("common")
    for case in common.report()["checks"]:
        check_exclusion(case["direct"], case["mixed"])
