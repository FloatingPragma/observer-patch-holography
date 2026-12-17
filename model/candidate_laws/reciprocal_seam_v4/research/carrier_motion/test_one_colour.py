"""Count single-colour paths and recover the motion without matrix inversion."""

from fractions import Fraction as F
from itertools import product

import numpy as np

from . import meetings
from . import one_colour as o
from .test_motion import saved


def paths():
    # Remove a common phase. The two alternatives at each exchange
    # have relative phase i. Enumerate every way of staying or swapping.
    turns = (("BC",), ("CD", "BF"), ("DE", "AB"), ("DG",)) * 2
    history = []
    counts = [64 * np.eye(7, dtype=np.int64)]
    for visit in turns:
        history.extend(visit)
        table = np.zeros((7, 7, 4), dtype=np.int64)
        for bits in product([0, 1], repeat=len(history)):
            row = list(o.LABELS)
            for (u, v), flip in zip(history, bits, strict=True):
                if flip:
                    i, j = o.LABELS.index(u), o.LABELS.index(v)
                    row[i], row[j] = row[j], row[i]
            for j, k in enumerate(row):
                table[o.LABELS.index(k), j, sum(bits) % 4] += 1
        a, b, c, d = table.transpose(2, 0, 1)
        x, r = np.divmod(64 * ((a - c) ** 2 + (b - d) ** 2), 2 ** len(history))
        assert not r.any()
        counts.append(x)
    return np.stack(counts)


def test_path_counts_and_frames():
    assert o.run() == saved("one_colour")
    archive, rec = meetings.read()
    expected = paths()
    np.testing.assert_array_equal(expected, o.counts(rec["fork"], "terminal"))
    np.testing.assert_array_equal(expected[1:5, 1], expected[1:5, 2])
    np.testing.assert_array_equal(expected[5, 1:3, 1:3], [[4, 20], [20, 4]])
    x, y = o.geometry(archive)
    np.testing.assert_array_equal(x + y, np.tile([1, -1, 1], (7, 1)))
    np.testing.assert_array_equal(x[:, 2], [0, 1, 0, 1, 0, 0, 0])
    for xyz in (x, y):
        normal = xyz[[0, 2, 5]] - xyz[1]
        assert abs(round(np.linalg.det(normal))) == 6
        assert (normal[:, :2].sum(axis=0) == 0).all()


def test_two_decoders_and_withheld_receivers():
    rec = saved("one_colour")
    m = paths()
    for row in rec["examples"]:
        mass = row["denominator"] // 64
        b1, d1, b2, b3, d3, b5 = row["inputs"]["BD"]
        # Compute all seven weights, still scaled by the denominator.
        a = 2 * b3 - b2
        f = 2 * b2 - b1
        e = 2 * d3 - F(b1 + d1, 2)
        c = 4 * b5 - 2 * b3 - d1
        b = 2 * b1 - c
        g = 64 * mass - a - b - c - d1 - e - f
        first = [a, b, c, d1, e, f, g]
        a, c1, e, c2, a3, c5 = row["inputs"]["ACE"]
        d = 2 * c2 - c1
        f = 4 * a3 - 2 * a - c1
        b = 4 * c5 - 2 * a3 - d
        c = 2 * c1 - b
        g = 64 * mass - a - b - c - d - e - f
        assert first == [a, b, c, d, e, f, g]
        assert first == [64 * w for w in row["launch"]]
        predicted = np.array(first, dtype=int) @ m[6:]
        np.testing.assert_array_equal(predicted, 64 * np.array(row["terminal"])[6:])
    trial = rec["examples"][0]
    assert trial["terminal"][6][5] * 22 == trial["denominator"] * 5
    assert trial["terminal"][8][6] * 88 == trial["denominator"] * 9
    assert trial["means"][7] == [1024, 0, 160]
    assert trial["means"][5] == [1024, 0, 256]
    assert rec["which_colour_every_visit"][7][5] == 112
    assert trial["terminal"][7][5] == 160


def test_velocity_and_position_completeness():
    rec = saved("one_colour")
    a, b = rec["examples"][-2:]
    assert a["terminal"][5] == b["terminal"][5]
    assert a["terminal"][7] != b["terminal"][7]
    assert a["position_velocity"][:3] == b["position_velocity"][:3]
    assert a["position_velocity"][3:] != b["position_velocity"][3:]
    targets = rec["examples"][9:15]
    for i, row in enumerate(targets):
        assert sum(row["launch"]) == 301 and min(row["launch"]) >= 0
        assert row["position_velocity"][:3] == ["8/7", "0", "2/7"]
        v = [F(0)] * 3
        v[i % 3] = F(9 if i < 3 else -9, 1204 if i % 3 == 2 else 301)
        assert row["position_velocity"][3:] == list(map(str, v))
    # At this common origin all signed velocities are available.
    # A stationary uniform preparation is the middle of each pair.
    for pos, neg in zip(targets[:3], targets[3:], strict=True):
        assert all(
            x + y == 86 for x, y in zip(pos["launch"], neg["launch"], strict=True)
        )
    for trial in [*rec["readers"].values(), rec["kinematics"]]:
        mat = np.asarray(trial["rows"])
        inv = np.vectorize(F)(trial["decoder"])
        np.testing.assert_array_equal(mat @ inv, np.diag(trial["scale"]))
        bound = max(abs(inv[:, 1:]).sum(axis=1))
        assert bound == F(trial["max_gain"])
        # Try every possible set of signs for the six input errors.
        assert (
            max(abs(inv[:, 1:] @ np.array(list(product([-1, 1], repeat=6))).T).flat)
            == bound
        )
