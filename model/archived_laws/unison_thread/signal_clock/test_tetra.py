"""Check the prospective contrasts, transfer route, and independent geometric controls."""

from fractions import Fraction as Q
import json

import numpy as np
import pytest

from . import tetra as t


@pytest.fixture(scope="module")
def measured():
    return json.loads((t.HERE / "tetra.json").read_bytes())


def test_complete_record(measured):
    assert t.report() == measured
    assert measured["matched"] == 8
    for key, row in measured["cases"].items():
        assert row["first_gain_seams"] == [int(key)]
        assert row["supported"] == row["certified"]
        assert row["advanced"] == row["certified_advanced"]
        for dest, hit in row["targets"].items():
            assert hit["proved"]
            assert hit["matched"] == ((key, dest) != ("328", "4"))
            assert hit["label"] == hit["firsts"][0]
            assert hit["firsts"][1:] == sorted(hit["firsts"][1:])
            assert hit["firsts"][2] > hit["label"]
    assert measured["cases"]["328"]["priority"]["pulse"]["through"] == 16


def test_independent_timing(measured):
    # Synchronous Boolean propagation on actual triangle corners. Also remove
    # all later transfer differences to expose the failed control directly.
    info, _ = t.packet.baseline.load()
    pair = t.feasible.load()["base"].pair
    vertices = np.array(
        [sorted(set(info["faces"][x]) & set(info["faces"][y])) for x, y in pair]
    )
    assert vertices.shape == (1920, 2)
    for edge, trial in t.tetra_run.load().items():
        timing = measured["cases"][str(edge)]
        n = timing["through"]
        hit = np.zeros((2, len(pair)), int)
        for step, delta in enumerate(trial["diff"][:n], 1):
            for j in (0, 1):
                touched = np.unique(vertices[hit[j] > 0])
                reach = np.isin(vertices, touched).any(1)
                if j == 0 or step == timing["launch"]:
                    reach |= delta != 0
                hit[j, (hit[j] == 0) & reach] = step
        assert np.count_nonzero(hit[0]) == timing["supported"]
        assert (
            np.sum((hit[0] > 0) & ((hit[1] == 0) | (hit[0] < hit[1])))
            == timing["advanced"]
        )
        for target, entry in timing["targets"].items():
            assert hit[:, int(target)].tolist() == [entry["label"], entry["expected"]]


def test_early_contact_and_corruption():
    trial = t.tetra_run.load()[328]
    base = t.feasible.load()["base"]
    arm = t.branch(base, trial, 328)
    assert base.slot[2, 486].tolist() == [1377, 325, 329]
    assert arm.slot[2, 486].tolist() == [325, 1377, 329]
    for i, a, b in ((486, 325, 1377), (487, 1377, 1386), (485, 1386, 805)):
        seq = arm.slot[2, i].tolist()
        assert seq.index(a) < seq.index(b)
    assert trial["diff"][2, [325, 1377, 1386, 805]].tolist() == [-1, 1, -1, 1]
    corrupted = trial["wins"].copy()
    corrupted[1, 328] ^= True
    with pytest.raises(AssertionError):
        t.branch(base, dict(trial, wins=corrupted), 328)


def test_clock_bound(measured):
    times = np.array(measured["directed"])
    assert np.array_equal(2 * np.array(measured["reciprocal"]), times + times.T)
    # Opposite routes around triangle 4,328,529 use six directions.
    assert (
        times[0, 1]
        + times[1, 2]
        + times[2, 0]
        - times[1, 0]
        - times[2, 1]
        - times[0, 2]
        == 1
    )
    offsets = np.array([1, -1, 0, 0])
    model6 = 3 * (times + times.T) + offsets[:, None] - offsets[None, :]
    assert np.max(abs(model6 - 6 * times)) == 1
    # A half-tick on these means keeps the distances inside the planned box.
    values = np.array(measured["reciprocal"])[np.triu_indices(4, 1)]
    assert min(values) - 0.5 >= 13 and max(values) + 0.5 <= 15


def test_expanded_error_control():
    # One full tick on each actual mean. Sharpen the polar distortion bound.
    assert 1 + Q(9, 16) / 6 / (1 - Q(9, 16) / 20) < Q(549, 500)
    r = Q(29, 32) / Q(549, 500)
    a, b = Q(25, 2) * r, 13 * r
    c1 = 1 - 225 / (2 * a * b)
    c2 = 1 - 225 / (2 * b * b)
    assert -Q(1, 2) < c1 < c2 < 1 and c1 + c2 > 0
    lo, hi = Q(25, 2) ** 2, 15**2
    assert (lo + hi - 3 * (hi - lo)) / 4 == Q(175, 4)


def test_unsynchronized_clock_identity(measured):
    # Each independent time coordinate is indexed by (station, label).
    # Only reciprocity is imposed. The row is forward minus reverse duration.
    launch = [174, *(measured["cases"][str(k)]["launch"] for k in t.SITES[1:])]
    delays = measured["directed"]
    assert launch == [174, 2, 3, 2]
    events = {(j, launch[i] + delays[i][j]) for i in range(4) for j in range(4)}
    basis = dict(zip(sorted(events), np.eye(len(events), dtype=int), strict=True))

    def flight(i, j):
        return basis[j, launch[i] + delays[i][j]] - basis[i, launch[i]]

    def reciprocity(i, j):
        return flight(i, j) - flight(j, i)

    def drift(n):
        return (basis[3, n] - basis[3, 16]) - (basis[1, n] - basis[1, 16])

    bd = reciprocity(1, 3)
    np.testing.assert_array_equal(reciprocity(2, 3) - reciprocity(2, 1) - bd, drift(17))
    np.testing.assert_array_equal(
        reciprocity(0, 3) - reciprocity(0, 1) - bd,
        drift(188) - basis[0, 16] + basis[0, 15],
    )
    # Drift for arbitrary independent affine rates and offsets.
    affine = np.array(
        [[int(j == i) * m for i in range(4) for m in (1, n)] for j, n in sorted(events)]
    )
    np.testing.assert_array_equal(drift(188) @ affine, 172 * (drift(17) @ affine))

    plane = np.array([[0, 7], [0, 0], [12, -9], [24, 0]])
    dates = [[7, 25, 30, 40], [0, 24, 25, 47], [10, 15, 60], [0, 24, 25, 65]]
    assert all(a < b for line in dates for a, b in zip(line, line[1:]))
    reading = np.array([x for line in dates for x in line])
    # Use units of 1/171 to check the smaller piecewise rate change exactly.
    small = np.array(
        [171 * n - (n - 17 if j == 1 and n > 17 else 0) for j, n in sorted(events)]
    )
    for i in range(4):
        for j in range(4):
            if i == j:
                continue
            duration = flight(i, j) @ reading
            assert duration > 0 and duration**2 == np.sum((plane[i] - plane[j]) ** 2)
            assert flight(i, j) @ small == 171 * (13 if {i, j} == {0, 1} else 14)


def test_sharp_clock_spread_and_error_box(measured):
    t0 = [174, 2, 3, 2]
    d = measured["directed"]
    dates = [
        lambda n: n + Q(1, 2),
        lambda n: Q(n),
        lambda n: n + Q(max(0, n - 16), 172),
        lambda n: n + Q(max(0, n - 17), 171),
    ]
    increments = [f(n + 1) - f(n) for f in dates for n in range(2, 188)]
    assert min(increments) == 1 and max(increments) == Q(172, 171)
    assert dates[3](188) - dates[3](17) - (dates[1](188) - dates[1](17)) == 1
    for i in range(4):
        for j in range(4):
            if i == j:
                continue
            a, b = t0[i], t0[j]
            length = dates[j](a + d[i][j]) - dates[i](a)
            short = {i, j} == {0, 1}
            assert length == (Q(27, 2) if short else Q(29, 2) if 0 in (i, j) else 14)
            # Add the two flights. Each difference now uses one station only.
            spans = (b + d[j][i] - a, a + d[i][j] - b)
            lo = sum(x + Q(min(0, x), 100) for x in spans) / 2 - Q(1, 16)
            hi = sum(x + Q(max(0, x), 100) for x in spans) / 2 + Q(1, 16)
            assert (Q(25, 2) if short else 13) <= lo <= hi <= 15
