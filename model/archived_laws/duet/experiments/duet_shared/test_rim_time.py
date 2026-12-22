"""The time comparison cannot use the order of disjoint payments."""

import numpy as np
import pytest

from . import rim_field as field, rim_time as time, rim_read as read


@pytest.mark.parametrize("shared", [False, True])
def test_radial_clock(shared):
    t = time.transform(shared, 0)
    v = time.transform(shared, time.DISCOUNT)
    u = field.profile(shared)
    for s, row in t.items():
        assert row[1] == pytest.approx(1, abs=1e-12)
        assert 0 < v[s][1] < 1
        if s < 5:
            np.testing.assert_allclose(row[2:], u[s], atol=1e-13, rtol=0)
    expected = 19 / (6 * (1 if shared else np.exp(-1 / 32)))
    assert t[1][0] == pytest.approx(expected)
    np.testing.assert_allclose(
        np.diff([t[s][0] for s in range(1, 6)]),
        [4 / 3, 5 / 6, 1 / 3, 1 / 6],
        atol=1e-13,
        rtol=0,
    )
    assert time.increments(field.RAW) == pytest.approx(1.243116, abs=1e-6)
    assert time.increments(1) == pytest.approx(0.907035, abs=1e-6)


def test_one_clock_per_contact():
    reports = [
        ("load", 0, [1, 2], [True, True], [7, 7]),
        (
            "face",
            3,
            [10, 11, 12, 13, 14],
            [False, False, False, True, False],
            [6, 7, 6, 7, 6],
        ),
        ("load", 1, [1, 2], [True, False], [7, 7]),
        ("load", 1, [1, 2], [True, True], [7, 6]),
        ("reserve", 1, [1, 2], [True, True], [7, 7]),
    ]
    assert read.ticks(reports) == read.ticks(reports[::-1]) == [1, 1]
    assert read.ticks([]) == [0, 0]


def test_native_user_ignores_designation_and_remote_answers():
    from . import rim_control

    def row(kind, marks):
        return [kind, None, None, None, None, None, marks]

    ready = ["readiness", 6, "ready", None]
    blank = ["readiness", 6, "wait", None]
    other = ["readiness", 0, "ready", None]
    tags = ["phase", 6, 4, None]
    assert rim_control.local(
        [
            row("load", [other, blank]),
            row("face", [other, ready, tags]),
            row("reserve", [ready]),
        ]
    ) == ["face", "reserve"]


def test_joint_counts_are_predicted_without_face_totals():
    from . import rim_thin as thin

    p = [["duet", [0, 2], 0, [0, 0]], ["duet", [0, 2], 13, [1, 1]]]
    sealed = thin.predict(thin.groups(p, False))
    result = thin.evaluate(thin.groups(p, True), sealed)
    assert result["duet/2"]["max_diff"] == pytest.approx(4 / 13)
    p[1][-1][1] = 100
    assert thin.predict(thin.groups(p, False)) == sealed
    assert thin.evaluate(thin.groups(p, True), sealed)["duet/2"]["max_diff"] == 0.5
    # Marginalizing a 13/18 binomial split followed by a 5/13
    # retention produces the same histogram as marking 5/18.
    for n in (1, 9, 65, 123):
        counts = np.arange(n + 1)
        near = np.ones_like(counts, dtype=bool)
        pred = thin.binom.pmf(counts, n, 13 / 18) @ thin.histogram(counts, near, True)
        direct = thin.binom.pmf(counts, n, 5 / 18) @ thin.histogram(counts, near, False)
        np.testing.assert_allclose(pred, direct, atol=1e-12, rtol=0)
