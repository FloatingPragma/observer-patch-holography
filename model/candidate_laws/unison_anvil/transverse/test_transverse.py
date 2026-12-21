"""Falsify the independent meters, preparation, control and common response."""

from collections import Counter
from fractions import Fraction
from itertools import product
import math

import numpy as np
import pytest

from ...unison import observer
from ...unison_counterflow.node import obs, Band
from ...unison_loom.circuit_work.release import compare
from ...unison_return_field.replay import two
from ..corner import fit
from . import ambiguity, audit, law, metric, rank, read, scale


def test_equal_recoil_does_not_identify_a_source():
    cases = []
    for i in [0, 3]:
        readings = [([i + 1, 21], 1030087, 501124), ([i + 2, 19], -438513, 501124)]
        cases.append(dict(source=[i, 20], readings=readings))
    lo, hi = ambiguity.squared(cases[0]["readings"])
    assert lo < Fraction(3, 16) < hi
    c = ambiguity.crossed(cases, Fraction(3, 16))
    assert c["crossed"] == c["witness"] == c["different_source_homes"] == 2
    # Pairwise overlap along a chain cannot justify one common value.
    assert ambiguity.cover([(4, 5), (1, 2), (2, 4)]) == [[2, 2, [1, 2]], [4, 5, [0]]]


def test_missing_or_duplicated_turn_invalidates_a_booking():
    events = [{"source": [87, 1073]}, {"source": [81, 1109]}]
    counts = dict(
        sources=4, resolved=2, no_pair=1, work_conflict=1, clock=1, no_clock=1
    )
    item = dict(
        primary=dict(events=[], counts={}),
        scale=dict(events=events, counts=counts),
    )
    assert audit.booking(item)["failed"] == 1
    counts["no_pair"] = 0
    with pytest.raises(ArithmeticError, match="source count"):
        audit.booking(item)
    counts["no_pair"] = 1
    events[1] = events[0]
    with pytest.raises(ArithmeticError, match="duplicate turn"):
        audit.booking(item)


def test_exchange_conservation_swap_and_inverse():
    rng = np.random.default_rng(1284)
    for k, l in product(range(3), repeat=2):
        R = law.corner.link(k, l)
        for f, g in [(1.0, 1.0), (0.37, 2.1), (8.0, 1.0)]:
            a, b = rng.normal(size=(2, 3))
            A, B = a.copy(), b.copy()
            h, w = law.exchange(A, B, f, g, R, k, True)
            np.testing.assert_allclose(A + R @ B, a + R @ b, atol=2e-14)
            np.testing.assert_allclose(B[l] - b[l], h, atol=1e-14)
            if f == g:
                np.testing.assert_array_equal(A, R @ b)
                np.testing.assert_array_equal(B, R.T @ a)
            h2, w2 = law.exchange(B, A, g, f, R.T, l, True)
            # Reverse both the exchange and the reporting end. The
            # impulse changes sign. Work changes sign twice.
            np.testing.assert_allclose([h + h2, w - w2], 0, atol=1e-13)
            np.testing.assert_allclose([A, B], [a, b], atol=1e-13)
    a = np.array([1.0, 0.0, 0.0])
    x, y = law.rest_reversal(a, -a, 2.0, 4.0)
    np.testing.assert_array_equal([x, y], [-a, a])


def test_a_scale_at_an_unfamiliar_setting():
    # The inversion must have no access to the hand, mass or reserve.
    M, R, W = 0.638, 1.37, 0.23
    S = W * W + 2 * R * W
    root = math.sqrt(M * M + S / 2 - W * W / 4)
    p = math.sqrt(S / 2 + W * root)
    y = math.sqrt(S / 2 - W * root)
    value = scale.invert((obs(y), obs(W)), (obs(p), obs(W)))
    assert value["m"].admits(M) and value["R"].admits(R)
    assert scale.invert((obs(y), obs(W)), (obs(y), obs(W))) == "ambiguous"
    assert scale.invert((obs(y), obs(W)), (obs(p), obs(W + 0.001))) == "work_conflict"
    assert scale.invert((obs(y), obs(-W)), (obs(p), obs(-W))) == "work_sign"


def test_first_pair_cannot_be_chosen_by_success():
    path = [(n, n, n + 1, 0, 1, True) for n in range(5)]

    class Taps:
        def __getitem__(self, key):
            n, c, l = key
            assert c not in (0, 1) and l == 1
            return (
                (438513, 501124) if n % 2 else (1030087, 501122 if n == 2 else 501124)
            )

    checks = Counter()
    choice = scale.select(path, 0, Taps(), Counter(), checks)
    assert choice == (2, 1, "work_conflict")
    assert checks["resolved"] > 0
    pair = [(None, 438513, 501124), (None, -1030087, 501124)]
    assert audit.witness(pair, Fraction(3, 16))
    assert not audit.witness(pair, Fraction(1, 4))
    pair[1] = (None, -1030087, 501122)
    assert not audit.witness(pair, Fraction(3, 16))


def test_clock_and_power_blind_readout(monkeypatch):
    args = ("spindle", 1, 132192, "native")
    primary = law.trial(*args)
    reverse = law.trial(*args, reverse=True)
    compare(primary, reverse, hands=True)
    assert two(primary) == two(reverse)
    data = []
    for who in (0, 79):
        info, tape = observer.delivered(*primary, who=who, corner_bundle=True)[:2]
        rows, meter, *_ = read.prepare(info, tape, "spindle")
        data.append(scale.weigh(rows, meter, info["neighbors"], info["partners"]))
    assert data[0] == data[1]
    result = data[0]["counts"]
    assert result["resolved"] == result["reserve"] == result["pressure"] > 0
    assert result["time"] == result["clock"] > 0
    assert result["later_nonzero"] > 0 and not result.get("later_miss")
    # Hide every clock and both pressures of the original particle.
    monkeypatch.setattr(scale, "paired", lambda *_: None)
    rows[:, :, 6:102] = 0
    meter[:, :, :, :4] = 0
    again = scale.weigh(rows, meter, info["neighbors"], info["partners"])
    assert [r["scale"] for r in data[0]["events"]] == [
        r["scale"] for r in again["events"]
    ]
    assert again["counts"]["pressure_miss"] == result["resolved"]


@pytest.mark.parametrize("cross", [False, True])
def test_separated_transverse_prediction(cross):
    src = law if cross else law.corner
    sample = src.trial("loom", 1, 132192, "blind")
    info, tape = observer.delivered(*sample, who=0, corner_bundle=True)[:2]
    dots = {k: [Band(int(k[0] != k[1]))] for k in fit.CELLS}
    out, _ = read.read(info, tape, "loom", "blind", dots=dots)
    c = out["counts"]
    assert c["entry"] == c["exit"] == c["issued"] > 0
    assert c["distinct_h" if cross else "distinct_axial"] == c["distinct"] > 0
    assert c["distinct_axial" if cross else "distinct_h"] == 0


def test_local_order_is_checked():
    visits = [[1, 2, 3], [2, 0, 3], [0, 1, 3], [0, 1, 2]]
    with pytest.raises(ArithmeticError, match="cycle"):
        scale.order(visits)


def test_response_metric_accepts_nonorthogonal_data():
    G = np.array([[0.9, 0.05, 0.01], [0.05, 1.3, -0.03], [0.01, -0.03, 1.1]])
    R = 1.2
    rows = []
    for h in np.random.default_rng(12).normal(size=(35, 3)):
        w = math.sqrt(R * R + h @ G @ h) - R
        row = dict(records=[[0, round(v * read.U), round(w * read.U)] for v in h])
        rows.append(row)
    params, _ = metric.enclose(rows)
    assert all(
        v.admits(g)
        for v, g in zip(params, [0.9, 1.3, 1.1, 0.05, -0.03, 0.01, R], strict=True)
    )
    assert metric.lower(params) > 0
    assert not all(metric.unit_solution(row) for row in rows)
    with pytest.raises(ArithmeticError, match="rank"):
        metric.enclose([rows[0]] * 10)


def test_full_rank_alone_can_fail_the_work_comparison():
    records = [
        [[0, i * read.U, j] for i in row]
        for row, j in zip(np.eye(3, dtype=int), [1, 2, 3])
    ]
    assert (
        rank.determinant(*[[obs(i / read.U) for _, i, _ in row] for row in records]).l
        > 0.9
    )
    assert metric.compatible(records)
    records[0][1][2] = 5
    assert not metric.compatible(records)
