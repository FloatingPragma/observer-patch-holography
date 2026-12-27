"""Cross-check post-confirmation pulses, the signed detector and flight budgets."""
from fractions import Fraction as F
from math import ceil, pi, sin
from multiprocessing import Pool
import os

import pytest

from . import arrival, challenge, early


def test_after_confirmation():
    records = challenge.records()
    assert len(records) == 2
    for level, row in enumerate(records):
        assert (row["level"], row["first"], row["count"]) == (
            level, 52000000+100000*level, (1024, 4096)[level])
        assert len(bytes.fromhex(row["digest"])) == 32
        links = early.links(arrival.records()[level]["flags"])
        assert [(a, b) for a, b, _, _ in row["scores"]] == links
        for _, _, raw, corrected in row["scores"]:
            assert sum(raw) == sum(corrected) == row["count"]
            assert raw[0]+raw[-1] == corrected[0]+corrected[-1]
            assert raw[0] and raw[-1]
        assert sum(row["circuits"]) == row["count"]*len(early.circuits(links))
        assert not row["circuits"][0]
        assert 0 < sum(row["late"]) <= sum(row["early"]) == 5*row["circuits"][2]
        stats = challenge.report(row)
        assert not stats["misses"] and not stats["uncovered"]
        assert stats["minimum"] > 0
        assert stats["early"][1] <= 0 <= stats["early"][2]
        assert stats["late"][1] <= sin(pi/5) <= stats["late"][2]
        assert stats["matched"] == (1934, 40910)[level]
        assert stats["uncorrected"] == (946, 20364)[level]


def test_received_sign_required():
    # The receiver's direction is fixed. Swap only the recorded sign.
    book = [[[0, 1, 1, 1]], [[0, 1, 1, 1], [0, -1, -1, 1]]]
    for z in (-1, 1):
        raw, corrected = [0]*4, [0]*4
        scores = {(0, 1): (raw, corrected)}
        assert challenge.score(book, [[0, 1, z, z]], scores) == {1: z}
        assert raw == [1, 0, 0, 0] and corrected[3 if z < 0 else 0] == 1
        for bad in ([], [[0, 1, z, -z]], [[0, 1, z, z]]*2):
            with pytest.raises(ValueError):
                challenge.score(book, bad, scores)


def test_deadline_with_unequal_intervals():
    # Bound the two means again from the raw bins using rational enclosures.
    row = challenge.records()[1]
    small, large = F(47022, 100000), F(76084, 100000)
    assert 5*(1-F(5, 2)*small**2)**2 > 1
    assert 5*(F(5, 2)*large**2-1)**2 < 1

    def mean_at_lower_magnitudes(hist):
        a, b, _, c, d = hist
        return 15*((c-b)*small+(d-a)*large)/(4*sum(hist))

    e, l = row["early"], row["late"]
    # Negative early differences require lower magnitudes for an upper bound.
    assert e[3] < e[1] and e[4] < e[0] and l[3] > l[1] and l[4] > l[0]
    # A partial sum of exp(8.674) suffices for log(5840) < 8.674.
    term = total = F(1)
    for k in range(1, 27):
        term *= F(8674, 1000*k)
        total += term
    assert total > 5840
    upper, lower = F(4026, 100000), F(53468, 100000)
    for hist, gap in ((e, upper-mean_at_lower_magnitudes(e)), (l, mean_at_lower_magnitudes(l)-lower)):
        assert gap > 0 and gap**2*sum(hist) > F(45, 2)*F(8674, 1000)
    series = sum(F(1, 3**j) for j in range(1, 5))
    assert series == F(40, 81)
    # Independent tangent bound at x = upper/lower. After multiplying
    # by 121+40q, the tangent excess is a nonnegative multiple of (q-x)^2.
    x = upper/lower
    cost = 81*x/(121+40*x)
    slope = 81*121/(121+40*x)**2
    assert 121*(cost-slope*x) == 40*slope*x*x
    assert 40*(cost-slope*x)+121*slope-81 == -80*slope*x
    assert 1-5*cost > F(754, 1000)


def test_same_replies_different_waits():
    # Arrival times from successive stages, without invoking the ratio bound.
    for cap, interval, hold in ((1, 9, 5), (6, 3, 0)):
        def finish(start, widths):
            for width in widths:
                start += len(range(0, width, cap))
            return start

        assert finish(0, (2, 1, 1))+hold == interval
        assert finish(interval, (2, 1, 3)) <= 2*interval
        assert finish(2*interval, (2, 1, 6)) == 3*interval


def test_pulse_costs():
    # Enumerate batches for the second and third prefixes from their actual
    # widths. All counts exclude the already booked question.
    stats = challenge.report(challenge.records()[1])
    q = stats["early"][2]/stats["late"][1]
    assert 1-q > .924 and 1-5*q > .623
    for capacity in range(1, 9):
        def waves(count):
            return ceil(F(count, capacity))
        forward = waves(2)+waves(1)+waves(1)
        reverse = waves(2)+waves(1)+waves(6)
        ratio = F(forward, reverse)
        assert (ratio < 1-5*q) == (capacity < 3)
        assert (ratio < 1-q) == (capacity < 6)
        assert (ratio == 1) == (capacity >= 6)
        # One pulse-time per batch. With marks separated by the slowest
        # of the three exchanges, all required prefixes reach the seal.
        middle = waves(2)+waves(1)+waves(3)
        assert forward <= middle <= reverse
        assert (reverse-forward > 0) == (capacity < 6)


@pytest.mark.skipif(not os.environ.get("OPH_REPLAY_KERNEL"), reason="Pinned Collider required")
def test_full_contacts():
    with Pool(2) as pool:
        for level in (0, 1):
            row = challenge.trial(os.environ["OPH_REPLAY_KERNEL"], pool, level, count=6)
            assert all(corrected[0] == 0 for _, _, _, corrected in row["scores"])
