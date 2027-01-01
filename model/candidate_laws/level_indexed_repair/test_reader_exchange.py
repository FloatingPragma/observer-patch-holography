"""What reaches the reader, and which extra timing assumptions matter?"""

from collections import Counter
import gzip
from hashlib import sha256
import json
from pathlib import Path
from runpy import run_path
import sys

import pytest


HERE = Path(__file__).parent / "experiments" / "collective_current" / "two_remaining"
C = run_path(str(HERE / "conditioning.py"))
E = run_path(str(HERE / "exchange.py"))


def test_sharp_period_variation_against_raw_marks():
    from fractions import Fraction as F

    rates = run_path(str(HERE / "rates.py"))
    ratios = Counter()
    for key, a, b in rates["readings"]():
        bounds = rates["brackets"](a, b)
        lower, upper = rates["period_limits"](bounds)
        ratios[lower/upper] += 1
        if key == ("stamps", False, 0, 0):
            assert (lower, upper) == (3, F(1, 2))
            assert (bounds[88][1], bounds[89][0]) == (100, 103)
            assert (bounds[1][0], bounds[3][1]) == (3, 4)
        # Approach the strict boundary and verify both directions without brackets.
        shortest, longest = upper - F(1, 100000), lower + F(1, 100000)
        t = rates["date_receipts"](bounds, shortest, longest)
        assert all(shortest <= t[i+1] - t[i] <= longest for i in range(1, 90))
        assert all(t[i] > j for i, j in enumerate(a[:90], 1) if j)
        assert all(t[min(i, 90)] < j for j, i in enumerate(b, 1) if i)
    assert ratios == {F(1961, 1920): 4, F(53, 51): 3, F(689, 660): 5, 4: 16, 6: 8}


def test_grouping_receipts_by_intake_and_extending_the_window():
    from fractions import Fraction as F

    rates = run_path(str(HERE / "rates.py"))
    pairs = run_path(str(HERE / "pair_time.py"))["prefixes"]()
    failed = Counter()
    ordinary = {}
    for (key, x, y), (reverse, (a, b)) in zip(rates["readings"](), pairs, strict=True):
        name, flip, i, j = key
        assert flip == reverse and a.stamps[1:] == x and b.stamps[1:] == y
        cuts = [rates["intake_cuts"](reader) for reader in (a, b)]
        issues = [[v for v in reader.word if v % 8 < 3] for reader in (a, b)]
        for through in (90, None):
            brackets = rates["intake_brackets"](a, b, through)
            if name == "stamps":
                if reverse:
                    assert ordinary[i, j, through] == (cuts, issues, brackets)
                else:
                    ordinary[i, j, through] = cuts, issues, brackets
            lower, upper = rates["period_limits"](brackets)
            if lower >= upper:
                failed[through, name, reverse] += 1
                if through == 90:
                    assert i == 2 and upper == F(28, 27)
                    assert lower == {1: F(12, 11), 2: F(4, 3)}[j]
                continue
            rate = (lower + upper)/2
            t = rates["date_receipts"](brackets, rate, rate)
            if through == 90 and name == "stamps":
                t = {k: F(73, 152) + k*F(77, 76) for k in t}
            # Verify against every raw mark, including those inside each intake.
            xa, xb = cuts
            for k, s in t.items():
                assert all(s > xb.index(q) for q in a.stamps[xa[k-1]+1:xa[k]+1] if q)
            for k in range(1, len(xb)):
                assert all(t[min(xa.index(q), len(t))] < k
                           for q in b.stamps[xb[k-1]+1:xb[k]+1] if q)
    assert failed == {(90, "stamps_controls", False): 2, (None, "stamps_controls", False): 11,
                      (None, "stamps", False): 4, (None, "stamps", True): 4}


def test_two_receipt_clocks_have_no_constant_conversion():
    from fractions import Fraction as F

    rates = run_path(str(HERE / "rates.py"))
    rows = list(rates["check"]())
    assert Counter(row[1] for row in rows) == {102: 22, 103: 14}
    assert Counter(row[3] for row in rows) == {1: 12, 3: 3, 4: 16, 5: 5}
    assert Counter(row[4] for row in rows) == {0: 24, 1: 9, 2: 3}
    assert min(row[2] for row in rows) == F(41, 170)
    assert max(row[2] for row in rows) == F(81, 34)
    assert F(60, 53) < F(39, 34)
    assert (53*39 - 34*60) * F(1, 2*(53+34)) == F(9, 58)

    # Independently verify the limiting line against the original reports
    # in both directions. Zero is absence of a stamp, never a shared epoch.
    for key, a, b in rates["readings"]():
        bounds = rates["brackets"](a, b)
        error, ratio, phase = rates["error_limit"](bounds)
        assert all(phase + ratio*i + error >= j
                   for i, j in enumerate(a[:90], 1) if j)
        assert all(phase + ratio*min(i, 90) - error <= j
                   for j, i in enumerate(b, 1) if i)
        if key == ("stamps", False, 0, 0):
            assert (error, ratio, phase) == (F(24, 11), F(25, 22), -F(7, 22))
            assert [bounds[i] for i in (9, 36, 63, 90)] == [
                (9, 10), (40, 41), (71, 73), (103, 106)
            ]
            assert rates["spreads"](bounds, 27) == {1, 2, 3}
        if key == ("stamps", False, 1, 1):
            assert error == F(40, 19)
            assert rates["spreads"](bounds, 27) == {0, 1, 2}
        if key[1]:
            assert bounds[1][0] == 0
            assert rates["spreads"](bounds, 27) >= {0, 11}


@pytest.mark.skipif(sys.platform != "linux", reason="Native C11 replay on Linux")
def test_entire_journal_with_all_five_sources():
    from . import Settlement, prepare

    assert list(E["square"](prepare, Settlement)) == [
        ((2, 2, 0), (False, False), 1, (0, 11, 0), 18,
         "f49a50d29e66bd02cdc3f5373dc9cd483d8f8aa57908733ae27911b9c765fd91"),
        ((2, 0, 0), (False, True), 2, (0, 11, 18, 11, 0), 18,
         "6a13634a6380dc0aef7d0a1d8506e2554741eeec89f26b39cd260ec89cc90c2a"),
        ((0, 2, 0), (True, False), 2, (0, 11, 14, 11, 0), 18,
         "4bd63189731d9d52f265c21ce01308710a82245aded1c408489a5891b284d5c4"),
        ((0, 0, 0), (True, True), 3, (0, 11, 14, 11, 18, 11, 0), 18,
         "66fcf87842825d7bd5f15bfda06f38bf269214a938ec394738b3b263b90637de"),
        ((2, 0, 2), (False, True), 2, (0, 11, 18, 17, 4, 17, 18, 11, 0), 22,
         "99ab683d8238070092905e250b3ebdf6339ad2b48cdf45b47e43224f6b44d193"),
    ]


def test_holdings_and_past_both_allow_the_same_dates():
    assert list(C["conditioning"]()) == [
        ("units_left", 2583, 2587, 8192, 117964),
        ("causal_past", 2001, 1975, 4096, 58709),
    ]
    raw = gzip.decompress((HERE / "conditioning.json.gz").read_bytes())
    assert sha256(raw).hexdigest() == "d36e0c226dc1794fbb02e3932859949fa04f55c285e3c98a22541c5044cbb706"
    records = C["P"]["read"]()[False, 0, 0]
    for key in ("units_left", "causal_past"):
        dates = json.loads(raw)[key][0]
        u = sorted(map(int, records)).index(C["U"])
        dates[u][1] = dates[u][0]
        with pytest.raises(AssertionError):
            C["dates_for"](records, dates, key == "causal_past")


def test_peer_marks_are_delivered_and_checked_against_both_books():
    reports = {}
    for controls, path, digest in (
        (False, "stamps.json.gz", "4db9f0f18401b7c310b792171b2819e87e7fafe9f69e4bfb1a5132c0b682626e"),
        (True, "stamps_controls.json.gz", "a2483b28352f7360d6a123c73ad51d9d031bc4a72daa5306d9740cf3b7cedd40"),
    ):
        raw = gzip.decompress((HERE / path).read_bytes())
        assert sha256(raw).hexdigest() == digest
        reports[controls] = list(C["reports"](controls))
    original = {key: row for key, row, _ in reports[False]}
    a, b = [original[False, j, j] for j in (0, 1)]
    assert [(i, s, t) for i, (s, t) in enumerate(zip(a[:90], b[:90], strict=True), 1) if s != t] == [
        (77, 88, 89), (78, 88, 89), (89, 103, 102), (90, 103, 102),
    ]
    assert [Counter((d, n) for _, _, rows in batch for _, d, n in rows)
            for batch in reports.values()] == [
        {(2, 1): 142, (3, 1): 494, (3, 2): 6, (4, 2): 52},
        {(2, 1): 62, (3, 1): 250, (3, 2): 11, (4, 2): 30},
    ]
    # A monotone but false report at delivery 35 fails the independent comparison.
    _, _, _, front, _ = json.loads(gzip.decompress((HERE / "stamps.json.gz").read_bytes()))[0]
    front[str(C["U"])][88] -= 1
    with pytest.raises(AssertionError):
        list(C["compare"](C["P"]["read"]()[False, 0, 0], front, False))
