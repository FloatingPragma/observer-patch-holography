"""Check the exact observer comparisons without rerunning the large surveys."""

from collections import defaultdict
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).parent / "experiments/tidal_shape"
PATH = HERE / "reply_area/four/response"
PRICE = HERE / "loops/transfer/contrast"


def test_repeated_payments_and_distinct_sources():
    run_path(str(PATH / "read.py"))["check"]()
    run_path(str(PATH / "capacity.py"))["check"]()
    run_path(str(PATH / "live/check_echo.py"))["run"]()
    run_path(str(PATH / "live/corners.py"))["check"]()


def test_extra_handling_and_pooled_intervals():
    run_path(str(PRICE / "handling.py"))["main"]()
    run_path(str(PRICE / "pooled.py"))["main"]()
    fourth = run_path(str(PRICE / "fourth.py"))
    for mode, name, *data in fourth["books"]():
        if mode == "0" and name == "14":
            fourth["check"](name, *data)
            return
    raise AssertionError("Missing purchase at 14")


def test_later_reply_and_independent_prices():
    script = run_path(str(PRICE / "exterior.py"))
    lab = script["LAB"]
    _, arm, tag, data, front = next(lab["trials"](2))
    assert (arm, tag) == ("A", "0-0-0-0")
    lab["forecast"](data, front, 2, False, defaultdict(list))
    words, row = data
    pred, _, rc, edges = lab["TEST"]["register"](data)
    types = script["classify"](words, pred, [
        (x, y) for x, y in edges if 215 not in (x[0], y[0])
    ])
    x, y = lab["interval"](words, row, 79, 34)
    n = 1 if y[1] == x[1]+1 else 2
    for handling in (False, True):
        assert script["ratios"](words, types, rc, n, handling)[1]


def test_three_marks_on_another_opening():
    script = run_path(str(PRICE / "offsets.py"))
    script["minimal"](script["archive"](False))
    key, panel = next(script["other"](True))
    m, answer, order, _, length, local, _, _, _, revised = script["read"](
        panel, traces=script["archive"](True)[key]
    )
    assert order and revised and local and length == 2*m and answer in (35, 36)


def test_two_clock_predictions_and_route_controls():
    script = run_path(str(PRICE / "clocks.py"))
    source, cases, controls = script["archive"]()
    script["controls"](source, controls)
    a, left = script["measure"](source, "0-5-50", cases["0-5-50"])
    b, right = script["measure"](source, "0-5-71", cases["0-5-71"])
    assert a == b
    assert (left, right) == ((61, 17, 18, 10), (60, 18, 19, 11))


def test_receipt_groups_and_broken_paths():
    reader = run_path(str(PRICE / "ticks.py"))
    source, cases, reports = reader["archive"]()
    for tag, spans, misses in (("0-5-50", (18, 10), 0), ("0-0", (19, 11), 2),
                               ("71-71", (19, 10), 1)):
        counts, result = reader["check"](source, tag, cases[tag], reports[tag])
        assert result == spans
        assert counts[106, False] + counts[143, False] == misses


def test_identical_book_and_two_compatible_dates():
    run_path(str(PRICE / "middle.py"))["check"]()


def test_two_payments_calibrate_the_sum_only():
    reader = run_path(str(PRICE / "answer.py"))
    rows, records, *_ = reader["archive"]()
    for key, expected in (("B/0/01/", None), ("B/0/02/0-0", (5, 9))):
        data = reader["panel"](rows, key, records[key])
        assert reader["split"](data, expected is not None, (233, 6)) == expected
        if expected:
            assert reader["score"](data) == ((4, 9), (4, 9))
            assert reader["split"](data, False, (233, 5)) is None
            reader["possible"](data, 4500)
    key = "B/0/02/0-44-71"
    data = reader["panel"](rows, key, records[key])
    assert reader["score"](data) == ((3, 8), (3, None))


def test_held_out_meeting_and_earlier_miss():
    script = run_path(str(PRICE / "insert.py"))
    lab, ans = script["LAB"], script["ANS"]
    rows, *_ = ans["archive"]()
    before, after = script["archive"]()["0-5"]
    data = ans["panel"](rows, "A/0/00/0-5", before)
    forecast = script["insert"](data)
    assert forecast == script["control_proof"](data, rows["3,3,0,0,0"], before)
    assert forecast == lab["outcome"](ans["panel"](rows, "A/0/02/0-5", after))
    for tag, gap in (("0-5", 4), ("12-50", 2)):
        base = ans["panel"](rows, "A/0/00/"+tag, script["archive"]()[tag][0])
        early = ans["panel"](rows, "A/0/20/"+tag, script["early_records"]()[tag])
        assert script["check_loss"](base, early, rows["3,3,0,0,0"]["sink"]) == gap
    src, cases, _ = ans["LAB"]["archive"]()
    earlier = lab["control"](src, cases, "31-44-50")
    assert lab["forecast"](earlier)[0] is None
    assert script["insert"](earlier) == (50, (112,))


def test_peer_clock_transfer_and_exclusions():
    lab = run_path(str(PRICE / "peer.py"))
    ans = lab["ANS"]
    rows, *_ = ans["archive"]()
    for menu, arm, tag, mark, naive, rounds, clean in (
        ("peer", "A", "12-31-46", 187, 35, 35, False),
        ("B", "B", "31-46-50", 184, None, 34, True),
    ):
        _, control, after = next(t for t in lab["purchases"](menu) if t[0] == tag)
        assert lab["forecast"](control) == (mark, naive, rounds)
        data = ans["panel"](rows, arm+"/0/02/"+tag, after)
        assert lab["peer"](data) == (
            (8, rounds), (8, rounds), (8, rounds if clean else None), clean)
        sink = rows[ans["LAB"]["LAB"]["SOURCE"][arm]]["sink"]
        assert lab["phase"](data, mark, sink, changed=True) == rounds


def test_three_observer_order_and_timing():
    run_path(str(PRICE / "order.py"))["run"]()


def test_six_obstructions_to_a_fixed_counter():
    lab = run_path(str(PRICE / "chains.py"))
    ans = lab["A"]
    sources, *_ = ans["archive"]()
    rows = {}
    for arm in ("A", "B"):
        for tag, _, after in lab["P"]["purchases"](arm):
            key = arm+"/"+tag
            if key not in lab["SIX"]:
                continue
            data = ans["panel"](sources, arm+"/0/02/"+tag, after)
            n = lab["SIX"][key]
            assert lab["compare"](key, data, n, rows)
            lab["withhold"](data, n, {})
    lab["certificate"](rows)


def test_two_launch_intervals_in_one_purchase():
    lab = run_path(str(PRICE / "launch.py"))
    lab["earlier_correction"]()
    rows, *_ = lab["A"]["archive"]()
    books = lab["upstream"]()
    key = "A/46-71"
    row = lab["source"](rows, key)
    for home, receipt in ((149, 20), (186, 14)):
        for amount in (20, 32):
            dose = home, receipt, amount
            data = lab["purchase"](row, key, books[key][str(dose)], dose)
            assert lab["comparison"](data, 36, dose) == (True, amount == 32)
            if amount == 32:
                lab["branches"](data, dose)
                assert lab["without_receiver"](data, 36, dose) == (True, home == 149)
    # One intake starts with two receipts from the same home. Its first
    # receipt has no matching first service. The second has no later payer.
    data = next(lab["LAB"]["LAB"]["archive"]())[2]
    assert lab["service"](data, (28, 6), (49, 1)) == (1, ())


def test_four_observer_clock_and_withheld_replies():
    lab = run_path(str(PRICE / "pulse.py"))
    proof = lab["FOUR"]
    rows, *_ = lab["A"]["archive"]()
    archive, extra = lab["pulse_archive"](), lab["replies"]()
    for key, variant, at_22, at_23 in (
        ("A/12-25", 0, (0, 1), (1, 2)),
        ("A/46-71", 1, (1, 2), (1, 2)),
        ("peer/12-25-46", 0, (1, 2), (2, 3)),
    ):
        row = lab["LAB"]["source"](rows, key)
        low, high = lab["pair"](row, key, archive[key])
        new = lab["further"](row, key, high, extra[key])
        for data, expected in ((low, (1, 2)), (high, at_22), (new, at_23)):
            choice, best, (_, _, misses, total, kept) = proof["verify"](data, lab["LAB"])
            assert (choice, best) == (variant, expected)
            assert misses and 0 < kept < total
            # A second calculation on the simplex. Sixths include all
            # candidate optima, including the stalled boundary solution.
            _, returns, _ = proof["comparisons"](data, lab["LAB"])
            prices = ((i, j, 6-i-j) for i in range(7) for j in range(7-i))
            worst = min(max(abs(sum(a*b for a, b in zip(p, v, strict=True)))
                            for v, _, _ in returns) for p in prices)
            assert worst*best[1] == 6*best[0]


def test_funding_correction_keeps_the_omission():
    lab = run_path(str(PRICE / "pulse.py"))
    key = "peer/12-25-46"
    rows, *_ = lab["A"]["archive"]()
    row = lab["LAB"]["source"](rows, key)
    case = lab["LAB"]["upstream"]()[key][str(lab["DOSE"])]
    data = lab["LAB"]["purchase"](row, key, case, lab["DOSE"])
    assert lab["repeat"](data, lab["DOSE"])
    assert lab["arrival"](data, row, case, 36, lab["elapsed"](data)) == (
        81, 63, (True, False), (True, True), False)


def test_sender_intake_changes_the_advancing_clock_test():
    proof = run_path(str(PRICE / "scope.py"))
    results = proof["check"]()
    assert sum(counts[7] for counts in results.values()) == 62


def test_w_reads_the_bill_across_cleared_batches():
    import pytest

    lab = (HERE.parent / "source_cone_geometry/free_release/ow26_closure"
           / "source_normalization/clock_readout/intervals/batches")
    audit = run_path(str(lab / "verify.py"))
    assert audit["check"]() == (15 * 2**32, 6402)
    book = audit["BOOK"]
    panel = book["Panel"]()
    # Masked, unmatched and unpaired words cannot enter the suffix proof.
    for words in ([[panel.w, "08"]], [[panel.w, "00"]], [[panel.w, "03"]]):
        with pytest.raises(AssertionError):
            book["join"](words, panel.ports)
    tape = panel.word("blank", 0, 33)
    reports = panel.runs["blank"]["together"]["marks"][0]
    assert audit["measure"](tape, [x+71 for x in reports]) == 6
    with pytest.raises(ValueError):
        audit["measure"](tape, reports[:-1])
    with pytest.raises(ValueError):
        audit["PRICE"]["read_bill"](31, 4, True)


def test_w_three_clocks_and_simultaneous_grants():
    import pytest

    lab = (HERE.parent / "source_cone_geometry/free_release/ow26_closure"
           / "source_normalization/clock_readout/intervals/batches/triangle")
    verify = run_path(str(lab / "verify.py"))
    assert verify["check"]() == (957, 9480)
    span = run_path(str(lab / "span.py"))
    assert span["check"]() == (15, 14)
    with pytest.raises(ValueError):
        span["reading"](8, [0]*15)
    clocks = run_path(str(lab / "clocks.py"))
    assert clocks["check"]() == 8

    # Dropping the disputed relay link must let all three clocks fit.
    panel = clocks["LAB"]["Panel"]()
    edges = clocks["orders"](panel, "0", clocks["TRIO"])
    edges[2, 0].pop()
    assert clocks["fit"](edges, clocks["dates"]((7, 4, 6)))

    # A changed last report must fail even though all ordinary books survive.
    case = clocks["LAB"]["load"](lab / "responses.json.gz")["cases"]["0"]
    case["after"][0][-1] -= 1
    with pytest.raises(AssertionError):
        verify["check_registration"](panel, case, "0")


def test_two_clock_minimal_obstruction():
    from itertools import combinations, combinations_with_replacement

    lab = (HERE.parent / "source_cone_geometry/free_release/ow26_closure"
           / "source_normalization/clock_readout/intervals/batches/reversal")
    forced = run_path(str(lab / "verify.py"))["forced"]
    # Each nondecreasing report list specifies all cross-predecessors.
    # A cycle would make some pair precede each other.
    series = list(combinations_with_replacement(range(4), 3))
    orders = [(b, s) for b in series for s in series
              if all(j > t or i > v for i, t in enumerate(b, 1)
                     for j, v in enumerate(s, 1))]
    assert len(orders) == 175
    excluded = []
    for left, right in combinations(orders, 2):
        signs = [e[2] for e in forced(left, right)]
        if sum(x != y for x, y in zip(signs, signs[1:])) > 1:
            excluded.append((left, right))
    assert excluded == [(((0, 2, 2), (1, 1, 3)), ((1, 1, 3), (0, 2, 2)))]


def test_registered_receipt_reversals():
    import pytest

    lab = (HERE.parent / "source_cone_geometry/free_release/ow26_closure"
           / "source_normalization/clock_readout/intervals/batches/reversal")
    audit = run_path(str(lab / "verify.py"))
    assert audit["check"]() == 36
    # A two-way cycle at the first receipt has no possible slot.
    with pytest.raises(AssertionError):
        list(audit["slots"](([1], [1])))

    data = audit["LAB"]["load"](lab / "books.json.gz")["cases"]
    a, c = [data[k]["forward"]["reports"] for k in ("0", "2")]
    # Erase only the final two advances in reports at B. The last change
    # of sign disappears and the explicit two-rate control now fits.
    c[0][-2:] = [8, 8]
    audit["compare"](a, c, False)
    with pytest.raises(AssertionError):
        audit["compare"](a, c, True)


def test_w_and_c_clock_comparison():
    from fractions import Fraction

    lab = (HERE.parent / "source_cone_geometry/free_release/ow26_closure"
           / "source_normalization/clock_readout/intervals/batches")
    audit = run_path(str(lab / "next_reading.py"))
    assert audit["check"]() == 3072
    # W1 < C1 < C2 < W2 < W3 < C3. Equal ticks fail even at the boundary.
    pair = ([0, 2, 2], [1, 1, 3])
    assert audit["RATES"]["test_pair"](pair) == Fraction(1)


def test_w_source_contrast_and_clock_reports():
    lab = (HERE.parent / "source_cone_geometry/free_release/ow26_closure"
           / "source_normalization/clock_readout/intervals")
    proof = run_path(str(lab / "compare.py"))
    proof["check"]()
    trips = proof["observed"]()
    assert run_path(str(lab / "source.py"))["check"](trips) == [0, 1, 3, 0]
    run_path(str(lab / "relaunch.py"))["check"]()
    run_path(str(lab / "readout.py"))["check"]()


def test_w_rejects_bad_ticket_and_unbalanced_proof():
    import pytest

    lab = (HERE.parent / "source_cone_geometry/free_release/ow26_closure"
           / "source_normalization/clock_readout/intervals")
    proof = run_path(str(lab / "compare.py"))
    data = proof["LAB"]["load"](lab.parent / "sealed.json.gz")
    shot = data["cases"]["blank"]["shots"][8]
    proof["unpack"](shot, data["roster"])
    peer = next(k for k in shot["books"] if k != str(proof["W"]))
    old = bytes.fromhex(shot["books"][peer])
    shot["books"][peer] = (bytes([old[0] ^ 8]) + old[1:]).hex()
    with pytest.raises(AssertionError):
        proof["unpack"](shot, data["roster"])
    paths = {(1, 2, 1), (1, 2, 3, 2, 1)}
    problem = ("test", paths, 1, 0)
    assert proof["certify"](problem, "test 1 | 0:-1 1:1") == 2
    for invalid in ("test 1 | 1:1", "test 1 0:0 | 0:-1 1:1",
                    "test 1 | 0:1 1:-1", "test 1 | 0:-1 1:1 1:1"):
        with pytest.raises(AssertionError):
            proof["certify"](problem, invalid)
