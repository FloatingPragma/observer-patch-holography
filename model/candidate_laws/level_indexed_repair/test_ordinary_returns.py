"""Regression tests for the free returns, clock swap and paid relay controls."""

from collections import Counter
from fractions import Fraction
from pathlib import Path
from runpy import run_path

import pytest

HERE = Path(__file__).parent / "experiments/source_cone_geometry/free_release/ow26_closure/enclosed_current/free_path/return_clock/ordinary"
DATES = run_path(str(HERE / "dates.py"))
PAIR = DATES["PAIR"]
DELAY = run_path(str(HERE / "delay.py"))
GATE = run_path(str(HERE / "gate.py"))
SURVEY = run_path(str(HERE / "spheres.py"))
PRICE = run_path(str(Path(__file__).parent / "experiments/particle_identification/energy"
                      / "rest_pair/pulse_price/verify.py"))


def test_earned_single_flight_and_terminal_collector():
    directory = Path(__file__).parent / "experiments/particle_identification/duration/free_turns"
    run_path(str(directory / "read.py"))["main"]()
    run_path(str(directory / "compare.py"))["main"]()


def test_stationary_periods_and_five_hop_exclusion():
    strain = run_path(str(Path(__file__).parent / "experiments/particle_identification/duration/free_turns/strain.py"))
    strain["main"]()
    # With no comparisons any two regular streams can share one rate.
    # An inflated bound fails the lower certificate.
    with pytest.raises(AssertionError, match="lower certificate"):
        strain["sharp"]((8, 8, [], []), 3, "11/10")
    # Two forward periods inside a single period require spread at least two.
    with pytest.raises(AssertionError):
        strain["sharp"]((7, 4, [(7, 4)], [(1, 1)]), 3, "11/10")
    strain["sharp"]((7, 4, [(7, 4)], [(1, 1)]), 3, "2")


def test_two_ended_clock_minimum_and_missing_layer():
    bound = run_path(str(Path(__file__).parent / "experiments/particle_identification/duration/free_turns/bound.py"))
    bound["main"]()
    # A four-cycle with a second layer-one neighbour on each side.
    # Sideways edges must not count as inward arrivals.
    chart = {0: [[1, 3, 4]], 1: [[0, 2, 5]], 2: [[1, 3, 6]],
             3: [[0, 2, 7]], 4: [[0, 8, 9]], 5: [[1, 10, 11]]}
    assert bound["minimum"](chart, 0, 1, 2) == {0: 4, 1: 4, 2: 1, 3: 1, 4: 1, 5: 1}


def test_only_the_six_letters_and_future_ordinals_enter_the_order_call():
    order = run_path(str(Path(__file__).parent / "experiments/particle_identification/duration/free_turns/order.py"))
    order["main"]()
    pattern = order["calibrate"]("ABBAAAB")
    assert pattern == "BBAAAB"
    assert not order["earlier"](pattern, 1, 2)
    assert order["earlier"](pattern, 3, 3)
    assert not order["earlier"](pattern, 4, 4)
    with pytest.raises(AssertionError):
        order["calibrate"]("ABBAAA")


def test_free_two_arm_comparison_and_ordinary_transfer():
    directory = Path(__file__).parent / "experiments/particle_identification/duration/free_turns"
    reader = run_path(str(directory / "coincidence.py"))
    reader["main"]()
    # Same payers and order. The intervening issue separates the intakes.
    assert reader["compare"]([-1, -2, 1, 2, -3], 1, 2) == 0
    assert reader["compare"]([-1, -2, 1, -3, 2], 1, 2) == -1
    assert reader["compare"]([-1, -2, 2, -3, 1], 1, 2) == 1
    scores = run_path(str(directory / "natural.py"))["main"]()
    assert sum(c["clear"] for c in scores) == 895
    assert sum(c["paired"] for c in scores) == 84
    assert sum(c["wrong if included"] for c in scores) == 75
    assert sum(c["outside with reply"] for c in scores) == 19


def test_overlapping_arms_and_two_intervals_with_the_same_receipts():
    path = Path(__file__).parent / "experiments/particle_identification/duration/free_turns/overlap.py"
    reader = run_path(str(path))
    reader["main"]()
    # A single common mark must survive both copies of the signed ticket.
    row = {"near": [[1, 2, 2], [0, 2, 2]], "priority": [[1], [0]], "sink": 2, "dose": 1}
    pair = {"u": 0, "books": {"0": "00", "1": "0301"}}
    assert reader["signed"](row, pair)[1] == {(0, 0): 0, (1, 0): 1}
    pair["books"]["1"] = "0b01"
    with pytest.raises(AssertionError):
        reader["signed"](row, pair)
    with pytest.raises(AssertionError):
        reader["forecast"]([], 2, {}, 0, 4, [])


def test_weighed_source_and_an_independent_free_return():
    directory = Path(__file__).parent / "experiments/particle_identification/duration/free_turns"
    reader = run_path(str(directory / "source_time.py"))
    reader["C"]["main"]()
    reader["main"]()
    # The same ticket counts can violate local order at the middle station.
    index = {(1, 2): [(0, 0), (1, 2)], (2, 3): [(1, 0)]}
    project = reader["C"]["preserve"]
    assert project(index, [1, 2, 3]) == 2
    index[1, 2].pop(0)
    assert project(index, [1, 2, 3]) == 1


def test_delay_equations_preserve_unmeasured_burst_slots():
    reader = run_path(str(Path(__file__).parent / "experiments/particle_identification/duration/free_turns/source_time.py"))
    a, b = (1, 1), (2, 1)
    single = reader["unit"](1, 2)
    terms = [((1, 2, 2, 2, i), ()) for i in range(2)]
    base = reader["eliminate"]([(a, b, single, ()), (a, b, *terms[0])])
    assert not reader["residual"]({single: 1, terms[0][0]: -1}, base)
    assert reader["residual"]({single: 1, terms[1][0]: -1}, base)


def test_same_payer_duration_with_distinct_dates_inside_an_intake():
    clock = run_path(str(Path(__file__).parent / "experiments/particle_identification/duration/free_turns/payer_time.py"))
    clock["main"]()
    # Two distinct runs can reuse ticket names. Neither run contains a loop.
    x, y = (1, 2, 1), (2, 3, 1)
    left = [(x, y, "a", None)]
    right = [(x, y, "b", None)]
    assert not clock["Calibration"](left, right).implies({"a": 1, "b": -1})
    # Two routes to the same ticket in a single run have equal total duration.
    z, w = (2, 4, 1), (4, 3, 1)
    diamond = [*left, (y, w, "a", None), (x, z, "b", None), (z, w, "c", None)]
    fit = clock["Calibration"](diamond)
    assert fit.implies({"a": 2, "b": -1, "c": -1})
    assert not fit.implies({"a": 1, "b": -1})
    assert not fit.implies({"a": 1, "unknown": -1})


def test_work_legs_and_clock_on_the_weighed_cut():
    reader = run_path(str(Path(__file__).parent / "experiments/particle_identification/duration/free_turns/range_check.py"))
    reader["main"]()
    bounds = reader["bounds"]
    assert bounds([1, 4, 9, 1, 4, 9], 6) == ((0, 0), (0, 0))
    error, relative = bounds([4, 1, 4, 1, 4, 1], 3)
    assert error[0] <= 1 <= error[1]
    assert relative[0] <= Fraction(1, 3) <= relative[1]


def test_one_bit_for_all_monotone_pairs_through_five_credits():
    from itertools import combinations_with_replacement, product
    folder = Path(__file__).parent / "experiments/particle_identification/duration/free_turns"
    reader = run_path(str(folder / "exchange_read.py"))
    valid = invalid = 0
    for n, m in product(range(6), repeat=2):
        for f, g in product(combinations_with_replacement(range(m+1), n),
                            combinations_with_replacement(range(n+1), m)):
            cycle = any(i <= g[j-1] for i, j in enumerate(f, 1) if j)
            try:
                a, b = reader["joined"]((list(f), list(g)))
            except ValueError:
                assert cycle
                invalid += 1
                continue
            assert not cycle
            for side, (own, peer, marks) in enumerate(((a, b, f), (b, a, g))):
                bits = [peer[j] % 2 for j in marks]
                assert own == reader["local"](side, marks, bits)
                assert own == [0] + [max([0] + [v+1-side for v in peer[1:j+1]]) for j in marks]
            valid += 1
    assert (valid, invalid) == (36099, 74934)


def test_exchange_clock_rejects_cycles_and_distinguishes_a_missing_acknowledgement():
    folder = Path(__file__).parent / "experiments/particle_identification/duration/free_turns"
    reader = run_path(str(folder / "exchange_read.py"))
    with pytest.raises(ValueError):
        reader["joined"](([1], [1]))
    assert reader["joined"](([0, 0, 1], [2])) == ([0, 0, 0, 1], [0, 0])
    # A report with the right credit and the wrong parity misses a return.
    data = reader["load"]()
    packet, wire, clock, _ = reader["replay"](data["0"])
    alternative, other, slower, _ = reader["replay"](data["26"])
    assert packet == alternative and clock[0][5] == 3 and slower[0][5] == 2
    marks = data["0"]["fronts"][0]
    assert reader["local"](0, marks, wire) == clock[0]
    assert reader["local"](0, marks, other) == slower[0]
    wire[4] ^= 1
    assert reader["local"](0, marks, wire)[5] != clock[0][5]


def test_loss_must_leave_the_reported_step_short_and_later_marks_one_behind():
    folder = Path(__file__).parent / "experiments/particle_identification/duration/free_turns"
    reader = run_path(str(folder / "vacancy_read.py"))
    intakes = [[(7, 0), (33, 0), (65, 0)]] * 6
    marks = [m for m in (3, 5, 8, 11, 14, 17) for _ in range(3)]
    assert reader["zero"](intakes, marks) == 2
    marks[6] = 9
    with pytest.raises(AssertionError):
        reader["zero"](intakes, marks)


def test_quiet_path_requires_both_originals_even_when_the_credits_agree():
    folder = Path(__file__).parent / "experiments/particle_identification/duration/free_turns"
    reader = run_path(str(folder / "vacancy_read.py"))
    sample = reader["load"]()["4"]
    chart = {int(h): row for h, row in sample["chart"].items()}
    words = sample["rows"]["1477/0/25/0"]["words"]
    assert reader["compare"](512, chart, words)
    # The receipt at 0 from 1025 carries a different label on every turn.
    tape = bytes.fromhex(words["0"])
    words["0"] = bytes(x ^ 8 if (x & 7) == 5 else x for x in tape).hex()
    with pytest.raises(AssertionError):
        reader["compare"](512, chart, words)


@pytest.mark.parametrize("name", [
    "remote_check", "clock_read", "page_read", "positive_read",
    "vacancy_read", "dose_read", "dose_extent", "exchange_read", "placement_read",
    "radar_read", "seal_read", "guard_read", "page_count_read",
    "weighed_time", "weighed_repeats", "weighed_ruler_read", "weighed_burst",
])
def test_witness_books(name):
    folder = Path(__file__).parent / "experiments/particle_identification/duration/free_turns"
    run_path(str(folder / f"{name}.py"))["main"]()


def test_weighed_clock_uses_the_withheld_book_only_for_comparison():
    folder = Path(__file__).parent / "experiments/particle_identification/duration/free_turns"
    reader = run_path(str(folder / "weighed_time.py"))
    with pytest.raises(AssertionError):
        reader["forks"]({}, {str(reader["N"]): ""})
    for m in (-1, 0):
        pair = ([12], [10]) if m < 0 else ([12], [13])
        reader["compare"]({(1, 1): m}, *pair)
        with pytest.raises(AssertionError):
            reader["compare"]({(1, 1): m}, *reversed(pair))
    # Filtering for speed must retain coefficients, including even ones.
    row = {"a": 2, "b": -3}
    assert list(reader["thin"]([row, {"a": 4, "b": -6}])) == [row]


def test_marked_passage_requires_the_same_two_single_intakes():
    folder = Path(__file__).parent / "experiments/particle_identification/duration/free_turns"
    reader = run_path(str(folder / "weighed_repeats.py"))
    mark = reader["remembered"]
    chart = {3: [[4, 5, 6], [6, 5, 4]]}
    key = (6, 3, (6,), 4, 1, 0)
    panel = [((6, 3, 2), (3, 4, 1), key, (6,))]
    assert next(mark(chart, {"3": "03000300"}, panel))[2] == key + (1,)
    assert next(mark(chart, {"3": "030400010300"}, panel))[2] == key
    assert next(mark(chart, {"3": "030003040001"}, panel))[2] == key


def test_return_ruler_needs_both_error_certificates():
    folder = Path(__file__).parent / "experiments/particle_identification/duration/free_turns"
    ruler = run_path(str(folder / "weighed_ruler_read.py"))
    # On a regular six-ring all lengths agree. No positive lower bound holds.
    ring = ruler["EXTREME"][6][1]
    edges = {tuple(sorted((u, v))): 12 for u, v in zip(ring, ring[1:]+ring[:1])}
    assert len(list(ruler["hexagons"](edges))) == 1
    with pytest.raises(AssertionError):
        ruler["check_error"](edges, 6)
    # A single long edge makes the advertised upper bound fail instead.
    edges[next(iter(edges))] = 100
    with pytest.raises(AssertionError):
        ruler["check_error"](edges, 6)


def test_rotations_need_every_order_and_the_full_change_of_three_slots():
    folder = Path(__file__).parent / "experiments/particle_identification/duration/free_turns"
    check = run_path(str(folder / "weighed_burst.py"))["reversal"]
    check([(0, 2), (2, 1), (1, 0)])
    with pytest.raises(AssertionError):
        check([(0, 2), (2, 1), (2, 1)])
    with pytest.raises(AssertionError):
        check([(0, 2), (1, 1), (2, 0)])


def test_clock_report_uses_only_the_page_available_at_the_deadline():
    folder = Path(__file__).parent / "experiments/particle_identification/duration/free_turns"
    reader = run_path(str(folder / "seal_read.py"))
    pages = [[3*i, [0]] for i in range(1, 8)]
    pages[6][1][0] = (11 << 32) + 1
    assert reader["call"](pages, True) == 4  # News at credit 21 is too late.
    pages[5][1][0] = (13 << 32) + 8
    assert reader["call"](pages, False) == 4
    assert reader["call"](pages, True) == 3
    pages[5][0] = 17
    with pytest.raises(AssertionError):
        reader["call"](pages, True)


def test_echo_order_can_create_a_spurious_page_and_a_guard_can_prevent_it():
    folder = Path(__file__).parent / "experiments/particle_identification/duration/free_turns"
    writes = run_path(str(folder / "guard_read.py"))["writes"]
    assert writes(0, [2, 1, 5])
    assert not writes(0, [2, 5, 1])
    assert not writes(0, [2, 9, 5])
    assert not writes(3, [0, 0])


def test_radar_marks_and_quiet_passages_must_survive_independent_checks():
    folder = Path(__file__).parent / "experiments/particle_identification/duration/free_turns"
    reader = run_path(str(folder / "radar_read.py"))
    panel = reader["load"]("radar.json.gz", "54c627cdec2553b204a59e9dde8b82f962c36c025ec0326a1f77287aa44b626f")
    trial = panel["2/0"]
    chart = {int(k): v for k, v in trial["chart"].items()}
    row = trial["rows"]["4/4"]
    _, _, _, books = reader["check"](32, 0, chart, row, 4, 4)
    books[33][1][2].pop()
    with pytest.raises(AssertionError):
        reader["calibration"](32, books)
    row["marks"][0][9] = 9  # Invent the very reply that both routes missed.
    with pytest.raises(AssertionError):
        reader["check"](32, 0, chart, row, 4, 4)


def test_inverse_page_rule_must_check_partial_intakes():
    folder = Path(__file__).parent / "experiments/particle_identification/duration/free_turns"
    solve = run_path(str(folder / "page_count_read.py"))["solutions"]
    # A full mask of seven blocks the pair only if no earlier prefix
    # already contains the two target bits by themselves.
    assert list(solve(7, [{3, 7}], {7})) == [(0, 2, 4)]
    assert not list(solve(7, [{3, 7}], {3, 7}))
    assert not list(solve(7, [{3, 7}, {7}], {7}))


def test_reader_uses_the_receipt_within_its_intake_and_preserves_ambiguity():
    folder = Path(__file__).parent / "experiments/particle_identification/duration/free_turns"
    reader = run_path(str(folder / "positive_read.py"))
    call, mark = reader["detector"], reader["STAMP"]
    first = [75, 1, [156, 161], [0, 0]]
    assert call([first]) is None
    assert call([first, [76, 0, [159, 164], [mark, 0]]]) == 6
    assert call([first, [76, 0, [159, 164], [0, mark]]]) == 7
    assert call([first, [76, 0, [159, 164], [mark, mark]]]) is None
    assert call([first, [76, 0, [159, 164], [0, 0]]]) is None
    assert call([first, [80, 1, [156, 161], [0, 0]]]) == 3
    assert call([first, [80, 0, [156, 161], [0, 0]]]) is None


def test_period_witness_and_a_nested_cycle_that_cannot_fit():
    clocks = run_path(str(Path(__file__).parent / "experiments/particle_identification/duration/free_turns/read.py"))
    # Four arrivals at 2 between the first and fourth at 1 are forbidden.
    with pytest.raises(AssertionError):
        clocks["periods"]([1, 2, 2, 2, 2, 1, 1, 1])
    path = [1, 2, 2, 2, 1, 1, 1, 2, 2, 2]
    for split in (2, 3):
        dates = clocks["periods"](path, split)
        for row in dates.values():
            assert all(y-x == 1 for x, y in zip(row, row[3:]))
        streams = {u: iter(row) for u, row in dates.items()}
        order = [next(streams[u]) for u in path]
        assert all(x < y for x, y in zip(order, order[1:]))


def test_a_reversed_pair_of_signed_arrivals_fails_even_at_fixed_totals():
    clocks = run_path(str(Path(__file__).parent / "experiments/particle_identification/duration/free_turns/read.py"))
    chart = {0: [[1, 2, -1], [1, 2, -1]], 1: [[0], [0]], 2: [[0], [0]]}
    words = {"0": "0003010402", "1": "0300", "2": "0300"}
    assert clocks["follow"](chart, words, 0) == [0, 1, 0, 2, 0, -1]
    words["0"] = "0004010302"
    clocks["local_clocks"](chart, words)
    with pytest.raises(AssertionError):
        clocks["follow"](chart, words, 0)


def test_equal_cost_delay_and_unmarked_prices():
    assert GATE["check"]() == (318, 321)
    assert run_path(str(HERE / "capture.py"))["check"]()[0].total() == 1568
    assert SURVEY["check"]()["prefix"] == 634


def test_reversed_phase_witness_changes_both_prices():
    data = SURVEY["LAB"]["load"](HERE / "orders.json.gz")["0/1477"]
    panel = SURVEY["LAB"]["load"](HERE / "spheres.json.gz")["0/1477"]
    name = min(data)
    sites = tuple(map(int, name.split("/")))
    roster = SURVEY["survey"](panel)[1]
    first, second = (data[name]["00"][k] for k in ("rs", "sr"))
    observe = SURVEY["observe"]
    assert observe(first, sites, roster, panel["sink"])[-1] == (2, 2)
    w = str(sites[6])
    assert Counter(bytes.fromhex(first["clock"][w])) == Counter(bytes.fromhex(second["clock"][w]))
    first["clock"][w] = second["clock"][w]
    with pytest.raises(AssertionError):
        observe(first, sites, roster, panel["sink"])


def test_pulse_price_and_three_held_readings():
    assert PRICE["check"]()["transfer"] == 864


def test_matched_pair_reader_and_misleading_clock():
    plain = run_path(str(PRICE["HERE"] / "four.py"))
    assert plain["check"]()["opposite miss"] == 192
    inquiry = run_path(str(PRICE["HERE"] / "inlet.py"))
    assert inquiry["check"]()["fresh"] == 864


def test_identical_first_three_contacts_can_hide_opposite_orders():
    four = run_path(str(PRICE["HERE"] / "four.py"))["four"]
    priority = (32676868, 32674328, 32674310)
    # Both traps filled. One additional issue gives away the resident.
    assert four(priority, bytes.fromhex("03040105")) == ((0, 1, 1), 0, (1, 1))
    assert four(priority, bytes.fromhex("03040102")) == ((1, 1, 1), 0, (0, 0))
    with pytest.raises(AssertionError):
        four(priority, bytes.fromhex("030401"))


def test_flipping_a_probe_bit_preserves_contacts_but_fails_delivery():
    inquiry = run_path(str(PRICE["HERE"] / "inlet.py"))
    copies = PRICE["load"](PRICE["HERE"] / "inlet.json.gz")["5"][0]
    panel = copies[str(inquiry["DONOR"])]
    chart = {int(h): row for h, row in panel["roster"].items()}

    def exposure(case):
        return case["panels"]["normal/0"]["-f"]["AB"]["clocks"]["15"]

    marked = exposure(panel)
    tape = bytearray.fromhex(marked[str(PRICE["M"])])
    tape[0] ^= 8
    marked[str(PRICE["M"])] = tape.hex()
    with pytest.raises(AssertionError):
        inquiry["labels"](chart, exposure(copies["None"]), marked, inquiry["DONOR"])


def test_false_single_requires_both_reports():
    data = PRICE["load"](PRICE["HERE"] / "cuts.json.gz")["5"][0]
    chart = {int(h): row for h, row in data["roster"].items()}
    reader = PRICE["METER"]
    arms = data["panels"]["normal/1"]
    reports = []
    prefixes = []
    for key in ("", "A", "B"):
        words = arms[key]["AB"]["clocks"]["13"]
        w, m, right = (list(reader["contacts"](chart, h, words))
                       for h in (PRICE["W"], PRICE["M"], PRICE["RIGHT"]))
        cut = w.index(("in", PRICE["M"])) + 1
        prefixes.append(w[:cut])
        assert reader["stop"](iter(w[:cut])) == 1
        assert reader["stop"](iter(w[:cut-1])) is None
        reports.append(reader["reports"](m, right))
    assert prefixes[0] == prefixes[1] == prefixes[2]
    assert reports == [(0, 0), (1, 0), (0, 1)]


def test_phantom_receipt_and_missing_closure_fail():
    data = PRICE["load"](PRICE["HERE"] / "transfer.json.gz")["3"][0]
    old = PRICE["load"](PRICE["HERE"].parent / "paid.json.gz")[0]
    words = data["panels"]["normal/0"]["--"]["AB"]["clocks"]["14"]
    words[str(PRICE["M"])] += "03"
    with pytest.raises(AssertionError):
        PRICE["check_panel"](data, "transfer", old, Counter())
    with pytest.raises(ValueError, match="Unclosed"):
        PRICE["METER"]["bracket"]([("in", PRICE["K"]), ("in", PRICE["M"])])


def test_flights_and_minimum_visit_flags():
    PAIR["SIGNAL"]["LAB"]["check"]()
    assert len(PAIR["SIGNAL"]["check"]()) == 26


def test_swapped_instruments_and_compatible_dates():
    DATES["check"]()


def test_delay_including_zero_and_late_label_controls():
    assert sum(DELAY["check"]().values()) == 321


def test_first_payer_is_needed_at_fixed_local_reading():
    raw = PAIR["PRE"]["load"](HERE / "paired.json.gz")
    roster = PAIR["PRE"]["setup"]("202/2026", 3, 96)[1]
    a, b = raw["77"], raw["114/135"]
    for name in ("1", "11"):
        def prefix(row):
            tape = bytes.fromhex(row[name]["words"]["2"])
            end = next(i for i, t in enumerate(tape) if t % 8 == 4)
            return tape[:end+1], row[name]["answer"]
        assert prefix(a) == prefix(b)
    assert PAIR["payer"]([*a["prep"], a["free"]], roster) == 110
    assert PAIR["payer"]([*b["prep"], b["free"]], roster) == 114
    assert PAIR["decode"](a["answer"]) == (31, ((10, (71, 17)),))


def test_a_fast_mark_moved_across_the_return_invalidates_the_date():
    row = PAIR["PRE"]["load"](HERE / "paired.json.gz")["77"]["1"]
    tape = bytearray.fromhex(row["words"]["2"])
    pos = next(i for i, x in enumerate(tape) if x % 8 == 4)
    assert tape[pos-1] == 3
    date = (3, Fraction(1, 2), Fraction(47, 4), Fraction(201, 4))
    DATES["verify_order"](tape.hex(), *date)
    tape[pos-1], tape[pos] = tape[pos], tape[pos-1]
    with pytest.raises(AssertionError):
        DATES["verify_order"](tape.hex(), *date)


def test_same_doors_and_counts_different_payload():
    row = PAIR["PRE"]["load"](HERE / "delay.json.gz")["77"]["7"]
    tape = bytearray.fromhex(row["words"]["35"])
    assert DELAY["delay"](35, tape.hex()) == 7
    i = next(i for i, op in enumerate(tape) if op % 16 == 12)
    tape[i] ^= 8
    assert DELAY["delay"](35, tape.hex()) == 6
    changed = row["words"] | {"35": tape.hex()}
    roster = PAIR["PRE"]["setup"]("202/2026", 3, 96)[1]
    with pytest.raises(AssertionError):
        DELAY["LAB"]["remove"](changed, roster, row["turns"])


def test_changing_a_credit_is_detected_even_at_fixed_mask():
    trial = PAIR["PRE"]["load"](HERE / "paired.json.gz")["77"]
    _, roster, sink, _, _ = PAIR["PRE"]["setup"]("202/2026", 3, 96)
    source, _ = PAIR["PLAN"]["passages"]()
    for arm in (trial, trial["1"], trial["11"]):
        arm["answer"][1][5] += 1 << 32
    with pytest.raises(AssertionError):
        PAIR["compare"](trial, (77,), roster, sink, PAIR["PLAN"]["receipts"](source))
