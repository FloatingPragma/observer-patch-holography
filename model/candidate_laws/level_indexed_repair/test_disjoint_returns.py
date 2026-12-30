"""Exact interval checks for the two disjoint Level 202 groups."""

from pathlib import Path
from runpy import run_path

import pytest

HERE = (Path(__file__).parent / "experiments/collective_current/phase_transport"
        / "radiated_phase/crest_clocks/third/on_ticket/outside/arms")
PREDICT = run_path(str(HERE / "predict.py"))
LAB = PREDICT["LAB"]


def test_transfer_and_unchanged_word():
    run_path(str(HERE / "read.py"))["check"]()


def test_price_limit_and_each_one_direction_control():
    run_path(str(HERE / "price.py"))["check"]()


def test_price_assignment_and_exact_optical_limit():
    witness = run_path(str(HERE / "conversion.py"))
    witness["totals"]()
    witness["trains"]()


def test_prediction_without_second_group():
    row = PREDICT["load"]()["62/1"]
    # Remove the other books, even the membership list. P only gets F's
    # release ordinals. Check another elimination order on reversed books.
    marks = PREDICT["release"](row)
    keep = list(reversed(row["arms"][0]))
    alone = {"arms": [keep], "books": {str(u): row["books"][str(u)] for u in keep}}
    values = PREDICT["reader"](alone, 0, marks)
    j = marks.index((193, 193))
    assert marks[j+1] == (194, 194)
    assert values[0, 1] == (4, True) and values[j, j+1] == (8, True)


def test_ratio_needs_circuit_closure():
    span = LAB["Circuits"]([{1: 2, 2: -1, 3: -1}, {2: 3, 3: -3}])
    # The first row alone cannot decide the individual differences.
    assert not span.reduce({1: 1, 3: -1})
    assert span.reduce({1: 1, 4: -1})
    assert LAB["Circuits"]([{1: 2, 2: -1, 3: -1}]).reduce({1: 1, 3: -1})


def test_passive_race_and_an_incomplete_record():
    reader = run_path(str(HERE / "link/threshold.py"))
    reader["check"]()
    with pytest.raises(AssertionError):
        reader["read"]("040103", False)


def test_three_live_transfer_layouts():
    check = run_path(str(HERE / "link/read.py"))["check"]
    for layout in ("single", "double", "bend"):
        check(layout)


def test_two_books_alone_and_priority_control():
    reader = run_path(str(HERE / "link/read.py"))
    bits = reader["two_readers"]
    raw = reader["json"].loads(reader["lzma"].decompress(
        (HERE / "link/order.json.xz").read_bytes()
    ))["runs"]
    for name, ordinary, swapped in (("direct", (0, 0), (1, 0)),
                                    ("one", (1, 0), (1, 1)),
                                    ("two", (1, 1), (1, 1))):
        lost = raw[f"189/{name}/cut/cut"]
        changed = raw[f"189/{name}/plain/plain/swap"]
        assert bits(lost["63154"], lost["62815"]) == ordinary
        assert bits(changed["63154"], changed["62815"], True) == swapped
        with pytest.raises(AssertionError):
            bits("", lost["62815"])


def test_arrival_dates_and_falsified_wait_conversion():
    run_path(str(HERE / "dates.py"))["check"]()
    run_path(str(HERE / "arrivals.py"))["check"]()


def test_a_missing_branch_hides_the_early_reply():
    nearby = run_path(str(HERE / "nearby.py"))
    row = nearby["load"]()["64/0/2"]
    for depth, station, intake in ((3, 63201, 20), (5, 63205, 18)):
        keep = nearby["neighbourhood"](row, depth)
        limited = dict(row, books={str(u): row["books"][str(u)] for u in keep})
        pred = nearby["forecast"](limited, depth)
        v, _, payer, date, *_ = pred["prompt/0"][2][3]
        assert (v, payer, date) == (63206, station, intake)
    # The unmarked reader must reject any payload in its input.
    near, order, word = keep[62737]
    keep[62737] = near, order, bytes([word[0] + 8]) + word[1:]
    with pytest.raises(AssertionError):
        nearby["Copies"](keep)


def test_price_floor_on_four_first_deliveries():
    reader = run_path(str(HERE / "news.py"))
    reader["check"]()
    group = reader["json"].loads(reader["lzma"].decompress((HERE / "news.json.xz").read_bytes()))
    row = group["0/15"]
    word = bytearray.fromhex(row["books"]["zero"]["62737"])
    # The answer reaches F at entry 5. Put it on a still earlier receipt.
    word[0] |= 2 * 8
    row["books"]["zero"]["62737"] = word.hex()
    with pytest.raises(AssertionError):
        reader["first"](row, 15)


def test_extending_the_pilot_constrains_mean_interval_only():
    reader = run_path(str(HERE / "link/mean.py"))
    reader["check"]()
    upper, q = reader["upper"], reader["Q"]
    floor = q(200785, 100000)
    assert upper(512, 1024, 3) < floor < upper(512, 1024, 4)
    assert upper(256, 512, 1) < floor < upper(256, 512, 2)
    assert upper(8, 16, 0) > floor


def test_price_changes_with_the_apparatus():
    run_path(str(HERE / "link/reprice.py"))["check"]()


def test_complete_sphere_work_and_all_doses():
    reader = run_path(str(HERE / "loops.py"))
    reader["check"]()
    run_path(str(HERE / "doses.py"))["check"]()
    case, sites = next(reader["openings"]())
    books = reader["purchases"]()[case, 96]
    # Damage a mark without affecting any station's balance.
    tape = bytearray.fromhex(books[0][0])
    tape[0] ^= 8
    books[0][0] = tape.hex()
    with pytest.raises(AssertionError):
        reader["counts"](sites, books, 96)


def test_first_delivery_order_and_outside_doors():
    reader = run_path(str(HERE / "order.py"))
    reader["check"]()
    run_path(str(HERE / "other.py"))["check"]()
    sites = dict(enumerate(reader["load"]()["mixed"]["trials"][15]))
    with pytest.raises(AssertionError):
        reader["first"](sites, "opposed", 15)
    with pytest.raises(AssertionError):
        reader["first"](sites, "mixed", 14)


def test_reverse_order_and_elapsed_time():
    run_path(str(HERE / "span.py"))["check"]()
    reader = run_path(str(HERE / "triple.py"))
    reader["check"]()
    trials = reader["json"].loads(reader["lzma"].decompress(reader["FILE"].read_bytes()))
    with pytest.raises(AssertionError):
        reader["verify"](trials[2], 1)
    # Interchanging responder dates cannot make order changes invisible.
    trials[1], trials[2] = trials[2], trials[1]
    with pytest.raises(AssertionError):
        reader["sharp"](trials)


def test_twelve_local_intervals_need_both_waves():
    reader = run_path(str(HERE / "double.py"))
    reader["check"]()
    group, _ = reader["json"].loads(reader["lzma"].decompress(reader["FILE"].read_bytes()))
    with pytest.raises(AssertionError):
        reader["comparison"](group, True)
    group["all"] = group["turned"]
    with pytest.raises(AssertionError):
        reader["comparison"](group, False)


def test_competing_copy_and_all_intake_cases():
    reader = run_path(str(HERE / "intakes.py"))
    lab, proof = reader["LAB"], reader["PROOF"]
    lab["check"]()
    proof["check"]()
    reader["check"]()
    chart, trials = proof["load"]()
    books, _ = trials["19/38/23/36"]
    assert lab["count"](books["10"], 23) is None
    assert reader["read"](books["10"], 23) == 3
    assert reader["read"](books["10"], 25) != 3

    # A copy in the same intake is allowed. A copy one intake earlier is fatal.
    offers = proof["enclose"](proof["local"](chart), 19, {19: 34, 21: 36, 38: 61})
    assert proof["valid"](offers, 3, unique=False)
    assert not proof["valid"](offers, 3)
    offers[10][2][23].add(16)
    assert not proof["valid"](offers, 3, unique=False)


def test_input_count_without_first_door_or_writer():
    reader = run_path(str(HERE / "fan.py"))
    base = reader["BASE"]
    base["check"]()
    reader["check"]()
    # The book at 8, including its initial payment, stays hidden.
    data = reader["load"]()
    books, _ = data["19/2/0/0"]
    alone = {str(v): books[str(v)] for v in (3, 19, 21)}
    reports = reader["panel"](alone)
    assert sum(r[0] for r in reports.values()) == 3
    assert reports[19][1] == 1
    assert reader["combine"](reports) == 2
    for v in reports:
        incomplete = dict(reports)
        incomplete[v] = None
        assert reader["combine"](incomplete) is None

    # A missing end mark cannot count as a zero.
    edited = list(alone["21"])
    edited[3] = bytes(t & ~(6 << 3) for t in bytes.fromhex(edited[3])).hex()
    alone["21"] = edited
    assert reader["combine"](reader["panel"](alone)) is None


def test_reject_delayed_return_and_disambiguate_false_pilot_count():
    reader = run_path(str(HERE / "fan.py"))
    base = reader["BASE"]
    data = base["load"]()
    blank = data["31000/changed"][0]
    genuine = data["31000/0/34/0"][0]
    for b in (blank, genuine):
        assert base["readings"](b) == (1, 1)
    assert reader["combine"](reader["panel"](blank)) == 0
    assert reader["combine"](reader["panel"](genuine)) == 1

    late, _ = reader["load"]()["3/late"]
    reports = reader["panel"](late)
    assert sum(r[0] for r in reports.values()) > 0
    assert reader["combine"](reports) is None


def test_ordinary_pair_orders_and_reverse_priority():
    lock = run_path(str(HERE / "lock.py"))
    lock["check"]()
    direct, reverse = lock["records"]()[-2:]
    for sites, lead in ((direct, 1), (reverse, 2)):
        books = {v: sites[v] for v in (0, 3, 10)}
        dates = lock["predecessors"](books, {0: 7, 10: 25})
        assert dates[0][485] == dates[10][485] == 485 - lead
        # The relay is necessary. A missing payment cannot be re-paired silently.
        broken = dict(books)
        broken[3] = {**books[3], "words": ""}
        with pytest.raises(ValueError):
            lock["predecessors"](broken, {0: 7, 10: 25})

    assert lock["period"](485, 1) == (lock["Fraction"](241, 242), lock["Fraction"](242, 241))
    assert lock["period"](485, 2) == (lock["Fraction"](120, 121), lock["Fraction"](121, 120))


def test_priority_independent_ticks_and_delayed_clock_failure():
    reader = run_path(str(HERE / "answer.py"))
    reader["check"]()
    ticks = reader["ticks"]
    received, issued = (False, 7), (True, 5)
    assert list(ticks([received, (False, 3), issued, issued], 7)) == [2]
    with pytest.raises(ValueError, match="Two pilot receipts"):
        list(ticks([received, received, issued], 7))
    with pytest.raises(ValueError, match="without a following issue"):
        list(ticks([issued, received], 7))


def test_late_news_and_all_returning_guide_periods():
    reader = run_path(str(HERE / "feasible.py"))
    q = reader["Q"]
    first, second = reader["clock_bounds"]()
    assert q("0.12230175626") < first[0] < first[1] < q("0.12230175627")
    assert q("0.14850897275") < second[0] < second[1] < q("0.14850897276")
    cap = reader["TRAIN"]["ceiling"]
    # A different contact does not refresh the bit on revisiting a station.
    assert cap((1, 2, 1, 3, 1), 1) == 2
    assert cap((1, 2, 1, 3, 1), 2) == 3
    assert cap((1, 2, 1, 3, 1), 3) == 4


def test_live_clocks_and_changed_hands():
    run_path(str(HERE / "beat_read.py"))["check"]()


def test_clock_needs_the_reply_and_the_immediate_route():
    reader = run_path(str(HERE / "beat_read.py"))
    lab = reader["LAB"]
    row = lab["load"]()["68/3/0"]
    panel = lab["arm"](row, 0)
    forecast = lab["forecast"](lab["book"](row, lab["F"]), lab["arm"](row, 1), lab["arm"](row, 2))
    mark = next(m for m, (clock, _, _) in forecast.items() if clock == lab["RIGHT"])
    route = reader["ROUTES"][1]
    receiver = reader["Receiver"](panel)
    assert receiver.read(route, mark) == (2, False)
    start = receiver.follow(route, mark)
    key = route[-1], start
    receiver.issue.pop(key)
    assert receiver.read(route, mark) == (None, False)
    receiver = reader["Receiver"](panel)
    receiver.issue[route[0], receiver.arrival[lab["F"], route[0], mark]].pop(route[1])
    assert receiver.read(route, mark) == (None, False)


def test_signed_steps_need_consistent_paths():
    # A direct passage and a two-step route to the same ticket disagree.
    graph = {1: [(2, "a", 1), (3, "b", 1)],
             2: [(1, "a", -1), (3, "c", 1)],
             3: [(1, "b", -1), (2, "c", -1)]}
    with pytest.raises(AssertionError):
        LAB["paths"](graph)
