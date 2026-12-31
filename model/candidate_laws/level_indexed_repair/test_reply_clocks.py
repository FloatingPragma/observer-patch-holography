"""Cross-check interval transfer and the geometry control from local reply marks."""

from collections import Counter
from fractions import Fraction
from itertools import combinations, product
from pathlib import Path
from runpy import run_path

import pytest

HERE = (Path(__file__).parent / "experiments/source_cone_geometry"
        / "arrivals/reciprocity/replies")
R = run_path(str(HERE / "read.py"))


def test_reply_clocks():
    (old, new), calls = R["check"]()
    for unit in ("credits", "intakes"):
        for criterion in ("shift", "affine"):
            assert old["pair", unit, criterion] == 10
            assert new["pair", unit, criterion] == 50
        for tag in ("pair", "other"):
            assert new[tag, unit, "merge"] == 0
    assert old["pair", "credits", "merge"] == 10
    assert old["pair", "intakes", "merge"] == 16

    def other(result, unit):
        return [result["other", unit, k] for k in ("shift", "affine", "merge")]

    assert other(old, "credits") == [48417, 48452, 1408]
    assert other(old, "intakes") == [54438, 54438, 1990]
    assert other(new, "credits") == [62925, 63675, 0]
    assert other(new, "intakes") == [63675, 63675, 0]
    assert calls[0] == dict(start=14, prompt=15, all=12, reply=14,
                            two_clocks=14, three_clocks=13)
    for result in calls[1:]:
        assert result == dict(start=18, prompt=18, all=18, reply=18,
                              two_clocks=18, three_clocks=14)


def test_opening_budget_from_each_register():
    row = R["load"]("balanced")[0]
    missing = Counter()
    budget = 0
    for key, (doors, _, _) in row["contacts"].items():
        odd = int(key) % 2
        income = sum(str(h) in row["contacts"] for h in doors)
        missing[odd] += 3-income
        # Work backwards from the last required purchase and retained unit.
        need = 1
        for _ in range(128):
            need += 3
            if _ < 127 or odd:
                need -= income
        budget += need
    assert missing == {0: 15, 1: 15}
    assert budget == 4*2550 and budget + sum(missing.values()) == 10230


def direct_dates(text, launch):
    """Use one caller's three incoming ticket streams. No routing graph or clock origin."""
    counts = [0, 0, 0]
    answers = {}
    for value in bytes.fromhex(text):
        side = value % 8
        if side >= 3:
            counts[side-3] += 1
            for bit in (16, 32, 64, 128):
                if value & bit:
                    answers.setdefault(bit, max(counts)-launch)
    return tuple(answers[bit] for bit in (16, 32, 64, 128))


def test_range_from_payments_alone():
    for row in R["load"]("radar")[1:]:
        ranges = {}
        for case, arm in row["arms"].items():
            u, v = map(int, case.split("/"))
            p, q, r, s = direct_dates(arm["words"][str(u)], row["at"]//3)
            assert q-p == 1 and (r, s) == (p+3, p+7)
            ranges[u, v] = p
        assert all(ranges[v, u] == d for (u, v), d in ranges.items())
        leaves = (368, 826, 2174)
        assert [ranges[492, h] for h in leaves] == [14]*3
        assert [ranges[i, j] for i, j in combinations(leaves, 2)] == [28]*3
        assert [ranges[key] for key in R["SHORT"]] == [2]*3
        # Independent squared-distance check, allowing one tick on every datum.
        # Each leaf cost is <= 3. Write the two costs as 3-x and 3-y.
        # (21+x+y)^2 - [(12+x)^2+(12+y)^2+(12+x)(12+y)]
        # = 9+6(x+y)+xy > 0. Check every coefficient of this bilinear form.
        for x, y in ((0, 0), (1, 0), (0, 1), (1, 1)):
            a, b = 12+x, 12+y
            assert (21+x+y)**2 - (a*a+b*b+a*b) == 9+6*(x+y)+x*y


def test_reject_a_wrong_copy_and_a_merged_anchor():
    assert not R["affine"]([86, 86, 92, 104])
    row = R["load"]("radar")[1]
    sites = {int(h): page for h, page in row["contacts"].items()}
    words = row["arms"]["492/368"]["words"]
    R["payloads"](sites, words, 492)
    word = bytearray.fromhex(words["492"])
    word[0] ^= 16
    words["492"] = word.hex()
    with pytest.raises(AssertionError):
        R["payloads"](sites, words, 492)


def test_two_frequencies_and_the_fresh_comparisons():
    pulses = HERE / "pulses"
    assert run_path(str(pulses / "read.py"))["check"]() == {
        "events": 19200, "missing": 984, "two": 18216, "first_only": 1512,
        "gaps": 19152, "changed": 504, "compared": 9576, "span": 24, "loss": 4,
    }
    assert run_path(str(pulses / "phase.py"))["check"]() == (
        dict(trials=24, events=9600, by_reverse=494),
        dict(trials=112, events=27888, by_reverse=1680, changed=336, compared=13888),
    )


def test_unique_phase_and_the_shorter_alias():
    p = run_path(str(HERE / "pulses/period.py"))
    for reverse in (False, True):
        table = p["calibrate"](reverse, long=True)
        assert len(table) == 8*249
        shorter = {}
        for word, (d, _, _, _, _) in table.items():
            shorter.setdefault(word[:-1], set()).add(d)
        assert any(len(options) > 1 for options in shorter.values())
        assert p["predict"](table, "L"*238) is None
        # Independently determine when either outlet must miss on the orbit.
        orbit = p["cycle"](p["LONG"], 144)
        for u, gap in ((516, 40), (530, 95)):
            assert [j for j in range(144) if u not in orbit[j][1]] == [gap]


def test_two_missing_payments_without_reading_the_outputs():
    lab = run_path(str(HERE / "pulses/omissions.py"))
    assert lab["check"]() == (
        dict(positions=32256, gaps=224, shift_misses=448), {0: 108, 1: 4},
    )
    row = lab["PHASE"]["archive"]()[0]
    trial = row["trials"]["full/273/0"]
    # Independent check at both ends using just the local opcodes. Do not
    # read the clock, the reply writer or the sender's phase.
    for h, due, credit in ((516, 195, 526), (530, 250, 652)):
        door = row["contacts"][str(h)][0].index(541)
        slot = row["contacts"][str(h)][1].index(541)+3
        ops = [v % 8 for v in bytes.fromhex(trial["words"][str(h)])]
        bounds = [i for i, op in enumerate(ops) if op == door]
        assert sum(op >= 3 for op in ops[:bounds[due-1]]) == credit
        misses = [j for j in range(151, 295) if slot not in ops[bounds[j-1]+1:bounds[j]]]
        assert misses == [due]


def test_ordinary_stock_does_not_transfer_the_calibration():
    scan = run_path(str(HERE / "pulses/scan.py"))
    assert scan["check"]() == {
        46: dict(windows=75948, calibrated=4122, best=21, all=0, with_groups=0),
        54: dict(windows=74028, calibrated=117, best=13, all=0, with_groups=0),
        238: dict(windows=66108),
        246: dict(windows=64188),
    }


def test_hidden_outlet_readings_and_clock_errors():
    reader = run_path(str(HERE / "crossing/read.py"))
    scores, changes, errors = reader["check"]()
    assert scores == {
        "unbracketed": 8, "readings": 3668, "exact brackets": 2540,
        "third fails": 1980, "third anchor": 8,
        ("blind", 2): 328, ("blind", 3): 1672, ("blind", 4): 896, ("blind", 5): 772,
        ("calibrated", 0): 266, ("calibrated", 1): 1734,
        ("calibrated", 2): 1292, ("calibrated", 3): 376,
    }
    assert changes == [[257, 258]]*2 + [[258, 257]]*2 + [[258, 258]]*4
    assert errors == [(24, Fraction(605, 213), Fraction(4340, 1149)),
                      (84, Fraction(250, 151), Fraction(20345, 1593))]


def test_two_intervals_certify_the_best_rate_without_the_optimizer():
    reader = run_path(str(HERE / "crossing/read.py"))
    row = reader["load"]("crossing")[3]
    assert row["seed"] == 42049 and row["reverse"]
    _, priority, words = row["books"]["408"]
    counts = Counter()
    marks = []
    for value in bytes.fromhex(words):
        if (value & 7) >= 3:
            payer = priority[(value & 7)-3]
            counts[payer] += 1
            if payer == 397:
                marks.append((counts[387], counts[415]))
    assert [marks[i-1] for i in (1, 122, 321)] == [(0, 1), (121, 122), (312, 328)]
    # At t=109/213 the two opposing inequalities coincide. Verify all
    # other intervals too, allowing neither a different rate nor a phase.
    assert 242*109-121*213 == 206*213-397*109 == 605
    assert max(abs(104*(d-b)-109*(c-a))
               for (a, b), (c, d) in combinations(marks, 2)) == 605


def test_rate_on_short_words_against_all_pair_constraints():
    solver = run_path(str(HERE / "crossing/conversion.py"))
    for steps in product(((0, 0), (0, 2), (3, 0), (1, 1), (2, 1)), repeat=4):
        points = [(0, 0)]
        for a, b in steps:
            n, y = points[-1]
            points.append((n+a+b, y+b))
        n, y = points[-1]
        if y in (0, n):
            continue
        # Every nonempty interval bounds the allowable rate from both sides.
        intervals = [(m-n, z-y) for (n, y), (m, z) in combinations(points, 2) if m > n]
        expected = max(Fraction(b*m-c*n, m+n)
                       for (n, b), (m, c) in product(intervals, repeat=2))
        t, e, _, _ = solver["fit"](points)
        assert e == expected and all(abs(b-n*t) <= e for n, b in intervals)


def test_distant_arms_by_ticket_alone():
    reader = run_path(str(HERE / "crossing/read.py"))
    row = reader["load"]("rates")[0]
    assert row["seed"] == 46021 and not row["reverse"]
    for tag, expected in (("0/-1", (815, 862)), ("0/1", (827, 850))):
        arm = row["arms"][tag]
        paid = Counter()
        for value in bytes.fromhex(arm["words"]["408"]):
            if (value & 7) >= 3:
                paid[row["roster"]["408"][1][(value & 7)-3]] += 1
            if paid[415] == 859:
                break
        assert sum(paid.values()) == 2537
        assert (paid[387]-1, paid[397]) == expected


def test_collector_pair_for_every_possible_short_visit():
    # The extra hand is on door 1. Remove only that collector contact.
    for available in range(7):
        a, b = min(available, 3), min(available+1, 3)
        left = {(2+j) % 3 for j in range(a)}
        right = {(1+j) % 3 for j in range(b)}
        assert left-{1} == right-{1}
        if a < 3:
            assert b == a+1 and (2+a) % 3 == (1+b) % 3
        else:
            assert b == a and left == right == {0, 1, 2}


def test_three_panels_date_the_held_out_book():
    m = run_path(str(HERE / "crossing/meetings.py"))
    totals = m["check"]()
    for name, available, immediate, streams in (
        ("ordinary", 3776, 6888, ((1048, 114, 3020, 3704), (862, 56, 2530, 2864),
                                  (1200, 194, 3386, 3710))),
        ("reserve", 30522, 65640, ((16380, 636, 48470, 58348), (14966, 202, 44692, 47894),
                                    (16792, 822, 49494, 58368))),
    ):
        data = totals[name]
        assert (data["available"], data["immediate"]) == (available, immediate)
        for tag, expected in zip(("primary", "short", "joined"), streams):
            assert not data[tag, "abstain"]
            assert tuple(data[tag, k] for k in ("held", "irregular", "receipts", "dates")) == expected
    assert totals["low"]["available"] == 1784
    assert totals["ordinary"]["primary", "longest"] == 774
    assert totals["reserve"]["primary", "longest"] == 1660
    for tag in ("primary", "short", "joined"):
        assert totals["low"][tag, "abstain"] == 4


def test_irregular_meeting_from_three_separate_arms():
    m = run_path(str(HERE / "crossing/meetings.py"))
    panels = m["P"]["PANELS"]
    assert len({h for group in panels for h in group} | {408}) == 16
    row = m["load"]()[0]
    assert row["seed"] == 48131 and not row["reverse"]
    words = row["arms"]["ordinary"]["words"]
    # Supply the opening order by hand. No book at 408 enters this reader.
    roster = {int(k): v for k, v in row["roster"].items() if k != "408"}
    views = {int(k): m["P"]["redact"](w) for k, w in words.items()}
    full = (387, 397, 415)
    guess, clocks = m["forecast"](roster, views, [full, full])
    assert len(guess) == 244 and guess[:128] == [full]*128
    assert guess[128:130] == [(397, 415), full]
    # The first missed slot is followed by a payment with one fewer tick
    # on the payee counter. The other clocks are still in step.
    assert clocks[387][0][129] == 129
    assert clocks[397][0][129] == clocks[415][0][129] == 128
    assert m["forecast"](roster, views, [full, (397, 415)])[0] is None
    changed = bytes(v if v % 8 >= 3 else 0 for v in bytes.fromhex(words["387"]))
    assert m["P"]["redact"](changed.hex())[1] == views[387][1]


def test_sharp_drift_on_three_independently_dated_stops():
    m = run_path(str(HERE / "crossing/meetings.py"))
    for row in m["load"]():
        n, ordinals = {48131: (243, (232, 236, 241)),
                       48611: (283, (265, 271, 277))}[row["seed"]]
        arm = row["arms"]["ordinary"]
        roster = {int(k): p for k, p in row["roster"].items()}
        views = {int(k): m["P"]["redact"](w) for k, w in arm["words"].items()}
        full = tuple(roster[408][1])
        seq, clocks = m["forecast"](roster, views, [full, full])
        assert len(seq) == n+1 and seq[-1] == full
        for u, k in zip((387, 397, 415), ordinals):
            assert sum(u in g for g in seq) == k and clocks[u][0][k] == n
        # P = 1000 and epsilon = 1. Check both extremal assignments at every
        # possible link, even when some events did not occur on this branch.
        for sign in (-1, 1):
            t = [500*j+sign*max(0, j-4) for j in range(2*n+2)]
            assert t[:5] == [0, 500, 1000, 1500, 2000]
            assert all(499 <= y-x <= 501 for x, y in zip(t, t[1:]))
            assert t[-1]-t[1] == 1000*n+sign*(2*n-3)


def test_two_finite_phases_and_the_first_repeated_reading():
    t = run_path(str(HERE / "pulses/terminal.py"))
    assert t["check"]() == [(8064, 48), (4032, 24)]
    assert t["possible"]((3, 5), (3, 5), (8, 144), 168) == [0, 144]
    with pytest.raises(AssertionError):
        t["local_phase"]([1]*8)
    with pytest.raises(AssertionError):
        t["local_phase"]([0, 0, 1])


def test_periods_from_direct_paid_doors_on_a_powered_path():
    # A calculation on the powered device only. Use actual paid doors and
    # compare the first repeated configuration, without assuming the period.
    q, previous = 1, 0
    for length in range(1, 9):
        q, previous = 3*q-previous, q
        for direction in (1, -1):
            # Door zero points left, one right, two out of the path.
            hand = [(i+direction) % 3 for i in range(length)]
            stock = [2*i+1 for i in range(length)]  # available above the resident
            seen, terminal = {}, []
            while (key := (tuple(hand), tuple(stock))) not in seen:
                assert len(seen) < 50000
                seen[key] = len(terminal)
                hit = 0
                for lane in (0, 1):
                    for i in range(lane, length, 2):
                        for _ in range(min(3, stock[i])):
                            door = hand[i]
                            hand[i] = (door + (1 if i % 2 else direction)) % 3
                            stock[i] -= 1
                            if door == 0 and i > 0:
                                stock[i-1] += 1
                            elif door == 1 and i+1 < length:
                                stock[i+1] += 1
                            elif i == length-1 and door == 2:
                                hit += 1
                    for i in range(1-lane, length, 2):
                        stock[i] += 1+(i == length-1)
                terminal.append(hit)
            word = terminal[seen[key]:]
            assert len(word) == q and word.count(0) == 1 and sum(word) == q-1
            if length == 8:
                assert seen[key] == (20475 if direction == 1 else 20538)
