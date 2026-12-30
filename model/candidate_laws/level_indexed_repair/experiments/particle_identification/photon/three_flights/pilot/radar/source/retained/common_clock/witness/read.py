"""Compare matched events using three different restrictions of the local books."""

from collections import Counter, defaultdict
from math import log2
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
A = run_path(str(HERE.parent / "read.py"))
load, signed = A["load"], A["signed"]
LAW = next(p for p in HERE.parents if p.name == "level_indexed_repair")
bright = run_path(str(LAW / "three_phase.py"))["bright"]


def events(page, side, peer):
    return [i for i, (action, v, _) in enumerate(page) if (action, v) == (side, peer)]


def count(page, stop, payer=None):
    return sum(s == "in" and (payer is None or p == payer) for s, p, _ in page[:stop])


def interval(page, a, b, payer=None):
    assert a < b
    return count(page, b + 1, payer) - count(page, a + 1, payer)


def phase(ticks):
    exits = [i for i in range(3) if bright(0, ticks, 1, i)]
    assert exits == [ticks % 3]
    return exits[0]


def verify_science(log, original):
    # Remove pilot traffic and any additional report. Require the original
    # word sequence at each science station, not just the same destination.
    old, _ = signed(original, False)
    for h, base in old.items():
        science = [
            event for event in log[h] if event[1] not in {1930, 1945, 422, 1932, 2021}
        ]
        if h in (1950, 1947):
            science = [
                event
                for event in science
                if (event[0], event[1])
                not in ({("in", 1947)} if h == 1950 else {("out", 1950)})
            ]
        assert science[: len(base)] == base
    detector = log[417]
    (hit,) = events(detector, "in", 320)
    (send,) = events(detector, "out", 160)
    return interval(detector, hit, send, 422) - 1


def intermediate(books, original, times):
    def read(page):
        (start,) = events(page, "out", 1947)
        (end,) = events(page, "in", 1949)
        reports = events(page, "in", 1947)
        periods = interval(page, start, end, 1945)
        assert interval(page, start, end) == periods + 1 + len(reports)
        measured = interval(page, start, reports[0], 1945) if reports else None
        return periods, measured

    ref = books["4/3/1603"]["0/0/6/8"]
    _, normal = read(signed(ref, False)[0][1950])
    assert normal == 9
    total = Counter()
    for key, group in books.items():
        for settings, pages in group.items():
            delay, loss, begin, mark = map(int, settings.split("/"))
            log, _ = signed(pages, False)
            wait = verify_science(log, original[key]["shots"]["0"])
            assert wait == delay
            pulse, observed = read(log[1950])
            assert pulse == times[key] + wait - loss
            if not mark:
                assert observed is None
                if delay == loss and delay:
                    assert pages["1950"] == group["0/0/6/0"]["1950"]
                    total["identical local books"] += 1
                continue
            relay = log[1947]
            (opening,) = events(relay, "in", 1950)
            (payment,) = events(relay, "out", 1950)
            assert interval(relay, opening, payment, 1930) == mark
            shortfall = normal + mark - 8 - observed
            corrected = pulse + shortfall
            if begin == 14 and loss and mark == 8:
                assert corrected == times[key] + wait - 1
                assert pages["1950"] == group["0/0/6/8"]["1950"]
                total["miss after witness"] += 1
            else:
                assert corrected == times[key] + wait
                total["early recovery" if begin == 6 else "control recovery"] += 1
    assert total == {
        "identical local books": 16,
        "early recovery": 72,
        "miss after witness": 8,
        "control recovery": 24,
    }
    print("Intermediate witness", dict(total))


def lift(log, parents, observer, source, left, right):
    # Identify the two actual pilot receipts at the events, then find their
    # matching issues in the pilot's book. Only that observer's own credits
    # between the issues are used, without knowing the gap settings.
    page = log[observer]
    marks = events(page, "in", source)

    def stamp(i):
        j = max(slot for slot in marks if slot < i)
        sender, idx = parents[observer, j]
        assert sender == source
        return idx

    return interval(log[source], stamp(left), stamp(right))


def ambiguity(group):
    # Classify by complete available words before looking at the measured wait.
    for stations, expected in (
        ((1950,), 24),
        ((1950, 1947), 30),
        ((1950, 1947, 1945), 48),
        ((1950, 1947, 1930), 48),
    ):
        classes = defaultdict(Counter)
        for pages in group.values():
            local = tuple(pages[str(h)] for h in stations)
            log, _ = signed(pages, False)
            page = log[417]
            (hit,) = events(page, "in", 320)
            (send,) = events(page, "out", 160)
            classes[local][interval(page, hit, send, 422) - 1] += 1
        assert sum(max(row.values()) for row in classes.values()) == expected
        entropy = (
            sum(
                n * log2(sum(row.values()) / n)
                for row in classes.values()
                for n in row.values()
            )
            / 48
        )
        assert round(entropy, 6) == {24: 1.125815, 30: 0.812907, 48: 0}[expected]


def crossed(books):
    optical = load(HERE.parents[1] / "off_path.json.gz")
    total = Counter()
    for key, rows in books.items():
        sense, sector, mask, store = map(int, key.split("/"))
        arm = f"{sector}/{sense}/vacant/2/0"
        (bearing, duration), _, _ = A["R"]["PREV"]["decode"](optical[arm], arm, False)
        assert bearing == 417
        seen = set()
        for location, branch in rows["cross"].items():
            commands, _ = signed(branch["commands"], False)
            station = int(location)
            assert {p for side, p, _ in commands[station] if side == "out"} == set(
                A["R"]["P"]["peers"](station)
            )
            for k, pages in branch["shots"].items():
                log, _ = signed(pages, False)
                assert verify_science(log, rows["bare"]) == 0
                first = events(log[1930], "in", 1935)[0]
                start = events(log[1930], "out", 1947)[0]
                f = int(first < start)
                seen.add(f)
                t = int(k)
                issue = events(log[1950], "out", 1947)[0]
                assert count(log[1950], issue, 1945) == t
                relay = events(log[1947], "in", 1950)[0]
                mirror = events(log[417], "in", 320)[0]
                assert count(log[1947], relay, 1930) == t + 1 - f
                assert count(log[417], mirror, 422) == t + duration - 15 - f
                total["both relay dates"] += 1
                arrival = events(log[1950], "in", 1949)
                if mask & (1 << A["STORES"].index(store)):
                    (end,) = arrival
                    assert interval(log[1950], issue, end, 1945) == duration - 4 + int(
                        store == 189
                    )
                    total["return"] += 1
                else:
                    assert not arrival
                    total["stop"] += 1
        assert seen == {0, 1}
    assert total == {"both relay dates": 192, "return": 96, "stop": 96}
    print("Phase comparison", dict(total))


def closing(books, original, times):
    total = Counter()
    for key, group in books.items():
        if key in times:
            assert len(group) == 48
            ambiguity(group)
        for settings, pages in group.items():
            delay, loss_a, loss_b = map(int, settings.split("/"))
            log, parents = signed(pages, False)
            wait = verify_science(log, original[key]["shots"]["0"])
            assert wait == delay
            a, b = log[1950], log[1947]
            sends = events(a, "out", 1947)
            receives = events(b, "in", 1950)
            if key not in times:
                assert len(sends) == len(receives) == 1 and not events(a, "in", 1949)
                assert not events(a, "in", 1947)
                total["silent"] += 1
                continue
            launch, report = sends
            (detect,) = events(a, "in", 1949)
            (ack,) = events(a, "in", 1947)
            begin, end = receives
            (issue,) = events(b, "out", 1950)
            assert launch < detect < report < ack and begin < end < issue
            assert parents[1947, begin] == (1950, launch)
            assert parents[1947, end] == (1950, report)
            assert parents[1950, ack] == (1947, issue)
            elapsed = times[key] + wait
            left = interval(a, launch, detect, 1945)
            right = interval(b, begin, end, 1930)
            assert (left, right) == (elapsed - loss_a, elapsed - loss_b)
            for page, x, y, marks in (
                (a, launch, detect, left),
                (b, begin, end, right),
            ):
                ticks = interval(page, x, y)
                assert ticks == marks + 1
                assert phase(ticks) == phase(marks + 1)
            # A further comparison using only signed events at the two issuers.
            assert lift(log, parents, 1950, 1945, launch, detect) == elapsed
            assert lift(log, parents, 1947, 1930, begin, end) == elapsed
            total["both issuing clocks"] += 1
            if min(loss_a, loss_b) == 0:
                assert max(left, right) == elapsed
                total["one uninterrupted"] += 1
            else:
                assert max(left, right) == elapsed - min(loss_a, loss_b)
                total["both interrupted"] += 1
            if loss_a == loss_b == 1 and delay:
                twin = group[f"{delay - 1}/0/0"]
                assert all(twin[h] == pages[h] for h in ("1950", "1947"))
                assert pages["417"] != twin["417"]
                total["identical paired books"] += 1
    assert total == {
        "silent": 16,
        "both issuing clocks": 384,
        "one uninterrupted": 168,
        "both interrupted": 216,
        "identical paired books": 16,
    }
    print("Closing report", dict(total))


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    original = load(HERE.parent / "clocks.json.gz")
    _, times = A["clock_readings"](original)
    intermediate(load(HERE / "witness.json.gz"), original, times)
    closing(load(HERE / "closing.json.gz"), original, times)
    crossed(load(HERE / "phase.json.gz"))
