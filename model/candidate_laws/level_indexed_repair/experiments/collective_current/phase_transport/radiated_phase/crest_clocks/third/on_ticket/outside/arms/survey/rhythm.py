"""Recover source intervals from one receiver before consulting the source."""

from collections import Counter
from itertools import pairwise, permutations
from pathlib import Path
from runpy import run_path
import sys

HERE = Path(__file__).resolve().parent
TRANSFER = run_path(str(HERE / "transfer.py"))
LAB = TRANSFER["LAB"]
ENROLLED = LAB["enrolled"]()
DRIVES = LAB["SINGLE"] | LAB["MULTI"]
ORDERS = tuple(permutations(range(3)))


def channels(h, order):
    """Inlet labels from ordinary encounters, with the supplied local priority."""
    a, b = (e[1] for e in TRANSFER["pair"](h))
    clock = ENROLLED[h][0]
    prior = sorted((a, b, clock))
    return tuple(order.index(prior.index(v)) for v in (a, b, clock))


def listen(word, ranks):
    """Use only the received entries and channel assignments at this home."""
    a, b, k = ranks
    delta = TRANSFER["correction"](a, b, k)
    events = []
    ticks = 0
    for value in word:
        assert value < 6
        if value == k+3:
            ticks += 1
        elif value >= 3:
            events.append((value-3, ticks))
    assert ticks == 320 and len(events) >= 4 and len(events) % 2 == 0
    assert [v for v, _ in events] == [b, a]*(len(events)//2)
    incoming = [t for _, t in events[::2]]
    outgoing = [t for _, t in events[1::2]]
    observed = tuple(t-s for s, t in zip(outgoing[:-1], incoming[1:], strict=True))
    doubled = tuple(n+1-delta for n in observed)
    assert all(n > 0 and n % 2 == 0 for n in doubled)
    # Check the companion return separately. The A-to-B decoder above
    # never uses two B events to obtain an interval.
    assert all(t-s == 1-delta for s, t in zip(incoming, outgoing, strict=True))
    assert doubled == tuple(t-s for s, t in pairwise(incoming))
    return tuple(n//2 for n in doubled), observed, tuple(incoming), tuple(outgoing)


def source(book):
    # The source compares incoming payments at its own two doors.
    count, dates = 0, []
    for side, v, _ in book:
        if side == "in":
            count += int(v == 63112)
            if v == 63206:
                dates.append(count)
    return tuple(dates)


def compare(raw, order, control):
    """Decode changing inlet ranks back to payer identities for bilateral checks."""
    standard = dict(raw)
    for h in ENROLLED:
        key = str(h)
        standard[key] = bytes(w if w < 3 else 3+order[w-3]
                              for w in bytes.fromhex(raw[key])).hex()
    log, issues = LAB["decode"](standard, 320)
    assert issues == 371673
    baseline = {}
    for u, page in log.items():
        w = bytes.fromhex(standard[str(u)])
        kept = bytes(x for x, e in zip(w, page, strict=True) if LAB["side"](e, u) not in DRIVES)
        if kept:
            baseline[str(u)] = kept.hex()
        if u in DRIVES:
            assert sum(a == "out" for a, _, _ in page) == 960
    assert baseline == control
    return source(log[63201])


def check():
    data = LAB["load"](HERE / "rhythm.json.gz")
    assert set(data) == {"a", "b"}
    keys = {"".join(map(str, order)) for order in ORDERS}
    scores = Counter()
    for case, rows in data.items():
        assert rows.keys() == keys | {"off"}
        counts = {h: [] for h in ENROLLED}
        dates_at = {h: [] for h in ENROLLED}
        dates = set()
        for order in ORDERS:
            raw = rows["".join(map(str, order))]
            readings = {h: listen(bytes.fromhex(raw[str(h)]), channels(h, order))
                        for h in ENROLLED}
            received = compare(raw, order, rows["off"])
            dates.add(received)
            gaps = tuple(t-s for s, t in pairwise(received))
            for h, (decoded, marks, before, after) in readings.items():
                a, b, k = channels(h, order)
                dates_at[h].append([(c, c+int(v < k)) for pair in zip(before, after, strict=True)
                                    for c, v in zip(pair, (b, a), strict=True)])
                assert decoded == gaps
                counts[h].append(marks)
                scores[case] += len(decoded)
        silent, _ = LAB["signed"](rows["off"], False)
        assert dates == {source(silent[63201])}
        actual, = list(dates)
        expected = ((3, 4, 7, 9, 16, 20, 21, 26, 32, 34, 41) if case == "a"
                    else (3, 10, 12, 18, 23, 24, 28, 35, 37, 40, 41))
        assert actual == expected
        for h, tests in counts.items():
            # Compare the same received events under all six chart permutations.
            # Intersect the six closed bins without consulting the forecast.
            ticks = []
            for group in zip(*dates_at[h], strict=True):
                raw, corrected = zip(*group, strict=True)
                lower, upper = max(raw), min(raw)+1
                assert lower == upper and set(corrected) == {lower}
                assert 1 <= lower < 320
                ticks.append(lower)
            assert all(y-x == 1 for x, y in zip(ticks[::2], ticks[1::2], strict=True))
            assert [v-u for u, v in pairwise(ticks[::2])] == [2*(v-u) for u, v in pairwise(actual)]
            for (s, t), observed in zip(pairwise(actual), zip(*tests, strict=True), strict=True):
                d = 2*(t-s)
                assert Counter(observed) == {d-2: 1, d-1: 4, d: 1}
        print(case, actual, scores[case], "local comparisons")
    assert scores == {"a": 21540, "b": 21540}
    return scores


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:]:
        raise SystemExit("Enable assertions and run without arguments.")
    check()
