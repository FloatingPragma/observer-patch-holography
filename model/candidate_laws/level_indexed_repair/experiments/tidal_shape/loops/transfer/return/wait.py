"""Time the known funding boundary at 46 with dispatch receipts withheld."""

from collections import Counter
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
R = run_path(str(HERE / "read.py"))


def observe(word, grant):
    """Keep the spent-balance prefix, then separate incoming tape and answer key."""
    balance = grant
    paid = []
    incoming = []
    empty = None
    for inc, v in word:
        balance += 1 if inc else -1
        assert balance >= 0
        if inc:
            incoming.append(v)
        else:
            assert v == (31, 27, 71)[len(paid) % 3]
            paid.append(86 + len(incoming))
            if not balance and empty is None:
                empty = len(incoming)
    assert balance == 0 and empty is not None
    return empty, incoming, paid[1::3]


def forecasts(empty, incoming, g):
    # The lower and upper predictions here use no later entries.
    j = 0
    for t, v in enumerate(incoming, 1):
        j += v == 27
        if v != 27 or t <= empty:
            continue
        k = 86 + t
        p = 86 + 3 * j - 1 - g
        if k < p:
            yield j, k, p


def tighten(incoming, p):
    # Separate retrospective bound using only the incoming payer order.
    i = p - 87
    priority = (27, 31, 71)
    excess = 0
    for a, b in zip(incoming[i : i + 2], incoming[i + 1 : i + 3]):
        if priority.index(a) >= priority.index(b):
            break
        excess += 1
    return excess


def decode(first, second, initial=86, priority=(27, 31, 71)):
    """Only the two incoming strings, counted on the reader's own credit."""
    assert len(first) == len(second)
    i = 0
    dates = {}
    while i < len(first):
        if first[i] == second[i]:
            size = 1
        elif first[i + 1] == second[i]:
            size = 2
        else:
            size = 3
        chunk = first[i : i + size]
        assert len(chunk) == len(set(chunk)) == size
        assert sorted(chunk, key=priority.index) == chunk
        assert second[i : i + size] == chunk[::-1]
        for t in range(i + 1, i + size + 1):
            dates[initial + t] = initial + i + size
        i += size
    return dates


def clearance(dates, g, initial=86):
    """After this many arrivals, earlier grants must have been fully spent."""
    previous = 0
    for groups, end in enumerate(sorted(set(dates.values()))):
        if 3 * groups >= g + previous:
            return previous
        previous = end - initial
    return previous


def all_exits(dates, g, word, initial=86, rotation=(31, 27, 71)):
    """Predict every later payment and check the outgoing positions afterwards."""
    bound = clearance(dates, g, initial)
    forecast = [
        (dates[t], rotation[(g + t - initial - 1) % 3])
        for t in range(initial + 1 + bound, initial + 1 + len(dates))
    ]
    key = []
    credit = initial
    for inc, v in word:
        credit += inc
        if not inc:
            key.append((credit, v))
    assert len(key) == g + len(dates)
    assert forecast == key[g + bound :]
    return Counter(v for k, v in forecast), bound


def turned():
    S = R["S"]
    saved = R["T"]["read"](HERE / "reverse.json.gz")
    roster = {46: ([71, 31, 27], [71, 31, 27])}
    assert set(saved) == {S["A"], S["B"]} and sum(map(len, saved.values())) == 192
    return {
        (a, label): S["answer"](46, bytes.fromhex(record["word"]), roster)
        for a in "AB"
        for label, record in saved[S[a]].items()
    }


def tally(rows):
    reverse = turned()
    hits = Counter()
    destinations = Counter()
    changed = 0
    shifts = Counter()
    comparisons = Counter()
    all_gaps = Counter()
    late = Counter()
    exact = Counter()
    totals = Counter()
    eligible = set()
    seen = set()
    control = []
    for a, label, w, start, front in rows:
        h = int(label[0])
        g = 7 - h
        assert start["46"] == [86, 86, 1, 1]
        totals["runs"] += 1
        seen.add(tuple(sorted(w.items())))
        # Decode without a single dispatch. Then open both keys for validation.
        opposite = reverse.pop((a, label))
        first = [v for inc, v in w[46] if inc]
        second = [v for inc, v in opposite if inc]
        dates = decode(first, second)
        counts, bound = all_exits(dates, g, w[46])
        destinations.update(counts)
        changed += first != second
        assert [v if not inc else None for inc, v in w[46]] == [
            v if not inc else None for inc, v in opposite
        ]
        empty, incoming, key = observe(w[46], g)
        assert first == incoming
        assert observe(opposite, g)[2] == key
        # Check that the receipt-only bound gives exactly the planned mask.
        assert list(forecasts(bound, first, g)) == list(forecasts(empty, incoming, g))
        later = [i for i, v in enumerate(second, 87) if v == 27]
        for j, k, p in forecasts(bound, first, g):
            eligible.add((a, label))
            if p > 86 + len(incoming):
                assert len(key) < j and p not in dates
                totals["missing"] += 1
                if j == 37:
                    late[k, p, None] += 1
                continue
            e = tighten(incoming, p)
            assert j <= len(key)
            d = key[j - 1]
            # Same directed ordinal. The first payer in the ordinary copy
            # is last in its group in the control. Keep the original mask.
            k2 = later[j - 1]
            assert k2 == dates[k] and k2 <= d
            shifts[k2 - k] += 1
            comparisons[d - k, d - k2] += 1
            assert p <= d <= p + e <= p + 2
            assert dates[p] == d
            hits[e > 0] += 1
            all_gaps[d - p] += 1
            exact[e, d - p] += 1
            if j == 37:
                late[k, p, d] += 1
            if e == 0 and p < 86 + len(incoming):
                totals["priority"] += 1
            if d > p and not control:
                control = [a, label, j, k, p, d, incoming[p - 87 : p - 84]]
    print(totals, len(eligible), len(seen), all_gaps, exact, late, control)
    print("Destinations", destinations)
    assert destinations == {31: 2712, 27: 2665, 71: 2632}
    assert changed == 192
    assert shifts == {0: 166, 1: 127, 2: 90}
    assert comparisons == {
        (2, 2): 117,
        (2, 0): 90,
        (1, 0): 88,
        (1, 1): 49,
        (2, 1): 34,
        (3, 2): 5,
    }
    print(
        "Same dispatch, receipt waits before and after priority reversal",
        dict(comparisons),
    )
    assert not reverse and hits == {False: 250, True: 133}
    print("Reversed", changed, "different incoming tapes. Exact dispatches", dict(hits))
    assert len(eligible) == 75 and len(seen) == 192
    assert totals == dict(runs=192, missing=15, priority=215)
    assert all_gaps == {0: 282, 1: 101}
    assert exact == {(0, 0): 250, (1, 1): 101, (1, 0): 31, (2, 0): 1}
    assert late == {
        (188, 190, 190): 22,
        (188, 189, 189): 15,
        (188, 190, None): 8,
        (187, 189, 189): 4,
        (187, 190, None): 1,
    }
    assert control == ["A", "0-31-27", 24, 149, 150, 151, [31, 71, 27]]


def check():
    source = R["T"]["read"](HERE.parents[1] / "source.json.gz")
    for row in source.values():
        assert row["roster"]["46"] == [[71, 31, 27], [27, 31, 71]]
    return tally(R["runs"](True))


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    check()
