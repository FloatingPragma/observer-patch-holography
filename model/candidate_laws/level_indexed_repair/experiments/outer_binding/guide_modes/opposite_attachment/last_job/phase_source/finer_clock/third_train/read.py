"""Infer third-clock brackets from local signed tickets and independently dated funds."""

from bisect import bisect_left
from collections import Counter, defaultdict, deque
from fractions import Fraction
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
FINE = run_path(str(HERE.parent / "read.py"))
OLD = FINE["OLD"]
P, Q, R = 195, 240, 293


def midpoint_chronology(books, pairs, incoming, events):
    """Verify a timing of every endpoint with the three returns at bin midpoints."""
    after = defaultdict(list)
    degree = {(u, i): 0 for u, tape in books.items() for i in range(len(tape))}

    def precedes(a, b):
        after[a].append(b)
        degree[b] += 1

    for u, tape in books.items():
        for i in range(1, len(tape)):
            precedes((u, i - 1), (u, i))
    for send, receipt in pairs.items():
        precedes(send, receipt)
    # Give X_j date j and each science/reference receipt date j+1/2.
    # If this chain and all signed local orders admit a linear extension,
    # all other endpoints can be placed in the intervening open intervals.
    anchors = [(2 * j, (Q, x)) for j, x in enumerate(incoming)]
    anchors.extend((2 * j + 1, (P, i)) for _, i, j in events)
    anchors.sort()
    for (time, a), (later, b) in zip(anchors, anchors[1:]):
        assert time < later
        precedes(a, b)
    ready = deque(node for node, count in degree.items() if count == 0)
    visited = 0
    while ready:
        node = ready.popleft()
        visited += 1
        for nxt in after[node]:
            degree[nxt] -= 1
            if degree[nxt] == 0:
                ready.append(nxt)
    assert visited == len(degree)


def read_arm(trial, chart, former):
    books = OLD["decode"](trial["receipts"])
    funds = {int(u): rows for u, rows in trial["funding"].items()}
    pairs = FINE["CLOCK"]["tickets"](books, chart)
    erased = defaultdict(set)
    spent = 0

    def remove(u, event):
        v, received = pairs[u, event]
        assert event not in erased[u] and received not in erased[v]
        erased[u].add(event)
        erased[v].add(received)
        return v, received

    incoming = []
    doors = []
    for pos, word in enumerate(books[R]):
        if word < 3:
            spent += 1
            doors.append(word)
            v, receipt = remove(R, pos)
            if v == Q:
                incoming.append(receipt)
    assert funds[R] == ([[0, 7379]] if spent else [])
    assert spent in (0, 7379) and len(incoming) == (2460 if spent else 0)
    assert all(b == (a + 1) % 3 for a, b in zip(doors, doors[1:]))
    assert all(x < y for x, y in zip(incoming, incoming[1:]))
    relays = {}
    for pos, size in funds[Q]:
        if size != 2:
            continue
        x = pos - 1
        assert x not in relays and books[Q][x] == 3 + chart[Q][1].index(R)
        assert set(books[Q][pos : pos + 3]) == {0, 1, 2}
        for send in range(pos, pos + 3):
            v, arrival = remove(Q, send)
            if v == P:
                relays[x] = (send, arrival)
    assert sorted(relays) == incoming
    assert sum(map(len, erased.values())) == 2 * (spent + 3 * len(incoming))

    stripped = {
        str(u): bytes(w for i, w in enumerate(book) if i not in erased[u]).hex()
        for u, book in books.items()
    }
    assert {u: rows for u, rows in stripped.items() if rows} == former["receipts"]
    for u in (P, Q):
        removed = sorted(erased[u])
        projected = [
            [pos - bisect_left(removed, pos), size]
            for pos, size in funds[u] if size != 2
        ]
        assert projected == former["funding"][str(u)]
    if not incoming:
        assert trial["receipts"] == former["receipts"]
        return None

    at_p = [relays[x][1] for x in incoming]
    assert all(a < b for a, b in zip(at_p, at_p[1:]))

    def bracket(event, upper_send):
        """Return the index of X_j with X_j < event@195 < X_(j+1)."""
        j = bisect_left(at_p, event) - 1
        assert 0 <= j < len(incoming) - 1
        lower_send, lower_receipt = relays[incoming[j]]
        assert incoming[j] < lower_send and lower_receipt < event <= upper_send
        assert pairs[Q, lower_send] == (P, lower_receipt)
        dest, upper_receipt = pairs[P, upper_send]
        assert dest == Q and lower_send < upper_receipt < incoming[j + 1]
        return j

    ordinary_marks, events = [], []
    for pos, size in funds[P]:
        assert size in (3, 6) and set(books[P][pos : pos + 3]) == {0, 1, 2}
        send, = [i for i in range(pos, pos + 3) if pairs[P, i][0] == Q]
        if size == 3:
            ordinary_marks.append(send)
        else:
            entry = books[P][pos - 1]
            assert 3 <= entry < 6 and pos - 1 not in erased[P]
            payer = chart[P][1][entry - 3]
            events.append((payer, pos - 1, bracket(pos - 1, send)))
    assert [payer for payer, _, _ in events] == [Q, 242, 152]
    midpoint_chronology(books, pairs, incoming, events)
    start, end = [
        bisect_left(ordinary_marks, events[k][1]) - 1 for k in (0, -1)
    ]
    assert (start, end) == (36, 60)
    bins = [bracket(send, send) for send in ordinary_marks[start : end + 2]]
    gaps = [right - left for left, right in zip(bins, bins[1:])]
    assert len(gaps) == 25
    origin = events[0][2]
    return {
        "control_gaps": gaps[9:11],  # marks ending at permissions 20 and 22
        "mark_gaps": dict(sorted(Counter(gaps).items())),
        "return_bins": tuple(j - origin for _, _, j in events[1:]),
        "motor_receipts": len(incoming),
        "first_last": (bins[0], bins[-1]),
    }


def measure():
    stored = OLD["readfile"](HERE / "books.json.gz")
    finer = OLD["readfile"](HERE.parent / "books.json.gz")
    source = OLD["readfile"](HERE.parents[1] / "tickets.json.gz")
    chart = {int(u): c for u, c in stored["chart"].items()}
    assert all(chart[int(u)] == c for u, c in source["chart"].items() if int(u) in chart)
    report = {}
    for dose in (356, 358):
        key = str(dose)
        original = source["cases"][key]["benches"]["short"]["combined"]
        assert FINE["dates"](finer[key], original, chart)[152] == (24, 12)
        trials = stored["runs"][key]
        assert set(trials) == {"dark", "steady", "pause"}
        assert read_arm(trials["dark"], chart, finer[key]) is None
        steady = read_arm(trials["steady"], chart, finer[key])
        pause = read_arm(trials["pause"], chart, finer[key])
        assert set(steady["mark_gaps"]) == {31, 32}
        assert pause["control_gaps"][0] in (15, 16) and pause["control_gaps"][1] == 47
        assert sum(pause["mark_gaps"].get(k, 0) for k in (31, 32)) == 23
        s, r = steady["return_bins"]
        assert s in ((673, 674) if dose == 356 else (579, 580)) and r in (767, 768)
        assert pause["return_bins"] == (s, r)
        report[dose] = {"steady": steady, "pause": pause}
    return report


def variation(report):
    """The arrival bins themselves bound the two physical ratios if X varies by B."""
    slow, fast = (report[d]["steady"]["return_bins"] for d in (356, 358))
    compare = run_path(str(HERE.parent / "drift.py"))["compare"]
    s, r = slow
    f, h = fast
    threshold_squared = Fraction((s - 1) * (h - f - 1), (r + 1 - s) * (f + 1))
    assert threshold_squared == Fraction(125851, 55195)
    assert compare(slow, fast, 1) == Fraction(23, 192)
    assert compare(slow, fast, Fraction(3, 2)) == Fraction(6649, 3452827)
    # Midpoints of the three observed bins are admissible. Stretch only the
    # portion after science in the first release and before it in the second.
    reversed_ratios = Fraction(s, s + 2 * (r - s)), Fraction(2 * f, 2 * f + h - f)
    assert reversed_ratios == (Fraction(337, 431), Fraction(290, 337))
    assert reversed_ratios[0] < reversed_ratios[1]
    return threshold_squared, reversed_ratios


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    observations = measure()
    for dose, comparisons in observations.items():
        for mode, result in comparisons.items():
            print(dose, mode, result)
    print("Squared variation threshold and independent twofold-drift control:", variation(observations))
