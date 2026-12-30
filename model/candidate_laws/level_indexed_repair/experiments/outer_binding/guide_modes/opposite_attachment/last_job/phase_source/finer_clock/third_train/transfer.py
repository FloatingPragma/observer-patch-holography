"""Test clock-scale transfer on five matching contacts of two separately prepared guides."""

import gzip
import json
import sys
from collections import deque
from fractions import Fraction
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
LAW = next(p for p in HERE.parents if (p / "engine.py").exists())
GRAVITY = Path(
    "experiments/source_cone_geometry/free_release/ow26_closure/enclosed_current/"
    "free_path/source_bearing/nested_echo/ordinary_passage"
)
SEGMENT = (31, 14, 29, 16, 33, 54)
BONDS = set(zip(SEGMENT, SEGMENT[1:])) | {(54, 75), (75, 48)}
HOMES = {5, 14, 16, 29, 31, 33, 48, 50, 54, 73, 75}
PARTICLE = run_path(str(HERE / "read.py"))


def read(path):
    return json.loads(gzip.decompress(path.read_bytes()))


def order(books, transfers):
    return [
        ((u, i - 1), (u, i)) for u, tape in books.items() for i in range(1, len(tape))
    ] + list(transfers.items())


def compatible(books, transfers, lower_bounds):
    """Integers here are units of a chosen small positive resolution."""
    dates = {(u, i): 0 for u, tape in books.items() for i in range(len(tape))}
    constraints = [(a, b, 1) for a, b in order(books, transfers)] + lower_bounds
    for _ in range(len(dates)):
        changed = False
        for a, b, cost in constraints:
            lower = dates[a] + cost
            if dates[b] < lower:
                dates[b] = lower
                changed = True
        if not changed:
            assert all(dates[b] - dates[a] >= k for a, b, k in constraints)
            return dates
    return None  # a positive-weight directed cycle


def check_particle(books, pairs, start, end, boundaries, returns):
    """A common tiny crossing fits alongside uniform X and the three midpoint dates."""
    incoming = sorted(receipt for send, receipt in pairs.items() if send[0] == 293 and receipt[0] == 240)
    lower, upper = boundaries
    sites = [(j * 100, x) for j, x in enumerate(incoming)]
    assert lower < 1400 < upper
    # The segment takes exactly 1/100 of an X period in both particle trials.
    sites += [(140025, start), (140026, end)]
    for arrival in returns:
        left, right = bracket(books, pairs, arrival, incoming)
        assert right == left + 1
        sites.append((100 * left + 50, arrival))
    graph = {(u, i): [] for u, tape in books.items() for i in range(len(tape))}
    deg = dict.fromkeys(graph, 0)
    edges = order(books, pairs)
    sites.sort()
    for (a, first), (b, second) in zip(sites, sites[1:]):
        assert a < b
        edges.append((first, second))
    for a, b in edges:
        graph[a].append(b)
        deg[b] += 1
    ready = deque(node for node in deg if not deg[node])
    count = 0
    while ready:
        node = ready.popleft()
        count += 1
        for other in graph[node]:
            deg[other] -= 1
            if not deg[other]:
                ready.append(other)
    assert count == len(deg)


def causal_cones(books, pairs, event):
    forward, backward = {}, {}
    for a, b in order(books, pairs):
        forward.setdefault(a, []).append(b)
        backward.setdefault(b, []).append(a)

    def reachable(edges):
        seen, pending = set(), [event]
        while pending:
            a = pending.pop()
            if a not in seen:
                seen.add(a)
                pending.extend(edges.get(a, ()))
        return seen - {event}

    return reachable(backward), reachable(forward)


def limits(cones, marks):
    past, future = cones
    return (
        max((i for i, x in enumerate(marks) if x in past), default=None),
        min((i for i, x in enumerate(marks) if x in future), default=None),
    )


def bracket(books, pairs, event, marks):
    return limits(causal_cones(books, pairs, event), marks)


def ordinary_dates(books, pairs, chain, gravity):
    """Find every single observer with two strict brackets and an intervening mark."""
    for (_, received), (sent, _) in zip(chain, chain[1:]):
        home, i = received
        assert sent == (home, i + 1)
        tags = {14: (5, 0), 29: (3, 1), 16: (4, 1), 33: (3, 2)}
        assert tuple(books[home][i:i + 2]) == tags[home]
    start, end = chain[0][0], chain[-1][1]
    opening = causal_cones(books, pairs, start)
    closing = causal_cones(books, pairs, end)
    for credit_only in (True, False):
        separating = {}
        for home, tape in books.items():
            marks = [(home, i) for i, w in enumerate(tape) if not credit_only or w >= 3]
            a, b = limits(opening, marks)
            c, d = limits(closing, marks)
            if None not in (a, b, c, d) and b <= c:
                separating[home] = (a + 1, b + 1, c + 1, d + 1)
            if gravity and not credit_only and home == 14:
                assert (a, b) == (4, 5) and tape[a:b + 1] == bytes((2, 5))
            if gravity and not credit_only and home == 33:
                assert (c, d) == (1, 2) and tape[c:d + 1] == bytes((2, 5))
        if gravity:
            assert separating == {16: (1, 2, 2, 3) if credit_only else (2, 3, 4, 5)}
        else:
            assert not separating


def run(law):
    gravity = law / GRAVITY
    cold = run_path(str(gravity / "clock_sweep/read.py"))
    passage = cold["PASSAGE"]
    records = cold["records"](gravity / "clock_sweep/books.json.gz")
    assert len(records) == 63
    covered, bonds = set(), set()
    pooled, strict_failures = set(), []
    for arm, trial in records.items():
        books = PARTICLE["OLD"]["decode"](trial["books"])
        paths, choices, sent, received = passage["decode"](trial, cold["STOCK"], cold["ROSTER"])
        pairs = {
            (u, send - 1): (v, received[edge][0] - 1)
            for edge, (send, _) in sent.items() for u, v, _ in [edge]
        }
        covered.update(books)
        bonds.update((u, v) for (u, _), (v, _) in pairs.items())
        marks = {u: [(u, i) for i, w in enumerate(books.get(u, ())) if w >= 3] for u in (18, 35)}
        quantum = 100 * (sum(map(len, books.values())) + 1)
        twice = []
        for row in marks.values():
            for a, b in zip(row, row[1:]):
                twice += [(a, b, quantum), (b, a, -2 * quantum)]
        if compatible(books, pairs, twice) is None:
            strict_failures.append(arm)
        fixed = []
        if arm == "14/2":
            assert not choices
            path = passage["route"](14, paths[14])
            j, = [i for i in range(len(path)) if tuple(path[i:i + len(SEGMENT)]) == SEGMENT]
            first, last = paths[14][j], paths[14][j + len(SEGMENT) - 2]
            start = first[0], sent[first][0] - 1
            end = last[1], received[last][0] - 1
            chain = [
                ((e[0], sent[e][0] - 1), (e[1], received[e][0] - 1))
                for e in paths[14][j:j + len(SEGMENT) - 1]
            ]
            ordinary_dates(books, pairs, chain, gravity=True)
            for point in (start, end):
                assert bracket(books, pairs, point, marks[18]) == (2, 3)
                assert bracket(books, pairs, point, marks[35]) == (0, 1)
            fixed = [(start, end, quantum // 100), (end, start, -quantum // 100)]
        for scale in (1, 100):
            step = scale * quantum
            limits = list(fixed)
            for row in marks.values():
                for a, b in zip(row, row[1:]):
                    limits += [(a, b, step), (b, a, -3 * step)]
            if arm == "14/2":
                a, b = marks[35][:2]
                limits.extend([(a, b, 2 * step), (b, a, -2 * step)])
            assert compatible(books, pairs, limits) is not None, (arm, scale)
        pooled.update(cold["RATES"]["cycles"](*cold["observation"](trial)))
    # These aggregate constraints are homogeneous in the two gravity units.
    assert cold["RATES"]["ratio_bounds"](pooled, Fraction(3, 2)) is None
    assert cold["RATES"]["ratio_bounds"](pooled, Fraction(2)) == (1, 1)
    assert strict_failures

    micro = read(HERE / "books.json.gz")
    roster = {int(u): v for u, v in micro["chart"].items()}
    reference = json.loads((HERE.parents[2] / "reference/common.json").read_text())["path"]
    assert any(tuple(reference[i:i + len(SEGMENT)]) == SEGMENT for i in range(len(reference)))
    for dose, trial in micro["runs"].items():
        books = PARTICLE["OLD"]["decode"](trial["steady"]["receipts"])
        pairs = PARTICLE["FINE"]["CLOCK"]["tickets"](books, roster)
        assert set(books) & covered == HOMES
        assert {(u, v) for (u, _), (v, _) in pairs.items()} & bonds == BONDS
        assert all(roster[u] == cold["ROSTER"][u][:2] for u in HOMES)
        chain = []
        for u, v in zip(SEGMENT, SEGMENT[1:]):
            contact, = [(a, b) for a, b in pairs.items() if (a[0], b[0]) == (u, v)]
            chain.append(contact)
        ordinary_dates(books, pairs, chain, gravity=False)
        start, end = chain[0][0], chain[-1][1]
        x = sorted(b for a, b in pairs.items() if (a[0], b[0]) == (293, 240))
        bounds = bracket(books, pairs, start, x)
        assert bounds == bracket(books, pairs, end, x) == (1143, 1912)
        returns = [(195, pos - 1) for pos, units in trial["steady"]["funding"]["195"] if units == 6]
        assert len(returns) == 3
        check_particle(books, pairs, start, end, bounds, returns)
    print("Eleven shared station charts, seven shared bonds and the five-contact reference segment verified.")
    print("Only 16 separates the gravity endpoints between its own receipts; neither particle book has such a home.")
    print("Gravity cuts excluding 1:1 minimum units at spread 2 on strict books:", sorted(strict_failures))
    print("Both 2 and 200 X periods per first 35 interval fit all records with the segment fixed at 1/100 X period.")


if __name__ == "__main__":
    if not __debug__ or len(sys.argv) > 2:
        raise SystemExit("Enable assertions. Optionally pass a reference-law directory containing the gravity archive.")
    run(Path(sys.argv[1]) if len(sys.argv) == 2 else LAW)
