"""Exact bounds on twelve-receipt periods from the train books. Standard library only."""

from collections import Counter, defaultdict, deque
from fractions import Fraction
import json
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
PATTERN = run_path(str(HERE.parent / "clock_pattern.py"))
A, B, C, U, V = (PATTERN[h] for h in "ABCUV")
MASKS = (19, 22, 25, 28)
P = 12


def comparisons(books, marks):
    """Strict receipt precedences, including both monitor placements."""
    pairs = {(x, i, x, i + 1) for x in books for i in range(1, P + 1)}
    legs = PATTERN["contacts"](books)
    for (x, y), spans in legs.items():
        pairs.update((x, i, y, j) for i, j in spans)
    for pair in marks:
        for k, (x, _, readings) in enumerate(pair):
            for j, i in enumerate(readings, 1):
                if i:
                    pairs.add((pair[1 - k][0], i, x, j))
    return pairs


def witness(edges, periods, strict, patterns=None, extra=None):
    """For fixed integer periods, construct dates by raising lower bounds."""
    graph = defaultdict(dict)
    extra = extra or {}
    assert extra.keys() <= edges and all(m >= 0 for m in extra.values())
    for x, i, y, j in edges:
        k, r = divmod(i - 1, P)
        m, s = divmod(j - 1, P)
        weight = (
            k * periods[x] - m * periods[y] + int(strict) + extra.get((x, i, y, j), 0)
        )
        row = graph[x, r]
        key = (y, s)
        if key not in row or row[key] < weight:
            row[key] = weight
    patterns = patterns or {}
    for x, gaps in patterns.items():
        assert len(gaps) == P and min(gaps) > 0 and sum(gaps) == periods[x]
        for r in range(1, P):
            step = gaps[r - 1]
            left, right = (x, r - 1), (x, r)
            graph[left][right] = max(step, graph[left].get(right, step))
            graph[right][left] = max(-step, graph[right].get(left, -step))
    dates = dict.fromkeys(graph, 0)
    todo = deque(dates)
    pending = set(todo)
    depth = dict.fromkeys(dates, 0)
    while todo:
        a = todo.popleft()
        pending.remove(a)
        for b, w in graph[a].items():
            if dates[b] < dates[a] + w:
                dates[b] = dates[a] + w
                depth[b] = depth[a] + 1
                if depth[b] >= len(dates):
                    raise ValueError("Incompatible period vector")
                if b not in pending:
                    todo.append(b)
                    pending.add(b)

    def date(x, i):
        k, r = divmod(i - 1, P)
        return dates[x, r] + k * periods[x]

    assert all(
        date(x, i) + int(strict) + extra.get((x, i, y, j), 0) <= date(y, j)
        for x, i, y, j in edges
    )
    for x, gaps in patterns.items():
        assert all(date(x, i + 1) - date(x, i) == gap for i, gap in enumerate(gaps, 1))
    return dates


def endpoint(sites, edges, proof, sign):
    """Sum strict inequalities. All phases and all periods except A and B cancel."""
    phases, cycles = Counter(), Counter()
    for w, a, i, b, j in proof["terms"]:
        x, y = sites[a], sites[b]
        assert (x, i, y, j) in edges and type(w) is int and w > 0
        for u, n, c in ((x, i, -w), (y, j, w)):
            k, r = divmod(n - 1, P)
            phases[u, r] += c
            cycles[u] += c * k
    assert not any(phases.values())
    assert {x for x in cycles if cycles[x]} == {A, B}
    assert sign * cycles[B] > 0
    ratio = Fraction(-cycles[A], cycles[B])
    periods = dict(zip(sites, proof["periods"], strict=True))
    assert all(type(n) is int and n > 0 for n in periods.values())
    assert Fraction(periods[B], periods[A]) == ratio
    witness(edges, periods, False)
    return ratio


def joint_bounds(sites, panels, cert):
    """The bound needs the same gaps only at A and B. Offsets can change."""
    for proof, expected in zip(cert, ({A: -5, B: 6}, {A: 11, B: -9}), strict=True):
        phases, offsets, cycles = Counter(), Counter(), Counter()
        for w, q, a, i, b, j in proof:
            x, y = sites[a], sites[b]
            assert (x, i, y, j) in panels[q] and type(w) is int and w > 0
            for u, n, c in ((x, i, -w), (y, j, w)):
                k, r = divmod(n - 1, P)
                label = (0 if u in (A, B) else q, u)
                phases[label, r] += c
                offsets[q, u] += c
                cycles[label] += c * k
        assert not any(phases.values()) and not any(offsets.values())
        assert {h: c for h, c in cycles.items() if c} == {
            (0, x): c for x, c in expected.items()
        }

    # In the witnesses even C keeps its dates. Other sites can vary by trial.
    def label(q, x):
        return (0 if x in (A, B, C) else q, x)

    joint = {
        (label(q, x), i, label(q, y), j)
        for q, pairs in panels.items()
        for x, i, y, j in pairs
    }
    names = {x for x, _, _, _ in joint}
    assert len(names) == 3 + 4 * 82
    # Same dates per named reader across masks. These alternatives each
    # satisfy the order constraints, including all the measured delays in credits.
    uniform = (1000,) * P
    for pattern in (
        (1000, 1000, 1000),
        (500, 500, 2000),
        (500, 2000, 500),
        (2000, 500, 500),
    ):
        for other in {uniform, pattern * 4}:
            witness(
                joint,
                dict.fromkeys(names, P * 1000),
                True,
                {(0, A): pattern * 4, (0, B): other, (0, C): other},
            )
    lower = dict.fromkeys(names, 11)
    lower[0, A], lower[0, B] = 12, 10
    assert lower[0, A] * 5 == lower[0, B] * 6
    witness(joint, lower, False)
    upper = dict.fromkeys(names, 60)
    upper[0, A], upper[0, B] = 54, 66
    upper[19, U], upper[25, U], upper[25, V], upper[28, V] = 63, 66, 62, 57
    assert upper[0, A] * 11 == upper[0, B] * 9
    witness(joint, upper, False)
    return Fraction(5, 6), Fraction(11, 9)


def check():
    cert = json.loads((HERE / "bounds.json").read_text())
    panels, answers = {}, {}
    sites = None
    for (level, rot, desc, j, q), books, marks in PATTERN["LAB"]["records"](True):
        if level != 202 or q not in MASKS:
            continue
        assert (rot, desc, j) == (1, True, 4)
        if sites is None:
            sites = sorted(books)
        assert sites == sorted(books)
        assert len(sites) == 85 and q not in answers
        assert all(sum(op >= 3 for op in book) >= P + 1 for book in books.values())
        edges = comparisons(books, marks)
        bounds = tuple(
            endpoint(sites, edges, proof, sign)
            for proof, sign in zip(cert[str(q)], (1, -1), strict=True)
        )
        assert bounds[0] < 1 < bounds[1]
        answers[q] = bounds
        if q in (22, 28):
            legs = PATTERN["contacts"](books)
            a, b = ((1, 1), (12, 11)) if q == 22 else ((12, 12), (2, 1))
            assert a in legs[V, U] and b in legs[U, V]

        panels[q] = edges

    assert set(answers) == set(MASKS)
    answers["joint"] = joint_bounds(sites, panels, cert["joint"])
    return answers


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    for mask, (lower, upper) in check().items():
        print(mask, lower, "< P_B/P_A <", upper)
    print("Identical A, B and C dates across the four trials at equal periods")
