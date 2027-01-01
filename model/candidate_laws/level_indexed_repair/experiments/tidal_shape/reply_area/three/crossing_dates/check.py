"""Predict Y's comparison table and a dated block without disclosing X's book."""

from collections import defaultdict
from contextlib import redirect_stdout
from io import StringIO
import json
from pathlib import Path
from runpy import run_path

P = run_path(str(Path(__file__).resolve().parents[1] / "phases.py"))
R = P["R"]
X, A, Y = 0, 1, 3


def rotate(w, i):
    return w[i:] + w[:i]


def simulated(d, state):
    """Closed tours at A. All crossings ordered by X's actual issues."""
    start = state
    tour, y, marks, anchors = [], [], [], []
    a = x = 0
    last = None
    for _ in range(865):
        tour.append(state)
        hand = list(state)
        prev, u = 12, A
        while u >= 0:
            hand[u] = (hand[u] + 1) % 3
            v = d[u][hand[u]]
            if u == A:
                a += 1
                if prev == X:
                    marks.append(a)
                    anchors.append(len(y))
            elif u == X:
                x += 1
                if v == Y:
                    assert last is None or (x - last) == 3
                    last = x
            elif u == Y:
                y.append(3 * prev + hand[u])
            prev, u = u, v
        state = tuple(hand)
    assert state == start and (a, x, len(y), len(marks)) == (1026, 483, 216, 161)
    gaps = bytes(b - u for u, b in zip(marks, marks[1:] + [marks[0] + a], strict=True))
    assert set(gaps) == {3, 6, 9}
    # First X to Y after X to A. Some other Y entries can intervene.
    at = []
    for k in anchors:
        j = next(i for i in range(k, k + len(y)) if y[i % len(y)] // 3 == X)
        at.append(j % len(y))
    return tour, gaps, bytes(y), at


def cyclic(y):
    return min(rotate(y, i) for i in range(len(y)))


def build(d):
    todo = P["ORBITS"]["openings"](d)
    tables = {}
    lookup, joint = {}, {}
    lose_one, lose_both, groups = (defaultdict(set) for _ in range(3))
    lags = [defaultdict(set) for _ in range(161)]
    for _ in range(126):
        tour, gaps, y, at = simulated(d, next(iter(todo)))
        for s in tour:
            todo.remove(s)
        answer = frozenset(P["table"](tour, Y).items())
        answer = tables.setdefault(answer, answer)
        rhythm = cyclic(y)
        groups[rhythm].add(answer)
        for j, i in enumerate(at):
            w = rotate(gaps, j)
            key = w[-52:]
            target = (answer, rotate(y, i))
            assert lookup.setdefault(key, target) == target
            assert joint.setdefault((w[-48:], rhythm), answer) == answer
            lose_one[w[-51:]].add(answer)
            lose_both[w[-47:], rhythm].add(answer)
            span = 0
            for q, interval in enumerate(w):
                span += interval
                lags[q][rhythm, span].add(answer)
    assert not todo and len(groups) == 4 and all(len(g) == 14 for g in groups.values())
    assert len(set().union(*groups.values())) == 56
    assert len(lookup) == len(joint) == 56 * 161
    examples = []
    for failure in (lose_one, lose_both):
        key = min(k for k, v in failure.items() if len(v) > 1)
        a, b = sorted(sorted(w) for w in failure[key])[:2]
        a, b = dict(a), dict(b)
        cell = min(k for k in a.keys() | b.keys() if a.get(k, 0) != b.get(k, 0))
        gaps, rhythm = (key, None) if isinstance(key, bytes) else key
        examples.append(
            dict(
                gaps=list(gaps),
                rhythm=None if rhythm is None else list(rhythm),
                cell=cell,
                counts=[a.get(cell, 0), b.get(cell, 0)],
            )
        )
    assert all(max(map(len, dd.values())) == 14 for dd in lags)
    return lookup, joint, examples


def own(row, u):
    """Only the named receiver's local entries and contact list."""
    names = row["sites"]
    slots = [names.index(i) for i in row["incoming"][u] if i >= 0]
    tape = bytes.fromhex(row["words"][u])
    return [slots[i - 3] for i in tape if i >= 3], tape


def test(row, lookup, joint):
    marks = [i for i, v in enumerate(own(row, A)[0], 1) if v == X]
    dates = marks[150:203]
    assert len(dates) == 53
    gaps = bytes(b - a for a, b in zip(dates, dates[1:]))
    predicted, future = lookup[gaps]
    # Test the shorter comparison with Y's book, no alignment.
    peers, tape = own(row, Y)
    at = [i for i, t in enumerate(tape) if t >= 3]

    def block(start):
        indices = at[start : start + 216]
        assert len(indices) == 216 and all(tape[i + 1] < 3 for i in indices)
        return bytes(3 * peers[start + j] + tape[i + 1] for j, i in enumerate(indices))

    assert joint[gaps[:48], cyclic(block(150))] == predicted
    # A fixed initial X door and layout supply the ordinal correspondence.
    assert row["first"][X] == 0
    assert [row["sites"].index(v) for v in row["doors"][X]] == (
        [2, A, Y] if row["level"] == 2 else [2, Y, A]
    )
    number = 203 + int(row["level"] == 202)
    hits = [i for i, v in enumerate(peers) if v == X]
    start = hits[number - 1]
    assert block(start) == future and block(hits[number - 2]) != future
    with redirect_stdout(StringIO()):
        _, _, _, tour, _ = R["paths"](row, A, 865)
    assert frozenset(P["table"](tour, Y).items()) == predicted
    return dates[0], dates[-1], gaps, start + 1, future


def main():
    moved = P["M"]["rows"]("moved.json.gz")
    fresh = P["M"]["rows"]("phase.json.gz")
    evidence = {}
    for level in (2, 202):
        rows = [r for r in moved + fresh if r["level"] == level]
        assert len(rows) == 30

        def chart(row):
            return [
                [v if v < 12 else -1 for v in a] for a in R["contacts"](row, A)[0][:12]
            ]

        d = chart(rows[0])
        assert all(chart(row) == d for row in rows)
        lookup, joint, examples = build(d)
        evidence[level] = dict(controls=examples)
        for row in rows:
            first, last, gaps, at, y = test(row, lookup, joint)
            if "phase" not in row and not row["priority"]:
                evidence[level]["release"] = dict(
                    first=first, last=last, gaps=list(gaps), start=at, pairs=list(y)
                )
                print(
                    level,
                    first,
                    last,
                    "".join(str(i // 3) for i in gaps),
                    at,
                    y[:12].hex(),
                )
        print(
            level,
            len(lookup),
            "distinct windows,",
            len(rows),
            "native tables and dated blocks",
        )

    raw = json.dumps(evidence, sort_keys=True, separators=(",", ":")) + "\n"
    assert Path(__file__).with_name("cases.json").read_text() == raw


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    main()
