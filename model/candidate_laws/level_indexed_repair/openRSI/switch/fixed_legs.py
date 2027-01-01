"""Keep every flight fixed and vary just one payment's issue and receipt dates."""

from collections import deque
from gzip import decompress
from itertools import product
import json
from pathlib import Path
from runpy import run_path

R = run_path(str(Path(__file__).resolve().with_name("ratios.py")))
STRICT = (1, 8, 1)  # ordinary flight, 12--27 flight, minimum local step


def payments(data):
    words, prior, _, _ = data
    owner = {}
    for event, parents in prior.items():
        u, i = event
        incoming, peer = words[u][i]
        if incoming:
            (issue,) = [e for e in parents if e[0] == peer]
            assert words[peer][issue[1]] == (0, u)
            owner[event] = issue
        else:
            owner[event] = event
    # A vertex is one payment, including an issue to the collector.
    # Keep both original entries for each local inequality.
    arcs = {e: [] for e in prior if owner[e] == e}
    for u, word in words.items():
        for i in range(1, len(word)):
            a, b = (u, i - 1), (u, i)
            arcs[owner[a]].append((a, b))
    graph = {x: {owner[b] for _, b in pairs} for x, pairs in arcs.items()}
    return owner, arcs, graph


def visit_order(graph):
    """Reverse finishing order speeds up relaxation, including on cyclic graphs."""
    seen = set()
    order = []
    for first in graph:
        stack = [(first, False)]
        while stack:
            key, done = stack.pop()
            if done:
                order.append(key)
            elif key not in seen:
                seen.add(key)
                stack.append((key, True))
                stack.extend((v, False) for v in graph[key] if v not in seen)
    return order[::-1]


def verify(data, dates, rule):
    ordinary, special, step = rule
    words, prior, _, _ = data
    assert dates.keys() == prior.keys()
    for (u, i), parents in prior.items():
        for v, j in parents:
            gap = dates[u, i] - dates[v, j]
            if u == v:
                assert i == j + 1 and gap >= step
            else:
                assert words[u][i] == (1, v) and words[v][j] == (0, u)
                assert gap == (special if {u, v} == {12, 27} else ordinary)


def construct(data, owner, arcs, order, rule):
    ordinary, special, step = rule
    lag = {
        e: 0 if e == q else special if {e[0], q[0]} == {12, 27} else ordinary
        for e, q in owner.items()
    }
    dates = dict.fromkeys(arcs, 0)
    todo = deque(order)
    pending = set(order)
    visits = 0
    while todo:
        x = todo.popleft()
        pending.remove(x)
        visits += 1
        assert visits < 1_000_000
        for a, b in arcs[x]:
            y = owner[b]
            low = dates[x] + lag[a] - lag[b] + step
            if dates[y] < low:
                dates[y] = low
                if y not in pending:
                    todo.append(y)
                    pending.add(y)
    result = {e: dates[x] + lag[e] for e, x in owner.items()}
    verify(data, result, rule)
    return result


def circuit(data, owner, dates):
    """Original A, reversed priority. Compare the two sides of the flight identity."""
    words, _, _, receipt = data
    launches = ((12, 148), (12, 149), (14, 147), (14, 148), (46, 145), (46, 146))
    arrivals = ((27, 176), (5, 223), (5, 224), (31, 170), (31, 171), (27, 174))
    assert tuple(owner[receipt[a]] for a in arrivals) == launches
    assert words[27][receipt[27, 175][1]] == (1, 44)
    gaps = []
    for v, i in launches[::2]:
        gaps.append(dates[v, i + 1] - dates[v, i])
    for v, i in ((5, 223), (31, 170), (27, 174), (27, 175)):
        gaps.append(dates[receipt[v, i + 1]] - dates[receipt[v, i]])
    assert gaps == [1] * 7


def passive(data, dates, start, saved):
    """In proposed date order, propagate only credits earned after the cut."""
    words, prior, _, _ = data
    order = sorted(prior, key=dates.get)
    total = 0
    for sender in (5, 12, 46):
        carried = {}
        for event in order:
            u, i = event
            current = max((carried[p] for p in prior[event]), default=0)
            carried[event] = current + int(u == sender and words[u][i][0])
        for receiver in (12, 46) if sender == 5 else (5,):
            marks = saved[str(receiver if sender == 5 else sender)][str(receiver)]
            base = start[str(sender)][0]
            assert [max(0, m - base) for m in marks] == [
                carried[receiver, i]
                for i, (inc, _) in enumerate(words[receiver])
                if inc
            ]
            total += len(marks)
    return total


def prepare(data, owner, graph, dates, observer, credits, launch):
    """Create room to move just the payment ending at X."""
    words, _, _, receipt = data
    x, y, z, t = [receipt[observer, k] for k in credits]
    assert owner[x] == launch
    sender, index = launch
    if observer == 5:
        assert receipt[0, 218] == (sender, index - 2)
        assert words[sender][index - 2 : index] == ((1, 5), (0, 3))
        for a, b in ((x, y), (z, t)):
            assert words[5][a[1] : b[1] + 1] == ((1, 0), (0, 12), (1, 12))
        assert words[5][y[1] - 7 : y[1] + 1] == words[5][t[1] - 7 : t[1] + 1]
        assert words[5][y[1] - 8] == (0, 0) and words[5][t[1] - 8] == (1, 0)
    else:
        assert observer == 46 and y == z
        assert receipt[27, 205] == (sender, index - 1)
        assert words[sender][index - 1] == (1, 12)
        assert words[46][x[1] + 1] == (0, 27)

    # A forward closure can be postponed by any nonnegative amount.
    # X alone can undo its postponement if no other payment reaches it back.
    future = {e: R["reached"](graph, owner[e]) for e in (x, y, t)}
    assert all(owner[x] not in graph[v] for v in future[x])
    assert owner[x] not in future[y] and owner[z] not in future[t]
    first = dates[y] - dates[x]
    second = dates[t] - dates[z]
    assert 0 < first <= 200 and 0 < second <= 400
    for start, amount in ((x, 600), (y, 200 - first), (t, 400 - second)):
        for event, issue in owner.items():
            if issue in future[start]:
                dates[event] += amount
    return (x, y, z, t), (first, second)


def independent(data, owner, graph, dates, reverse, start, saved):
    base = dates.copy()
    five, a = prepare(data, owner, graph, base, 5, (243, 244, 252, 253), (0, 146))
    other, b = prepare(data, owner, graph, base, 46, (187, 188, 188, 190), (27, 208))
    assert a == ((23, 28) if reverse else (25, 28)) and b == (174, 32)
    assert owner[other[0]] in R["reached"](graph, owner[five[-1]])
    assert owner[five[-1]] not in R["reached"](graph, owner[other[0]])
    for offsets in product((0, 600), repeat=2):
        schedule = base.copy()
        for span, shift in zip((five, other), offsets, strict=True):
            x = span[0]
            schedule[x] -= shift
            schedule[owner[x]] -= shift
        verify(data, schedule, STRICT)
        assert passive(data, schedule, start, saved) == 427
        for span, shift in zip((five, other), offsets, strict=True):
            x, y, z, t = span
            sender, index = owner[x]
            assert schedule[y] - schedule[x] == 200 + shift
            assert schedule[t] - schedule[z] == 400
            assert schedule[x[0], x[1] + 1] - schedule[x] == 1 + shift
            assert schedule[owner[x]] - schedule[sender, index - 1] == 601 - shift


def main():
    entries = marks = 0
    cases = list(R["H"]["panels"]())
    assert len(cases) == 8
    bank = json.loads(decompress((R["LOOPS"] / "transfer/marks.json.gz").read_bytes()))
    for i, panel in enumerate(cases):
        data = R["read"](panel)
        owner, arcs, graph = payments(data)
        order = visit_order(graph)
        dates = construct(data, owner, arcs, order, STRICT)
        entries += len(dates)
        start = panel[1]["start"]
        arm = R["H"]["P"]["L"]["S"]["AB"[i % 2]]
        saved = bank[arm][str((i // 2) % 2)][str(i // 4)]
        marks += passive(data, dates, start, saved)
        for weak in ((1, 1, 0), (0, 1, 0)):
            construct(data, owner, arcs, order, weak)
        if i < 4:
            construct(data, owner, arcs, order, (1, 1, 1))
        if i == 4:
            circuit(data, owner, dates)
        if i in (2, 6):
            independent(data, owner, graph, dates, i == 6, start, saved)
            print("Moved A", i, "at 5 and 46, ratios 1/2 and 2 on fixed flights")
    assert entries == 78080 and marks == 3366
    print(entries, "entries,", marks, "passive marks, both limiting directions")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    main()
