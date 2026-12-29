"""Recover local appointments through the other five sides of an observer ring."""

from collections import Counter, defaultdict
from math import inf
from pathlib import Path
from runpy import run_path


HERE = Path(__file__).resolve().parent
local = run_path(str(HERE / "cadence.py"))
RING = local["RING"]


def redact(books, hidden):
    lengths = {u: len(b.intakes) for u, b in books.items()}
    matches = []
    for u, book in books.items():
        for v in book.near:
            if v not in books or {u, v} == hidden:
                continue
            for i, j in zip(book.paid[v], books[v].received[u], strict=True):
                if i is not None:
                    matches.append(((u, i), (v, j)))
    return lengths, matches


def bounds(lengths, matches):
    """Contract exact differences, then close the lower bounds between components."""
    adj = defaultdict(list)
    for a, b in matches:
        adj[a].append((b, 1))
        adj[b].append((a, -1))
    date = {}
    floors = {}
    for u, n in lengths.items():
        for i in range(n):
            start = u, i
            if start in date:
                continue
            floors[start] = {start: 0}
            date[start] = (start, 0)
            queue = [start]
            for a in queue:
                for b, step in adj[a]:
                    stamp = start, date[a][1] + step
                    if b not in date:
                        date[b] = stamp
                        queue.append(b)
                    assert date[b] == stamp
    assert len(date) == sum(lengths.values())
    for (u, i), (end, h) in date.items():
        if i:
            start, g = date[u, i - 1]
            row = floors[start]
            row[end] = max(row.get(end, -inf), 2 + g - h)
    for mid, suffix in floors.items():
        for row in floors.values():
            if mid in row:
                for end, weight in suffix.items():
                    row[end] = max(row.get(end, -inf), row[mid] + weight)
    assert all(row[k] == 0 for k, row in floors.items())
    return date, floors


def possible(solution, start, v, size):
    date, floors = solution
    a, g = date[start]
    result = []
    for j in range(size):
        b, h = date[v, j]
        shift = g + 1 - h
        if floors[a].get(b, -inf) <= shift <= -floors[b].get(a, -inf):
            result.append(j)
    return result


def causal_future(lengths, matches, v):
    """The last two intakes can both receive a query if neither precedes it."""
    adj = defaultdict(list)
    for a, b in matches:
        adj[a].append(b)
    queue = [(v, lengths[v] - 2)]
    future = set(queue)
    for station, i in queue:
        for target in adj[station, i] + [(station, i + 1)]:
            if target not in future and target[1] < lengths[target[0]]:
                future.add(target)
                queue.append(target)
    return future


def audit(books):
    counts, ties = Counter(), []
    for x, y in zip(RING, RING[1:] + RING[:1], strict=True):
        lengths, matches = redact(books, {x, y})
        solution = bounds(lengths, matches)
        for u, v in ((x, y), (y, x)):
            future = causal_future(lengths, matches, v)
            anchor = None
            for n, i in enumerate(books[u].paid[v]):
                if i is None:
                    continue
                choices = possible(solution, (u, i), v, lengths[v])
                actual = books[v].received[u][n]
                assert actual in choices
                if anchor is None:
                    anchor = actual - i
                    counts["anchors"] += 1
                    continue
                counts["two_by_order"] += (u, i) not in future
                wrong = actual != anchor + i
                counts["tested"] += 1
                if len(choices) == 1:
                    counts["single"] += 1
                    counts["recovered"] += wrong
                else:
                    counts["unresolved_miss"] += wrong
                    ties.append((u, v, n + 1, i + 1, [j + 1 for j in choices]))
    return counts, ties


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    for repeat in (False, True):
        for seed, books in local["fresh"](repeat):
            print(seed, local["audit"](books), *audit(books))
