"""Two relative signs per triple. No access to openings or hidden directions."""
import json

from ..readings import HERE, decode

MASK = {
    20: (0, 4, 10, 14, 18),
    80: (1, 2, 11, 15, 24, 26, 31, 35, 37, 41, 42, 44, 50, 52, 56, 62, 68, 75, 77, 78),
}


def contacts(n):
    rows = json.loads((HERE / "books.json").read_bytes())["runs"]
    book, = (r for r in rows if r["n"] == n and r["seed"] == 321)
    return decode(book["seals"])


def odd(signs):
    """Report the slot of the different sign, or 3 for unanimity."""
    if len(signs) != 3 or any(x not in (-1, 1) for x in signs):
        raise ValueError("Expected three first signs")
    total = sum(signs)
    return 3 if abs(total) == 3 else signs.index(-total)


def choose(pair):
    return pair[0] if pair[0] != 3 else pair[1]


def recover(graph, shown):
    """Restore both symbols everywhere, up to an unobservable common sign."""
    # A vertex is a home and a direction (0 sent, 1 received).
    if any(len(x) != 2 or any(v not in range(4) for v in x) for x in shown.values()):
        raise ValueError("Invalid symbol")
    if not shown:
        raise ValueError("Missing all reports")
    start = min(shown), 0
    orientation = {start: 1}
    signs = {}
    todo = [start]
    for i, d in todo:
        for k, j in enumerate(graph[i]):
            left = (i, d, k)
            right = (j, 1-d, graph[j].index(i))
            x = orientation[i, d] * (-1 if shown[i][d] == k else 1)
            if left in signs and signs[left] != x:
                raise ValueError("Inconsistent loop")
            signs[left] = signs[right] = x
            if j in shown and (j, 1-d) not in orientation:
                orientation[j, 1-d] = x * (-1 if shown[j][1-d] == right[2] else 1)
                todo.append((j, 1-d))
    if len(orientation) != 2*len(shown) or len(signs) != 6*len(graph):
        raise ValueError("Underdetermined reports")
    return [tuple(odd([signs[i, d, k] for k in range(3)]) for d in (0, 1))
            for i in range(len(graph))]


def reverse(pair, direction, k):
    """Change one relative symbol by reversing one constituent sign."""
    row = list(pair)
    row[direction] = odd([(-1 if j == row[direction] else 1)*(-1 if j == k else 1)
                          for j in range(3)])
    return tuple(row)


def checked(graph, pairs, missing, edge):
    """Predict, then check every withheld pair. Also test a larger erasure."""
    shown = {i: pair for i, pair in enumerate(pairs) if i not in missing}
    if recover(graph, shown) != pairs:
        raise ValueError("Incorrect reconstruction")
    i = missing[0]
    j = graph[i][0]
    # Flip a directed first sign at both copies, preserving the verdict
    # by reversing the corresponding second sign too.
    other = list(pairs)
    other[i] = reverse(pairs[i], 0, 0)
    other[j] = reverse(pairs[j], 1, graph[j].index(i))
    if {a for a, b in enumerate(pairs) if b != other[a]} != {i, j}:
        raise ValueError("Failed adjacent control")
    a, b = edge
    corrupt = {**shown, a: reverse(shown[a], 0, graph[a].index(b))}
    try:
        recover(graph, corrupt)
    except ValueError as exc:
        if str(exc) != "Inconsistent loop":
            raise
        return
    raise ValueError("Missed loop corruption")
