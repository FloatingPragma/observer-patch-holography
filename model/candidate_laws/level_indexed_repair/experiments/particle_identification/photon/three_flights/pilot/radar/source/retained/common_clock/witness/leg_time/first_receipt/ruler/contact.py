"""Fit an exact transfer duration to every signed entry on the recurring clock."""

from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
C = run_path(str(HERE / "clock_read.py"))
SCALE = 1_000_000  # One interval on 1950's pilot receipt counter.


def inequalities(logs, pairs, price, wait):
    # Each triple (u, v, d) requires date[v] >= date[u] + d.
    entries = [(u, j) for u, word in logs.items() for j in range(len(word))]
    ids = {event: i for i, event in enumerate(entries)}
    edges = []
    for u, word in logs.items():
        for j in range(len(word)):
            next_j = (j + 1) % len(word)
            gap = wait - (2 * SCALE if next_j == 0 else 0)
            edges.append((ids[u, j], ids[u, next_j], gap))
    for end, start in pairs.items():
        a, b = ids[start], ids[end]
        edges.extend(((a, b, price), (b, a, -price)))
    assert [(d, peer) for d, peer, _ in logs[1950]] == [("in", 1945)] * 2
    a, b = ids[1950, 0], ids[1950, 1]
    edges.extend(((a, b, SCALE), (b, a, -SCALE)))
    return len(ids), edges


def compatible(size, edges):
    """Integer dates witness feasibility. A positive closed walk proves failure."""
    dates = [0] * size
    predecessor = [None] * size
    for _ in range(size):
        last = None
        for a, b, d in edges:
            if dates[b] < dates[a] + d:
                dates[b] = dates[a] + d
                predecessor[b] = a, d
                last = b
        if last is None:
            assert all(dates[b] >= dates[a] + d for a, b, d in edges)
            return True
    for _ in range(size):
        last = predecessor[last][0]
    start = last
    total = 0
    while True:
        last, d = predecessor[last]
        total += d
        if last == start:
            break
    assert total > 0
    return False


def main():
    logs, pairs = C["G"]["signed"](
        C["G"]["load"](HERE / "feedback/period.json.gz"), False
    )
    assert sum(map(len, logs.values())) == 2280 and len(logs) == 752
    for price, gap, expected in (
        (100000, 1, True),
        (490000, 1, True),
        (500000, 0, True),
        (500000, 1, False),
        (510000, 0, False),
    ):
        ok = compatible(*inequalities(logs, pairs, price, gap))
        assert ok == expected
        print(
            "price",
            price / SCALE,
            "minimum local gap",
            gap / SCALE,
            "feasible",
            ok,
            flush=True,
        )


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    main()
