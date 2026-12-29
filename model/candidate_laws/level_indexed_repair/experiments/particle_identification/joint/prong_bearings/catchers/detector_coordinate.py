"""Read one external catcher against the full menu of incident and exit sites."""

from collections import Counter
import gzip
from itertools import product
import json
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
U, W, A, J, B, P = RING = (32676884, 32676887, 32676882, 32676893, 32676894, 32676891)
F, D, L, K, R, Q = OUTSIDE = (
    32676979,
    32676880,
    32674317,
    32676868,
    32676889,
    32676874,
)


def acyclic(previous):
    for site in previous:
        visited = set()
        while site in previous:
            if site in visited:
                return False
            visited.add(site)
            site = previous[site]
    return True


def count(panel):
    rows = [[Counter() for _ in RING] for _ in range(2)]
    for doors, series in zip(product(range(3), repeat=6), panel["pilots"], strict=True):
        previous = {
            u: panel["roster"][str(u)][0][i - 1]
            for u, i in zip(RING, doors, strict=True)
        }
        keep = acyclic(previous)
        for i, words in enumerate(series):
            (terminal,) = (h for h in OUTSIDE if str(h) in words)
            ticket = bytes.fromhex(words[str(terminal)])
            assert len(ticket) == 1 and ticket[0] in (3, 4, 5)
            rows[0][i][terminal] += 1
            if keep:
                rows[1][i][terminal] += 1
    science = {
        (s["donor"], s["left"], s["right"]) for s in panel["shots"] if s["held"] == 2
    }
    assert science == set(product((F, P, 0), (L, J), (J, R)))
    return rows


def score(table, total, scores):
    # Each exterior address is already a terminal under its detector label.
    launches = dict(zip(RING, table, strict=True))
    launches.update({v: Counter({v: total}) for v in OUTSIDE})
    assert all(sum(row.values()) == total for row in launches.values())
    assert tuple(launches[u][D] for u in (F, P, U, J, L, R)) == scores
    separators = []
    for bits in product(range(2), repeat=6):
        subset = tuple(v for v, bit in zip(OUTSIDE, bits, strict=True) if bit)
        counts = {u: sum(launches[u][v] for v in subset) for u in (F, P, U, J, L, R)}
        if counts[U] > max(counts[u] for u in (F, P, J, L, R)):
            separators.append(subset)
    assert separators == [(D,)]


def main():
    raw = (
        sys.stdin.buffer.read()
        if sys.argv[1:] == ["-"]
        else (HERE / "incidence/books.json.gz").read_bytes()
    )
    panels = json.loads(gzip.decompress(raw))
    assert [p["priority"] for p in panels] == [0, 1]
    for panel in panels:
        full, selected = count(panel)
        score(full, 729, (0, 33, 83, 57, 0, 0))
        score(selected, 320, (0, 24, 56, 24, 0, 0))
    print(
        "Only D among 64 detector subsets gives U more catches than every incident and exit site."
    )
    print(
        "U exceeds any classical mixture of those endpoints by at least 26/729 or 32/320 at D."
    )


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["-"]):
        raise SystemExit(
            "Enable assertions. Use - to read the gzip archive from standard input."
        )
    main()
