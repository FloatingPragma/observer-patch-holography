"""Enumerate every legal single-grant prefix without sampling initial doors."""

from collections import Counter
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent


def exhaust(doors, weights, source):
    """Branch only on first use of a worker. Unused initial doors have multiplicity 3."""
    terminals = Counter()
    sizes = Counter()

    def visit(site, hands, changes, depth):
        # Exceeding the guard fails the computation; no branch is discarded.
        assert depth <= 40
        if site != source and changes[site] == weights[source]:
            support = sum(x != 0 for x in changes)
            sizes[support] += 1
            assert support >= 3
        if site >= 12:
            terminals[depth] += 3 ** hands.count(None)
            return
        options = range(3) if hands[site] is None else (hands[site],)
        for door in options:
            other = doors[site][door]
            turned = hands.copy()
            turned[site] = (door + 1) % 3
            updated = changes.copy()
            updated[site] = (updated[site] - weights[other]) % 3
            updated[other] = (updated[other] + weights[other]) % 3
            visit(other, turned, updated, depth + 1)

    opening = [0] * 24
    opening[source] = weights[source]
    visit(source, [None] * 12, opening, 0)
    assert sum(terminals.values()) == 3**12 and min(sizes) == 3
    return max(terminals)


def main():
    r = run_path(str(HERE / "read.py"))
    charge = r["load"](r["CHARGE"] / "books.json.gz")
    q, _ = run_path(str(r["CHARGE"] / "read.py"))["calibrate"](charge)
    data = r["load"](HERE / "books.json.gz")
    sites = data["sites"]
    doors = [[sites.index(v) for v in data["chart"][str(h)][0]] for h in sites[:12]]
    weights = [q.get(h, 0) for h in sites]
    lengths = {i: exhaust(doors, weights, i) for i in range(12) if weights[i]}
    assert lengths == {1: 38, 3: 38, 5: 38, 6: 25}
    print(
        "2,125,764 initial source/door choices. A remote holder with the source's sign needs at least two other signed reporters."
    )


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    main()
