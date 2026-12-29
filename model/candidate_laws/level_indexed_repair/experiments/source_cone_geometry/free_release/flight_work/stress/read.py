"""Read the paid outlet bids and the impulse premises on the same clock interval."""

from collections import Counter, defaultdict
from fractions import Fraction
from pathlib import Path
from runpy import run_path


HERE = Path(__file__).resolve().parent
READER = run_path(str(HERE.parent / "read.py"))
LOAD, PRICES = READER["load"], READER["prices"]


def virial(path, position, momenta):
    """One spatial component; include the closure impulse at the original home."""
    impulse = defaultdict(Fraction)
    displacement_sum = 0
    for (u, v, *_), p in zip(path, momenta, strict=True):
        impulse[u] -= p
        impulse[v] += p
        displacement_sum += (position[v] - position[u]) * p
    assert sum(impulse.values()) == 0
    assert sum(position[h] * j for h, j in impulse.items()) == displacement_sum
    return displacement_sum


def check():
    data = LOAD(HERE / "books.json.gz")
    flights = LOAD(HERE.parent / "books.json.gz")["arms"]
    READER["check"]()
    for arm, baseline in flights.items():
        path = baseline["interval"]
        turns = [j for j, (a, b) in enumerate(zip(path, path[1:])) if a[:2] == b[:2][::-1]]
        assert set(data["arms"][arm]) == {str(j) for j in turns}
        visits = Counter(a[1] for a in path[:-1])
        unique = set()
        for j in turns:
            caller, tip = path[j][:2]
            before, during, after = [PRICES(book, data["ports"], tip)
                                     for book in data["arms"][arm][str(j)]]
            assert [sum(row.values()) for row in (before, during, after)] == [6, 3, 6]
            assert [row[caller] for row in (before, during, after)] == [1, 0, 3]
            assert all(before[v] - during[v] == 1 for v in before)
            if visits[tip] == 1:
                unique.add(tip)
        assert unique == ({3621} if arm == "active" else {3617, 4634, 4216})
        print(arm, len(turns), "reversals,", len(unique),
              "at a tip visited only once; three-door means 2, 1, 2.")

    # Synthetic positional controls: keep the first and final link fixed,
    # then vary only the scale assigned to the two intervening loops.
    long, short = flights["original"]["interval"], flights["active"]["interval"]
    assert long[0][:2] == short[0][:2] == [3432, 3621]
    assert long[-1][:2] == short[-1][:2] == [3621, 3432]
    ranks = {3621: 0}
    for u, v, *_ in long[1:-1]:
        for h in (u, v):
            ranks.setdefault(h, len(ranks))
    assert sum(abs(ranks[v] - ranks[u]) for u, v, *_ in long[1:-1]) == 44
    for scale in (Fraction(1, 100), Fraction(1), Fraction(7)):
        position = {h: 1 + scale * k for h, k in ranks.items()} | {3432: 0}
        for path, wanted in ((long, 2 + 44 * scale), (short, 2)):
            p = [1 if position[v] > position[u] else -1 for u, v, *_ in path]
            assert all(position[v] != position[u] for u, v, *_ in path)
            for shift in (-4, 0, 5):
                assert virial(path, position, [q + shift for q in p]) == wanted
            assert virial(path, position, [1] * len(path)) == 0
    print("The signed-momentum examples give long/short spatial moments in ratio 1 + 22ε.")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    check()
