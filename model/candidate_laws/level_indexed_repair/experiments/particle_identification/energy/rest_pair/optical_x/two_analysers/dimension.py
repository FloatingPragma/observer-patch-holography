"""Minimum memory at X with and without a reversible first operation."""

from collections import Counter, defaultdict
from itertools import combinations, combinations_with_replacement, permutations
from pathlib import Path
from runpy import run_path


HERE = Path(__file__).resolve().parent
READER = run_path(str(HERE / "read.py"))
X = READER["X"]
SOURCES = tuple(sorted(READER["SOURCES"]))
SETTINGS = (0, *READER["PAIRS"])
PANEL = (3, 12, 5, 9)  # AB, CD, AC, AD


def answers(records, sense):
    """Only the ternary answers enter the dimension calculation."""
    table = {}
    for s in SOURCES:
        run = records[f"{sense}/{s}"]
        for key, row in run["rows"].items():
            READER["scatter"](run["chart"], row["books"])

            def vote(u):
                word, = [w for w in bytes.fromhex(row["books"][str(u)]) if w % 8 >= 3]
                return {2: 1, 4: -1}.get((word >> 3).bit_count(), 0)

            p, q = map(int, key.split("/"))
            table[s, p, q] = (vote(run["first"]), vote(X))
    assert len(table) == len(SOURCES) * len(SETTINGS)**2
    return table


def count(table):
    full, first = {}, {}
    for p in SETTINGS:
        for s in SOURCES:
            first[s, p], = {table[s, p, q][0] for q in SETTINGS}
            full[s, p] = tuple(table[s, p, q][1] for q in SETTINGS)
    signatures = set(full.values())
    assert len(signatures) == 15
    # Exhaust all subsets of the six nonblank second settings.
    def size(panel):
        return len({tuple(row[SETTINGS.index(q)] for q in panel) for row in signatures})

    for n, bound in enumerate((1, 3, 8, 14, 15)):
        assert max(size(qs) for qs in combinations(SETTINGS[1:], n)) == bound
    assert size(PANEL) == len(signatures)
    assert len({full[s, 0] for s in SOURCES}) == 8

    # A single common partition serves all first choices. At fixed p,
    # different s must retain independent slots if the first map is reversible.
    ranks = Counter()
    for p in SETTINGS:
        ranks |= Counter(full[s, p] for s in SOURCES)
    assert Counter(ranks.values()) == {1: 4, 2: 11}
    assert all(first[key] == full[key][0] for key in full)
    return full, ranks


def machines(table):
    full, ranks = count(table)
    labels = [(r, i) for r, k in sorted(ranks.items()) for i in range(k)]
    initial = {s: labels.index((full[s, 0], 0)) for s in SOURCES}
    for p in SETTINGS:
        used = Counter()
        targets = {}
        for s in SOURCES:
            r = full[s, p]
            targets[initial[s]] = labels.index((r, used[r]))
            used[r] += 1
        assert len(set(targets.values())) == len(initial)
        # Complete every partial injection to an actual permutation.
        space = set(range(len(labels)))
        unused = sorted(space - set(targets.values()))
        targets.update(zip(sorted(space - targets.keys()), unused, strict=True))
        assert set(targets) == set(targets.values()) == space
        for s in SOURCES:
            r, i = labels[targets[initial[s]]]
            assert i in (0, 1)
            for k, q in enumerate(SETTINGS):
                assert (r[0], r[k]) == table[s, p, q]
    return full, len(ranks), len(labels)


def location(marks):
    """Two weak units in a singlet, using five addressable sites."""
    support = [i for i in range(4) if marks & (1 << i)]
    if len(support) == 1:
        return (support[0], support[0])
    if len(support) == 2:
        return tuple(support)
    if len(support) == 3:
        missing, = set(range(4)) - set(support)
        return (missing, 4)
    assert marks == 15
    return (4, 4)


def check():
    records = READER["load"](HERE / "books.json.gz")
    table = answers(records, -1)
    assert answers(records, 1) == table
    full, open_size, closed_size = machines(table)
    assert (open_size, closed_size) == (15, 26)
    # This second calculation can see source settings and the union law.
    # No union or hidden preparation label entered the two counting bounds.
    cells = {location(mask): mask for mask in range(1, 16)}
    assert set(cells) == set(combinations_with_replacement(range(5), 2))
    patterns = defaultdict(set)
    for (s, p, q), pair in table.items():
        cell = location(s | p)
        seen = cells[cell]
        patterns[cell].add(full[s, p])
        assert tuple({2: 1, 4: -1}.get(n.bit_count(), 0) for n in (seen, seen | q)) == pair
    assert len(patterns) == 15 and all(len(v) == 1 for v in patterns.values())
    for swap in permutations(range(4)):
        perm = (*swap, 4)
        for cell, marks in cells.items():
            moved = sum(1 << swap[i] for i in range(4) if marks & (1 << i))
            assert location(moved) == tuple(sorted(perm[i] for i in cell))
    return len(records), open_size, closed_size


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Use assertions")
    print(check())
