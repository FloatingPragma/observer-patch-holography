"""Check the five new rings and both free-clock size bounds. See FIVE_RINGS.md."""

from collections import Counter
from itertools import product, pairwise
from pathlib import Path
from runpy import run_path
from fractions import Fraction as Q

HERE = Path(__file__).resolve().parent
A = run_path(str(HERE / "acquire_five_rings.py"))
E = run_path(str(A["LAB"] / "read.py"))
LAB = E["LAB"]
DIGEST = "1ae8a847c66c80e37d7a6e9ae922308afccf92448963dd0ad69609489953605a"
X, Y = 5873, 6118


def verify_rings(links, start):
    panels = run_path(str(HERE / "first_response.py"))["load"](
        "five_rings.json.gz", DIGEST
    )
    assert len(panels) == 2
    counts = Counter()
    for trial, normal, reverse in zip(A["trials"](links, start), *panels, strict=True):
        ring, kind, top = trial
        senders = []
        for rev, line in enumerate((normal, reverse)):
            assert line[:3] == [list(ring), kind, list(top.values())]
            assert line[3:] == E["predict"](links, start, ring[0], top, rev, ring)
            word = bytes.fromhex(line[3][3])
            assert word[-1] in (248, 249, 250)
            slots = sorted(links[ring[3]], reverse=bool(rev))
            assert all(x in (251, 252, 253) for x in word[:-1])
            senders.append([slots[x - 251] for x in word[:-1]])
        assert senders[0] == senders[1][::-1]
        if kind == "withhold":
            assert len(senders[0]) == 1 and senders[0][0] in (ring[2], ring[4])
        else:
            assert senders[0] == sorted([ring[2], ring[4]])
        counts[kind] += 1
    assert counts == {"full": 30, "minimum": 30, "withhold": 26}
    print("Opposite corner before issue", counts)


def sums_for_loops(edges):
    rings = [*A["RINGS"], E["FACES"][2]]
    basis = [dict(E["balance"](r + r[:1])) for r in rings]
    assert all(len(x) == 6 and set(x) <= edges for x in basis)
    assert all(
        set(x) - set().union(*(set(y) for y in basis if y is not x)) for x in basis
    )
    result = {}
    for row in product((-1, 0, 1), repeat=len(rings)):
        s = Counter()
        for a, x in zip(row, basis, strict=True):
            s.update({e: a * b for e, b in x.items()})
        key = tuple(sorted((e, t) for e, t in s.items() if t))
        assert key not in result
        result[key] = row
    return result


def sources():
    _, links, _, _, start, centres, *_ = LAB["settings"]()
    paths = run_path(str(HERE / "first_response.py"))["inputs"]()[4]
    assert len(paths) == 520
    all_centres, edges = LAB["extended"](links)
    E["verify"](links, start, centres, sorted(set(all_centres) - set(centres)))
    verify_rings(links, start)
    # Connect the undirected contacts through the measured local comparisons.
    reached = {min(edges)}
    for _ in range(len(edges)):
        joined = set().union(*reached) & set(all_centres)
        more = {e for e in edges if joined.intersection(e)}
        if more <= reached:
            break
        reached.update(more)
    assert reached == edges
    sums = sums_for_loops(edges)
    tables = {}
    for u in (X, Y):
        counts = Counter()
        by_release = {}
        for h, p in paths.items():
            visits = [i for i, v in enumerate(p) if i and v == u]
            if not visits:
                continue
            for a, b in pairwise(visits):
                assert (b - a) % 2 == 0
                leg = p[a : b + 1]
                assert all(tuple(sorted(e)) in edges for e in pairwise(leg))
                counts[sums[E["balance"](leg)]] += 1
            times = [(i - visits[0]) // 2 for i in visits]
            by_release[h] = times
        assert len(by_release) == 49
        assert counts.total() == (76 if u == X else 40)
        tables[u] = by_release
        print(u, counts)
    return tables


# Retrospective subsets. Never use release 5632 to infer the dimension.
CAL = {
    X: (4941, 5628, 5636, 5869, 5873, 5877, 6114, 6118),
    Y: (4941, 5401, 5403, 5636, 5873, 5877, 6114),
}


def clock(u, table, D, r, first):
    def labels(trials, modulus=None):
        found = {}
        for h in trials:
            for i, t in enumerate(table[h]):
                key = t if modulus is None else t % modulus
                label = (first + i) % 3
                assert found.setdefault(key, label) == label
        return found

    known = labels(CAL[u])
    forbidden = {abs(a - b) for a in known for b in known if known[a] != known[b]}
    assert 5632 not in CAL[u] and D < 2 * r < 2 * D
    assert set(range(1, D)) - forbidden == {r}
    assert {2 * r, 2 * r - D, D - r} <= forbidden
    assert 3 * r - D in forbidden
    # Diagonal dominance even with imperfect stops.
    delta = Q(1, 200)
    assert delta**2 == 4 * Q(1, 160000)
    assert (1 + delta) / 2 < Q(71, 100) ** 2
    assert Q(71, 100) + (D - 2) * delta < 1
    predicted = labels(CAL[u], D)
    all_labels = labels(table, D)
    print(
        u,
        "D, exception, known dates, fixed residues, all residues",
        D,
        r,
        len(known),
        len(predicted),
        len(all_labels),
    )
    if u == Y:
        assert table[5632] == [0, 51, 52, 53] and table[5401] == [0, 12, 13]
        assert [predicted[t % D] for t in table[5632][1:3]] == [2, 0]
        assert 14 not in predicted
    return all_labels


def contrasts(tables):
    # Compare two same-sector stops. No visibility values occur in the archive.
    forced = {}
    counts = {}
    for u in (X, Y):
        dates = {}
        for row in tables[u].values():
            for i, t in enumerate(row):
                assert dates.setdefault(t, i % 3) == i % 3
        forced[u] = {abs(a - b) for a in dates for b in dates if dates[a] != dates[b]}
        counts[u] = dates
        assert len(dates) == 25
        for h, i, lag in [(6114, int(u == X), 39), (5632, int(u == X), 53)]:
            row = tables[u][h]
            assert row[i + 3] - row[i] == lag
    assert {39, 53} <= forced[X]
    for h, i, g, j, k in [(5873, 5, 5636, 1, 39), (4941, 4, 5873, 2, 53)]:
        assert tables[X][h][i] - tables[X][g][j] == k and (i - j) % 3
    assert set(range(1, 56)) - forced[Y] == {29, 39, 53, 55}
    for extra, D in ((set(), 39), ({39}, 53), ({39, 53}, 55)):
        zeros = forced[Y] | extra
        r = 29
        assert D < 2 * r < 2 * D and set(range(1, D)) - zeros == {r}
        assert {2 * r, 2 * r - D, 3 * r - D, D - r} <= zeros
        assert all(k % D for k in zeros)
        print("6118, additional contrast zeros", sorted(extra), "minimum", D)
    assert all(k % 55 for k in forced[X] | forced[Y])


def check():
    tables = sources()
    contrasts(tables)
    book = LAB["settings"]()[3]
    for u, D, r, first in ((X, 55, 37, 99), (Y, 39, 29, 70)):
        assert sum(book[u][3:]) + 1 == first
        labels = clock(u, tables[u], D, r, first)
        print(u, sorted(labels.items()))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Assertions must be enabled")
    check()
