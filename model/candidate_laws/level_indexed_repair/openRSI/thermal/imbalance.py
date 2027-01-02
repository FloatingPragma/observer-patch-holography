"""Two signed exits on the 1486 single and joint grant books."""

from collections import Counter
from fractions import Fraction as Q
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
G = run_path(str(HERE / "grants.py"))
D, BOOK = G["D"], G["BOOK"]
TEN, THREE, PAIR = G["ONE"], G["OTHER"], G["PAIR"]
add = D["added"]
LEAVES = (0, 7)


def signed(seq):
    """Use issued outlets at 19 and 40, with no grant labels or internal hands."""

    def one(word):
        local = bytes.fromhex(word)
        assert sum(b < 3 for b in local) <= 1
        return local.count(0) - local.count(1)

    assert all(sum(b < 3 for b in bytes.fromhex(w)) <= 3 for w in seq)
    return tuple(one(seq[i]) for i in LEAVES)


def measured():
    assert tuple(D["IDS"][i] for i in LEAVES) == (19, 40)
    assert {i for i, row in enumerate(D["LINKS"]) if row.count(8) == 2} == set(LEAVES)
    assert all(D["LINKS"][i][:2] == (8, 8) for i in LEAVES)
    assert all(
        row.count(8) >= int(u in (10, 3))
        for u, row in zip(D["IDS"], D["LINKS"], strict=True)
    )
    initial = BOOK["archives"]()
    cycles = D["loads"](
        HERE / "cycles.json.gz",
        "e28c0ed162301200042b44fa5514c11dd88c4a62b44c1279f4c6e2832779f3fc",
    )
    forks = D["loads"](HERE / "joint.json.gz", G["JOINT"])
    assert [tuple(r[0]) for r in cycles] == [tuple(r[0]) for r in forks] == BOOK["KEYS"]
    reports = []
    for reverse in (False, True):
        rows = [r for r in cycles if r[0][0] == reverse]
        # Checks all doors, working tickets and repeats on the original cycles.
        states = G["singles"](rows, initial)
        records = {step: {} for step in (TEN, THREE, PAIR)}
        for key, singles, _ in rows:
            h = D["number"](initial[tuple(key)])
            for seq in singles[:1040]:
                assert h not in records[TEN]
                records[TEN][h] = signed(seq)
                h = add(h, TEN)
        for key, trials in forks:
            if key[0] != reverse:
                continue
            h = D["number"](initial[tuple(key)])
            assert len(trials) == 1040
            for single, joint in trials:
                for step, seq in ((THREE, single), (PAIR, joint)):
                    assert h not in records[step]
                    end = G["verify"](states[h][0], seq, reverse, step == PAIR)
                    assert end == states[add(h, step)][0]
                    records[step][h] = signed(seq)
                h = add(h, TEN)
        for step, panel in records.items():
            assert panel.keys() == states.keys()
            for h, vector in panel.items():
                # Independent check by the change of the next-door indicator.
                before, after = states[h][0], states[add(h, step)][0]
                assert vector == tuple(
                    (after[i] == 1) - (before[i] == 1) for i in LEAVES
                )
        for key, _, paired in rows:
            hand = initial[tuple(key)]
            BOOK["read"](hand, paired, reverse, True)
            h = D["number"](hand)
            for seq in paired:
                assert signed(seq) == records[PAIR][h]
                h = add(h, PAIR)
        reports.append(records)
    assert reports[0] == reports[1]
    return reports[0]


def orbits(panel, step):
    todo = set(panel)
    while todo:
        h = min(todo)
        group = []
        while h in todo:
            group.append(h)
            todo.remove(h)
            h = add(h, step)
        assert h == group[0]
        yield group


def price(v, orientation):
    return v[0] + orientation * v[1]


def moments(sample):
    m = Q(sum(sample), len(sample))
    return m, Q(sum(x * x for x in sample), len(sample)) - m * m


def long_cycle(records, group):
    assert len(group) == 1040
    for step, counts in ((TEN, (32, 72)), (THREE, (72, 32)), (PAIR, (104, 104))):
        report = [records[step][h] for h in group]
        for i, n in enumerate(counts):
            assert Counter(row[i] for row in report) == {1: n, -1: n, 0: 1040 - 2 * n}
        simultaneous = Counter((x, y) for x, y in report if x * y)
        assert simultaneous == (
            {(x, y): 8 for x in (-1, 1) for y in (-1, 1)} if step == PAIR else {}
        )
    for first, second in ((TEN, THREE), (THREE, TEN)):
        joint = Counter()
        for h in group:
            a = records[first][h]
            b = records[second][add(h, first)]
            assert tuple(x + y for x, y in zip(a, b, strict=True)) == records[PAIR][h]
            assert all(x * y == 0 for x, y in zip(a, b, strict=True))
            joint[a, b] += 1
        # Reversing either sign vector on its own preserves the entire table.
        for (a, b), n in joint.items():
            assert joint[tuple(-x for x in a), b] == joint[a, tuple(-y for y in b)] == n
        for s in (1, -1):
            scalar = Counter()
            for (a, b), n in joint.items():
                scalar[price(a, s), price(b, s)] += n
            assert scalar == {
                (x, y): (656, 88, 8)[abs(x) + abs(y)]
                for x in (-1, 0, 1)
                for y in (-1, 0, 1)
            }
            # Same earlier door report for the two *separate* releases.
            product = sum(
                price(records[TEN][h], s) * price(records[THREE][h], s) for h in group
            )
            assert Q(product, 1040) == Q(61, 520)


def pair_cycles(records):
    hist = {s: Counter() for s in (1, -1)}
    observed = {(640, 1), (350, 0)}
    seen = 0
    for group in orbits(records[PAIR], PAIR):
        assert len(group) == 20
        selected = bool(observed.intersection(group))
        seen += selected
        for i in (0, 1):
            assert moments([records[PAIR][h][i] for h in group]) == (0, Q(1, 5))
        for first, second in ((TEN, THREE), (THREE, TEN)):
            x = [price(records[first][h], -1) for h in group]
            y = [price(records[second][add(h, first)], -1) for h in group]
            assert moments(x) == moments(y) == (0, Q(1, 5))
            # Infer the cross term using the pair records alone.
            _, var = moments([price(records[PAIR][h], -1) for h in group])
            assert (
                Q(sum(a * b for a, b in zip(x, y, strict=True)), 20)
                == (var - Q(2, 5)) / 2
            )
        for s in (1, -1):
            m, v = moments([price(records[PAIR][h], s) for h in group])
            assert m == 0
            hist[s][v] += 1
            if selected:
                assert v == Q(2, 5)
            if selected:
                for step in (TEN, THREE):
                    assert moments([price(records[step][h], s) for h in group]) == (
                        0,
                        Q(1, 5),
                    )
    assert seen == 2
    assert hist[1] == {Q(1, 5): 8, Q(3, 10): 16, Q(2, 5): 68, Q(3, 5): 8, Q(4, 5): 4}
    assert hist[-1] == {Q(4, 5) - v: n for v, n in hist[1].items()}
    print("Pair cycles, variance of sum then difference", hist)


def check():
    records = measured()
    for drive in (TEN, THREE):
        groups = list(orbits(records[drive], drive))
        assert len(groups) == 2
        for group in groups:
            long_cycle(records, group)
        print("Drive", drive, "two orbits of 1040, variances 1/5, 1/5, 2/5")
    pair_cycles(records)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    check()
