"""Compile an observer table on ten registers, then test on native books."""

from collections import Counter, defaultdict
from itertools import combinations, combinations_with_replacement
from pathlib import Path
import runpy

HERE = Path(__file__).resolve().parent
inks = runpy.run_path(str(HERE / "inks.py"))
lab, terminal = inks["lab"], inks["terminal"]
ROLES = lab["ROLES"]
# Each string starts at the old first door, followed by its two successors.
# L denotes any exterior exit other than K. At most one such exit is used.
DOORS = dict(W="UVZ", U="WXC", V="ALW", Z="NWL", X="KUY",
             A="BLV", B="CLA", C="ULB", N="YZL", Y="XNL")
TURN = {"U": 1, "Z": 2}
MARKS = "WUXCY"


def paths(turn, tasks, trace=()):
    """Pay one excess at a time. Two excesses together give one next payer."""
    if not tasks:
        yield trace
        return
    for u in sorted(set(tasks)):
        start = turn.get(u, 0)
        v = DOORS[u][start]
        remaining = list(tasks)
        remaining.remove(u)
        if v in ROLES:
            remaining.append(v)
        yield from paths({**turn, u: (start + 1) % 3}, remaining, trace + ((u, v),))


def cases(turn, first_only=False):
    for a, b in combinations_with_replacement(ROLES, 2):
        price = ((a + b).count("X") - (a + b).count("W")) % 3
        for trace in paths(turn, [a, b]):
            yield trace, price
            if first_only:
                break


def project(first, second):
    return first[0], second[0], tuple((code, author) for code, (author, _) in second[1])


def compile_reader():
    table = {}
    covered = set()
    for trace, price in cases(TURN):
        assert any(v == "K" for _, v in trace)
        key = project(*terminal(trace, MARKS))
        assert table.setdefault(key, price) == price
        covered.add((trace, price))
    assert len(covered) == 739 and len(table) == 39
    for a, b in combinations_with_replacement(ROLES, 2):
        for trace in paths(TURN, [a, b]):
            _, (_, pages) = terminal(trace, MARKS)
            assert ((9, ("C", 1)) in pages) == (a == b == "W")
    return table, covered


def lower_bound():
    # The stronger design requirement covers every order, even if the native
    # service would pick only one. Stop at a missing first arm or a collision.
    settings = [p for n in range(6) for p in combinations(ROLES, n)]
    assert len(settings) == 638
    failed = Counter()
    for turn in [{}, *({u: j} for u in ROLES for j in (1, 2))]:
        trials = []
        for trace, price in cases(turn):
            if all(v != "K" for _, v in trace):
                failed["no first arm"] += 1
                break
            trials.append((trace, price))
        else:
            # Test a short witness from every launch before replaying all
            # interleavings. A tie already found can never be removed.
            shortlist = list(cases(turn, first_only=True))
            assert not any(inks["separates"](shortlist, p) and inks["separates"](trials, p)
                           for p in settings)
            failed["ambiguous"] += 1
    trials = list(cases(TURN))
    assert [p for p in settings if inks["separates"](trials, p)] == [tuple(MARKS)]
    return dict(failed)


def verify():
    table, covered = compile_reader()
    observed = defaultdict(set)
    counts = Counter()
    controls = {"WW": (7, 11, ((3, "U"), (9, "C"))),
                "WV": (7, 11, ((3, "U"),)),
                "UV": (6, 10, ((10, "T"),))}

    def predict(first, second):
        return table[project(first, second)]

    for batch in lab["flights"](predict):
        for gap, site, price, answer, record, trace in batch:
            assert (trace, price) in covered
            assert terminal(trace, MARKS) == record
            assert answer == price
            assert ((9, ("C", 1)) in record[1][1]) == (site == "WW")
            if gap == 0 and site in controls:
                assert project(*record) == controls[site]
            if gap == 0 and site == "XZ":
                # V never acts. A different first door at V cannot change
                # either outward flight, even if it carries a different price.
                assert trace == (("X", "K"), ("Z", "L"))
            counts[gap] += 1
            observed[project(*record)].add((site, gap))
    assert counts == Counter({j: 4000 for j in (*range(8), "serial")})
    assert len(observed) == 37
    # Same masks and pair types. Only the identity of the second writer differs.
    assert ("UX", "serial") in observed[6, 31, ((6, "K"),)]
    assert ("UN", "serial") in observed[6, 31, ((6, "X"),)]
    return sum(counts.values()), len(observed), len(covered), len(table)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    print(lower_bound())
    print(verify())
