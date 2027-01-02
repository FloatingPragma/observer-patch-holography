"""Replay the unsegmented observer words in JOINT_DISKS.md."""

from fractions import Fraction
from itertools import combinations, product
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
LAB = run_path(str(HERE / "job_count.py"))
LOADS = ((), (9,), (10,), (11,), (3, 7))
# Order: centre, plus, minus, centre-plus, centre-minus, plus-minus, all.
SLOTS = (
    (10, 6, 10, 6, 6, 6, 6),
    (10,) * 7,
    (10, 10, 10, 10, 9, 9, 9),
    (10, 9, 10, 9, 9, 9, 9),
    (10, 10, 10, 10, 9, 9, 9),
)
SIGNS = ((8, 4, 4, 4, 4, 4, 4), (8,) * 7) + ((7,) * 7,) * 3


def unions(sets):
    return {
        frozenset().union(*group)
        for size in range(1, len(sets) + 1)
        for group in combinations(sets, size)
    }


def partition(answers):
    labels = {}
    return tuple(labels.setdefault(answer, j) for j, answer in enumerate(answers))


def expected(cases, size):
    # A=2 and C=4, B=3 (3647 first), D=5 (the detour).
    return partition(
        (
            y,
            z,
            size in (6, 9, 10) and z and route == 3,
            route == 5 and (size in (8, 10) or (size in (7, 9) and (y or z))),
        )
        for y, z, route in cases
    )


def merge(blocks):
    books = {}
    for rows in blocks:
        for u, h in rows:
            w = bytes.fromhex(h)
            assert w and all(byte < 6 for byte in w)  # all five-bit masks zero
            books[u] = books.get(u, b"") + w
    return books


def check_geometry(cases, samples, groups, index):
    parts = [
        frozenset.intersection(*group)
        for size in range(1, 4)
        for group in combinations(groups, size)
    ]
    regions = unions(parts)
    assert len(regions) == 13
    for signs, table in enumerate((SLOTS, SIGNS)):
        books = [
            tuple(
                (u, bytes(int(x >= 3) for x in w) if signs else w)
                for u, w in sorted(row.items())
            )
            for row in samples
        ]

        def read(region):
            return partition(
                tuple((u, w) for u, w in row if u in region) for row in books
            )

        target = {n: expected(cases, n) for n in set(table[index])}
        assert all(len(set(p)) == n for n, p in target.items())
        for region, n in zip(parts, table[index], strict=True):
            assert read(region) == target[n]
        for region in regions:
            assert read(region) in target.values()
        for size in (2, 3):
            for subset in combinations(range(3), size):
                region = frozenset.union(*(groups[k] for k in subset))
                assert read(region) == target[max(table[index][k] for k in subset)]
        if not signs and LOADS[index] in ((10,), (3, 7)):
            witnesses = ({1721, 1465}, {1465, 1130, 1350}, {1993, 1465})
            for disk, small in zip(groups, witnesses, strict=True):
                assert small <= disk and read(small) == target[10]


def check():
    # Match all original contacts, orders, loads and receiver checks.
    LAB["records"]()
    old = LAB["archive"]("outside_work.json.gz", LAB["EXP"]["DIGEST"])
    new = LAB["archive"]("job_count.json.gz", LAB["DIGEST"])
    _, links, *_ = LAB["EXP"]["LAB"]["A"]["load"]()
    groups = tuple(map(frozenset, LAB["EXP"]["A"]["regions"](links)[0]))
    assert LOADS[1:] == LAB["RUN"]["LOADS"]
    for (rev, survey), (priority, panel) in zip(old, new, strict=True):
        assert rev == priority
        cases = []
        job = LAB["FACES"]["job"]
        for row, _ in panel:
            group, mode = divmod(row, 7)
            y = job(survey[7 * group + 1][1][-1:], 1350, 1471, links, rev)
            z = job(survey[7 * group][1][-1:], 1852, 1719, links, rev)
            cases.append((y, z, mode))
        assert len(set(cases)) == len(panel) == 16
        for index, load in enumerate(LOADS):
            samples = []
            for row, branches in panel:
                pre = survey[row][1]
                samples.append(merge(pre + (branches[index - 1] if index else [])))
            check_geometry(cases, samples, groups, index)
            print(
                "reverse",
                rev,
                "later",
                load,
                "slots",
                SLOTS[index],
                "signs",
                SIGNS[index],
            )

    # Every deterministic partition at the uniform four-input reference.
    ratios = {Fraction(1), Fraction(2), Fraction(3), Fraction(1, 2), Fraction(1, 3)}
    errors = []
    for centre, plus, minus in product(ratios, repeat=3):
        factor = plus**3 * minus / centre**4
        if factor == 1:
            assert centre == plus == minus
        else:
            errors.append(max(factor, 1 / factor))
    assert min(errors) == Fraction(32, 27)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    check()
