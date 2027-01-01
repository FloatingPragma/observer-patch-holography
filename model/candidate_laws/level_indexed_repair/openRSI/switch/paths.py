"""Resolve the first incoming door jointly with the next pair in the leaf books."""

from collections import Counter, defaultdict
from fractions import Fraction as F
from gzip import decompress
from hashlib import sha256
from itertools import combinations, product
import json
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
T = run_path(str(HERE / "forecast.py"))
R, C, P = T["R"], T["C"], T["P"]
GRID, CLOCK, N = T["GRID"], T["CLOCK"], T["N"]
LEFT, RIGHT, RETURN = (0, 1), (2, 1), (1, 0)


def windows(calibration, lab, record):
    """N uses only local receipt boundaries. Leaves supply all three labels."""
    doors = lab["chart"][str(N)][1]
    sides = tuple(lab["chart"][str(v)][0].index(N) for v in C["LEAVES"])
    training = C["train"](calibration["tickets"], sides)
    words = record["words"]
    pairs, _ = C["read_leaves"](
        tuple(bytes.fromhex(words[str(v)]) for v in C["LEAVES"]), sides, *training
    )
    reports = [T["LOOKUP"][pair] for pair in pairs]
    buf = bytearray()
    ticks = 0
    count = 0
    selected = []
    for c in bytes.fromhex(words[str(N)]):
        buf.append(c)
        if c < 3:
            continue
        ticks += 1
        k = (ticks - 1) % 14
        if k == 0:
            if count:
                s, x, y = reports[count - 1 : count + 2]
                two = R["prefix"](bytes(buf), 2)
                first = R["prefix"](two, 1)
                selected.append(
                    (s, x, y, doors[first[-1] - 3], first, two, bytes(buf[:4]))
                )
            if ticks > 1:
                count += 1
            buf.clear()
    assert ticks == 1 + 14 * (len(reports) - 1) and len(selected) == len(reports) - 2
    return selected


def ranks(cells):
    """Eliminate a preparation seen by one outcome alone among those left."""
    depths = []
    for y in GRID:
        remaining = set(GRID)
        steps = []
        while remaining:
            unique = {
                next(iter(intersection))
                for (z, _), c in cells.items()
                if z == y and len(intersection := remaining.intersection(c)) == 1
            }
            assert unique
            steps.append(len(unique))
            remaining -= unique
        depths.append(tuple(steps))
    return Counter(depths)


def short_test(four):
    """Four local events force rank nine per terminal. Three allow eight."""
    cycles = {(0, 0): (4, 8, 6, 5), (1, 0): (0, 1, 7, 6), (2, 2): (1, 2, 4, 3)}
    for y in GRID:
        columns = [c for (z, _), c in four.items() if y == z]
        left = set(range(9))
        while left:
            cells = [set(c) & left for c in columns]
            unique = {next(iter(a)) for a in cells if len(a) == 1}
            if not unique:
                break
            left -= unique
        if y not in cycles:
            assert not left
            continue
        cycle = cycles[y]
        assert left == set(cycle)
        residual = {frozenset(c.keys() & left): c for c in columns if c.keys() & left}
        assert len(residual) == sum(bool(c.keys() & left) for c in columns) == 4
        forward = back = 1
        for i, j in zip(cycle, cycle[1:] + cycle[:1], strict=True):
            c = residual[frozenset({i, j})]
            forward *= c[i]
            back *= c[j]
        assert forward != back
    other = {tuple(w[:3]) for (y, w), c in four.items() if y == (0, 0) and max(c) >= 3}
    assert other == {(0, 1, 2), (1, 2, 0), (1, 2, 3), (2, 0, 1), (2, 0, 5)}


def audit(data, paired):
    n = 2304 if paired else 256
    t = 48 if paired else 16
    assert len(data) == 9 * n
    assert {x for x in GRID if C["square"](C["forecast"](x)) == 2} == {LEFT, RIGHT}
    assert {x for x in GRID if C["square"](C["forecast"](x)) == 10} == {RETURN}
    triples = Counter()
    first, second = defaultdict(Counter), defaultdict(Counter)
    issue_count = defaultdict(Counter)
    by_input = defaultdict(Counter)
    selected, returns, issues = Counter(), Counter(), Counter()
    four = defaultdict(Counter)
    for s, x, y, payer, w, v, local in data:
        assert len(local) == 4
        four[y, local][3 * x[0] + x[1]] += 1
        triples[s, x, y] += 1
        assert w[0] < 3
        issue_count[y, (w[0], min(5, max(2, len(w) - 1)))][x] += 1
        first[y, w][x] += 1
        second[y, v][x] += 1
        by_input[x, y][payer] += 1
        if s == RETURN and x in (LEFT, RIGHT):
            selected[x] += 1
            issues[x, w[0]] += 1
            if y == RETURN:
                returns[x, payer] += 1
    for s, x, y in product(GRID, repeat=3):
        assert triples[s, x, y] == P["count"](s, x, not paired) * P["count"](
            x, y, not paired
        )
    m = 192 if paired else 16
    assert selected == {LEFT: m, RIGHT: m}
    assert issues == {(LEFT, 0): m, (RIGHT, 1): m}
    amount = 16 if paired else 1
    assert returns == {(LEFT, T["Z"]): amount, (RIGHT, T["W"]): amount}
    for x, v in ((LEFT, T["Z"]), (RIGHT, T["W"])):
        assert by_input[x, RETURN] == {v: (4 if paired else 1) * t}
    for y in GRID:
        # Every payer can be forced separately at each fixed terminal.
        for payer in C["LEAVES"]:
            assert any(set(by_input[x, y]) == {payer} for x in GRID)

    short_test(four)
    assert len(first) == 192 and len(second) == 234
    assert Counter(map(len, second.values())) == {1: 198, 2: 24, 3: 12}
    assert ranks(first) == {(7, 2): 9}
    assert all(sum(k) == 9 for k in ranks(issue_count))
    assert ranks(second) == {(9,): 9}
    exclusive = Counter()
    for (y, _), counts in second.items():
        if len(counts) == 1:
            exclusive[next(iter(counts)), y] += sum(counts.values())
    overlaps = Counter()
    shared = {}
    for (y, w), c in second.items():
        overlaps.update(combinations(sorted(c), 2))
        if LEFT in c and RIGHT in c:
            assert y not in shared and tuple(w) == (1, 2, 0, 1, 4, 2, 3)
            shared[y] = (c[LEFT], c[RIGHT])
    assert len(overlaps) == 15 and set(overlaps.values()) == {4}
    assert set(shared) == {(0, 1), (2, 0), (2, 1), (2, 2)}
    counts = tuple(shared[y] for y in sorted(shared))
    assert counts == (
        ((84, 6), (56, 12), (14, 42), (56, 12))
        if paired
        else ((10, 3), (5, 3), (5, 3), (5, 3))
    )
    assert len(exclusive) == 81
    assert sum(exclusive.values()) == (14780 if paired else 1644)
    threshold = min(1 / sum(F(n, exclusive[x, y]) for x in GRID) for y in GRID)
    floors = [min(F(exclusive[x, y], n) for x in GRID) for y in GRID]
    assert threshold == (F(2275, 1825436) if paired else F(79365, 27281768))
    assert sum(floors) == (F(277, 2304) if paired else F(9, 32))
    for x, y in product(GRID, repeat=2):
        assert sum(by_input[x, y].values()) == P["count"](x, y, not paired) * t
    # A lower bound for any further preparation at dimension nine.
    assert min(floors) / 3 == (F(1, 1728) if paired else F(1, 384))
    print(
        "paths",
        m,
        "each, return",
        amount,
        "each, first",
        ranks(first),
        "exclusive",
        sum(exclusive.values()),
        "threshold",
        threshold,
        flush=True,
    )


def main():
    R["panel"]()
    short = json.loads(decompress((CLOCK / "records.json.gz").read_bytes()))
    raw = decompress((CLOCK / "later.json.gz").read_bytes())
    assert sha256(raw).hexdigest() == C["LATER"]
    labs = R["LAB"]["read"]("books.json.gz")
    assert set(labs) == {"5/1", "6/-1"}
    for paired, archive in ((False, json.loads(raw)), (True, P["load"]())):
        original = None
        for mount, lab in labs.items():
            data = windows(short[mount], lab, archive[mount])
            print(mount, "paired" if paired else "independent", end=" ")
            audit(data, paired)
            if original is not None:
                assert original == data
            original = data


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    main()
