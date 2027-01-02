"""Audit the clock obstruction when both intake lists matter."""

from collections import Counter, defaultdict
from itertools import combinations
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
PULSE = run_path(str(HERE / "pulse.py"))
FOUR, LAB = PULSE["FOUR"], PULSE["LAB"]
HOMES = FOUR["NEIGHBORS"]


def purchases():
    data = PULSE["pulse_archive"]()
    all_cases = {21: data, 22: data, 23: PULSE["replies"](), 32: LAB["upstream"]()}
    rows, *_ = PULSE["A"]["archive"]()
    for q, cases in all_cases.items():
        assert cases.keys() == data.keys()
        dose = (149, 20, q)
        for key in sorted(cases):
            row = LAB["source"](rows, key)
            yield key, q, LAB["panel"](row, key, cases[key][str(dose)], dose)


def additions(u, word):
    row = [0] * 28
    pos = list(HOMES).index(u) * 7
    events = Counter(word)
    row[pos:pos+7] = [events[r, h] for r in (0, 1) for h in HOMES[u]] + [FOUR["intakes"](word)]
    return row


def survey(data):
    w, _, rc, edges = data
    starts = {u: min(x[1] for (v, j), x in rc.items() if u == v and j >= i)
              for u, i in FOUR["START"].items()}
    buckets = defaultdict(list)
    for x, y in sorted(edges):
        u, v = x[0], y[0]
        if 149 not in (u, v) or x[1] < starts[u] or y[1] < starts[v]:
            continue
        service = LAB["service"](data, x, y)
        payers = LAB["P"]["payers"](w, y)
        buckets[u, v, service, payers].append((x, y))
    complete, partial, errs = 0, 0, 0
    support = set()
    forward, reverse = [], []
    for (u, v, _, _), pairs in buckets.items():
        for (x, y), (a, b) in combinations(pairs, 2):
            sent = w[u][x[1]+1:a[1]+1]
            got = w[v][y[1]+1:b[1]+1]
            if v == 149:
                n = sent.count((1, 149))
                counts = [got.count((0, h)) for h in HOMES[149]]
                assert counts[HOMES[149].index(u)] == n
                different = {i for i, count in enumerate(counts) if count != n}
                # Check the three-payment limit in each group separately.
                width = 0
                for receipt, _ in got:
                    width = 0 if receipt else width + 1
                    assert width <= 3
                assert sum(counts) <= 3*FOUR["intakes"](got)
                if sum(counts) == 3*FOUR["intakes"](got):
                    assert not different
                    complete += 1
                else:
                    partial += 1
                    errs += bool(different)
            if LAB["P"]["payers"](w, x) != LAB["P"]["payers"](w, a):
                continue
            row = tuple(s-r for s, r in zip(additions(u, sent), additions(v, got), strict=True))
            if v == 149:
                reverse.append(row)
                support.update(different)
            else:
                forward.append(row)
    closes = sorted(x[1] for (u, _), x in rc.items() if u == 149 and x[1] >= starts[149])
    advances = [additions(149, w[149][i+1:j+1]) for i, j in zip(closes, closes[1:])]
    info = complete, partial, errs, len(reverse), int(len(support) < 3), int(not support)
    return info, forward, reverse, advances


# Outward family columns. Issue prices at 149, then the
# price of a receipt from 149 at each of the three other homes.
COLUMNS = (0, 1, 2, 12, 18, 24)


def certify(rows, requirements, proof):
    """Either nonnegative prices or a row sum that forces a stall."""
    kind, *entries = proof.split()
    assert kind in ("clock", "stall")
    size = 28 if kind == "clock" else len(rows)
    vector = [0] * size
    for term in entries:
        j, value = map(int, term.split(":"))
        assert value and 0 <= j < size and not vector[j]
        vector[j] = value

    def dot(row):
        return sum(x*y for x, y in zip(row, vector, strict=True))

    if kind == "clock":
        assert min(vector) >= 0
        assert all(dot(row) == 0 for row in rows)
        assert all(dot(row) > 0 for row in requirements)
        return True
    combined = [dot(column) for column in zip(*rows, strict=True)]
    assert len(combined) == 28 and min(combined) >= 0
    assert any(all(not count or weight > 0
                   for count, weight in zip(row, combined, strict=True))
               for row in requirements)
    return False


def check():
    lines = (HERE / "scope.txt").read_text(encoding="ascii").splitlines()
    proofs = {i: line for i, line in enumerate(lines) if line.startswith(("clock ", "stall "))}
    index = {}
    for i, line in enumerate(lines):
        if i not in proofs:
            key, q, first, second = line.split()
            assert (key, int(q)) not in index
            index[key, int(q)] = proofs[int(first)], proofs[int(second)]
    totals = defaultdict(Counter)
    outside = [int(j not in COLUMNS) for j in range(28)]
    for key, q, data in purchases():
        info, outward, replies, intervals = survey(data)
        # Restricting to these six columns, the three receivers
        # must all see the common sum of the three prices at 149.
        reduced = {tuple(row[j] for j in COLUMNS) for row in outward}
        assert FOUR["rank"](reduced) == 3
        assert all(a == b == c == -sum(rest) for a, b, c, *rest in reduced)
        first, second = index.pop((key, q))
        wider = certify(outward, [outside], first)
        moving = certify(outward + replies, intervals, second)
        totals[q].update(dict(enumerate((*info, wider, moving, 1))))
    assert not index
    result = {q: tuple(group[j] for j in range(9)) for q, group in totals.items()}
    assert result == {
        21: (221, 1736, 890, 391, 48, 0, 48, 0, 48),
        22: (269, 1371, 364, 362, 48, 20, 48, 33, 48),
        23: (365, 1307, 779, 450, 42, 0, 39, 7, 48),
        32: (859, 1899, 976, 733, 48, 22, 16, 22, 48),
    }
    return result


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    print(check())
