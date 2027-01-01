"""Recover the individual frequencies without a support or entropy assumption."""

from collections import Counter
from fractions import Fraction as F
from itertools import combinations, product
from pathlib import Path
from runpy import run_path

EXT = run_path(str(Path(__file__).resolve().with_name("exterior.py")))
TWO, C, R = EXT["TWO"], EXT["C"], EXT["R"]
REG, BASE = TWO["REG"], EXT["BASE"]
ALL = tuple(product(range(8), repeat=2))
SETTINGS = ((0, 0, "e0"), (0, 1, "e0"), (7, 1, "e1"))


def extra(lab, shot, records_z):
    """Check both Z clock reports against paths and the N report against its archive."""
    records = {}
    cells = lab["cells"]
    chart = {int(u): v for u, v in lab["chart"].items()}
    parent = {int(u): v for u, v in lab["parent"].items()}
    for q, i, name in SETTINGS:
        cell = cells[i]
        r = parent[cell["y"]]
        programs = set()
        for v, t in ALL:
            books = lab["records"][f"{v}{t}0{q}"]
            words = {int(u): bytes.fromhex(w) for u, w in books.items()}
            selected = q & 1
            outlets = tuple(C["sign"](words[c["xy"[selected]]][0]) for c in cells)
            stamp, visits = REG["expose"](cell, name, selected, chart, parent, words)
            programs.add(visits)
            if q == 7:
                assert shot["rows"][f"{v}{t}0"]["front"] == [0, stamp]
            else:
                assert not words[r]
                measured = records_z[i]
                y = cell["y"]
                assert (
                    measured["mount"],
                    measured["source"],
                    measured["receiver"],
                    measured["outlet"],
                ) == (lab["mount"], cell[name], r, y)
                out = measured["rows"][f"{v}{t}0"]
                assert out["front"] == [stamp]
                assert visits == ((cell["v"], 1), (y, 1))
                paid = {int(h): bytes.fromhex(w) for h, w in out["words"].items()}
                assert {h: len(w) for h, w in paid.items()} == {
                    cell["v"]: 1,
                    y: 2,
                    r: 1,
                }
                assert paid[y][:1].hex() == out["outlet"]
                for h, k in ((cell["v"], y), (y, r)):
                    send, receive = paid[h][-1], paid[k][0]
                    assert send // 8 == receive // 8 and send % 8 < 3 <= receive % 8
                    assert (
                        chart[h][0][send % 8] == k and chart[k][1][receive % 8 - 3] == h
                    )
                stamp = out["front"][0]
            records.setdefault((q, i, name), {})[v, t] = (*outlets, 1 - 2 * stamp)
        assert len(programs) == 1
        print(
            "writer, outlet, reader, visits:", cell[name], cell["y"], r, programs.pop()
        )
    return [records[s] for s in SETTINGS]


def reduce_rows(rows, size):
    """Rational elimination on the augmented histogram equations."""
    pivots = {}
    for values in rows:
        row = list(map(F, values))
        for col, basis in pivots.items():
            if row[col]:
                row = [x - row[col] * y for x, y in zip(row, basis, strict=True)]
        first = next((i for i, x in enumerate(row) if x), None)
        if first is None:
            continue
        assert first < size
        pivots[first] = [x / row[first] for x in row]
    return pivots


def identify(lab, shot, records_z, letters):
    _, panel, same = EXT["exposures"](lab)
    direct = [{k: panel[*k, q] for k in ALL} for q in range(4)]
    added = extra(lab, shot, records_z)
    native = TWO["receive"](lab, shot, 1)
    assert all(added[2][k][1] * added[2][k][3] == native[k] for k in ALL)
    tables = [
        Counter(question[k] for k in BASE.elements()) for question in direct + added
    ]
    # Infer product differences from the exterior counts alone.
    total = tables[0].total()
    c0 = sum(n for (_, _, u, w), n in tables[0].items() if u == w)
    diff = [
        sum(
            F(n * a * b * u * (-1) ** ((d & q).bit_count()), 4)
            for q, table in enumerate(tables[:4])
            for (a, b, u, w), n in table.items()
            if (u != w) == bool(d & 4)
        )
        for d in range(8)
    ]
    assert (total, c0) == (96, 32)
    assert diff == [0, -12, 12, 0, 0, -12, 12, 0]
    counts = [
        sum(n for row, n in table.items() if row[i] == row[3])
        for table, i in zip(tables[4:], (0, 1, 1), strict=True)
    ]
    assert counts == [24, 40, 64]
    # The A agreement count saturates its nonnegative lower bound.
    assert sum(abs(diff[d]) for d in (0, 2, 4, 6)) == counts[0]
    # The equality forecast excludes the third added experiment.
    j = lab["root"]
    assert letters["mount"] == lab["mount"]
    arms = [p[-2] for p in letters["paths"]]
    port = [arms.index(h) for h in lab["chart"][str(j)][1]]
    for arm, target in (("tell", total - counts[0] - counts[1]), ("late", total)):
        matches = 0
        for (v, t), n in BASE.items():
            book = bytes.fromhex(letters["rows"][f"{v}{t}0"][arm][str(j)])
            labels = [port[op % 8 - 3] for op in book if op % 8 >= 3][3:6]
            assert sorted(labels) == [0, 1, 2]
            matches += n * (labels[1] != 2)
        assert matches == target
    # Solve for the other four frequencies using the two C totals,
    # B agreement and B-C equality. No frequency prior enters.
    groups = ((0, 1, 2, 3), (4, 5, 6, 7), (0, 1, 4, 5), (0, 1, 6, 7))
    known = {d: abs(diff[d]) for d in range(0, 8, 2)}
    target = (c0, total - c0, counts[1], counts[2])
    equations = [
        [int(d in g) for d in (1, 3, 5, 7)] + [n - sum(known.get(d, 0) for d in g)]
        for g, n in zip(groups, target, strict=True)
    ]
    assert len(reduce_rows(equations, 4)) == 4
    masses = [0, 20, 12, 0, 0, 20, 12, 32]
    assert all(
        sum(masses[d] for d in g) == n for g, n in zip(groups, target, strict=True)
    )
    assert all(masses[d] == n for d, n in known.items())
    support = [
        (v, t) for v, t in ALL if masses[v] + (-1) ** t.bit_count() * diff[v] > 0
    ]
    assert len(support) == 32
    rows = []
    for j, (outcomes, table) in enumerate(zip(direct + added, tables, strict=True)):
        for answer in product((-1, 1), repeat=4):
            rows.append([int(outcomes[k] == answer) for k in support] + [table[answer]])
        if j in (3, 6):
            solved = reduce_rows(rows, len(support))
            assert len(solved) == (28 if j == 3 else 32)
    values = {}
    for i, row in reversed(solved.items()):
        values[i] = row[-1] - sum(row[h] * n for h, n in values.items())
    result = {support[i]: n for i, n in values.items()}
    assert result == BASE
    assert sum(n for k, n in result.items() if same[k]) == 40
    assert sum(n for (v, t), n in result.items() if (v & 3) in (0, 3)) == 32
    print(lab["mount"], "all 64 masses identified, ranks 28 and 32")


def lower_bound():
    """An alternative integral census for every pair of nonadaptive settings."""
    # Multiplying a writer sign by its own selected branch cancels U.
    possible = set()
    for i, unused in enumerate((7, 4, 1)):
        for writer, selected in product((0, 1 << i, unused), (0, 1 << i)):
            possible.add(writer ^ selected)
    assert possible == {0, 1, 2, 4, 5, 6, 7}
    # Each unit in x adds one occurrence of every original triple.
    start = (0, 1, 0, 0, 0, 1, 0, 4)
    choices = [
        a + b
        for a in product(range(2), repeat=4)
        if sum(a) == 1
        for b in product(range(6), repeat=4)
        if sum(b) == 5
    ]

    def moment(x, k):
        return sum(n * (-1) ** ((d & k).bit_count()) for d, n in enumerate(x))

    for i in possible - {0, 4}:
        assert any(
            moment(x, i) == moment(start, i) and moment(x, 3) != moment(start, 3)
            for x in choices
        )
    for i, j in combinations(sorted(possible - {0, 4}), 2):
        alt = next(
            x
            for x in choices
            if x != start and all(moment(x, k) == moment(start, k) for k in (i, j, 4))
        )
        other = {(v, t): BASE[v, t] + alt[v] - start[v] for v, t in ALL}
        assert min(other.values()) >= 0 and sum(other.values()) == 96
        assert any(n != BASE[k] for k, n in other.items())
    print("All ten pairs retain an integral alternative.")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    lower_bound()
    read = EXT["read"]
    labs = read(C["QDIR"] / "books.json.gz", R["DIGEST"])
    shots = read(TWO["HERE"] / "two.json.gz", TWO["DIGEST"])
    fresh = read(
        Path(__file__).with_name("additions.json.gz"),
        "f7e8354de150fdc78620cc4bf495a5736f1343cce6b285316fba2f4bc5bb9245",
    )
    letters = read(EXT["RELEASE"].parent / "books.json.gz", TWO["PRIVATE"]["DIGEST"])
    for i, (lab, shot, old) in enumerate(zip(labs, shots[::2], letters, strict=True)):
        identify(lab, shot, fresh[2 * i : 2 * i + 2], old)
