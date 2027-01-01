"""Five local stops, three launch sectors, two matched payment books."""

import csv
from fractions import Fraction as F
from hashlib import sha256
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
REC = run_path(str(HERE / "rectangle.py"))
EDGE, CLOSE, TEST = REC["EDGE"], REC["CLOSE"], REC["TEST"]
R, Z = REC["R"], REC["Z"]
add, reduce_row = REC["add"], REC["reduce_row"]


def candidates(max_m, fixed):
    """Necessary tests from four dates, then from the middle date."""
    before, after = set(), set()
    for m in range(1, max_m + 1):
        residue = -m % 3
        if not residue:
            continue
        for a in range(residue, 3 * m, 3):
            w = 25 - F(10 * a, m)
            if not 0 < w < 2:
                continue
            for b in range(residue, 10 * m, 3):
                q = F(10 * b, m)
                if not (92 if fixed else 90) + w < q < 94:
                    continue
                before.add((m, a, b))
                for i in range(residue, m, 3):
                    assert (m - i) % 3 == residue
                    k = F(10 * i, m)
                    if q - 90 < k < q - (86 if fixed else 84):
                        after.add((m, a, i, m - i, b))
    return before, after


def prices():
    cases = {"A": {}, "B": {}}
    with (HERE / "launch.csv").open(newline="", encoding="ascii") as source:
        reader = csv.reader(source)
        assert next(reader) == [
            "purchase",
            "divisor",
            "middle",
            "z",
            "s",
            "share",
            "unit",
            "sender",
            "receiver",
            "delay",
        ]
        for key, *values in reader:
            divisor, mid, z, s, n, unit, u, v, d = map(int, values)
            assert divisor > 0 and n >= 0 and unit > 0 and d >= 0
            seq = cases[key].setdefault((divisor, mid, z, s, n, unit), {})
            assert (u, v) not in seq
            seq[u, v] = F(d * REC["UNIT"], unit)
    return cases


def identity(key, panel, cases):
    pred, succ, rc, edges, cold = EDGE["expanded"](panel)
    assert 233 in cold and sorted(j for u, j in rc if u == 233) == [2, 3, 4, 5, 6]
    basis = {}
    path, root = CLOSE["forest"](edges, basis)
    CLOSE["fit"](pred, succ, edges, path, root, signs=(0,))

    def gap(u, i, j):
        a, b = rc[u, i], rc[u, j]
        assert a[1] < b[1] and root[a] == root[b]
        return add(path[b], path[a], -1)

    def round_trip(i, j):
        pair = {(i, j): 1, (j, i): 1}
        assert pair.keys() <= {(a[0], b[0]) for a, b in edges}
        return pair

    k = gap(233, 3, 4)
    low = add(gap(56, 26, 27), gap(83, 21, 22))
    for a, b in [(184, 231), (231, 280), (233, 280)]:
        low = add(low, round_trip(a, b))
    high = add(gap(112, 28, 29), round_trip(186, 233))
    assert not reduce_row(add(add(add(k, R, -1), Z, -1), low, -1), basis)
    assert not reduce_row(add(add(add(gap(149, 12, 13), R, 6), k, -1), high, -1), basis)

    first = key == "A"
    target = (
        (233, 2, 3),
        (233, 3, 4),
        (233, 4, 5),
        (233, 5, 6),
        (110, 21, 22),
        (110, 29, 30),
        (110, 28, 29),
    )
    uniform = tuple(F(sum(gap(*e).values()), 2) for e in target)
    assert uniform == (24, 6, 4, 93 if first else 88, 1, 1, 39 if first else 36)
    checked = set()
    for (d, mid, x, y, share, _), changes in cases.items():
        (dates,) = REC["common_dates"](pred, edges, cold, [changes])
        portion = F(1, share) if share else F(0)
        assert 0 <= portion < 1
        measured = []
        for (u, a, b), control in zip(target, uniform, strict=True):
            raw = F(dates[rc[u, b]] - dates[rc[u, a]], 2 * REC["UNIT"])
            measured.append(portion * control + (1 - portion) * raw)
        m = 7 if d == 7 else 13
        j = F(mid * m, 10 * d)
        a, b = (17, 65) if m == 7 else (32, 122)
        counts = (a, j, m - j, b)
        assert all(n > 0 and n % 3 == 2 for n in counts)
        assert measured[:4] == [F(10 * n, m) for n in counts]
        z, s = F(x, d), F(y, d)
        assert measured[4:] == [1, 1 + z, 39 if first else 36 + s]
        checked.add((m, j, z, s, bool(share)))
    return checked


def main():
    assert candidates(12, False) == ({(7, 17, 65)}, {(7, 17, 5, 2, 65)})
    assert candidates(13, True) == ({(7, 17, 65), (13, 32, 122)}, {(13, 32, 8, 5, 122)})
    print("Required span at 233 is 7/15. With z_A = 1 it is 13/15.")
    source = TEST["R"]["LOOPS"]
    for name, digest in (
        ("source", "f37d7960d754e936199e81bd438d424fe2cd96d0bf601ba61ddf11486b86752b"),
        (
            "listener",
            "bc07894a9859948aa952ee97e005210f9cc8ecfc1738e63f0a5214dfaa78dd9c",
        ),
    ):
        assert sha256((source / (name + ".json.gz")).read_bytes()).hexdigest() == digest
    panels = list(TEST["R"]["H"]["panels"]())
    assert len(panels) == 8
    books = {panels[i][0][233] for i in (2, 3, 6, 7)}
    assert len(books) == 1 and len(next(iter(books))) == 11
    word = next(iter(books))
    assert word[1:4] == word[7:10] == ((1, 186), (0, 284), (1, 186))
    assert word[0] == (1, 186) and word[6] == (0, 186)
    assert F(5, 7) - F(8, 13) == F(9, 91) > 2 * F(4, 100)
    assert F(90, 25) == F(18, 5) and F(98, 22) == F(49, 11)
    tables = prices()
    for i in (2, 6):
        assert identity("A", panels[i], tables["A"]) == {
            (7, 5, -1, 0, False),
            (7, 5, F(5, 7), 0, False),
            (7, 5, 0, 0, True),
            (7, 2, 1, 0, True),
            (13, 8, 1, 0, True),
        }
        expected = set()
        for m, j in [(7, 5), (13, 8)]:
            edge = F(20, 7) if m == 7 else F(50, 13)
            for z, s in [(3, 1), (3, edge - 3), (edge - 1, 1)]:
                expected.add((m, j, z, s, False))
        expected.add((7, 5, F(18, 7), F(4, 7), True))
        expected.add((13, 8, F(77, 26), F(25, 26), True))
        assert identity("B", panels[i + 1], tables["B"]) == expected
        print(
            "Both trials, sharp endpoints, strict interiors and unmatched stop verified."
        )


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    main()
