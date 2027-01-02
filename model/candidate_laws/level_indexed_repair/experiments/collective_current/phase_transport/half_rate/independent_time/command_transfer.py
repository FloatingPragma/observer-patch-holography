"""Check signed and squared correlations on the existing mounted command panels."""

from collections import Counter
from fractions import Fraction as Q
from itertools import product
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
M = run_path(str(HERE.parents[4] / "openRSI/commands/marks.py"))
STAMPS = "075009d23a03350c6714f07ecfdb7c5ac1eb7e369e1e875f3c50cd11dfe3f31c"
SINGLES = "FJGTL"
PAIRS = {u + v for menu in ("JG", "FG") for u, v in product(menu, repeat=2)}


def read():
    first = M["load"]("orders.json.gz", M["BASE"]["DIGEST"])
    extra = M["load"]("mix.json.gz", M["OLD"]["DIGEST"])
    stamps = M["load"]("marks.json.gz", STAMPS)
    assert set(first) == set(extra) == set(stamps) and len(first) == 6
    for key, (labels, starts) in first.items():
        level, _, flip = map(int, key.split("/"))
        chart, at = M["LAB"]["layout"](level, flip)
        panel = {op: [] for op in set(SINGLES) | PAIRS}
        for idx, (_, runs) in starts.items():
            copies = runs | extra[key][idx][1]
            for op, rows in panel.items():
                _, records, _ = copies[op]
                c = M["decode"](chart, labels, records)["C"]
                m = stamps[key][idx][op]
                # The input and all later points use the same local instruments.
                path = tuple(M["forecast"](c, m, k) for k in range(2, 3 + len(op)))
                tail = M["BASE"]["analyze"](
                    bytes.fromhex(records[0]),
                    chart[labels[0]][1],
                    labels[1],
                    at[2045],
                    at[1941],
                    len(op) + 2,
                )
                assert path[-1] == tuple(1 - bit for bit in tail)
                rows.append(path)
        yield panel


def signs(xy):
    x, y = xy
    a, b = 1 - 2 * x, 1 - 2 * y
    return a, b, a * b


def link(panel):
    # Each column is a final sign expanded in the initial orthogonal basis.
    a, b, parity = (1, 0, 0), (0, 1, 0), (0, 0, 1)
    minus_a, minus_b, minus_parity = (-1, 0, 0), (0, -1, 0), (0, 0, -1)
    expected = {
        "F": (minus_b, minus_a, parity),
        "J": (b, a, parity),
        "G": (a, parity, b),
        "T": (minus_b, a, minus_parity),
        "L": (b, minus_a, minus_parity),
    }
    for op in SINGLES:
        source, target = zip(*panel[op], strict=True)
        assert Counter(source) == Counter(target) == Counter(product((0, 1), repeat=2))
        cols = tuple(
            tuple(
                Q(sum(signs(u)[i] * signs(v)[j] for u, v in panel[op]), 4)
                for i in range(3)
            )
            for j in range(3)
        )
        assert cols == expected[op]


def test(panel, menu):
    pairs = [p for op in menu for p in panel[op]]
    triples = [p for u, v in product(menu, repeat=2) for p in panel[u + v]]
    # Compose the measured one-command paths before testing the full histories.
    for u, v in product(menu, repeat=2):
        expected = [(i, j, k) for i, j in panel[u] for t, k in panel[v] if j == t]
        assert Counter(panel[u + v]) == Counter(expected)
    # Compare both adjacent distributions and the reversed paths, including zeros.
    assert Counter(triples) == Counter(t[::-1] for t in triples)
    for j in range(2):
        assert Counter(t[j : j + 2] for t in triples) == Counter(pairs * 2)

    # One two-command interval is measured independently of the single arms.
    # Each active input gives two returns and one move to either other point.
    fixed = (0, 0) if menu == "JG" else (0, 1)
    for src in product((0, 1), repeat=2):
        end = Counter(z for x, _, z in triples if x == src)
        if src == fixed:
            assert end == {src: 4}
        else:
            assert end == {
                z: 1 + (z == src) for z in product((0, 1), repeat=2) if z != fixed
            }

    def value(point):
        x, y = point
        return (1 - 2 * x) * (y if menu == "JG" else 1 - y)

    for power in (1, 2):

        def moment(words, lag):
            products = ((value(w[0]) * value(w[lag])) ** power for w in words)
            return Q(sum(products), len(words))

        # Calibrate exclusively on one-command histories.
        c0, c1 = moment(pairs, 0), moment(pairs, 1)
        assert (c0, c1) == (Q(1, 2), Q(1, 4))
        prediction = c1 * c1 / c0
        actual = moment(triples, 2)
        assert prediction == Q(1, 8)
        assert actual == (prediction if power == 1 else Q(3, 8))
        assert c0 * actual - c1 * c1 == (0 if power == 1 else Q(1, 8))
        assert c1 - actual == (Q(1, 8) if power == 1 else Q(-1, 8))

    # On the active component square values are 1, 0, 1. The isolated value is 0.
    points = tuple(product((0, 1), repeat=2))
    assert value(fixed) == 0
    mean_active = Q(sum(value(z) ** 2 for z in points), 3)
    base = Q(3, 4) * mean_active**2
    assert base + (c0 - base) / 2 == Q(5, 12) != c1
    assert base + (c0 - base) / 4 == actual
    assert base + (c0 - base) / 16 == Q(11, 32)  # forecast only

    def cross(i, j):
        return Q(sum(signs(u)[i] * signs(v)[j] for u, v in pairs), len(pairs))

    assert cross(1, 1) * cross(2, 2) - cross(1, 2) * cross(2, 1) == Q(-1, 4)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    for panel in read():
        link(panel)
        test(panel, "JG")
        test(panel, "FG")
    print("6 panels, 120 one-command and 168 two-command readings.")
    print("Signed lag two 1/8. Squared lag two 3/8. Link determinant -1/4.")
