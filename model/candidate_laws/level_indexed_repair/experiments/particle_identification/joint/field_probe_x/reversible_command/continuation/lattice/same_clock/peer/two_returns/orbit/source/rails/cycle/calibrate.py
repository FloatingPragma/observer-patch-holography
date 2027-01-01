"""Reconstruct what the two readers can distinguish, in exact counts."""

from collections import Counter
from itertools import product
from math import prod
from pathlib import Path
from runpy import run_path

C = run_path(str(Path(__file__).with_name("check.py")))
rotate = C["rotate"]
LABELS = ["".join(bits) for bits in product("01", repeat=4)]
POLES = {
    (1, 0, 0): ("0001", "0010", "1101", "1110"),
    (0, 0, 1): ("0000", "1111", "0101", "1010"),
    (0, 0, -1): ("0011", "1100", "0110", "1001"),
}
for i, xyz in enumerate(((0, -1, 0), (-1, 0, 0), (0, 1, 0)), 1):
    POLES[xyz] = tuple(rotate(t, i) for t in POLES[1, 0, 0])

TEN = ("0000", "0001", "0001", "0010", "0111", "1010", "1101", "1101", "1110", "1110")


def signs(t):
    return tuple(1 - 2 * int(b) for b in t)


def compare(level):
    results = C["audit"](level, C["load"]("early", "early")[str(level)])
    lab = C["load"]("extra" + str(level), "extra" + str(level))
    chart = {int(k): v for k, v in lab["cells"].items()}
    assert lab["level"] == level and len(lab["rows"]) == 256
    path = lab["path"]
    assert [path[0], path[-1]] == [lab["outputs"][3], lab["outputs"][2]]
    assert all(v in chart[u][1] for u, v in zip(path, path[1:]))
    read = {}
    records = {}
    for (t, w, q), ((x, y, _), books) in results.items():
        assert read.setdefault(books[4], (x, y)) == (x, y)
    assert len(read) == 4
    if level == 202:
        assert {bits: page for (_, page), bits in read.items()} == {
            (3, 3): (3667, 1),
            (3, 7): (3476, 1),
            (7, 3): (3659, 1),
            (7, 7): None,
        }
        assert [
            results["1100", "1" * k + "0" * (4 - k), 1][1][0][0].hex() for k in range(5)
        ] == ["3b3c3a", "3b1c3a", "1b1c1a", "1b3c3a", "3b3c3a"]
    prices = None
    for t, w in product(LABELS, repeat=2):
        row = lab["rows"][t + w + "3"]
        _, books, payments = C["replay"](lab, chart, t, w, 3, row)
        if prices is None:
            prices = payments
        assert prices == payments
        for h in (0, 4):
            assert books[h] == results[t, w, 1][1][h]
        third = books[2][0]
        other = 1 if third[0] // 8 == third[1] // 8 else -1
        x, y = read[books[4]]
        records[t, w] = books[4], other
        z = signs(rotate(t, w.count("1")))
        assert (5 - x) // 2 == z[0] and (5 - y) // 2 == z[1]
        assert other == z[2] * z[3]
    print(level, "extra report", lab["outputs"][2], prices.total(), "payments")
    # Single reader. Forecast both ordered signs and the whole page from each pole.
    for (x, y, z), panel in list(POLES.items()) + [((6, 2, 2), TEN)]:
        n = len(panel)
        if n == 4:
            x, y, z = n * x, n * y, n * z
        for w in LABELS:
            k = w.count("1") % 4
            for q in (1, 2):
                counts = Counter(read[results[t, w, q][1][4]] for t in panel)
                agreement = (x, y, -x, -y)[k] if q == 1 else z
                for i, j in product((3, 7), repeat=2):
                    assert 4 * counts[i, j] == n + (agreement if i == j else -agreement)
    odd = POLES[1, 0, 0] + POLES[-1, 0, 0]
    even = POLES[0, 0, 1] + POLES[0, 0, -1]
    assert sorted(odd + even) == LABELS
    for w in LABELS:
        for q in (1, 2):
            assert Counter(results[t, w, q][1][4] for t in even) == Counter(
                results[t, w, q][1][4] for t in odd
            )
        assert {records[t, w] for t in even}.isdisjoint({records[t, w] for t in odd})
        for t in LABELS:
            book, other = records[t, w]
            x, y = read[book]
            assert (1 if x == y else -1) * other == (-1 if t in odd else 1)
    # The ten-ticket example and its vertex mixture have the same parity
    # frequency as well as identical single-reader statistics.
    mix = 3 * POLES[1, 0, 0] + POLES[0, 1, 0] + POLES[0, 0, 1]
    for w in LABELS:
        for q in (1, 2):
            assert Counter(results[t, w, q][1][4] for t in 2 * TEN) == Counter(
                results[t, w, q][1][4] for t in mix
            )
        for panel in (2 * TEN, mix):
            assert sum(1 for t in panel if t in even) == 4
        left = Counter(records[t, w] for t in 2 * TEN)
        right = Counter(records[t, w] for t in mix)
        assert (left - right).total() == (right - left).total() == 4
        if w == "0000":
            assert (
                sum(
                    n
                    for (book, other), n in left.items()
                    if read[book] == (3, 3) and other == 1
                )
                == 2
            )
            assert (
                sum(
                    n
                    for (book, other), n in right.items()
                    if read[book] == (3, 3) and other == 1
                )
                == 1
            )
    # From the question menu recover each product of a subset of the four signs.
    # One character per subset is a basis for arbitrary mixtures of the tickets.
    columns = set()
    for k in range(4):
        w = "1" * k + "0" * (4 - k)
        for q in (1, 2):
            observed = []
            for t in LABELS:
                a, b = read[results[t, w, q][1][4]]
                values = ((5 - a) // 2, (5 - b) // 2)
                if q == 1:
                    values += (records[t, w][1],)
                observed.append(values)
            for selected in product((0, 1), repeat=len(values)):
                columns.add(
                    tuple(
                        prod(v for v, m in zip(row, selected, strict=True) if m)
                        for row in observed
                    )
                )
    assert columns == {
        tuple(
            prod(v for v, m in zip(signs(t), s, strict=True) if m == "1")
            for t in LABELS
        )
        for s in LABELS
    }
    assert len(columns) == 16
    print(level, "six poles, ten tickets, disjoint centres, 16 moments", flush=True)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    for level in (202, 4, 5):
        compare(level)
