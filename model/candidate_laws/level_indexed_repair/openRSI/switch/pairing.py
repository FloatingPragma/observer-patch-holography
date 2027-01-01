"""Which changes in paired donors can N and the three leaves detect?"""

from collections import Counter, defaultdict
from fractions import Fraction as F
from gzip import decompress
from hashlib import sha256
from itertools import pairwise, product
import json
from pathlib import Path
from runpy import run_path

M = run_path(str(Path(__file__).with_name("memory.py")))
R, P, C, CLOCK = (M[k] for k in ("R", "P", "C", "CLOCK"))
GRID, PAIRS, PREFIX = M["GRID"], P["PAIR"], R["prefix"]
LEAF = "WPZ"
FLAGS = dict(zip(GRID, "WZZPPWPWZ", strict=True))
STEP = dict(zip("NWPZ", [(0, 0), (1, 1), (1, -1), (1, 0)], strict=True))
MODES = ((1, -1, 0, 0), (1, 1, -2, 0))


def shift(x, y):
    return tuple((b - a) % 3 for a, b in zip(x, y, strict=True))


def index(p):
    if "N" in p:
        return 3
    return sum(LEAF.index(d) for d in p) % 3


def rank(data):
    pivots = {}
    for row in data:
        v = list(map(F, row))
        for j in range(len(v)):
            a = v[j]
            if not a:
                continue
            if j not in pivots:
                pivots[j] = [b / a for b in v]
                break
            v = [b - a * c for b, c in zip(v, pivots[j], strict=True)]
    return len(pivots)


def kernel(rows):
    for ((x, _), (d, e)), (_, (y, _)) in rows.items():
        assert shift(x, y) == shift(STEP[e], STEP[d])
    tags = [(d, e, shift(STEP[e], STEP[d])) for d, e in PAIRS]
    matrix = [
        [int(tag[i] == v) for tag in tags]
        for i in range(3)
        for v in {tag[i] for tag in tags}
    ]
    assert len(matrix) == 17 and rank(matrix) == 14
    for f in MODES:
        assert all(
            sum(c * f[index(p)] for c, p in zip(row, PAIRS, strict=True)) == 0
            for row in matrix
        )
    for j in range(3):
        mass = [1 if "N" in p else 3 * int(index(p) == j) for p in PAIRS]
        for row in matrix:
            assert sum(a * b for a, b in zip(row, mass, strict=True)) == sum(row)


def gram(groups, denominator):
    out = [F(0)] * 3
    for cell in groups.values():
        u, v = (sum(f[index(p)] for p in cell) for f in MODES)
        for i, z in enumerate((u * u, u * v, v * v)):
            out[i] += F(z, len(cell) * denominator)
    return tuple(out)


def retained(r):
    return F(6, 16) * r, 0, F(18, 16) * r


def information(rows, measure):
    groups = defaultdict(list)
    for (s, p), (w, (y, c)) in rows.items():
        groups[s, measure(s, w, y, c)].append(p)
    return gram(groups, len(rows))


def instruments(rows):
    assert Counter(FLAGS.values()) == dict.fromkeys(LEAF, 3)
    flagged, together, alone = {}, {}, {}
    for (s, p), (w, (y, _)) in rows.items():
        if p[0] == FLAGS[s[0]]:
            assert flagged.setdefault(s, PREFIX(w, 1)) == PREFIX(w, 1)
        together[s, PREFIX(w, 3), y] = p
        alone[s, PREFIX(w, 7)] = p
    assert len(together) == len(alone) == 288
    by_first = defaultdict(set)
    for (s, p), (w, _) in rows.items():
        by_first[s, p[0]].add(PREFIX(w, 3))
        assert (PREFIX(w, 1) == flagged[s]) == (p[0] == FLAGS[s[0]])
    assert len(by_first) == 72 and all(len(v) == 1 for v in by_first.values())
    assert information(rows, lambda s, w, y, c: y) == retained(0)
    assert information(rows, lambda s, w, y, c: (y, c)) == retained(F(1, 3))
    assert information(
        rows, lambda s, w, y, c: (y, PREFIX(w, 1) == flagged[s])
    ) == retained(F(13, 27))
    left = (0, 0, 0, F(1, 3), F(107, 162), F(143, 162), 1)
    right = (F(26, 27), F(53, 54), 1, 1, 1, 1, 1)
    for k, (u, v) in enumerate(zip(left, right, strict=True), 1):
        assert information(rows, lambda s, w, y, c: PREFIX(w, k)) == retained(u)
        assert information(rows, lambda s, w, y, c: (PREFIX(w, k), y)) == retained(v)

    def inc(w, k):
        return bytes(c for c in w if c >= 3)[:k]

    assert information(rows, lambda s, w, y, c: (inc(w, 8), y)) == retained(F(17, 18))
    assert information(rows, lambda s, w, y, c: (inc(w, 9), y)) == retained(1)
    assert information(rows, lambda s, w, y, c: inc(w, 14)) == (
        F(35, 96),
        -F(1, 288),
        F(947, 864),
    )
    return flagged, together, alone


def one_bit():
    """Maximum trace on each endpoint, even for a bit chosen after seeing it."""
    maxima = {}
    for delta in GRID:
        possible = [p for p in PAIRS if shift(STEP[p[1]], STEP[p[0]]) == delta]
        traces = []
        for bits in product(range(2), repeat=len(possible)):
            groups = defaultdict(list)
            for bit, p in zip(bits, possible, strict=True):
                groups[bit].append(p)
            a, _, b = gram(groups, 16)
            traces.append(a * F(16, 6) + b * F(16, 18))
        maxima[delta] = max(traces)
    assert maxima[(0, 0)] == F(8, 27)
    assert maxima[(0, 1)] == maxima[(0, 2)] == F(1, 3)
    assert sum(maxima.values()) == F(26, 27)


def replay(lab, training, data, code, instruments, tickets, draws):
    flagged, together, alone = instruments
    local = M["read_n"](bytes.fromhex(data["words"][str(M["N"])]), code)
    leaves = M["T"]["windows"](training, lab, data)
    predictions = []
    measured = {}
    for ((s, _), (end, w)), (_, x, y, _, first, _, _) in zip(
        pairwise(local), leaves, strict=True
    ):
        assert s[0] == x and end[0] == y and first == PREFIX(w, 1)
        a = together[s, PREFIX(w, 3), y]
        b = alone[s, PREFIX(w, 7)]
        assert a == b and (first == flagged[s]) == (a[0] == FLAGS[x])
        assert measured.setdefault((s, a), (w, end)) == (w, end)
        predictions.append(a)
    assert len(predictions) == 9 * draws**2 and len(measured) == 288
    assert predictions == list(tickets[1:])
    return measured


def main():
    rows = M["table"]()
    kernel(rows)
    one_bit()
    devices = instruments(rows)
    code = M["decoder"](rows)
    R["panel"]()
    short = json.loads(decompress((CLOCK / "records.json.gz").read_bytes()))
    raw = decompress((CLOCK / "later.json.gz").read_bytes())
    assert sha256(raw).hexdigest() == C["LATER"]
    labs = R["LAB"]["read"]("books.json.gz")
    assert set(labs) == {"5/1", "6/-1"}
    for draws, books in [(16, json.loads(raw)), (48, P["load"]())]:
        for mount, lab in labs.items():
            measured = replay(
                lab, short[mount], books[mount], code, devices, books["pairs"], draws
            )
            assert measured == rows
            instruments(measured)
            print(
                mount,
                9 * draws**2,
                "pairs recovered, first bit 13/27, three with leaves or seven at N suffice",
            )


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    main()
