"""Calibrate between individual matched payments without giving an intake one date."""

from collections import Counter
from itertools import groupby
from math import gcd
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
T = run_path(str(HERE / "source_time.py"))
C = T["C"]
add = T["add"]
# R consists of two opposite single-payer rebounds on the bond between 5 and 12.
R = {(5, 12, (5,), 5, 1, 0): 1, (12, 5, (12,), 12, 1, 0): 1}
ARMS = {
    27: [27, 44, 27, 46, 71, 46, 31, 46, 27, 12],
    69: [27, 44, 69, 44, 27, 46, 71, 46, 31, 46, 27, 12],
    67: [27, 44, 67, 44, 69, 44, 27, 46, 71, 46, 31, 46, 27, 12],
}
PANEL = set(T["SOURCE"] + T["ARMS"][69])


def passages(chart, books, homes, launch=False):
    """Vertex (i,j,n) is payment number n on i to j. Include all payers in S."""
    C["tickets"](chart, books)
    for k, tape in books.items():
        u = int(k)
        if u not in homes:
            continue
        doors, priority = chart[u]
        ins, outs = Counter(), Counter()
        n = 0
        for credit, group in groupby(bytes.fromhex(tape), lambda op: op >= 3):
            block = list(group)
            if credit:
                n += 1
                payers = tuple(priority[op-3] for op in block)
                if n > 1 or launch:
                    assert block == sorted(set(block))
                ins.update(payers)
                continue
            for slot, op in enumerate(block):
                v = doors[op]
                outs[v] += 1
                if n <= int(not launch) or slot >= 3 or v not in homes:
                    continue
                for p in payers:
                    if p in homes:
                        term = (p, u, payers, v, min(3, len(block)), slot)
                        yield (p, u, ins[p]), (u, v, outs[v]), term, payers


def reduce_row(row, basis):
    """Clear pivots over the rationals using only integer operations."""
    while row and (k := max(row)) in basis:
        a, b = row[k], basis[k][k]
        g = gcd(a, b)
        if b != g:
            row = {e: x*(b//g) for e, x in row.items()}
        add(row, basis[k], -a//g)
        if b != g and (d := gcd(*row.values())) > 1:
            row = {e: x//d for e, x in row.items()}
    return row


class Calibration:
    def __init__(self, *panels):
        # Never connect events belonging to different runs. Only delays repeat.
        rows = [r for panel in panels for r in T["circuits"](panel)]
        counts = Counter(k for row in rows for k in row)
        # Clear rare terms first to keep the rows sparse.
        self.keys = {k: i for i, k in enumerate(sorted(counts, key=lambda x: (-counts[x], x)))}
        self.basis = {}
        for row in sorted(rows, key=len):
            if line := reduce_row(self.encode(row), self.basis):
                self.basis[max(line)] = line

    def encode(self, row):
        return {self.keys[e]: n for e, n in row.items()}

    def implies(self, row):
        return self.keys.keys() >= row.keys() and not reduce_row(self.encode(row), self.basis)


def through(path):
    row = Counter()
    for p, u, v in zip(path, path[1:], path[2:]):
        row[p, u, (p,), v, 1, 0] += 1
    return dict(row)


def reference(path):
    row = through(path)
    # Back along the first issue and forward along the second, both
    # measured from the incoming payment by 12, without tying issue dates.
    row[12, 27, (12, 46), 12, 2, 0] = -1
    row[12, 27, (12, 46), 44, 2, 1] = 1
    return row


def corrected_source(suffix):
    row = through(T["SOURCE"])
    # Subtract date(5 to 12) - date(27 to 12) observed via one shared exit.
    row[5, 12, *suffix] = 1
    row[27, 12, *suffix] = -1
    return row


def extra_memory(chart, books):
    groups = [tuple(chart[27][1][i-3] for i in g)
              for credit, g in groupby(bytes.fromhex(books["27"]), lambda i: i >= 3)
              if credit]
    return [i for i in range(len(groups)) if groups[i:i+3] == [(12, 46), (44,), (46,)]]


def extend(chart, data):
    assert data["sink"] == 6452
    for u, pair in data["chart"].items():
        assert chart.setdefault(int(u), pair) == pair


def calibration():
    original = C["R"]["load"](C["OLD"].parents[6] / "books.json.gz",
                              "0a15835af179cf282939ae99803bec89581c3a5755d78ac4972697b90672dd9f")
    pulse = C["R"]["load"]("payer_pulses.json.gz",
                          "86fe60855ffdbcb498d215d452834b154229216c5741fb265d5d10d22ae92ef0")
    chart = {int(k): pair for k, pair in original["roster"].items()}
    extend(chart, pulse)
    homes = PANEL | {v for u in PANEL for v in chart[u][0]}
    assert len(homes) == 23
    for doors, _ in chart.values():
        doors[:] = [-1 if v == 6452 else v for v in doors]
    records = pulse["records"]
    assert records["46"]["grant"] == [46, 178, 97] and records["5"]["grant"] == [5, 420, 97]
    books = [original["panels"]["97"]["source"], records["46"]["books"], records["5"]["books"]]
    assert all(not extra_memory(chart, b) for b in books)
    panels = [list(passages(chart, b, homes)) for b in books]
    assert list(map(len, panels)) == [2001, 2661, 2639]
    short = Calibration(*panels[1:])
    assert (len(short.keys), len(short.basis)) == (864, 683)
    for n, arm in enumerate(ARMS.values(), 4):
        assert short.implies(add(reference(arm), R, -n))
    # Every test below is about these retained equations alone.
    for panel in panels[1:]:
        assert not Calibration(panel).implies(add(reference(ARMS[69]), R, -5))
    full = Calibration(*panels)
    assert (len(full.keys), len(full.basis)) == (899, 728)
    common = {term[2:] for panel in panels for _, _, term, _ in panel
              if term[1] == 12 and {5, 27} <= set(term[2])}
    assert len(common) == 15
    missing = {((5, 25, 27), exit_, 3, slot) for slot, exit_ in enumerate((27, 5, 25))}
    for setting in common:
        eq = add(corrected_source(setting), R, -5)
        assert full.implies(eq) == (setting not in missing)
        assert not short.implies(eq)
    assert not full.implies(add(through(T["SOURCE"]), R, -5))
    return chart, homes


def trace(live, first, path):
    """Trace one path by payments at both ends. No matching of indistinct stock."""
    start = first
    terms = {}
    for u, v in zip(path, path[1:]):
        assert start[1] == u
        (end, key), = [(b, k) for a, b, k, _ in live if a == start and b[:2] == (u, v)]
        add(terms, {key: 1})
        start = end
    return start, terms


def launches(chart, homes):
    data = C["R"]["load"]("payer_launch.json.gz",
                         "1d686e1f92b3c31aa879782822089a32957fd53a4438d176b638a16927f6ca31")
    extend(chart, data)
    source = C["R"]["load"](C["OLD"] / "books.json.gz",
                           "1b866acd06789f07675babac1b8bc92810d663d87589d4cbf7885a428c80637e")["source"]
    route = C["R"]["follow"](chart, source, 27)
    for aim, prefix, total, word in ((27, 13, 295, C["EARLY"]), (69, 32, 189, C["MATCH"]),
                                     (67, 23, 209, C["LATE"])):
        one, two = (data["cases"][f"{aim}/{dose}"] for dose in (1, 2))
        assert one["paid"] == two["paid"] and one["actions"] == two["actions"]
        assert one["grants"] == [[12, 328, 1]]
        assert two["grants"] == one["grants"] + [[46, 179, 1]]
        assert one["credits"] == two["credits"] == [160, 110 + (aim == 67), 0]
        paid = Counter((u, v) for (u, _, amount), v in one["actions"] if amount == 1)
        assert sum(paid.values()) == len(one["actions"]) == {27: 6, 69: 5, 67: 7}[aim]
        assert paid == {k: len(v) for k, v in C["tickets"](chart, one["paid"]).items()}
        assert C["R"]["follow"](chart, one["books"], 12) == [12]+route
        books = two["books"]
        index = C["tickets"](chart, books)
        assert C["preserve"](index, route) == prefix and sum(map(len, index.values())) == total
        assert C["entries"](chart, books, 207) == [162]
        assert C["entries"](chart, books, 12)[:7] == [-27]+word
        assert extra_memory(chart, books) == [0]
        live = list(passages(chart, books, homes, launch=True))
        root = (12, 27, 1)
        first, direct = trace(live, root, [27, 12])
        later, branch = trace(live, root, ARMS[aim])
        assert first == (27, 12, 1) and later == (27, 12, 2)
        assert add(branch, direct, -1) == reference(ARMS[aim])
        other, account = trace(live, first, T["SOURCE"][1:])
        assert other == (5, 12, 1) and account == through(T["SOURCE"])
        if aim == 69:
            a, part = trace(live, other, [12, 25])
            b, second = trace(live, later, [12, 25])
            assert a == b == (12, 25, 1)
            assert add(add(account, part), second, -1) == corrected_source(((5, 27), 25, 2, 0))


def main():
    chart, homes = calibration()
    launches(chart, homes)
    print("Consecutive 27 to 12 payments span 4, 5 and 6 standard returns.")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    main()
