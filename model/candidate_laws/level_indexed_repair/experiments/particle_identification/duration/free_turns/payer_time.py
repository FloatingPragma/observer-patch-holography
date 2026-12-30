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
    yield from local_passages(chart, books, homes, launch)


def local_passages(chart, books, homes, launch=False):
    """Read each station separately. A withheld receiver can confirm ordinals later."""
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
    def __init__(self, *panels, select=None):
        # Never connect events belonging to different runs. Only delays repeat.
        rows = [r for panel in panels for r in T["circuits"](panel)]
        if select is not None:
            rows = list(select(rows))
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


def original_pulse():
    return C["R"]["load"](C["OLD"].parents[6] / "books.json.gz",
                          "0a15835af179cf282939ae99803bec89581c3a5755d78ac4972697b90672dd9f")


def measure_unit(panel):
    # Consecutive payments at 12, through one intervening payment by 12.
    index = {(a, b): k for a, b, k, _ in panel}
    reply = (12, 27, 2)
    return {index[(27, 12, 4), reply]: 1, index[reply, (27, 12, 5)]: 1}


def calibration():
    original = original_pulse()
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
    assert short.implies(add(measure_unit(panels[1]), R, -1))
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


def compare(chart, books, homes, aim):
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
        compare(chart, books, homes, aim)


def identical_words(panel, chart, books, fit):
    # A path through earlier calibration tickets need not run forward.
    graph = {}
    for a, b, key, _ in panel:
        graph.setdefault(a, []).append((b, key, 1))
        graph.setdefault(b, []).append((a, key, -1))
    contacts = C["entries"](chart, books, 12)
    indices = [i for i, payer in enumerate(contacts) if payer == 27]
    for j, at, turns in ((3, 164, 2), (5, 167, 3), (40, 239, 1)):
        lo, hi = indices[j-1:j+1]
        assert contacts[lo:hi+1] == [27, -5, 5, 27]
        assert 160 + sum(v > 0 for v in contacts[:lo+1]) == at
        start, stop = (27, 12, j), (27, 12, j+1)
        dates = {start: {}}
        queue = [start]
        for u in queue:
            if u == stop:
                break
            for v, key, sign in graph[u]:
                if v not in dates:
                    dates[v] = add(dates[u].copy(), {key: sign})
                    queue.append(v)
        assert fit.implies(add(dates[stop], R, -turns))


def serial():
    data = C["R"]["load"]("serial.json.gz", "1af313026ec02a33eee126ed2b2ac880d62f861e03a93d87fb60eba37d3f715a")
    original = original_pulse()
    chart = {int(k): pair for k, pair in original["roster"].items()}
    extend(chart, data)
    homes = PANEL | {v for u in PANEL for v in chart[u][0]}
    for doors, _ in chart.values():
        doors[:] = [-1 if v == data["sink"] else v for v in doors]
    pulses = [original["panels"]["97"]["source"]] + [row["books"] for row in data["pulses"]]
    assert all(not extra_memory(chart, pulse) for pulse in pulses)
    panels = [list(passages(chart, b, homes)) for b in pulses]
    assert list(map(len, panels)) == [2001, 2661, 2863]
    short = Calibration(*panels[1:])
    full = Calibration(*panels)
    # A retrospective enlargement for the two-pulse fit only.
    larger = homes | {29, 42, 50}
    wide = Calibration(*(passages(chart, b, larger) for b in pulses[1:]))
    assert (len(short.basis), len(full.basis), len(wide.basis)) == (681, 740, 873)
    identical_words(panels[1], chart, pulses[1], full)
    for fit in (short, full, wide):
        assert fit.implies(add(measure_unit(panels[1]), R, -1))
        assert fit.implies(add(corrected_source(((5, 27), 25, 2, 0)), R, -5)) == (fit is full)
        for n, arm in enumerate(ARMS.values(), 4):
            assert fit.implies(add(reference(arm), R, -n)) == (fit is not short or n == 4)

    # Recount grant positions and credit offsets, including every apparatus payment.
    version = {k: v[0] for k, v in data["before"].items()}
    credit = {k: v[1] for k, v in data["before"].items()}
    assert (version["12"], credit["12"]) == (326, 160)

    def advance(books):
        C["tickets"](chart, books)
        for k, tape in books.items():
            raw = bytes.fromhex(tape)
            version[k] += len(raw)
            credit[k] += sum(op >= 3 for op in raw)

    for u, pulse in zip((46, 5), data["pulses"], strict=True):
        assert pulse["buyer"] == u and pulse["cut"] == version[str(u)]
        advance(pulse["books"])
    for row, aim, setup, at, delta, jobs, signature in zip(
        data["launches"], ARMS, (19, 11, 18), (456, 460, 468), (2, 3, 3),
        (1, 1, 2), (C["EARLY"], C["MATCH"], C["LATE"]), strict=True
    ):
        assert row["aim"] == aim and len(row["actions"]) == setup
        paid = {k: bytearray() for k in row["paid"]}
        for (u, n, amount), v in row["actions"]:
            assert n == version[str(u)]+len(paid[str(u)]) and amount == 1
            paid[str(u)].append(chart[u][0].index(v))
            paid[str(v)].append(3+chart[v][1].index(u))
        assert {k: tape.hex() for k, tape in paid.items()} == row["paid"]
        advance(row["paid"])
        assert row["grants"] == [[u, version[str(u)], 1] for u in (12, 46)]
        assert row["clock"] == [credit[k] for k in ("12", "27", "207")]
        assert credit["12"] == at
        word = C["entries"](chart, row["books"], 12)
        # In the early trial an additional receipt from 25 follows the one from 5.
        assert word[:6] == [-27]+signature[:5]
        start = word.index(27)
        stop = word.index(27, start+1)
        assert sum(u > 0 for u in word[:stop+1]) == delta
        assert sum(u < 0 for u in word[start:stop]) == jobs
        compare(chart, row["books"], homes, aim)
        advance(row["books"])


def main():
    chart, homes = calibration()
    launches(chart, homes)
    serial()
    print("Consecutive 27 to 12 payments span 4, 5 and 6 standard returns.")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    main()
