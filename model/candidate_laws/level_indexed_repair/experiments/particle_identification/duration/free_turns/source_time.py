"""What the 97-grant opening fixes before the two-arm comparison is purchased."""

from collections import defaultdict
from fractions import Fraction
from itertools import groupby
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
C = run_path(str(HERE / "source_check.py"))
SOURCE = [27, 12, 5, 0, 7, 0, 3, 10, 3, 0, 5, 12]
ARMS = {
    44: [27, 44, 27, 46, 27, 12],
    69: [27, 44, 69, 96, 71, 96, 69, 44, 27, 46, 27, 12],
    98: [27, 44, 69, 98, 69, 96, 71, 96, 69, 44, 27, 46, 27, 12],
}


def passages(books, chart, launch=False):
    """Match all ordinals first. Never join over an omitted early contact."""
    sent, arrived = defaultdict(list), defaultdict(list)
    for k, tape in books.items():
        u = int(k)
        out, inc = chart[u]
        n, payers = 0, ()
        for receipt, group in groupby(bytes.fromhex(tape), key=lambda op: op >= 3):
            block = list(group)
            if receipt:
                n += 1
                payers = tuple(inc[op-3] for op in block)
                for v in payers:
                    arrived[v, u].append((u, n))
                if n > 1 or launch:
                    assert block == sorted(set(block))
                continue
            if launch:
                assert len(block) <= 2
                if not n:
                    assert u == 27 and [out[i] for i in block] == [12, 44]
                else:
                    assert len(block) == len(payers)
            for j, op in enumerate(block):
                v = out[op]
                width = len(payers) if n else 2
                signature = (u, v, width, min(3, len(block)), j)
                sent[u, v].append(((u, n), signature, payers))
    assert sent.keys() == arrived.keys()
    for e, entries in sent.items():
        for (start, term, payers), end in zip(entries, arrived[e], strict=True):
            if launch or (min(start[1], end[1]) > 1 and term[-1] < 3):
                yield start, end, term, payers


def add(row, other, scale=1):
    for k, x in other.items():
        row[k] = row.get(k, 0) + scale*x
        if not row[k]:
            del row[k]
    return row


def residual(row, basis):
    while row and (k := max(row)) in basis:
        add(row, basis[k], -row[k])
    return row


def circuits(edges, fixed=False):
    """Express dates relative to each component root. Extra edges give exact equations."""
    graph = defaultdict(list)
    for a, b, delay, _ in edges:
        term = delay[:2] if fixed else delay
        graph[a].append((b, term, 1))
        graph[b].append((a, term, -1))
    dates = {}
    for root in graph:
        if root in dates:
            continue
        queue = [root]
        dates[root] = {}
        for u in queue:
            for v, term, sign in graph[u]:
                row = add(dates[u].copy(), {term: sign})
                if v not in dates:
                    dates[v] = row
                    queue.append(v)
                    continue
                if sign == 1 and add(row, dates[v], -1):
                    # Equal positive delays witness consistency of the loop equations.
                    assert sum(row.values()) == 0
                    yield row


def eliminate(edges, fixed=False):
    basis = {}
    for row in circuits(edges, fixed):
        if residual(row, basis):
            k = max(row)
            basis[k] = {e: Fraction(x, row[k]) for e, x in row.items()}
    return basis


def unit(u, v):
    return u, v, 1, 1, 0


def loop(u, v):
    return {unit(u, v): 1, unit(v, u): 1}


def price(path, slot):
    row = {(27, path[1], 2, 2, slot): 1}
    for u, v in zip(path[1:], path[2:]):
        add(row, {unit(u, v): 1})
    return row


def inside(edges, chosen):
    return [edge for edge in edges if edge[0][0] in chosen and edge[1][0] in chosen]


def local_control(edges):
    homes = set(SOURCE + ARMS[69])
    assert len(homes) == 12
    panel = inside(edges, homes)
    base = eliminate(panel, fixed=True)
    assert (len(panel), len(base)) == (735, 11)
    change = add(price(SOURCE, 0), price(ARMS[69], 1), -1)
    fixed = {}
    for k, v in change.items():
        add(fixed, {k[:2]: v})
    # This one directed passage is free in the restricted system.
    assert fixed[96, 71] == -1 and all((96, 71) not in r for r in base.values())
    assert residual(fixed.copy(), base)
    extra = inside(edges, homes | {100})
    enlarged = eliminate(extra, fixed=True)
    assert (len(extra), len(enlarged)) == (761, 13)
    assert not residual(fixed, enlarged)


def calibrate(edges):
    base = eliminate(edges)
    standard = loop(5, 12)
    assert len(base) == 267
    links = set()
    for path in [SOURCE, *ARMS.values()]:
        links.update(tuple(sorted((u, v))) for u, v in zip(path, path[1:]))
    for u, v in links:
        assert not residual(add(loop(u, v), standard, -1), base)
    for slot, v in enumerate([12, 44]):
        assert not residual({(27, v, 2, 2, slot): 1, unit(27, v): -1}, base)
    for path, slot, count in [(SOURCE, 0, 5), (ARMS[44], 1, 2),
                              (ARMS[69], 1, 5), (ARMS[98], 1, 6)]:
        row = price(path, slot)
        add(row, {unit(27, 12): -1})
        assert not residual(add(row, standard, -count), base)
    # The early control returns through 25 and meets the source at 10.
    via25 = price(ARMS[44]+[25, 10], 1)
    assert not residual(add(via25, price(SOURCE[:8], 0), -1), base)
    assert not residual({(10, 3, 2, 2, 0): 1, unit(10, 3): -1}, base)
    # A clock allowed to distinguish the preceding payer has untested settings.
    contexts = {(payers, key) for _, _, key, payers in edges}
    assert ((12,), unit(5, 0)) not in contexts
    assert ((27,), unit(46, 27)) not in contexts
    assert len(links) == 12
    return len(links)


def check_release(row, chart, dest, comparison):
    # For each arm walk the actual paired, immediate tickets, starting at
    # a different launch slot. At a shared intake trace only the issue slot.
    edges = list(passages(row["books"], chart, launch=True))
    outgoing = {(a, key[-1]): (b, key) for a, b, key, _ in edges}
    assert len(outgoing) == len(edges)

    def follow(path, slot):
        start = (27, 0)
        for i, (u, v) in enumerate(zip(path, path[1:])):
            start, key = outgoing[start, slot if i == 0 else 0]
            if dest == 44 and (u, v) == (10, 3):
                assert key == (10, 3, 2, 2, 0)
            else:
                assert key == (unit(u, v) if i else (u, v, 2, 2, slot))
            if i == 0 and not slot:
                assert start == (12, 1)
        return start

    if dest == 44:
        assert follow(ARMS[44]+[25, 10], 1) == follow(SOURCE[:8], 0) == (10, 1)
    actual = follow(ARMS[dest], 1)
    target = follow(SOURCE, 0)
    assert actual[0] == target[0] == 12
    assert actual[1]-target[1] == comparison


def opening():
    data = C["R"]["load"](C["OLD"].parents[6] / "books.json.gz",
                         "0a15835af179cf282939ae99803bec89581c3a5755d78ac4972697b90672dd9f")
    chart = {int(k): row for k, row in data["roster"].items()}
    words = data["panels"]["97"]["source"]
    edges = list(passages(words, chart))
    assert len(words) == 152 and len(edges) == 2953
    return chart, edges


def main():
    chart, edges = opening()
    local_control(edges)
    print("Round trips in one common unit", calibrate(edges))
    moved = C["R"]["load"]("move.json.gz", "061dcd8d87d6f43fe3f807d28224cd3442d96e8e88d372ba24b3798800b3c451")
    for u, pair in moved["chart"].items():
        assert chart.setdefault(int(u), pair) == pair
    for dest, sign in ((44, -1), (69, 0), (98, 1)):
        check_release(moved["cases"][f"{dest}/2"], chart, dest, sign)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    main()
