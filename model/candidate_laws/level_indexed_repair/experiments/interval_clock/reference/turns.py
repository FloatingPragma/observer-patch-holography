"""An independently triggered three-step hand on a complete Level 1 bank."""

from collections import Counter
import gzip
from itertools import combinations, permutations, product
import json
from pathlib import Path
import runpy
import sys

HERE = Path(__file__).resolve().parent
READER = runpy.run_path(str(HERE / "read.py"))


def mount(graph, x):
    payers = graph[x]
    branches = [v for u in payers for v in graph[u] if v != x]
    inside = {x, *payers, *branches}
    assert len(inside) == 10
    options = [[v for v in graph[u] if v in graph and v not in inside] for u in branches]
    endpoints = next(row for row in product(*options) if len(set(row)) == 6)
    return dict(zip(branches, endpoints, strict=True))


def orders(payers):
    for n in range(4):
        for selected in combinations(payers, n):
            yield [selected] if n else []
            if n > 1:
                for order in permutations(selected):
                    yield [(s,) for s in order]


def collect(reverse):
    import numpy as np
    from dataclasses import replace
    lab = runpy.run_path(str(HERE / "acquire.py"))
    ring = READER["load"]()["ring"]
    data = {}
    for priority in (False, True):
        base = lab["prepare"](1, placement=1, seed=1477, stock=1, reverse_priority=priority)
        roster = {int(u): [base.near[u].tolist(), base.priority[u].tolist()]
                  for u in np.flatnonzero(base.active)}
        graph = {u: a for u, (a, b) in roster.items()}
        cases = []
        for x in ring:
            ends = mount(graph, x)
            stock = np.zeros_like(base.stock)
            stock[[x, *graph[x]]] = 1
            for phase in range(3):
                hand = np.zeros_like(base.hand)
                hand[x] = phase
                for u in graph[x]:
                    hand[u] = (graph[u].index(x)+1) % 3
                for v, w in ends.items():
                    hand[v] = graph[v].index(w)
                blank = lab["Settlement"](replace(base, stock=stock, hand=hand,
                                                  mask=np.zeros_like(base.mask))).advance()
                assert blank.settled and not (blank.debit + blank.credit).any()
                for order in orders(graph[x]):
                    batches = [[x], *(list(group)*3 for group in order), [x]]
                    bank = lab["reserve"](blank, [v for batch in batches for v in batch])
                    frames = []
                    for grants in batches:
                        start = bank.debit + bank.credit
                        lab["advance_reserved"](bank, grants, reverse=reverse)
                        assert bank.settled
                        frames.append([[int(u), bank.words(u)[start[u]:].tobytes().hex()]
                                       for u in np.flatnonzero(start != bank.debit + bank.credit)])
                    cases.append([x, phase, order, frames])
        data[int(priority)] = dict(roster=roster, cases=cases)
    return dict(law=lab["VERSION"], level=1, placement=1, seed=1477, data=data)


def payments(frame, roster):
    """Match both directions by endpoint and contact ordinal."""
    sends, receives = Counter(), Counter()
    words = {}
    for u, raw in frame:
        assert u not in words
        words[u] = bytes.fromhex(raw)
        for b in words[u]:
            assert b < 6
            if b < 3:
                sends[u, roster[u][0][b]] += 1
            else:
                receives[roster[u][1][b-3], u] += 1
    assert sends == receives
    return words, sends


def check():
    data = json.loads(gzip.decompress((HERE / "turns.json.gz").read_bytes()))
    assert (data["law"], data["level"], data["placement"], data["seed"]) == (
        "level_indexed_repair/0.1", 1, 1, 1477)
    ring = READER["load"]()["ring"]
    expected, tally, contacts = {}, Counter(), 0
    assert sorted(data["data"]) == ["0", "1"]
    for row in data["data"].values():
        roster = {int(u): entry for u, entry in row["roster"].items()}
        graph = {u: a for u, (a, b) in roster.items()}
        menu = ((x, p, w) for x in ring for p in range(3) for w in orders(graph[x]))
        for (x, p, w), (u, start, order, frames) in zip(menu, row["cases"], strict=True):
            assert (x, p, w) == (u, start, list(map(tuple, order)))
            assert len(frames) == len(order)+2
            words, counts = zip(*(payments(f, roster) for f in frames), strict=True)
            assert len(words[0][x]) == 1
            calibration = words[0][x][0]
            assert calibration == p
            for group, notes in zip(order, words[1:-1], strict=True):
                payers = [roster[x][1][b-3] for b in notes[x] if b >= 3]
                assert sorted(payers) == sorted(group)
                assert [b >= 3 for b in notes[x]] == [True]*len(group)+[False]*len(group)
            incoming = tuple(sorted(v for group in order for v in group))
            final = words[-1][x]
            assert len(final) == 1 and final[0] == (calibration+1+len(incoming)) % 3
            # Every payee used as a readout must have the matching ticket.
            assert counts[-1][x, graph[x][final[0]]] == 1
            total = sum(counts, Counter())
            assert total == expected.setdefault((x, calibration, incoming), total)
            tally[len(incoming)] += 1
            contacts += total.total()
    assert len(expected) == 144
    return tally, contacts


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"], ["--native"]):
        raise SystemExit("Enable assertions. Use --record only for a new archive.")
    if sys.argv[1:]:
        raw = json.dumps(collect("--native" in sys.argv),
                         sort_keys=True, separators=(",", ":")).encode()
        target = HERE / "turns.json.gz"
        if "--record" in sys.argv:
            with target.open("xb") as f:
                f.write(gzip.compress(raw, mtime=0))
        assert raw == gzip.decompress(target.read_bytes())
    print(check())
