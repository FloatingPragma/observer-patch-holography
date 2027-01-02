"""Which issue first carried the news to 18, 35 and 52?"""

from pathlib import Path
from runpy import run_path
from collections import Counter
from graphlib import TopologicalSorter

HERE = Path(__file__).resolve().parent
W = run_path(str(HERE / "window.py"))
F = run_path(str(HERE / "receipts.py"))
R = F["R"]


def issued(books, roster, sink, readers=None):
    edges = TopologicalSorter()
    sends, receipts, input_count, output_count = {}, {}, {}, {}
    for u, tape in books.items():
        count = Counter()
        for i, op in enumerate(tape):
            v = roster[u][op >= 3][op % 3]
            event = (u, i)
            edges.add(event)
            if i:
                edges.add(event, (u, i - 1))
            count[op] += 1
            input_count[event] = sum(count[x] for x in (3, 4, 5))
            output_count[event] = i + 1 - input_count[event]
            if v == sink:
                continue
            a, b = (u, v) if op < 3 else (v, u)
            ledger = sends if op < 3 else receipts
            key = a, b, count[op]
            assert key not in ledger
            ledger[key] = event
    assert sends.keys() == receipts.keys()
    incoming = {receipts[k]: v for k, v in sends.items()}
    for b, a in incoming.items():
        edges.add(b, a)
    if readers is None:
        readers = {0, 18, 56, 42, 16, 33}
    known = {}
    out = {}
    paid = {}
    for event in edges.static_order():
        u, i = event
        row = known[(u, i - 1)].copy() if i else dict.fromkeys(readers, (0, 0))
        if event in incoming:
            prior = known[incoming[event]]
            for peer in readers:
                row[peer] = max(prior[peer], row[peer])
            if u in (7, 16, 18, 35, 52):
                key = u, input_count[event]
                out[key] = row
                sender = incoming[event]
                paid[key] = (sender[0], output_count[sender])
        elif u in readers:
            row[u] = (output_count[event], input_count[event])
        known[event] = row
    return out, paid


def check():
    windows = R["Z"]["load"]("at35.json.gz", W["DIGEST"])
    frames = R["Z"]["load"]("receipts.json.gz", F["DIGEST"])
    for label, prefix, roster, sink, cases, _ in R["load"]():
        direct = label == R["B"]
        before = R["C"]["joined"](prefix, [])
        origin = (149, 148) if direct else (146, 145)
        via = (64, 64) if direct else (62, 62)
        assert all(
            sum(op < 3 for op in before[h]) >= idx
            for h, idx in [(0, origin[0]), (42, via[0]), (33, 50)]
        )
        assert sum(op >= 3 for op in before[18]) == (55 if direct else 53)
        assert sum(op < 3 for op in before[7]) == (97 if direct else 94)
        for u, case in cases.items():
            w = R["C"]["joined"](prefix, [case["books"]])
            out, paid = issued(w, roster, sink)
            for home, panel, peers in ((35, windows, W["PEERS"]), (52, frames, [33])):
                for v in peers:
                    marks = panel[label][str(u)][f"{home}/{v}"]
                    assert len(marks) == sum(op >= 3 for op in w[home])
                    assert all(
                        out[home, i][v][1] == value for i, value in enumerate(marks, 1)
                    )
            for v, row in {
                0: [(143, 142)] * 2 + [origin],
                42: [(61, 61)] * 2 + [via],
                18: [(54, 53)] * 2 + [(57, 56)],
                56: [(21, 21), (24, 24), (24, 24)],
            }.items():
                assert [out[35, k][v] for k in (37, 38, 39)] == row

            assert paid[7, 94] == (0, 146)
            assert paid[7, 95] == ((0, 149) if direct else (18, 56))
            assert paid[7, 96] == (16, 82)
            first = 54 if direct else 56
            assert paid[18, first] == (7, 96)
            assert paid[18, 110 - first] == (35, 38)
            assert paid[35, 39] == (18, 57)
            for v, mark in ((0, origin), (42, via)):
                assert next(k for k in range(1, 57) if out[18, k][v] >= mark) == first
                assert all(
                    out[key][v] == mark
                    for key in [
                        (7, 94 + int(direct)),
                        (7, 96),
                        (18, first),
                        (18, 56),
                        (35, 39),
                    ]
                )
            if u == 52:
                end = 50 if direct else 49
                assert [out[7, k][33][0] for k in (94, 95, 96)] == [
                    46,
                    50 if direct else 48,
                    end,
                ]
                assert paid[52, 35] == (35, 39) and paid[52, 36] == (33, 51)
                assert all(
                    out[key][33] == (end, end)
                    for key in [(18, first), (18, 56), (35, 39), (52, 35)]
                )
                assert out[52, 36][33] == (51, 51)
        print(
            label,
            "last issue from 0",
            origin[0],
            "first reaches 18 at",
            first,
            "before grant" if direct else "during grant",
        )


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    check()
