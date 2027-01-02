"""Verify the balanced paths at the same first payer. See PAYER_TRANSFER.md."""

from collections import Counter, defaultdict
from itertools import pairwise, product
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
T = run_path(str(HERE / "payer_transfer.py"))
A = T["A"]
Y, B = T["Y"], T["B"]
M = A["M"]
LOAD = run_path(str(HERE / "first_response.py"))["load"]
DIGEST = "54440dc58db3cefbaedde7dd7d12c119a74c8c4f72d74cd295b88d4457b062bf"


def prefix(links, start, p, e, rev):
    notes = defaultdict(list)
    sides = dict(start)
    for src, dst in pairwise(p):
        slots = sorted([v for v in links[dst] if v in links], reverse=rev)
        assert links[src][sides[src]] == dst
        notes[src].append(248 + sides[src])
        sides[src] = (sides[src] + 1) % 3
        notes[dst].append(251 + slots.index(src))
        if src == B:
            for _ in range(e):
                assert links[src][sides[src]] not in links
                notes[src].append(248 + sides[src])
                sides[src] = (sides[src] + 1) % 3
    return [[u, bytes(w).hex()] for u, w in sorted(notes.items())]


def setup():
    _, links, hand, book, *_ = A["data"]()
    start = {u: (hand[u] + sum(row[:3])) % 3 for u, row in book.items()}
    prime, changes = T["walk"](links, start, 5626)
    assert len(prime) == 132 and Y not in changes and B not in changes
    assert [sum(book[u][3:]) for u in (Y, B)] == [69, 23]
    return links, start | changes, prime


def read():
    links, start, prime = setup()
    panels = LOAD("twelve.json.gz", DIGEST)
    assert len(panels) == 2
    refs = {}
    orders = {}
    for rev, (primer, echoes, tests) in enumerate(panels):
        assert prime == primer and len(echoes) == 11
        expected = (
            (u, k, d)
            for u in A["CENTRES"]
            for k, d in A["E"]["grants"](u, links, start)
        )
        for row, (u, kind, amount) in zip(echoes, expected, strict=True):
            assert row[:3] == [u, kind, list(amount.values())]
            assert row[3:] == M["R"]["E"]["predict"](links, start, u, amount, rev)
            slots = sorted(links[u], reverse=bool(rev))
            reply = [slots[q - 251] for q in bytes.fromhex(row[3])[3:-1]]
            assert set(reply) == set(slots) if kind != "withhold" else len(reply) == 2
            if rev:
                assert orders[u, kind] == reply[::-1]
            else:
                orders[u, kind] = reply
        local = set()
        cases = product(A["TRIALS"], range(3), (False, True))
        for record, ((h, j), e, paid) in zip(tests, cases, strict=True):
            assert record[:4] == [h, j, e, paid]
            route, inputs, before, after = record[4:]
            p, notes = M["chain"](links, start, h, e, bool(rev))
            pos = M["visits"](p)[j - 1]
            assert route == p[: pos + 1] and [v[0] for v in inputs] == route[:-1]
            assert all(len(z) == 14 and z[1] == 31 for z in inputs)
            assert before == prefix(links, start, route, e, bool(rev))
            arrival = [z for z, w in zip(inputs, route[1:], strict=True) if w == Y]
            assert [z[0] for z in arrival][:3] == [5873, 5873, B]
            local.add((dict(before)[Y][:10], tuple(map(tuple, arrival[:3]))))
            M["S"]["fit"](refs, (rev, h, e), arrival)
            leg = route[route.index(Y) :]
            a = [Y, 5873, 5632, 5873, 6114]
            if h == 5873:
                a.extend([5873, Y, B, Y, 5877, 5636, 5877, Y])
            else:
                a.extend([5869, 6114, 6365, 6114, 5873, Y, B, Y])
            assert a == leg and len(leg) == 13
            weights = Counter(pairwise(leg))
            assert all(
                weights[u, v] == weights[v, u]
                and (u in A["CENTRES"] or v in A["CENTRES"])
                for u, v in weights
            )
            helper = M["A"]["A"]["helper"](links, h, j)
            if not paid:
                assert after == [bytes(notes[w]).hex() for w in (Y, B, helper)]
                continue
            _, actual = M["S"]["replay_closed"](links, start, p, pos, helper, e, rev)
            assert actual == after
            line = bytes.fromhex(after[0])
            begin = 2 * j + 1
            end = next(t for t in range(begin, len(line)) if line[t] < 251)
            slots = sorted(links[Y], reverse=bool(rev))
            senders = [slots[q - 251] for q in line[begin:end]]
            assert helper in senders and ((B in senders) == (j == 4 and e == 2))
        assert len(local) == 1
    print(
        "Four echo centres, 12 release tests per priority, identical first three inputs."
    )
    return refs


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    read()
