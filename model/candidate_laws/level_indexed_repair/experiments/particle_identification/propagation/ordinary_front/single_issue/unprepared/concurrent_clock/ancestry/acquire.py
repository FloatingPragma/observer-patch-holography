"""Build a paid ancestry certificate and repeat the flight under lawful source placements."""

from collections import defaultdict
import gzip
import json
from pathlib import Path
from runpy import run_path
import sys

import numpy as np


HERE = Path(__file__).resolve().parent
LAB = run_path(str(HERE / "survey.py"))
BASE = LAB["BASE"]


def trees(op, history, needed, short_sites):
    root = 1582
    reached = {root}
    inward = {}
    # Each newly covered payer just paid a recipient with a time-ordered
    # route into root. No simultaneous edge is used as another's input.
    for t in reversed(range(96)):
        for j, bits in enumerate(history[t]):
            u = 2 * j + t % 2
            if not bits or u in reached:
                continue
            for k in range(3):
                v = int(op.near[u, k])
                if int(bits) & (1 << k) and v in reached:
                    inward[u] = (t, u, k, v)
                    break
        reached.update(inward)
    assert reached == set(map(int, np.flatnonzero(op.active)))
    reached = {root}
    outward = {}
    needed = set(needed)
    first_cover = None
    for t in range(96, len(history)):
        for u in sorted(reached):
            if u % 2 != t % 2:
                continue
            for k in range(3):
                v = int(op.near[u, k])
                if (
                    int(history[t][u // 2]) & (1 << k)
                    and v != op.sink
                    and v not in reached
                ):
                    outward.setdefault(v, (t, u, k, v))
        reached.update(outward)
        if first_cover is None and short_sites <= reached:
            first_cover = t + 1
        if needed <= reached:
            break
    assert needed <= reached
    used = set()
    for v in needed:
        while v != root and v not in used:
            used.add(v)
            v = outward[v][1]
    return list(inward.values()), [outward[v] for v in sorted(used)], t + 1, first_cover


def certify_tickets(bank, history, incoming, outgoing):
    selected = defaultdict(list)
    for edge in incoming + outgoing:
        selected[edge[0]].append(edge)
    ranks = np.zeros_like(bank.sent)
    evidence = {}
    for t in range(max(selected) + 1):
        for k in range(3):
            ranks[t % 2 : bank.a.sink : 2, k] += (history[t] >> k) & 1
        for edge in selected[t]:
            _, u, k, v = edge
            num = int(ranks[u, k])
            assert num >= 1
            r = 3 + bank.a.priority[v].tolist().index(u)
            send, recv = bank.words(u), bank.words(v)
            a = int(np.flatnonzero((send & 7) == k)[num - 1])
            b = int(np.flatnonzero((recv & 7) == r)[num - 1])
            x, y = int(send[a]), int(recv[b])
            assert x >> 3 == y >> 3
            evidence[edge] = [u, v, num, a + 1, b + 1, x, y]
    return [[evidence[e] for e in tree] for tree in (incoming, outgoing)]


def trial(op, route, start):
    bank = BASE["Settlement"](op)
    bank.advance(limit=2)
    early = {str(u): bank.words(u).tobytes().hex() for u in (3070, 3249, 3432)}
    bank.advance(limit=start - 2)
    exposures = []
    for u, v, debit, credit in route:
        before = [int(bank.mask[u]), int(bank.mask[v])]
        bank.advance(limit=1)
        assert int(bank.debit[u]) == debit and int(bank.credit[v]) == credit
        pay, receive = int(bank.words(u)[-1]), int(bank.words(v)[-1])
        assert (
            int(op.near[u, pay % 8]) == v and int(op.priority[v, receive % 8 - 3]) == u
        )
        assert pay >> 3 == receive >> 3 == before[0]
        exposures.append(
            [
                *before,
                pay,
                receive,
                int(bank.debit[u] + bank.credit[u]),
                int(bank.debit[v] + bank.credit[v]),
            ]
        )
    return dict(
        sources=op.sources,
        opening=op.mask[op.sources].tolist(),
        early=early,
        flight=exposures,
    )


def acquire():
    op, route, sets, history, bank, start = LAB["survey"](return_trace=True)
    active = set(map(int, np.flatnonzero(op.active)))
    assert len(sets) == 36 and all(s == active for s in sets)
    # Check the first locally dated event for every site subsequently visited
    # on the complete isolated-surplus itinerary, including its collecting issue.
    bank.advance()
    raw = LAB["SEARCH"]["NATIVE"]
    walk = raw["load"](raw["ENSEMBLE"])["1480"]["lastWalk"]
    ids = {BASE["name"](op, j): j for j in range(op.sink)}
    first = {}
    for sent, got, x, y, debit, credit in walk:
        for name, code, number, payer in (
            (sent, x, debit, True),
            (got, y, credit, False),
        ):
            if name is None or ids[name] in first:
                continue
            u = ids[name]
            words = bank.words(u)
            indices = np.flatnonzero(((words & 7) < 3) == payer)
            pos = int(indices[number - 1]) + 1
            assert int(words[pos - 1]) == code
            first[u] = [int(payer), number, pos, code]
    inward, outward, end, short = trees(
        op, history, first, {u for event in route for u in event[:2]}
    )
    a, b = certify_tickets(bank, history, inward, outward)
    panels = {}
    for place, mute in ((1, False), (69, False), (69, True)):
        variation = BASE["prepare"](202, seed=1480, placement=place, mute_fifth=mute)
        assert all(
            np.array_equal(getattr(op, k), getattr(variation, k))
            for k in ("near", "active", "hand", "stock", "priority")
        )
        panels[f"{place}/{int(mute)}"] = trial(variation, route, start)
    return dict(
        root=1582,
        mid=96,
        broadcast=end,
        shortBroadcast=short,
        start=start,
        inward=a,
        outward=b,
        route=route,
        firstTailEvent=first,
        panels=panels,
    )


if __name__ == "__main__":
    assert __debug__ and sys.argv[1:] in ([], ["--record"])
    raw = json.dumps(acquire(), sort_keys=True, separators=(",", ":")).encode()
    path = HERE / "books.json.gz"
    if sys.argv[1:] and not path.exists():
        path.write_bytes(gzip.compress(raw, mtime=0))
    assert gzip.decompress(path.read_bytes()) == raw
    print(
        "Reproduced the native paid trees, full ancestry and three placement controls."
    )
