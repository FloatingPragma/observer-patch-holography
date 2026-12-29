"""Release the same three grants in different batches and price each stationary capture."""

from dataclasses import replace
from itertools import combinations, permutations
import gzip
import json
from pathlib import Path
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
PI = HERE.parents[4]
RECOIL = PI / "energy/recoil"
sys.path.insert(0, str(RECOIL))
from acquire import fixture, whole  # noqa: E402


def acquire():
    ring, support, hands = fixture(2000)
    ports = ring["ports"]
    price_peers = {v for port in ports.values() for v in whole.chart(port["trap"])}
    mesh = whole.native_map(support | price_peers)

    def loc(u):
        return 2 * mesh.names.index(u // 2) + u % 2

    def physical(i):
        return 2 * mesh.names[int(i) // 2] + int(i) % 2

    traps = [ports[i]["trap"] for i in (0, 2, 4)]
    donors = [ports[i]["donors"][0] for i in (0, 2, 4)]
    stock, hand = mesh.stock.copy(), mesh.hand.copy()
    for u, k in hands.items():
        hand[loc(u)] = k
    for u in traps:
        stock[loc(u)] = 0
    cold = whole.Settlement(replace(mesh, stock=stock, hand=hand)).advance()

    def prices(b):
        out = {}
        for u in traps:
            i = loc(u)
            probe = whole.reserve(b, [i, i])
            before = int(probe.debit[i])
            price = 0
            refusals = []
            while probe.debit[i] == before:
                if probe.settled:
                    refusals.append([price, int(probe.debit[i]), int(probe.credit[i])])
                    assert price < 2
                    price += 1
                    whole.advance_reserved(probe, [i], limit=0)
                probe.advance(limit=1)
            word = int(probe.words(i)[-1])
            k = word % 8
            assert k < 3 and probe.debit[i] == before + 1
            v = int(probe.near[i, k])
            assert v != mesh.sink and physical(v) == whole.chart(u)[k]
            receipt = int(probe.words(v)[-1])
            assert receipt >= 3 and whole.priorities(physical(v))[receipt % 8 - 3] == u
            out[str(u)] = [
                price,
                int(probe.debit[i]),
                int(probe.credit[i]),
                word,
                physical(v),
                int(probe.credit[v]),
                receipt,
                refusals,
            ]
        return out

    def release(b, ids):
        credits, debits, sent = b.credit.copy(), b.debit.copy(), b.sent.copy()
        start_stock = b.stock.copy()
        whole.advance_reserved(b, [loc(d) for d in ids], limit=0)
        visits = []
        while not b.settled:
            old, prior = b.sent.copy(), b.credit.copy()
            b.advance(limit=1)
            delta = b.sent - old
            step = []
            for i, door in zip(*np.nonzero(delta), strict=True):
                u, k = physical(i), int(door)
                v = whole.chart(u)[k]
                assert (
                    delta[i, k] == 1
                    and u in support
                    and v in support
                    and b.near[i, k] == loc(v)
                )
                step.append(
                    [
                        u,
                        k,
                        int(b.sent[i, k] - sent[i, k]),
                        int(prior[i] - credits[i]),
                        v,
                    ]
                )
            visits.append(step)
            assert len(visits) < 50
        changed = np.flatnonzero(b.debit + b.credit != debits + credits)
        words, opening = {}, {}
        for i in changed:
            u = str(physical(i))
            opening[u] = [int(debits[i]), int(credits[i])]
            words[u] = b.words(i)[int(debits[i] + credits[i]) :].tobytes().hex()
        assert b.stock[mesh.sink] == 0
        gains = {
            str(u): int(b.stock[loc(u)] - start_stock[loc(u)])
            for u in traps
            if b.stock[loc(u)] != start_stock[loc(u)]
        }
        assert all(n == 1 for n in gains.values()) and sum(gains.values()) == len(ids)
        return dict(
            donors=ids, occupiedTraps=gains, pages=words, opening=opening, visits=visits
        )

    schedules = {"all": [(0, 1, 2)]}
    for i, j in combinations(range(3), 2):
        (other,) = set(range(3)) - {i, j}
        schedules[f"pair-{i}{j}-first"] = [(i, j), (other,)]
        schedules[f"pair-{i}{j}-last"] = [(other,), (i, j)]
        schedules[f"omit-{other}"] = [(i, j)]
    for order in permutations(range(3)):
        schedules["serial-" + "".join(map(str, order))] = [(u,) for u in order]
    rows, bands = {}, []
    for label, schedule in schedules.items():
        b = whole.reserve(cold, [loc(donors[u]) for group in schedule for u in group])
        phases = [release(b, [donors[u] for u in group]) for group in schedule]
        rows[label] = dict(phases=phases, prices=prices(b))
        if not label.startswith("omit"):
            bands.append(
                (
                    b.hand.copy(),
                    b.stock.copy(),
                    b.debit.copy(),
                    b.credit.copy(),
                    b.sent.copy(),
                )
            )
    assert all(
        all(np.array_equal(a, b) for a, b in zip(bands[0], band, strict=True))
        for band in bands
    )
    price_chart = {
        str(u): [whole.chart(u), whole.priorities(u)] for u in set(traps) | price_peers
    }
    return dict(
        ring=ring["ring"],
        donors=donors,
        traps=traps,
        before=prices(cold),
        priceChart=price_chart,
        trials=rows,
    )


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions; --record creates a missing archive.")
    raw = json.dumps(acquire(), sort_keys=True, separators=(",", ":")).encode()
    path = HERE / "books.json.gz"
    if sys.argv[1:] and not path.exists():
        with path.open("xb") as stream:
            stream.write(gzip.compress(raw, mtime=0))
    assert gzip.decompress(path.read_bytes()) == raw
    print("Reproduced 16 three-inlet preparations, opening and final work prices.")
