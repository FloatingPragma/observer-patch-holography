"""Run whole-level passive collisions on two registers of the same physical homes."""

import ctypes
from dataclasses import replace
import gzip
import json
from pathlib import Path
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent))
from acquire import fixture, whole  # noqa: E402
from clocks import pilot_path  # noqa: E402
from engine import FIELDS, View, native  # noqa: E402


def run():
    guide, support, hand = fixture(2000)
    ports = guide["ports"]
    wards = set(guide["ring"])
    for item in ports.values():
        wards.update((item["gate"], item["join"], item["trap"], *item["donors"]))
    pilot, stop = pilot_path(ports[0]["trap"], wards)
    assert support.isdisjoint({s ^ 1 for s in support})
    area = support | {s ^ 1 for s in support} | set(pilot) | {stop}
    mesh = whole.native_map(area)
    local = {s: 2 * mesh.names.index(s // 2) + s % 2 for s in area}
    phys = {i: s for s, i in local.items()}
    for s, i in local.items():
        assert mesh.active[i]
        for k, dst in enumerate(whole.chart(s)):
            near = int(mesh.near[i, k])
            if whole.drain(dst // 2):
                assert near == mesh.sink
            else:
                assert 2 * mesh.names[near // 2] + near % 2 == dst
    hands, stock = mesh.hand.copy(), mesh.stock.copy()
    traps = {port["trap"] ^ flip for port in ports.values() for flip in (0, 1)}
    for s, k in hand.items():
        for flip in (0, 1):
            hands[local[s ^ flip]] = k
            assert tuple(dst ^ flip for dst in whole.chart(s)) == whole.chart(s ^ flip)
    for s in traps:
        stock[local[s]] = 0

    def release(target, left, right, clock=False, assay=False):
        donors = [
            ports[0]["donors"][0] ^ flip for flip in (0, 1) if target & (1 << flip)
        ]
        donors += [
            ports[port]["donors"][0] ^ flip
            for flip, port in enumerate((left, right))
            if port
        ]
        current, ready = stock.copy(), hands.copy()
        if clock:
            for s, t in zip(pilot, pilot[1:]):
                ready[local[s]] = whole.chart(s).index(t)
            ready[local[pilot[-1]]] = whole.chart(pilot[-1]).index(stop)
            current[local[stop]] = 0
            donors.append(pilot[0])
        for s in donors:
            current[local[s]] += 1
        bank = whole.Settlement(replace(mesh, hand=ready, stock=current))
        if assay:
            fields = View(*(getattr(bank, k).ctypes.data for k in FIELDS))
            receipts = []
            for s in (2027, 2026):
                action = ctypes.c_int32(local[s])
                err = native().mounted(
                    ctypes.byref(fields),
                    mesh.sink,
                    mesh.bea,
                    bank.front.shape[1],
                    ctypes.addressof(action),
                    1,
                )
                assert err in (0, 8)
                if err:
                    receipts.append(None)
                else:
                    word = int(bank.words(local[s])[-1])
                    t = whole.chart(s)[word]
                    receipts.append(
                        [
                            s,
                            word,
                            t,
                            int(bank.words(local[t])[-1]),
                            int(bank.credit[local[t]]),
                        ]
                    )
            return receipts
        visits = []
        while not bank.settled:
            before, credits = bank.sent.copy(), bank.credit.copy()
            bank.advance(limit=1)
            diff = bank.sent - before
            tick = []
            for i in np.flatnonzero(diff.sum(axis=1)):
                s = phys[int(i)]
                first = (int(ready[i]) + int(before[i].sum())) % 3
                for n in range(int(diff[i].sum())):
                    k = (first + n) % 3
                    t = whole.chart(s)[k]
                    assert t in area and bank.near[i, k] == local[t] and diff[i, k] == 1
                    tick.append([s, k, int(bank.sent[i, k]), int(credits[i]), t])
            visits.append(tick)
            assert len(visits) < 45
        pages = {
            phys[int(i)]: bank.words(int(i)).tobytes().hex()
            for i in np.flatnonzero(bank.debit + bank.credit)
        }
        assert not bank.stock[-1]
        capture = {
            t: int(bank.stock[local[t]])
            for t in traps | ({stop} if clock else set())
            if bank.stock[local[t]]
        }
        assert sum(capture.values()) == len(donors)
        return dict(donors=donors, visits=visits, pages=pages, occupiedTraps=capture)

    trials = {
        f"{t}/{a}/{b}": release(t, a, b)
        for t in range(4)
        for a in (0, 2, 4)
        for b in (0, 2, 4)
    }
    pilots = {f"{t}/{a}": release(t, a, 0, True) for t in (0, 1, 3) for a in (0, 2, 4)}
    return dict(
        guide=guide,
        pilot=pilot,
        capture=stop,
        near={s: whole.chart(s) for s in area},
        priority={s: whole.priorities(s) for s in area},
        prices={t: release(t, 0, 0, assay=True) for t in range(4)},
        trials=trials,
        pilots=pilots,
    )


if __name__ == "__main__":
    assert __debug__ and sys.argv[1:] in ([], ["--record"])
    data = json.dumps(run(), sort_keys=True, separators=(",", ":")).encode()
    path = HERE / "books.json.gz"
    if sys.argv[1:] and not path.exists():
        with path.open("xb") as f:
            f.write(gzip.compress(data, mtime=0))
    assert gzip.decompress(path.read_bytes()) == data
    print(
        "All 36 free collisions, 9 independently clocked exposures and four enrollment bids replayed."
    )
