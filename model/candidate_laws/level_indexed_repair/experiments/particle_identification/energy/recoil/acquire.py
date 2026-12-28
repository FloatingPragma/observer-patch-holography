"""Two passive full-sphere guides. Record the unfunded native flight to clearance."""

from dataclasses import replace
import gzip
from itertools import combinations, product
import json
from pathlib import Path
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
import sphere as whole


def fixture(root):
    ring = [root, whole.chart(root)[0]]
    while True:
        v = whole.chart(ring[-1])
        z = v[(v.index(ring[-2]) + 1) % 3]
        if z == root:
            break
        assert len(ring) < 6 and z not in ring
        ring.append(z)
    assert len(ring) == 6
    ports, hand = {}, {}
    used = set(ring)
    for i, r in enumerate(ring):
        k = whole.chart(r).index(ring[(i + 1) % 6])
        hand[r] = k
        assert whole.chart(r)[(k + 1) % 3] not in ring
        if i % 2:
            continue
        h = whole.chart(r)[(k + 1) % 3]
        b = whole.chart(h).index(r)
        trap, w = whole.chart(h)[(b + 1) % 3], whole.chart(h)[(b + 2) % 3]
        donors = [d for d in whole.chart(w) if d != h]
        assert used.isdisjoint([h, w, trap, *donors])
        used.update([h, w, trap, *donors])
        hand[h], hand[w] = b, whole.chart(w).index(h)
        for d in donors:
            hand[d] = whole.chart(d).index(w)
        ports[i] = dict(ring=r, gate=h, join=w, trap=trap, donors=donors)
    for i in (2, 4):
        d = ports[i]["donors"][0]
        steps = [
            (e, f)
            for e in whole.chart(d)
            if e not in used and not whole.drain(e // 2)
            for f in whole.chart(e)
            if f not in used and not whole.drain(f // 2)
        ]
        e, f = min(steps)
        used.update([e, f])
        hand[e], hand[f] = whole.chart(e).index(d), whole.chart(f).index(e)
        ports[i]["longDonor"] = f
        ports[i]["longVia"] = e
    assert all(not whole.drain(s // 2) for s in used)
    return dict(ring=ring, ports=ports), used, hand


def protocols(atlas):
    sources = {
        (name, i, k): p["donors"][k]
        for name, guide in atlas.items()
        for i, p in guide["ports"].items()
        for k in (0, 1)
    }

    def ids(keys):
        return [sources[k] for k in keys]

    out = {"sham": []}
    for key, val in sources.items():
        name, i, k = key
        out[f"solo/{name}/{i}/{k}"] = [val]
    for n in (2, 3):
        for ports in combinations((0, 2, 4), n):
            for donors in product((0, 1), repeat=n):
                keys = [("A", i, k) for i, k in zip(ports, donors)]
                out[f"same/{','.join(map(str, ports))}/{''.join(map(str, donors))}"] = (
                    ids(keys)
                )
    for i in (2, 4):
        for k, l in product((0, 1), repeat=2):
            out[f"separate/0,{i}/{k}{l}"] = ids([("A", 0, k), ("B", i, l)])
        ext = atlas["A"]["ports"][i]["longDonor"]
        out[f"long/solo/{i}"] = [ext]
        out[f"long/0,{i}"] = [sources["A", 0, 0], ext]
    return out


def run():
    setups = [fixture(root) for root in (2000, 2000 + 2 * 4096 * 257)]
    atlas = {name: case[0] for name, case in zip("AB", setups)}
    assert setups[0][1].isdisjoint(setups[1][1])
    support = setups[0][1] | setups[1][1]
    mesh = whole.native_map(support)
    loc = {s: 2 * mesh.names.index(s // 2) + s % 2 for s in support}
    physical = {i: s for s, i in loc.items()}
    for s, i in loc.items():
        assert mesh.active[i] and mesh.mask[i] == 0
        for side, v in enumerate(whole.chart(s)):
            actual = int(mesh.near[i, side])
            if whole.drain(v // 2):
                assert actual == mesh.sink
            else:
                assert 2 * mesh.names[actual // 2] + actual % 2 == v
    stock, hand = mesh.stock.copy(), mesh.hand.copy()
    for _, _, hands in setups:
        for u, k in hands.items():
            hand[loc[u]] = k
    traps = {p["trap"] for g in atlas.values() for p in g["ports"].values()}
    stock[[loc[t] for t in traps]] = 0
    held = replace(mesh, stock=stock, hand=hand)
    results = {}
    for name, donors in protocols(atlas).items():
        opening = held.stock.copy()
        for u in donors:
            opening[loc[u]] += 1
        bank = whole.Settlement(replace(held, stock=opening))
        ticks = []
        while not bank.settled:
            before, creds = bank.sent.copy(), bank.credit.copy()
            bank.advance(limit=1)
            changed = bank.sent - before
            events = []
            for j in np.flatnonzero(changed.sum(axis=1)):
                u = physical[int(j)]
                first = int(hand[j] + before[j].sum()) % 3
                for n in range(int(changed[j].sum())):
                    k = (first + n) % 3
                    assert changed[j, k] == 1
                    v = whole.chart(u)[k]
                    assert v in support and bank.near[j, k] == loc[v]
                    events.append([u, k, int(bank.sent[j, k]), int(creds[j]), v])
            ticks.append(events)
            assert len(ticks) < 40
        pages = {
            str(physical[int(i)]): bank.words(i).tobytes().hex()
            for i in np.flatnonzero(bank.credit + bank.debit)
        }
        at_rest = {str(t): int(bank.stock[loc[t]]) for t in traps if bank.stock[loc[t]]}
        assert bank.stock[mesh.sink] == 0 and sum(at_rest.values()) == len(donors)
        for i in np.flatnonzero(bank.credit + bank.debit):
            assert not (bank.words(i) >> 3).any()
        results[name] = dict(
            donors=donors, visits=ticks, pages=pages, occupiedTraps=at_rest
        )
    # Native poll ordering is a verification aid; the clocks in the records are local receipts.
    return dict(
        atlas=atlas,
        physicalNeighbours={str(s): whole.chart(s) for s in sorted(support)},
        priority={str(s): whole.priorities(s) for s in sorted(support)},
        computedPhysicalHomes=len(mesh.names),
        arms=results,
    )


if __name__ == "__main__":
    result = run()
    p = HERE / "books.json.gz"
    raw = json.dumps(result, separators=(",", ":")).encode()
    if sys.argv[1:] == ["--write"]:
        p.write_bytes(gzip.compress(raw, mtime=0))
    else:
        assert json.loads(gzip.decompress(p.read_bytes())) == json.loads(raw)
    print(len(result["arms"]), "prepared whole-level exposures")
