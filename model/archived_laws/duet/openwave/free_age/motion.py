"""Check the stop-energy constraint using every local move, ready mark and wait."""

from collections import Counter
import gzip
from hashlib import sha256
from itertools import product
import json
from pathlib import Path

import numpy as np

from ... import candidate as law
from ...quantum.instrument import Branch
from .. import loop
from . import read

PIN = "51a5341fe71fb5692364d3fcdd23fd356099f3ae38a589101501cf1bb7c910cc"
HERE = Path(__file__).parent
NEIGHBOURS = tuple(sorted(y for e in read.EDGES if h in e for y in e if y != h) for h in range(20))


def observe(trial):
    sign, rows, _ = trial
    homes = [0, 1]
    words = [[], []]
    for k, i, j, mask, out, q, q2, *tags in rows:
        participants = read.HOMES[k][i]
        if len(tags) == 4:
            assert mask == 3 and participants == tuple(homes) == (0, 1)
            assert q2 == [q[1] + 1, q[0] + 1] and [k, i, j, mask, out, q, q2, *tags] == rows[-1]
            return [(sign * (1 - 2 * t), t, tuple(word)) for t, word in enumerate(words)]
        for t, home in enumerate(homes):
            if home not in participants:
                continue
            bit = (mask >> participants.index(home)) & 1
            if tags:
                assert k == 0 and len(tags) == 2 and bit
                dest = sum(participants) - home
                assert dest in NEIGHBOURS[home] and dest not in (1 - t,)
                assert (j == int(dest == participants[0])) == (sign * (1 - 2 * t) == 1)
                assert home == t or dest == t
                homes[t] = dest
            words[t].append((bit, homes[t]))
    raise ValueError("Missing strict")


def support():
    # Edges connect the two immediate-stop references.
    graph = {(s, h): {(-s, j) for j in row} for s in (-1, 1) for h, row in enumerate(NEIGHBOURS)}
    diam = 0
    for v in graph:
        seen = {v}
        while len(seen) < len(graph):
            added = set.union(*(graph[z] for z in seen)) - seen
            assert added
            seen.update(added)
        if v == (1, 0):
            shell = {v}
            known = {v}
            while known != seen:
                shell = set.union(*(graph[z] for z in shell)) - known
                known.update(shell)
                diam += 1
    return len(graph), diam


def constructive():
    # Each nonmoving bit uses a refusal. At an outer address no
    # encounter with the untouched opposite is needed.
    n = 0
    for s, h in product((-1, 1), range(20)):
        for opposite in NEIGHBOURS[h]:
            others = [j for j in NEIGHBOURS[h] if j != opposite]
            assert set(NEIGHBOURS[h]).isdisjoint(NEIGHBOURS[opposite])
            load = np.ones(20, int)
            load[h] = 1 + s
            load[opposite] = 1 - s
            sim = law.ExponentialRepair(load, *read.GRAPH)
            sim.reserve2[:] = 6
            sim.reserve2[[h, *others]] = 7
            sim.energy2 = sim.total()
            sim.check()
            prices = sim.reserve2.copy()

            def stay(home, peer):
                op = loop.move(sim, home, peer, s)
                for wait in (0, 1):
                    bits = [1, 1]
                    bits[sim.actors(op).index(home)] = wait
                    record, _ = sim.compare(op, Branch(bits))
                    assert record["outcome"] == "waiting"
                    assert record["before"] == record["after"]

            stay(h, others[0])
            for j in others:
                for a, b in ((h, j), (j, h)):
                    op = loop.move(sim, a, b, s)
                    record, _ = sim.compare(op, Branch((0, 0)))
                    assert record["outcome"] == "odd" and sim.load[b] == 1 + s
                    if b == j:
                        stay(j, h)
                assert not sim.electric.any() and np.array_equal(prices, sim.reserve2)
            stop = loop.move(sim, h, opposite, s)
            rec, _ = sim.compare(stop, Branch((0, 0)))
            assert rec["outcome"] == "strict"
            assert sim.reserve2.sum() - prices.sum() == 2 and sim.electric @ sim.electric == 1
            n += 1
    return n


def collect():
    raw = gzip.decompress(read.TARGET.read_bytes())
    assert sha256(raw).hexdigest() == PIN
    unique = set()
    counts = Counter()
    for trial in read.unpack(raw):
        words = observe(trial)
        for s, h, word in words:
            unique.add((s, h, word))
            sites = [h] + [j for bit, j in word]
            assert sites[-1] == h
            moves = [(x, y) for x, y in zip(sites, sites[1:]) if x != y]
            assert len(moves) % 2 == 0
            assert all(
                x == h and y in NEIGHBOURS[h] and y != 1 - h and back == (y, x)
                for (x, y), back in zip(moves[::2], moves[1::2], strict=True)
            )
            counts.update(
                words=1,
                travelled=bool(moves),
                steps=len(moves),
                answers=len(word),
                waits=sum(1 - bit for bit, j in word),
            )
        counts.update(stops=1)
    size, ecc = support()
    return dict(
        sha256=PIN,
        distinct_words=len(unique),
        references=size,
        eccentricity=ecc,
        anchor_checks=constructive(),
        **counts
    )


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable custody checks")
    print(json.dumps(collect(), indent=2))
