"""Check the first number of freely released units that can exclude exact flat 1+1 order."""

import argparse
from collections import defaultdict, deque
import gzip
from graphlib import TopologicalSorter
import heapq
from itertools import combinations
import json

from books import HERE, prepare_witness, readers, read_exposure, settle, working_books
from obstruction import check, decode


def priority_order(before, after, chains, first):
    pending = {e: len(ps) for e, ps in before.items()}
    ready = [(chains[e] != first, e) for e in before if not pending[e]]
    heapq.heapify(ready)
    ranks = {}
    while ready:
        _, e = heapq.heappop(ready)
        ranks[e] = len(ranks)
        for f in after[e]:
            pending[f] -= 1
            if pending[f] == 0:
                heapq.heappush(ready, (chains[f] != first, f))
    assert ranks.keys() == before.keys()
    return ranks


def two_chain_chart(arm):
    plan = arm["plan"]
    assert 1 <= len(plan) <= 2
    before, after = decode(arm["books"], arm["sink"])
    events = list(TopologicalSorter(before).static_order())
    site_stock = defaultdict(deque)
    for label, site in enumerate(plan):
        site_stock[site].append(label)
    past, chains = {}, {}
    for e in events:
        u, side, ordinal, receipt = e
        past[e] = {p for p in before[e]}.union(*(past[p] for p in before[e]))
        if receipt:
            chains[e] = chains[(u, side, ordinal, 0)]
            site_stock[arm["books"][str(u)]["near"][side]].append(chains[e])
        else:
            chains[e] = site_stock[u].popleft()
    assert all(not stock for stock in site_stock.values())
    left = priority_order(before, after, chains, 0)
    right = priority_order(before, after, chains, 1)
    spacelike = 0
    for a, b in combinations(events, 2):
        comparable = a in past[b]
        assert comparable or chains[a] != chains[b]
        # Left and right are the two increasing null coordinates T+X and T-X.
        assert (left[a] < left[b] and right[a] < right[b]) == comparable
        assert left[a] < left[b] or right[a] < right[b]
        spacelike += not comparable
    return dict(events=len(events), spacelikePairs=spacelike)


def run(record):
    proofs = json.loads((HERE / "triple-obstructions.json").read_text())
    triples, readings = [], []
    for seed, proof in zip((1879, 1901), proofs, strict=True):
        opening, witness = prepare_witness(seed)
        for n in (1, 2, 3):
            plan = [1] * n
            native = settle(opening, plan)
            counts, _ = read_exposure(opening, native, *readers(native))
            arm = dict(seed=seed, plan=plan, sink=int(native.a.sink), outletCounts=counts,
                       books=working_books(opening, native))
            result = dict(seed=seed, source=1, units=n, outlets=counts,
                          observer0OpeningCredit=witness["afterProbeCredit"])
            if n < 3:
                result.update(two_chain_chart(arm))
            else:
                check(arm, proof)
                result.update(events=sum(len(b["words"]) // 2 for b in arm["books"].values()),
                              obstructionReceipts=len(proof["certificate"]["receipts"]))
                triples.append(arm)
            readings.append(result)
    raw = json.dumps(triples, separators=(",", ":")).encode()
    sealed = HERE / "triple-records.json.gz"
    index = HERE / "threshold-readings.json"
    if record:
        sealed.write_bytes(gzip.compress(raw, mtime=0))
        index.write_text(json.dumps(readings, indent=2) + "\n")
    assert json.loads(gzip.decompress(sealed.read_bytes())) == triples
    assert json.loads(index.read_text()) == readings
    for x in readings:
        print(x)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--record", action="store_true")
    run(parser.parse_args().record)
