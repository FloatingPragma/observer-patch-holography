"""Measure paid ancestry and the ordinary public journal on complete small spheres."""

from argparse import ArgumentParser
from collections import Counter, deque
from dataclasses import replace
import gzip
from hashlib import sha256
import json
from pathlib import Path
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[2]))
from engine import Settlement, prepare  # noqa: E402


def geometry(bank):
    distance = {0: 0}
    todo = deque([0])
    while todo:
        h = todo.popleft()
        for peer in map(int, bank.near[h]):
            if peer == bank.a.sink or peer in distance:
                continue
            distance[peer] = distance[h] + 1
            todo.append(peer)
    return distance


def indexes(bank, homes):
    words = {}
    outgoing = {}
    incoming = {}
    partners = {}
    digest = sha256()
    for h in homes:
        tape = bank.words(h)
        digest.update(len(tape).to_bytes(4, "little"))
        digest.update(tape.tobytes())
        op = tape & 7
        # Store one-based pages of each issued or received contact.
        index = [np.flatnonzero(op == slot).astype(np.int32) + 1 for slot in range(6)]
        words[h] = op
        outgoing[h] = index[:3]
        incoming[h] = index[3:]
        partners[h] = [
            (int(u), list(bank.near[u]).index(h)) if u >= 0 else None
            for u in bank.priority[h]
        ]
    for v in homes:
        for i, p in enumerate(partners[v]):
            if p is None:
                assert not len(incoming[v][i])
            else:
                u, door = p
                assert len(incoming[v][i]) == len(outgoing[u][door])
    return words, outgoing, incoming, partners, digest.hexdigest()


def ancestry(page, words, outgoing, incoming, partners):
    # The n-th receipt on a door points to precisely the n-th issue by its peer.
    # A required prefix includes every earlier local page; only the last required
    # payment on each door can enlarge that peer's prefix.
    needed = {0: int(page)}
    todo = deque([0])
    active = {0}
    while todo:
        v = todo.popleft()
        active.remove(v)
        last = needed[v]
        for r, up in enumerate(partners[v]):
            if not up:
                continue
            k = int(incoming[v][r].searchsorted(last, side="right"))
            if not k:
                continue
            u, door = up
            prev = int(outgoing[u][door][k - 1])
            if prev > needed.get(u, 0):
                needed[u] = prev
                if u not in active:
                    todo.append(u)
                    active.add(u)
    credits = {
        h: sum(int(arr.searchsorted(p, side="right")) for arr in incoming[h])
        for h, p in needed.items()
    }
    assert all(0 < p <= len(words[h]) for h, p in needed.items())
    return needed, credits


def inject(opening, h, cutoff):
    # Arming at the end of the receiving visit preserves the first eligible
    # issue after the named credit, even when other receipts share that visit.
    blank = replace(opening, mask=np.zeros_like(opening.mask))
    b = Settlement(blank)
    armed = None
    while not b.settled:
        b.advance(limit=1)
        if cutoff is not None and armed is None and int(b.credit[h]) >= cutoff:
            armed = int(b.credit[h])
            b.mask[h] |= 1
    assert cutoff is None or armed is not None
    return dict(
        armedCredit=armed,
        caller=b.words(0).tobytes().hex(),
        sender=b.words(h).tobytes().hex(),
    )


def measure(level, stock, seed):
    opening = prepare(level, stock=stock, seed=seed)
    bank = Settlement(opening).advance()
    homes = list(map(int, np.flatnonzero(opening.active)))
    words, outs, ins, partners, digest = indexes(bank, homes)
    dist = geometry(bank)
    receipt = np.flatnonzero(words[0] >= 3) + 1
    all_credits = {h: int(bank.credit[h]) for h in homes}
    assert len(receipt) == all_credits[0] and np.all(bank.stock[homes] == 1)
    rows = {}
    final = None
    for cut in sorted({1, 3, len(receipt) // 2, len(receipt)}):
        need, counts = ancestry(receipt[cut - 1], words, outs, ins, partners)
        assert counts[0] == cut
        rows[str(cut)] = dict(
            page=int(receipt[cut - 1]),
            seenRegisters=len(need),
            seenTriangles=len({h // 2 for h in need}),
            lastReceiptSeen=sum(
                all_credits[h] > 0 and counts[h] == all_credits[h] for h in need
            ),
            completionByHop=dict(sorted(Counter(dist[h] for h in need).items())),
        )
        final = (need, counts)
    need, counts = final
    candidates = [h for h, n in counts.items() if h != 0 and 0 < n < all_credits[h]]
    target = min(candidates, key=lambda h: (-dist[h], h)) if candidates else None
    spot = None
    if level == 2 and stock == 4 and seed == 1477 and target is not None:
        k = counts[target]
        spot = dict(
            home=target,
            hop=dist[target],
            lastSourceCredit=k,
            sourceLifetime=all_credits[target],
            arms={str(n): inject(opening, target, n) for n in (None, k, k + 1)},
        )
    partitions = []
    for slot, peer in enumerate(bank.priority[0]):
        if peer < 0:
            continue
        mask = [int(w) >> 3 for w in bank.words(0) if int(w) & 7 == 3 + slot]
        assert all(a | b == b for a, b in zip(mask, mask[1:]))
        partitions.append([int(peer), len(mask)])
    return dict(
        level=level,
        stock=stock,
        seed=seed,
        cells=len(opening.names),
        active=len(homes),
        component=len(dist),
        maxHop=max(dist.values()),
        incoming=partitions,
        lastCredit=len(receipt),
        allCredits=sum(all_credits.values()),
        maxCredit=max(all_credits.values()),
        baseTapeSHA256=digest,
        observers=rows,
        caller=bank.words(0).tobytes().hex(),
        spot=spot,
    )


if __name__ == "__main__":
    cli = ArgumentParser(description=__doc__)
    cli.add_argument("--record", action="store_true")
    a = cli.parse_args()
    if not __debug__:
        cli.error("Enable assertions.")
    records = {}
    for level, stock, seed in [
        *((size, 4, 1477) for size in range(5)),
        (2, 7, 1477),
        (2, 4, 1478),
    ]:
        row = measure(level, stock, seed)
        records[f"{level}/{stock}/{seed}"] = row
        print(
            level,
            stock,
            seed,
            row["active"],
            row["lastCredit"],
            row["observers"][str(row["lastCredit"])]["seenRegisters"],
            flush=True,
        )
    raw = json.dumps(records, separators=(",", ":"), sort_keys=True).encode()
    f = HERE / "books.json.gz"
    if a.record:
        f.write_bytes(gzip.compress(raw, mtime=0))
    assert gzip.decompress(f.read_bytes()) == raw
