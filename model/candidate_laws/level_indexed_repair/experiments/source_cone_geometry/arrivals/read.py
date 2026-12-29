"""Recover first marked receipts and closed returns without service dates."""

from collections import defaultdict
import gzip
from hashlib import sha256
from itertools import groupby
import json
from pathlib import Path

HERE = Path(__file__).resolve().parent


def archive():
    raw = gzip.decompress((HERE / "books.json.gz").read_bytes())
    assert sha256(raw).hexdigest() == "53b01c2a2f5e2eacd8921e7a3be8d62cdb8cf660eb9949572d0cf08cb6632589"
    cases = json.loads(raw)
    assert [r[:3] for r in cases] == [
        [1477, 1, False], [1477, 1, True], [31091, 1, False], [31091, 2, False]
    ]
    for seed, placement, reverse, sources, fingerprint, books in cases:
        yield (seed, placement, reverse), sources, fingerprint, {int(h): s for h, s in books.items()}


def unpack(sites, sources):
    """Match the two tickets even when an end of the archive cuts a block."""
    sent, received = defaultdict(list), defaultdict(list)
    first, full = {}, {}
    for h, (near, priority, text) in sites.items():
        seen = 1 << sources.index(h) if h in sources else 0
        stamps = [None] * 5
        credit = k = width = 0
        for issue, stream in groupby(bytes.fromhex(text), lambda w: w % 8 < 3):
            block = list(stream)
            if issue:
                if width == 3:
                    full[h, k] = block[0] % 8
                for rank, word in enumerate(block):
                    assert word >> 3 == seen
                    v = near[word % 8]
                    sent[h, v].append(((h, k) if k and rank < 3 else None, word >> 3))
                continue
            k += 1
            width = len(block)
            slots = [word % 8 - 3 for word in block]
            assert slots == sorted(set(slots)) and max(slots) < 3
            for slot, word in zip(slots, block):
                v = priority[slot]
                credit += 1
                received[v, h].append(((h, k), word >> 3))
                new = (word >> 3) & ~seen
                while new:
                    bit = new & -new
                    stamps[bit.bit_length() - 1] = (credit, k)
                    new -= bit
                seen |= word >> 3
        if h not in sources and all(stamps):
            first[h] = stamps

    # Only use a ticket present in both prefixes. These contacts are unique
    # at each working end. No edge to a collector can furnish a return.
    arcs = set()
    for (u, v), offers in sent.items():
        if v not in sites:
            continue
        assert sites[u][0].count(v) == sites[v][0].count(u) == 1
        for (x, mark), (y, copy) in zip(offers, received[u, v]):
            assert mark == copy
            if x in full and y in full:
                arcs.add((x, y))
    return first, full, arcs


def calibration(full, arcs):
    """Link two return types only through a common bracket in a local book."""
    returns = defaultdict(set)
    for (h, n), middle in arcs:
        if (middle, (h, n + 1)) in arcs:
            assert full[h, n] == full[h, n + 1]
            link = tuple(sorted(((h, full[h, n]), (middle[0], full[middle]))))
            returns[h, n].add(link)
    adjacent = defaultdict(set)
    for joined in returns.values():
        for link in joined:
            adjacent[link].update(joined)
    parts = []
    remaining = set(adjacent)
    while remaining:
        todo = [remaining.pop()]
        part = set(todo)
        while todo:
            fresh = adjacent[todo.pop()] - part
            remaining -= fresh
            part.update(fresh)
            todo.extend(fresh)
        parts.append(part)
    parts.sort(key=len, reverse=True)
    assert len(parts) == 1 or len(parts[0]) > len(parts[1])
    calibrated = {e for e, links in returns.items() if links <= parts[0]}
    return calibrated, len(parts[0])


def readings(sites, sources):
    first, full, arcs = unpack(sites, sources)
    calibrated, size = calibration(full, arcs)
    raw = {h: tuple(c for c, _ in stamps) for h, stamps in first.items()}
    echoes = {}
    for h, stamps in first.items():
        dates = tuple(i for _, i in stamps)
        if all((h, i) in full for i in dates) and all(
            (h, i) in calibrated for i in range(min(dates), max(dates))
        ):
            echoes[h] = dates
    return raw, echoes, size
