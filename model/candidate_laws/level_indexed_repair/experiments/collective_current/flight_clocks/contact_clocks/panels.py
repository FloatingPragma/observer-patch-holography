"""Choose the observers and strip attributes unavailable to each clock."""

from collections import Counter
import gzip
from itertools import groupby, permutations
import json
from pathlib import Path


HERE = Path(__file__).resolve().parent
OPENINGS = ((7451, 2), (7452, 3), (7453, 6))


def settings():
    for level in (0, 1, 2, 202):
        for seed, stock in OPENINGS:
            for reverse in (False, True):
                yield dict(level=level, seed=seed, stock=stock, reverse_priority=reverse)


def encode(data):
    return json.dumps(data, separators=(",", ":"), sort_keys=True).encode()


def transfer():
    for level in (0, 1, 2, 202):
        yield dict(level=level, seed=7481, stock=4, reverse_priority=False)


def archive(pointer=False):
    file = "pointer-books.json.gz" if pointer else "books.json.gz"
    records = json.loads(gzip.decompress((HERE / file).read_bytes()))
    assert [r["settings"] for r in records] == list(transfer() if pointer else settings())
    for record in records:
        yield {int(h): site for h, site in record["sites"].items()}


def panels(near):
    for left, right in permutations(near[0], 2):
        yield 0, left, right
    sender = near[0][0]
    for left in near[sender]:
        if left != 0:
            yield sender, left, 0


def witnesses(near, sender, left, right):
    def distances(start):
        dist = {start: 0}
        for depth in range(3):
            for h in list(dist):
                if dist[h] == depth:
                    for peer in near[h]:
                        if peer in near and peer != sender:
                            dist.setdefault(peer, depth + 1)
        return dist

    a, b = distances(left), distances(right)
    first = {h for h in a if a[h] < b.get(h, 4)}
    second = {h for h in b if b[h] < a.get(h, 4)}
    assert not first & second and sender not in first | second
    assert set(near[right]) - {sender} <= second
    return first, second


def events(site):
    for word in bytes.fromhex(site["words"]):
        op = word & 7
        assert op < 6
        if op < 3:
            yield True, site["near"][op]
        else:
            yield False, site["priority"][op - 3]


def pairs(source, left, right):
    """Supply the fact of pairing even when the sender pays a third party."""
    counts = Counter()
    seen = False
    for issue, block in groupby(events(source), key=lambda x: x[0]):
        if not issue:
            seen = True
            continue
        paid = {}
        for rank, (_, h) in enumerate(block):
            counts[h] += 1
            if rank < 3:
                paid[h] = counts[h]
        if seen and left in paid and right in paid:
            yield paid[left], paid[right]


def private(sites, region, listener, sender, ranks, stop=False):
    """Read R only through its second intake, including the rest of that intake."""
    public = {}
    credits = []
    for h in sorted(region):
        row = public[h] = []
        credit = serial = 0
        for issue, peer in events(sites[h]):
            if stop and h == listener and issue and len(credits) == 2:
                break
            if h == listener and not issue:
                credit += 1
                if peer == sender:
                    serial += 1
                    if serial in ranks:
                        credits.append(credit)
            row.append((issue, peer if peer in region else None))
    assert len(credits) == len(ranks)
    return public, credits


def disclose(sites, panel):
    sender, left, right = panel
    signals = list(pairs(sites[sender], left, right))
    if len(signals) < 3:
        return len(signals)
    near = {h: site["near"] for h, site in sites.items()}
    a, b = witnesses(near, *panel)
    first, pulses = private(sites, a, left, sender, {i for i, _ in signals})
    second, anchors = private(sites, b, right, sender, {j for _, j in signals[:2]}, True)
    return (left, first, pulses), (right, second, anchors)
