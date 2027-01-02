"""Recover offers using the other stations' comparisons, then unseal the recipient."""

from collections import Counter, defaultdict
from itertools import groupby


def prepare(books, omit=None):
    # Rows are local record identifiers. An arc needs its two endpoints only.
    # An offer comes entirely from its sender. Exclude unsignalled launches.
    ids = [{} for _ in books]
    owners = [-1]
    for u, (groups, _, _) in enumerate(books):
        if u == omit:
            continue
        for credit, _ in groups:
            ids[u][credit] = len(owners)
            owners.append(u)
    links = [[] for _ in owners]
    offers = [[] for _ in books]
    for u, (_, _, sent) in enumerate(books):
        if u == omit:
            continue
        for key, (credit, payload) in sent.items():
            v = key[1]
            if not credit or v >= len(books):
                continue
            sender = ids[u][credit]
            offers[v].append((key, sender, payload))
            if v == omit:
                continue
            receipt, _ = books[v][1][key]
            end = ids[v][receipt]
            links[sender].append(end)
            links[end].append(-sender)
    return owners, links, offers


def forecast(target, slots, owners, links, offers):
    """No target book. Skip every comparison touching it, even in reverse."""
    height = {}
    blocks = defaultdict(list)
    for key, node, bits in offers:
        assert key[1] == target and owners[node] == key[0] != target
        if node not in height:
            height[node] = (node, 0)
            queue = [node]
            for here in queue:
                _, z = height[here]
                for edge in links[here]:
                    v = abs(edge)
                    if owners[v] == target or v in height:
                        continue
                    height[v] = (node, z+(1 if edge > 0 else -1))
                    queue.append(v)
        root, when = height[node]
        blocks[root].append((when, slots.index(key[0]), key, bits))
    return [sorted(b) for b in blocks.values()]


def pairs(n):
    return n*(n-1)//2


def different(counts):
    return pairs(sum(counts.values()))-sum(map(pairs, counts.values()))


def score(blocks, book):
    """Three comparisons per type are possible. Tied group, earlier, later."""
    groups, got, _ = book
    group = {c: (i, row) for i, (c, row) in enumerate(groups)}
    by_sender = Counter()
    checked = cross = same = backwards = 0
    for block in blocks:
        previous = -1
        counts = Counter(k[0] for _, _, k, _ in block)
        by_sender.update(counts)
        checked += pairs(len(block))
        cross += different(counts)
        for _, offers in groupby(block, key=lambda x: x[0]):
            offers = list(offers)
            marks = []
            for _, _, key, bits in offers:
                c, mask = got[key]
                assert mask == bits
                marks.append(c)
            assert len(set(marks)) == 1 and marks[0] > previous
            previous = marks[0]
            _, actual = group[previous]
            payers = [key[0] for _, _, key, _ in offers]
            assert payers == [p for p in actual if p in payers]
            assert len(set(payers)) == len(offers)
            same += pairs(len(offers))
            backwards += sum(x > y for i, x in enumerate(payers) for y in payers[i+1:])
    total = sum(by_sender.values())
    return Counter(offers=total, all=pairs(total), checked=checked, same=same,
                   cross=cross, possible=different(by_sender), backwards=backwards)


def compare(books, roster):
    owners, links, offers = prepare(books)
    results = []
    for target, incoming in enumerate(offers):
        blocks = forecast(target, roster[target], owners, links, incoming)
        results.append(score(blocks, books[target]))
    return results
