"""Settle both books, audit all histories and compare them with the forecast."""

from hashlib import sha256
import json
from collections import deque

from .. import law, network
from ..fields.readings import decode
from . import delivery, reader

PANELS = (
    ((75, 61, 89, 22, 21, 133, 99, 51), (99, 130)),
    ((138, 111, 21, 117, 10, 42, 35, 145, 132, 46), (136, 140)),
    ((144, 48, 33, 108, 55, 102, 118, 142, 45, 38, 69), (109, 111)),
)

RETAINED = {
    20261224: ((94, 76, 16, 109, 128, 156, 25, 101), (83, 89)),
    881: ((136, 19, 154, 15, 97, 77, 29, 125, 62, 41, 22), (56, 143)),
}


def digest(pages):
    return sha256(bytes((q << 3) + 4*(w > 0) + 2*(y > 0) + (x > 0)
                        for x, q, y, w in pages)).hexdigest()


def odd_faces(graph, contacts):
    """Walk the cyclic contact order inferred from the signed receipts."""
    left = {(h, j) for h, row in enumerate(graph) for j in row}
    faces = odd = 0
    while left:
        h, j = next(iter(left))
        parity = 0
        faces += 1
        while (h, j) in left:
            left.remove((h, j))
            parity ^= contacts[2*h][graph[h].index(j)] % 2
            h, j = j, graph[j][(graph[j].index(h)+1) % 3]
        odd += parity
    assert faces == 2 + len(graph)//2 and odd % 2 == 0
    return odd


def component(contacts, source):
    """The straight control has two disjoint components."""
    queue = deque([source])
    row = {source: 0}
    while queue:
        h = queue.popleft()
        for j in contacts[h]:
            if j not in row:
                row[j] = row[h] + 1
                queue.append(j)
    return row


def audit(books, contacts, releases):
    """Compare every receipt with an independent shortest-contact calculation."""
    expected = [component(contacts, i) for i in range(len(contacts))]
    pooled = reader.read([book[-1] for book in books])
    log = sha256()
    for i, (book, row) in enumerate(zip(books, expected, strict=True)):
        assert len(book) == 1 + max(row.values())
        for t, entry in enumerate(book):
            assert (entry.address, entry.position) == (i, t)
            assert dict(entry.fresh) == {j: releases[j] for j in row if row[j] == t}
            assert pooled[i, t] == sum(1 << j for j in row if row[j] <= t)
            if t:
                assert entry.parents == tuple(books[j][t-1] for j in (i, *contacts[i]))
            log.update(repr((i, t, entry.fresh, tuple(p.address for p in entry.parents))).encode())
    return log.hexdigest(), pooled


def check_names(level, contacts, releases, pooled):
    """Rename journals at every third home. Keep the assigned page with its journal."""
    ids = [i ^ int(i//2 % 3 == 0) for i in range(len(contacts))]
    renamed = [tuple(ids[j] for j in contacts[i]) for i in ids]
    packets = [tuple((ids[h], p) for h, p in releases[i]) for i in ids]
    books = delivery.deliver(level, renamed, packets, 2)
    _, actual = audit(books, renamed, packets)
    for (i, t), mask in actual.items():
        assert pooled[ids[i], t] == sum(1 << j for k, j in enumerate(ids) if mask >> k & 1)


def check_comparisons(books, contacts):
    """Either endpoint can send a signed comparison on its first hop."""
    events = reader.read([book[-1] for book in books], comparisons=True)
    for i, book in enumerate(books):
        row = component(contacts, i)
        for t in range(len(book)):
            actual = sum(1 << j for j in row
                         if min(row[j], row[contacts[j][j % 2]]) <= t)
            assert events[i, t] == actual
    return events


def panel(books, pooled, marks, readers, *, comparisons=False):
    a, b = readers
    common = reader.shared(books[a][-1], books[b][-1], comparisons=comparisons)
    return [len(reader.pairs(events, marks)) for events in (pooled, common)]


def run(level, seed, offset=1000000):
    if not __debug__:
        raise RuntimeError("Enable assertions for the delivery checks")
    n = 20 * 4**level
    start = law.opening(n, seed)
    native, records, _, clocks = law.run(level, start)
    for order in (1, 2):
        other, logs, _, readings = law.run(level, start, order)
        assert (native, records, clocks) == (other, logs, readings)
    assert all(book[-1] == records[0][-1] for book in records)
    seals = [records[0][-1][i] for i in range(n)]
    graph = decode(seals)
    openings = digest(page for own, _ in seals for page in own)
    draws = law.opening(n, seed + offset)
    pages = delivery.release(level, seals, graph, draws)
    evidence = dict(level=level, seed=seed, offset=offset, openings=openings,
                    base=network.digest(native, records), pages=digest(pages), panels=[], contacts=[])
    for straight in (True, False):
        contacts = delivery.contacts(seals, graph, straight=straight)
        releases = delivery.seal(pages, contacts)
        books = delivery.deliver(level, contacts, releases, 0)
        journal, pooled = audit(books, contacts, releases)
        events = check_comparisons(books, contacts)
        for order in (1, 2):
            other = delivery.deliver(level, contacts, releases, order)
            assert audit(other, contacts, releases) == (journal, pooled)
        counts = reader.census(pooled, range(0, 2*n, n//10))
        earlier = reader.census(events, range(0, 2*n, n//10))
        if straight:
            assert "10" not in counts and "10" not in earlier
            evidence.update(straight=counts, control=journal, straightContacts=earlier)
            continue
        check_names(level, contacts, releases, pooled)
        evidence.update(counts=counts, journals=journal, comparisonCounts=earlier,
                        oddFaces=odd_faces(graph, contacts))
        if level == 1 and seed == 881:
            for marks, readers in PANELS:
                evidence["panels"].append(panel(books, pooled, marks, readers))
                evidence["contacts"].append(panel(books, events, marks, readers, comparisons=True))
        if level == 1 and seed in RETAINED:
            marks, readers = RETAINED[seed]
            excluded = {j//2 for i in marks for j in (i, contacts[i][i % 2])}
            assert all(i//2 not in excluded for i in readers)
            evidence["retained"] = panel(books, events, marks, readers, comparisons=True)
    return evidence


def collect():
    rows = [run(level, seed) for level in (0, 1)
            for seed in (321, 881, *range(43941000, 43941004))]
    for seed in RETAINED:
        if seed != 881:
            rows.append(run(1, seed))
        reference, = [r for r in rows if r["level"] == 1 and r["seed"] == seed]
        repeat = run(1, seed, 2000000)
        assert reference["pages"] != repeat["pages"]
        for key in ("base", "counts", "straight", "panels", "oddFaces", "contacts",
                    "comparisonCounts", "straightContacts", "retained"):
            assert reference[key] == repeat[key]
        rows.append(repeat)
    return {"runs": rows}


if __name__ == "__main__":
    print(json.dumps(collect(), indent=2))
