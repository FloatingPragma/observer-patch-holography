"""What can neighbouring observers tell about a hand from signs on a cut?"""

from collections import Counter
from hashlib import sha256
from itertools import combinations
import json
from math import prod

import networkx as nx
import numpy as np

from ..hinge import law
from ..hinge.screen import Screen
from . import journal, native_hand as hand, prepare
from .anticipate import opposite
from .interface_trial import require


def readout(n):
    table = hand.table(n)
    inverse = {v: k for k, v in table.items()}
    require(len(inverse) == len(table))
    return inverse


def cut(s, region):
    """Pairs (outside receiver, its slot) determined by the chart alone."""
    return [
        (int(j), int(s.back[h, k]))
        for h in region
        for k, j in enumerate(s.across[h])
        if j not in region
    ]


def comparison(outside, first):
    """One sign. Use only incoming first signs at the exterior ends."""
    return prod(1 if first[j][k] > 0 else -1 for j, k in outside)


def residue(delta, size, edges, bit):
    """Number of free turns modulo four. delta is the unwrapped dial change."""
    if bit not in (-1, 1) or not 0 <= edges <= 3 * size or (3 * size - edges) % 2:
        raise ValueError("Invalid cut")
    inside = (3 * size - edges) // 2
    negative = bit * (-1) ** (inside + edges) < 0
    return (delta - size + 2 * int(negative)) % 4


def finish(read, own, final):
    """All homes add back their own omitted tag before comparing."""
    return read[final] + journal.tag(own)


def interrupt(home, version):
    # A supplied local switch. Never sent to the reader.
    return (version + home) % 5 in (0, 1, 3)


def reports(books):
    return [book[0].arrivals[0][2] for book in books]


def digest(books):
    result = sha256()
    for h, book in enumerate(books):
        for i, p in enumerate(book):
            result.update((str((h, i, p.arrivals, p.dial, p.wave)) + "\n").encode())
    return result.hexdigest()


def release(s, op, tick=True):
    books = journal.settle(s, op, tick=tick)
    require(books == journal.settle(s, op, tick=tick, reverse=True))
    return books


def measure(s, dist, books, normal, tick):
    read = readout(s.n_homes)
    first = reports(books)
    scores = Counter()
    packets = []
    totals = []
    for h, book in enumerate(books):
        require(len(book) == len(normal[h]) == max(dist[h].values()) + 1)
        shells = [set() for _ in book]
        for j, r in dist[h].items():
            shells[r].add(j)
        check = 0
        traffic = 0
        for i, p in enumerate(book):
            require(p.arrivals == normal[h][i].arrivals and p.wave == normal[h][i].wave)
            if i:
                check += int(tick(h, i) if callable(tick) else tick)
                traffic += sum(journal.tag(w) for _, _, w in p.arrivals)
            require(read[p.dial] == check + traffic)
            region = set()
            for length in range(1, min(3, i) + 1):
                region.update(shells[i + 1 - length])
                exterior = cut(s, region)
                bit = comparison(exterior, first)
                args = (
                    read[p.dial] - read[book[i - length].dial],
                    len(region),
                    len(exterior),
                )
                prediction = residue(*args, bit)
                wrong = residue(*args, -bit)
                expected = sum(
                    tick(h, k) if callable(tick) else tick
                    for k in range(i - length + 1, i + 1)
                )
                require(prediction == expected and wrong != expected)
                scores["windows"] += 1
                scores["wrong_bit_plausible"] += int(wrong <= length)
                scores[f"length_{length}_count_{prediction}"] += 1
        packets.append(finish(read, first[h], book[-1].dial))
        totals.append(check)
    # A common offset implies agreement of all pair differences.
    offsets = {a - b for a, b in zip(packets, totals, strict=True)}
    require(offsets == {sum(map(journal.tag, first))})
    offset = offsets.pop()
    require(offset % 4 == 0)
    return dict(
        counts=dict(sorted(scores.items())),
        terminal_offset=offset,
        unequal_pairs=sum(a != b for a, b in combinations(totals, 2)),
        sha256=digest(books),
    )


def separated(s, dist):
    incident = [set(np.where(s.homes == v)[0].tolist()) for v in range(s.n_corners)]

    def separation(pair):
        a, b = pair
        return min(dist[x][y] for x in incident[a] for y in incident[b])

    a, b = max(combinations(range(s.n_corners), 2), key=separation)
    return [a, b], separation((a, b)), incident[a] | incident[b]


def launch(first):
    return 5 * sum(x * x for x in first[::4])


def source(s, dist, normal):
    # Reconstruct each outgoing sign from its opposite in the first report.
    signs = -np.sign(np.array(reports(normal))[:, :3]).astype(np.int8)
    quiet = release(s, signs)
    corners, minimum, region = separated(s, dist)
    marks = np.zeros(s.n_corners, dtype=bool)
    marks[corners] = True
    loaded = release(s, prepare.prescribe(s, signs, marks))
    switched = release(s, opposite(s, signs, 0))

    def compare(other):
        changes = [
            launch(q) - launch(p)
            for p, q in zip(reports(quiet), reports(other), strict=True)
        ]
        moved = set()
        changed = set()
        for h, (a, b) in enumerate(zip(quiet, other, strict=True)):
            for k, (u, v) in enumerate(zip(a, b, strict=True)):
                if u.dial != v.dial:
                    moved.add(h)
                if k and u.wave != v.wave:
                    changed.add(h)
        return changes, dict(
            sha256=digest(other),
            launch_change=sum(changes),
            dial_homes=len(moved),
            later_wave_homes=len(changed),
            outside_later=len(changed - region),
        )

    delta, raised = compare(loaded)
    require(delta == [25 * int(h in region) for h in range(s.n_homes)])
    require(raised["dial_homes"] == 0 and raised["outside_later"] > 0)
    other, flipped = compare(switched)
    require(not any(other) and flipped["dial_homes"] > 0)
    return dict(
        quiet_sha256=digest(quiet),
        corners=corners,
        separation=minimum,
        marked=raised,
        star=flipped,
    )


def trial(level):
    s = Screen(level)
    seed = 14170920 + level
    graph = nx.from_dict_of_lists(dict(enumerate(s.across.tolist())))
    dist = dict(nx.all_pairs_shortest_path_length(graph))
    op = law.opening(s, seed)
    normal = release(s, op)
    other = release(s, law.opening(s, seed + 10))
    results = dict(level=level, seed=seed, native_sha256=hand.ports(s)[0])
    for key, tick in (("normal", True), ("stopped", False), ("interrupted", interrupt)):
        books = normal if tick is True else release(s, op, tick)
        results[key] = measure(s, dist, books, normal, tick)
    results["alternate"] = measure(s, dist, other, other, True)
    # Difference in offsets is the spurious turn difference when mixing runs.
    results["mismatch"] = (
        results["alternate"]["terminal_offset"] - results["normal"]["terminal_offset"]
    )
    results["source"] = source(s, dist, normal)
    return results


if __name__ == "__main__":
    print(json.dumps([trial(i) for i in range(3)], indent=2))
