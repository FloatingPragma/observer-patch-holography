"""Two disjoint groups recover sign histories and align later local clocks."""

from collections import Counter, defaultdict
from hashlib import sha256
from itertools import combinations
import json
from multiprocessing import Pool
import sys

from . import law, order, panels, reader

SERIES = ((0, 44220000, 256), (1, 44221000, 512))


def received(book, links, r):
    """Only signs addressed to the receiving home. No forwarded opening."""
    return tuple(reader.labels(word)[k] for word, (_, k) in zip(book[r][1], links, strict=True))


def fragment(books, edges, group, stop):
    return {h: tuple(received(books[h], edges[h], r) for r in range(2, stop+1))
            for h in group}


def advance(frame, edges, fixed):
    sent = [reader.permute(row, fixed) for row in frame]
    return tuple(reader.cross(sent, edges))


def project(frame, group):
    return tuple(frame[h] for h in group)


def forecast(candidates, edges, group, fixed, end):
    """All compatible reports after the disclosed window on the other group."""
    futures = set()
    for frame in candidates:
        future = []
        for r in range(3, end+1):
            frame = advance(frame, edges, fixed)
            if r > (6 if end == 12 else 4):
                future.append(project(frame, group))
        futures.add(tuple(future))
    return futures


def match(futures, reports, single=False):
    """Return all compatible triples of offsets. No clock readings available."""
    def view(report):
        return report[0] if single else report

    target = tuple(map(view, reports))
    answers = set()
    for future in futures:
        for indices in combinations(range(len(future)), 3):
            if tuple(view(future[i]) for i in indices) == target:
                answers.add(indices)
    return answers


def consistent(offsets, clocks):
    a, b, c = offsets
    x, y, z = clocks
    return (c-a)*(y-x) == (b-a)*(z-x)


def appointments(books, edges, group):
    home = group[0]
    positions = [r+1+int(reader.y(books[home][r][0][1]) > 0) for r in (6, 8, 10)]
    reports = tuple(tuple(received(books[h], edges[h], r) for h in group) for r in positions)
    other = [r+sum(received(books[home], edges[home], s)[0] < 0 for s in range(1, r+1))
             for r in positions]
    return reports, positions, other


def transfer(totals, futures, reports, positions, other):
    for name in ("group", "home"):
        hits = match(futures, reports, single=name == "home")
        if tuple(r-7 for r in positions) not in hits:
            raise ValueError("True match excluded")
        totals[name + "_matches"][len(hits)] += 1
        if len(hits) == 1:
            only, = hits
            for key, clock in (("count", positions), ("sign", other)):
                totals[name + "_clock"][key + ("_yes" if consistent(only, clock) else "_no")] += 1


def compare(data, rule, counts):
    near, books = data["near"], data["books"]
    edges, fixed = reader.wiring(near), rule == "fixed"
    end = len(books[0])-1
    groups = panels.groups(len(near))
    lists = []
    for i, group in enumerate(groups):
        peer = groups[1-i]
        # Forecast before consulting the peer, the appointments or the answer.
        observations = fragment(books, edges, group, 6 if end == 12 else 4)
        short = {h: rows[:3] for h, rows in observations.items()}
        first = set(panels.recover(near, short, fixed))
        full = set(panels.recover(near, observations, fixed))
        lists.append(full)
        futures = forecast(full, edges, peer, fixed, end)
        finals = {future[-1] for future in futures}

        truth = tuple(received(book, edges[h], 2) for h, book in enumerate(books))
        final = tuple(received(books[h], edges[h], end) for h in peer)
        if not (truth in full and full <= first and final in finals):
            raise ValueError("True history or last receipt excluded")
        tally = counts[i]
        tally["three"][len(first)] += 1
        tally["frames"][len(full)] += 1
        tally["finals"][len(finals)] += 1
        if end == 12:
            transfer(tally, futures, *appointments(books, edges, peer))
    if lists[0] & lists[1] != {truth}:
        raise ValueError("Joint histories disagree")
    return all(len(frames) == 1 for frames in lists)


def experiment(kernel, pool, level, first, count, rule):
    args = [(seed, None) for seed in range(first, first+count)]
    digest = sha256()
    both = 0
    counts = [defaultdict(Counter) for _ in range(2)]
    for line, data in order.verified(kernel, rule, args, pool, level):
        digest.update(line)
        both += compare(data, rule, counts)
    return dict(level=level, first=first, count=count, rule=rule, digest=digest.hexdigest(),
                both=both, groups=[{k: sorted(v.items()) for k, v in totals.items()} for totals in counts])


def twins(kernel, pool, level):
    near = law.network.levels()[level][0].across.tolist()
    edges = reader.wiring(near)
    for group in panels.groups(len(near)):
        h, j = min((h, j) for h, row in enumerate(near) for j in row
                   if h not in group and j not in group)
        marks = panels.witness(near, h, j)
        args = [(32, marks), (32, (*marks, 3*h + near[h].index(j)))]
        (a, left), (b, right) = order.verified(kernel, "scatter", args, pool, level)
        changed = []
        for r in range(1, len(left["books"][0])):
            different = []
            replies = []
            for i, (x, y) in enumerate(zip(left["books"], right["books"], strict=True)):
                if received(x, edges[i], r) != received(y, edges[i], r):
                    different.append(i)
                if x[r][0] != y[r][0]:
                    replies.append(i)
            if different != [j if r % 2 else h]:
                raise ValueError("Unexpected reflection")
            changed.append(replies)
        yield dict(level=level, edge=[h, j], digest=[sha256(z).hexdigest() for z in (a, b)],
                   changed_authors=changed)


if __name__ == "__main__":
    with Pool(6) as pool:
        controls = [x for level in range(2) for x in twins(sys.argv[1], pool, level)]
        runs = [experiment(sys.argv[1], pool, *spec, rule)
                for spec in SERIES for rule in ("scatter", "fixed")]
    print(json.dumps(dict(twins=controls, runs=runs), indent=2))
