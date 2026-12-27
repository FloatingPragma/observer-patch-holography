"""What a local slip log can repair, and a three-vacancy control."""

from collections import Counter
from dataclasses import replace
from hashlib import sha256
import json
from math import lcm
from multiprocessing import Pool
import sys

from . import clocks, finite, trial, watch
from ..echo import blind, chart
from ... import law, order, reader
from ...motion.chart import links


def slip(a, b, c):
    if c == -a:
        return 0
    return -1 if a == b else 1


def log(book, k):
    turns = [word[1][(k+1) % 3][0] for word in book[2:]]
    total = [0]*4
    for i in range(2, len(turns)):
        total.append((total[-1]+slip(*turns[i-2:i+1])) % 4)
    return total


def correct(a, b, net):
    end = replace(b, turn=clocks.quarter(b.turn, -net))
    return clocks.intervals(a, end, 11)[3]


def score(near, sizes, h, k, book, counts):
    marks, offsets = {}, log(book, k)
    for t in range(4, 13):
        try:
            marks[t] = clocks.stamp(near, h, k, book, t, sizes)
        except clocks.BrokenClock:
            pass
    for r in range(4, 9):
        for s in range(r+4, 13):
            d = s-r
            if r not in marks or s not in marks:
                counts[d, "broken", "broken", "broken"] += 1
                continue
            a, b = marks[r], marks[s]
            raw = clocks.intervals(a, b, 11)[3]
            tag = {n for n in range(12) if clocks.rotate(a.ring, n) == b.ring
                   and clocks.rotate(a.spare, n) == b.spare}
            revised = correct(a, b, offsets[s]-offsets[r])
            cycle = lcm(4, clocks.period(a.ring), clocks.period(a.spare))
            if revised != set(range(d % cycle, 12, cycle)):
                raise ValueError("Phase correction or period test failed")
            counts[d, watch.label(raw, d), watch.label(tag, d), watch.label(revised, d)] += 1


def vacancies(books, wiring, r):
    return tuple(3*h+j for h, book in enumerate(books)
                 for j, x in enumerate(chart.inputs(book, wiring[h], r)) if x == 0)


def detector(books, index):
    turns = tuple(tuple(h for h, book in enumerate(books) if book[t][0][0] != trial.quiet(t))
                  for t in range(1, 12))
    return [mapping[turns[:t+1]] for t, mapping in enumerate(index, 2)]


def experiment(kernel):
    near = law.network.levels()[1][0].across.tolist()
    edges, wiring = links(near), reader.wiring(near)
    sizes = {i: len(row) for row in blind.cycles(edges) for i in row}
    index, result = finite.tables(near, edges)
    args = [(49200000+i, [x for x in range(240) if edges[x] not in (i, 3*(i//3)+(i+1) % 3)])
            for i in range(240)]
    controls = [(seed, [x for x in range(240) if edges[x] not in (1, 2, 49)])
                for seed in range(49201000, 49201032)]
    digest, triple = sha256(), sha256()
    counts, counter = Counter(), Counter()
    with Pool(8) as pool:
        for i, (line, data) in enumerate(order.verified(kernel, "agreement", args, pool)):
            digest.update(line)
            books = data["books"]
            if data["near"] != near or len(books[0]) != 13:
                raise ValueError("Unexpected chart")
            guess = detector(books, index)
            if guess != [vacancies(books, wiring, t) for t in range(2, 11)]:
                raise ValueError("Wrong positions from turns")
            for h, book in enumerate(books):
                score(near, sizes, h, i % 3, book, counts)
        for line, data in order.verified(kernel, "agreement", controls, pool):
            triple.update(line)
            books = data["books"]

            def read(address, t):
                h, k = divmod(address, 3)
                return chart.inputs(books[h], wiring[h], t)[k]

            x, y = read(0, 1), read(33, 1)
            path = [0, trial.step(edges, 0, -1)]
            path.append(trial.step(edges, path[-1], -1))
            evidence = tuple(read(i, t) for t, i in enumerate(path, 1))
            if (evidence == (1, 0, -1)) != (x == 1 and y == -1):
                raise ValueError("Three-vacancy control failed")
            counter[x, y, *evidence] += 1
    return dict(books=digest.hexdigest(), control=triple.hexdigest(), catalogue=result,
                pairs=9*len(args), counts=[[*key, n] for key, n in sorted(counts.items())],
                three=[[*key, n] for key, n in sorted(counter.items())])


if __name__ == "__main__":
    print(json.dumps(experiment(sys.argv[1]), indent=2))
