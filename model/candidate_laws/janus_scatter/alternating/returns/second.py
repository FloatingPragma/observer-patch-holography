"""Two vacancies. Predict deflections, recover from turns and stress local clocks."""

from collections import Counter
from hashlib import sha256
import json
from multiprocessing import Pool
import sys

from . import traffic, trial, watch
from ..echo import blind, chart
from ... import law, order, reader
from ...motion.chart import links


def cases(edges):
    for a, i in enumerate((0, 1, 2, 9)):
        for j in range(len(edges)):
            if j != i:
                yield i, j, 49100000+240*a+j


def run(kernel, pool):
    near = law.network.levels()[1][0].across.tolist()
    edges, wiring = links(near), reader.wiring(near)
    table = traffic.catalogue(near, edges)
    rings = {x: ring for ring in blind.cycles(edges) for x in ring}
    sizes = {x: len(row) for x, row in rings.items()}
    launches = list(cases(edges))
    args = [(seed, [edges[z] for z in range(len(edges)) if z != i and z != j])
            for i, j, seed in launches]
    digest = sha256()
    mistakes = []
    meetings, choices, widths = Counter(), Counter(), Counter()
    marks, fixed, timed, shared = Counter(), Counter(), Counter(), Counter()
    releases = order.verified(kernel, "agreement", args, pool, level=1)
    for (i, j, _), (line, data) in zip(launches, releases, strict=True):
        digest.update(line)
        books = data["books"]
        if data["near"] != near or len(books[0]) != 13:
            raise ValueError("Unexpected chart")
        options = table[trial.signature(books)]
        choices[len({p[0] for p in options}), len(options)] += 1
        for t in range(3, 12):
            widths[t+1, len({p[t] for p in options})] += 1
        frames = [tuple(x for h, b in enumerate(books) for x in chart.inputs(b, wiring[h], t))
                  for t in range(1, 13)]
        if {x for x, tag in enumerate(frames[0]) if not tag} != {i, j}:
            raise ValueError("Wrong launch")
        meetings[traffic.verify(edges, frames, options)] += 1
        address = i
        pair = []
        for r in range(1, 6):
            if r >= 4:
                due = r+sizes[i]
                pair.append(watch.audit(near, rings, sizes, books, wiring, frames,
                                        address, r, due, fixed))
                first = not frames[r-1][address]
                second = not frames[due-1][address]
                s = next((t for t in range(r+1, 13) if not frames[t-1][address]), None)
                marks[sizes[i], int(first), int(second), s-r if first and s else 0] += 1
                if first and s:
                    answers, _ = watch.audit(near, rings, sizes, books, wiring, frames,
                                             address, r, s, timed)
                    if answers and s-r not in answers:
                        mistakes.append([i, j, address, r, s, sorted(answers)])
            address = trial.step(edges, address, -1)
        (a, good), (b, ok) = pair
        verdict = "broken" if a is None or b is None else watch.label(a & b, sizes[i])
        shared[verdict, int(good and ok)] += 1

    def rows(counts):
        return [[*key, n] for key, n in sorted(counts.items())]

    return dict(books=digest.hexdigest(), count=len(args), patterns=len(table),
                paths=sum(map(len, table.values())), meetings=rows(meetings),
                choices=rows(choices), widths=rows(widths), marks=rows(marks),
                scheduled=rows(fixed), events=rows(timed), joint=rows(shared), mistakes=mistakes)


def experiment(kernel):
    with Pool(8) as pool:
        return run(kernel, pool)


if __name__ == "__main__":
    print(json.dumps(experiment(sys.argv[1]), indent=2))
