"""On the same books, keep the direct words heard on the final receipt."""

from hashlib import sha256
from itertools import combinations, product
import json
from multiprocessing import Pool
from pathlib import Path
import sys

from . import ranging
from .. import reader as paths
from .. import trial
from ... import law, order, reader
from ...motion.chart import links


def listen(entries):
    """Only turn signs. Even the order of the three contacts can be removed."""
    for earlier, (own, heard) in enumerate(entries):
        if own < 0 or min(heard) < 0:
            return earlier
    return -1


def observe(book):
    return listen(((word[0] if word else 0), tuple(w[0] for w in heard))
                  for word, heard, _ in book[1:])


def sources(near, books):
    wiring = reader.wiring(near)
    for r in range(1, len(books[0])-1):
        for h, book in enumerate(books):
            count = sum(1 for _ in trial.read(book, r, wiring[h]))
            if count:
                yield r-1, h, count


def nearest(chart, events, stop):
    """Multiple initial dates. Propagate only strictly earlier arrival bounds."""
    times = [stop+1]*len(chart)
    for t, h in events:
        times[h] = min(times[h], t)
    for t in range(stop):
        for h, d in enumerate(times):
            if d == t:
                for j in chart[h]:
                    times[j] = min(times[j], t+1)
    return [t if t <= stop else -1 for t in times]


def pairs(near, level):
    choices = list(combinations(range(len(near)), 2))
    if level == 0:
        return choices
    rotations = list(order.charts(near))
    return [(x, y) for x, y in choices if (x, y) == min(
        tuple(sorted((f[x][0], f[y][0]))) for f in rotations)]


def double(near, level):
    edges = links(near)
    for i, pair in enumerate(pairs(near, level)):
        marks = sorted(edges[3*h] for h in pair)
        for t, tags in enumerate(product((-1, 1), repeat=2)):
            base = 46100000+1000000*level+1000*(4*i+t)
            seed = next(s for s in range(base, base+1000)
                        if tuple(trial.first_tag(s, edges[3*h]) for h in pair) == tags)
            yield seed, marks, pair, tags


def runs(kernel, pool, near, level, schedule, digest):
    args = [(seed, marks) for seed, marks, *_ in schedule]
    for line, data in order.verified(kernel, "agreement", args, pool, level=level):
        if data["near"] != near or len(data["books"][0]) != (7, 13)[level]:
            raise ValueError("Wrong screen")
        digest.update(line)
        books = data["books"]
        yield books, [observe(book) for book in books]


def calibrate(kernel, pool, near, level, expected):
    digest = sha256()
    plan = list(ranging.prepare(level, links(near)))+[(45900000+level, [])]
    rows = [observed for _, observed in runs(kernel, pool, near, level, plan, digest)]
    if digest.hexdigest() != expected or set(rows.pop()) != {-1}:
        raise ValueError("Different releases or empty signal")
    chart = [[j for j, v in enumerate(row) if v == 1] for row in rows[::6]]
    if chart != [sorted(row) for row in near]:
        raise ValueError("Chart disagreement")
    for h in range(len(near)):
        distance = paths.distances(chart, h)
        if any(row != [distance[j] for j in range(len(near))] for row in rows[6*h:6*h+6]):
            raise ValueError("Range error")
    return chart


def errors(predicted, actual):
    return sum(a != b for a, b in zip(predicted, actual, strict=True))


def study(kernel, pool, level, expected):
    near = law.network.levels()[level][0].across.tolist()
    chart = calibrate(kernel, pool, near, level, expected)
    stop = (5, 11)[level]
    pair_digest, ordinary_digest = sha256(), sha256()
    plan = list(double(near, level))
    old, new, witness = 0, 0, []
    wiring = reader.wiring(near)
    for (_, _, pair, tags), (books, observed) in zip(
            plan, runs(kernel, pool, near, level, plan, pair_digest), strict=True):
        found = [(3*h+k, tag) for h, book in enumerate(books)
                 for k, tag in trial.read(book, 1, wiring[h])]
        if found != list(zip((3*h for h in pair), tags, strict=True)):
            raise ValueError("Wrong two sources")
        wanted = nearest(chart, [(0, h) for h in pair], stop)
        before = [ranging.first_change(book) for book in books]
        old += errors(wanted, before)
        new += errors(wanted, observed)
        if pair == (0, 25):
            witness.append([*tags, wanted[6], before[6], observed[6]])
    direct = dict(books=pair_digest.hexdigest(), count=len(plan), witness=witness,
                  publication_errors=old, receipt_errors=new)
    ordinary = [(48500000+1000*level+i, None) for i in range(128)]
    misses = [0, 0, 0]
    later = 0
    for books, observed in runs(kernel, pool, near, level, ordinary, ordinary_digest):
        events = list(sources(near, books))
        odd = [(t, h) for t, h, n in events if n % 2]
        initial = [(t, h) for t, h in odd if t == 0]
        all_first = [(t, h) for t, h, n in events if t == 0]
        for j, source in enumerate((odd, initial, all_first)):
            misses[j] += errors(nearest(chart, source, stop), observed)
        later += sum(x > 0 for x in observed)
    return dict(level=level, calibration=expected, pairs=direct,
                ordinary=dict(books=ordinary_digest.hexdigest(), count=len(ordinary),
                              errors=misses, after_first=later))


def experiment(kernel):
    planned = json.loads(Path(__file__).with_name("ranging.json").read_text())
    with Pool(8) as pool:
        return [study(kernel, pool, level, row["agreement"]["books"])
                for level, row in enumerate(planned)]


if __name__ == "__main__":
    print(json.dumps(experiment(sys.argv[1]), indent=2))
