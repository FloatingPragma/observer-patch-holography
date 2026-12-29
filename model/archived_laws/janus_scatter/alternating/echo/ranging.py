"""First changes on two complete charts with the same isolated preparations."""

from collections import Counter
from hashlib import sha256
import json
from math import prod
from multiprocessing import Pool
import sys

from . import surface
from . import trial as detection
from .. import reader as paths
from .. import trial
from ... import law, order, reader
from ...motion.chart import links
from ...repair.dates import strip


def prepare(level, edges, repeated=False):
    for i in range(64 if repeated else 2*len(edges)):
        address = 0 if repeated else i//2
        tag = -1 if repeated or i % 2 == 0 else 1
        base = (46000000 if repeated else 45700000)+100000*level+100*i
        k = edges[address]
        seed = next(s for s in range(base, base+100) if trial.first_tag(s, k) == tag)
        yield seed, [k], address, tag


def first_change(book):
    """No other author's word or timing data."""
    return next((r for r, entry in enumerate(book[1:-1]) if entry[0][0] < 0), -1)


def inspect(book, wiring, rule):
    lost = 0
    for r in range(1, len(book)-1):
        output, heard, _ = book[r]
        previous = book[r-1][0][0] or 1
        prior = book[r-2][0][0] if r > 2 else 1
        occupied = sum(1 for _ in trial.read(book, r, wiring)) % 2
        turns = [w[0] or 1 for w in heard]
        if rule == "agreement":
            mixed = abs(sum(turns)) == 1
            factor = -1 if mixed or occupied else 1
            lost += 3*int(mixed)
        else:
            factor = previous*prod(turns)*(-1)**occupied
        if prior != output[0]*factor:
            raise ValueError("Older turn not recovered")
    return lost


def check(books, wiring, edges, address, tag, length):
    path = paths.path(edges, address, tag) if tag else ()
    for r in range(1, length+2):
        found = [(3*h+k, t) for h, book in enumerate(books) for k, t in trial.read(book, r, wiring[h])]
        expected = [(path[r-1][0], tag*(-1)**(r-1))] if tag else []
        if found != expected:
            raise ValueError("Different sign trajectory")


def reconstruct(rows, length):
    """Only the onset-one sets on the first launch per source enter the graph."""
    chart = [[j for j, x in enumerate(row) if x == 1] for row in rows[::6]]
    regular = all(len(peers) == 3 and all(i in chart[j] for j in peers)
                  for i, peers in enumerate(chart))
    predictions, nonunique, errors = [], 0, 0
    for source in range(len(chart)):
        d = paths.distances(chart, source)
        predicted = [d[j] if d.get(j, length) < length else -1 for j in range(len(chart))]
        predictions.append(predicted)
        for actual in rows[6*source+1:6*source+6]:
            errors += sum(a != b for a, b in zip(actual, predicted, strict=True))
            nonunique += actual != rows[6*source]
    return regular, errors, nonunique, chart


def batch(kernel, pool, near, level, rule, schedule, angular=False):
    length = (5, 11)[level]
    wiring, edges = reader.wiring(near), links(near)
    digest, openings = sha256(), sha256()
    rows, losses = [], 0
    values = [[] for _ in near]
    published = [set() for _ in near]
    args = [(seed, marks) for seed, marks, _, _ in schedule]
    for (_, _, address, tag), (line, data) in zip(
            schedule, order.verified(kernel, rule, args, pool, level=level), strict=True):
        digest.update(line)
        books = data["books"]
        if data["near"] != near or any(len(b) != length+2 for b in books):
            raise ValueError("Unexpected chart")
        for h, book in enumerate(books):
            openings.update(bytes(book[0][0]))
            losses += inspect(book, wiring[h], rule)
            if angular:
                published[h].add(sum((entry[0][0] < 0) << i for i, entry in enumerate(book[1:-1])))
                values[h].append([reader.turn.evidence(*strip(near, h, entry))
                                  for entry in book[1:-1]])
        check(books, wiring, edges, address, tag, length)
        onset = [first_change(book) for book in books]
        if tag:
            rows.append(onset)
        elif any(x != -1 for x in onset):
            raise ValueError("Empty reading")
    result = dict(rule=rule, count=len(args), books=digest.hexdigest(),
                  openings=openings.hexdigest(), lost=losses)
    if angular:
        errors = onset_errors = 0
        for h, entries in enumerate(values):
            code = detection.infer(entries)
            if len(published[h]) != 1:
                raise ValueError("Turn history differs between repeated releases")
            truth, = published[h]
            errors += (code ^ truth).bit_count()
            first = (code & -code).bit_length()-1
            onset_errors += any(row[h] != first for row in rows)
        result.update(turn_errors=errors, onset_errors=onset_errors)
    else:
        regular, errors, variants, chart = reconstruct(rows, length)
        if regular:
            chi, faces = surface.reconstruct(chart)
            result.update(euler=chi, faces=sorted(faces.items()),
                          same=chart == [sorted(row) for row in near],
                          graph=sha256(bytes(x for row in chart for x in row)).hexdigest())
        hits = Counter(x for row in rows[::6] for x in row)
        result.update(regular=regular, errors=errors, variants=variants,
                      histogram=sorted(hits.items()))
    return result


def experiment(kernel):
    results = []
    with Pool(8) as pool:
        for level in (0, 1):
            near = law.network.levels()[level][0].across.tolist()
            edges = links(near)
            schedule = list(prepare(level, edges))+[(45900000+level, [], None, 0)]
            a, b = [batch(kernel, pool, near, level, rule, schedule)
                    for rule in ("echo", "agreement")]
            if a["openings"] != b["openings"]:
                raise ValueError("Mismatched preparations")
            c = batch(kernel, pool, near, level, "agreement", list(prepare(level, edges, True)), True)
            results.append(dict(level=level, echo=a, agreement=b, directions=c))
    return results


if __name__ == "__main__":
    print(json.dumps(experiment(sys.argv[1]), indent=2))
