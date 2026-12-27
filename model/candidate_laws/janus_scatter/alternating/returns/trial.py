"""Time the next vacancy with two phases. Check its motion on a separate channel."""

from collections import Counter
from dataclasses import replace
from hashlib import sha256
import json
from multiprocessing import Pool
import sys

from . import clocks
from ..echo import blind, chart
from ... import law, order, reader
from ...motion.chart import links


def step(edges, address, sense):
    h, k = divmod(address, 3)
    return edges[3*h+(k+sense) % 3]


def catalogue(edges):
    """Two senses of circulation and the no-vacancy alternative."""
    table = {((), (), ()): None}
    for i in range(len(edges)):
        for sense in (-1, 1):
            j = step(edges, i, sense)
            end = step(edges, j, sense)
            key = ((i//3,), (), tuple(sorted([i//3, end//3])))
            if key in table:
                raise ValueError("Ambiguous first three turns")
            table[key] = (i, sense)
    return table


def quiet(r):
    return 1 if r % 4 in (0, 3) else -1


def signature(books):
    return tuple(tuple(h for h, book in enumerate(books) if book[r][0][0] != quiet(r))
                 for r in range(1, 4))


def check(books, near, edges, guess):
    """Reveal held-out incoming labels and tags only after decoding the turns."""
    wiring = reader.wiring(near)
    frames = [tuple(x for h, book in enumerate(books) for x in chart.inputs(book, wiring[h], r))
              for r in range(1, len(books[0]))]
    start = frames[0]
    route = []
    if guess is not None:
        i, sense = guess
        for _ in frames:
            route.append(i)
            i = step(edges, i, sense)
    authors = {i//3 for i in route}
    for h, book in enumerate(books):
        if h not in authors and any(book[r][0][0] != quiet(r) for r in range(1, len(book)-1)):
            raise ValueError("Quiet reference changed")
    for r, frame in enumerate(frames):
        expected = [route[r]] if route else []
        if [j for j, x in enumerate(frame) if not x] != expected or frame != start:
            raise ValueError("Missed vacancy or tag")
        nxt = [0]*len(edges)
        for j, x in enumerate(start):
            nxt[step(edges, j, -1)] = -x
        start = tuple(nxt)
    return frames, route


def measure(near, books, frames, route, sizes, r):
    address = route[r-1]
    h, k = divmod(address, 3)
    s = next(j+1 for j in range(r, len(frames)) if frames[j][address] == 0)
    a = clocks.stamp(near, h, k, books[h], r, sizes)
    b = clocks.stamp(near, h, k, books[h], s, sizes)
    width = max(len(a.ring), len(a.spare))-2
    if (r+width-1 if r == 1 else r) >= s-width+1:
        raise ValueError("Overlapping clock windows")
    maximum = len(frames)-1
    options = clocks.intervals(a, b, maximum)
    bad = replace(b, turn=clocks.quarter(b.turn, 1))
    wrong, wrong_spare = clocks.intervals(a, bad, maximum)[2:]
    true = s-r
    if true != sizes[address] or any(true not in values for values in options) or true in wrong:
        raise ValueError("Return or calibration test failed")
    for extra, values in enumerate(options[2:]):
        if clocks.unique_for_range(a, maximum, bool(extra)) != (len(values) == 1):
            raise ValueError("Different prediction of aliasing")
    return [h, true, *map(len, options), len(wrong)], (*options[2:], wrong, wrong_spare)


def compare(i, group):
    rows, phases = zip(*group, strict=True)
    (h, true), (j, other) = [row[:2] for row in rows]
    if true != other or h == j:
        raise ValueError("Mismatch between observers")
    common = [a & b for a, b in zip(*phases, strict=True)]
    aliases = [[i, row[0], sorted(values[1]), sorted(partner[1])]
               for row, values, partner in zip(rows, phases, reversed(phases), strict=True)
               if len(values[1]) > 1]
    return tuple(map(len, common)), aliases


def schedule(edges, level):
    base = 49000000+10000*level
    for i, outgoing in enumerate(edges):
        yield base+i, [j for j in range(len(edges)) if j != outgoing]
    yield base+1000, list(range(len(edges)))


def batch(kernel, pool, level):
    near = law.network.levels()[level][0].across.tolist()
    edges = links(near)
    table = catalogue(edges)
    sizes = {j: len(row) for row in blind.cycles(edges) for j in row}
    args = list(schedule(edges, level))
    digest = sha256()
    rows, joint, unresolved = [], Counter(), []
    for i, (line, data) in enumerate(order.verified(kernel, "agreement", args, pool, level=level)):
        books = data["books"]
        if near != data["near"] or len(books[0]) != (7, 13)[level]:
            raise ValueError("Wrong chart")
        digest.update(line)
        guess = table[signature(books)]
        expected = (i, -1) if i < len(edges) else None
        if guess != expected:
            raise ValueError("Wrong inferred launch")
        frames, route = check(books, near, edges, guess)
        if route:
            group = [measure(near, books, frames, route, sizes, r)
                     for r in ((4, 5) if level else (1,))]
            rows.extend(row for row, _ in group)
            if level:
                widths, cases = compare(i, group)
                joint[widths] += 1
                unresolved.extend(cases)
    return dict(level=level, books=digest.hexdigest(), count=len(args), readings=len(rows),
                joint=[[*key, n] for key, n in sorted(joint.items())], aliases=unresolved,
                unique=[sum(row[j] == 1 for row in rows) for j in range(2, 6)],
                false_excluded=sum(row[6] == 0 for row in rows),
                counts=[[*key, n] for key, n in sorted(Counter(tuple(x[1:]) for x in rows).items())])


def experiment(kernel):
    with Pool(8) as pool:
        return [batch(kernel, pool, level) for level in (0, 1)]


if __name__ == "__main__":
    print(json.dumps(experiment(sys.argv[1]), indent=2))
