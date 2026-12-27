"""What can twenty listeners locate from the turns they hear?"""

from hashlib import sha256
import json
from multiprocessing import Pool
import sys

from . import correction, finite, trial
from ..echo import blind, chart
from ... import law, order, reader
from ...motion.chart import links


def listeners(near, edges):
    corners = {x//3 for row in blind.cycles(edges) if len(row) == 5 for x in row}
    authors = {j: (h, slot) for h, row in enumerate(near) if h not in corners
               for slot, j in enumerate(row)}
    if set(authors) != corners or len(corners) != 60 or len(near) != 80:
        raise ValueError("No direct partition into twenty groups")
    return authors


def catalogue(near, edges, authors):
    _, paths = finite.unrestricted(edges)
    rows = []
    for path in paths:
        key = tuple(tuple(h for h in row if h in authors) for row in finite.turns(near, path))
        rows.append((key, path[1:10]))
    rows.sort()
    # The longest prefix with conflicting answers occurs across an adjacent boundary.
    required = [0]*9
    for (a, x), (b, y) in zip(rows, rows[1:]):
        if x != y:
            length = next(i for i, (p, q) in enumerate(zip(a, b, strict=True), 1) if p != q)
            for i, (p, q) in enumerate(zip(x, y, strict=True)):
                if p != q:
                    required[i] = max(required[i], length)
    tables = [{} for _ in required]
    for key, path in rows:
        for i, pair in enumerate(path):
            if tables[i].setdefault(key[:required[i]], pair) != pair:
                raise ValueError("More than one pair remains")
    return list(zip(required, tables, strict=True))


def hear(books, authors):
    return tuple(tuple(sorted(j for j, (h, slot) in authors.items()
                              if books[h][t+1][1][slot][0] != trial.quiet(t)))
                 for t in range(1, 12))


def decode(index, heard):
    return [mapping[heard[:n]] for n, mapping in index]


def translated(mapping, x):
    h, k = divmod(x, 3)
    peer, offset = mapping[h]
    return 3*peer+(offset+k) % 3


def experiment(kernel):
    near = law.network.levels()[1][0].across.tolist()
    edges, wiring = links(near), reader.wiring(near)
    authors = listeners(near, edges)
    index = catalogue(near, edges, authors)
    original, fresh = sha256(), sha256()
    maps = list(order.charts(near))
    if {m[0][0] for m in maps} != set(authors) or len(maps) != 60:
        raise ValueError("Missing translation")
    args = [(49200000+i, [x for x in range(240) if edges[x] not in (i, 3*(i//3)+(i+1) % 3)])
            for i in range(240)]
    probes = [(49300000+12*a+b, [x for x in range(240)
               if edges[x] not in (translated(m, 0), translated(m, 21))])
              for a, m in enumerate(maps) for b in range(12)]
    answers = [{} for _ in maps]
    positives = [0]*len(maps)
    with Pool(8) as pool:
        for i, (line, data) in enumerate(order.verified(kernel, "agreement", args+probes, pool)):
            books = data["books"]
            if data["near"] != near or len(books[0]) != 13:
                raise ValueError("Unexpected chart")
            key = hear(books, authors)
            guess = decode(index, key)
            if guess != [correction.vacancies(books, wiring, t) for t in range(2, 11)]:
                raise ValueError("Missed location")
            if i < len(args):
                original.update(line)
                continue
            fresh.update(line)
            a = (i-len(args))//12
            m = maps[a]
            h, k = divmod(translated(m, 41), 3)
            positive = chart.inputs(books[h], wiring[h], 1)[k] == 1
            corner = m[0][0]
            if (corner in key[-1]) != positive:
                raise ValueError("Wrong turn at the last report")
            positives[a] += int(positive)
            signature = key[:-1]+(tuple(j for j in key[-1] if j != corner),)
            claim = signature, guess[-1]
            if answers[a].setdefault(positive, claim) != claim:
                raise ValueError("Other signs changed this comparison")
    for group in answers:
        if len(group) == 2:
            (a, x), (b, y) = group.values()
            if a != b or x == y:
                raise ValueError("Missing report did not conceal the path difference")
    return dict(original=original.hexdigest(), books=fresh.hexdigest(),
                listeners=sorted({h for h, _ in authors.values()}),
                required=[n for n, _ in index], positives=positives,
                both=sum(len(row) == 2 for row in answers), pairs=9*(len(args)+len(probes)))


if __name__ == "__main__":
    print(json.dumps(experiment(sys.argv[1]), indent=2))
