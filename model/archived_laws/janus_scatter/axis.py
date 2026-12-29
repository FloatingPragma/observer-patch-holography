"""An axis lottery read from a later route or an unlabelled first reply."""

from collections import Counter
from hashlib import sha256
import json
from math import fsum, log, sqrt
from multiprocessing import Pool
import sys

from . import law, order, reader, trial


def target(p, m, b):
    # Reversing p leaves the axis label unchanged.
    return law.turn.orientation(b, m, p) * law.network.side(m, p)


def observe(near, h, book):
    p, x, y = reader.turn.inputs(near, h, book[1][1])
    if not law.turn.janus.aligned(x, y):
        return
    m, b = map(reader.turn.signed, book[1][0][1:3])
    s = target(p, m, b)
    if not s:
        return
    word = book[2][0]
    route = word[0]
    _, right, left = reader.turn.inputs(near, h, book[2][1])
    a = reader.turn.signed(word[1+2*((-route) % 3)])
    # Dot products are +/-1 or +/-1/sqrt(5). Save only their exact classes.
    def code(v):
        return law.network.side(a, v)*(2 if law.turn.janus.aligned(a, v) else 1)

    yield s, route, code(left), code(right)


def value(code):
    return code/2 if abs(code) == 2 else code/sqrt(5)


def report(rows):
    n = sum(row[-1] for row in rows)
    if not n:
        raise ValueError("No retained comparisons")
    for route_score in (True, False):
        terms, squares = [], []
        for s, route, left, right, count in rows:
            w = route if route_score else value(left)-value(right)
            terms.append(s*w*count)
            squares.append(w*w*count)
        yield fsum(terms)/n, sqrt(2*log(160)*fsum(squares))/n


def replay(kernel, pool, series):
    digest = sha256()
    counts = Counter()
    args = [(seed, None) for seed in range(series["first"], series["first"]+series["count"])]
    for line, data in order.verified(kernel, "scatter", args, pool, series["level"]):
        digest.update(line)
        for h, book in enumerate(data["books"]):
            counts.update(observe(data["near"], h, book))
    if digest.hexdigest() != series["digest"]:
        raise ValueError("Different alignment series")
    return dict(level=series["level"], digest=series["digest"],
                counts=[[*key, value] for key, value in sorted(counts.items())])


if __name__ == "__main__":
    if sys.argv[1] == "--report":
        for row in json.loads((trial.HERE / "axis.json").read_text()):
            print(row["level"], sum(x[-1] for x in row["counts"]), list(report(row["counts"])))
    else:
        runs = json.loads((trial.HERE / "alignment.json").read_text())["runs"]
        with Pool(6) as pool:
            result = [replay(sys.argv[1], pool, r) for r in runs if r["rule"] == "scatter"]
        print(json.dumps(result, separators=(",", ":")))
