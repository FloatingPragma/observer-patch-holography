"""Two visible modular scores on the same random opening contrasts."""

from collections import Counter
from hashlib import sha256
import json
from math import log, sqrt
from multiprocessing import Pool
import sys

from . import alignment, order, panels, reader


FIRST, COUNT = 44250000, 8192
CONTACTS = ((2, 9, 8), (0, 3, 1))


def scores(near, observed, contacts):
    """Only the observer's own three-receipt fragment enters the two detectors."""
    size = sum(1 for _ in panels.recover(near, observed))
    if not size or size & (size-1):
        raise ValueError("Unexpected class size")
    left, right, target = contacts
    pair = tuple(reader.permute(observed[h][0])[near[h].index(target)] for h in (left, right))
    return size.bit_length()-1, int(pair == (-1, 1))


def observe(data):
    near, books = data["near"], data["books"]
    edges = reader.wiring(near)
    measures = []
    for group, contacts in zip(panels.groups(20), CONTACTS, strict=True):
        observed = {h: tuple(alignment.received(books[h], edges[h], r) for r in (1, 2, 3))
                    for h in group}
        measures.append(scores(near, observed, contacts))
    source = reader.labels(books[4][0][0])
    for k in (0, 2):
        j, back = edges[4][k]
        if source[k] != alignment.received(books[j], edges[j], 1)[back]:
            raise ValueError("Different source receipt")
    return (source[0], source[2], *measures[0], *measures[1])


def experiment(kernel):
    counts = Counter()
    digest = sha256()
    args = [(seed, None) for seed in range(FIRST, FIRST+COUNT)]
    with Pool(8) as pool:
        for line, data in order.verified(kernel, "scatter", args, pool, level=0):
            digest.update(line)
            counts[observe(data)] += 1
    return dict(first=FIRST, count=COUNT, digest=digest.hexdigest(),
                records=[[*key, counts[key]] for key in sorted(counts)])


def report(result):
    n = result["count"]
    for column in range(2, 6):
        centre, variance, limit = (0.25, 0.75, 2) if column % 2 else (1.5, 4.5, 10)
        value = sum((x[0]+x[1])*(centre-x[column])*x[-1] for x in result["records"])/n
        error = sqrt(2*variance*log(160)/n)+2*limit*log(160)/(3*n)
        yield value, error


if __name__ == "__main__":
    if sys.argv[1] == "--report":
        print(list(report(json.loads((order.trial.HERE / "response.json").read_text()))))
    else:
        print(json.dumps(experiment(sys.argv[1]), separators=(",", ":")))
