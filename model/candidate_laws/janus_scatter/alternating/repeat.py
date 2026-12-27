"""Audit the failed route comparison, then repeat on disjoint bookings."""

from hashlib import sha256
import json
from multiprocessing import Pool
import sys

from . import passage, trial
from .. import law, order, reader
from ..motion.chart import links


def fresh():
    for j in range(4096):
        base = 44800000+100*j
        seed = next(s for s in range(base, base+100) if trial.first_tag(s, 14) == -1)
        yield seed, [14]


def votes(near, books):
    """Infer forwarding directly from prior masks, without using the route field."""
    path = passage.RINGS[20]
    mask = 0
    for i, h in enumerate(path[1:-1], 1):
        previous = books[h][i+1][0]
        n = sum(bool(v & 2) for v in previous[2::2])
        vote = 1 if n >= 2 else -1
        if books[h][i+2][0][0] != vote:
            raise ValueError("Turn inconsistent with mask majority")
        target = near[h].index(path[i+1])
        if near[h][(target+vote) % 3] == path[i-1]:
            mask |= 1 << (i-1)
    return mask


def table(kernel, near, pool, args):
    wiring, edges = reader.wiring(near), links(near)
    digest = sha256()
    counts = [0]*8
    for line, data in order.verified(kernel, "alternating", args, pool):
        digest.update(line)
        books = data["books"]
        if data["near"] != near or any(len(book) != 13 for book in books):
            raise ValueError("Wrong chart or coverage")
        passage.verify(books, wiring, edges, -1)
        counts[votes(near, books)] += 1
    return dict(books=digest.hexdigest(), counts=counts)


def experiment(kernel):
    near = law.network.levels()[1][0].across.tolist()
    with Pool(8) as pool:
        old = table(kernel, near, pool, list(passage.launches(-1)))
        new = table(kernel, near, pool, list(fresh()))
    return dict(original=old, repeat=new)


if __name__ == "__main__":
    print(json.dumps(experiment(sys.argv[1]), indent=2))
