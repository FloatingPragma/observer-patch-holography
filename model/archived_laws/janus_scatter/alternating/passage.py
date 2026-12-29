"""Two remote readers of the alternating Janus Scatter control."""

from collections import Counter
from hashlib import sha256
import json
from math import sqrt
from multiprocessing import Pool
import sys

from . import trial
from .. import law, order, reader
from ..motion.chart import links

RINGS = {19: (17, 10, 11, 8, 16), 20: (1, 3, 2, 22, 23)}
BINS = (-1, -1/sqrt(5), 1/sqrt(5), 1)
N = 1024


def paths():
    for h, row in RINGS.items():
        yield h, row
        yield h, row[::-1]


def launches(tag):
    for j in range(N):
        start = 44500000 + 100*(N*int(tag > 0) + j)
        seed = next(s for s in range(start, start+100) if trial.first_tag(s, 14) == tag)
        yield seed, [14]


def local(near, h, row, early, late):
    """Just this home's direct messages on receipts 3 and 7."""
    a, b, _, d, e = row
    sent = early[near[h].index(a)]
    heard = late[near[h].index(e)]
    k = (near[a].index(b) + sent[0]) % 3
    p = reader.turn.signed(sent[2+2*k])
    q = reader.turn.signed(heard[1+2*near[e].index(d)])
    return reader.turn.dot(p, q)


def connects(near, row, authors):
    """Separate control using the three authors' published turns."""
    for i, delta in enumerate(authors, 1):
        peers = near[row[i]]
        if peers[(peers.index(row[i-1])-delta) % 3] != row[i+1]:
            return False
    return True


def verify(books, wiring, edges, tag):
    expected = ((edges[14], tag),)
    protected = {j for h in RINGS for j, _ in wiring[h]} | set(RINGS)
    for r in range(1, 13):
        found = tuple((3*h+k, b) for h, book in enumerate(books)
                      for k, b in trial.read(book, r, wiring[h]))
        if found != expected or found[0][0]//3 in protected:
            raise ValueError(f"Unexpected sign passage at receipt {r}")
        expected = trial.advance(edges, found, True)


def batch(kernel, near, pool, tag):
    wiring, edges = reader.wiring(near), links(near)
    digest = sha256()
    scores = [Counter() for _ in paths()]
    counts = [0 for _ in paths()]
    args = list(launches(tag))
    for line, data in order.verified(kernel, "alternating", args, pool):
        books = data["books"]
        if near != data["near"] or any(len(book) != 13 for book in books):
            raise ValueError("Wrong chart or coverage")
        digest.update(line)
        for i, (h, row) in enumerate(paths()):
            book = books[h]
            scores[i][local(near, h, row, book[3][1], book[7][1])] += 1
            authors = [books[j][r][0][0] for r, j in enumerate(row[1:-1], 3)]
            counts[i] += connects(near, row, authors)
        verify(books, wiring, edges, tag)
    if any(sum(s[x] for x in BINS) != N for s in scores):
        raise ValueError("Incomplete readings")
    return dict(tag=tag, count=N, books=digest.hexdigest(),
                dots=[[s[x] for x in BINS] for s in scores], routes=counts)


def experiment(kernel):
    near = law.network.levels()[1][0].across.tolist()
    with Pool(8) as pool:
        return [batch(kernel, near, pool, tag) for tag in (-1, 1)]


if __name__ == "__main__":
    print(json.dumps(experiment(sys.argv[1]), indent=2))
