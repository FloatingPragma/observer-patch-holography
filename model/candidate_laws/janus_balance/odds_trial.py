"""Calibrate on the small set of reserved signs. Read every sign from a peer copy."""

from argparse import ArgumentParser
from collections import Counter
from hashlib import sha256
import json

from ..janus import network
from ..janus_exchange.audit import check, digest
from . import odds, odds_replay


def pages(book, other):
    return [dict(entry.received)[other].page for entry in book[1:]]


def history(local, other):
    """Compare local outgoing masks with copies received from the other home."""
    count = 0
    for i in range(5, len(other)-1, 2):
        count += local[i].reply.page.x != other[i].x
        yield count


def read(books, counts, pilot):
    left, right = [{h: v for entry in log for h, v in entry.new} for log in (books[0], books[-1])]
    check(len(left) == len(books) and left == right)
    level = int(len(books) == 80)
    for h, peer in enumerate(odds.partners(level)):
        received = pages(books[h], peer)
        copied = pages(books[peer], h)
        check(copied[0] == left[h].page)
        path = tuple(history(books[h], received))
        check(path == tuple(history(books[peer], copied)))
        w = [p.w for p in copied]
        counts["contrast", -w[2]*w[4]] += 1
        counts["contrast", w[3]*w[5]] += 1
        if pilot:
            if path[0]:
                counts["angle", w[4]*w[6]] += 1
            continue
        name = "plus" if copied[0].x > 0 else "minus"
        counts["a", -w[1]*w[2]] += 1
        counts[name, -w[1]*w[3]] += 1
        for i, n in enumerate(path):
            if n == 0:
                t = 6+2*i
                check(w[t:t+2] == w[t-2:t])
        if path:
            counts["A", path[-1], w[8]*w[10]] += 1
            counts[name, path[-1], w[9]*w[11]] += 1


def collect(level, pilot):
    if pilot and level != 1:
        raise ValueError("Calibration needs an advance")
    start, size = (18800000, 192) if pilot else ((18820000, 256) if level else (18810000, 80))
    totals = Counter()
    sha = sha256()
    for seed in range(start, start+size):
        books = odds.settle(level, seed, seed % 3)
        if seed == start:
            for order in range(3):
                check(books == odds.settle(level, seed, order))
        odds_replay.inspect(level, seed, books)
        sha.update(bytes.fromhex(digest(books)))
        read(books, totals, pilot)

    def cells(*keys):
        return [totals[(*keys, i)] for i in (-1, 1)]

    keys = ("contrast", "angle") if pilot else ("contrast", "a", "plus", "minus")
    row = dict(homes=len(books), start=start, size=size, sha256=sha.hexdigest(),
               atlas=network.levels()[level][1].mesh[0]["native_sha256"],
               initial={key: cells(key) for key in keys})
    if level and not pilot:
        row["final"] = {key: [cells(key, n) for n in range(4)]
                        for key in ("A", "plus", "minus")}
    return row


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--held", action="store_true")
    held = parser.parse_args().held
    result = [collect(level, False) for level in (0, 1)] if held else collect(1, True)
    print(json.dumps(result, indent=2))
