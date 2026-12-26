"""Read the centre's delivered products independently on both sides."""

from collections import Counter
from hashlib import sha256
import json

from ..janus import network
from ..janus_exchange.audit import check, digest
from . import five, five_replay, odds_trial


def read(book, middle):
    reports = odds_trial.pages(book, middle)
    tag = {2: "X", 4: "Y", 11: "Z"}[reports[7].q]
    return tag, tuple(row.w for row in reports[9:12])


def collect(cut):
    start = 22510000 if cut else 22500000
    size = 375
    sha = sha256()
    counts = Counter()
    for seed in range(start, start+size):
        setting = five.SETTINGS[(seed-start) % 5]
        books = five.settle(seed, seed % 3, setting, cut)
        if seed == start:
            for order in range(3):
                check(books == five.settle(seed, order, setting, cut))
        five_replay.inspect(seed, setting, cut, books)
        sha.update(bytes.fromhex(digest(books)))
        for _, left, middle, right, _ in five.paths():
            tag, signs = read(books[left], middle)
            check(tag == setting[1] and read(books[right], middle) == (tag, signs))
            width = len(WORDS[setting])
            counts.update((word, sign) for word, sign in zip(WORDS[setting], signs[:width], strict=True))
    return dict(start=start, size=size, cut=cut, homes=80, paths=len(five.paths()),
                atlas=network.levels()[1][1].mesh[0]["native_sha256"],
                sha256=sha.hexdigest(),
                counts={word: [counts[word, -1], counts[word, 1]]
                        for names in WORDS.values() for word in names})


WORDS = dict(XXX=("P", "S", "PS"), YXX=("Q", "QS"), XYY=("R", "PR"),
             ZZY=("-PQR",), YZZ=("-QRS",))


if __name__ == "__main__":
    print(json.dumps([collect(cut) for cut in (False, True)], indent=2))
