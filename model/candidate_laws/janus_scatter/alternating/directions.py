"""Follow the signal using directions of fresh replies with both pulses hidden."""

from collections import Counter
from hashlib import sha256
import json
from math import fsum, log1p
from multiprocessing import Pool
import sys

from . import reader, trial
from .. import law, order, panels
from .. import reader as signs
from ..repair.dates import strip
from ..motion.chart import links


def interpret(tables, groups, scores):
    """Only sums of angular log ratios. No true rule or sign readings."""
    guesses = []
    for row in scores:
        if any(abs(x) <= 1e-10 for x in row):
            raise ValueError("Unresolved site")
        guesses.append(tuple(h for h, s in enumerate(row) if s > 0))
    forecasts = []
    for table, g in zip(tables, groups, strict=True):
        key = tuple(sum(1 << h for h in hits if h in g) for hits in guesses[:6])
        forecasts.append(reader.decode(table, key) if key in table else None)
    return forecasts, guesses


def launches(i, tag):
    for j in range(256):
        start = 44390000+100*(256*i+j)
        seed = next(s for s in range(start, start+100) if trial.first_tag(s, 14) == tag)
        yield seed, [14]


def angular(near, books):
    for r in range(2, 12):
        row = []
        for h, book in enumerate(books):
            x = signs.turn.evidence(*strip(near, h, book[r]))
            row.append(log1p(x/2)-log1p(-x/2))
        yield row


def receipts(wiring, books):
    return tuple(tuple(3*h+k for h, book in enumerate(books)
                       for k, _ in trial.read(book, r, wiring[h])) for r in range(1, 13))


def batch(kernel, near, pool, i, rule, tag):
    wiring = signs.wiring(near)
    digest = sha256()
    evidence, withheld = [], Counter()
    args = list(launches(i, tag))
    for line, data in order.verified(kernel, rule, args, pool):
        if near != data["near"] or any(len(book) != 13 for book in data["books"]):
            raise ValueError("Different chart or coverage")
        digest.update(line)
        evidence.append(list(angular(near, data["books"])))
        withheld[receipts(wiring, data["books"])] += 1
    scores = [[fsum(values) for values in zip(*row, strict=True)]
              for row in zip(*evidence, strict=True)]
    groups = panels.groups(80)
    tables = reader.candidates(links(near), groups)
    forecasts, guesses = interpret(tables, groups, scores)
    if len(withheld) != 1 or sum(withheld.values()) != 256:
        raise ValueError("Repeated launch changed path")
    path, = withheld
    if any(len(row) != 1 for row in path):
        raise ValueError("Wrong number of arrivals")
    homes = [row[0]//3 for row in path]
    matched = [a is not None and a["rule"] == {rule == "alternating"} and a["suffix"] == {path[6:]}
               for a in forecasts]
    hits = [(h,) == found for h, found in zip(homes[:10], guesses, strict=True)]
    margins = [(x if h == homes[r] else -x, r+1, h)
               for r, row in enumerate(scores) for h, x in enumerate(row)]
    return dict(rule=rule, tag=tag, count=len(evidence), books=digest.hexdigest(),
                addresses=[row[0] for row in path], matches=matched, located=hits,
                positive=[list(row) for row in guesses], weakest=min(margins),
                errors=sum(x <= 0 for x, _, _ in margins),
                reversed_errors=sum(x >= 0 for x, _, _ in margins))


def experiment(kernel):
    near = law.network.levels()[1][0].across.tolist()
    with Pool(8) as pool:
        return [batch(kernel, near, pool, i, rule, tag)
                for i, (rule, tag) in enumerate((
                    ("alternating", -1), ("alternating", 1), ("routed", -1)))]


if __name__ == "__main__":
    print(json.dumps(experiment(sys.argv[1]), separators=(",", ":")))
