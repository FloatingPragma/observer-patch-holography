"""Identify the launch in a restricted menu from angular observations only."""

from collections import Counter
from hashlib import sha256
import json
from math import fsum, log2, sqrt
from pathlib import Path

from ..janus_carry.trial import check, encoded, neighbours
from . import law, reader, trial

RECORD = Path(__file__).with_name("search.json")
CLASSES = ("same", "opposite", "acute", "obtuse")


def angles(x, y):
    return (
        (1+3*x+8*y)/12, (1-3*x+2*y)/12,
        5*(1-y+3*(x-y)/sqrt(5))/12, 5*(1-y-3*(x-y)/sqrt(5))/12,
    )


END = (angles(1/16, 1/64), angles(1/4, 1/8))
PATH = ((1/256, 15/256, 15/256, 225/256), (1/6, 0, 5/16, 25/48))


def reports(book):
    """Endpoint class and two turns. No source or contact labels."""
    result = []
    for old, new in zip(book, book[1:]):
        if not new.reply:
            continue
        endpoint = CLASSES.index(reader.observe(old.reply, new.reply))
        p = law.signed(old.reply[-1])
        q, r = map(law.signed, new.reply[:2])
        result.append((endpoint, 2*int(p != q) + int(q != r)))
    return result


def responses(near, length):
    """At each home and position return the set of sources giving short duration."""
    x = prior = [1 << i for i in range(len(near))]
    predictions = []
    for _ in range(length):
        odd = [x[h] ^ x[a] ^ x[b] ^ x[c] for h, (a, b, c) in enumerate(near)]
        predictions.append(odd)
        x, prior = [p ^ o for p, o in zip(prior, odd, strict=True)], x
    return predictions


def posterior(messages, patterns, table):
    """Index n is the empty launch. Only the visible prefix is used."""
    n = len(messages)+1
    scores = []
    for h in range(n+1):
        counts = Counter()
        for j, prefix in enumerate(messages, 1):
            for t, label in enumerate(prefix):
                if (patterns[t][j] >> h) & 1:
                    counts[label] += 1
        # The likelihood of the empty launch is a common nonzero factor.
        if any(table[1][k] == 0 for k in counts):
            scores.append(float("-inf"))
        else:
            scores.append(fsum(v*log2(table[1][k]/table[0][k]) for k, v in counts.items()))
    best = max(scores)
    ties = [h for h, s in enumerate(scores) if best-s <= 1e-10]
    weights = [2**(s-best) for s in scores]
    total = fsum(weights)
    return (ties[0] if len(ties) == 1 else None), [w/total for w in weights]


def predict(weights, sources):
    prob = fsum(w for j, w in enumerate(weights) if sources >> j & 1)
    return [(1-prob)*p+prob*q for p, q in zip(*END, strict=True)]


def collect(level):
    if not __debug__:
        raise RuntimeError("Enable assertions for settlement checks")
    near = neighbours(level)
    n = len(near)
    cutoff = (3, 7)[level]
    patterns = responses(near, (5, 11)[level])
    first = (14804000, 14805000)[level]
    count = (4, 2)[level]*(n+1)
    prior = [1/(n+1)]*(n+1)
    held = [word[0] for word in patterns[cutoff:]]
    baseline = [predict(prior, s) for s in held]
    pages, journals = sha256(), sha256()
    scores = [Counter(), Counter()]
    gains = [[], []]

    def settle(seed, launch):
        books = law.settle(level, seed, order=seed%3, launch=launch)
        check(books, near)
        trial.verify_field(books, near, launch)
        pages.update(encoded(books))
        journals.update(sha256(repr(books).encode("ascii")).digest())
        return books

    for i in range(count):
        truth = (i-1) % (n+1)
        books = settle(first+i, (1 << truth) if truth < n else 0)
        visible = [reports(book)[:cutoff] for book in books[1:]]
        for k, table in enumerate((END, PATH)):
            observations = [[pair[k] for pair in stream] for stream in visible]
            guess, weights = posterior(observations, patterns[:cutoff], table)
            forecasts = [predict(weights, s) for s in held]
            reserved = [pair[0] for pair in reports(books[0])[cutoff:]]
            gain = fsum(log2(f[j]/b[j]) for f, b, j in zip(forecasts, baseline, reserved, strict=True))
            gains[k].append(gain)
            label = "tie" if guess is None else "correct" if guess == truth else "miss"
            scores[k][label] += 1
        if i == 1:
            complement = settle(first+i, (1 << n)-2)
            for x, y in zip(books, complement, strict=True):
                for a, b in zip(x[:-1], y[:-1], strict=True):
                    assert list(map(law.signed, a.reply)) == list(map(law.signed, b.reply))
                    assert law.field(a.reply) == -law.field(b.reply)
    for result, values in zip(scores, gains, strict=True):
        result["gain_bits"] = round(fsum(values), 6)
    return dict(first=first, count=count, scores=scores, pages=pages.hexdigest(),
                journals=journals.hexdigest())


if __name__ == "__main__":
    print(json.dumps([collect(l) for l in (0, 1)], indent=2))
