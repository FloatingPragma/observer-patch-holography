"""Reconstruct the contacts and the propagation response independently."""

from collections import Counter
from hashlib import sha256
import json
from multiprocessing import Pool
import sys

from . import fit
from ... import law, order, reader


def slots(word):
    labels = reader.labels(word)
    if not word[0]:
        return tuple(0 if sign > 0 else (1 if word[k+1] & 1 else -1)
                     for k, sign in enumerate(labels))
    return tuple(0 if sign > 0 else reader.y(word[1+2*((k+word[0]) % 3)])
                 for k, sign in enumerate(labels))


def inputs(book, wiring, r):
    return tuple(slots(word)[k] for word, (_, k) in zip(book[r][1], wiring, strict=True))


def collect(kernel, pool, level, first, n, digest):
    near = law.network.levels()[level][0].across.tolist()
    wiring = reader.wiring(near)
    args = [(seed, None) for seed in range(first, first+n)]
    for line, data in order.verified(kernel, "echo", args, pool, level=level):
        if near != data["near"] or len(data["books"][0]) != (7, 13)[level]:
            raise ValueError("Unexpected coverage")
        digest.update(line)
        yield wiring, data["books"]


def measure(wiring, books):
    arrivals = tuple(tuple(inputs(book, row, r) for book, row in zip(books, wiring, strict=True))
                     for r in range(1, 13))
    turns = tuple(sum((book[r][0][0] < 0) << h for h, book in enumerate(books))
                  for r in range(1, 12))
    return arrivals, turns


def compare(mapping, matrices):
    if tuple(matrices[0]) != tuple(1 << i for i in range(80)):
        raise ValueError("Unexpected immediate response")
    timing = Counter()
    for i in range(80):
        peers = {j//3 for j in mapping[3*i:3*i+3]}
        if len(peers) != 3 or matrices[1][i] != sum(1 << j for j in peers | {i}):
            raise ValueError("Different charts")
        for j in range(80):
            if any(((m[i] >> j) ^ (m[j] >> i)) & 1 for m in matrices):
                raise ValueError("Asymmetric response")
            delay = next((r for r, m in enumerate(matrices) if m[i] & (1 << j)), -1)
            timing[delay] += 1
    return sorted(timing.items())


def score(guess, observed):
    trips, turns = guess
    true, reports = observed
    errors = sum(x != y for a, b in zip(trips[1:], true[1:], strict=True)
                 for s, t in zip(a, b, strict=True) for x, y in zip(s, t, strict=True))
    return errors, sum((x ^ y).bit_count() for x, y in zip(turns, reports, strict=True))


def experiment(kernel):
    small, large, withheld = sha256(), sha256(), sha256()
    with Pool(8) as pool:
        replies = fit.dictionary(
            (inputs(books[0], wiring[0], r), slots(books[0][r][0]))
            for wiring, books in collect(kernel, pool, 0, 45600000, 256, small)
            for r in range(1, 6))
        sent, heard, readings = [], [], []
        for wiring, books in collect(kernel, pool, 1, 45610000, 128, large):
            arrivals, turns = measure(wiring, books)
            sent.append(tuple(x for book in books for x in slots(book[1][0])))
            heard.append(tuple(x for row in arrivals[1] for x in row))
            readings.append((tuple(map(fit.parity, arrivals[:11])), turns))
        mapping = fit.match(sent, heard)
        matrices = fit.recover(80, readings)
        timing = compare(mapping, matrices)
        swapped = (mapping[1], mapping[0], *mapping[2:])
        trials = ((mapping, matrices), (swapped, matrices), (mapping, matrices[:2]))
        totals = [[0, 0] for _ in trials]
        for wiring, books in collect(kernel, pool, 1, 45620000, 256, withheld):
            first = tuple(inputs(book, row, 1) for book, row in zip(books, wiring, strict=True))
            guesses = [fit.predict(first, pairs, replies, model, 11) for pairs, model in trials]
            true = measure(wiring, books)
            for total, guess in zip(totals, guesses, strict=True):
                x, y = score(guess, true)
                total[0] += x
                total[1] += y
    return dict(train20=small.hexdigest(), train80=large.hexdigest(), test80=withheld.hexdigest(),
                timing=timing, errors=totals, contacts=list(mapping),
                response=sha256(b"".join(x.to_bytes(10, "little") for m in matrices for x in m)).hexdigest())


if __name__ == "__main__":
    print(json.dumps(experiment(sys.argv[1]), indent=2))
