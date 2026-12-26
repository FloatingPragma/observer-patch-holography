"""Infer a contact's response from one local prefix and time a separate reply."""

from collections import Counter
import json
from pathlib import Path

from ..janus_carry.trial import bit
from . import trial

PAIRS = ((0, 3), (20, 23), (58, 59), (1, 6))
RECORD = Path(__file__).with_name("pilot.json")


def local(book):
    # At t=0 read the launch. The next entry includes its peers' launches.
    own = tuple(bit(e.reply) for e in book[1:-1])
    heard = tuple(tuple(bit(word) for _, word in e.received) for e in book[2:-1])
    return own, heard


def actions(own, heard):
    """Two possible actions per contact for the next local word."""
    diff = tuple(sum((x ^ a) << i for i, a in enumerate(row))
                 for x, row in zip(own, heard, strict=True))
    earlier = 0
    for d in diff[-2::-2]:
        earlier ^= d
    return diff[-1], earlier


def next_bit(own, candidates, mark):
    direct, stored = candidates
    active = (direct & ~mark) ^ (stored & mark)
    return own[max(0, len(own)-2)] ^ (active.bit_count() & 1)


def calibrate(own, heard):
    if (len(own), len(heard)) != (7, 6):
        raise ValueError("Expected the six calibration decisions")
    options = set(range(8))
    for k in range(1, 7):
        a = actions(own[:k], heard[:k])
        options = {m for m in options if next_bit(own[:k], a, m) == own[k]}
    if not options:
        raise ValueError("Inconsistent local prefix")
    return options


def costs(options, slot):
    return {1 + ((m >> slot) & 1) for m in options}


def inspect(book, count):
    own, heard = local(book)
    choices = calibrate(own[:7], heard[:6])
    count[f"options_{len(choices)}"] += 1
    for k in range(7, 11):
        a = actions(own[:k], heard[:k])
        for i in range(3):
            values = {(a[m >> i & 1] >> i) & 1 for m in choices}
            count["actions_known"] += len(values) == 1
        predictions = {next_bit(own[:k], a, m) for m in choices}
        assert own[k] in predictions
        count["predicted" if len(predictions) == 1 else "abstained"] += 1
        count["immediate_errors"] += next_bit(own[:k], a, 0) != own[k]
    return {j: costs(choices, i) for i, (j, _) in enumerate(book[2].received)}


def fit(options, arrival):
    return {(p, arrival - 2*p) for p in options if 2*p < arrival}


def collect():
    pilot, release = trial.Batch(14711000), trial.Batch(14712000)
    calibration, returns = Counter(), Counter()
    for i in range(16):
        books, _ = pilot.settle()
        choices = [inspect(b, calibration) for b in books]
        opening = sum(bit(b[0].reply) << j for j, b in enumerate(books))
        for h, row in enumerate(choices):
            for j, options in row.items():
                p = 1 + (((opening >> h) ^ (opening >> j)) & 1)
                assert p in options and p in choices[j][h]
                calibration["cost_known"] += len(options) == 1
                if h < j:
                    calibration["both_known"] += len(options) == len(choices[j][h]) == 1
        u, v = PAIRS[i % 4]
        for k, (h, j) in enumerate(((u, v), (v, u))):
            wait = 1 + (7*(2*i+k) + 3) % 5
            passive = trial.trace(release.run(opening, 1 << h), h)
            records, columns = release.settle(opening, 1 << h, (j, wait))
            arrival = trial.changed(passive, trial.trace(columns, h))
            possibilities = fit(choices[h][j], arrival)
            returns["first_alone_ties"] += len(fit({1, 2}, arrival)) > 1
            returns["identified" if len(possibilities) == 1 else "ambiguous"] += 1
            # This audit alone reads the other end of the contact.
            peer = records[j][1:]
            received = next(t for t, e in enumerate(peer[1:], 1) if bit(dict(e.received)[h]))
            responding = next(t for t, e in enumerate(peer[:-1]) if bit(e.reply))
            assert received == 1 and (responding, wait) in possibilities
            returns[f"local_lag_{responding - received}"] += 1
    return {"pilot": pilot.receipt(calibration), "release": release.receipt(returns)}


if __name__ == "__main__":
    print(json.dumps(collect(), indent=2))
