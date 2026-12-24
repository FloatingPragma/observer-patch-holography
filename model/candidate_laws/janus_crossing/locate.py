"""Address predictions from field observations, with exact comparisons."""

from collections import Counter
from functools import cache
from pathlib import Path
import json

import numpy as np

from . import field, clock, reader, trial, aggregate, capacity, panels, paired

RECORD = Path(__file__).with_name("field.json")
HOMES = tuple(range(80))
DISJOINT = field.PAIRINGS


def multiply(x, y):
    a, b = x
    c, d = y
    return (a * c + 5 * b * d, a * d + b * c)


def positive(x, y):
    a, b = x[0] - y[0], x[1] - y[1]
    return a > 0 if a * a > 5 * b * b else b > 0


@cache
def power(k, n):
    if n == 0:
        return (1, 0)
    if n == 1:
        return ((1, 0), (5, 1), (6, 0), (25, 1))[k]
    x = power(k, n // 2)
    return multiply(multiply(x, x), power(k, n % 2))


def likelihood(counts):
    """Common factors drop out. Keep the two integer coefficients of 1 and sqrt(5)."""
    if counts[0]:
        return None
    s = (1, 0)
    for k in (1, 2, 3):
        no, yes = counts[k], counts[k + 4]
        if k == 2:
            s = multiply(s, (6**yes * 4**no, 0))
        else:
            c, d = power(k, no)
            s = multiply(s, multiply((c, -d), power(k, yes)))
    return s


def choose(scores):
    """An empty result means every candidate was impossible."""
    top = None
    winners = []
    for j, value in enumerate(scores):
        if value is None:
            continue
        if top is None or positive(value, top):
            top = value
            winners = [j]
        elif value == top:
            winners.append(j)
    return tuple(winners)


def decide(masks, signs, orders):
    """One signed template array and one detector record, with no sender input."""
    correct = masks * signs > 0
    return choose(
        likelihood(np.bincount((orders + 4 * ok).ravel(), minlength=8).tolist())
        for ok in correct
    )


def vote(masks, signs):
    scores = (masks[:, :, DISJOINT] * signs[:, DISJOINT]).sum(axis=(1, 2))
    return tuple(np.flatnonzero(scores == scores.max()))


def shifts(series):
    return np.array(
        [
            [1 - 2 * ((a ^ b) >> i & 1) for a, b in zip(series[1:], series[2:])]
            for i in HOMES
        ],
        dtype=np.int64,
    )


def model(near, d, mode="cross"):
    return np.stack(
        [shifts(reader.forecast(near, 0, 1 << i, d, 10, mode)) for i in HOMES]
    )


def tally(masks, measurements, split=False):
    totals = dict(correct=0, wrong=0, tie=0, impossible=0)
    for i, values in enumerate(measurements):
        if split:
            parity = i % 2
            choices = HOMES[parity::2]
            recipients = HOMES[1 - parity :: 2]
        else:
            choices = recipients = HOMES
        pool = masks[np.ix_(choices, recipients)]
        seen = [v[list(recipients)] for v in values]
        winners = decide(pool, *seen) if len(seen) == 2 else vote(pool, seen[0])
        if not winners:
            key = "impossible"
        elif len(winners) > 1:
            key = "tie"
        elif choices[winners[0]] == i:
            key = "correct"
        else:
            key = "wrong"
        totals[key] += 1
    return totals


def score(masks, measurements, ticks, selection):
    x, xpow, xsum, y, ypow, ysum, second = np.array(
        measurements, dtype=np.int64
    ).transpose(1, 0, 2, 3)
    locate = {}
    for name, signal, powers, total in (("x", x, xpow, xsum), ("y", y, ypow, ysum)):
        exact = list(zip(signal, powers, strict=True))
        locate[name] = dict(
            ordered=tally(masks, exact),
            remote=tally(masks, exact, True),
            equal=tally(masks, zip(signal)),
            summed=tally(masks, zip(total)),
        )
    all_pairs = np.zeros_like(masks, dtype=bool)
    all_pairs[:, :, DISJOINT] = True

    def sums(take):
        return dict(
            n=int(take.sum()),
            **{
                name: int((v * masks)[take].sum())
                for name, v in (("x", x), ("x_sum", xsum), ("y", y), ("y_sum", ysum))
            }
        )

    return dict(
        locate=locate,
        pairs=sums(all_pairs),
        source=sums(all_pairs & selection),
        changes=dict(n=int(y.size), total=int((y * second * ticks).sum())),
    )


def setups():
    near = trial.neighbours(1)
    a = clock.CENTRES
    b = a ^ 8
    base = model(near, a)
    flip = model(near, b)
    frozen = model(near, b, "static")
    diff = [(d,) + reader.free(near, 0, d, 10) for d in (a, b)]
    fixed = np.array(
        [clock.local(diff[0], h) == clock.local(diff[1], h) for h in HOMES]
    )
    eligible = fixed[None, :] & ~np.eye(80, dtype=bool)
    selected = (flip != base) & (flip != frozen) & eligible[:, :, None]
    return [
        (v, shifts(w), selected, f)
        for v, w, f in zip(
            (base, flip), diff, (model(near, a, "static"), frozen), strict=True
        )
    ]


def collect(records):
    return [[x[0], x[1], u, y[0], y[1], v, b] for x, u, y, v, b, _ in records]


def evaluate(record, setup, words):
    masks, ticks, keep, frozen = setup
    scores = score(masks, record, ticks, keep)
    scores["panels"] = {
        label: panels.compare(masks, frozen, [(r[k], r[k + 1]) for r in record], decide)
        for label, k in (("x", 0), ("y", 3))
    }
    scores["full_sums"] = aggregate.classify(masks, words)
    scores["ordered_floor"] = str(capacity.accuracy_floor(masks))
    scores["sum_nats_ceiling"] = str(capacity.information(masks))
    return scores


def release(source, batch, setup):
    records = []
    additional = Counter()
    for i in HOMES:
        v = 1 << i
        books = batch.book(opening=0, launch=(v, source ^ v))
        records.append(field.sensors(books))
        additional.update(paired.score(books))
    scores = evaluate(collect(records), setup, [v[-1] for v in records])
    scores["paired"] = additional
    return batch.receipt(scores)


def run():
    batches = {}
    for (name, source, batch), setup in zip(field.banks(), setups(), strict=True):
        batches[name] = release(source, batch, setup)
    return dict(moments=field.table()[2], batches=batches)


if __name__ == "__main__":
    RECORD.write_text(json.dumps(run(), indent=2) + "\n", encoding="utf-8")
