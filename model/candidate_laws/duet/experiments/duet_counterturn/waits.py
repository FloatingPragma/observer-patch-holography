"""Conditional test of approvals among fixed-price trips with the same question count."""

from collections import defaultdict
from math import comb, log
import json
import numpy as np
from . import reader, score, release, bounds


def conditional(k, p):
    """Probability of k successes for independent unequal Bernoulli draws."""
    row = np.ones(1)
    for r in p:
        row = np.convolve(row, [1 - r, r])
    return row[k]


def matched(book, predicted, law):
    groups = defaultdict(list)
    # Select and group before using any outcome. Home 0 holds the
    # positive sign in group zero, the negative sign in group one.
    for i in range(len(book.moves)):
        side = i // release.WAIT_COPIES
        counts = book.questions[i, side]
        if book.moves[i, side] or counts[:3].any():
            continue
        key = (side, int(book.settings[i]), int(counts[-1]))
        groups[key].append((i, side))
    total = nontrivial = 0
    results = []
    for arm in (0, 1):
        gain = 0.0
        used = tag_count = waits = 0
        for (s, _, _), g in groups.items():
            if s != arm:
                continue
            i, j = np.array(g).T
            used += len(g)
            n = book.ticks[i, j, 3]
            waits += int((book.questions[i, j, 3] - n).sum())
            p = predicted[i, j]
            # Matching removes path-dependent analyser variation.
            for val in np.unique(n):
                assert np.ptp(p[n == val]) < 1e-12
            tags = book.tags[law, i, j]
            k = int(tags.sum())
            tag_count += k
            if len(g) == 1 or k in (0, len(g)) or np.ptp(n) == 0:
                continue
            nontrivial += len(g)
            normalizer = conditional(k, p)
            assert normalizer > 0 and np.all((0 < p) & (p < 1))
            gain += (
                float(np.log(np.where(tags, p, 1 - p)).sum())
                - log(normalizer)
                + log(comb(len(g), k))
            )
        total += gain
        results.append(
            dict(sign=1 - 2 * arm, used=used, tags=tag_count, waits=waits, gain=gain)
        )
    return dict(groups=len(groups), varying=nontrivial, results=results, gain=total)


def all_trips(book, step):
    c = score.terms
    full = slice(None)
    approved = c(book, book.ticks, split=full)
    offered = c(book, book.questions, split=full)
    a, b = step[:2]
    base = score.likelihood(approved, a, b - a)
    return dict(
        events=book.events,
        approvals=book.ticks.sum(axis=(0, 1)).tolist(),
        questions=book.questions.sum(axis=(0, 1)).tolist(),
        moves=book.moves.sum(axis=0).tolist(),
        same_rates_gain=base - score.likelihood(offered, a, b - a),
        native_gain=base - score.likelihood(approved, 0, 0),
        approval_region=bounds.cover(approved, base),
        question_region=bounds.cover(offered, base),
    )


def report():
    book = reader.read(True)
    step = score.calibration(reader.read())[2]
    pred = book.predict(book.phase(step))
    return dict(
        matched=matched(book, pred, 1),
        control=matched(book, pred, 0),
        followup=all_trips(book, step),
    )


if __name__ == "__main__":
    print(json.dumps(report(), indent=2))
