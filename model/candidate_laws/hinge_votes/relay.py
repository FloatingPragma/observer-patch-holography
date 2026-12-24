"""Identify replies through an intervening wave by content alone."""

from flint import fmpq as Q
import numpy as np
from ..hinge_ratio.kernel import scatter
from . import single, rays, trial

BITS = 48
EPS = Q(1, 2 ** (BITS + 1))


def tolerance(groups=15):
    held = Q(0)
    for _ in range(groups):
        held = Q(5, 2) * (held + 3 * EPS) + 3 * EPS
    return held + EPS


LIMIT = tolerance()


def rounded(x):
    return trial.quantize(x * (1 << 32)) / (1 << 32)


def replies(words, lane, peer):
    """Use a relay's own ordered past. Round retained words at every turn."""
    launch = abs(words[0, :, 0])
    if (
        sorted(launch) != [2, 2, 3]
        or np.any(abs(words[0]) != launch[:, None])
        or len(words) > 15
    ):
        raise ValueError("Invalid relay calibration or horizon")
    base = 5 * int(launch @ launch)
    hold = np.column_stack([-np.roll(launch, -1), np.roll(launch, 1)])
    sign = -int(np.sign(words[0, 0, lane]))
    cross = (lane + peer + 1 - np.arange(3)) % 3
    for incoming in words:
        y = np.array(scatter(np.column_stack([incoming, hold]), base), dtype=object)
        yield sign * y[cross, lane]
        hold = rounded(np.column_stack([-np.roll(y[:, 4], -1), np.roll(y[:, 3], 1)]))


def phase_clock(words, initial, spare):
    """Read only one spare lane for position. Stop at the first discrepancy."""
    book = rays.meter(initial)
    table = single.calibration(*initial[:, :, spare], 16)
    times = []
    for group in words:
        consistent = frozenset.intersection(*rays.options(book, group, EPS))
        if not consistent:
            break
        low = single.positions(table, group[:, spare], False, True)
        high = single.positions(table, group[:, spare], True, True)
        if len(low) != 1 or low != high or set(low) != consistent:
            raise ValueError("Unresolved reference phase")
        times.append(low[0])
    if len(set(times)) != len(times):
        raise ValueError("Repeated clock reading")
    return times


def join(emissions, receipts):
    """Join unordered triples, leaving unmatched endpoints outside the result."""
    paired = {}
    for t, prediction in emissions.items():
        hits = [
            k for k, (x, y) in enumerate(receipts) if max(abs(x - prediction)) <= LIMIT
        ]
        if len(hits) > 1:
            raise ValueError("Ambiguous packet")
        if hits:
            [k] = hits
            if k in paired:
                raise ValueError("Duplicate delivery")
            paired[k] = t
    return {t: receipts[k][1] for k, t in paired.items()}


def lane(s, i, j):
    [k] = np.flatnonzero(s.across[i] == j)
    return int(k)


def predict(s, route, books, initial, rng):
    """The centre is excluded. Each relay labels only its own input-output pair."""
    if route[-1] in books:
        raise ValueError("Centre supplied to forecasting path")
    messages = {}
    for step, (i, j) in enumerate(zip(route, route[1:])):
        k = lane(s, i, j)
        raw = books[i]
        answers = list(replies(raw, k, lane(s, j, i)))
        if step == 0:
            ticks = phase_clock(raw, initial, (k + 1) % 3)
            entries = list(zip(ticks, answers[: len(ticks)], strict=True))
            rng.shuffle(entries)
            messages = dict(entries)
        else:
            tags = raw[:, :, lane(s, i, route[step - 1])]
            pairs = list(zip(tags, answers, strict=True))
            rng.shuffle(pairs)
            messages = join(messages, pairs)
    return messages


def identify(predicted, received):
    return join(predicted, [(x, k) for k, x in enumerate(received)])


def calibrate(messages, received, ticks):
    matches = identify(messages, received)
    points = sorted((t, ticks[i]) for t, i in matches.items())
    (a, b), (c, d), *rest = points
    rate = Q(d - b, c - a)
    offset = b - rate * a
    if rate <= 0 or not rest or any(y != rate * x + offset for x, y in rest):
        raise ValueError("Quiet transfer failed")
    return rate, offset, len(rest)


def apply(messages, calibration):
    rate, offset, _ = calibration
    return {rate * t + offset: x for t, x in messages.items()}


def agreed(left, right):
    """Use independent matched identifiers, rejecting a swapped attachment."""
    common = sorted(left.keys() & right.keys())
    if not common or any(left[t] != right[t] for t in common):
        raise ValueError("Clock witnesses disagree")
    return {t: left[t] for t in common}
